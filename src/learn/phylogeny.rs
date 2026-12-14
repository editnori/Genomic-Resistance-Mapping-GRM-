//! Rooted binary phylogeny loading (Newick) and automatic genotype UPGMA tree
//! construction for [`super::delta_mic_sister`].
//!
//! Two dependency-free tree sources are supported:
//!
//! 1. [`parse_newick`] / [`load_newick`]: parses rooted Newick strings and
//!    files with quoted or unquoted tip names, optional branch lengths,
//!    optional internal node labels/support values, optional `[...]` comments,
//!    and arbitrary whitespace. Multifurcations (polytomies) are resolved
//!    deterministically into left-associated binary forks so
//!    [`PhylogenyTree`]'s rooted binary invariant holds. Malformed, unclosed,
//!    or duplicate-tip Newick inputs fail with explicit diagnostics.
//! 2. [`upgma_tree_from_bitmatrix`]: builds a rooted binary UPGMA tree strictly
//!    from columns where `active_mask` is set (never reading inactive samples),
//!    collapsing identical-genotype clones onto shared tips and breaking UPGMA
//!    distance ties deterministically by `(distance, min_tip_a, min_tip_b)`.

use crate::bits::{self, BitMatrix, Bits};
use crate::learn::delta_mic_sister::PhylogenyTree;
use anyhow::{Context, Result, bail, ensure};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::Path;

/// A rooted binary tree parsed from Newick format, paired with tip labels.
#[derive(Clone, Debug)]
pub struct ParsedNewick {
    pub tree: PhylogenyTree,
    /// Tip labels for tips `0..tree.n_tips()`, in Newick left-to-right order.
    pub tip_names: Vec<String>,
    /// Tip label -> tip index in `0..tree.n_tips()`.
    pub tip_index: BTreeMap<String, usize>,
    /// Number of multifurcations (`> 2` children) resolved into left-associated
    /// binary forks.
    pub resolved_polytomies: usize,
}

/// Result of aligning sample IDs (or tip IDs) onto a [`PhylogenyTree`].
#[derive(Clone, Debug)]
pub struct AlignedTree {
    pub tree: PhylogenyTree,
    /// Tip labels for the restricted tree's tips `0..tree.n_tips()`.
    pub tip_names: Vec<String>,
    /// For each sample `0..sample_ids.len()`, its tip index in `tree`.
    pub sample_tips: Vec<usize>,
    /// Number of tips pruned from the source Newick tree because no sample
    /// mapped to them.
    pub dropped_tree_tips: usize,
}

impl ParsedNewick {
    /// Maps each sample in `sample_ids` to its tip in this tree and restricts
    /// the tree to the referenced tips (pruning unreferenced tips while
    /// preserving the rooted binary topology).
    ///
    /// Multiple samples with the same ID collapse onto the same tip. Fails
    /// clearly if any sample ID is absent from the tree or if fewer than two
    /// distinct tips are referenced.
    pub fn align_samples(&self, sample_ids: &[String]) -> Result<AlignedTree> {
        ensure!(
            !sample_ids.is_empty(),
            "cannot align an empty sample list to a Newick tree"
        );
        let mut missing_count = 0usize;
        let mut first_missing: Option<&str> = None;
        let mut raw_tips = Vec::with_capacity(sample_ids.len());
        let mut keep = vec![false; self.tree.n_tips()];
        for id in sample_ids {
            match self.tip_index.get(id) {
                Some(&tip) => {
                    keep[tip] = true;
                    raw_tips.push(tip);
                }
                None => {
                    missing_count += 1;
                    if first_missing.is_none() {
                        first_missing = Some(id.as_str());
                    }
                }
            }
        }
        if missing_count > 0 {
            bail!(
                "{missing_count} of {} samples are missing from the Newick tree (first missing: {:?})",
                sample_ids.len(),
                first_missing.unwrap_or("")
            );
        }
        let n_kept = keep.iter().filter(|&&k| k).count();
        ensure!(
            n_kept >= 2,
            "samples map to only {n_kept} distinct tip(s) in the Newick tree; at least 2 are required"
        );
        let (tree, remap) = self.tree.restrict(&keep)?;
        let tip_names: Vec<String> = keep
            .iter()
            .enumerate()
            .filter(|&(_, &kept)| kept)
            .map(|(old_tip, _)| self.tip_names[old_tip].clone())
            .collect();
        let sample_tips: Vec<usize> = raw_tips
            .into_iter()
            .map(|old_tip| remap[old_tip].expect("referenced tip must be kept"))
            .collect();
        let dropped_tree_tips = self.tree.n_tips() - tree.n_tips();
        Ok(AlignedTree {
            tree,
            tip_names,
            sample_tips,
            dropped_tree_tips,
        })
    }
}

/// Loads and parses a rooted Newick tree file from disk.
pub fn load_newick(path: &Path) -> Result<ParsedNewick> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("read Newick tree {}", path.display()))?;
    parse_newick(&text).with_context(|| format!("parse Newick tree {}", path.display()))
}

enum RawNode {
    Leaf(String),
    Internal(Vec<RawNode>),
}

impl Drop for RawNode {
    fn drop(&mut self) {
        let RawNode::Internal(children) = self else {
            return;
        };
        if children.is_empty() {
            return;
        }
        let mut stack = std::mem::take(children);
        while let Some(mut node) = stack.pop() {
            if let RawNode::Internal(grandchildren) = &mut node {
                stack.append(grandchildren);
            }
        }
    }
}

struct NewickParser<'a> {
    src: &'a str,
    pos: usize,
}

impl<'a> NewickParser<'a> {
    fn new(src: &'a str) -> Self {
        let pos = if src.starts_with('\u{feff}') {
            '\u{feff}'.len_utf8()
        } else {
            0
        };
        NewickParser { src, pos }
    }

    fn peek(&self) -> Option<char> {
        self.src[self.pos..].chars().next()
    }

    fn next_char(&mut self) -> Option<char> {
        let ch = self.peek()?;
        self.pos += ch.len_utf8();
        Some(ch)
    }

    /// Skips whitespace and optional Newick `[...]` comments (nested brackets
    /// supported; unclosed `[` is an error).
    fn skip_ws_and_comments(&mut self) -> Result<()> {
        loop {
            while let Some(ch) = self.peek() {
                if ch.is_whitespace() {
                    self.pos += ch.len_utf8();
                } else {
                    break;
                }
            }
            if self.peek() == Some('[') {
                let start = self.pos;
                self.pos += 1;
                let mut depth = 1usize;
                while depth > 0 {
                    match self.next_char() {
                        Some('[') => depth += 1,
                        Some(']') => depth -= 1,
                        Some(_) => {}
                        None => bail!("unclosed Newick comment '[' starting at byte {start}"),
                    }
                }
            } else {
                break;
            }
        }
        Ok(())
    }

    fn is_delimiter(ch: char) -> bool {
        ch.is_whitespace() || matches!(ch, '(' | ')' | ',' | ':' | ';' | '[' | ']' | '\'')
    }

    /// Parses a single-quoted (`'...'`, with `''` escaping `'`) or unquoted
    /// label. Returns `Ok(None)` when the next token is a delimiter/EOF.
    fn parse_optional_label(&mut self) -> Result<Option<String>> {
        self.skip_ws_and_comments()?;
        let Some(ch) = self.peek() else {
            return Ok(None);
        };
        if ch == '\'' {
            let start = self.pos;
            self.pos += 1;
            let mut out = String::new();
            loop {
                match self.next_char() {
                    Some('\'') => {
                        if self.peek() == Some('\'') {
                            self.pos += 1;
                            out.push('\'');
                        } else {
                            return Ok(Some(out));
                        }
                    }
                    Some(c) => out.push(c),
                    None => bail!("unclosed single-quoted label starting at byte {start}"),
                }
            }
        }
        if Self::is_delimiter(ch) {
            return Ok(None);
        }
        let start = self.pos;
        while let Some(c) = self.peek() {
            if Self::is_delimiter(c) {
                break;
            }
            self.pos += c.len_utf8();
        }
        Ok(Some(self.src[start..self.pos].to_string()))
    }

    /// Parses an optional `:branch_length` and validates that it is a finite,
    /// non-negative floating-point number.
    fn parse_optional_branch_length(&mut self) -> Result<Option<f64>> {
        self.skip_ws_and_comments()?;
        if self.peek() != Some(':') {
            return Ok(None);
        }
        let colon_pos = self.pos;
        self.pos += 1;
        self.skip_ws_and_comments()?;
        let start = self.pos;
        while let Some(c) = self.peek() {
            if Self::is_delimiter(c) {
                break;
            }
            self.pos += c.len_utf8();
        }
        let raw = &self.src[start..self.pos];
        ensure!(
            !raw.is_empty(),
            "missing branch length after ':' at byte {colon_pos}"
        );
        let value: f64 = raw.parse().with_context(|| {
            format!("invalid branch length {raw:?} after ':' at byte {colon_pos}")
        })?;
        ensure!(
            value.is_finite() && value >= 0.0,
            "negative or non-finite branch length {raw:?} after ':' at byte {colon_pos}"
        );
        Ok(Some(value))
    }

    /// Iterative Newick parser (handles arbitrarily deep caterpillar trees
    /// without recursion stack overflow).
    fn parse_root(mut self) -> Result<RawNode> {
        self.skip_ws_and_comments()?;
        ensure!(self.peek().is_some(), "empty Newick input");

        let mut frames: Vec<Vec<RawNode>> = Vec::new();
        loop {
            // Expect a subtree: zero or more '(' followed by a leaf label.
            self.skip_ws_and_comments()?;
            while self.peek() == Some('(') {
                self.pos += 1;
                frames.push(Vec::new());
                self.skip_ws_and_comments()?;
            }
            let leaf_pos = self.pos;
            let Some(name) = self.parse_optional_label()? else {
                match self.peek() {
                    Some(')') => bail!("empty clade or missing tip label at byte {leaf_pos}"),
                    Some(',') => bail!("missing tip label before ',' at byte {leaf_pos}"),
                    Some(':') => bail!("missing tip label before ':' at byte {leaf_pos}"),
                    Some(';') => bail!("missing tip label before ';' at byte {leaf_pos}"),
                    Some(c) => bail!("unexpected character {c:?} at byte {leaf_pos}"),
                    None => bail!("unexpected end of Newick input while expecting a tip label"),
                }
            };
            ensure!(
                !name.trim().is_empty(),
                "blank tip label at byte {leaf_pos}"
            );
            let _ = self.parse_optional_branch_length()?;
            let mut current = RawNode::Leaf(name);

            // Reduce completed subtrees on ')', advance sibling on ',', or finish on ';'.
            loop {
                self.skip_ws_and_comments()?;
                let pos = self.pos;
                match self.peek() {
                    Some(',') => {
                        let parent_children = frames.last_mut().with_context(|| {
                            format!("unexpected ',' outside parentheses at byte {pos}")
                        })?;
                        parent_children.push(current);
                        self.pos += 1;
                        break;
                    }
                    Some(')') => {
                        let mut children = frames
                            .pop()
                            .with_context(|| format!("unmatched ')' at byte {pos}"))?;
                        children.push(current);
                        self.pos += 1;
                        // Optional internal node label/support value and optional branch length.
                        let _ = self.parse_optional_label()?;
                        let _ = self.parse_optional_branch_length()?;
                        current = RawNode::Internal(children);
                    }
                    Some(';') => {
                        ensure!(
                            frames.is_empty(),
                            "unclosed '(' before ';' at byte {pos} ({} level(s) still open)",
                            frames.len()
                        );
                        self.pos += 1;
                        self.skip_ws_and_comments()?;
                        if let Some(ch) = self.peek() {
                            bail!(
                                "unexpected trailing character {ch:?} after ';' at byte {}",
                                self.pos
                            );
                        }
                        return Ok(current);
                    }
                    None => {
                        if !frames.is_empty() {
                            bail!(
                                "unexpected end of Newick input: {} unclosed '('",
                                frames.len()
                            );
                        }
                        bail!("missing terminating ';' at end of Newick tree");
                    }
                    Some(ch) => {
                        bail!("unexpected character {ch:?} at byte {pos}");
                    }
                }
            }
        }
    }
}

/// Parses a rooted Newick string into a validated binary [`PhylogenyTree`].
///
/// - Supports quoted (`'...'` with `''` escape) and unquoted tip labels,
///   optional branch lengths, optional internal labels/support values,
///   `[...]` comments, and arbitrary whitespace.
/// - Deterministically resolves multifurcations (`> 2` children) into
///   left-associated binary forks: `(A, B, C, D)` becomes `(((A, B), C), D)`.
/// - Collapses unary internal wrappers `(A)` cleanly.
/// - Rejects malformed, unclosed, missing-semicolon, invalid-branch-length,
///   blank-tip, `< 2`-tip, and duplicate-tip Newick inputs.
pub fn parse_newick(input: &str) -> Result<ParsedNewick> {
    let root = NewickParser::new(input).parse_root()?;

    // Iterative left-to-right pass to collect unique tip labels.
    let mut tip_names = Vec::new();
    let mut tip_index = BTreeMap::new();
    let mut collect_stack = vec![&root];
    while let Some(node) = collect_stack.pop() {
        match node {
            RawNode::Leaf(name) => {
                let id = tip_names.len();
                if tip_index.insert(name.clone(), id).is_some() {
                    bail!("duplicate tip name {name:?} in Newick tree");
                }
                tip_names.push(name.clone());
            }
            RawNode::Internal(children) => {
                for child in children.iter().rev() {
                    collect_stack.push(child);
                }
            }
        }
    }

    let n_tips = tip_names.len();
    ensure!(
        n_tips >= 2,
        "a Newick tree needs at least 2 tips, got {n_tips}"
    );

    // Iterative postorder pass to build parent links, resolving polytomies into
    // left-associated binary forks and collapsing unary internal wrappers.
    let mut parents: Vec<Option<usize>> = vec![None; 2 * n_tips - 1];
    let mut next_internal = n_tips;
    let mut resolved_polytomies = 0usize;

    enum BuildStep<'a> {
        Enter(&'a RawNode),
        FinishInternal(usize),
    }
    let mut stack = vec![BuildStep::Enter(&root)];
    let mut resolved: Vec<usize> = Vec::new();
    while let Some(step) = stack.pop() {
        match step {
            BuildStep::Enter(RawNode::Leaf(name)) => {
                resolved.push(tip_index[name]);
            }
            BuildStep::Enter(RawNode::Internal(children)) => {
                stack.push(BuildStep::FinishInternal(children.len()));
                for child in children.iter().rev() {
                    stack.push(BuildStep::Enter(child));
                }
            }
            BuildStep::FinishInternal(k) => {
                let start = resolved.len() - k;
                let mut acc = resolved[start];
                if k > 2 {
                    resolved_polytomies += 1;
                }
                for &right in &resolved[start + 1..] {
                    let parent = next_internal;
                    next_internal += 1;
                    parents[acc] = Some(parent);
                    parents[right] = Some(parent);
                    acc = parent;
                }
                resolved.truncate(start);
                resolved.push(acc);
            }
        }
    }
    ensure!(
        next_internal == 2 * n_tips - 1 && resolved.len() == 1,
        "internal error resolving Newick tree into a binary phylogeny"
    );
    let tree = PhylogenyTree::from_parents(n_tips, &parents)?;
    Ok(ParsedNewick {
        tree,
        tip_names,
        tip_index,
        resolved_polytomies,
    })
}

/// Pairwise binary genotype distance metric for [`upgma_tree_from_bitmatrix`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum DistanceMetric {
    /// Jaccard distance: `1 - |A & B| / |A | B|` (`0.0` if both are empty).
    #[default]
    Jaccard,
    /// Normalized Hamming distance: `|A ^ B| / n_features` (`0.0` if `n_features == 0`).
    Hamming,
}

impl DistanceMetric {
    pub fn name(self) -> &'static str {
        match self {
            DistanceMetric::Jaccard => "upgma-jaccard",
            DistanceMetric::Hamming => "upgma-hamming",
        }
    }
}

/// Result of automatic genotype UPGMA tree construction.
#[derive(Clone, Debug)]
pub struct UpgmaTree {
    pub tree: PhylogenyTree,
    pub metric: DistanceMetric,
    pub n_active_samples: usize,
    /// For every column `0..genotypes.cols`: `Some(tip)` if active, `None` if
    /// outside `active_mask`.
    pub sample_to_tip: Vec<Option<usize>>,
    /// Active sample indices collapsed onto each tip `0..tree.n_tips()`, sorted
    /// ascending.
    pub tip_samples: Vec<Vec<usize>>,
}

/// Builds a rooted binary UPGMA tree strictly from active columns of
/// `genotypes` (`active_mask`), collapsing identical-genotype clones onto
/// shared tips.
///
/// Columns outside `active_mask` are never read and cannot influence distances,
/// clone collapsing, or tree topology. Each distinct active genotype becomes
/// one tip of equal UPGMA weight (1 per tip), so a clonal expansion of
/// identical isolates never distorts inter-clade distances or creates spurious
/// splits. Ties in merge distance are broken deterministically by
/// `(distance, min_tip_a, min_tip_b)`.
pub fn upgma_tree_from_bitmatrix(
    genotypes: &BitMatrix,
    active_mask: &Bits,
    metric: DistanceMetric,
) -> Result<UpgmaTree> {
    ensure!(
        active_mask.len() == genotypes.cols,
        "active_mask length ({}) does not match genotype matrix columns ({})",
        active_mask.len(),
        genotypes.cols
    );

    let active: Vec<usize> = active_mask.iter_ones().collect();
    ensure!(
        active.len() >= 2,
        "UPGMA tree needs at least 2 active samples, got {}",
        active.len()
    );

    let mut active_slot = vec![usize::MAX; genotypes.cols];
    for (slot, &sample) in active.iter().enumerate() {
        active_slot[sample] = slot;
    }

    // Transpose strictly the active columns into dense per-sample feature bitsets.
    let feat_words = bits::words_for(genotypes.rows);
    let mut sample_genomes = vec![0u64; active.len() * feat_words];
    if feat_words > 0 {
        for feature in 0..genotypes.rows {
            let row = genotypes.row(feature);
            let f_word = feature >> 6;
            let f_bit = 1u64 << (feature & 63);
            for (wi, (&r, &m)) in row.iter().zip(active_mask.words()).enumerate() {
                let mut w = r & m;
                while w != 0 {
                    let sample = wi * 64 + w.trailing_zeros() as usize;
                    let slot = active_slot[sample];
                    sample_genomes[slot * feat_words + f_word] |= f_bit;
                    w &= w - 1;
                }
            }
        }
    }

    // Collapse identical active genotypes onto shared tips in deterministic
    // order of lowest active sample index.
    let mut seen: BTreeMap<&[u64], usize> = BTreeMap::new();
    let mut sample_to_tip = vec![None; genotypes.cols];
    let mut tip_samples: Vec<Vec<usize>> = Vec::new();
    let mut tip_rep_slots: Vec<usize> = Vec::new();
    for (slot, &sample) in active.iter().enumerate() {
        let bits_slice = &sample_genomes[slot * feat_words..(slot + 1) * feat_words];
        let tip = match seen.get(bits_slice) {
            Some(&existing) => existing,
            None => {
                let id = tip_samples.len();
                seen.insert(bits_slice, id);
                tip_samples.push(Vec::new());
                tip_rep_slots.push(slot);
                id
            }
        };
        tip_samples[tip].push(sample);
        sample_to_tip[sample] = Some(tip);
    }

    let n_tips = tip_samples.len();
    ensure!(
        n_tips >= 2,
        "UPGMA tree needs at least 2 distinct active genotypes across {} active samples, got {n_tips}",
        active.len()
    );

    // Pairwise distance matrix over unique tip genotypes (row-major n_tips x n_tips).
    let popcounts: Vec<u32> = tip_rep_slots
        .iter()
        .map(|&slot| bits::count(&sample_genomes[slot * feat_words..(slot + 1) * feat_words]))
        .collect();
    let n_features_f = genotypes.rows as f64;
    let upper: Vec<Vec<f64>> = (0..n_tips - 1)
        .into_par_iter()
        .map(|i| {
            let si = tip_rep_slots[i];
            let gi = &sample_genomes[si * feat_words..(si + 1) * feat_words];
            let pi = popcounts[i];
            (i + 1..n_tips)
                .map(|j| {
                    let sj = tip_rep_slots[j];
                    let gj = &sample_genomes[sj * feat_words..(sj + 1) * feat_words];
                    match metric {
                        DistanceMetric::Jaccard => {
                            let inter: u32 =
                                gi.iter().zip(gj).map(|(a, b)| (a & b).count_ones()).sum();
                            let union = pi + popcounts[j] - inter;
                            if union == 0 {
                                0.0
                            } else {
                                1.0 - f64::from(inter) / f64::from(union)
                            }
                        }
                        DistanceMetric::Hamming => {
                            if genotypes.rows == 0 {
                                0.0
                            } else {
                                let diff: u32 =
                                    gi.iter().zip(gj).map(|(a, b)| (a ^ b).count_ones()).sum();
                                f64::from(diff) / n_features_f
                            }
                        }
                    }
                })
                .collect()
        })
        .collect();

    let mut dist = vec![0.0f64; n_tips * n_tips];
    for (i, row) in upper.iter().enumerate() {
        let start = i * n_tips + i + 1;
        dist[start..start + row.len()].copy_from_slice(row);
        for (off, &d) in row.iter().enumerate() {
            dist[(i + 1 + off) * n_tips + i] = d;
        }
    }

    let parents = upgma_parents(&mut dist, n_tips);
    let tree = PhylogenyTree::from_parents(n_tips, &parents)?;
    Ok(UpgmaTree {
        tree,
        metric,
        n_active_samples: active.len(),
        sample_to_tip,
        tip_samples,
    })
}

/// Exact UPGMA agglomeration with canonical deterministic tie-breaking by
/// `(distance, min_tip_a, min_tip_b)`. Each cluster's active slot index equals
/// its minimum tip index, which never changes when merging `keep = min(a, b)`
/// and `gone = max(a, b)`.
fn upgma_parents(dist: &mut [f64], n: usize) -> Vec<Option<usize>> {
    let mut active = vec![true; n];
    let mut size = vec![1usize; n];
    let mut node_of: Vec<usize> = (0..n).collect();
    let mut parents = vec![None; 2 * n - 1];

    // Nearest active neighbor for each active slot `i`, minimizing `(d[i, j], j)`.
    let mut nn = vec![usize::MAX; n];
    let mut nn_dist = vec![f64::INFINITY; n];
    let recompute_nn = |i: usize, active: &[bool], dist: &[f64]| -> (usize, f64) {
        let row = &dist[i * n..(i + 1) * n];
        let mut best_j = usize::MAX;
        let mut best_d = f64::INFINITY;
        for j in 0..n {
            if j == i || !active[j] {
                continue;
            }
            let d = row[j];
            if d < best_d {
                best_d = d;
                best_j = j;
            }
        }
        (best_j, best_d)
    };
    for i in 0..n {
        let (j, d) = recompute_nn(i, &active, dist);
        nn[i] = j;
        nn_dist[i] = d;
    }

    for step in 0..n - 1 {
        // Global minimum `(distance, keep, gone)` with `keep < gone`.
        let mut best_d = f64::INFINITY;
        let mut best_keep = usize::MAX;
        let mut best_gone = usize::MAX;
        for i in 0..n {
            if !active[i] {
                continue;
            }
            let j = nn[i];
            let d = nn_dist[i];
            let (keep, gone) = if i < j { (i, j) } else { (j, i) };
            let better = match d.total_cmp(&best_d) {
                std::cmp::Ordering::Less => true,
                std::cmp::Ordering::Greater => false,
                std::cmp::Ordering::Equal => (keep, gone) < (best_keep, best_gone),
            };
            if better {
                best_d = d;
                best_keep = keep;
                best_gone = gone;
            }
        }

        let internal = n + step;
        parents[node_of[best_keep]] = Some(internal);
        parents[node_of[best_gone]] = Some(internal);
        node_of[best_keep] = internal;

        let sk = size[best_keep] as f64;
        let sg = size[best_gone] as f64;
        let denom = sk + sg;
        size[best_keep] += size[best_gone];
        active[best_gone] = false;

        for j in 0..n {
            if !active[j] || j == best_keep {
                continue;
            }
            let v = (sk * dist[best_keep * n + j] + sg * dist[best_gone * n + j]) / denom;
            dist[best_keep * n + j] = v;
            dist[j * n + best_keep] = v;
        }

        // Update cached nearest neighbors in O(n) amortized.
        let (new_j, new_d) = recompute_nn(best_keep, &active, dist);
        nn[best_keep] = new_j;
        nn_dist[best_keep] = new_d;

        for j in 0..n {
            if !active[j] || j == best_keep {
                continue;
            }
            let d_jk = dist[j * n + best_keep];
            if nn[j] == best_gone || (nn[j] == best_keep && d_jk > nn_dist[j]) {
                let (nj, nd) = recompute_nn(j, &active, dist);
                nn[j] = nj;
                nn_dist[j] = nd;
            } else if nn[j] == best_keep {
                nn_dist[j] = d_jk;
            } else if d_jk < nn_dist[j] || (d_jk == nn_dist[j] && best_keep < nn[j]) {
                nn[j] = best_keep;
                nn_dist[j] = d_jk;
            }
        }
    }

    parents
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_newick_handles_valid_trees_branch_lengths_labels_comments_and_quotes() {
        let nwk = "  ( ( 'tip A':0.125 , 'tip ''B'' (1)' : 1.5e-2 ) 95/100 : 0.3 , \
                   [comment [nested]] ( tip_C : 0 , tip-D.1 : 0.42 ) 'clade_2' : 0.1 ) root_lbl ; \n";
        let parsed = parse_newick(nwk).unwrap();
        assert_eq!(parsed.tree.n_tips(), 4);
        assert_eq!(parsed.resolved_polytomies, 0);
        assert_eq!(
            parsed.tip_names,
            vec!["tip A", "tip 'B' (1)", "tip_C", "tip-D.1"]
        );
        assert_eq!(parsed.tree.sibling(0), Some(1));
        assert_eq!(parsed.tree.sibling(2), Some(3));
        assert_eq!(parsed.tip_index["tip 'B' (1)"], 1);
    }

    #[test]
    fn parse_newick_resolves_polytomies_deterministically_left_associated() {
        // (A, B, C, D) -> (((A, B), C), D).
        let parsed = parse_newick("(A:0.1, B:0.2, C:0.3, D:0.4);").unwrap();
        assert_eq!(parsed.tree.n_tips(), 4);
        assert_eq!(parsed.resolved_polytomies, 1);
        assert_eq!(parsed.tip_names, vec!["A", "B", "C", "D"]);
        // A (0) and B (1) are sisters under node 4; node 4's sister is C (2)
        // under node 5; node 5's sister is D (3) under root 6.
        assert_eq!(parsed.tree.sibling(0), Some(1));
        let mut t4 = parsed.tree.tips_under(4).to_vec();
        t4.sort_unstable();
        assert_eq!(t4, vec![0, 1]);
        assert_eq!(parsed.tree.sibling(4), Some(2));
        let mut t5 = parsed.tree.tips_under(5).to_vec();
        t5.sort_unstable();
        assert_eq!(t5, vec![0, 1, 2]);
        assert_eq!(parsed.tree.sibling(5), Some(3));
        let mut t6 = parsed.tree.tips_under(6).to_vec();
        t6.sort_unstable();
        assert_eq!(t6, vec![0, 1, 2, 3]);

        // Unary internal wrapper collapses cleanly.
        let wrapped = parse_newick("((A:0.1):0.2, (B:0.3, C:0.4, D:0.5));").unwrap();
        assert_eq!(wrapped.tree.n_tips(), 4);
        assert_eq!(wrapped.resolved_polytomies, 1);
        assert_eq!(wrapped.tree.sibling(1), Some(2));
    }

    #[test]
    fn parse_newick_handles_deep_caterpillar_without_stack_overflow() {
        let n = 1500;
        let mut s = String::new();
        for _ in 0..n - 1 {
            s.push('(');
        }
        s.push_str("t0");
        for i in 1..n {
            s.push_str(&format!(",t{i})"));
        }
        s.push(';');
        let parsed = parse_newick(&s).unwrap();
        assert_eq!(parsed.tree.n_tips(), n);
        assert_eq!(parsed.resolved_polytomies, 0);
        assert_eq!(parsed.tree.sibling(0), Some(1));
    }

    #[test]
    fn parse_newick_deep_caterpillar_parses_and_drops_without_stack_overflow() {
        use std::fmt::Write as _;

        let n = 20_000;
        let mut s = String::with_capacity(n * 8);
        for _ in 0..n - 1 {
            s.push('(');
        }
        s.push_str("t0");
        for i in 1..n {
            write!(s, ",t{i})").unwrap();
        }
        s.push(';');
        let raw = NewickParser::new(&s).parse_root().unwrap();
        drop(raw);
        let parsed = parse_newick(&s).unwrap();
        assert_eq!(parsed.tree.n_tips(), n);
        assert_eq!(parsed.resolved_polytomies, 0);
        assert_eq!(parsed.tree.sibling(0), Some(1));
        drop(parsed);
    }

    #[test]
    fn parse_newick_rejects_negative_branch_lengths_and_accepts_zero() {
        for (label, bad) in [
            ("negative_leaf_branch_len", "(A:-0.1,B:0.1);"),
            (
                "negative_internal_branch_len",
                "((A:0.1,B:0.1):-0.2,C:0.3);",
            ),
            ("negative_sci_branch_len", "(A:-1e-6,B:0.1);"),
            ("neg_inf_branch_len", "(A:-inf,B:0.1);"),
        ] {
            let err = parse_newick(bad).unwrap_err();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("negative or non-finite branch length"),
                "expected negative branch length error for {label}, got {msg:?}"
            );
        }

        let zero_leaf = parse_newick("(A:0.0,B:0.0);").unwrap();
        assert_eq!(zero_leaf.tree.n_tips(), 2);
        assert_eq!(zero_leaf.tip_names, vec!["A", "B"]);

        let zero_internal = parse_newick("((A:0.0,B:0.0):0.0,C:0.0);").unwrap();
        assert_eq!(zero_internal.tree.n_tips(), 3);
        assert_eq!(zero_internal.tip_names, vec!["A", "B", "C"]);
    }

    #[test]
    fn parse_newick_rejects_malformed_unclosed_and_duplicate_tips() {
        for (label, bad) in [
            ("empty", ""),
            ("whitespace", "   \n\t "),
            ("missing_semicolon", "(A,B)"),
            ("unclosed_paren", "((A,B),C;"),
            ("unmatched_close", "(A,B));"),
            ("trailing_junk", "(A,B); extra"),
            ("empty_clade", "();"),
            ("leading_comma", "(,A);"),
            ("trailing_comma", "(A,);"),
            ("double_comma", "(A,,B);"),
            ("missing_tip_before_colon", "(:0.1,B:0.2);"),
            ("blank_quoted_tip", "('  ',B);"),
            ("unclosed_quote", "('A,B);"),
            ("unclosed_comment", "(A [comment,B);"),
            ("missing_branch_len", "(A:,B:0.1);"),
            ("bad_branch_len", "(A:abc,B:0.1);"),
            ("nan_branch_len", "(A:NaN,B:0.1);"),
            ("inf_branch_len", "(A:inf,B:0.1);"),
            ("single_tip", "A;"),
            ("single_wrapped_tip", "(A);"),
            ("duplicate_tip", "(A,(B,A));"),
            ("duplicate_quoted_tip", "('A',(B,A));"),
            ("missing_comma", "(A B);"),
        ] {
            assert!(
                parse_newick(bad).is_err(),
                "expected error for case {label}: {bad:?}"
            );
        }
    }

    #[test]
    fn align_samples_prunes_extra_tips_maps_clones_and_rejects_missing_ids() {
        let parsed = parse_newick("((g0,g1),(g2,(g3,g4)));").unwrap();
        let samples: Vec<String> = ["g0", "g0", "g2", "g4"]
            .into_iter()
            .map(String::from)
            .collect();
        let aligned = parsed.align_samples(&samples).unwrap();
        assert_eq!(aligned.tree.n_tips(), 3);
        assert_eq!(aligned.dropped_tree_tips, 2);
        assert_eq!(aligned.tip_names, vec!["g0", "g2", "g4"]);
        assert_eq!(aligned.sample_tips, vec![0, 0, 1, 2]);
        // g2 (1) and g4 (2) remain sisters after g1 and g3 are dropped.
        assert_eq!(aligned.tree.sibling(1), Some(2));

        let missing: Vec<String> = ["g0", "g99"].into_iter().map(String::from).collect();
        let err = parsed.align_samples(&missing).unwrap_err();
        assert!(format!("{err:#}").contains("g99"));

        let one_tip: Vec<String> = ["g0", "g0"].into_iter().map(String::from).collect();
        assert!(parsed.align_samples(&one_tip).is_err());
    }

    #[test]
    fn upgma_collapses_clones_respects_active_mask_and_is_deterministic() {
        // 7 columns:
        //   col 0, 1: identical clone A (features 0, 1, 2)
        //   col 2:    close relative A' (features 0, 1)
        //   col 3, 4: identical clone B (features 3, 4, 5)
        //   col 5:    close relative B' (features 3, 4)
        //   col 6:    OUTSIDE active mask (should never be read)
        let build = |col6_bits: [bool; 6]| {
            let mut x = BitMatrix::with_cols(7);
            let rows = [
                [true, true, true, false, false, false, col6_bits[0]],
                [true, true, true, false, false, false, col6_bits[1]],
                [true, true, false, false, false, false, col6_bits[2]],
                [false, false, false, true, true, true, col6_bits[3]],
                [false, false, false, true, true, true, col6_bits[4]],
                [false, false, false, true, true, false, col6_bits[5]],
            ];
            for row in rows {
                let b = Bits::from_indices(
                    7,
                    row.iter().enumerate().filter_map(|(i, &v)| v.then_some(i)),
                );
                x.push_row(b.words());
            }
            x
        };
        let active = Bits::from_indices(7, 0..6);
        for metric in [DistanceMetric::Jaccard, DistanceMetric::Hamming] {
            let u1 = upgma_tree_from_bitmatrix(&build([false; 6]), &active, metric).unwrap();
            let u2 = upgma_tree_from_bitmatrix(&build([true; 6]), &active, metric).unwrap();

            assert_eq!(u1.n_active_samples, 6);
            assert_eq!(u1.tree.n_tips(), 4);
            assert_eq!(
                u1.tip_samples,
                vec![vec![0, 1], vec![2], vec![3, 4], vec![5]]
            );
            assert_eq!(
                u1.sample_to_tip,
                vec![Some(0), Some(0), Some(1), Some(2), Some(2), Some(3), None]
            );
            // Clade (A, A') = (0, 1) and Clade (B, B') = (2, 3) are sister pairs.
            assert_eq!(u1.tree.sibling(0), Some(1));
            assert_eq!(u1.tree.sibling(2), Some(3));
            // Inactive column 6 has zero effect on tree structure.
            assert_eq!(u1.sample_to_tip, u2.sample_to_tip);
            assert_eq!(u1.tip_samples, u2.tip_samples);
            for tip in 0..u1.tree.n_tips() {
                assert_eq!(u1.tree.sibling(tip), u2.tree.sibling(tip));
            }
        }
    }

    #[test]
    fn upgma_breaks_all_equal_distance_ties_deterministically() {
        // 4 orthogonal singleton features: every pair has identical Jaccard (1.0)
        // and identical Hamming (0.5). Tie-breaking merges (0,1), then ((0,1),2),
        // then (((0,1),2),3).
        let mut x = BitMatrix::with_cols(4);
        for i in 0..4 {
            x.push_row(Bits::from_indices(4, [i]).words());
        }
        let active = Bits::ones(4);
        for metric in [DistanceMetric::Jaccard, DistanceMetric::Hamming] {
            let u = upgma_tree_from_bitmatrix(&x, &active, metric).unwrap();
            assert_eq!(u.tree.n_tips(), 4);
            assert_eq!(u.tree.sibling(0), Some(1));
            assert_eq!(u.tree.tips_under(4), &[0, 1]);
            assert_eq!(u.tree.sibling(4), Some(2));
            assert_eq!(u.tree.sibling(5), Some(3));
        }
    }

    #[test]
    fn upgma_rejects_fewer_than_two_distinct_active_genotypes() {
        let mut x = BitMatrix::with_cols(4);
        x.push_row(Bits::ones(4).words());
        let err =
            upgma_tree_from_bitmatrix(&x, &Bits::ones(4), DistanceMetric::Jaccard).unwrap_err();
        assert!(format!("{err:#}").contains("at least 2 distinct active genotypes"));

        let err2 =
            upgma_tree_from_bitmatrix(&x, &Bits::from_indices(4, [0]), DistanceMetric::Hamming)
                .unwrap_err();
        assert!(format!("{err2:#}").contains("at least 2 active samples"));
    }
}
