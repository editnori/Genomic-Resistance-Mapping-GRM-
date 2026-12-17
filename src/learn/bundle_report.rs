//! Optional, read-only reports on selected rows of a binary matrix.
//!
//! Fix a [BundleDictionary] **before** inspecting any display. Give every
//! row a unique, stable name, supply the tied universe (including any
//! singleton near alternatives), and designate one fitting sample as off.
//! Keep the same reference mask and dictionary for every display in an
//! overlap comparison. Build a separate dictionary on each actual fit mask
//! for fit-specific explanations. No label or score enters the dictionary.
//!
//! The reports are separate serializable values. Building one neither fits
//! a learner nor changes a saved model, its feature order or its JSON.
//! [FoldSplit::bundle_report](super::eval::FoldSplit::bundle_report) and
//! [FinalModels::bundle_report](super::eval::FinalModels::bundle_report)
//! read existing feature lists. With matched Float and Exact results, add
//! [the paired comparison](super::eval::SplitBundleReport::with_tie_sensitivity).
//!
//! ```
//! use grm::bits::{BitMatrix, Bits};
//! use grm::learn::bundle_report::BundleDictionary;
//!
//! let mut x = BitMatrix::with_cols(4);
//! x.push_row(&[0b1100]);
//! x.push_row(&[0b0011]);
//! let names = ["left".into(), "right".into()];
//! let index = BundleDictionary::new(&x, &Bits::ones(4), &names, 0, &[0, 1], 0.95)?;
//! let report = index.report(&[vec![0], vec![1]])?;
//! assert_eq!(report.all_named_raw_jaccard.mean, Some(0.0));
//! assert_eq!(report.all_named_exact_bundle_jaccard.mean, Some(1.0));
//! assert!(!report.exact_bundles[0].identifiable_single_feature);
//! # Ok::<(), anyhow::Error>(())
//! ```

use super::eval::{LEARNERS, SplitResult};
use super::tie::{self, TieBasis, TieRule, TraceSplits};
use crate::bits::{self, BitMatrix, Bits};
use anyhow::{Context, Result, ensure};
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

/// Inclusive thresholds, from strictest to most permissive.
pub const BANDS: [f64; 4] = [0.975, 0.95, 0.90, 0.85];

/// A partition is identified by its full masked words, never by a hash,
/// winner index, or a truncated list of aliases.
struct Partition {
    active: Bits,
    count: u32,
    rows: Vec<u32>,
}

impl Partition {
    fn similarity(&self, other: &Self, fit_samples: u32) -> Option<Similarity> {
        let (a, b) = (self.count, other.count);
        let a_min = a.min(fit_samples - a);
        let b_min = b.min(fit_samples - b);
        if u64::from(a_min.min(b_min)) * 100 < u64::from(a_min.max(b_min)) * 85 {
            return None;
        }
        let n11 = bits::and_count(self.active.words(), other.active.words());
        let n10 = a - n11;
        let n01 = b - n11;
        let n00 = (fit_samples - a) - n01;
        let d_dir = n10 + n01;
        let d_flip = n11 + n00;
        // Evaluate similarity on the true minority side under the closer
        // orientation so near-tie identifiability is invariant to both
        // column complementation and the choice of `off_sample`.
        let (intersection, d_min) = if d_flip < d_dir {
            (n10.min(n01), d_flip)
        } else {
            (n11.min(n00), d_dir)
        };
        let union = intersection + d_min;
        if union == 0 {
            return None;
        }
        let jaccard = f64::from(intersection) / f64::from(union);
        (jaccard >= BANDS[3]).then_some(Similarity {
            intersection,
            union,
            jaccard,
        })
    }

    /// Canonical minority-side bit words over `fit`, invariant to feature
    /// names, row order, column complementation, and the choice of
    /// `off_sample`. Pairwise distinct across distinct exact partitions.
    fn canonical_minority_words(&self, fit: &Bits, fit_samples: u32) -> Vec<u64> {
        let comp_count = fit_samples - self.count;
        match self.count.cmp(&comp_count) {
            Ordering::Less => self.active.words().to_vec(),
            Ordering::Greater => fit.and_not(&self.active).words().to_vec(),
            Ordering::Equal => {
                let comp = fit.and_not(&self.active);
                if self.active.words() <= comp.words() {
                    self.active.words().to_vec()
                } else {
                    comp.words().to_vec()
                }
            }
        }
    }
}

struct NearGroupMeta {
    classes: Vec<usize>,
    min_pairwise_similarity: f64,
}

/// Fixed mappings for a single comparison. Matrix indices are local to
/// this input. Only stable names leave the dictionary.
pub struct BundleDictionary<'a> {
    names: &'a [String],
    fit_samples: u32,
    off_sample: usize,
    band: f64,
    partitions: Vec<Partition>,
    class: Vec<usize>,
    tied: BTreeSet<u32>,
    near: [BTreeMap<usize, usize>; 4],
    near_groups: [Vec<NearGroupMeta>; 4],
}

impl<'a> BundleDictionary<'a> {
    /// `names[i]` identifies matrix row i across permutations. `tied` is
    /// the prespecified subset of rows for restricted comparisons only.
    /// A row outside it still counts in all-name scores and can still
    /// disprove uniqueness. The chosen `band` governs identifiability only.
    pub fn new(
        x: &BitMatrix,
        fit: &Bits,
        names: &'a [String],
        off_sample: usize,
        tied: &[u32],
        band: f64,
    ) -> Result<Self> {
        ensure!(fit.len() == x.cols, "fit mask and matrix dimensions differ");
        ensure!(
            x.words == bits::words_for(x.cols) && x.rows.checked_mul(x.words) == Some(x.data.len()),
            "invalid bit matrix storage"
        );
        ensure!(
            off_sample < x.cols && fit.contains(off_sample),
            "off sample must be in the fit mask"
        );
        ensure!(BANDS.contains(&band), "unknown near-tie band");
        ensure!(
            x.rows == names.len() && u32::try_from(x.rows).is_ok(),
            "one name per feature required"
        );
        ensure!(
            u32::try_from(x.cols).is_ok(),
            "too many samples for bit counts"
        );
        ensure!(
            tied.iter().all(|&i| (i as usize) < x.rows),
            "unknown tied feature"
        );
        let mut order: Vec<_> = (0..x.rows as u32).collect();
        order.sort_unstable_by_key(|&i| &names[i as usize]);
        ensure!(
            names.iter().all(|s| !s.is_empty())
                && order
                    .windows(2)
                    .all(|w| names[w[0] as usize] != names[w[1] as usize]),
            "feature names must be non-empty and unique"
        );

        let mut groups: FxHashMap<Bits, Vec<u32>> = FxHashMap::default();
        for &i in &order {
            let active = tie::oriented_partition(fit, x.row(i as usize), off_sample);
            groups.entry(active).or_default().push(i);
        }
        let mut partitions: Vec<_> = groups
            .into_iter()
            .map(|(active, rows)| Partition {
                count: active.count(),
                active,
                rows,
            })
            .collect();
        partitions.sort_unstable_by_key(|p| &names[p.rows[0] as usize]);
        let mut class = vec![0; x.rows];
        for (id, p) in partitions.iter().enumerate() {
            for &i in &p.rows {
                class[i as usize] = id;
            }
        }

        let tied: BTreeSet<_> = tied.iter().copied().collect();
        let mut seen = BTreeSet::new();
        let tied_classes: Vec<_> = order
            .into_iter()
            .filter(|i| tied.contains(i))
            .map(|i| class[i as usize])
            .filter(|&c| seen.insert(c))
            .collect();
        let fit_samples = fit.count();
        let adj = build_similarity_graph(&partitions, &tied_classes, fit_samples);
        let f = |cut| near_groups(&partitions, &tied_classes, &adj, cut, fit, fit_samples);
        let [(n0, g0), (n1, g1), (n2, g2), (n3, g3)] = BANDS.map(f);
        let near = [n0, n1, n2, n3];
        let near_groups = [g0, g1, g2, g3];
        Ok(Self {
            names,
            fit_samples,
            off_sample,
            band,
            partitions,
            class,
            tied,
            near,
            near_groups,
        })
    }

    fn names_of<'b>(&self, rows: impl IntoIterator<Item = &'b u32>) -> Vec<String> {
        rows.into_iter()
            .map(|&i| self.names[i as usize].clone())
            .collect()
    }

    fn describe(&self, id: usize) -> FeatureBundle {
        let p = &self.partitions[id];
        let mut peers = Vec::new();
        for (other_id, other) in self.partitions.iter().enumerate() {
            if other_id != id
                && let Some(similarity) = p.similarity(other, self.fit_samples)
            {
                peers.push(NearPeer {
                    members: self.names_of(&other.rows),
                    similarity,
                });
            }
        }
        // Stable sort preserves lexical order for equally close partitions.
        peers.sort_by(|a, b| b.similarity.jaccard.total_cmp(&a.similarity.jaccard));
        let neighborhoods = BANDS.map(|band| Neighborhood {
            band,
            peers: peers
                .iter()
                .filter(|p| p.similarity.jaccard >= band)
                .map(|p| p.members.len())
                .sum(),
        });
        FeatureBundle {
            members: self.names_of(&p.rows),
            active_samples: p.count,
            identifiable_single_feature: p.count > 0
                && p.rows.len() == 1
                && !peers.iter().any(|p| p.similarity.jaccard >= self.band),
            near_peers: peers,
            neighborhoods,
        }
    }

    /// Full exact and near alternatives for the selected rows. Each exact
    /// class is described once, even when several members were selected.
    pub fn bundles<'b>(
        &self,
        selected: impl IntoIterator<Item = &'b u32>,
    ) -> Result<Vec<FeatureBundle>> {
        let mut ids = BTreeSet::new();
        for &i in selected {
            ids.insert(
                *self
                    .class
                    .get(i as usize)
                    .context("unknown selected feature")?,
            );
        }
        Ok(ids.into_iter().map(|id| self.describe(id)).collect())
    }

    fn near_bundle_from_meta(&self, meta: &NearGroupMeta) -> NearBundle {
        let mut members = Vec::new();
        for &c in &meta.classes {
            members.extend(self.names_of(&self.partitions[c].rows));
        }
        members.sort();
        NearBundle {
            members,
            exact_classes: meta.classes.len(),
            min_pairwise_similarity: meta.min_pairwise_similarity,
        }
    }

    /// All complete-linkage near-tie groups formed over the prespecified tied
    /// universe at `band`, sorted lexically by member names.
    pub fn near_bundles(&self, band: f64) -> Result<Vec<NearBundle>> {
        let idx = BANDS
            .iter()
            .position(|&b| b == band)
            .context("unknown near-tie band")?;
        let mut out: Vec<NearBundle> = self.near_groups[idx]
            .iter()
            .map(|meta| self.near_bundle_from_meta(meta))
            .collect();
        out.sort_by(|a, b| a.members.cmp(&b.members));
        Ok(out)
    }

    /// Compare complete fold displays under this one, frozen dictionary.
    /// Repeated uses of a feature count once per display. Empty displays
    /// remain in the roster, including those empty only after restriction.
    pub fn report(&self, folds: &[Vec<u32>]) -> Result<BundleReport> {
        let exact_bundles = self.bundles(folds.iter().flatten())?;
        let raw: Vec<BTreeSet<_>> = folds.iter().map(|f| f.iter().copied().collect()).collect();
        let restricted: Vec<BTreeSet<_>> = raw
            .iter()
            .map(|rows| rows.intersection(&self.tied).copied().collect())
            .collect();
        let exact = |&i: &u32| self.class[i as usize];
        let all_exact = map_sets(&raw, exact);
        let tied_exact = map_sets(&restricted, exact);
        let mut tied_universe = self.names_of(&self.tied);
        tied_universe.sort();
        let displays = raw
            .iter()
            .zip(&restricted)
            .map(|(all, tied)| {
                let mut names = self.names_of(all);
                names.sort();
                Display {
                    names,
                    unrelated_names: all.len() - tied.len(),
                }
            })
            .collect();
        let band_idx = BANDS
            .iter()
            .position(|&b| b == self.band)
            .expect("validated identifiability band");
        let touched_near: BTreeSet<usize> = tied_exact
            .iter()
            .flatten()
            .map(|c| self.near[band_idx][c])
            .collect();
        let mut near_bundles: Vec<NearBundle> = touched_near
            .into_iter()
            .map(|gid| self.near_bundle_from_meta(&self.near_groups[band_idx][gid]))
            .collect();
        near_bundles.sort_by(|a, b| a.members.cmp(&b.members));
        Ok(BundleReport {
            fit_samples: self.fit_samples,
            off_sample: self.off_sample,
            feature_count: self.names.len(),
            identifiability_band: self.band,
            tied_universe,
            displays,
            exact_bundles,
            all_named_raw_jaccard: overlap(&raw),
            all_named_exact_bundle_jaccard: overlap(&all_exact),
            tied_only_raw_jaccard: overlap(&restricted),
            tied_only_exact_bundle_jaccard: overlap(&tied_exact),
            near_bundle_jaccard: std::array::from_fn(|i| BandOverlap {
                band: BANDS[i],
                overlap: overlap(&map_sets(&tied_exact, |c| self.near[i][c])),
                min_pairwise_similarity: self.near_groups[i]
                    .iter()
                    .map(|g| g.min_pairwise_similarity)
                    .reduce(f64::min),
            }),
            near_bundles,
        })
    }
}

/// Sparse undirected similarity graph over `classes` at the most permissive
/// band (`BANDS[3] = 0.85`). Computed once and reused across all four bands.
fn build_similarity_graph(
    partitions: &[Partition],
    classes: &[usize],
    fit_samples: u32,
) -> Vec<Vec<(usize, f64)>> {
    let n = classes.len();
    let mut adj = vec![Vec::new(); n];
    for i in 0..n {
        let pi = &partitions[classes[i]];
        for j in (i + 1)..n {
            if let Some(sim) = pi.similarity(&partitions[classes[j]], fit_samples) {
                adj[i].push((j, sim.jaccard));
                adj[j].push((i, sim.jaccard));
            }
        }
    }
    adj
}

/// Diameter-bounded, complete-linkage near-tie groups at `band`.
///
/// Every pair of exact classes assigned to the same group satisfies
/// `similarity(u, v) >= band`, preventing single-linkage chaining across
/// intermediate bridges. Nodes are ordered strictly by canonical partition
/// signature (descending degree at `band`, descending sorted neighbor
/// similarities, descending minority support, descending exact alias count,
/// then ascending canonical minority bit-pattern words) so grouping is
/// deterministic and invariant to feature names, row order, complementation,
/// and `off_sample`. Only the prespecified tied classes incur this cost.
fn near_groups(
    partitions: &[Partition],
    classes: &[usize],
    adj_85: &[Vec<(usize, f64)>],
    band: f64,
    fit: &Bits,
    fit_samples: u32,
) -> (BTreeMap<usize, usize>, Vec<NearGroupMeta>) {
    let n = classes.len();
    let adj_band: Vec<Vec<(usize, f64)>> = adj_85
        .iter()
        .map(|nbrs| {
            let mut filtered: Vec<(usize, f64)> = nbrs
                .iter()
                .copied()
                .filter(|&(_, sim)| sim >= band)
                .collect();
            filtered.sort_unstable_by_key(|&(j, _)| j);
            filtered
        })
        .collect();

    struct NodeKey {
        local_idx: usize,
        deg: usize,
        sim_profile: Vec<u64>,
        minority_count: u32,
        alias_count: usize,
        canonical_words: Vec<u64>,
    }

    let mut keys: Vec<NodeKey> = Vec::new();
    for (i, nbrs) in adj_band.iter().enumerate() {
        if nbrs.is_empty() {
            continue;
        }
        let p = &partitions[classes[i]];
        let mut sim_profile: Vec<u64> = nbrs.iter().map(|&(_, s)| s.to_bits()).collect();
        sim_profile.sort_unstable_by(|a, b| b.cmp(a));
        keys.push(NodeKey {
            local_idx: i,
            deg: nbrs.len(),
            sim_profile,
            minority_count: p.count.min(fit_samples - p.count),
            alias_count: p.rows.len(),
            canonical_words: p.canonical_minority_words(fit, fit_samples),
        });
    }
    keys.sort_unstable_by(|a, b| {
        b.deg
            .cmp(&a.deg)
            .then_with(|| b.sim_profile.cmp(&a.sim_profile))
            .then_with(|| b.minority_count.cmp(&a.minority_count))
            .then_with(|| b.alias_count.cmp(&a.alias_count))
            .then_with(|| a.canonical_words.cmp(&b.canonical_words))
    });

    let mut groups: Vec<NearGroupMeta> = Vec::new();
    let mut group_local_members: Vec<Vec<usize>> = Vec::new();
    let mut group_of: Vec<Option<usize>> = vec![None; n];
    let mut cand_groups: Vec<usize> = Vec::new();

    for key in &keys {
        let u = key.local_idx;
        cand_groups.clear();
        for &(v, _) in &adj_band[u] {
            if let Some(gid) = group_of[v] {
                cand_groups.push(gid);
            }
        }
        cand_groups.sort_unstable();
        cand_groups.dedup();

        // Pick the eligible complete-linkage group with highest average
        // similarity to `u`, tie-breaking by highest resulting minimum pairwise
        // similarity and then smallest canonical group index.
        let mut best: Option<(usize, f64, f64)> = None;
        for &gid in &cand_groups {
            let members = &group_local_members[gid];
            let mut sum_sim = 0.0_f64;
            let mut min_to_u = 1.0_f64;
            let mut all_ok = true;
            for &v in members {
                if let Ok(pos) = adj_band[u].binary_search_by_key(&v, |&(nbr, _)| nbr) {
                    let s = adj_band[u][pos].1;
                    sum_sim += s;
                    if s < min_to_u {
                        min_to_u = s;
                    }
                } else {
                    all_ok = false;
                    break;
                }
            }
            if !all_ok {
                continue;
            }
            let avg_sim = sum_sim / members.len() as f64;
            let new_min_sim = groups[gid].min_pairwise_similarity.min(min_to_u);
            let is_better = match best {
                None => true,
                Some((_, best_avg, best_min)) => match avg_sim.total_cmp(&best_avg) {
                    Ordering::Greater => true,
                    Ordering::Less => false,
                    Ordering::Equal => new_min_sim.total_cmp(&best_min).is_gt(),
                },
            };
            if is_better {
                best = Some((gid, avg_sim, new_min_sim));
            }
        }

        if let Some((gid, _, new_min_sim)) = best {
            group_local_members[gid].push(u);
            groups[gid].classes.push(classes[u]);
            groups[gid].min_pairwise_similarity = new_min_sim;
            group_of[u] = Some(gid);
        } else {
            let gid = groups.len();
            group_local_members.push(vec![u]);
            groups.push(NearGroupMeta {
                classes: vec![classes[u]],
                min_pairwise_similarity: 1.0,
            });
            group_of[u] = Some(gid);
        }
    }

    // Isolated nodes (degree 0 at `band`) form singleton groups with unit
    // pairwise similarity.
    for (slot, &c) in group_of.iter_mut().zip(classes) {
        if slot.is_none() {
            let gid = groups.len();
            groups.push(NearGroupMeta {
                classes: vec![c],
                min_pairwise_similarity: 1.0,
            });
            *slot = Some(gid);
        }
    }

    let mut assignment = BTreeMap::new();
    for (&c, &gid) in classes.iter().zip(&group_of) {
        assignment.insert(c, gid.expect("every tied class assigned"));
    }
    (assignment, groups)
}

fn map_sets<T, U: Ord>(sets: &[BTreeSet<T>], key: impl Fn(&T) -> U) -> Vec<BTreeSet<U>> {
    sets.iter().map(|s| s.iter().map(&key).collect()).collect()
}

fn overlap<T: Ord>(sets: &[BTreeSet<T>]) -> Overlap {
    let mut sum = 0.0;
    let mut defined_pairs = 0;
    let mut both_empty_pairs = 0;
    for (i, a) in sets.iter().enumerate() {
        for b in &sets[..i] {
            let common = a.intersection(b).count();
            let union = a.len() - common + b.len();
            if union == 0 {
                both_empty_pairs += 1;
            } else {
                sum += common as f64 / union as f64;
                defined_pairs += 1;
            }
        }
    }
    Overlap {
        mean: (defined_pairs != 0).then(|| sum / defined_pairs as f64),
        possible_pairs: defined_pairs + both_empty_pairs,
        defined_pairs,
        both_empty_pairs,
        empty_displays: sets.iter().filter(|s| s.is_empty()).count(),
    }
}

/// Counts accompany the unrounded active-set ratio.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Similarity {
    pub intersection: u32,
    pub union: u32,
    pub jaccard: f64,
}

/// Each near partition appears once, with every name it represents.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NearPeer {
    pub members: Vec<String>,
    pub similarity: Similarity,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Neighborhood {
    pub band: f64,
    /// Number of other names in range, excluding exact aliases.
    pub peers: usize,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct FeatureBundle {
    /// All exact aliases, including the selected name, sorted by name.
    pub members: Vec<String>,
    pub active_samples: u32,
    /// Uniqueness among the supplied, varying columns at the stated band.
    /// This says nothing about causal identification.
    pub identifiable_single_feature: bool,
    pub near_peers: Vec<NearPeer>,
    pub neighborhoods: [Neighborhood; 4],
}

#[derive(Debug, PartialEq, Serialize)]
pub struct Display {
    pub names: Vec<String>,
    /// Named rows outside the prespecified tied universe.
    pub unrelated_names: usize,
}

#[derive(Debug, PartialEq, Serialize)]
pub struct Overlap {
    /// Unweighted mean over defined unordered pairs, null if there are none.
    pub mean: Option<f64>,
    pub defined_pairs: usize,
    pub possible_pairs: usize,
    pub both_empty_pairs: usize,
    pub empty_displays: usize,
}

/// One complete-linkage near-tie group at a given band, restricted to exact
/// classes in the prespecified tied universe. Every pair of member partitions
/// in the group has minority-side Jaccard similarity at least the band
/// threshold.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NearBundle {
    /// All feature names in this near group, sorted lexically.
    pub members: Vec<String>,
    /// Number of distinct exact equivalence classes in this near group.
    pub exact_classes: usize,
    /// Minimum pairwise minority-side Jaccard similarity among exact classes
    /// in this group (1.0 for a single exact class, and >= band otherwise).
    #[serde(default)]
    pub min_pairwise_similarity: f64,
}

#[derive(Debug, PartialEq, Serialize)]
pub struct BandOverlap {
    pub band: f64,
    pub overlap: Overlap,
    /// Minimum pairwise similarity across all complete-linkage near groups
    /// formed at this band (1.0 when all groups are singletons, >= band when
    /// any distinct exact classes merge, and None when the tied universe is
    /// empty).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_pairwise_similarity: Option<f64>,
}

#[derive(Debug, PartialEq, Serialize)]
pub struct BundleReport {
    pub fit_samples: u32,
    pub off_sample: usize,
    pub feature_count: usize,
    pub identifiability_band: f64,
    pub tied_universe: Vec<String>,
    pub displays: Vec<Display>,
    pub exact_bundles: Vec<FeatureBundle>,
    pub all_named_raw_jaccard: Overlap,
    pub all_named_exact_bundle_jaccard: Overlap,
    pub tied_only_raw_jaccard: Overlap,
    pub tied_only_exact_bundle_jaccard: Overlap,
    /// Restricted to the same tied universe at every band.
    pub near_bundle_jaccard: [BandOverlap; 4],
    /// Complete-linkage near-tie groups touched by the restricted displays at
    /// `identifiability_band`, each exposing its exact `min_pairwise_similarity`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub near_bundles: Vec<NearBundle>,
}

impl BundleReport {
    /// R2's restricted equivalence-bundle reading.
    pub fn equivalence_bundle_jaccard(&self) -> &Overlap {
        &self.tied_only_exact_bundle_jaccard
    }

    /// The joint numeric screen. Even a passing overlap cannot validate
    /// the content of the displayed lists against an unknown truth set.
    pub fn primary_means_above_085(&self) -> bool {
        [
            &self.all_named_raw_jaccard,
            &self.all_named_exact_bundle_jaccard,
            &self.tied_only_exact_bundle_jaccard,
        ]
        .iter()
        .all(|s| s.defined_pairs == s.possible_pairs && s.mean.is_some_and(|m| m > 0.85))
    }
}

/// Totals over the supplied fit traces, not a mean of per-fit fractions.
#[derive(Debug, PartialEq, Serialize)]
pub struct SplitTieSummary {
    pub basis: TieBasis,
    pub fits: usize,
    pub splits: u64,
    pub tied_splits: u64,
    pub tied_fraction: Option<f64>,
}

fn split_ties(
    traces: &[TraceSplits],
    learner: &str,
    rule: TieRule,
) -> Result<Option<SplitTieSummary>> {
    let mut fits = 0;
    let mut splits = 0_u64;
    let mut tied_splits = 0_u64;
    let basis = if learner == "gbt" {
        TieBasis::SamePartition
    } else {
        TieBasis::BestExactGain
    };
    for t in traces
        .iter()
        .filter(|t| t.learner == learner && t.rule == rule)
    {
        let c = t.split_ties;
        ensure!(
            c.basis == basis && c.tied_splits <= c.splits,
            "invalid {learner} split counts"
        );
        fits += 1;
        splits = splits
            .checked_add(c.splits)
            .context("split count overflow")?;
        tied_splits += c.tied_splits;
    }
    Ok((fits != 0).then(|| SplitTieSummary {
        basis,
        fits,
        splits,
        tied_splits,
        tied_fraction: (splits > 0).then(|| tied_splits as f64 / splits as f64),
    }))
}

#[derive(Debug, Serialize)]
pub struct LearnerSensitivity {
    pub learner: &'static str,
    pub original_balanced_accuracy: f64,
    pub exact_balanced_accuracy: f64,
    pub change: f64,
    /// Null for a learner without split searches or a missing trace.
    pub original_split_ties: Option<SplitTieSummary>,
    pub exact_split_ties: Option<SplitTieSummary>,
}

#[derive(Debug, Serialize)]
pub struct TieSensitivitySummary {
    pub scheme: String,
    pub learners: Vec<LearnerSensitivity>,
    pub original_winner: &'static str,
    pub exact_winner: &'static str,
    pub original_margin: f64,
    pub exact_margin: f64,
    pub winner_changed: bool,
    pub margin_narrowed: bool,
    /// Largest absolute balanced-accuracy change on the frozen roster.
    pub tie_effect: f64,
    pub tie_effect_at_least_gap: bool,
    pub withhold_decisive_winner: bool,
}

fn scores(split: &SplitResult) -> Result<[f64; LEARNERS.len()]> {
    ensure!(
        split.unavailable_reason.is_none() && split.learners.len() == LEARNERS.len(),
        "expected one scored row per learner"
    );
    let mut scores = [0.0; LEARNERS.len()];
    for (index, learner) in LEARNERS.iter().enumerate() {
        let metrics = split
            .learners
            .iter()
            .find(|r| r.learner == *learner)
            .and_then(|r| r.metrics.as_ref())
            .with_context(|| format!("missing metrics for {learner}"))?;
        ensure!(
            metrics.n == split.test_fold.len() && (0.0..=1.0).contains(&metrics.balanced_accuracy),
            "unmatched or invalid balanced accuracy for {learner}"
        );
        scores[index] = metrics.balanced_accuracy;
    }
    Ok(scores)
}

/// The release's max_by awards a tie to the later learner in pipeline
/// order. Take the last of a stable ascending sort to do the same here.
fn winner(scores: &[f64; LEARNERS.len()]) -> (&'static str, f64) {
    let mut ranks: [usize; LEARNERS.len()] = std::array::from_fn(|i| i);
    ranks.sort_by(|&a, &b| scores[a].total_cmp(&scores[b]));
    let n = ranks.len();
    let best = ranks[n - 1];
    (LEARNERS[best], scores[best] - scores[ranks[n - 2]])
}

/// Compare already-scored Float and Exact results from the same inputs
/// and draws. This checks the split plan and roster. The caller must keep
/// sample identities and all other settings fixed. Trace counts cover
/// *all supplied fits* per rule, including any tuning fits, not just
/// retained trees. Pass an empty slice when counts were not measured.
pub fn tie_sensitivity_summary(
    original: &SplitResult,
    exact: &SplitResult,
    traces: &[TraceSplits],
) -> Result<TieSensitivitySummary> {
    ensure!(
        original.scheme == exact.scheme
            && original.folds == exact.folds
            && original.n_groups == exact.n_groups
            && original.folds >= 2
            && original.test_fold == exact.test_fold
            && original.test_fold.iter().all(|&i| i < original.folds)
            && original.test_fold.iter().collect::<BTreeSet<_>>().len() == original.folds,
        "tie comparison requires matching nonempty folds"
    );
    ensure!(
        traces.iter().all(|t| matches!(
            (t.learner.as_str(), t.objective.as_deref()),
            ("cart" | "rf", None) | ("gbt", Some("logistic"))
        )),
        "expected binary tree traces"
    );
    let a = scores(original)?;
    let b = scores(exact)?;
    let (original_winner, original_margin) = winner(&a);
    let (exact_winner, exact_margin) = winner(&b);
    let learners = LEARNERS
        .into_iter()
        .enumerate()
        .map(|(i, learner)| {
            Ok(LearnerSensitivity {
                learner,
                original_balanced_accuracy: a[i],
                exact_balanced_accuracy: b[i],
                change: b[i] - a[i],
                original_split_ties: split_ties(traces, learner, TieRule::Float)?,
                exact_split_ties: split_ties(traces, learner, TieRule::Exact)?,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let tie_effect = learners.iter().map(|l| l.change.abs()).fold(0.0, f64::max);
    let winner_changed = original_winner != exact_winner;
    let tie_effect_at_least_gap = tie_effect > 0.0 && tie_effect >= original_margin;
    Ok(TieSensitivitySummary {
        scheme: original.scheme.clone(),
        learners,
        original_winner,
        exact_winner,
        original_margin,
        exact_margin,
        winner_changed,
        margin_narrowed: exact_margin < original_margin,
        tie_effect,
        tie_effect_at_least_gap,
        withhold_decisive_winner: winner_changed
            || tie_effect_at_least_gap
            || original_margin == 0.0
            || exact_margin == 0.0,
    })
}

pub mod cli;

pub use cli::{
    BundleReportSpec, DEFAULT_BAND, DRAWN_SCHEMES, DatasetBundleReport, FORMAT, LearnBundleConfig,
    LearnBundleGuard, LearnerDisplaysSpec, PreparedDictionaryInputs, STANDALONE_FORMAT,
    StandaloneBundleReport, StandaloneLearnerBundles, TIED_UNIVERSE_CAP, TieSensitivitySpec,
    assigned_file_name, dataset_feature_names, enabled, file_name, install_learn_config,
    is_exact_twin_filter_active, learn_config, outputs_exist_drawn, outputs_exist_drawn_matching,
    prespecified_tied_universe, remove_assigned_output, remove_dataset_outputs,
    remove_dataset_outputs_for, remove_dataset_outputs_for_seed, run_standalone,
    run_standalone_spec, set_active_seed, validate_band, write_assigned_report,
    write_drawn_reports,
};

#[cfg(test)]
mod tests;
