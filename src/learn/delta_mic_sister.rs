//! Quantitative MIC differences between sister clades, tested across the
//! independent origins of a feature.
//!
//! The input is a rooted binary tree, a feature x sample bit matrix, and one
//! interval-censored log2 MIC reading per sample, each filed under a tree tip.
//! A tip may hold one sample or several isolates of one clone. The steps:
//!
//! 1. Samples whose genotype disagrees with their place in the tree are
//!    dropped. A tip left without samples is cut out of the tree. Nothing is
//!    ever moved to another place in the tree.
//! 2. Readings that disagree with the rest of their tip are weighted down,
//!    and one assay standard deviation is fitted over all tips by
//!    interval-censored maximum likelihood.
//! 3. Fitch parsimony places each feature's gains and losses on the tree.
//!    Each gain or loss is one origin, and its contrast is the censored-normal
//!    mean of the carrier tips minus that of the non-carrier tips in the
//!    sister clade.
//! 4. A feature with at least `min_origins` contrasts gets a two-sided Student
//!    t test over its contrasts with k - 1 degrees of freedom. The origin is
//!    the unit: isolates inside an origin never count as separate evidence.
//! 5. A significant feature is reported with every feature that separates the
//!    same carrier and non-carrier tips at all of its origins. A feature with
//!    one origin cannot be tested and is listed apart with its bundle.
//!
//! Limits measured on the prototypes: a second feature that shares most of a
//! causal feature's origins can also be called, and a lab that reads only the
//! carrier clades produces the same data as a real effect. The report flags
//! the second case when lab ids are given.

use crate::bits::{self, BitMatrix, Bits};
use crate::curate::{Censor, Mic};
use crate::intervals::beta_cdf;
use crate::learn::phylogeny::{self, DistanceMetric};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

/// Name and version of the report layout.
pub const CONTRACT: &str = "grm-delta-mic-sister-v1";

/// Scale from a median absolute deviation to a normal standard deviation.
const MAD_TO_SD: f64 = 1.4826;
/// Lowest assay standard deviation the fit will return, in dilutions. With
/// one-dilution intervals a smaller value cannot be told from this one.
const MIN_SIGMA: f64 = 0.25;
/// Highest assay standard deviation the fit will return, in dilutions.
const MAX_SIGMA: f64 = 3.0;
/// Spread of a gross error around its tip, in dilutions: wide enough to
/// cover a sample swap or a reading several wells off.
const GROSS_ERROR_SD: f64 = 4.5;
/// Passes of the reading fit: weights, then tip means, then the standard
/// deviation. The count is fixed so that a run always does the same work.
const FIT_PASSES: usize = 10;
/// Residual degrees of freedom the assay standard deviation needs before it
/// is fitted instead of taken from the configuration.
const MIN_RESIDUAL_DF: f64 = 8.0;
/// Other tips a sample is compared with in the tree, when that many exist.
const TREE_NEIGHBORS: usize = 3;
/// Minimum carrier-tip Jaccard overlap for tagging a weaker declared finding
/// as co-occurring with a stronger declared finding.
const CO_OCCUR_JACCARD: f64 = 0.70;
/// Minimum fraction of a weaker declared finding's contrast carrier tips
/// covered by a stronger declared finding across shared origin subtrees.
const CO_OCCUR_COVERAGE: f64 = 0.80;

/// A log2 MIC known to lie in `(lo, hi]`. `lo` is `-inf` for a reading at or
/// below the lowest well and `hi` is `+inf` for growth in the highest well.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct MicInterval {
    pub lo: f64,
    pub hi: f64,
}

impl MicInterval {
    /// Builds a validated interval `(lo, hi]` with `lo < hi` and at least one
    /// finite endpoint.
    pub fn new(lo: f64, hi: f64) -> Result<Self> {
        let interval = MicInterval { lo, hi };
        ensure!(
            interval.is_valid(),
            "invalid MIC interval ({lo}, {hi}]: requires lo < hi with at least one finite bound"
        );
        Ok(interval)
    }

    /// Bridges a curated two-fold dilution [`Mic`] (`log2` step `v`, `0 = 1 mg/L`)
    /// into the half-open log2 MIC interval `(lo, hi]` used by this module:
    ///
    /// - [`Censor::Exact`] at step `v`: `(v - 1.0, v]` (growth at `2^(v-1)`,
    ///   inhibited at `2^v`; consistent with `curate::call_from_mic`,
    ///   `micplan::decides`, and `delta_mic_sister`'s broth-dilution model).
    /// - [`Censor::AtMost`] at step `v`: `(-inf, v]` (inhibited at or below the
    ///   lowest tested well `2^v`).
    /// - [`Censor::Above`] at step `v`: `(v, +inf)` (growth in the highest
    ///   tested well `2^v`).
    ///
    /// Note on `micplan` / `gbt::Objective::AftInterval` bin convention:
    /// `learn::mic_interval_bounds` and `AftInterval` center rounded dilution
    /// bins at `[v - 0.5, v + 0.5]` (`AtMost`: `(-inf, v + 0.5]`, `Above`:
    /// `(v + 0.5, +inf)`) so absolute log2 MIC point predictions align with
    /// integer step `v`. That convention is a uniform `+0.5` shift of `(lo, hi]`
    /// across all three censoring modes; because every sister-clade ΔMIC
    /// contrast takes `mu(carriers) - mu(non-carriers)`, all contrasts,
    /// variances, `sigma_log2`, `t_stat`, and `p_value` are invariant to this
    /// constant offset.
    pub fn from_mic(mic: Mic) -> Self {
        let v = f64::from(mic.log2);
        match mic.censor {
            Censor::Exact => MicInterval { lo: v - 1.0, hi: v },
            Censor::AtMost => MicInterval {
                lo: f64::NEG_INFINITY,
                hi: v,
            },
            Censor::Above => MicInterval {
                lo: v,
                hi: f64::INFINITY,
            },
        }
    }

    fn is_valid(&self) -> bool {
        self.lo < self.hi && (self.lo.is_finite() || self.hi.is_finite())
    }

    /// The midpoint, or the finite bound of a censored reading.
    fn reference(&self) -> f64 {
        match (self.lo.is_finite(), self.hi.is_finite()) {
            (true, true) => 0.5 * (self.lo + self.hi),
            (true, false) => self.lo,
            _ => self.hi,
        }
    }
}

impl From<Mic> for MicInterval {
    fn from(mic: Mic) -> Self {
        Self::from_mic(mic)
    }
}

/// One sample: the tip it is filed under, its reading, and what is known
/// about how it was read. Sample `i` is column `i` of the feature matrix.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct MicObservation {
    pub tip: usize,
    pub mic: MicInterval,
    /// A second plate of the same sample.
    pub rep2: Option<MicInterval>,
    /// The lab that read the sample.
    pub lab_id: Option<u32>,
}

/// Whether a feature appears or disappears at an origin.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum OriginKind {
    Gain,
    Loss,
}

/// One Fitch state change: `node` differs from its parent.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct Origin {
    pub node: usize,
    pub kind: OriginKind,
}

/// A rooted binary tree. Tips are nodes `0..n_tips` and internal nodes are
/// `n_tips..2 * n_tips - 1`.
#[derive(Clone, Debug)]
pub struct PhylogenyTree {
    n_tips: usize,
    parent: Vec<Option<usize>>,
    /// Children of internal node `n_tips + i`.
    children: Vec<[usize; 2]>,
    root: usize,
    /// Every node after its children.
    postorder: Vec<usize>,
    /// Index of each node in `postorder`.
    postorder_rank: Vec<usize>,
    /// Tips in depth-first order, so every clade is one run of it.
    tip_order: Vec<usize>,
    /// The run of `tip_order` under each node.
    span: Vec<(usize, usize)>,
}

impl PhylogenyTree {
    /// The balanced tree over a power-of-two number of tips: tips `2i` and
    /// `2i + 1` are sisters, then pairs of pairs, up to the root.
    pub fn balanced(n_tips: usize) -> Result<Self> {
        ensure!(
            n_tips >= 2 && n_tips.is_power_of_two(),
            "a balanced tree needs a power-of-two tip count of at least 2, got {n_tips}"
        );
        let mut parent = vec![None; 2 * n_tips - 1];
        let (mut start, mut width) = (0, n_tips);
        while width > 1 {
            for i in 0..width {
                parent[start + i] = Some(start + width + i / 2);
            }
            start += width;
            width /= 2;
        }
        Self::from_parents(n_tips, &parent)
    }

    /// Any binary tree, from one parent per node. Exactly one node, the
    /// root, has no parent, and every internal node has two children.
    pub fn from_parents(n_tips: usize, parents: &[Option<usize>]) -> Result<Self> {
        ensure!(n_tips >= 2, "a tree needs at least 2 tips, got {n_tips}");
        let n_nodes = 2 * n_tips - 1;
        ensure!(
            parents.len() == n_nodes,
            "a binary tree over {n_tips} tips has {n_nodes} nodes, got {} parents",
            parents.len()
        );
        let mut children = vec![[usize::MAX; 2]; n_tips - 1];
        let mut root = None;
        for (node, parent) in parents.iter().enumerate() {
            let Some(parent) = *parent else {
                ensure!(root.is_none(), "the tree has more than one root");
                root = Some(node);
                continue;
            };
            ensure!(
                (n_tips..n_nodes).contains(&parent),
                "node {node} has parent {parent}, which is not an internal node"
            );
            let slots = &mut children[parent - n_tips];
            let slot = slots
                .iter_mut()
                .find(|slot| **slot == usize::MAX)
                .with_context(|| format!("node {parent} has more than two children"))?;
            *slot = node;
        }
        let root = root.context("the tree has no root")?;
        ensure!(root >= n_tips, "the root must be an internal node");
        ensure!(
            children.iter().all(|pair| pair[1] != usize::MAX),
            "every internal node needs two children"
        );

        let mut postorder = Vec::with_capacity(n_nodes);
        let mut tip_order = Vec::with_capacity(n_tips);
        let mut span = vec![(0, 0); n_nodes];
        let mut stack = vec![(root, false)];
        while let Some((node, children_done)) = stack.pop() {
            if node < n_tips {
                span[node] = (tip_order.len(), tip_order.len() + 1);
                tip_order.push(node);
                postorder.push(node);
            } else if children_done {
                let [left, right] = children[node - n_tips];
                span[node] = (span[left].0, span[right].1);
                postorder.push(node);
            } else {
                let [left, right] = children[node - n_tips];
                stack.push((node, true));
                stack.push((right, false));
                stack.push((left, false));
            }
        }
        ensure!(
            postorder.len() == n_nodes,
            "the parents do not connect every node to the root"
        );
        let mut postorder_rank = vec![0usize; n_nodes];
        for (rank, &node) in postorder.iter().enumerate() {
            postorder_rank[node] = rank;
        }
        Ok(PhylogenyTree {
            n_tips,
            parent: parents.to_vec(),
            children,
            root,
            postorder,
            postorder_rank,
            tip_order,
            span,
        })
    }

    pub fn n_tips(&self) -> usize {
        self.n_tips
    }

    /// The other child of `node`'s parent, or `None` at the root.
    pub fn sibling(&self, node: usize) -> Option<usize> {
        let [left, right] = self.children[self.parent[node]? - self.n_tips];
        Some(if left == node { right } else { left })
    }

    /// The tips in the clade under `node`.
    pub fn tips_under(&self, node: usize) -> &[usize] {
        let (start, end) = self.span[node];
        &self.tip_order[start..end]
    }

    fn fitch_origins_with(&self, is_carrier: impl Fn(usize) -> bool) -> Vec<Origin> {
        const ABSENT: u8 = 1;
        const PRESENT: u8 = 2;
        let mut allowed = vec![0u8; self.parent.len()];
        for &node in &self.postorder {
            allowed[node] = if node < self.n_tips {
                if is_carrier(node) { PRESENT } else { ABSENT }
            } else {
                let [left, right] = self.children[node - self.n_tips];
                let both = allowed[left] & allowed[right];
                if both != 0 {
                    both
                } else {
                    allowed[left] | allowed[right]
                }
            };
        }
        let mut present = vec![false; self.parent.len()];
        for &node in self.postorder.iter().rev() {
            present[node] = match self.parent[node] {
                None => allowed[node] == PRESENT,
                Some(parent) => {
                    let inherited = if present[parent] { PRESENT } else { ABSENT };
                    if allowed[node] & inherited != 0 {
                        present[parent]
                    } else {
                        allowed[node] == PRESENT
                    }
                }
            };
        }
        (0..self.parent.len())
            .filter(|&node| node != self.root)
            .filter_map(|node| {
                let parent = self.parent[node]?;
                (present[node] != present[parent]).then_some(Origin {
                    node,
                    kind: if present[node] {
                        OriginKind::Gain
                    } else {
                        OriginKind::Loss
                    },
                })
            })
            .collect()
    }

    /// The gains and losses of a feature under Fitch parsimony, in node
    /// order. `carrier[t]` says whether tip `t` has the feature. Where
    /// presence and absence cost the same, a node takes its parent's state,
    /// and the root is absent.
    pub fn fitch_origins(&self, carrier: &[bool]) -> Vec<Origin> {
        self.fitch_origins_with(|tip| carrier[tip])
    }

    /// Bit-packed variant of [`PhylogenyTree::fitch_origins`] backed by a
    /// [`Bits`] mask over tips.
    pub fn fitch_origins_bits(&self, carrier: &Bits) -> Vec<Origin> {
        assert!(
            carrier.len() >= self.n_tips,
            "carrier bitset has {} tips, tree has {}",
            carrier.len(),
            self.n_tips
        );
        self.fitch_origins_with(|tip| carrier.contains(tip))
    }

    #[cfg(test)]
    fn sides_with(
        &self,
        origin: Origin,
        is_carrier: impl Fn(usize) -> bool,
    ) -> Option<(Vec<usize>, Vec<usize>)> {
        let sister = self.sibling(origin.node)?;
        let (with, without) = match origin.kind {
            OriginKind::Gain => (origin.node, sister),
            OriginKind::Loss => (sister, origin.node),
        };
        let pick = |node: usize, state: bool| -> Vec<usize> {
            let mut tips: Vec<usize> = self
                .tips_under(node)
                .iter()
                .copied()
                .filter(|&tip| is_carrier(tip) == state)
                .collect();
            tips.sort_unstable();
            tips
        };
        let (carriers, controls) = (pick(with, true), pick(without, false));
        (!carriers.is_empty() && !controls.is_empty()).then_some((carriers, controls))
    }

    /// The two sides of an origin's contrast: the carrier tips and the
    /// non-carrier tips, one side under the origin and one under its sister,
    /// each in tip order.
    #[cfg(test)]
    fn sides(&self, origin: Origin, carrier: &[bool]) -> Option<(Vec<usize>, Vec<usize>)> {
        self.sides_with(origin, |tip| carrier[tip])
    }

    /// Bit-packed variant of `sides` backed by a [`Bits`] mask over tips.
    #[cfg(test)]
    fn sides_bits(&self, origin: Origin, carrier: &Bits) -> Option<(Vec<usize>, Vec<usize>)> {
        assert!(
            carrier.len() >= self.n_tips,
            "carrier bitset has {} tips, tree has {}",
            carrier.len(),
            self.n_tips
        );
        self.sides_with(origin, |tip| carrier.contains(tip))
    }

    /// Tip-disjoint carrier and control sides across a feature's Fitch origins.
    ///
    /// Origins are processed bottom-up in post-order of each origin's parent
    /// clade (deepest and smallest contrast clades first) while maintaining a
    /// per-feature `used_tip` mask. Each origin may only draw unclaimed carrier
    /// tips from its carrier subtree and unclaimed non-carrier tips from its
    /// sister clade. Once an origin has at least one carrier tip and one
    /// control tip, every tip used in that contrast is marked used so no
    /// enclosing ancestor origin can reuse it.
    fn disjoint_sides_for_origins(
        &self,
        mut origins: Vec<Origin>,
        is_carrier: impl Fn(usize) -> bool,
    ) -> Vec<(Origin, Vec<usize>, Vec<usize>)> {
        origins.sort_by_key(|origin| {
            let parent_rank =
                self.parent[origin.node].map_or(usize::MAX, |parent| self.postorder_rank[parent]);
            (parent_rank, self.tips_under(origin.node).len(), origin.node)
        });
        let mut used_tip = vec![false; self.n_tips];
        let mut out = Vec::with_capacity(origins.len());
        for origin in origins {
            let Some(sister) = self.sibling(origin.node) else {
                continue;
            };
            let (with_node, without_node) = match origin.kind {
                OriginKind::Gain => (origin.node, sister),
                OriginKind::Loss => (sister, origin.node),
            };
            let pick = |node: usize, state: bool| -> Vec<usize> {
                let mut tips: Vec<usize> = self
                    .tips_under(node)
                    .iter()
                    .copied()
                    .filter(|&tip| !used_tip[tip] && is_carrier(tip) == state)
                    .collect();
                tips.sort_unstable();
                tips
            };
            let carriers = pick(with_node, true);
            let controls = pick(without_node, false);
            if !carriers.is_empty() && !controls.is_empty() {
                for &tip in &carriers {
                    used_tip[tip] = true;
                }
                for &tip in &controls {
                    used_tip[tip] = true;
                }
                out.push((origin, carriers, controls));
            }
        }
        out
    }

    /// Tip-disjoint origin sides backed by a [`Bits`] mask over tips.
    #[cfg(test)]
    fn disjoint_origin_sides_bits(&self, carrier: &Bits) -> Vec<(Origin, Vec<usize>, Vec<usize>)> {
        let origins = self.fitch_origins_bits(carrier);
        self.disjoint_sides_for_origins(origins, |tip| carrier.contains(tip))
    }

    /// The tree with only the tips where `keep` is true. A node left with
    /// one child is replaced by that child. Returns the new tree and, for
    /// each old tip, its new index.
    pub fn restrict(&self, keep: &[bool]) -> Result<(PhylogenyTree, Vec<Option<usize>>)> {
        ensure!(
            keep.len() == self.n_tips,
            "expected {} keep flags, got {}",
            self.n_tips,
            keep.len()
        );
        let n_kept = keep.iter().filter(|&&k| k).count();
        ensure!(
            n_kept >= 2,
            "a tree needs at least 2 tips, {n_kept} are kept"
        );
        let mut new_id: Vec<Option<usize>> = vec![None; self.parent.len()];
        let mut next = 0;
        for (tip, &kept) in keep.iter().enumerate() {
            if kept {
                new_id[tip] = Some(next);
                next += 1;
            }
        }
        let mut parents = vec![None; 2 * n_kept - 1];
        for &node in &self.postorder {
            if node < self.n_tips {
                continue;
            }
            let [left, right] = self.children[node - self.n_tips];
            new_id[node] = match (new_id[left], new_id[right]) {
                (Some(left), Some(right)) => {
                    parents[left] = Some(next);
                    parents[right] = Some(next);
                    next += 1;
                    Some(next - 1)
                }
                (only, None) | (None, only) => only,
            };
        }
        new_id.truncate(self.n_tips);
        Ok((Self::from_parents(n_kept, &parents)?, new_id))
    }
}

/// How p-values are held to `alpha` over the tested features.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum MultipleTesting {
    /// Family-wise error: p times the number of tests is at most alpha.
    Bonferroni,
    /// False discovery rate, by the step-up rule.
    BenjaminiHochberg,
}

/// Settings of one analysis. The analysis draws no random numbers, so there
/// is no seed: the same input always gives the same report.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct DeltaMicConfig {
    /// Fewest origin contrasts a feature needs to be tested. At least 2.
    pub min_origins: usize,
    pub alpha: f64,
    pub multiple_testing: MultipleTesting,
    /// Weight down readings that disagree with the rest of their tip.
    pub robust_weighting: bool,
    /// Drop samples whose genotype disagrees with their place in the tree.
    pub enable_outlier_pruning: bool,
    /// A sample is dropped when its nearest genome in the tree around it is
    /// this many robust standard deviations farther than its nearest genome
    /// anywhere. The scale is never below one feature.
    pub prune_z: f64,
    /// Assay standard deviation in dilutions. The fit starts from it, and
    /// it is used as is when too few tips have repeat readings to fit one.
    pub assay_sd_log2: f64,
}

impl Default for DeltaMicConfig {
    fn default() -> Self {
        DeltaMicConfig {
            min_origins: 2,
            alpha: 0.05,
            multiple_testing: MultipleTesting::BenjaminiHochberg,
            robust_weighting: true,
            enable_outlier_pruning: true,
            prune_z: 3.0,
            assay_sd_log2: 0.5,
        }
    }
}

impl DeltaMicConfig {
    fn validate(&self) -> Result<()> {
        ensure!(self.min_origins >= 2, "min_origins must be at least 2");
        ensure!(
            self.alpha > 0.0 && self.alpha < 1.0,
            "alpha must be between 0 and 1"
        );
        ensure!(self.prune_z > 0.0, "prune_z must be positive");
        ensure!(
            self.assay_sd_log2.is_finite() && self.assay_sd_log2 >= MIN_SIGMA,
            "assay_sd_log2 must be at least {MIN_SIGMA}"
        );
        Ok(())
    }
}

/// The sign of a MIC difference: carriers above or below non-carriers.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum Direction {
    Positive,
    Negative,
}

impl Direction {
    fn of(delta: f64) -> Self {
        if delta < 0.0 {
            Direction::Negative
        } else {
            Direction::Positive
        }
    }
}

/// A feature whose MIC difference holds across its origins.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct DeltaMicFinding {
    pub feature: usize,
    /// Mean over origins of carriers minus non-carriers, in dilutions.
    pub delta_mic_log2: f64,
    /// Standard error of that mean. Its variance is the larger of the
    /// spread between origins and the mean sampling variance inside them.
    pub se: f64,
    pub t_stat: f64,
    /// Two-sided, Student t with `n_origins - 1` degrees of freedom.
    pub p_value: f64,
    /// Origin contrasts the test used.
    pub n_origins: usize,
    /// Every feature that separates the same carrier and non-carrier tips,
    /// in the same sense, at all of this feature's origins. It always
    /// includes the feature.
    pub bundle_members: Vec<usize>,
    pub bundle_size: usize,
    /// True when the bundle is this feature alone.
    pub identifiable_single_locus: bool,
    pub direction: Direction,
    /// `Some(false)` when one lab read the carriers of every origin or when
    /// the feature is lab-confounded, `Some(true)` when at least two labs
    /// read the carriers without lab confounding, `None` without observed
    /// carrier lab ids.
    pub cross_lab_replicated: Option<bool>,
    /// Number of origin contrasts averaged into `delta_mic_log2` that used a
    /// one-sided conservative plate-edge bound because at least one side lay
    /// completely off the plate.
    #[serde(default)]
    pub n_censored_bound_contrasts: usize,
    /// True when `n_censored_bound_contrasts > 0`, meaning `delta_mic_log2`
    /// averages in one-sided conservative plate-edge bounds.
    #[serde(default)]
    pub delta_mic_is_bound: bool,
    /// Stronger declared finding (larger `|t_stat|`, same direction) whose
    /// carrier tips overlap heavily with this finding (`Jaccard >= 0.70` or
    /// `>= 0.80` coverage of this finding's contrast carrier tips across shared
    /// origin subtrees). Set to the feature index string by [`analyze`] and
    /// resolved to the feature name by [`run_standalone_spec`].
    #[serde(default)]
    pub co_occurring_stronger_feature: Option<String>,
    /// Overlap score in `[0.0, 1.0]` with `co_occurring_stronger_feature`
    /// (maximum of carrier-tip Jaccard and shared-origin carrier coverage), or
    /// `0.0` when `co_occurring_stronger_feature` is `None`.
    #[serde(default)]
    pub origin_overlap_with_stronger: f64,
}

/// Features with one and the same single origin. One origin cannot be
/// tested, and nothing in the data separates the members.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SingleOriginBundle {
    pub bundle_members: Vec<usize>,
    pub bundle_size: usize,
    /// Carriers minus non-carriers at the one origin, in dilutions.
    pub delta_mic_log2: f64,
    /// Sampling error of the readings at that origin. It says nothing about
    /// how much two sister clades differ without the feature.
    pub se: f64,
    pub direction: Direction,
    /// Always false.
    pub identifiable_single_locus: bool,
}

/// A finding's MIC difference measured again on the repeat plates.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct RepeatPlateCheck {
    pub feature: usize,
    /// `None` when fewer than `min_origins` contrasts could be estimated.
    pub delta_mic_log2: Option<f64>,
    pub same_direction: bool,
}

/// What the lab ids and repeat plates say about each finding: a real shift
/// in the isolates (explanation 1) or a shift in how they were read
/// (explanation 2).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct Explanation1Vs2Summary {
    /// Findings whose carriers were read at one lab at every origin.
    pub single_lab_features: Vec<usize>,
    /// Findings whose carrier-vs-control contrast is confounded by lab
    /// assignment (either one lab read all observed carriers and none of the
    /// observed comparison clades, or at least half of lab-annotated origins
    /// compare disjoint labs without `min_origins` concordant within-lab
    /// origins). Routed to [`DeltaMicReport::lab_confounded_findings`].
    pub lab_confounded_features: Vec<usize>,
    /// Present when every kept sample has a second plate. A repeat at the
    /// same lab repeats that lab's shift, so it cannot clear a
    /// lab-confounded finding.
    pub repeat_plate: Vec<RepeatPlateCheck>,
    pub warnings: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct DeltaMicReport {
    pub contract: &'static str,
    pub findings: Vec<DeltaMicFinding>,
    /// Significant features whose carrier-vs-control contrast is confounded by
    /// laboratory assignment, separated from `findings` so callers do not treat
    /// lab artifacts as replicated biological hits.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub lab_confounded_findings: Vec<DeltaMicFinding>,
    pub single_origin_bundles: Vec<SingleOriginBundle>,
    /// Samples dropped because their genotype disagrees with their tip.
    pub pruned_samples: Vec<usize>,
    /// Tips cut from the tree because every sample on them was dropped.
    pub pruned_tips: Vec<usize>,
    /// Readings weighted under one half as gross errors inside their tip.
    pub n_downweighted_readings: usize,
    /// Assay standard deviation used, in dilutions.
    pub sigma_log2: f64,
    /// True when `sigma_log2` hits the upper cap (`MAX_SIGMA = 3.0`, within
    /// `1e-6`), flagging unusually high within-tip dispersion.
    #[serde(default)]
    pub assay_sd_at_cap: bool,
    pub n_features_tested: usize,
    /// Origin contrasts over all tested features.
    pub n_origins_tested: usize,
    /// Origins with no contrast because censoring leaves the carrier and
    /// non-carrier clades unordered (both sides off the same end of the plate,
    /// or an off-plate bound overlapping the opposite side).
    pub n_origins_saturated: usize,
    pub explanation1_vs_2_summary: Explanation1Vs2Summary,
}

/// erfc(x), by the Chebyshev fit of Numerical Recipes (3rd ed., section
/// 6.2.2). Relative error is near 1e-16 over the whole line.
fn erfc(x: f64) -> f64 {
    const COEFFICIENTS: [f64; 28] = [
        -1.302_653_719_781_709_4,
        6.419_697_923_564_902e-1,
        1.947_647_320_418_583_6e-2,
        -9.561_514_786_808_63e-3,
        -9.465_953_444_820_36e-4,
        3.668_394_978_527_61e-4,
        4.252_332_480_690_7e-5,
        -2.027_857_811_253_4e-5,
        -1.624_290_004_647e-6,
        1.303_655_835_580e-6,
        1.562_644_172_2e-8,
        -8.523_809_591_5e-8,
        6.529_054_439e-9,
        5.059_343_495e-9,
        -9.913_641_56e-10,
        -2.273_651_22e-10,
        9.646_791_1e-11,
        2.394_038e-12,
        -6.886_027e-12,
        8.944_87e-13,
        3.130_92e-13,
        -1.127_08e-13,
        3.81e-16,
        7.106e-15,
        -1.523e-15,
        -9.4e-17,
        1.21e-16,
        -2.8e-17,
    ];
    let z = x.abs();
    let value = if z.is_infinite() {
        0.0
    } else {
        let t = 2.0 / (2.0 + z);
        let ty = 4.0 * t - 2.0;
        let (mut d, mut dd) = (0.0, 0.0);
        for &c in COEFFICIENTS[1..].iter().rev() {
            let previous = d;
            d = ty * d - dd + c;
            dd = previous;
        }
        t * (-z * z + 0.5 * (COEFFICIENTS[0] + ty * d) - dd).exp()
    };
    if x >= 0.0 { value } else { 2.0 - value }
}

/// P(Z > z) for a standard normal Z.
fn upper_tail(z: f64) -> f64 {
    0.5 * erfc(z * std::f64::consts::FRAC_1_SQRT_2)
}

fn normal_pdf(z: f64) -> f64 {
    if z.is_infinite() {
        return 0.0;
    }
    (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt()
}

/// P(a < Z <= b), computed in the tail that keeps its digits.
fn interval_probability(a: f64, b: f64) -> f64 {
    if a >= 0.0 {
        upper_tail(a) - upper_tail(b)
    } else if b <= 0.0 {
        upper_tail(-b) - upper_tail(-a)
    } else {
        1.0 - upper_tail(-a) - upper_tail(b)
    }
}

/// For one reading under Normal(mu, sigma): the log probability of its
/// interval, and that log probability's first and second derivative in mu.
fn reading_terms(reading: MicInterval, mu: f64, sigma: f64) -> (f64, f64, f64) {
    let a = (reading.lo - mu) / sigma;
    let b = (reading.hi - mu) / sigma;
    let probability = interval_probability(a, b);
    if probability < 1e-280 {
        // So far in a tail that the probability underflows. The nearer edge
        // decides everything, by the normal tail's leading term.
        let edge = if a > 0.0 { a } else { b };
        let log_probability =
            -0.5 * edge * edge - (edge.abs() * (2.0 * std::f64::consts::PI).sqrt()).ln();
        return (log_probability, edge / sigma, -1.0 / (sigma * sigma));
    }
    let (pdf_a, pdf_b) = (normal_pdf(a), normal_pdf(b));
    let edge_a = if a.is_finite() { a * pdf_a } else { 0.0 };
    let edge_b = if b.is_finite() { b * pdf_b } else { 0.0 };
    let score = (pdf_a - pdf_b) / (sigma * probability);
    let curvature = (edge_a - edge_b) / (sigma * sigma * probability) - score * score;
    (probability.ln(), score, curvature)
}

/// Which way a group of readings runs off the plate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum OffPlate {
    No,
    AllBelow,
    AllAbove,
}

/// A censored-normal mean of a group of readings.
#[derive(Clone, Copy, Debug)]
struct Estimate {
    value: f64,
    /// Conservative observed plate edge for off-plate sides (`min lo` for
    /// `AllAbove`, `max hi` for `AllBelow`), or `value` when `OffPlate::No`.
    plate_edge: f64,
    variance: f64,
    off_plate: OffPlate,
}

/// One reading and its weight in the fit: the probability that it agrees
/// with the rest of its tip and is not a gross error.
type Weighted = (MicInterval, f64);

/// The weighted maximum-likelihood mean of readings that share one normal
/// distribution with known `sigma`. The log likelihood is concave in the
/// mean, so Newton steps kept inside a bracket find its one maximum.
///
/// When every reading that counts (weight of at least one half) is off the
/// same end of the plate, the likelihood has no maximum. The value returned
/// is then the mean at which that outcome has probability one half, which
/// is a bound and not an estimate.
fn censored_mean(readings: &[Weighted], sigma: f64) -> Estimate {
    let has_counted = readings.iter().any(|(_, w)| *w >= 0.5);
    let counted = || {
        readings
            .iter()
            .filter(move |(_, w)| !has_counted || *w >= 0.5)
            .map(|(r, _)| r)
    };
    let all_above = counted().all(|r| r.hi == f64::INFINITY);
    let all_below = counted().all(|r| r.lo == f64::NEG_INFINITY);
    if counted().next().is_some() && (all_above || all_below) {
        let (edge, plate_edge) = if all_above {
            (
                counted().map(|r| r.lo).fold(f64::NEG_INFINITY, f64::max),
                counted().map(|r| r.lo).fold(f64::INFINITY, f64::min),
            )
        } else {
            (
                counted().map(|r| r.hi).fold(f64::INFINITY, f64::min),
                counted().map(|r| r.hi).fold(f64::NEG_INFINITY, f64::max),
            )
        };
        let (mut low, mut high) = (edge - 10.0 * sigma, edge + 10.0 * sigma);
        for _ in 0..80 {
            let mid = 0.5 * (low + high);
            let log_probability: f64 = counted()
                .map(|r| {
                    let z = if all_above { r.lo - mid } else { mid - r.hi };
                    upper_tail(z / sigma).ln()
                })
                .sum();
            // Above the plate the outcome gets likelier as the mean rises;
            // below the plate, as it falls.
            if (log_probability < -std::f64::consts::LN_2) == all_above {
                low = mid;
            } else {
                high = mid;
            }
        }
        return Estimate {
            value: 0.5 * (low + high),
            plate_edge,
            variance: sigma * sigma,
            off_plate: if all_above {
                OffPlate::AllAbove
            } else {
                OffPlate::AllBelow
            },
        };
    }
    let finite = || {
        readings
            .iter()
            .flat_map(|(r, _)| [r.lo, r.hi])
            .filter(|bound| bound.is_finite())
    };
    let mut low = finite().fold(f64::INFINITY, f64::min) - 12.0 * sigma - 1.0;
    let mut high = finite().fold(f64::NEG_INFINITY, f64::max) + 12.0 * sigma + 1.0;
    let derivatives = |mu: f64| {
        readings
            .iter()
            .fold((0.0, 0.0), |(score, curvature), &(r, w)| {
                let (_, s, c) = reading_terms(r, mu, sigma);
                (score + w * s, curvature + w * c)
            })
    };
    let total: f64 = readings.iter().map(|(_, w)| w).sum();
    let mut mu = if total > 0.0 && total.is_finite() {
        readings.iter().map(|(r, w)| w * r.reference()).sum::<f64>() / total
    } else {
        let mut refs: Vec<f64> = readings.iter().map(|(r, _)| r.reference()).collect();
        median(&mut refs)
    };
    for _ in 0..80 {
        let (score, curvature) = derivatives(mu);
        if score > 0.0 {
            low = mu;
        } else {
            high = mu;
        }
        let newton = mu - score / curvature;
        let next = if curvature < 0.0 && newton > low && newton < high {
            newton
        } else {
            0.5 * (low + high)
        };
        let step = (next - mu).abs();
        mu = next;
        if step < 1e-11 {
            break;
        }
    }
    let (_, curvature) = derivatives(mu);
    Estimate {
        value: mu,
        plate_edge: mu,
        variance: if curvature < 0.0 {
            -1.0 / curvature
        } else {
            sigma * sigma
        },
        off_plate: OffPlate::No,
    }
}

fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    let mid = values.len() / 2;
    if values.len() % 2 == 1 {
        values[mid]
    } else {
        0.5 * (values[mid - 1] + values[mid])
    }
}

/// The weighted readings of each tip and the assay standard deviation.
struct Readings {
    by_tip: Vec<Vec<Weighted>>,
    sigma: f64,
}

/// A contrast at one origin.
#[derive(Clone, Copy, Debug)]
struct Contrast {
    delta: f64,
    variance: f64,
    is_bound: bool,
}

impl Readings {
    /// Weights gross errors down inside each tip and fits one assay
    /// standard deviation over all tips. `groups[t]` holds the readings of
    /// tip `t`.
    ///
    /// A reading is taken to come from its tip's normal distribution or,
    /// with a fitted share, from a gross error spread `GROSS_ERROR_SD`
    /// dilutions around the tip. Each pass sets every reading's weight to
    /// the probability of the first case, refits each tip's mean with those
    /// weights, then refits the share and the standard deviation. This is
    /// trimming with a soft edge: a reading four dilutions off gets a weight
    /// near 0, and so does a run of readings off the plate under a tip that
    /// reads well inside it, which a distance rule cannot see. Tips with
    /// fewer than three readings keep full weights, because two readings
    /// cannot say which one is wrong.
    fn fit(groups: Vec<Vec<MicInterval>>, config: &DeltaMicConfig) -> Readings {
        let mut sigma = config.assay_sd_log2;
        let mut gross_share: f64 = 0.05;
        // With both kinds of reading in the likelihood, a tip can have two
        // peaks: three of eight readings four dilutions high make a second
        // one. Each tip starts at the highest peak on a half-dilution grid.
        // Log-space inlier/outlier likelihood so extreme readings never underflow
        // both terms to 0.0 and poison weights with 0/0.
        let reading_log_terms = |reading: MicInterval, center: f64, sigma: f64, share: f64| {
            let lp_agrees = (1.0 - share).ln() + reading_terms(reading, center, sigma).0;
            let lp_error = share.ln() + reading_terms(reading, center, GROSS_ERROR_SD).0;
            (lp_agrees, lp_error)
        };
        let log_sum_exp = |a: f64, b: f64| {
            let m = a.max(b);
            if !m.is_finite() {
                m
            } else {
                m + ((a - m).exp() + (b - m).exp()).ln()
            }
        };
        let mut centers: Vec<f64> = groups
            .iter()
            .map(|group| {
                let mut references: Vec<f64> = group.iter().map(MicInterval::reference).collect();
                let middle = median(&mut references);
                if !config.robust_weighting || group.len() < 3 {
                    return middle;
                }
                let span = references[references.len() - 1] - references[0];
                let candidates: Vec<f64> = if span.is_finite() && span <= 128.0 {
                    let steps = (2.0 * span) as usize;
                    (0..=steps)
                        .map(|step| references[0] + 0.5 * step as f64)
                        .collect()
                } else {
                    let mut pts = references.clone();
                    pts.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                    pts
                };
                candidates
                    .into_iter()
                    .map(|center| {
                        let log_likelihood: f64 = group
                            .iter()
                            .map(|&r| {
                                let (lp_a, lp_e) = reading_log_terms(r, center, sigma, gross_share);
                                log_sum_exp(lp_a, lp_e)
                            })
                            .sum();
                        (log_likelihood, center)
                    })
                    .fold((f64::NEG_INFINITY, middle), |best, next| {
                        if next.0 > best.0 { next } else { best }
                    })
                    .1
            })
            .collect();
        let mut by_tip: Vec<Vec<Weighted>> = groups
            .into_iter()
            .map(|g| g.into_iter().map(|r| (r, 1.0)).collect())
            .collect();
        for _ in 0..FIT_PASSES {
            if config.robust_weighting {
                let (mut gross, mut n) = (0.0, 0usize);
                for (group, &center) in by_tip.iter_mut().zip(&centers) {
                    if group.len() < 3 {
                        continue;
                    }
                    for (reading, weight) in group.iter_mut() {
                        let (lp_a, lp_e) = reading_log_terms(*reading, center, sigma, gross_share);
                        let m = lp_a.max(lp_e);
                        *weight = if m.is_finite() {
                            let ea = (lp_a - m).exp();
                            let ee = (lp_e - m).exp();
                            ea / (ea + ee)
                        } else {
                            0.0
                        };
                        gross += 1.0 - *weight;
                        n += 1;
                    }
                }
                if n > 0 {
                    gross_share = (gross / n as f64).clamp(1e-3, 0.5);
                }
            }
            let mut on_plate = Vec::new();
            for (tip, group) in by_tip.iter().enumerate() {
                let estimate = censored_mean(group, sigma);
                centers[tip] = estimate.value;
                if estimate.off_plate == OffPlate::No && group.len() >= 2 {
                    on_plate.push(tip);
                }
            }
            // Each tip's mean uses up one reading's worth of information.
            let weight: f64 = on_plate
                .iter()
                .flat_map(|&tip| by_tip[tip].iter().map(|(_, w)| w))
                .sum();
            let residual = weight - on_plate.len() as f64;
            if residual < MIN_RESIDUAL_DF {
                sigma = config.assay_sd_log2;
                continue;
            }
            let log_likelihood = |log_sigma: f64| -> f64 {
                let sigma = log_sigma.exp();
                on_plate
                    .iter()
                    .flat_map(|&tip| {
                        let center = centers[tip];
                        by_tip[tip].iter().map(move |&(r, w)| (r, w, center))
                    })
                    .map(|(r, w, center)| w * reading_terms(r, center, sigma).0)
                    .sum()
            };
            let fitted = maximize(log_likelihood, MIN_SIGMA.ln(), MAX_SIGMA.ln()).exp();
            // The tip means were fitted from the same readings, which makes
            // the raw value too small by this factor; clamp to [MIN_SIGMA, MAX_SIGMA]
            // so the inlier SD can never exceed GROSS_ERROR_SD.
            sigma = (fitted * (weight / residual).sqrt()).clamp(MIN_SIGMA, MAX_SIGMA);
        }
        Readings { by_tip, sigma }
    }

    /// Readings whose weight is under one half.
    fn n_downweighted(&self) -> usize {
        self.by_tip
            .iter()
            .flatten()
            .filter(|(_, w)| *w < 0.5)
            .count()
    }

    fn side(&self, tips: &[usize]) -> Estimate {
        let readings: Vec<Weighted> = tips
            .iter()
            .flat_map(|&tip| self.by_tip[tip].iter().copied())
            .collect();
        censored_mean(&readings, self.sigma)
    }

    /// Carriers minus non-carriers, or `None` when censoring leaves the two
    /// sides unordered (both sides off the same end of the plate, or an
    /// off-plate bound overlapping the opposite side). When strictly ordered
    /// with at least one side completely off the plate, returns the
    /// conservative plate-edge bound `with.plate_edge - without.plate_edge`
    /// rather than a clade-size-dependent tail extrapolation.
    fn contrast(&self, carriers: &[usize], controls: &[usize]) -> Option<Contrast> {
        use OffPlate::{AllAbove, AllBelow, No};

        let (with, without) = (self.side(carriers), self.side(controls));
        let ordered = match (with.off_plate, without.off_plate) {
            (No, No) => true,
            (AllAbove, AllAbove) | (AllBelow, AllBelow) => false,
            (AllAbove, No | AllBelow) | (No, AllBelow) => with.plate_edge > without.plate_edge,
            (AllBelow, No | AllAbove) | (No, AllAbove) => with.plate_edge < without.plate_edge,
        };
        if !ordered {
            return None;
        }
        let is_bound = with.off_plate != No || without.off_plate != No;
        let delta = if is_bound {
            with.plate_edge - without.plate_edge
        } else {
            with.value - without.value
        };
        Some(Contrast {
            delta,
            variance: with.variance + without.variance,
            is_bound,
        })
    }
}

/// The maximum of a one-peaked function on `[low, high]`, by golden section.
fn maximize(f: impl Fn(f64) -> f64, mut low: f64, mut high: f64) -> f64 {
    let ratio = 0.5 * (5f64.sqrt() - 1.0);
    let mut left = high - ratio * (high - low);
    let mut right = low + ratio * (high - low);
    let (mut f_left, mut f_right) = (f(left), f(right));
    for _ in 0..60 {
        if f_left < f_right {
            low = left;
            left = right;
            f_left = f_right;
            right = low + ratio * (high - low);
            f_right = f(right);
        } else {
            high = right;
            right = left;
            f_right = f_left;
            left = high - ratio * (high - low);
            f_left = f(left);
        }
    }
    0.5 * (low + high)
}

/// The samples whose genotype disagrees with where they are filed, in
/// sample order.
///
/// For each sample, its Hamming distance over the features to every other
/// tip, which is the distance to that tip's nearest sample. Two of those
/// distances are compared: the nearest tip in the smallest clade around the
/// sample's own tip that holds `TREE_NEIGHBORS` other tips, and the
/// `TREE_NEIGHBORS`-th nearest tip anywhere. The first is larger only when
/// none of the sample's nearest genomes is near it in the tree, which is
/// what a sample filed under the wrong tip looks like. The excess is scored
/// against its median and median absolute deviation over all samples.
///
/// A correctly filed sample can fail that check when most of the tips
/// around it are misfiled. So each failing sample is checked once more
/// against the passing samples only, and is dropped only if it fails again.
fn discordant_samples(
    tree: &PhylogenyTree,
    genotypes: &BitMatrix,
    tips: &[usize],
    prune_z: f64,
) -> Vec<usize> {
    let words = bits::words_for(genotypes.rows);
    let mut genomes = vec![0u64; tips.len() * words];
    for feature in 0..genotypes.rows {
        let row = genotypes.row(feature);
        for (sample, genome) in genomes.chunks_mut(words).enumerate() {
            if bits::get(row, sample) {
                bits::set(genome, feature);
            }
        }
    }
    let genome = |sample: usize| &genomes[sample * words..(sample + 1) * words];

    // The excess of each sample in `of`, measured against the samples where
    // `reference` is true. `None` when fewer than two other tips have one.
    let excess = |of: &[usize], reference: &[bool]| -> Vec<Option<f64>> {
        let mut occupied = vec![0usize; tree.parent.len()];
        for (&tip, _) in tips.iter().zip(reference).filter(|(_, r)| **r) {
            occupied[tip] = 1;
        }
        for &node in &tree.postorder {
            if node >= tree.n_tips {
                let [left, right] = tree.children[node - tree.n_tips];
                occupied[node] = occupied[left] + occupied[right];
            }
        }
        let mut to_tip = vec![u32::MAX; tree.n_tips];
        of.iter()
            .map(|&sample| {
                let tip = tips[sample];
                let others = occupied[tree.root] - occupied[tip];
                if others < 2 {
                    return None;
                }
                let needed = TREE_NEIGHBORS.min(others);
                let mut clade = tip;
                while occupied[clade] - occupied[tip] < needed {
                    clade = tree.parent[clade]?;
                }
                to_tip.fill(u32::MAX);
                for (other, &other_tip) in tips.iter().enumerate() {
                    if reference[other] && other_tip != tip {
                        let distance: u32 = genome(sample)
                            .iter()
                            .zip(genome(other))
                            .map(|(a, b)| (a ^ b).count_ones())
                            .sum();
                        to_tip[other_tip] = to_tip[other_tip].min(distance);
                    }
                }
                let in_tree = tree.tips_under(clade).iter().map(|&t| to_tip[t]).min()?;
                let mut nearest: Vec<u32> =
                    to_tip.iter().copied().filter(|&d| d != u32::MAX).collect();
                let (_, nearby, _) = nearest.select_nth_unstable(needed - 1);
                Some(f64::from(in_tree.saturating_sub(*nearby)))
            })
            .collect()
    };

    let all: Vec<usize> = (0..tips.len()).collect();
    let first = excess(&all, &vec![true; tips.len()]);
    let mut measured: Vec<f64> = first.iter().flatten().copied().collect();
    if measured.is_empty() {
        return Vec::new();
    }
    let center = median(&mut measured);
    measured.iter_mut().for_each(|e| *e = (*e - center).abs());
    let scale = (MAD_TO_SD * median(&mut measured)).max(1.0);
    let fails = |e: &Option<f64>| e.is_some_and(|e| (e - center) / scale > prune_z);

    let failing: Vec<usize> = all.iter().copied().filter(|&s| fails(&first[s])).collect();
    let passing: Vec<bool> = first.iter().map(|e| !fails(e)).collect();
    let second = excess(&failing, &passing);
    failing
        .into_iter()
        .zip(&second)
        .filter(|(_, e)| fails(e))
        .map(|(sample, _)| sample)
        .collect()
}

/// Two-sided p-value of a Student t statistic.
fn student_t_two_sided(t: f64, df: f64) -> f64 {
    beta_cdf(df / (df + t * t), 0.5 * df, 0.5)
}

/// The test of one feature over its origin contrasts.
struct OriginTest {
    feature: usize,
    delta: f64,
    se: f64,
    t: f64,
    p: f64,
    n_origins: usize,
    n_censored_bound_contrasts: usize,
}

fn origin_test(feature: usize, contrasts: &[Contrast]) -> OriginTest {
    let k = contrasts.len() as f64;
    let delta = contrasts.iter().map(|c| c.delta).sum::<f64>() / k;
    let between = contrasts
        .iter()
        .map(|c| (c.delta - delta).powi(2))
        .sum::<f64>()
        / (k - 1.0);
    // A handful of origins can agree by chance more closely than their own
    // readings allow, so the variance never goes below the sampling variance.
    let within = contrasts.iter().map(|c| c.variance).sum::<f64>() / k;
    let se = (between.max(within) / k).sqrt();
    let t = delta / se;
    let n_censored_bound_contrasts = contrasts.iter().filter(|c| c.is_bound).count();
    OriginTest {
        feature,
        delta,
        se,
        t,
        p: student_t_two_sided(t, k - 1.0),
        n_origins: contrasts.len(),
        n_censored_bound_contrasts,
    }
}

/// Tags declared findings that co-occur heavily with a stronger-`|t_stat|`
/// declared finding in the same direction (e.g., MDR co-selected markers whose
/// splits are not 100% identical to the primary locus).
fn tag_co_occurring_findings(
    findings: &mut [DeltaMicFinding],
    carrier_bits: &[Bits],
    contrast_carriers: &BTreeMap<usize, Bits>,
) {
    let ratio = |num: f64, den: f64| if den > 0.0 { num / den } else { 0.0 };
    let tags: Vec<(Option<String>, f64)> = findings
        .iter()
        .map(|f| {
            let f_all = &carrier_bits[f.feature];
            let f_con = &contrast_carriers[&f.feature];
            let f_t = f.t_stat.abs();
            let mut best: Option<(f64, f64, f64, usize)> = None;
            for other in findings.iter() {
                if other.feature == f.feature || other.direction != f.direction {
                    continue;
                }
                let o_t = other.t_stat.abs();
                let strictly_stronger =
                    o_t > f_t + 1e-12 || ((o_t - f_t).abs() <= 1e-12 && other.p_value < f.p_value);
                if !strictly_stronger {
                    continue;
                }
                let o_all = &carrier_bits[other.feature];
                let o_con = &contrast_carriers[&other.feature];

                let inter_all = f64::from(bits::and_count(f_all.words(), o_all.words()));
                let union_all = f64::from(f_all.count()) + f64::from(o_all.count()) - inter_all;
                let inter_con = f64::from(bits::and_count(f_con.words(), o_con.words()));
                let union_con = f64::from(f_con.count()) + f64::from(o_con.count()) - inter_con;
                let jaccard = ratio(inter_all, union_all).max(ratio(inter_con, union_con));
                let coverage = ratio(inter_con, f64::from(f_con.count()));

                if jaccard >= CO_OCCUR_JACCARD || coverage >= CO_OCCUR_COVERAGE {
                    let overlap = jaccard.max(coverage);
                    let ord = best.map(|(bt, bo, bp, bf)| {
                        o_t.total_cmp(&bt)
                            .then_with(|| overlap.total_cmp(&bo))
                            .then_with(|| bp.total_cmp(&other.p_value))
                            .then_with(|| bf.cmp(&other.feature))
                    });
                    if ord.is_none_or(std::cmp::Ordering::is_gt) {
                        best = Some((o_t, overlap, other.p_value, other.feature));
                    }
                }
            }
            match best {
                Some((_, overlap, _, feature)) => (Some(feature.to_string()), overlap),
                None => (None, 0.0),
            }
        })
        .collect();
    for (finding, (co_feature, overlap)) in findings.iter_mut().zip(tags) {
        finding.co_occurring_stronger_feature = co_feature;
        finding.origin_overlap_with_stronger = overlap;
    }
}

/// Which p-values pass at `alpha` under `mode`.
fn significant(p_values: &[f64], alpha: f64, mode: MultipleTesting) -> Vec<bool> {
    let m = p_values.len() as f64;
    let cutoff = match mode {
        MultipleTesting::Bonferroni => alpha / m,
        MultipleTesting::BenjaminiHochberg => {
            let mut sorted = p_values.to_vec();
            sorted.sort_by(f64::total_cmp);
            (0..sorted.len())
                .rev()
                .find(|&rank| sorted[rank] <= alpha * (rank + 1) as f64 / m)
                .map_or(f64::NEG_INFINITY, |rank| sorted[rank])
        }
    };
    p_values.iter().map(|&p| p <= cutoff).collect()
}

/// Runs the whole analysis. `genotypes` is feature x sample, and sample `i`
/// is `observations[i]`.
pub fn analyze(
    tree: &PhylogenyTree,
    genotypes: &BitMatrix,
    observations: &[MicObservation],
    config: &DeltaMicConfig,
) -> Result<DeltaMicReport> {
    config.validate()?;
    ensure!(
        genotypes.cols == observations.len(),
        "the feature matrix has {} samples and there are {} observations",
        genotypes.cols,
        observations.len()
    );
    for (sample, observation) in observations.iter().enumerate() {
        ensure!(
            observation.tip < tree.n_tips(),
            "sample {sample} is filed under tip {}, and the tree has {} tips",
            observation.tip,
            tree.n_tips()
        );
        ensure!(
            observation.mic.is_valid() && observation.rep2.is_none_or(|r| r.is_valid()),
            "sample {sample} has a reading that is not an interval with lo < hi and a finite bound"
        );
    }

    let filed: Vec<usize> = observations.iter().map(|o| o.tip).collect();
    let pruned_samples = if config.enable_outlier_pruning {
        discordant_samples(tree, genotypes, &filed, config.prune_z)
    } else {
        Vec::new()
    };
    let mut kept = vec![true; observations.len()];
    for &sample in &pruned_samples {
        kept[sample] = false;
    }
    let mut had_sample = vec![false; tree.n_tips()];
    let mut has_sample = vec![false; tree.n_tips()];
    for (&tip, &kept) in filed.iter().zip(&kept) {
        had_sample[tip] = true;
        has_sample[tip] |= kept;
    }
    let pruned_tips: Vec<usize> = (0..tree.n_tips())
        .filter(|&tip| had_sample[tip] && !has_sample[tip])
        .collect();
    let (tree, new_tip) = tree
        .restrict(&has_sample)
        .context("fewer than two tips have a sample left")?;
    let n_tips = tree.n_tips();
    let mut samples_by_tip = vec![Vec::new(); n_tips];
    for (sample, &tip) in filed.iter().enumerate() {
        if let (true, Some(tip)) = (kept[sample], new_tip[tip]) {
            samples_by_tip[tip].push(sample);
        }
    }

    // A tip has a feature when more than half of its samples do.
    let carrier_bits: Vec<Bits> = (0..genotypes.rows)
        .map(|feature| {
            let row = genotypes.row(feature);
            let mut mask = Bits::zeros(n_tips);
            for (tip, samples) in samples_by_tip.iter().enumerate() {
                let present = samples.iter().filter(|&&s| bits::get(row, s)).count();
                if 2 * present > samples.len() {
                    mask.insert(tip);
                }
            }
            mask
        })
        .collect();
    type DisjointOriginSides = Vec<(Origin, Vec<usize>, Vec<usize>)>;
    let origin_sides = |feature: usize| -> (usize, DisjointOriginSides) {
        let carrier = &carrier_bits[feature];
        let origins = tree.fitch_origins_bits(carrier);
        let n_raw = origins.len();
        let sides = tree.disjoint_sides_for_origins(origins, |tip| carrier.contains(tip));
        (n_raw, sides)
    };

    let fit = |reading: &dyn Fn(usize) -> MicInterval| {
        let groups = samples_by_tip
            .iter()
            .map(|samples| samples.iter().map(|&s| reading(s)).collect())
            .collect();
        Readings::fit(groups, config)
    };
    let primary = fit(&|sample| observations[sample].mic);

    let mut tests = Vec::new();
    let mut single: BTreeMap<(Vec<usize>, Vec<usize>), SingleOriginBundle> = BTreeMap::new();
    let mut n_origins_saturated = 0;
    for feature in 0..genotypes.rows {
        let (n_raw_origins, sides) = origin_sides(feature);
        let contrasts: Vec<Contrast> = sides
            .iter()
            .filter_map(|(_, with, without)| primary.contrast(with, without))
            .collect();
        n_origins_saturated += sides.len() - contrasts.len();
        if n_raw_origins == 1
            && let ([(_, with, without)], [contrast]) = (sides.as_slice(), contrasts.as_slice())
        {
            single
                .entry((with.clone(), without.clone()))
                .or_insert_with(|| SingleOriginBundle {
                    bundle_members: Vec::new(),
                    bundle_size: 0,
                    delta_mic_log2: contrast.delta,
                    se: contrast.variance.sqrt(),
                    direction: Direction::of(contrast.delta),
                    identifiable_single_locus: false,
                })
                .bundle_members
                .push(feature);
        } else if n_raw_origins > 1 && contrasts.len() >= config.min_origins {
            tests.push(origin_test(feature, &contrasts));
        }
    }

    let passes = significant(
        &tests.iter().map(|t| t.p).collect::<Vec<_>>(),
        config.alpha,
        config.multiple_testing,
    );
    let repeat = observations
        .iter()
        .zip(&kept)
        .all(|(o, &kept)| !kept || o.rep2.is_some())
        .then(|| {
            fit(&|sample| {
                observations[sample]
                    .rep2
                    .unwrap_or(observations[sample].mic)
            })
        });

    let tip_bits = |tips: &[usize]| Bits::from_indices(n_tips, tips.iter().copied());
    let cohort_has_labs = observations
        .iter()
        .zip(&kept)
        .any(|(o, &is_kept)| is_kept && o.lab_id.is_some());
    let labs = |tips: &[usize]| -> (BTreeSet<u32>, usize) {
        let mut observed = BTreeSet::new();
        let mut missing = 0usize;
        for &tip in tips {
            for &sample in &samples_by_tip[tip] {
                if let Some(lab) = observations[sample].lab_id {
                    observed.insert(lab);
                } else {
                    missing += 1;
                }
            }
        }
        (observed, missing)
    };

    let mut findings = Vec::new();
    let mut lab_confounded_findings = Vec::new();
    let mut contrast_carriers: BTreeMap<usize, Bits> = BTreeMap::new();
    let mut summary = Explanation1Vs2Summary::default();
    for test in tests
        .iter()
        .zip(&passes)
        .filter_map(|(t, &pass)| pass.then_some(t))
    {
        let (_, raw_sides) = origin_sides(test.feature);
        let sides: Vec<_> = raw_sides
            .into_iter()
            .filter_map(|(origin, with, without)| {
                let contrast = primary.contrast(&with, &without)?;
                Some((origin, with, without, contrast))
            })
            .collect();
        let masks: Vec<(Bits, Bits)> = sides
            .iter()
            .map(|(_, with, without, _)| (tip_bits(with), tip_bits(without)))
            .collect();
        let bundle_members: Vec<usize> = (0..genotypes.rows)
            .filter(|&other| {
                let other = carrier_bits[other].words();
                masks.iter().all(|(with, without)| {
                    bits::and_count(other, with.words()) == with.count()
                        && bits::and_count(other, without.words()) == 0
                })
            })
            .collect();

        let mut all_with: Vec<usize> = sides
            .iter()
            .flat_map(|(_, with, _, _)| with.iter().copied())
            .collect();
        all_with.sort_unstable();
        all_with.dedup();
        contrast_carriers.insert(test.feature, tip_bits(&all_with));
        let mut all_without: Vec<usize> = sides
            .iter()
            .flat_map(|(_, _, without, _)| without.iter().copied())
            .collect();
        all_without.sort_unstable();
        all_without.dedup();

        let mut cross_lab_replicated = None;
        let mut lab_confounded = false;
        if cohort_has_labs {
            let (with_labs, with_missing) = labs(&all_with);
            let (without_labs, without_missing) = labs(&all_without);
            let n_missing_lab_samples = with_missing + without_missing;
            if n_missing_lab_samples > 0 {
                summary.warnings.push(format!(
                    "feature {}: {n_missing_lab_samples} sample(s) in carrier/control tips \
                     ({with_missing} carrier, {without_missing} control) lack lab_id; \
                     lab-confounding checks ran on samples with known lab_id",
                    test.feature
                ));
            }
            if !with_labs.is_empty() {
                cross_lab_replicated = Some(with_labs.len() > 1);
                if with_labs.len() == 1 {
                    summary.single_lab_features.push(test.feature);
                    if let Some(&lab) = with_labs.first()
                        && !without_labs.is_empty()
                        && !without_labs.contains(&lab)
                    {
                        lab_confounded = true;
                        summary.lab_confounded_features.push(test.feature);
                        summary.warnings.push(format!(
                            "feature {}: lab {lab} read the carriers at all {} origins and none \
                             of the comparison clades, so a calibration shift at that lab gives \
                             the same result",
                            test.feature,
                            sides.len()
                        ));
                    }
                }
                // Also catch partial cross-lab confounding where >=50% of
                // lab-annotated origins compare carriers and controls from
                // disjoint labs and the remaining shared-lab origins do not
                // independently replicate the shift across at least
                // `config.min_origins` concordant origins.
                if !lab_confounded {
                    let mut total_lab_origins = 0usize;
                    let mut disjoint_origins = 0usize;
                    let mut shared_deltas = Vec::new();
                    for (_, with, without, contrast) in &sides {
                        let (wl, _) = labs(with);
                        let (wol, _) = labs(without);
                        if !wl.is_empty() && !wol.is_empty() {
                            total_lab_origins += 1;
                            let overlaps = wl.iter().any(|l| wol.contains(l));
                            if !overlaps {
                                disjoint_origins += 1;
                            } else {
                                shared_deltas.push(contrast.delta);
                            }
                        }
                    }
                    if total_lab_origins > 0 && disjoint_origins * 2 >= total_lab_origins {
                        let concordant_shared = shared_deltas
                            .iter()
                            .filter(|&&d| d * test.delta > 0.0)
                            .count();
                        let shared_replicated = concordant_shared >= config.min_origins
                            && shared_deltas.iter().sum::<f64>() * test.delta > 0.0;
                        if !shared_replicated {
                            lab_confounded = true;
                            cross_lab_replicated = Some(false);
                            summary.lab_confounded_features.push(test.feature);
                            summary.warnings.push(format!(
                                "feature {}: {disjoint_origins} of {total_lab_origins} origins \
                                 compare carriers and controls from disjoint labs without \
                                 sufficient concordant within-lab replication \
                                 ({concordant_shared} concordant of {} shared-lab origin(s)), so \
                                 inter-lab calibration drift cannot be ruled out",
                                test.feature,
                                shared_deltas.len()
                            ));
                        }
                    }
                }
            }
        }
        if let Some(repeat) = &repeat {
            let deltas: Vec<f64> = sides
                .iter()
                .filter_map(|(_, with, without, _)| repeat.contrast(with, without))
                .map(|c| c.delta)
                .collect();
            let delta = (deltas.len() >= config.min_origins)
                .then(|| deltas.iter().sum::<f64>() / deltas.len() as f64);
            summary.repeat_plate.push(RepeatPlateCheck {
                feature: test.feature,
                delta_mic_log2: delta,
                same_direction: delta.is_some_and(|d| d * test.delta > 0.0),
            });
        }
        let finding = DeltaMicFinding {
            feature: test.feature,
            delta_mic_log2: test.delta,
            se: test.se,
            t_stat: test.t,
            p_value: test.p,
            n_origins: test.n_origins,
            bundle_size: bundle_members.len(),
            identifiable_single_locus: bundle_members.len() == 1,
            bundle_members,
            direction: Direction::of(test.delta),
            cross_lab_replicated,
            n_censored_bound_contrasts: test.n_censored_bound_contrasts,
            delta_mic_is_bound: test.n_censored_bound_contrasts > 0,
            co_occurring_stronger_feature: None,
            origin_overlap_with_stronger: 0.0,
        };
        if lab_confounded {
            lab_confounded_findings.push(finding);
        } else {
            findings.push(finding);
        }
    }
    tag_co_occurring_findings(&mut findings, &carrier_bits, &contrast_carriers);
    tag_co_occurring_findings(
        &mut lab_confounded_findings,
        &carrier_bits,
        &contrast_carriers,
    );
    findings.sort_by(|a, b| {
        a.p_value
            .total_cmp(&b.p_value)
            .then(a.feature.cmp(&b.feature))
    });
    lab_confounded_findings.sort_by(|a, b| {
        a.p_value
            .total_cmp(&b.p_value)
            .then(a.feature.cmp(&b.feature))
    });

    let mut single_origin_bundles: Vec<SingleOriginBundle> = single
        .into_values()
        .map(|mut bundle| {
            bundle.bundle_size = bundle.bundle_members.len();
            bundle
        })
        .collect();
    single_origin_bundles.sort_by(|a, b| {
        b.delta_mic_log2
            .abs()
            .total_cmp(&a.delta_mic_log2.abs())
            .then(a.bundle_members.cmp(&b.bundle_members))
    });

    Ok(DeltaMicReport {
        contract: CONTRACT,
        findings,
        lab_confounded_findings,
        single_origin_bundles,
        pruned_samples,
        pruned_tips,
        n_downweighted_readings: primary.n_downweighted(),
        sigma_log2: primary.sigma,
        assay_sd_at_cap: primary.sigma >= MAX_SIGMA - 1e-6,
        n_features_tested: tests.len(),
        n_origins_tested: tests.iter().map(|t| t.n_origins).sum(),
        n_origins_saturated,
        explanation1_vs_2_summary: summary,
    })
}

/// Optional per-genome laboratory metadata and repeat-plate reading loaded from
/// `--exp-lab-file` (TSV or JSONL, plain or `.gz`).
#[derive(Clone, Debug, PartialEq)]
pub struct LabRecord {
    pub lab_id: Option<String>,
    pub rep2: Option<MicInterval>,
}

fn is_missing_token(raw: &str) -> bool {
    let t = raw.trim();
    t.is_empty() || t == "." || t.eq_ignore_ascii_case("na") || t.eq_ignore_ascii_case("null")
}

fn parse_censor_str(raw: &str) -> Result<Censor> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "exact" | "=" | "==" => Ok(Censor::Exact),
        "atmost" | "at_most" | "at-most" | "<=" | "=<" => Ok(Censor::AtMost),
        "above" | ">" => Ok(Censor::Above),
        other => bail!("unknown MIC censor {other:?} (expected Exact, AtMost, or Above)"),
    }
}

fn parse_bound_str(raw: &str, is_lo: bool) -> Result<f64> {
    let t = raw.trim();
    if t.is_empty() || t.eq_ignore_ascii_case("null") || t.eq_ignore_ascii_case("none") {
        return Ok(if is_lo {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        });
    }
    match t.to_ascii_lowercase().as_str() {
        "-inf" | "-infinity" => {
            ensure!(is_lo, "upper MIC bound cannot be -inf");
            Ok(f64::NEG_INFINITY)
        }
        "inf" | "+inf" | "infinity" | "+infinity" => {
            ensure!(!is_lo, "lower MIC bound cannot be +inf");
            Ok(f64::INFINITY)
        }
        _ => {
            let v: f64 = t
                .parse()
                .with_context(|| format!("invalid log2 MIC bound {t:?}"))?;
            ensure!(v.is_finite(), "non-finite log2 MIC bound {t:?}");
            Ok(v)
        }
    }
}

fn parse_json_bound(value: &serde_json::Value, is_lo: bool) -> Result<f64> {
    match value {
        serde_json::Value::Null => Ok(if is_lo {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        }),
        serde_json::Value::Number(n) => {
            let v = n
                .as_f64()
                .with_context(|| format!("invalid numeric MIC bound {n}"))?;
            ensure!(v.is_finite(), "non-finite numeric MIC bound {n}");
            Ok(v)
        }
        serde_json::Value::String(s) => parse_bound_str(s, is_lo),
        other => bail!("invalid MIC bound {other} (expected number, null, or +/-inf string)"),
    }
}

/// Parses a text MIC reading into a [`MicInterval`]:
/// - `"lo,hi"` log2 interval (e.g. `"1.0,2.0"`, `"-inf,-3"`, `"5,inf"`),
/// - `"log2:censor"` curated step (e.g. `"2:Exact"`, `"-3:AtMost"`, `"5:Above"`),
/// - raw mg/L MIC string (e.g. `"<=0.125"`, `">32"`, `"=2"`, `"4"`, `"2/38"`).
pub fn parse_mic_text(raw: &str) -> Result<MicInterval> {
    let s = raw.trim();
    ensure!(!s.is_empty(), "empty MIC reading");
    if let Some((lo_s, hi_s)) = s.split_once(',') {
        ensure!(
            !hi_s.contains(','),
            "invalid MIC interval {s:?}: expected exactly two comma-separated bounds"
        );
        let lo = parse_bound_str(lo_s, true)?;
        let hi = parse_bound_str(hi_s, false)?;
        return MicInterval::new(lo, hi);
    }
    if let Some((log2_s, censor_s)) = s.split_once(':') {
        let log2: i32 = log2_s
            .trim()
            .parse()
            .with_context(|| format!("invalid log2 MIC step in {s:?}"))?;
        let censor = parse_censor_str(censor_s)?;
        return Ok(MicInterval::from_mic(Mic { log2, censor }));
    }
    let (sign, rest) = ["<=", ">=", "=<", "=>", "<", ">", "="]
        .into_iter()
        .find_map(|pfx| s.strip_prefix(pfx).map(|r| (pfx, r.trim())))
        .unwrap_or(("", s));
    let first = rest.split('/').next().unwrap_or("").trim();
    let value: f64 = first
        .parse()
        .with_context(|| format!("invalid MIC value {s:?}"))?;
    ensure!(
        value > 0.0 && value.is_finite(),
        "MIC value in mg/L must be positive and finite, got {s:?}"
    );
    let step = value.log2().round() as i32;
    let mic = match sign {
        "<=" | "=<" => Mic {
            log2: step,
            censor: Censor::AtMost,
        },
        "<" => Mic {
            log2: step - 1,
            censor: Censor::AtMost,
        },
        ">" => Mic {
            log2: step,
            censor: Censor::Above,
        },
        ">=" | "=>" => Mic {
            log2: step - 1,
            censor: Censor::Above,
        },
        _ => Mic {
            log2: step,
            censor: Censor::Exact,
        },
    };
    Ok(MicInterval::from_mic(mic))
}

fn parse_json_interval(value: &serde_json::Value) -> Result<MicInterval> {
    match value {
        serde_json::Value::Array(arr) => {
            ensure!(
                arr.len() == 2,
                "MIC interval array must have 2 elements [lo, hi], got {}",
                arr.len()
            );
            let lo = parse_json_bound(&arr[0], true)?;
            let hi = parse_json_bound(&arr[1], false)?;
            MicInterval::new(lo, hi)
        }
        serde_json::Value::Object(map) => {
            if map.contains_key("lo") || map.contains_key("hi") {
                let lo_val = map
                    .get("lo")
                    .context("MIC interval object is missing required field \"lo\"")?;
                let hi_val = map
                    .get("hi")
                    .context("MIC interval object is missing required field \"hi\"")?;
                let lo = parse_json_bound(lo_val, true)?;
                let hi = parse_json_bound(hi_val, false)?;
                MicInterval::new(lo, hi)
            } else if let Some(log2_val) = map.get("log2") {
                let log2_i64 = log2_val
                    .as_i64()
                    .context("curated MIC \"log2\" must be an integer")?;
                let log2 = i32::try_from(log2_i64).with_context(|| {
                    format!("curated MIC \"log2\" out of i32 range: {log2_i64}")
                })?;
                let censor_s = map
                    .get("censor")
                    .and_then(|v| v.as_str())
                    .context("curated MIC object requires string field \"censor\"")?;
                let censor = parse_censor_str(censor_s)?;
                Ok(MicInterval::from_mic(Mic { log2, censor }))
            } else {
                bail!("MIC object must have (lo, hi) or (log2, censor) fields");
            }
        }
        serde_json::Value::String(s) => parse_mic_text(s),
        other => bail!("invalid MIC interval {other}"),
    }
}

/// Maps optional raw lab labels to deterministic `u32` lab IDs.
///
/// If every present label is a canonical non-negative `u32` integer string,
/// its numeric value is preserved directly; otherwise distinct labels are
/// sorted lexicographically and assigned `0, 1, 2, ...`. Returns both the
/// per-sample `Option<u32>` vector and an optional `id -> label` legend.
pub fn resolve_lab_ids(
    raw_labs: &[Option<String>],
) -> (Vec<Option<u32>>, Option<BTreeMap<u32, String>>) {
    let distinct: BTreeSet<&str> = raw_labs.iter().filter_map(|s| s.as_deref()).collect();
    if distinct.is_empty() {
        return (vec![None; raw_labs.len()], None);
    }
    let all_numeric = distinct
        .iter()
        .all(|s| s.parse::<u32>().ok().is_some_and(|n| n.to_string() == *s));
    if all_numeric {
        let mut legend = BTreeMap::new();
        let ids = raw_labs
            .iter()
            .map(|opt| {
                opt.as_deref().map(|s| {
                    let n = s.parse::<u32>().unwrap();
                    legend.entry(n).or_insert_with(|| s.to_string());
                    n
                })
            })
            .collect();
        return (ids, Some(legend));
    }
    let mut label_to_id = BTreeMap::new();
    let mut legend = BTreeMap::new();
    for (idx, label) in distinct.into_iter().enumerate() {
        let id = idx as u32;
        label_to_id.insert(label, id);
        legend.insert(id, label.to_string());
    }
    let ids = raw_labs
        .iter()
        .map(|opt| opt.as_deref().map(|s| label_to_id[s]))
        .collect();
    (ids, Some(legend))
}

/// Loads `genome_id -> LabRecord` (`lab_id` and optional `rep2` MIC reading)
/// from TSV or JSONL (plain or `.gz`, stripping an optional leading UTF-8 BOM).
///
/// - **JSONL**: each line is an object with `genome_id`, optional `lab_id` (or
///   `lab`), and optional `rep2` (interval `[lo, hi]`, `{"lo", "hi"}`,
///   `{"log2", "censor"}`, or MIC string) or `rep2_lo`/`rep2_hi` or
///   `rep2_log2`/`rep2_censor`.
/// - **TSV**: optional header line (`genome_id` in column 0) naming `genome_id`
///   plus any subset of `lab_id`/`lab`, `rep2`, `rep2_lo`+`rep2_hi`, or
///   `rep2_log2`+`rep2_censor`; or headerless 2-, 3-, or 4-column rows.
pub fn load_lab_file(path: &Path) -> Result<BTreeMap<String, LabRecord>> {
    use std::io::{BufRead, BufReader};

    let file = std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let reader: Box<dyn BufRead> = if path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
    {
        Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };

    #[derive(Clone, Copy)]
    enum Rep2Cols {
        None,
        Single(usize),
        Bounds(usize, usize),
        Curated(usize, usize),
    }

    struct TsvHeader {
        genome_col: usize,
        lab_col: Option<usize>,
        rep2: Rep2Cols,
        n_cols: usize,
    }

    let mut records: BTreeMap<String, LabRecord> = BTreeMap::new();
    let mut is_jsonl: Option<bool> = None;
    let mut header: Option<TsvHeader> = None;
    let mut first_non_empty = true;

    let insert_unique = |map: &mut BTreeMap<String, LabRecord>,
                         line_no: usize,
                         id: String,
                         rec: LabRecord|
     -> Result<()> {
        if let Some(prev) = map.insert(id.clone(), rec.clone()) {
            ensure!(
                prev == rec,
                "{} line {line_no}: conflicting lab/rep2 entry for genome_id {id:?}",
                path.display()
            );
        }
        Ok(())
    };

    for (idx, line) in reader.lines().enumerate() {
        let line_no = idx + 1;
        let mut line = line.with_context(|| format!("read {} line {line_no}", path.display()))?;
        if idx == 0 && line.starts_with('\u{feff}') {
            line.drain(..'\u{feff}'.len_utf8());
        }
        let raw = line.trim_end_matches(&['\r', '\n'][..]);
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            continue;
        }
        let is_first = std::mem::replace(&mut first_non_empty, false);
        if *is_jsonl.get_or_insert_with(|| trimmed.starts_with('{')) {
            let v: serde_json::Value = serde_json::from_str(trimmed)
                .with_context(|| format!("parse {} line {line_no}", path.display()))?;
            let obj = v.as_object().with_context(|| {
                format!("{} line {line_no}: expected JSON object", path.display())
            })?;
            let id = obj
                .get("genome_id")
                .cloned()
                .and_then(crate::bvbrc::value_text)
                .with_context(|| format!("{} line {line_no}: missing genome_id", path.display()))?;
            let recognized_field = [
                "lab_id",
                "lab",
                "rep2",
                "rep2_lo",
                "rep2_hi",
                "rep2_log2",
                "rep2_censor",
            ]
            .iter()
            .any(|k| obj.contains_key(*k));
            ensure!(
                recognized_field,
                "{} line {line_no}: expected at least one of lab_id, lab, rep2, rep2_lo/rep2_hi, or rep2_log2/rep2_censor",
                path.display()
            );
            let lab_id = ["lab_id", "lab"]
                .into_iter()
                .find_map(|k| obj.get(k).cloned().and_then(crate::bvbrc::value_text));
            let rep2 = if let Some(val) = obj.get("rep2").filter(|v| !v.is_null()) {
                Some(
                    parse_json_interval(val)
                        .with_context(|| format!("{} line {line_no}: rep2", path.display()))?,
                )
            } else if obj.contains_key("rep2_lo") || obj.contains_key("rep2_hi") {
                let lo_v = obj.get("rep2_lo").with_context(|| {
                    format!(
                        "{} line {line_no}: rep2_hi requires rep2_lo",
                        path.display()
                    )
                })?;
                let hi_v = obj.get("rep2_hi").with_context(|| {
                    format!(
                        "{} line {line_no}: rep2_lo requires rep2_hi",
                        path.display()
                    )
                })?;
                if lo_v.is_null() && hi_v.is_null() {
                    None
                } else {
                    let lo = parse_json_bound(lo_v, true)
                        .with_context(|| format!("{} line {line_no}: rep2_lo", path.display()))?;
                    let hi = parse_json_bound(hi_v, false)
                        .with_context(|| format!("{} line {line_no}: rep2_hi", path.display()))?;
                    Some(
                        MicInterval::new(lo, hi)
                            .with_context(|| format!("{} line {line_no}: rep2", path.display()))?,
                    )
                }
            } else if let Some(log2_v) = obj.get("rep2_log2").filter(|v| !v.is_null()) {
                let log2_i64 = log2_v.as_i64().with_context(|| {
                    format!(
                        "{} line {line_no}: rep2_log2 must be an integer",
                        path.display()
                    )
                })?;
                let log2 = i32::try_from(log2_i64).with_context(|| {
                    format!("{} line {line_no}: rep2_log2 out of range", path.display())
                })?;
                let censor_s = obj
                    .get("rep2_censor")
                    .and_then(|v| v.as_str())
                    .with_context(|| {
                        format!(
                            "{} line {line_no}: rep2_log2 requires string rep2_censor",
                            path.display()
                        )
                    })?;
                let censor = parse_censor_str(censor_s)
                    .with_context(|| format!("{} line {line_no}: rep2_censor", path.display()))?;
                Some(MicInterval::from_mic(Mic { log2, censor }))
            } else {
                None
            };
            insert_unique(&mut records, line_no, id, LabRecord { lab_id, rep2 })?;
            continue;
        }

        let cols: Vec<&str> = raw.split('\t').collect();
        if is_first
            && cols
                .first()
                .is_some_and(|c| c.trim().eq_ignore_ascii_case("genome_id"))
        {
            let mut genome_col = None;
            let mut lab_col = None;
            let mut rep2_col = None;
            let mut rep2_lo_col = None;
            let mut rep2_hi_col = None;
            let mut rep2_log2_col = None;
            let mut rep2_censor_col = None;
            for (ci, col) in cols.iter().enumerate() {
                match col.trim().to_ascii_lowercase().as_str() {
                    "genome_id" => genome_col = Some(ci),
                    "lab_id" | "lab" => lab_col = Some(ci),
                    "rep2" => rep2_col = Some(ci),
                    "rep2_lo" => rep2_lo_col = Some(ci),
                    "rep2_hi" => rep2_hi_col = Some(ci),
                    "rep2_log2" => rep2_log2_col = Some(ci),
                    "rep2_censor" => rep2_censor_col = Some(ci),
                    other => bail!(
                        "{} line {line_no}: unrecognized TSV header column {other:?}",
                        path.display()
                    ),
                }
            }
            let rep2 = match (
                rep2_col,
                rep2_lo_col,
                rep2_hi_col,
                rep2_log2_col,
                rep2_censor_col,
            ) {
                (None, None, None, None, None) => Rep2Cols::None,
                (Some(c), None, None, None, None) => Rep2Cols::Single(c),
                (None, Some(lo), Some(hi), None, None) => Rep2Cols::Bounds(lo, hi),
                (None, None, None, Some(l), Some(c)) => Rep2Cols::Curated(l, c),
                _ => bail!(
                    "{} line {line_no}: ambiguous or incomplete rep2 header columns",
                    path.display()
                ),
            };
            ensure!(
                lab_col.is_some() || !matches!(rep2, Rep2Cols::None),
                "{} line {line_no}: TSV header must include lab_id/lab or a rep2 column",
                path.display()
            );
            header = Some(TsvHeader {
                genome_col: genome_col.unwrap(),
                lab_col,
                rep2,
                n_cols: cols.len(),
            });
            continue;
        }

        let (id, lab_id, rep2) = if let Some(ref h) = header {
            ensure!(
                cols.len() == h.n_cols,
                "{} line {line_no}: expected {} tab-separated columns, got {}",
                path.display(),
                h.n_cols,
                cols.len()
            );
            let id = cols[h.genome_col].trim();
            ensure!(
                !id.is_empty(),
                "{} line {line_no}: empty genome_id",
                path.display()
            );
            let lab_id = h
                .lab_col
                .and_then(|c| (!is_missing_token(cols[c])).then(|| cols[c].trim().to_string()));
            let rep2 =
                match h.rep2 {
                    Rep2Cols::None => None,
                    Rep2Cols::Single(c) => {
                        if is_missing_token(cols[c]) {
                            None
                        } else {
                            Some(parse_mic_text(cols[c]).with_context(|| {
                                format!("{} line {line_no}: rep2", path.display())
                            })?)
                        }
                    }
                    Rep2Cols::Bounds(lo_c, hi_c) => {
                        if is_missing_token(cols[lo_c]) && is_missing_token(cols[hi_c]) {
                            None
                        } else {
                            let lo = parse_bound_str(cols[lo_c], true).with_context(|| {
                                format!("{} line {line_no}: rep2_lo", path.display())
                            })?;
                            let hi = parse_bound_str(cols[hi_c], false).with_context(|| {
                                format!("{} line {line_no}: rep2_hi", path.display())
                            })?;
                            Some(MicInterval::new(lo, hi).with_context(|| {
                                format!("{} line {line_no}: rep2", path.display())
                            })?)
                        }
                    }
                    Rep2Cols::Curated(l_c, c_c) => {
                        if is_missing_token(cols[l_c]) && is_missing_token(cols[c_c]) {
                            None
                        } else {
                            let log2: i32 = cols[l_c].trim().parse().with_context(|| {
                                format!("{} line {line_no}: invalid rep2_log2", path.display())
                            })?;
                            let censor = parse_censor_str(cols[c_c]).with_context(|| {
                                format!("{} line {line_no}: invalid rep2_censor", path.display())
                            })?;
                            Some(MicInterval::from_mic(Mic { log2, censor }))
                        }
                    }
                };
            (id.to_string(), lab_id, rep2)
        } else {
            ensure!(
                (2..=4).contains(&cols.len()),
                "{} line {line_no}: expected 2 to 4 tab-separated columns (or a header line), got {}",
                path.display(),
                cols.len()
            );
            let id = cols[0].trim();
            ensure!(
                !id.is_empty(),
                "{} line {line_no}: empty genome_id",
                path.display()
            );
            let lab_id = (!is_missing_token(cols[1])).then(|| cols[1].trim().to_string());
            let rep2 =
                match cols.len() {
                    2 => None,
                    3 => {
                        if is_missing_token(cols[2]) {
                            None
                        } else {
                            Some(parse_mic_text(cols[2]).with_context(|| {
                                format!("{} line {line_no}: rep2", path.display())
                            })?)
                        }
                    }
                    4 => {
                        if is_missing_token(cols[2]) && is_missing_token(cols[3]) {
                            None
                        } else if parse_censor_str(cols[3]).is_ok() {
                            let log2: i32 = cols[2].trim().parse().with_context(|| {
                                format!("{} line {line_no}: invalid rep2_log2", path.display())
                            })?;
                            let censor = parse_censor_str(cols[3])?;
                            Some(MicInterval::from_mic(Mic { log2, censor }))
                        } else {
                            let lo = parse_bound_str(cols[2], true).with_context(|| {
                                format!("{} line {line_no}: rep2_lo", path.display())
                            })?;
                            let hi = parse_bound_str(cols[3], false).with_context(|| {
                                format!("{} line {line_no}: rep2_hi", path.display())
                            })?;
                            Some(MicInterval::new(lo, hi).with_context(|| {
                                format!("{} line {line_no}: rep2", path.display())
                            })?)
                        }
                    }
                    _ => unreachable!(),
                };
            (id.to_string(), lab_id, rep2)
        };
        insert_unique(&mut records, line_no, id, LabRecord { lab_id, rep2 })?;
    }

    ensure!(
        !records.is_empty(),
        "{}: no lab/rep2 entries found",
        path.display()
    );
    Ok(records)
}

/// One cell of a JSON binary feature matrix: accepts `bool` or integer `0`/`1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BinaryCell(pub bool);

impl<'de> Deserialize<'de> for BinaryCell {
    fn deserialize<D>(deserializer: D) -> std::result::Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        struct Visitor;
        impl serde::de::Visitor<'_> for Visitor {
            type Value = BinaryCell;
            fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                write!(f, "boolean or integer 0/1")
            }
            fn visit_bool<E>(self, v: bool) -> std::result::Result<Self::Value, E> {
                Ok(BinaryCell(v))
            }
            fn visit_u64<E: serde::de::Error>(self, v: u64) -> std::result::Result<Self::Value, E> {
                match v {
                    0 => Ok(BinaryCell(false)),
                    1 => Ok(BinaryCell(true)),
                    _ => Err(E::custom(format!(
                        "expected 0 or 1 in binary matrix, got {v}"
                    ))),
                }
            }
            fn visit_i64<E: serde::de::Error>(self, v: i64) -> std::result::Result<Self::Value, E> {
                match v {
                    0 => Ok(BinaryCell(false)),
                    1 => Ok(BinaryCell(true)),
                    _ => Err(E::custom(format!(
                        "expected 0 or 1 in binary matrix, got {v}"
                    ))),
                }
            }
        }
        deserializer.deserialize_any(Visitor)
    }
}

/// Optional configuration overrides in a standalone `grm delta-mic` JSON spec.
#[derive(Clone, Debug, Default, Deserialize)]
pub struct DeltaMicConfigSpec {
    pub min_origins: Option<usize>,
    pub alpha: Option<f64>,
    pub multiple_testing: Option<String>,
    pub robust_weighting: Option<bool>,
    pub enable_outlier_pruning: Option<bool>,
    pub prune_z: Option<f64>,
    pub assay_sd_log2: Option<f64>,
}

impl DeltaMicConfigSpec {
    pub fn into_config(self) -> Result<DeltaMicConfig> {
        let mut cfg = DeltaMicConfig::default();
        if let Some(v) = self.min_origins {
            cfg.min_origins = v;
        }
        if let Some(v) = self.alpha {
            cfg.alpha = v;
        }
        if let Some(mt) = self.multiple_testing {
            let norm = mt.trim().to_ascii_lowercase().replace(['-', '_'], "");
            cfg.multiple_testing = match norm.as_str() {
                "bonferroni" => MultipleTesting::Bonferroni,
                "benjaminihochberg" | "bh" => MultipleTesting::BenjaminiHochberg,
                _ => bail!(
                    "unknown multiple_testing {mt:?} (expected bonferroni or benjamini-hochberg)"
                ),
            };
        }
        if let Some(v) = self.robust_weighting {
            cfg.robust_weighting = v;
        }
        if let Some(v) = self.enable_outlier_pruning {
            cfg.enable_outlier_pruning = v;
        }
        if let Some(v) = self.prune_z {
            cfg.prune_z = v;
        }
        if let Some(v) = self.assay_sd_log2 {
            cfg.assay_sd_log2 = v;
        }
        cfg.validate()?;
        Ok(cfg)
    }
}

/// Input JSON bundle for standalone `grm delta-mic --input <SPEC_JSON>`.
#[derive(Clone, Debug, Deserialize)]
pub struct DeltaMicSpec {
    pub sample_ids: Vec<String>,
    #[serde(default)]
    pub feature_names: Option<Vec<String>>,
    /// Binary feature x sample matrix (`n_features` rows of length `n_samples`).
    #[serde(alias = "matrix")]
    pub features: Vec<Vec<BinaryCell>>,
    /// One interval-censored log2 MIC per sample: `[lo, hi]`, `{"lo", "hi"}`,
    /// `{"log2", "censor"}`, or MIC string. `null` or `"-inf"`/`"inf"` denotes
    /// an unbounded plate end.
    pub mics: Vec<serde_json::Value>,
    /// Optional second-plate reading per sample.
    #[serde(default)]
    pub rep2: Option<Vec<Option<serde_json::Value>>>,
    /// Optional lab identifier (integer or string) per sample.
    #[serde(default, alias = "lab_id")]
    pub lab_ids: Option<Vec<serde_json::Value>>,
    /// Optional Newick tip name per sample when multiple isolates share a clone
    /// tip in `--tree` or `newick`. Defaults to `sample_ids`.
    #[serde(default)]
    pub tip_ids: Option<Vec<String>>,
    /// Optional inline rooted Newick tree (overridden by `--tree`).
    #[serde(default)]
    pub newick: Option<String>,
    /// Distance metric used when building an automatic UPGMA tree.
    #[serde(default)]
    pub distance_metric: Option<DistanceMetric>,
    /// Optional analysis parameter overrides.
    #[serde(default)]
    pub config: Option<DeltaMicConfigSpec>,
}

/// Complete report emitted by standalone `grm delta-mic`.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct StandaloneDeltaMicReport {
    #[serde(flatten)]
    pub report: DeltaMicReport,
    pub feature_names: Vec<String>,
    pub tree_source: String,
    pub n_samples: usize,
    pub n_tips: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub resolved_polytomies: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lab_id_map: Option<BTreeMap<u32, String>>,
}

/// Runs `delta_mic_sister::analyze` on a parsed standalone [`DeltaMicSpec`] and
/// optional external Newick `--tree` path.
pub fn run_standalone_spec(
    spec: &DeltaMicSpec,
    tree_override: Option<&Path>,
) -> Result<StandaloneDeltaMicReport> {
    let n_samples = spec.sample_ids.len();
    ensure!(
        n_samples >= 2,
        "delta-mic spec needs at least 2 samples, got {n_samples}"
    );
    ensure!(
        spec.mics.len() == n_samples,
        "delta-mic spec has {n_samples} sample_ids and {} mics",
        spec.mics.len()
    );
    let mics: Vec<MicInterval> = spec
        .mics
        .iter()
        .enumerate()
        .map(|(i, v)| {
            parse_json_interval(v)
                .with_context(|| format!("sample {i} ({:?}): invalid mic", spec.sample_ids[i]))
        })
        .collect::<Result<_>>()?;

    let rep2: Vec<Option<MicInterval>> = match &spec.rep2 {
        Some(list) => {
            ensure!(
                list.len() == n_samples,
                "delta-mic spec has {n_samples} samples and {} rep2 entries",
                list.len()
            );
            list.iter()
                .enumerate()
                .map(|(i, opt)| match opt {
                    Some(v) if !v.is_null() => parse_json_interval(v)
                        .with_context(|| {
                            format!("sample {i} ({:?}): invalid rep2", spec.sample_ids[i])
                        })
                        .map(Some),
                    _ => Ok(None),
                })
                .collect::<Result<_>>()?
        }
        None => vec![None; n_samples],
    };

    let raw_labs: Vec<Option<String>> = match &spec.lab_ids {
        Some(list) => {
            ensure!(
                list.len() == n_samples,
                "delta-mic spec has {n_samples} samples and {} lab_ids entries",
                list.len()
            );
            list.iter()
                .enumerate()
                .map(|(i, v)| match v {
                    serde_json::Value::Null => Ok(None),
                    serde_json::Value::String(s) => {
                        let t = s.trim();
                        Ok((!t.is_empty()).then(|| t.to_string()))
                    }
                    serde_json::Value::Number(n) => Ok(Some(n.to_string())),
                    other => bail!(
                        "sample {i} ({:?}): invalid lab_id {other} (expected string, integer, or null)",
                        spec.sample_ids[i]
                    ),
                })
                .collect::<Result<_>>()?
        }
        None => vec![None; n_samples],
    };
    let (lab_ids, lab_id_map) = resolve_lab_ids(&raw_labs);

    let n_features = spec.features.len();
    let feature_names = match &spec.feature_names {
        Some(names) => {
            ensure!(
                names.len() == n_features,
                "delta-mic spec has {n_features} feature rows and {} feature_names",
                names.len()
            );
            names.clone()
        }
        None => (0..n_features).map(|f| format!("f{f}")).collect(),
    };

    let mut matrix = BitMatrix::with_cols(n_samples);
    for (f, row) in spec.features.iter().enumerate() {
        ensure!(
            row.len() == n_samples,
            "feature {f} ({:?}) has {} entries, expected {n_samples}",
            feature_names[f],
            row.len()
        );
        let b = Bits::from_indices(
            n_samples,
            row.iter().enumerate().filter_map(|(i, c)| c.0.then_some(i)),
        );
        matrix.push_row(b.words());
    }

    let (tree, sample_tips, tree_source, resolved_polytomies) = if let Some(path) = tree_override {
        let parsed = phylogeny::load_newick(path)?;
        let tip_keys = spec.tip_ids.as_deref().unwrap_or(&spec.sample_ids);
        ensure!(
            tip_keys.len() == n_samples,
            "delta-mic spec has {n_samples} samples and {} tip_ids",
            tip_keys.len()
        );
        let aligned = parsed.align_samples(tip_keys)?;
        (
            aligned.tree,
            aligned.sample_tips,
            "newick".to_string(),
            Some(parsed.resolved_polytomies),
        )
    } else if let Some(ref nwk) = spec.newick {
        let parsed = phylogeny::parse_newick(nwk)?;
        let tip_keys = spec.tip_ids.as_deref().unwrap_or(&spec.sample_ids);
        ensure!(
            tip_keys.len() == n_samples,
            "delta-mic spec has {n_samples} samples and {} tip_ids",
            tip_keys.len()
        );
        let aligned = parsed.align_samples(tip_keys)?;
        (
            aligned.tree,
            aligned.sample_tips,
            "newick".to_string(),
            Some(parsed.resolved_polytomies),
        )
    } else {
        ensure!(
            spec.tip_ids.is_none(),
            "tip_ids requires a Newick tree via --tree or spec.newick"
        );
        let metric = spec.distance_metric.unwrap_or_default();
        let upgma = phylogeny::upgma_tree_from_bitmatrix(&matrix, &Bits::ones(n_samples), metric)?;
        let tips: Vec<usize> = upgma
            .sample_to_tip
            .into_iter()
            .map(|t| t.expect("all samples are active"))
            .collect();
        (upgma.tree, tips, metric.name().to_string(), None)
    };

    let observations: Vec<MicObservation> = (0..n_samples)
        .map(|i| MicObservation {
            tip: sample_tips[i],
            mic: mics[i],
            rep2: rep2[i],
            lab_id: lab_ids[i],
        })
        .collect();
    let config = match spec.config.clone() {
        Some(patch) => patch.into_config()?,
        None => DeltaMicConfig::default(),
    };
    let n_tips = tree.n_tips();
    let mut report = analyze(&tree, &matrix, &observations, &config)?;
    for list in [&mut report.findings, &mut report.lab_confounded_findings] {
        for finding in list.iter_mut() {
            let resolved = finding
                .co_occurring_stronger_feature
                .as_deref()
                .and_then(|s| s.parse::<usize>().ok())
                .and_then(|idx| feature_names.get(idx))
                .cloned();
            if let Some(name) = resolved {
                finding.co_occurring_stronger_feature = Some(name);
            }
        }
    }
    Ok(StandaloneDeltaMicReport {
        report,
        feature_names,
        tree_source,
        n_samples,
        n_tips,
        resolved_polytomies,
        lab_id_map,
    })
}

/// Reads `<input>` JSON, runs `delta_mic_sister`, and writes the JSON report
/// atomically to `<out>`.
pub fn run_standalone_file(
    input: &Path,
    tree_override: Option<&Path>,
    out: &Path,
) -> Result<StandaloneDeltaMicReport> {
    let raw = std::fs::read(input).with_context(|| format!("read {}", input.display()))?;
    let spec: DeltaMicSpec =
        serde_json::from_slice(&raw).with_context(|| format!("parse {}", input.display()))?;
    let output = run_standalone_spec(&spec, tree_override)?;
    crate::layout::ensure_parent(out)?;
    let bytes = serde_json::to_vec_pretty(&output)?;
    let tmp = out.with_extension("json.tmp");
    std::fs::write(&tmp, &bytes).with_context(|| format!("write {}", tmp.display()))?;
    std::fs::rename(&tmp, out).with_context(|| format!("replace {}", out.display()))?;
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::seq::SliceRandom;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    // The generator the prototypes were measured on, ported from the pinned
    // Python one: a balanced tree over 256 tips with 8 isolates each, clade
    // baseline shifts down to 4-tip blocks, and 220 features.
    const N_TIPS: usize = 256;
    const PER_TIP: usize = 8;
    const SIGMA_LAB: f64 = 0.70;
    /// Marks clade 0..64, whose baseline is 4.2 dilutions higher. No effect.
    const F0: usize = 0;
    /// f1..f10 mark clade 64..96 together. f1 adds 4.0 dilutions.
    const F1: usize = 1;
    /// +1.7 dilutions at five 2-tip clades, far below the breakpoint.
    const F11: usize = 11;
    /// -3.8 dilutions at four 2-tip clades inside the resistant clade.
    const F12: usize = 12;
    /// +4.2 dilutions at six single tips.
    const F13: usize = 13;
    /// No effect, at eight 2-tip clades all read by one lab. Only with
    /// `lab_marker`.
    const F_LAB: usize = 220;
    const F11_STARTS: [usize; 5] = [100, 132, 164, 196, 228];
    const F12_STARTS: [usize; 4] = [4, 20, 36, 52];
    const F13_TIPS: [usize; 6] = [110, 142, 174, 206, 238, 250];
    const F_LAB_STARTS: [usize; 8] = [104, 120, 136, 152, 168, 184, 200, 232];
    const SEEDS: [u64; 5] = [901, 902, 903, 904, 905];

    struct Options {
        gross_rate: f64,
        /// Highest well of the plate, in log2.
        ceiling: f64,
        /// False removes the four effects and keeps the clade baselines.
        effects: bool,
        /// Adds `F_LAB` and lab ids. Lab 9 reads 1.5 dilutions high.
        lab_marker: bool,
    }

    impl Default for Options {
        fn default() -> Self {
            Options {
                gross_rate: 0.03,
                ceiling: 5.0,
                effects: true,
                lab_marker: false,
            }
        }
    }

    struct Sim {
        tree: PhylogenyTree,
        /// `[tip][feature]`
        tip_genotypes: Vec<Vec<bool>>,
        /// The tip each sample's genome and MIC come from.
        source: Vec<usize>,
        /// Latent log2 MIC of each tip.
        truth: Vec<f64>,
        observations: Vec<MicObservation>,
    }

    impl Sim {
        fn matrix(&self) -> BitMatrix {
            let n_features = self.tip_genotypes[0].len();
            let mut matrix = BitMatrix::with_cols(self.source.len());
            for feature in 0..n_features {
                let carriers = (0..self.source.len())
                    .filter(|&sample| self.tip_genotypes[self.source[sample]][feature]);
                matrix.push_row(Bits::from_indices(self.source.len(), carriers).words());
            }
            matrix
        }

        /// The first-plate readings of each tip, as simulated.
        fn readings_by_tip(&self) -> Vec<Vec<MicInterval>> {
            self.observations
                .chunks(PER_TIP)
                .map(|tip| tip.iter().map(|o| o.mic).collect())
                .collect()
        }

        fn report(&self, config: &DeltaMicConfig) -> DeltaMicReport {
            analyze(&self.tree, &self.matrix(), &self.observations, config).unwrap()
        }
    }

    fn normal(rng: &mut ChaCha8Rng) -> f64 {
        let radius = (-2.0 * (1.0 - rng.random::<f64>()).ln()).sqrt();
        radius * (2.0 * std::f64::consts::PI * rng.random::<f64>()).cos()
    }

    fn quantize(y: f64, ceiling: f64) -> MicInterval {
        let (lo, hi) = if y <= -3.0 {
            (f64::NEG_INFINITY, -3.0)
        } else if y > ceiling {
            (ceiling, f64::INFINITY)
        } else {
            (y.ceil() - 1.0, y.ceil())
        };
        MicInterval { lo, hi }
    }

    fn mark(genotypes: &mut [Vec<bool>], tips: std::ops::Range<usize>, feature: usize) {
        for row in &mut genotypes[tips] {
            row[feature] = true;
        }
    }

    fn simulate(seed: u64, options: &Options) -> Sim {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let n_features = if options.lab_marker { 221 } else { 220 };
        let mut genotypes = vec![vec![false; n_features]; N_TIPS];
        let mut base = vec![-1.5; N_TIPS];
        for depth in 1..7u32 {
            let sd = 0.55 / f64::from(depth).sqrt();
            for block in base.chunks_mut(N_TIPS >> depth) {
                let shift = sd * normal(&mut rng);
                block.iter_mut().for_each(|b| *b += shift);
            }
        }
        base[..64].iter_mut().for_each(|b| *b += 4.2);
        mark(&mut genotypes, 0..64, F0);
        for feature in F1..F1 + 10 {
            mark(&mut genotypes, 64..96, feature);
        }
        for start in F11_STARTS {
            mark(&mut genotypes, start..start + 2, F11);
        }
        for start in F12_STARTS {
            mark(&mut genotypes, start..start + 2, F12);
        }
        for tip in F13_TIPS {
            mark(&mut genotypes, tip..tip + 1, F13);
        }
        // Hitchhikers: each shares one origin with a causal feature and
        // also marks one unrelated 8-tip block.
        let mut feature = 14;
        let hitchhikers = [
            (F11_STARTS.map(|s| s..s + 2).to_vec(), 4, 12..32),
            (F12_STARTS.map(|s| s..s + 2).to_vec(), 4, 0..8),
            (F13_TIPS.map(|t| t..t + 1).to_vec(), 3, 12..32),
        ];
        for (origins, per_origin, blocks) in hitchhikers {
            for origin in origins {
                for _ in 0..per_origin {
                    mark(&mut genotypes, origin.clone(), feature);
                    let block = rng.random_range(blocks.clone()) * 8;
                    mark(&mut genotypes, block..block + 8, feature);
                    feature += 1;
                }
            }
        }
        // Neutral features: one to three whole clades each.
        while feature < 220 {
            let depth: u32 = rng.random_range(2..7);
            let block = N_TIPS >> depth;
            for _ in 0..[1, 1, 2, 3][rng.random_range(0..4)] {
                let start = rng.random_range(0..1 << depth) * block;
                mark(&mut genotypes, start..start + block, feature);
            }
            feature += 1;
        }
        if options.lab_marker {
            for start in F_LAB_STARTS {
                mark(&mut genotypes, start..start + 2, F_LAB);
            }
        }

        let effect = |tip: usize, feature: usize, size: f64| {
            if options.effects && genotypes[tip][feature] {
                size
            } else {
                0.0
            }
        };
        let truth: Vec<f64> = (0..N_TIPS)
            .map(|tip| {
                base[tip]
                    + effect(tip, F1, 4.0)
                    + effect(tip, F11, 1.7)
                    + effect(tip, F12, -3.8)
                    + effect(tip, F13, 4.2)
            })
            .collect();

        let mut source = Vec::new();
        let mut observations = Vec::new();
        for tip in 0..N_TIPS {
            let lab = if !options.lab_marker {
                None
            } else if genotypes[tip][F_LAB] {
                Some(9)
            } else {
                Some((tip / 32 % 2) as u32)
            };
            let lab_shift = if lab == Some(9) { 1.5 } else { 0.0 };
            for _ in 0..PER_TIP {
                let gross = if rng.random::<f64>() < options.gross_rate {
                    if rng.random_bool(0.5) { 4.0 } else { -4.0 }
                } else {
                    0.0
                };
                let first = truth[tip] + lab_shift + SIGMA_LAB * normal(&mut rng) + gross;
                let second = truth[tip] + lab_shift + SIGMA_LAB * normal(&mut rng);
                source.push(tip);
                observations.push(MicObservation {
                    tip,
                    mic: quantize(first, options.ceiling),
                    rep2: Some(quantize(second, options.ceiling)),
                    lab_id: lab,
                });
            }
        }
        Sim {
            tree: PhylogenyTree::balanced(N_TIPS).unwrap(),
            tip_genotypes: genotypes,
            source,
            truth,
            observations,
        }
    }

    fn called(report: &DeltaMicReport) -> Vec<usize> {
        let mut features: Vec<usize> = report.findings.iter().map(|f| f.feature).collect();
        features.sort_unstable();
        features
    }

    fn finding(report: &DeltaMicReport, feature: usize) -> &DeltaMicFinding {
        report
            .findings
            .iter()
            .find(|f| f.feature == feature)
            .unwrap_or_else(|| panic!("feature {feature} was not called"))
    }

    fn close(actual: f64, expected: f64, tolerance: f64) -> bool {
        (actual - expected).abs() <= tolerance
    }

    #[test]
    fn normal_and_student_t_functions_match_reference_values() {
        for (x, expected) in [
            (0.0, 1.0),
            (0.5, 0.479_500_122_186_953_5),
            (1.0, 0.157_299_207_050_285_13),
            (2.0, 0.004_677_734_981_047_266),
            (3.0, 2.209_049_699_858_544e-5),
            (-1.0, 1.842_700_792_949_715),
        ] {
            assert!(
                close(erfc(x), expected, 1e-14 * expected.max(1.0)),
                "erfc({x}) = {}",
                erfc(x)
            );
        }
        assert!(close(
            interval_probability(-1.96, 1.96),
            0.950_004_209_703_559,
            1e-12
        ));
        assert!(close(
            interval_probability(f64::NEG_INFINITY, 0.0),
            0.5,
            1e-15
        ));
        // 97.5% points of Student t: each has a two-sided p of 0.05.
        for (t, df) in [
            (12.706_204_736, 1.0),
            (4.302_652_730, 2.0),
            (2.776_445_105, 4.0),
        ] {
            assert!(close(student_t_two_sided(t, df), 0.05, 1e-9));
        }
    }

    #[test]
    fn censored_mean_matches_closed_forms() {
        let above_2 = MicInterval {
            lo: 2.0,
            hi: f64::INFINITY,
        };
        let up_to_2 = MicInterval {
            lo: f64::NEG_INFINITY,
            hi: 2.0,
        };
        // One interval: the likelihood is symmetric about its midpoint.
        let one = censored_mean(&[(MicInterval { lo: 1.0, hi: 2.0 }, 1.0)], 0.7);
        assert!(close(one.value, 1.5, 1e-9));
        assert_eq!(one.off_plate, OffPlate::No);

        // One reading above 2 and one at or below 2: the mean is 2 exactly.
        let split = censored_mean(&[(above_2, 1.0), (up_to_2, 1.0)], 0.7);
        assert!(close(split.value, 2.0, 1e-9));
        // Three times the weight on the upper one puts 3/4 of the
        // distribution above 2.
        let tilted = censored_mean(&[(above_2, 3.0), (up_to_2, 1.0)], 0.7);
        assert!(close(upper_tail((2.0 - tilted.value) / 0.7), 0.75, 1e-9));

        // 16 readings all above 2: the bound solves Phi(z)^16 = 1/2. A
        // seventeenth reading with almost no weight does not change that.
        let mut above = vec![(above_2, 1.0); 16];
        let bound = censored_mean(&above, 0.7);
        assert_eq!(bound.off_plate, OffPlate::AllAbove);
        let z = (bound.value - 2.0) / 0.7;
        assert!(close((1.0 - upper_tail(z)).powi(16), 0.5, 1e-9));
        above.push((MicInterval { lo: -2.0, hi: -1.0 }, 0.01));
        let with_error = censored_mean(&above, 0.7);
        assert_eq!(with_error.off_plate, OffPlate::AllAbove);
        assert_eq!(with_error.value, bound.value);

        let below = vec![(up_to_2, 1.0); 16];
        let mirrored = censored_mean(&below, 0.7);
        assert_eq!(mirrored.off_plate, OffPlate::AllBelow);
        assert!(close(mirrored.value, 4.0 - bound.value, 1e-9));
    }

    #[test]
    fn trees_from_parents_and_fitch_origins() {
        // The balanced tree and the same tree written out as parents.
        let balanced = PhylogenyTree::balanced(4).unwrap();
        let parents = [Some(4), Some(4), Some(5), Some(5), Some(6), Some(6), None];
        let written = PhylogenyTree::from_parents(4, &parents).unwrap();
        assert_eq!(balanced.parent, written.parent);
        assert_eq!(balanced.sibling(0), Some(1));
        assert_eq!(balanced.sibling(4), Some(5));
        assert_eq!(balanced.sibling(6), None);
        assert_eq!(balanced.tips_under(5), &[2, 3]);

        // Three carriers of four: the root has the feature and tip 3 lost it.
        let carrier = [true, true, true, false];
        let origins = balanced.fitch_origins(&carrier);
        let loss_of_tip_3 = Origin {
            node: 3,
            kind: OriginKind::Loss,
        };
        assert_eq!(origins, vec![loss_of_tip_3]);
        assert_eq!(
            balanced.sides(loss_of_tip_3, &carrier),
            Some((vec![2], vec![3]))
        );
        // Two sister carriers of four. Presence and absence cost the same
        // at the root, so the root is absent and the clade (0, 1) gained it.
        let carrier = [true, true, false, false];
        let gain_of_clade = Origin {
            node: 4,
            kind: OriginKind::Gain,
        };
        assert_eq!(balanced.fitch_origins(&carrier), vec![gain_of_clade]);
        assert_eq!(
            balanced.sides(gain_of_clade, &carrier),
            Some((vec![0, 1], vec![2, 3]))
        );
        // Two carriers that are not sisters: one gain per tip.
        let gains: Vec<usize> = balanced
            .fitch_origins(&[true, false, true, false])
            .iter()
            .map(|origin| origin.node)
            .collect();
        assert_eq!(gains, vec![0, 2]);

        // A ladder: (((((0, 1), 2), 3), 4), 5). The clade of tips 0 to 3
        // gained the feature and tip 1 then lost it.
        let ladder = PhylogenyTree::from_parents(
            6,
            &[
                Some(6),
                Some(6),
                Some(7),
                Some(8),
                Some(9),
                Some(10),
                Some(7),
                Some(8),
                Some(9),
                Some(10),
                None,
            ],
        )
        .unwrap();
        let carrier = [true, false, true, true, false, false];
        let origins = ladder.fitch_origins(&carrier);
        assert_eq!(
            origins,
            vec![
                Origin {
                    node: 1,
                    kind: OriginKind::Loss
                },
                Origin {
                    node: 8,
                    kind: OriginKind::Gain
                },
            ]
        );
        // The loss compares tip 1 with its carrier sister, and the gain
        // compares the clade's carriers with the next tip out.
        assert_eq!(ladder.sides(origins[0], &carrier), Some((vec![0], vec![1])));
        assert_eq!(
            ladder.sides(origins[1], &carrier),
            Some((vec![0, 2, 3], vec![4]))
        );

        // Cutting tip 2 joins (0, 1) directly to tip 3.
        let (cut, new_tip) = ladder
            .restrict(&[true, true, false, true, true, true])
            .unwrap();
        assert_eq!(
            new_tip,
            vec![Some(0), Some(1), None, Some(2), Some(3), Some(4)]
        );
        assert_eq!(cut.n_tips(), 5);
        assert_eq!(cut.sibling(cut.parent[0].unwrap()), Some(2));

        assert!(PhylogenyTree::balanced(6).is_err());
        assert!(PhylogenyTree::from_parents(2, &[Some(2), None, None]).is_err());
        assert!(PhylogenyTree::from_parents(2, &[Some(2), Some(1), None]).is_err());
    }

    #[test]
    fn origin_test_matches_a_hand_computed_example() {
        // Eight tips, one sample each. The feature was gained at tips 0, 2
        // and 4, and each carrier reads 1, 3 and 5 dilutions above its
        // sister tip. Mean 3, variance between origins 4, so the standard
        // error is sqrt(4 / 3) and t = 3 / sqrt(4 / 3) on 2 degrees of
        // freedom, where p = 1 - t / sqrt(t^2 + 2).
        let tree = PhylogenyTree::balanced(8).unwrap();
        let mut matrix = BitMatrix::with_cols(8);
        matrix.push_row(Bits::from_indices(8, [0, 2, 4]).words());
        let his = [1.0, 0.0, 3.0, 0.0, 5.0, 0.0, 0.0, 0.0];
        let observations: Vec<MicObservation> = his
            .iter()
            .enumerate()
            .map(|(tip, &hi)| MicObservation {
                tip,
                mic: MicInterval { lo: hi - 1.0, hi },
                rep2: None,
                lab_id: None,
            })
            .collect();
        let config = DeltaMicConfig {
            alpha: 0.2,
            ..DeltaMicConfig::default()
        };
        let report = analyze(&tree, &matrix, &observations, &config).unwrap();

        assert_eq!(report.contract, "grm-delta-mic-sister-v1");
        assert!(report.pruned_samples.is_empty());
        assert_eq!((report.n_features_tested, report.n_origins_tested), (1, 3));
        // No tip has two readings, so the configured value is used.
        assert_eq!(report.sigma_log2, 0.5);
        let found = finding(&report, 0);
        let t = 3.0 / (4.0f64 / 3.0).sqrt();
        assert!(close(found.delta_mic_log2, 3.0, 1e-9));
        assert!(close(found.se, (4.0f64 / 3.0).sqrt(), 1e-9));
        assert!(close(found.t_stat, t, 1e-9));
        assert!(close(found.p_value, 1.0 - t / (t * t + 2.0).sqrt(), 1e-9));
        assert_eq!(found.n_origins, 3);
        assert_eq!(found.direction, Direction::Positive);
        assert_eq!(found.cross_lab_replicated, None);
        assert!(report.explanation1_vs_2_summary.repeat_plate.is_empty());

        // The same data does not pass at the default alpha.
        let strict = analyze(&tree, &matrix, &observations, &DeltaMicConfig::default()).unwrap();
        assert!(strict.findings.is_empty());

        let mut bad = observations.clone();
        bad[3].mic = MicInterval { lo: 2.0, hi: 1.0 };
        assert!(analyze(&tree, &matrix, &bad, &config).is_err());
        bad[3] = observations[3];
        bad[3].tip = 8;
        assert!(analyze(&tree, &matrix, &bad, &config).is_err());
        assert!(analyze(&tree, &matrix, &observations[..7], &config).is_err());
    }

    #[test]
    fn sub_breakpoint_modifier_is_found_where_binary_calls_miss_it() {
        for seed in SEEDS {
            let sim = simulate(seed, &Options::default());
            let report = sim.report(&DeltaMicConfig::default());
            let found = finding(&report, F11);
            assert!(close(found.delta_mic_log2, 1.7, 0.5), "seed {seed}");
            assert_eq!(found.direction, Direction::Positive);
            assert_eq!(found.n_origins, 5);
            assert_eq!(found.bundle_members, vec![F11]);
            assert_eq!(found.bundle_size, 1);
            assert!(found.identifiable_single_locus);

            // The same isolates as S or R: resistant when the reading is
            // above 1, which is the generator's binary call. The carriers
            // read about 0.2 and their sisters about -1.5, so nearly every
            // isolate on both sides is susceptible.
            let mut binary = simulate(seed, &Options::default());
            for observation in &mut binary.observations {
                let resistant = observation.mic.lo >= 1.0;
                observation.mic = if resistant {
                    MicInterval {
                        lo: 1.0,
                        hi: f64::INFINITY,
                    }
                } else {
                    MicInterval {
                        lo: f64::NEG_INFINITY,
                        hi: 1.0,
                    }
                };
                observation.rep2 = None;
            }
            let report = binary.report(&DeltaMicConfig::default());
            assert!(!called(&report).contains(&F11), "seed {seed}");
        }
    }

    #[test]
    fn susceptible_carrier_attenuator_is_found_with_a_negative_sign() {
        for seed in SEEDS {
            let report = simulate(seed, &Options::default()).report(&DeltaMicConfig::default());
            let found = finding(&report, F12);
            assert!(close(found.delta_mic_log2, -3.8, 0.5), "seed {seed}");
            assert_eq!(found.direction, Direction::Negative);
            assert!(found.t_stat < 0.0);
            assert_eq!(found.n_origins, 4);
            assert_eq!(found.bundle_members, vec![F12]);
            assert!(found.identifiable_single_locus);
        }
    }

    #[test]
    fn horizontally_acquired_determinant_is_found_at_six_single_tips() {
        for seed in SEEDS {
            let report = simulate(seed, &Options::default()).report(&DeltaMicConfig::default());
            let found = finding(&report, F13);
            assert!(close(found.delta_mic_log2, 4.2, 0.5), "seed {seed}");
            assert_eq!(found.direction, Direction::Positive);
            assert_eq!(found.n_origins, 6);
            assert_eq!(found.bundle_members, vec![F13]);
            assert!(found.identifiable_single_locus);
            // Each finding was measured again on the second plate.
            let repeat = &report.explanation1_vs_2_summary.repeat_plate;
            assert_eq!(repeat.len(), report.findings.len());
            assert!(repeat.iter().all(|check| check.same_direction));
        }
    }

    #[test]
    fn single_origin_features_are_listed_apart_and_never_called() {
        for seed in SEEDS {
            let report = simulate(seed, &Options::default()).report(&DeltaMicConfig::default());
            // The clonal decoy and the locked bundle have one origin each.
            assert_eq!(called(&report), vec![F11, F12, F13], "seed {seed}");
            assert!(report.pruned_samples.is_empty() && report.pruned_tips.is_empty());

            let bundle_of = |feature: usize| {
                let mut holding = report
                    .single_origin_bundles
                    .iter()
                    .filter(|b| b.bundle_members.contains(&feature));
                let bundle = holding.next().expect("listed");
                assert!(holding.next().is_none());
                bundle
            };
            let locked = bundle_of(F1);
            assert!((F1..F1 + 10).all(|f| locked.bundle_members.contains(&f)));
            assert!(locked.bundle_size >= 10);
            assert_eq!(locked.bundle_size, locked.bundle_members.len());
            assert!(!locked.identifiable_single_locus);
            assert!(!locked.bundle_members.contains(&F0));
            assert_eq!(locked.direction, Direction::Positive);

            assert!(!bundle_of(F0).identifiable_single_locus);
        }
    }

    #[test]
    fn clade_only_null_gives_no_findings() {
        for seed in SEEDS {
            let options = Options {
                effects: false,
                ..Options::default()
            };
            for multiple_testing in [
                MultipleTesting::BenjaminiHochberg,
                MultipleTesting::Bonferroni,
            ] {
                let config = DeltaMicConfig {
                    multiple_testing,
                    ..DeltaMicConfig::default()
                };
                let report = simulate(seed, &options).report(&config);
                assert!(report.n_features_tested > 50);
                assert_eq!(called(&report), Vec::<usize>::new(), "seed {seed}");
                // The decoy marks a clade that reads 4.2 dilutions higher
                // for another reason. Its one contrast is large, which is
                // why one origin is never taken as a test.
                let decoy = report
                    .single_origin_bundles
                    .iter()
                    .find(|b| b.bundle_members.contains(&F0))
                    .expect("listed");
                assert!(decoy.delta_mic_log2 > 2.5, "seed {seed}");
                assert!(!decoy.identifiable_single_locus);
            }
        }
    }

    #[test]
    fn one_reading_in_five_off_by_four_dilutions_is_weighted_down() {
        let options = Options {
            gross_rate: 0.20,
            ..Options::default()
        };
        let unweighted = DeltaMicConfig {
            robust_weighting: false,
            ..DeltaMicConfig::default()
        };
        let truth = [(F11, 1.7), (F12, -3.8), (F13, 4.2)];
        let (mut all_three, mut all_three_unweighted) = (0, 0);
        for seed in SEEDS {
            let sim = simulate(seed, &options);
            let report = sim.report(&DeltaMicConfig::default());
            // No false feature in any seed, and every feature found is
            // alone in its bundle with an estimate near the truth.
            for found in &report.findings {
                let (_, size) = truth
                    .iter()
                    .find(|(feature, _)| *feature == found.feature)
                    .unwrap_or_else(|| panic!("seed {seed}: false feature {}", found.feature));
                assert!(close(found.delta_mic_log2, *size, 0.6), "seed {seed}");
                assert_eq!(found.bundle_members, vec![found.feature]);
            }
            assert!(called(&report).contains(&F12), "seed {seed}");
            all_three += usize::from(called(&report) == vec![F11, F12, F13]);
            // About 410 of the 2,048 readings are gross errors.
            assert!((380..500).contains(&report.n_downweighted_readings));
            assert!(close(report.sigma_log2, SIGMA_LAB, 0.15), "seed {seed}");

            let plain = sim.report(&unweighted);
            assert!(plain.sigma_log2 > 1.5 * SIGMA_LAB, "seed {seed}");
            assert_eq!(plain.n_downweighted_readings, 0);
            all_three_unweighted += usize::from(called(&plain) == vec![F11, F12, F13]);

            // Tip means against the truth, with and without the weights.
            let rmse = |config: &DeltaMicConfig| -> f64 {
                let readings = Readings::fit(sim.readings_by_tip(), config);
                let squared: f64 = (0..N_TIPS)
                    .map(|tip| (readings.side(&[tip]).value - sim.truth[tip]).powi(2))
                    .sum();
                (squared / N_TIPS as f64).sqrt()
            };
            let (weighted, plain) = (rmse(&DeltaMicConfig::default()), rmse(&unweighted));
            assert!(
                plain > 1.25 * weighted,
                "seed {seed}: {plain} vs {weighted}"
            );
        }
        // A tip where half of the eight readings are errors cannot be put
        // right from its own readings, and one such tip at an origin costs
        // the feature its call. That happens in two of these five seeds.
        assert_eq!((all_three, all_three_unweighted), (3, 0));
    }

    #[test]
    fn lowered_plate_ceiling_keeps_the_attenuator_effect_size() {
        // With the top well at 2, most readings of the resistant clade are
        // "above 2". Counting those as 3, the next step up, pulls the
        // difference toward zero. On partially censored origins where at least
        // one counted control reading falls on the plate, the censored fit
        // recovers the true -3.8 shift; on completely off-plate control clades,
        // `contrast` returns a conservative bound flagged by
        // `delta_mic_is_bound` with the right sign and magnitude <= 3.8.
        let options = Options {
            ceiling: 2.0,
            ..Options::default()
        };
        let (mut censored, mut identifiable_step, mut all_next_step, mut bound_sum) =
            (0.0, 0.0, 0.0, 0.0);
        let (mut n_identifiable, mut n_saturated_bound) = (0usize, 0usize);
        for seed in SEEDS {
            let sim = simulate(seed, &options);
            let report = sim.report(&DeltaMicConfig::default());
            assert!(called(&report).iter().all(|f| [F11, F12, F13].contains(f)));
            assert!(
                report
                    .findings
                    .iter()
                    .all(|f| f.bundle_members == vec![f.feature])
            );

            let readings = Readings::fit(sim.readings_by_tip(), &DeltaMicConfig::default());
            let step_mean = |tips: std::ops::Range<usize>| -> f64 {
                let readings = &sim.observations[tips.start * PER_TIP..tips.end * PER_TIP];
                let steps = readings.iter().map(|o| {
                    if o.mic.hi.is_finite() {
                        o.mic.hi
                    } else {
                        o.mic.lo + 1.0
                    }
                });
                steps.sum::<f64>() / readings.len() as f64
            };
            let mut seed_bound = 0usize;
            for start in F12_STARTS {
                let carriers = [start, start + 1];
                let controls = [start + 2, start + 3];
                let with = readings.side(&carriers);
                let without = readings.side(&controls);
                let contrast = readings
                    .contrast(&carriers, &controls)
                    .expect("the carriers read on the plate");
                assert_eq!(
                    contrast.is_bound,
                    with.off_plate != OffPlate::No || without.off_plate != OffPlate::No
                );
                let step = step_mean(start..start + 2) - step_mean(start + 2..start + 4);
                all_next_step += step;
                if !contrast.is_bound {
                    censored += contrast.delta;
                    identifiable_step += step;
                    n_identifiable += 1;
                } else {
                    assert_eq!(without.off_plate, OffPlate::AllAbove);
                    assert!(
                        contrast.delta < 0.0 && contrast.delta.abs() <= 3.8,
                        "seed {seed} origin {start}: bound contrast {} not negative/conservative",
                        contrast.delta
                    );
                    bound_sum += contrast.delta;
                    n_saturated_bound += 1;
                    seed_bound += 1;
                }
            }
            if let Some(f12) = report.findings.iter().find(|f| f.feature == F12) {
                assert_eq!(f12.n_censored_bound_contrasts, seed_bound);
                assert_eq!(f12.delta_mic_is_bound, seed_bound > 0);
            }
        }
        let origins = (SEEDS.len() * F12_STARTS.len()) as f64;
        assert!(n_identifiable >= 5 && n_saturated_bound >= 1);
        let censored = censored / n_identifiable as f64;
        let bound_mean = bound_sum / n_saturated_bound as f64;
        let identifiable_step = identifiable_step / n_identifiable as f64;
        let all_next_step = all_next_step / origins;
        assert!(close(censored, -3.8, 0.3), "censored {censored}");
        assert!(
            bound_mean < 0.0 && bound_mean.abs() < 3.8,
            "bound mean {bound_mean} must be negative and strictly conservative"
        );
        assert!(
            identifiable_step > censored,
            "next-step mean {identifiable_step} was not pulled closer to zero than {censored}"
        );
        assert!(all_next_step > -3.4, "next step {all_next_step}");

        // Controlled 8-origin non-ceiling-saturated cohort (true shift -3.8):
        // ~70% of control readings exceed the ceiling of 2.0, yet every origin
        // retains on-plate control readings so all 8 contrasts are identifiable
        // (`delta_mic_is_bound == false`) and recover -3.8 +/- 0.3.
        let tree = PhylogenyTree::balanced(32).unwrap();
        let cfg = DeltaMicConfig {
            enable_outlier_pruning: false,
            ..DeltaMicConfig::default()
        };
        fn build_cohort(
            per_tip: usize,
            sigma: f64,
            means: &dyn Fn(usize, bool) -> f64,
            seed: u64,
        ) -> (BitMatrix, Vec<MicObservation>) {
            let mut rng = ChaCha8Rng::seed_from_u64(seed);
            let n_samples = 32 * per_tip;
            let carriers = (0..n_samples).filter(|&s| (s / per_tip) % 4 < 2);
            let mut matrix = BitMatrix::with_cols(n_samples);
            matrix.push_row(Bits::from_indices(n_samples, carriers).words());
            let mut obs = Vec::with_capacity(n_samples);
            for tip in 0..32 {
                let origin_idx = tip / 4;
                let is_carrier = tip % 4 < 2;
                let mu = means(origin_idx, is_carrier);
                for _ in 0..per_tip {
                    let y = mu + sigma * normal(&mut rng);
                    obs.push(MicObservation {
                        tip,
                        mic: quantize_wide(y, -6.0, 2.0),
                        rep2: None,
                        lab_id: None,
                    });
                }
            }
            (matrix, obs)
        }

        let (mat_nc, obs_nc) = build_cohort(
            16,
            SIGMA_LAB,
            &|_origin, is_carrier| if is_carrier { -1.4 } else { 2.4 },
            0xCE11,
        );
        let rep_nc = analyze(&tree, &mat_nc, &obs_nc, &cfg).unwrap();
        let f_nc = finding(&rep_nc, 0);
        assert_eq!(f_nc.n_origins, 8);
        assert_eq!(f_nc.n_censored_bound_contrasts, 0);
        assert!(!f_nc.delta_mic_is_bound);
        assert_eq!(f_nc.direction, Direction::Negative);
        assert!(
            close(f_nc.delta_mic_log2, -3.8, 0.3),
            "8-origin partially censored delta {}",
            f_nc.delta_mic_log2
        );
        let step_of = |o: &MicObservation| {
            if o.mic.hi.is_finite() {
                o.mic.hi
            } else {
                o.mic.lo + 1.0
            }
        };
        let naive_step: f64 = (0..8)
            .map(|origin| {
                let mean_side = |lo_tip: usize, hi_tip: usize| -> f64 {
                    let slice = &obs_nc[lo_tip * 16..hi_tip * 16];
                    slice.iter().map(step_of).sum::<f64>() / slice.len() as f64
                };
                mean_side(origin * 4, origin * 4 + 2) - mean_side(origin * 4 + 2, origin * 4 + 4)
            })
            .sum::<f64>()
            / 8.0;
        assert!(
            naive_step > f_nc.delta_mic_log2 + 0.1,
            "naive step {naive_step} was not pulled closer to zero than {}",
            f_nc.delta_mic_log2
        );

        // Controlled 8-origin ceiling-saturated cohort (controls at +4.2 above
        // ceiling 2.0, carriers at +0.4, true shift -3.8): every origin uses a
        // conservative plate-edge bound and flags `delta_mic_is_bound == true`.
        let (mat_sat, obs_sat) = build_cohort(
            8,
            0.4,
            &|_origin, is_carrier| if is_carrier { 0.4 } else { 4.2 },
            0xCE12,
        );
        let rep_sat = analyze(&tree, &mat_sat, &obs_sat, &cfg).unwrap();
        let f_sat = finding(&rep_sat, 0);
        assert_eq!(f_sat.n_origins, 8);
        assert_eq!(f_sat.n_censored_bound_contrasts, 8);
        assert!(f_sat.delta_mic_is_bound);
        assert_eq!(f_sat.direction, Direction::Negative);
        assert!(
            f_sat.delta_mic_log2 < 0.0 && f_sat.delta_mic_log2.abs() < 3.8,
            "fully censored delta {} must be negative and strictly smaller in magnitude than 3.8",
            f_sat.delta_mic_log2
        );

        // Mixed 8-origin cohort (4 on-plate origins + 4 ceiling-saturated
        // origins, true shift -3.8 throughout): reports 4 bound contrasts and
        // sets `delta_mic_is_bound == true` with conservative magnitude < 3.8.
        let (mat_mix, obs_mix) = build_cohort(
            8,
            0.4,
            &|origin, is_carrier| {
                if origin < 4 {
                    if is_carrier { -3.0 } else { 0.8 }
                } else if is_carrier {
                    0.4
                } else {
                    4.2
                }
            },
            0xCE13,
        );
        let rep_mix = analyze(&tree, &mat_mix, &obs_mix, &cfg).unwrap();
        let f_mix = finding(&rep_mix, 0);
        assert_eq!(f_mix.n_origins, 8);
        assert_eq!(f_mix.n_censored_bound_contrasts, 4);
        assert!(f_mix.delta_mic_is_bound);
        assert_eq!(f_mix.direction, Direction::Negative);
        assert!(
            f_mix.delta_mic_log2 < 0.0 && f_mix.delta_mic_log2.abs() < 3.8,
            "mixed bound delta {} must be negative and strictly smaller in magnitude than 3.8",
            f_mix.delta_mic_log2
        );
    }

    #[test]
    fn contrast_rejects_overlapping_one_sided_censored_intervals() {
        let above_2 = MicInterval {
            lo: 2.0,
            hi: f64::INFINITY,
        };
        let exact_3_4 = MicInterval { lo: 3.0, hi: 4.0 };
        let at_most_8 = MicInterval {
            lo: f64::NEG_INFINITY,
            hi: 8.0,
        };
        let exact_1_2 = MicInterval { lo: 1.0, hi: 2.0 };
        let at_most_4 = MicInterval {
            lo: f64::NEG_INFINITY,
            hi: 4.0,
        };
        let at_most_2 = MicInterval {
            lo: f64::NEG_INFINITY,
            hi: 2.0,
        };
        let readings = Readings {
            by_tip: vec![
                vec![(above_2, 1.0)],
                vec![(exact_3_4, 1.0)],
                vec![(at_most_8, 1.0)],
                vec![(exact_1_2, 1.0)],
                vec![(at_most_4, 1.0)],
                vec![(at_most_2, 1.0)],
                vec![(above_2, 1.0); 10],
            ],
            sigma: 0.7,
        };

        // Carrier (2.0, +inf) vs control (3.0, 4.0] overlaps and must return None.
        assert!(readings.contrast(&[0], &[1]).is_none());
        // Carrier (-inf, 8.0] vs control (1.0, 2.0] overlaps and must return None.
        assert!(readings.contrast(&[2], &[3]).is_none());
        // Symmetric reversals must also return None.
        assert!(readings.contrast(&[1], &[0]).is_none());
        assert!(readings.contrast(&[3], &[2]).is_none());
        // Overlapping opposite-end censored clades: (2.0, +inf) vs (-inf, 4.0].
        assert!(readings.contrast(&[0], &[4]).is_none());
        assert!(readings.contrast(&[4], &[0]).is_none());
        // Touching opposite-end boundary (2.0, +inf) vs (-inf, 2.0] has zero gap.
        assert!(readings.contrast(&[0], &[5]).is_none());
        // Larger off-plate clade (k = 10) still cannot override interval overlap.
        assert!(readings.contrast(&[6], &[1]).is_none());
    }

    #[test]
    fn contrast_strictly_ordered_one_sided_uses_conservative_plate_edge_bound() {
        let above_8 = MicInterval {
            lo: 8.0,
            hi: f64::INFINITY,
        };
        let above_10 = MicInterval {
            lo: 10.0,
            hi: f64::INFINITY,
        };
        let exact_1_2 = MicInterval { lo: 1.0, hi: 2.0 };
        let above_2_2 = MicInterval {
            lo: 2.2,
            hi: f64::INFINITY,
        };
        let at_most_neg_1_2 = MicInterval {
            lo: f64::NEG_INFINITY,
            hi: -1.2,
        };
        let readings = Readings {
            by_tip: vec![
                vec![(above_8, 1.0)],
                vec![(above_8, 1.0); 10],
                vec![(exact_1_2, 1.0)],
                vec![(above_2_2, 1.0); 5],
                vec![(at_most_neg_1_2, 1.0); 5],
                vec![(above_8, 1.0), (above_10, 1.0)],
            ],
            sigma: 0.7,
        };

        let c1 = readings.contrast(&[0], &[2]).expect("k=1 ordered");
        let c10 = readings.contrast(&[1], &[2]).expect("k=10 ordered");
        assert!(close(c1.delta, 6.5, 1e-9));
        assert!(close(c10.delta, 6.5, 1e-9));
        assert!(close(c1.delta, c10.delta, 1e-12));
        assert!(close(c1.variance, c10.variance, 1e-12));

        // Reversing carrier and control flips the conservative bound cleanly.
        let rev = readings.contrast(&[2], &[1]).expect("reversed ordered");
        assert!(close(rev.delta, -6.5, 1e-9));

        // Strictly ordered opposite-end clades use the exact plate-edge gap.
        let opp = readings.contrast(&[3], &[4]).expect("opposite ends");
        assert!(close(opp.delta, 3.4, 1e-9));

        // Heterogeneous AllAbove plate edges use the conservative minimum lower bound.
        let het = readings.contrast(&[5], &[2]).expect("mixed edges");
        assert!(close(het.delta, 6.5, 1e-9));
    }

    #[test]
    fn swapped_tips_are_pruned_and_the_clonal_decoy_stays_uncalled() {
        let as_filed = DeltaMicConfig {
            enable_outlier_pruning: false,
            ..DeltaMicConfig::default()
        };
        let mut decoy_called_as_filed = 0;
        for seed in SEEDS {
            let mut sim = simulate(seed, &Options::default());
            // 26 of the 256 tips trade places in pairs: every isolate of
            // one is filed under the other. The genomes and MICs are whole.
            let mut rng = ChaCha8Rng::seed_from_u64(seed ^ 0x5eed);
            let mut order: Vec<usize> = (0..N_TIPS).collect();
            order.shuffle(&mut rng);
            let mut filed_under: Vec<usize> = (0..N_TIPS).collect();
            for pair in order[..26].chunks(2) {
                filed_under.swap(pair[0], pair[1]);
            }
            for (observation, &source) in sim.observations.iter_mut().zip(&sim.source) {
                observation.tip = filed_under[source];
            }
            let moved = |sample: usize| filed_under[sim.source[sample]] != sim.source[sample];

            // As filed, a misplaced tip is a new origin of whatever marks
            // its clade, and no seed gives the three true features alone.
            let unpruned = called(&sim.report(&as_filed));
            assert_ne!(unpruned, vec![F11, F12, F13], "seed {seed}");
            decoy_called_as_filed += usize::from(unpruned.contains(&F0));

            let report = sim.report(&DeltaMicConfig::default());
            assert_eq!(called(&report), vec![F11, F12, F13], "seed {seed}");
            assert!(report.findings.iter().all(|f| f.bundle_size == 1));
            // No correctly filed sample is dropped, and at least 24 of the
            // 26 moved tips are cut from the tree.
            assert!(report.pruned_samples.iter().all(|&s| moved(s)));
            assert!(report.pruned_tips.len() >= 24, "seed {seed}");
            assert_eq!(
                report.pruned_tips.len() * PER_TIP,
                report.pruned_samples.len()
            );
        }
        assert_eq!(decoy_called_as_filed, 3);
    }

    #[test]
    fn carriers_read_at_one_lab_raise_the_lab_warning() {
        let options = Options {
            lab_marker: true,
            ..Options::default()
        };
        for seed in SEEDS {
            let report = simulate(seed, &options).report(&DeltaMicConfig::default());
            // The marker has no effect. Lab 9 read all eight of its carrier
            // clades 1.5 dilutions high, and the data cannot tell that from
            // a real shift, so it is flagged and routed to
            // `lab_confounded_findings` (excluded from `findings`).
            let marker = report
                .lab_confounded_findings
                .iter()
                .find(|f| f.feature == F_LAB)
                .unwrap_or_else(|| panic!("seed {seed}: F_LAB was not routed to lab_confounded"));
            assert!(close(marker.delta_mic_log2, 1.5, 0.5), "seed {seed}");
            assert_eq!(marker.cross_lab_replicated, Some(false));
            let summary = &report.explanation1_vs_2_summary;
            assert_eq!(summary.single_lab_features, vec![F_LAB]);
            assert_eq!(summary.lab_confounded_features, vec![F_LAB]);
            assert_eq!(summary.warnings.len(), 1);
            assert!(summary.warnings[0].starts_with("feature 220: lab 9 read the carriers"));
            // A second plate at the same lab repeats the shift.
            let repeat = summary.repeat_plate.iter().find(|c| c.feature == F_LAB);
            assert!(repeat.is_some_and(|c| c.same_direction));

            // The true features have origins at two labs and no warning;
            // F_LAB is excluded from `report.findings`.
            for feature in [F11, F12, F13] {
                assert_eq!(finding(&report, feature).cross_lab_replicated, Some(true));
            }
            assert_eq!(called(&report), vec![F11, F12, F13], "seed {seed}");
        }
    }

    #[test]
    fn missing_lab_id_on_one_carrier_sample_keeps_lab_guard_active_and_warns() {
        let options = Options {
            lab_marker: true,
            ..Options::default()
        };
        let mut sim = simulate(901, &options);
        // Drop lab_id on a single carrier sample of F_LAB; the lab-confounding
        // guard must still run on the remaining known lab_ids and emit an
        // explicit missing-lab warning naming the missing-lab sample count.
        sim.observations[F_LAB_STARTS[0] * PER_TIP].lab_id = None;
        let report = sim.report(&DeltaMicConfig::default());

        assert_eq!(called(&report), vec![F11, F12, F13]);
        assert_eq!(report.lab_confounded_findings.len(), 1);
        let marker = &report.lab_confounded_findings[0];
        assert_eq!(marker.feature, F_LAB);
        assert_eq!(marker.cross_lab_replicated, Some(false));
        let summary = &report.explanation1_vs_2_summary;
        assert_eq!(summary.single_lab_features, vec![F_LAB]);
        assert_eq!(summary.lab_confounded_features, vec![F_LAB]);
        assert!(
            summary
                .warnings
                .iter()
                .any(|w| w.contains("feature 220: 1 sample(s)") && w.contains("lack lab_id")),
            "expected missing-lab warning for 1 sample, got {:?}",
            summary.warnings
        );
        assert!(
            summary
                .warnings
                .iter()
                .any(|w| w.starts_with("feature 220: lab 9 read the carriers")),
            "expected lab-confounding warning, got {:?}",
            summary.warnings
        );

        // Also dropping lab_id on one control sample must still catch F_LAB and
        // report 2 missing-lab samples.
        sim.observations[(F_LAB_STARTS[0] + 2) * PER_TIP].lab_id = None;
        let report2 = sim.report(&DeltaMicConfig::default());
        assert_eq!(called(&report2), vec![F11, F12, F13]);
        assert_eq!(report2.lab_confounded_findings.len(), 1);
        assert_eq!(report2.lab_confounded_findings[0].feature, F_LAB);
        assert!(
            report2
                .explanation1_vs_2_summary
                .warnings
                .iter()
                .any(|w| w.contains("feature 220: 2 sample(s)") && w.contains("lack lab_id")),
            "expected missing-lab warning for 2 samples, got {:?}",
            report2.explanation1_vs_2_summary.warnings
        );
    }

    #[test]
    fn fifty_percent_lab_disjoint_origins_without_min_concordant_is_lab_confounded() {
        // Balanced 8-tip tree: 4 sister pairs (0,1), (2,3), (4,5), (6,7).
        // Feature 0 is gained independently at tips 0, 2, 4, 6 (4 origins):
        //   - Origins 0 & 1 (tips 0 vs 1, 2 vs 3): carrier in Lab 1, control in Lab 0 (2 disjoint)
        //   - Origin 2 (tips 4 vs 5): both in Lab 0 (shared-lab, concordant +5.0)
        //   - Origin 3 (tips 6 vs 7): both in Lab 0 (shared-lab, discordant -0.1)
        // Exactly 2 of 4 (50%) origins are lab-disjoint, with only 1 concordant
        // within-lab origin (< min_origins = 2).
        let tree = PhylogenyTree::balanced(8).unwrap();
        let mut matrix = BitMatrix::with_cols(8);
        matrix.push_row(Bits::from_indices(8, [0, 2, 4, 6]).words());

        let obs = [
            MicObservation {
                tip: 0,
                mic: MicInterval { lo: 4.0, hi: 5.0 },
                rep2: None,
                lab_id: Some(1),
            },
            MicObservation {
                tip: 1,
                mic: MicInterval { lo: -1.0, hi: 0.0 },
                rep2: None,
                lab_id: Some(0),
            },
            MicObservation {
                tip: 2,
                mic: MicInterval { lo: 4.0, hi: 5.0 },
                rep2: None,
                lab_id: Some(1),
            },
            MicObservation {
                tip: 3,
                mic: MicInterval { lo: -1.0, hi: 0.0 },
                rep2: None,
                lab_id: Some(0),
            },
            MicObservation {
                tip: 4,
                mic: MicInterval { lo: 4.0, hi: 5.0 },
                rep2: None,
                lab_id: Some(0),
            },
            MicObservation {
                tip: 5,
                mic: MicInterval { lo: -1.0, hi: 0.0 },
                rep2: None,
                lab_id: Some(0),
            },
            MicObservation {
                tip: 6,
                mic: MicInterval { lo: -1.1, hi: -0.1 },
                rep2: None,
                lab_id: Some(0),
            },
            MicObservation {
                tip: 7,
                mic: MicInterval { lo: -1.0, hi: 0.0 },
                rep2: None,
                lab_id: Some(0),
            },
        ];
        let cfg = DeltaMicConfig {
            min_origins: 2,
            alpha: 0.10,
            enable_outlier_pruning: false,
            ..DeltaMicConfig::default()
        };
        let report = analyze(&tree, &matrix, &obs, &cfg).unwrap();

        assert!(
            report.findings.is_empty(),
            "50%-disjoint lab-confounded feature must be excluded from report.findings, got {:?}",
            report.findings
        );
        assert_eq!(report.lab_confounded_findings.len(), 1);
        let confounded = &report.lab_confounded_findings[0];
        assert_eq!(confounded.feature, 0);
        assert_eq!(confounded.n_origins, 4);
        assert_eq!(confounded.cross_lab_replicated, Some(false));
        let summary = &report.explanation1_vs_2_summary;
        assert_eq!(summary.lab_confounded_features, vec![0]);
        assert!(
            summary
                .warnings
                .iter()
                .any(|w| w.contains("2 of 4 origins compare")),
            "expected 2 of 4 disjoint-origin warning, got {:?}",
            summary.warnings
        );

        // Making the 2nd shared-lab origin concordant (+5.0) satisfies
        // min_origins = 2 concordant within-lab origins, clearing it; raising
        // min_origins to 3 catches it again at default alpha = 0.05.
        let mut obs_replicated = obs;
        obs_replicated[6].mic = MicInterval { lo: 4.0, hi: 5.0 };
        let clear = analyze(&tree, &matrix, &obs_replicated, &cfg).unwrap();
        assert_eq!(called(&clear), vec![0]);
        assert!(clear.lab_confounded_findings.is_empty());
        assert_eq!(clear.findings[0].cross_lab_replicated, Some(true));

        let stricter_cfg = DeltaMicConfig {
            min_origins: 3,
            enable_outlier_pruning: false,
            ..DeltaMicConfig::default()
        };
        let caught_at_3 = analyze(&tree, &matrix, &obs_replicated, &stricter_cfg).unwrap();
        assert!(caught_at_3.findings.is_empty());
        assert_eq!(caught_at_3.lab_confounded_findings.len(), 1);
        let caught = &caught_at_3.lab_confounded_findings[0];
        assert_eq!(caught.feature, 0);
        assert_eq!(caught.cross_lab_replicated, Some(false));
        let caught_summary = &caught_at_3.explanation1_vs_2_summary;
        assert_eq!(caught_summary.lab_confounded_features, vec![0]);
    }

    #[test]
    fn bit_packed_carrier_bits_match_slice_fitch_origins_and_sides() {
        let check_all = |tree: &PhylogenyTree, carrier_bool: &[bool]| {
            let carrier_bits = Bits::from_indices(
                tree.n_tips(),
                (0..tree.n_tips()).filter(|&tip| carrier_bool[tip]),
            );
            let from_slice = tree.fitch_origins(carrier_bool);
            let from_bits = tree.fitch_origins_bits(&carrier_bits);
            assert_eq!(from_bits, from_slice);
            for origin in from_slice {
                assert_eq!(
                    tree.sides_bits(origin, &carrier_bits),
                    tree.sides(origin, carrier_bool)
                );
            }
        };

        // Exhaustive check on balanced 4-tip tree (all 16 subsets).
        let balanced4 = PhylogenyTree::balanced(4).unwrap();
        for mask in 0usize..16 {
            let carrier: Vec<bool> = (0..4).map(|tip| (mask >> tip) & 1 == 1).collect();
            check_all(&balanced4, &carrier);
        }

        // Exhaustive check on 6-tip ladder tree (all 64 subsets).
        let ladder6 = PhylogenyTree::from_parents(
            6,
            &[
                Some(6),
                Some(6),
                Some(7),
                Some(8),
                Some(9),
                Some(10),
                Some(7),
                Some(8),
                Some(9),
                Some(10),
                None,
            ],
        )
        .unwrap();
        for mask in 0usize..64 {
            let carrier: Vec<bool> = (0..6).map(|tip| (mask >> tip) & 1 == 1).collect();
            check_all(&ladder6, &carrier);
        }

        // Multi-word (70 tips -> 2 u64 words with partial tail) boundary and
        // random patterns.
        let keep: Vec<bool> = (0..128).map(|tip| tip < 70).collect();
        let full128 = PhylogenyTree::balanced(128).unwrap();
        let (tree70, _) = full128.restrict(&keep).unwrap();
        assert_eq!(tree70.n_tips(), 70);
        check_all(&tree70, &[false; 70]);
        check_all(&tree70, &[true; 70]);
        let mut boundary = [false; 70];
        for tip in [0, 63, 64, 69] {
            boundary[tip] = true;
        }
        check_all(&tree70, &boundary);

        let mut rng = ChaCha8Rng::seed_from_u64(0xB175);
        for density in [0.1, 0.3, 0.5, 0.8] {
            for _ in 0..8 {
                let carrier: Vec<bool> = (0..70).map(|_| rng.random_bool(density)).collect();
                check_all(&tree70, &carrier);
            }
        }
    }

    #[test]
    fn repeated_runs_give_identical_json() {
        let options = Options {
            gross_rate: 0.10,
            lab_marker: true,
            ..Options::default()
        };
        let run = || {
            let report = simulate(901, &options).report(&DeltaMicConfig::default());
            serde_json::to_string(&report).unwrap()
        };
        let first = run();
        assert_eq!(first, run());
        assert_eq!(first, run());
        assert!(first.starts_with("{\"contract\":\"grm-delta-mic-sister-v1\",\"findings\":["));
        assert!(first.contains("\"lab_confounded_findings\":["));
        assert!(first.contains("\"single_origin_bundles\":["));
        assert!(first.contains("\"identifiable_single_locus\":false"));
    }

    #[test]
    fn curated_mic_bridge_matches_well_convention_and_is_shift_invariant_to_aft_bins() {
        assert_eq!(
            MicInterval::from_mic(Mic {
                log2: 2,
                censor: Censor::Exact,
            }),
            MicInterval { lo: 1.0, hi: 2.0 }
        );
        assert_eq!(
            MicInterval::from(Mic {
                log2: -3,
                censor: Censor::AtMost,
            }),
            MicInterval {
                lo: f64::NEG_INFINITY,
                hi: -3.0,
            }
        );
        assert_eq!(
            MicInterval::from_mic(Mic {
                log2: 5,
                censor: Censor::Above,
            }),
            MicInterval {
                lo: 5.0,
                hi: f64::INFINITY,
            }
        );

        // Shifting every interval by +0.5 reproduces AFT centered rounding bins
        // `[v - 0.5, v + 0.5]`, `(-inf, v + 0.5]`, `(v + 0.5, +inf)` and yields
        // identical sister-clade contrasts, sigma, t-stats, and p-values.
        let sim = simulate(901, &Options::default());
        let shifted_obs: Vec<MicObservation> = sim
            .observations
            .iter()
            .map(|o| {
                let shift = |m: MicInterval| MicInterval {
                    lo: if m.lo.is_finite() { m.lo + 0.5 } else { m.lo },
                    hi: if m.hi.is_finite() { m.hi + 0.5 } else { m.hi },
                };
                MicObservation {
                    tip: o.tip,
                    mic: shift(o.mic),
                    rep2: o.rep2.map(shift),
                    lab_id: o.lab_id,
                }
            })
            .collect();
        let matrix = sim.matrix();
        let cfg = DeltaMicConfig::default();
        let base = analyze(&sim.tree, &matrix, &sim.observations, &cfg).unwrap();
        let shifted = analyze(&sim.tree, &matrix, &shifted_obs, &cfg).unwrap();
        assert_eq!(base.findings.len(), shifted.findings.len());
        // Golden-section search on log-likelihood (~10^3 scale) has a ~sqrt(eps)
        // (~1e-7) relative precision floor in `sigma_log2`, scaling `t_stat` (~10-30)
        // by ~1e-6; verify 6-digit shift invariance across all outputs.
        assert!(close(base.sigma_log2, shifted.sigma_log2, 1e-6));
        for (a, b) in base.findings.iter().zip(&shifted.findings) {
            assert_eq!(a.feature, b.feature);
            assert!(close(a.delta_mic_log2, b.delta_mic_log2, 1e-6));
            assert!(close(a.se, b.se, 1e-6));
            assert!(close(a.t_stat, b.t_stat, 1e-5));
            assert!(close(a.p_value, b.p_value, 1e-6));
        }
    }

    #[test]
    fn lab_file_loader_parses_tsv_and_jsonl_and_rejects_conflicts() {
        let dir = tempfile::tempdir().unwrap();

        // TSV with header and mixed rep2 formats.
        let tsv = dir.path().join("labs.tsv");
        std::fs::write(
            &tsv,
            "genome_id\tlab_id\trep2\n\
             g1\tLabA\t1.0,2.0\n\
             g2\tLabB\t<=0.125\n\
             g3\tLabA\t>32\n\
             g4\t.\tNA\n",
        )
        .unwrap();
        let parsed = load_lab_file(&tsv).unwrap();
        assert_eq!(parsed.len(), 4);
        assert_eq!(parsed["g1"].lab_id.as_deref(), Some("LabA"));
        assert_eq!(parsed["g1"].rep2, Some(MicInterval { lo: 1.0, hi: 2.0 }));
        assert_eq!(
            parsed["g2"].rep2,
            Some(MicInterval {
                lo: f64::NEG_INFINITY,
                hi: -3.0
            })
        );
        assert_eq!(
            parsed["g3"].rep2,
            Some(MicInterval {
                lo: 5.0,
                hi: f64::INFINITY
            })
        );
        assert_eq!(
            parsed["g4"],
            LabRecord {
                lab_id: None,
                rep2: None
            }
        );

        // JSONL with numeric lab_ids and object/array rep2.
        let jsonl = dir.path().join("labs.jsonl");
        std::fs::write(
            &jsonl,
            "{\"genome_id\":\"g1\",\"lab_id\":9,\"rep2\":{\"lo\":1.0,\"hi\":2.0}}\n\
             {\"genome_id\":\"g2\",\"lab_id\":1,\"rep2\":[null,-3.0]}\n\
             {\"genome_id\":\"g3\",\"lab_id\":1,\"rep2\":{\"log2\":5,\"censor\":\"Above\"}}\n",
        )
        .unwrap();
        let parsed_j = load_lab_file(&jsonl).unwrap();
        assert_eq!(parsed_j["g1"].lab_id.as_deref(), Some("9"));
        assert_eq!(parsed_j["g2"].rep2, parsed["g2"].rep2);
        assert_eq!(parsed_j["g3"].rep2, parsed["g3"].rep2);

        // Numeric lab IDs keep their exact u32 values; string labels map deterministically.
        let (num_ids, _) = resolve_lab_ids(&[Some("9".into()), Some("1".into()), None]);
        assert_eq!(num_ids, vec![Some(9), Some(1), None]);
        let (str_ids, legend) = resolve_lab_ids(&[Some("LabB".into()), Some("LabA".into()), None]);
        assert_eq!(str_ids, vec![Some(1), Some(0), None]);
        assert_eq!(legend.unwrap()[&0], "LabA");

        // Conflicting duplicate genome_id is rejected.
        let conflict = dir.path().join("conflict.tsv");
        std::fs::write(&conflict, "g1\tLabA\ng1\tLabB\n").unwrap();
        assert!(load_lab_file(&conflict).is_err());

        // Empty file is rejected.
        let empty = dir.path().join("empty.tsv");
        std::fs::write(&empty, "genome_id\tlab_id\n").unwrap();
        assert!(load_lab_file(&empty).is_err());
    }

    fn quantize_wide(y: f64, floor: f64, ceiling: f64) -> MicInterval {
        let (lo, hi) = if y <= floor {
            (f64::NEG_INFINITY, floor)
        } else if y > ceiling {
            (ceiling, f64::INFINITY)
        } else {
            (y.ceil() - 1.0, y.ceil())
        };
        MicInterval { lo, hi }
    }

    fn ladder_tree(n_tips: usize) -> PhylogenyTree {
        let mut parents = vec![None; 2 * n_tips - 1];
        parents[0] = Some(n_tips);
        parents[1] = Some(n_tips);
        for tip in 2..n_tips {
            let node = n_tips + tip - 1;
            parents[tip] = Some(node);
            parents[node - 1] = Some(node);
        }
        PhylogenyTree::from_parents(n_tips, &parents).unwrap()
    }

    /// Builds a rooted binary tree from the Aldous beta-splitting model
    /// (beta = -1, split weights proportional to `1 / (i * (m - i))`).
    fn aldous_tree(n_tips: usize, seed: u64) -> PhylogenyTree {
        fn split(
            tips: &[usize],
            parents: &mut [Option<usize>],
            next_internal: &mut usize,
            rng: &mut ChaCha8Rng,
        ) -> usize {
            if tips.len() == 1 {
                return tips[0];
            }
            let m = tips.len();
            let total: f64 = (1..m).map(|i| 1.0 / (i * (m - i)) as f64).sum();
            let target = rng.random::<f64>() * total;
            let mut acc = 0.0;
            let mut k = m - 1;
            for i in 1..m {
                acc += 1.0 / (i * (m - i)) as f64;
                if target <= acc {
                    k = i;
                    break;
                }
            }
            let node = *next_internal;
            *next_internal += 1;
            let left = split(&tips[..k], parents, next_internal, rng);
            let right = split(&tips[k..], parents, next_internal, rng);
            parents[left] = Some(node);
            parents[right] = Some(node);
            node
        }

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let mut parents = vec![None; 2 * n_tips - 1];
        let mut next_internal = n_tips;
        let tips: Vec<usize> = (0..n_tips).collect();
        split(&tips, &mut parents, &mut next_internal, &mut rng);
        PhylogenyTree::from_parents(n_tips, &parents).unwrap()
    }

    fn brownian_tip_baselines(
        tree: &PhylogenyTree,
        edge_sd: f64,
        rng: &mut ChaCha8Rng,
    ) -> Vec<f64> {
        let mut val = vec![0.0; tree.parent.len()];
        for &node in tree.postorder.iter().rev() {
            if let Some(parent) = tree.parent[node] {
                val[node] = val[parent] + edge_sd * normal(rng);
            }
        }
        val.truncate(tree.n_tips());
        val
    }

    fn balanced_newick(start: usize, end: usize) -> String {
        if start + 1 == end {
            format!("t{start}")
        } else {
            let mid = (start + end) / 2;
            format!(
                "({},{})",
                balanced_newick(start, mid),
                balanced_newick(mid, end)
            )
        }
    }

    #[test]
    fn disjoint_origin_sides_never_reuse_any_tip_across_origins() {
        let assert_zero_overlap = |tree: &PhylogenyTree, carrier: &Bits| {
            let sides = tree.disjoint_origin_sides_bits(carrier);
            let mut seen = BTreeSet::new();
            let mut total_tips = 0usize;
            for (_, with, without) in &sides {
                assert!(!with.is_empty() && !without.is_empty());
                for &tip in with {
                    assert!(carrier.contains(tip));
                    assert!(seen.insert(tip), "carrier tip {tip} reused: {sides:?}");
                    total_tips += 1;
                }
                for &tip in without {
                    assert!(!carrier.contains(tip));
                    assert!(seen.insert(tip), "control tip {tip} reused: {sides:?}");
                    total_tips += 1;
                }
            }
            assert_eq!(seen.len(), total_tips);
        };

        // Exhaustive check across all 64 subsets on a 6-tip ladder tree.
        let ladder6 = ladder_tree(6);
        for mask in 0usize..64 {
            let bits = Bits::from_indices(6, (0..6).filter(|&t| (mask >> t) & 1 == 1));
            assert_zero_overlap(&ladder6, &bits);
        }
        // Nested Loss inside Gain on the 6-tip ladder: tip 0 is claimed by the
        // deeper Loss (tip 0 vs tip 1) and must not be reused by the ancestor
        // Gain (tips 2, 3 vs tip 4).
        let nested = Bits::from_indices(6, [0, 2, 3]);
        let nested_sides = ladder6.disjoint_origin_sides_bits(&nested);
        assert_eq!(nested_sides.len(), 2);
        assert_eq!(nested_sides[0].1, vec![0]);
        assert_eq!(nested_sides[0].2, vec![1]);
        assert_eq!(nested_sides[1].1, vec![2, 3]);
        assert_eq!(nested_sides[1].2, vec![4]);

        // 96-tip ladder, 96-tip Aldous tree, and 64-tip balanced tree across
        // random densities and adversarial alternating patterns.
        let ladder96 = ladder_tree(96);
        let aldous96 = aldous_tree(96, 0xA1D0);
        let balanced64 = PhylogenyTree::balanced(64).unwrap();
        let mut rng = ChaCha8Rng::seed_from_u64(0xD150);
        for tree in [&ladder96, &aldous96, &balanced64] {
            let n = tree.n_tips();
            for step in [2usize, 3, 4] {
                let alt = Bits::from_indices(n, (0..n).step_by(step));
                assert_zero_overlap(tree, &alt);
            }
            for density in [0.10, 0.25, 0.50, 0.75] {
                for _ in 0..25 {
                    let bits = Bits::from_indices(n, (0..n).filter(|_| rng.random_bool(density)));
                    assert_zero_overlap(tree, &bits);
                }
            }
        }

        // Balanced tree with independent origins preserves full origin count.
        let bal256 = PhylogenyTree::balanced(N_TIPS).unwrap();
        let f11_bits = Bits::from_indices(N_TIPS, F11_STARTS.into_iter().flat_map(|s| [s, s + 1]));
        let f12_bits = Bits::from_indices(N_TIPS, F12_STARTS.into_iter().flat_map(|s| [s, s + 1]));
        let f13_bits = Bits::from_indices(N_TIPS, F13_TIPS);
        assert_eq!(bal256.disjoint_origin_sides_bits(&f11_bits).len(), 5);
        assert_eq!(bal256.disjoint_origin_sides_bits(&f12_bits).len(), 4);
        assert_eq!(bal256.disjoint_origin_sides_bits(&f13_bits).len(), 6);
    }

    #[test]
    fn null_calibration_on_96_tip_ladder_controls_fpr() {
        let tree = ladder_tree(96);
        let mut rng = ChaCha8Rng::seed_from_u64(0xB101);
        let cfg = DeltaMicConfig {
            alpha: 0.05,
            robust_weighting: false,
            enable_outlier_pruning: false,
            assay_sd_log2: 0.5,
            ..DeltaMicConfig::default()
        };
        let n_reps = 400usize;
        let (mut tested, mut false_positives) = (0usize, 0usize);
        for rep in 0..n_reps {
            let base = brownian_tip_baselines(&tree, 0.45, &mut rng);
            let obs: Vec<MicObservation> = base
                .iter()
                .enumerate()
                .map(|(tip, &b)| MicObservation {
                    tip,
                    mic: quantize_wide(b + 0.5 * normal(&mut rng), -20.0, 20.0),
                    rep2: None,
                    lab_id: None,
                })
                .collect();
            let prob = [0.25, 0.35][rep % 2];
            let carriers = Bits::from_indices(96, (0..96).filter(|_| rng.random_bool(prob)));
            let mut matrix = BitMatrix::with_cols(96);
            matrix.push_row(carriers.words());
            let report = analyze(&tree, &matrix, &obs, &cfg).unwrap();
            if report.n_features_tested == 1 {
                tested += 1;
                if !report.findings.is_empty() {
                    false_positives += 1;
                }
            }
        }
        assert!(
            tested >= 350,
            "expected >= 350 tested null replicates, got {tested}"
        );
        let fpr = false_positives as f64 / tested as f64;
        assert!(
            fpr <= 0.08,
            "96-tip ladder null FPR was {fpr:.4} ({false_positives}/{tested}), expected <= 0.08"
        );
    }

    #[test]
    fn null_calibration_on_96_tip_aldous_tree_controls_fpr() {
        let tree = aldous_tree(96, 0xA1D0);
        let mut rng = ChaCha8Rng::seed_from_u64(0xB102);
        let cfg = DeltaMicConfig {
            alpha: 0.05,
            robust_weighting: false,
            enable_outlier_pruning: false,
            assay_sd_log2: 0.5,
            ..DeltaMicConfig::default()
        };
        let n_reps = 400usize;
        let (mut tested, mut false_positives) = (0usize, 0usize);
        for rep in 0..n_reps {
            let base = brownian_tip_baselines(&tree, 0.45, &mut rng);
            let obs: Vec<MicObservation> = base
                .iter()
                .enumerate()
                .map(|(tip, &b)| MicObservation {
                    tip,
                    mic: quantize_wide(b + 0.5 * normal(&mut rng), -20.0, 20.0),
                    rep2: None,
                    lab_id: None,
                })
                .collect();
            let prob = [0.25, 0.35][rep % 2];
            let carriers = Bits::from_indices(96, (0..96).filter(|_| rng.random_bool(prob)));
            let mut matrix = BitMatrix::with_cols(96);
            matrix.push_row(carriers.words());
            let report = analyze(&tree, &matrix, &obs, &cfg).unwrap();
            if report.n_features_tested == 1 {
                tested += 1;
                if !report.findings.is_empty() {
                    false_positives += 1;
                }
            }
        }
        assert!(
            tested >= 350,
            "expected >= 350 tested null replicates, got {tested}"
        );
        let fpr = false_positives as f64 / tested as f64;
        assert!(
            fpr <= 0.08,
            "96-tip Aldous null FPR was {fpr:.4} ({false_positives}/{tested}), expected <= 0.08"
        );
    }

    #[test]
    fn assay_sd_at_cap_flags_saturated_within_tip_dispersion() {
        let tree = PhylogenyTree::balanced(8).unwrap();
        let per_tip = 4usize;
        let n_samples = 8 * per_tip;
        let mut matrix = BitMatrix::with_cols(n_samples);
        let carriers = Bits::from_indices(
            n_samples,
            (0..n_samples).filter(|&s| [0, 2, 4].contains(&(s / per_tip))),
        );
        matrix.push_row(carriers.words());

        let normal_pair = [
            MicInterval { lo: 0.0, hi: 1.0 },
            MicInterval { lo: 1.0, hi: 2.0 },
        ];
        let normal_obs: Vec<MicObservation> = (0..n_samples)
            .map(|s| MicObservation {
                tip: s / per_tip,
                mic: normal_pair[s & 1],
                rep2: None,
                lab_id: None,
            })
            .collect();
        let cfg = DeltaMicConfig {
            robust_weighting: false,
            enable_outlier_pruning: false,
            ..DeltaMicConfig::default()
        };
        let normal_report = analyze(&tree, &matrix, &normal_obs, &cfg).unwrap();
        assert!(!normal_report.assay_sd_at_cap);
        assert!(normal_report.sigma_log2 < 1.5);
        let normal_json = serde_json::to_string(&normal_report).unwrap();
        assert!(normal_json.contains("\"assay_sd_at_cap\":false"));

        // Extreme within-tip spread (+/- 5 dilutions around 0.5) pushes the
        // fitted assay SD to `MAX_SIGMA = 3.0`.
        let wide_pair = [
            MicInterval { lo: -5.0, hi: -4.0 },
            MicInterval { lo: 5.0, hi: 6.0 },
        ];
        let wide_obs: Vec<MicObservation> = (0..n_samples)
            .map(|s| MicObservation {
                tip: s / per_tip,
                mic: wide_pair[s & 1],
                rep2: None,
                lab_id: None,
            })
            .collect();
        let capped_report = analyze(&tree, &matrix, &wide_obs, &cfg).unwrap();
        assert!(capped_report.assay_sd_at_cap);
        assert!(close(capped_report.sigma_log2, MAX_SIGMA, 1e-6));
        let capped_json = serde_json::to_string(&capped_report).unwrap();
        assert!(capped_json.contains("\"assay_sd_at_cap\":true"));
    }

    #[test]
    fn co_occurring_stronger_feature_tags_mdr_co_travelers() {
        let n_tips = 64usize;
        let per_tip = 4usize;
        let n_samples = n_tips * per_tip;
        let tree = PhylogenyTree::balanced(n_tips).unwrap();

        // Feature 0: primary causal locus (+4.0) across 6 two-tip clades.
        let f0_tips: BTreeSet<usize> = [0, 8, 16, 24, 32, 40]
            .into_iter()
            .flat_map(|s| [s, s + 1])
            .collect();
        // Feature 1: broader MDR co-traveler sharing all 6 clades of feature 0
        // plus 2 neutral clades (Jaccard = 12/16 = 0.75 >= 0.70, coverage = 0.75).
        let f1_tips: BTreeSet<usize> = [0, 8, 16, 24, 32, 40, 48, 60]
            .into_iter()
            .flat_map(|s| [s, s + 1])
            .collect();
        // Feature 2: narrower MDR co-traveler sharing 4 clades of feature 0
        // plus 1 neutral tip (Jaccard = 8/13 = 0.615 < 0.70, coverage = 8/9 >= 0.80).
        let mut f2_tips: BTreeSet<usize> = [0, 8, 16, 24]
            .into_iter()
            .flat_map(|s| [s, s + 1])
            .collect();
        f2_tips.insert(52);
        // Feature 3: independent second causal locus (+3.0) on disjoint clades.
        let f3_tips: BTreeSet<usize> = [4, 12, 20, 28, 56]
            .into_iter()
            .flat_map(|s| [s, s + 1])
            .collect();
        // Feature 4: genuine attenuator (-2.0) nested inside feature 0's
        // clades with 100% tip coverage but opposite direction.
        let f4_tips: BTreeSet<usize> = BTreeSet::from([0, 8, 16, 24]);

        let feature_sets = [&f0_tips, &f1_tips, &f2_tips, &f3_tips, &f4_tips];
        let mut matrix = BitMatrix::with_cols(n_samples);
        for set in feature_sets {
            let bits = Bits::from_indices(
                n_samples,
                (0..n_samples).filter(|&s| set.contains(&(s / per_tip))),
            );
            matrix.push_row(bits.words());
        }

        let mut rng = ChaCha8Rng::seed_from_u64(0xC00C);
        let mut obs = Vec::with_capacity(n_samples);
        for tip in 0..n_tips {
            let mu = if f0_tips.contains(&tip) { 4.0 } else { 0.0 }
                + if f3_tips.contains(&tip) { 3.0 } else { 0.0 }
                + if f4_tips.contains(&tip) { -2.0 } else { 0.0 };
            for _ in 0..per_tip {
                obs.push(MicObservation {
                    tip,
                    mic: quantize_wide(mu + 0.35 * normal(&mut rng), -10.0, 10.0),
                    rep2: None,
                    lab_id: None,
                });
            }
        }

        let cfg = DeltaMicConfig {
            enable_outlier_pruning: false,
            ..DeltaMicConfig::default()
        };
        let report = analyze(&tree, &matrix, &obs, &cfg).unwrap();
        assert_eq!(called(&report), vec![0, 1, 2, 3, 4]);

        let f0 = finding(&report, 0);
        let f1 = finding(&report, 1);
        let f2 = finding(&report, 2);
        let f3 = finding(&report, 3);
        let f4 = finding(&report, 4);

        assert_eq!(f0.co_occurring_stronger_feature, None);
        assert_eq!(f0.origin_overlap_with_stronger, 0.0);

        assert_eq!(f1.co_occurring_stronger_feature.as_deref(), Some("0"));
        assert!(close(f1.origin_overlap_with_stronger, 0.75, 1e-9));

        assert_eq!(f2.co_occurring_stronger_feature.as_deref(), Some("0"));
        assert!(close(f2.origin_overlap_with_stronger, 8.0 / 9.0, 1e-9));

        assert_eq!(f3.co_occurring_stronger_feature, None);
        assert_eq!(f3.origin_overlap_with_stronger, 0.0);

        assert_eq!(f4.direction, Direction::Negative);
        assert_eq!(f4.co_occurring_stronger_feature, None);
        assert_eq!(f4.origin_overlap_with_stronger, 0.0);

        // Standalone spec resolves `co_occurring_stronger_feature` to the
        // primary finding's feature name.
        let names = vec![
            "rrs@a1401g".to_string(),
            "rpoB@S450L".to_string(),
            "gyrA@D94G".to_string(),
            "embB@M306V".to_string(),
            "attenuator".to_string(),
        ];
        let spec = DeltaMicSpec {
            sample_ids: (0..n_samples).map(|s| format!("s{s}")).collect(),
            feature_names: Some(names),
            features: feature_sets
                .iter()
                .map(|set| {
                    (0..n_samples)
                        .map(|s| BinaryCell(set.contains(&(s / per_tip))))
                        .collect()
                })
                .collect(),
            mics: obs
                .iter()
                .map(|o| serde_json::json!([o.mic.lo, o.mic.hi]))
                .collect(),
            rep2: None,
            lab_ids: None,
            tip_ids: Some(obs.iter().map(|o| format!("t{}", o.tip)).collect()),
            newick: Some(format!("{};", balanced_newick(0, n_tips))),
            distance_metric: None,
            config: Some(DeltaMicConfigSpec {
                enable_outlier_pruning: Some(false),
                ..DeltaMicConfigSpec::default()
            }),
        };
        let standalone = run_standalone_spec(&spec, None).unwrap();
        let sf1 = finding(&standalone.report, 1);
        let sf2 = finding(&standalone.report, 2);
        assert_eq!(
            sf1.co_occurring_stronger_feature.as_deref(),
            Some("rrs@a1401g")
        );
        assert_eq!(
            sf2.co_occurring_stronger_feature.as_deref(),
            Some("rrs@a1401g")
        );
    }
}
