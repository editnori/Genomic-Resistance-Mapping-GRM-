//! Reusable cross-database deduplication engine (`grm dedup`).
//!
//! Screens an external or newly acquired genome batch against one or more
//! versioned reference indices (`grm-dedup-index-v1`) and performs within-batch
//! connected-component deduplication and longitudinal patient grouping.
//!
//! ## Identity and overlap layers
//!
//! Every layer is recorded independently per query so overlapping evidence is
//! never collapsed:
//!
//! - Accession and alias equivalence (through a pluggable `--synonym-map` for
//!   INSDC/ENA/NCBI links such as `SAMEA`<->`ERS`, `SAMN`<->`SRS`,
//!   `PRJEB`<->`ERP`, and run-to-sample links): `D1` assembly (`GCA_`/`GCF_`
//!   numeric core ignoring prefix and version) and `D2` BioSample/SRA exclude
//!   at stage 1 (`C4_ref_metadata`), while same-species normalized `STRAIN`
//!   matches without accession or sequence identity are routed to
//!   `UNRESOLVED_OVERLAP`.
//! - Normalized assembly content identity (`EXACT_ASSEMBLY`: SHA-256 over
//!   strand-canonical uppercase ACGTN contigs sorted lexicographically).
//! - Canonical k-mer-set identity (`EXACT_KSET`: `sha256_k31` when both sides
//!   carry it, else `fnv64_k31` matched against `counted.json` digests with
//!   k-mer count verification).
//! - Genomic Mash distance (`SketchIndex` inverted MinHash candidate filter
//!   verified with [`crate::cluster::mash_distance`] and a Wilson score
//!   sketch error band at `z = SKETCH_ERROR_BAND_Z`): clear near-duplicates
//!   (`NEAR_DUP`, upper bound `<= near_dup_threshold` or sketch distance `0.0 <=
//!   near_dup_threshold`) are separated from clear close relatives
//!   (`CLOSE_RELATIVE`), while pairs whose confidence interval straddles either
//!   cut-off are routed to `UNRESOLVED_OVERLAP`. Default cut-offs (`0.0005` and
//!   `0.001`) and `z = 3.5` are unvalidated defaults.
//! - Study-overlap tags (`SHARED_BIOPROJECT`, `SHARED_PMID`) kept separate
//!   from isolate identity.
//! - Longitudinal patient grouping (`subject_id`) kept separate from
//!   within-batch duplicate collapse so serial patient isolates stay intact
//!   across splits.
//!
//! ## Epistemic limits
//!
//! Every screen report records `claim_scope` naming only the checks that ran
//! and the query/reference counts each covered (with no overlap verdict), and
//! `sealed_set_status: "unqueried_unknown"`. Unopened sealed records are never
//! queried by default, and accession gaps in either reference or query cohorts
//! make metadata overlap counts lower bounds.

use crate::cluster;
use crate::curate;
use crate::dna::{MAX_K, MIN_K};
use crate::kset::{self, FastaFingerprint};
use crate::layout::ensure_parent;
use crate::research::sha256;
use crate::species::{self, CountSummary};
use crate::species_check::GenomeSketch;
use anyhow::{Context, Result, bail, ensure};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, ErrorKind, Read, Write};
use std::path::{Component, Path, PathBuf};

/// Version tag for reference index manifests written by `grm dedup index`.
pub const INDEX_SCHEMA: &str = "grm-dedup-index-v1";
/// Version tag for screen summary manifests written by `grm dedup screen`.
pub const SCREEN_SCHEMA: &str = "grm-dedup-screen-v1";
/// Version tag for species-specific threshold configuration files.
pub const THRESHOLDS_SCHEMA: &str = "grm-dedup-thresholds-v1";
/// Explicit sealed-set status recorded in every index and screen report.
pub const SEALED_SET_STATUS: &str = "unqueried_unknown";

pub const DEFAULT_K_DIGEST: usize = 31;
pub const DEFAULT_K_SKETCH: usize = 21;
pub const DEFAULT_SKETCH_SIZE: usize = species::SKETCH;
pub const DEFAULT_INDEX_HASHES: usize = 64;
/// Unvalidated default Mash near-duplicate cut-off. Validated species-specific
/// cut-offs on real records require a separate approved protocol.
pub const DEFAULT_NEAR_DUP_THRESHOLD: f64 = 0.0005;
/// Unvalidated default Mash close-relative cut-off. Validated species-specific
/// cut-offs on real records require a separate approved protocol.
pub const DEFAULT_CLOSE_RELATIVE_THRESHOLD: f64 = 0.001;
/// Unvalidated default normal quantile `z` used for the Wilson score sketch
/// error band around `near_dup_threshold` and `close_relative_threshold`.
pub const SKETCH_ERROR_BAND_Z: f64 = 3.5;
/// Maximum number of reference records fingerprinted per batch before writing
/// to `records.jsonl` and releasing per-record buffers.
pub const INDEX_BATCH_SIZE: usize = 256;
/// Maximum number of query records fingerprinted and matched per batch during
/// `grm dedup screen` so per-query buffers stay bounded.
pub const SCREEN_BATCH_SIZE: usize = 256;
/// Maximum number of reference hits retained per query per layer in
/// [`RefMatchLayers`]. Exact total hit counts across every layer are recorded
/// in [`RefMatchLayers::total_hits`].
pub const MAX_HITS_PER_LAYER: usize = 16;

// ---------------------------------------------------------------- ordering & normalization

#[derive(PartialEq, Eq, PartialOrd, Ord)]
enum GenomeIdKey<'a> {
    TaxonSuffix(u64, u64, &'a str),
    Lex(&'a str),
}

fn genome_id_key(id: &str) -> GenomeIdKey<'_> {
    if let Some((left, right)) = id.split_once('.')
        && !left.is_empty()
        && !right.is_empty()
        && left.bytes().all(|b| b.is_ascii_digit())
        && right.bytes().all(|b| b.is_ascii_digit())
        && let (Ok(taxon), Ok(suffix)) = (left.parse::<u64>(), right.parse::<u64>())
    {
        return GenomeIdKey::TaxonSuffix(taxon, suffix, id);
    }
    GenomeIdKey::Lex(id)
}

/// Deterministic total order over genome ids: R0 `(taxon, suffix)` integer-pair
/// order for numeric-pair ids, lexicographical order for all other ids, with
/// numeric-pair ids ordered before non-numeric ids so transitivity holds on
/// mixed batches.
pub fn compare_genome_ids(a: &str, b: &str) -> Ordering {
    genome_id_key(a).cmp(&genome_id_key(b))
}

fn collapse_upper(raw: &str) -> String {
    raw.split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .to_ascii_uppercase()
}

fn is_placeholder_collapsed(upper: &str) -> bool {
    if upper.is_empty() {
        return true;
    }
    if upper.bytes().all(|b| b.is_ascii_punctuation() || b == b' ') {
        return true;
    }
    matches!(
        upper,
        "NA" | "N/A"
            | "N.A."
            | "N.A"
            | "ND"
            | "N/D"
            | "N.D."
            | "N.D"
            | "NAN"
            | "NONE"
            | "NULL"
            | "NIL"
            | "MISSING"
            | "MISSING DATA"
            | "UNKNOWN"
            | "UNK"
            | "UNAVAILABLE"
            | "NOT APPLICABLE"
            | "NOT AVAILABLE"
            | "NOT COLLECTED"
            | "NOT DETERMINED"
            | "NOT PROVIDED"
            | "NOT REPORTED"
            | "NOT SPECIFIED"
            | "NOT KNOWN"
            | "NOT GIVEN"
            | "NOT FOUND"
            | "NOT RECORDED"
            | "NOT STATED"
            | "NO DATA"
            | "NO INFO"
            | "NO INFORMATION"
            | "NO VALUE"
            | "NO ID"
            | "TBD"
            | "PENDING"
            | "UNASSIGNED"
            | "UNSPECIFIED"
            | "EMPTY"
            | "BLANK"
            | "OTHER"
            | "VARIOUS"
            | "MIXED"
            | "UNCLASSIFIED"
            | "UNDETECTED"
            | "UNVERIFIED"
            | "UNREPORTED"
            | "REDACTED"
            | "WITHHELD"
            | "OMITTED"
            | "ABSENT"
            | "NOT_APPLICABLE"
            | "NOT_AVAILABLE"
            | "NOT_COLLECTED"
            | "NOT_DETERMINED"
            | "NOT_PROVIDED"
            | "NOT_REPORTED"
            | "NOT_SPECIFIED"
            | "NO_DATA"
    )
}

/// True when `raw` (trimmed, whitespace-collapsed, or with `_`/`-` normalized
/// to spaces) is a known missing-value placeholder.
pub fn is_placeholder(raw: &str) -> bool {
    let up = collapse_upper(raw);
    if is_placeholder_collapsed(&up) {
        return true;
    }
    if up.contains('_') || up.contains('-') {
        let spaced = up
            .replace(['_', '-'], " ")
            .split_whitespace()
            .collect::<Vec<_>>()
            .join(" ");
        if is_placeholder_collapsed(&spaced) {
            return true;
        }
    }
    false
}

fn split_multi_tokens_with_prefix(raw: &str, strip_prefix: Option<&str>) -> Vec<String> {
    let whole = collapse_upper(raw);
    if is_placeholder(&whole) {
        return Vec::new();
    }
    if let Some(pref) = strip_prefix
        && let Some(rest) = whole.strip_prefix(pref)
        && is_placeholder(rest.trim())
    {
        return Vec::new();
    }
    let mut out = Vec::new();
    for seg in raw.split([',', ';', '|']) {
        let seg_up = collapse_upper(seg);
        if is_placeholder(&seg_up) {
            continue;
        }
        if let Some(pref) = strip_prefix
            && let Some(rest) = seg_up.strip_prefix(pref)
            && is_placeholder(rest.trim())
        {
            continue;
        }
        for tok in seg.split_whitespace() {
            let tok_up = tok.trim().to_ascii_uppercase();
            if !is_placeholder(&tok_up) {
                out.push(tok_up);
            }
        }
    }
    out
}

fn is_digits_in_range(s: &str, min_len: usize, max_len: usize) -> bool {
    (min_len..=max_len).contains(&s.len()) && s.bytes().all(|b| b.is_ascii_digit())
}

/// Counts of non-placeholder accession tokens rejected by strict per-field
/// shape validation.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MalformedAccessionCounts {
    pub total: usize,
    pub assembly: usize,
    pub biosample: usize,
    pub sra: usize,
    pub bioproject: usize,
    pub pmid: usize,
}

impl MalformedAccessionCounts {
    fn add_assign(&mut self, other: &Self) {
        self.total += other.total;
        self.assembly += other.assembly;
        self.biosample += other.biosample;
        self.sra += other.sra;
        self.bioproject += other.bioproject;
        self.pmid += other.pmid;
    }
}

/// Normalizes a single assembly accession under R0: uppercase, trim, require a
/// valid `GCA_` or `GCF_` prefix followed by 9 to 12 digits and an optional
/// `.version` (1 to 4 digits), or an already-canonical `ASM:<9..=12 digits>`
/// key. GenBank and RefSeq copies share one key (`ASM:<digits>`). Rejects bare
/// numbers, short numbers, and non-assembly prefixes.
pub fn normalize_assembly_token(raw: &str) -> Option<String> {
    let up = collapse_upper(raw);
    if is_placeholder(&up) || up.contains(' ') {
        return None;
    }
    if let Some(core) = up.strip_prefix("ASM:") {
        return is_digits_in_range(core, 9, 12).then(|| format!("ASM:{core}"));
    }
    if let Some(rest) = up.strip_prefix("GCA_").or_else(|| up.strip_prefix("GCF_")) {
        let mut parts = rest.split('.');
        let core = parts.next().unwrap_or("");
        let version = parts.next();
        if parts.next().is_some() {
            return None;
        }
        if !is_digits_in_range(core, 9, 12) {
            return None;
        }
        if let Some(ver) = version
            && !is_digits_in_range(ver, 1, 4)
        {
            return None;
        }
        return Some(format!("ASM:{core}"));
    }
    None
}

fn is_valid_biosample_token(tok: &str) -> bool {
    if let Some(rest) = tok
        .strip_prefix("SAMN")
        .or_else(|| tok.strip_prefix("SAMD"))
    {
        return is_digits_in_range(rest, 8, 12);
    }
    if let Some(rest) = tok
        .strip_prefix("SAMEA")
        .or_else(|| tok.strip_prefix("SAMEG"))
        .or_else(|| tok.strip_prefix("SAMEC"))
        .or_else(|| tok.strip_prefix("SAME"))
    {
        return is_digits_in_range(rest, 6, 12);
    }
    if let Some(rest) = tok
        .strip_prefix("SRS")
        .or_else(|| tok.strip_prefix("ERS"))
        .or_else(|| tok.strip_prefix("DRS"))
    {
        return is_digits_in_range(rest, 6, 12);
    }
    false
}

fn is_valid_sra_token(tok: &str) -> bool {
    // Runs (SRR/ERR/DRR), experiments (SRX/ERX/DRX), and sample accessions
    // (SRS/ERS/DRS) are isolate-level. Study/project accessions (SRP/ERP/DRP,
    // PRJ*) and submissions (SRA/ERA/DRA) are rejected here.
    for prefix in [
        "SRR", "ERR", "DRR", "SRX", "ERX", "DRX", "SRS", "ERS", "DRS",
    ] {
        if let Some(rest) = tok.strip_prefix(prefix) {
            return is_digits_in_range(rest, 6, 12);
        }
    }
    false
}

fn is_valid_bioproject_token(tok: &str) -> bool {
    for prefix in ["PRJNA", "PRJEB", "PRJDB", "PRJEA", "PRJDA", "PRJNB"] {
        if let Some(rest) = tok.strip_prefix(prefix) {
            return is_digits_in_range(rest, 4, 12);
        }
    }
    for prefix in ["SRP", "ERP", "DRP"] {
        if let Some(rest) = tok.strip_prefix(prefix) {
            return is_digits_in_range(rest, 6, 12);
        }
    }
    false
}

fn is_valid_pmid_token(tok: &str) -> bool {
    is_digits_in_range(tok, 5, 12)
}

/// Splits, validates, and normalizes assembly accessions, returning the sorted
/// deduplicated valid keys and the count of malformed non-placeholder tokens.
pub fn normalize_assembly_keys_checked(raw: &[String]) -> (Vec<String>, usize) {
    let mut set = BTreeSet::new();
    let mut malformed = 0usize;
    for item in raw {
        for tok in split_multi_tokens_with_prefix(item, None) {
            if let Some(norm) = normalize_assembly_token(&tok) {
                set.insert(norm);
            } else {
                malformed += 1;
            }
        }
    }
    (set.into_iter().collect(), malformed)
}

/// Splits and normalizes assembly accessions into a sorted deduplicated list.
pub fn normalize_assembly_keys(raw: &[String]) -> Vec<String> {
    normalize_assembly_keys_checked(raw).0
}

/// Normalizes and validates BioSample accessions (trim, uppercase, strip
/// optional `BIOSAMPLE:` prefix), returning valid keys and malformed count.
pub fn normalize_biosample_keys_checked(raw: &[String]) -> (Vec<String>, usize) {
    let mut set = BTreeSet::new();
    let mut malformed = 0usize;
    for item in raw {
        for tok in split_multi_tokens_with_prefix(item, Some("BIOSAMPLE:")) {
            let clean = tok.strip_prefix("BIOSAMPLE:").unwrap_or(&tok);
            if is_placeholder(clean) {
                continue;
            }
            if is_valid_biosample_token(clean) {
                set.insert(clean.to_string());
            } else {
                malformed += 1;
            }
        }
    }
    (set.into_iter().collect(), malformed)
}

/// Normalizes BioSample accessions (trim, uppercase, strip optional
/// `BIOSAMPLE:` prefix).
pub fn normalize_biosample_keys(raw: &[String]) -> Vec<String> {
    normalize_biosample_keys_checked(raw).0
}

/// Splits, validates, and normalizes SRA/ENA/DDBJ run/experiment/sample
/// accessions, returning valid keys and malformed count.
pub fn normalize_sra_keys_checked(raw: &[String]) -> (Vec<String>, usize) {
    let mut set = BTreeSet::new();
    let mut malformed = 0usize;
    for item in raw {
        for tok in split_multi_tokens_with_prefix(item, None) {
            if is_valid_sra_token(&tok) {
                set.insert(tok);
            } else {
                malformed += 1;
            }
        }
    }
    (set.into_iter().collect(), malformed)
}

/// Splits and normalizes SRA/ENA/DDBJ run/sample accessions under R0
/// (separators `,`, `;`, `|`, whitespace; each token uppercase).
pub fn normalize_sra_keys(raw: &[String]) -> Vec<String> {
    normalize_sra_keys_checked(raw).0
}

/// Splits, validates, and normalizes BioProject / study accessions, returning
/// valid keys and malformed count.
pub fn normalize_bioproject_keys_checked(raw: &[String]) -> (Vec<String>, usize) {
    let mut set = BTreeSet::new();
    let mut malformed = 0usize;
    for item in raw {
        for seg in item.split([',', ';', '|']) {
            let seg_up = collapse_upper(seg);
            if is_placeholder(&seg_up) {
                continue;
            }
            let seg_stripped = seg_up.strip_prefix("BIOPROJECT:").unwrap_or(&seg_up).trim();
            if is_placeholder(seg_stripped) {
                continue;
            }
            for tok in seg_stripped.split_whitespace() {
                let clean = tok.strip_prefix("BIOPROJECT:").unwrap_or(tok);
                if !is_placeholder(clean) {
                    if is_valid_bioproject_token(clean) {
                        set.insert(clean.to_string());
                    } else {
                        malformed += 1;
                    }
                }
            }
        }
    }
    (set.into_iter().collect(), malformed)
}

/// Splits and normalizes BioProject / study accessions.
pub fn normalize_bioproject_keys(raw: &[String]) -> Vec<String> {
    normalize_bioproject_keys_checked(raw).0
}

/// Splits, validates, and normalizes PubMed identifiers (strips optional
/// `PMID:` prefix), returning valid keys and malformed count.
pub fn normalize_pmid_keys_checked(raw: &[String]) -> (Vec<String>, usize) {
    let mut set = BTreeSet::new();
    let mut malformed = 0usize;
    for item in raw {
        for tok in split_multi_tokens_with_prefix(item, Some("PMID:")) {
            let clean = tok.strip_prefix("PMID:").unwrap_or(&tok);
            if is_placeholder(clean) {
                continue;
            }
            if is_valid_pmid_token(clean) {
                set.insert(clean.to_string());
            } else {
                malformed += 1;
            }
        }
    }
    (set.into_iter().collect(), malformed)
}

/// Splits and normalizes PubMed identifiers (strips optional `PMID:` prefix).
pub fn normalize_pmid_keys(raw: &[String]) -> Vec<String> {
    normalize_pmid_keys_checked(raw).0
}

/// Normalizes a strain label under R0: trim, collapse runs of whitespace to one
/// ASCII space, and uppercase. Returns `None` for any placeholder form.
pub fn normalize_strain(raw: Option<&str>) -> Option<String> {
    let raw = raw?;
    let collapsed: Vec<&str> = raw.split_whitespace().collect();
    if collapsed.is_empty() {
        return None;
    }
    let up = collapsed.join(" ").to_uppercase();
    (!is_placeholder(&up)).then_some(up)
}

/// Normalizes a longitudinal patient / subject identifier. Returns `None` for
/// any placeholder form.
pub fn normalize_subject_id(raw: Option<&str>) -> Option<String> {
    let raw = raw?;
    let collapsed: Vec<&str> = raw.split_whitespace().collect();
    if collapsed.is_empty() {
        return None;
    }
    let up = collapsed.join(" ").to_uppercase();
    (!is_placeholder(&up)).then_some(up)
}

fn is_disallowed_species_epithet(word: &str) -> bool {
    let low = word.trim_end_matches('.').to_ascii_lowercase();
    matches!(
        low.as_str(),
        "sp" | "spp"
            | "cf"
            | "aff"
            | "gen"
            | "genomosp"
            | "subsp"
            | "bacterium"
            | "species"
            | "strain"
            | "isolate"
            | "unknown"
            | "unclassified"
            | "unspecified"
            | "other"
            | "mixed"
            | "group"
            | "complex"
    )
}

/// True when `species` is a valid two-word binomial species name (two
/// non-placeholder alphabetic words, rejecting genus-only placeholders such as
/// `Genus sp.` or `Genus spp.`).
pub fn is_valid_two_word_species(species: &str) -> bool {
    if is_placeholder(species) {
        return false;
    }
    let words: Vec<&str> = species.split_whitespace().collect();
    if words.len() != 2 {
        return false;
    }
    let genus = words[0];
    let epithet = words[1];
    genus.len() >= 2
        && epithet.len() >= 2
        && genus.chars().next().is_some_and(char::is_uppercase)
        && genus.bytes().all(|b| b.is_ascii_alphabetic())
        && epithet.bytes().all(|b| b.is_ascii_alphabetic())
        && !is_placeholder(genus)
        && !is_placeholder(epithet)
        && !is_disallowed_species_epithet(epithet)
}

/// Two-word species name under R2 (`src/curate.rs` `species_of`): the first two
/// whitespace-separated words of `species`, else `genome_name`, when both are
/// valid non-placeholder alphabetic species words (rejecting one-word species
/// and genus-only placeholders like `Genus sp.`).
pub fn normalize_species(species: Option<&str>, genome_name: Option<&str>) -> Option<String> {
    for candidate in [species, genome_name].into_iter().flatten() {
        if is_placeholder(candidate) {
            continue;
        }
        let words: Vec<&str> = candidate.split_whitespace().take(2).collect();
        if words.len() == 2 && words[0].chars().next().is_some_and(char::is_uppercase) {
            let joined = words.join(" ");
            if is_valid_two_word_species(&joined) {
                return Some(joined);
            }
        }
    }
    None
}

// ---------------------------------------------------------------- union-find & synonym map

struct UnionFind {
    parent: Vec<usize>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        UnionFind {
            parent: (0..n).collect(),
        }
    }

    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra != rb {
            if ra < rb {
                self.parent[rb] = ra;
            } else {
                self.parent[ra] = rb;
            }
        }
    }
}

#[derive(Default)]
struct EquivDomain {
    to_id: FxHashMap<String, usize>,
    keys: Vec<String>,
    uf: Vec<usize>,
    canonical: FxHashMap<String, String>,
}

impl EquivDomain {
    fn intern(&mut self, key: String) -> usize {
        if let Some(&id) = self.to_id.get(&key) {
            return id;
        }
        let id = self.keys.len();
        self.keys.push(key.clone());
        self.uf.push(id);
        self.to_id.insert(key, id);
        id
    }

    fn find(&mut self, mut x: usize) -> usize {
        while self.uf[x] != x {
            self.uf[x] = self.uf[self.uf[x]];
            x = self.uf[x];
        }
        x
    }

    fn link(&mut self, a: String, b: String) {
        let ia = self.intern(a);
        let ib = self.intern(b);
        let ra = self.find(ia);
        let rb = self.find(ib);
        if ra != rb {
            if ra < rb {
                self.uf[rb] = ra;
            } else {
                self.uf[ra] = rb;
            }
        }
    }

    fn finalize(&mut self) {
        let n = self.keys.len();
        let mut groups: FxHashMap<usize, Vec<usize>> = FxHashMap::default();
        for i in 0..n {
            let r = self.find(i);
            groups.entry(r).or_default().push(i);
        }
        self.canonical.clear();
        for members in groups.values() {
            // Prefer BioSample/BioProject canonical prefix if present, then
            // lexicographically smallest key for order-independent determinism.
            let rep = members
                .iter()
                .map(|&i| self.keys[i].as_str())
                .min_by(|a, b| {
                    let rank = |s: &str| {
                        if s.starts_with("SAM") || s.starts_with("PRJ") || s.starts_with("ASM:") {
                            0u8
                        } else {
                            1u8
                        }
                    };
                    rank(a).cmp(&rank(b)).then_with(|| a.cmp(b))
                })
                .unwrap()
                .to_string();
            for &i in members {
                self.canonical.insert(self.keys[i].clone(), rep.clone());
            }
        }
    }

    fn resolve<'a>(&'a self, key: &'a str) -> &'a str {
        self.canonical.get(key).map_or(key, String::as_str)
    }
}

/// Pluggable INSDC/ENA/NCBI accession alias equivalence classes.
///
/// Resolves `SAMEA`<->`ERS`, `SAMN`<->`SRS`, `SAMD`<->`DRS`, run-to-sample
/// links (`ERR`/`SRR`/`DRR` <-> BioSample), `PRJEB`<->`ERP`, `PRJNA`<->`SRP`,
/// `PRJDB`<->`DRP`, and assembly aliases via transitive Union-Find closure.
#[derive(Default)]
pub struct SynonymMap {
    sample: EquivDomain,
    study: EquivDomain,
    assembly: EquivDomain,
    pair_count: usize,
    refused_count: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AliasDomain {
    Sample,
    Study,
    Assembly,
}

impl SynonymMap {
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of raw equivalence links inserted into the map.
    pub fn pair_count(&self) -> usize {
        self.pair_count
    }

    /// Number of synonym rows refused for failing per-domain accession shape
    /// checks.
    pub fn refused_count(&self) -> usize {
        self.refused_count
    }

    fn add_pair_checked(&mut self, domain: AliasDomain, a: &str, b: &str) -> bool {
        match domain {
            AliasDomain::Sample => {
                let na = collapse_upper(a);
                let nb = collapse_upper(b);
                let na = na.strip_prefix("BIOSAMPLE:").unwrap_or(&na).trim();
                let nb = nb.strip_prefix("BIOSAMPLE:").unwrap_or(&nb).trim();
                let valid = |t: &str| {
                    !is_placeholder(t) && (is_valid_biosample_token(t) || is_valid_sra_token(t))
                };
                if valid(na) && valid(nb) {
                    if na != nb {
                        self.sample.link(na.to_string(), nb.to_string());
                        self.pair_count += 1;
                    }
                    true
                } else {
                    false
                }
            }
            AliasDomain::Study => {
                let na = collapse_upper(a);
                let nb = collapse_upper(b);
                let na = na.strip_prefix("BIOPROJECT:").unwrap_or(&na).trim();
                let nb = nb.strip_prefix("BIOPROJECT:").unwrap_or(&nb).trim();
                let valid = |t: &str| !is_placeholder(t) && is_valid_bioproject_token(t);
                if valid(na) && valid(nb) {
                    if na != nb {
                        self.study.link(na.to_string(), nb.to_string());
                        self.pair_count += 1;
                    }
                    true
                } else {
                    false
                }
            }
            AliasDomain::Assembly => {
                if let (Some(na), Some(nb)) =
                    (normalize_assembly_token(a), normalize_assembly_token(b))
                {
                    if na != nb {
                        self.assembly.link(na, nb);
                        self.pair_count += 1;
                    }
                    true
                } else {
                    false
                }
            }
        }
    }

    /// Adds an equivalence link `(a, b)` in `domain`. Call [`Self::finalize`]
    /// before querying if building manually. Rejects and counts placeholders
    /// and tokens that do not match the domain's accession shape.
    pub fn add_pair(&mut self, domain: AliasDomain, a: &str, b: &str) {
        if !self.add_pair_checked(domain, a, b) {
            self.refused_count += 1;
        }
    }

    /// Computes canonical representatives for all equivalence classes.
    pub fn finalize(&mut self) {
        self.sample.finalize();
        self.study.finalize();
        self.assembly.finalize();
    }

    pub fn resolve_sample<'a>(&'a self, key: &'a str) -> &'a str {
        self.sample.resolve(key)
    }

    pub fn resolve_study<'a>(&'a self, key: &'a str) -> &'a str {
        self.study.resolve(key)
    }

    pub fn resolve_assembly<'a>(&'a self, key: &'a str) -> &'a str {
        self.assembly.resolve(key)
    }

    /// Loads one or more TSV or JSONL synonym maps, returning the finalized
    /// map and a deterministic SHA-256 receipt over the input file bytes (or
    /// `None` when `paths` is empty).
    pub fn load(paths: &[PathBuf]) -> Result<(Self, Option<String>)> {
        if paths.is_empty() {
            return Ok((Self::new(), None));
        }
        let mut map = Self::new();
        let mut digest_ctx = ring::digest::Context::new(&ring::digest::SHA256);
        for path in paths {
            let bytes = std::fs::read(path)
                .with_context(|| format!("read synonym map {}", path.display()))?;
            digest_ctx.update(&(bytes.len() as u64).to_le_bytes());
            digest_ctx.update(&bytes);
            let text = std::str::from_utf8(&bytes)
                .with_context(|| format!("synonym map {} is not UTF-8", path.display()))?;
            let first_non_empty = text
                .lines()
                .map(str::trim)
                .find(|l| !l.is_empty() && !l.starts_with('#'));
            let is_jsonl =
                path.extension().and_then(|e| e.to_str()).is_some_and(|e| {
                    e.eq_ignore_ascii_case("jsonl") || e.eq_ignore_ascii_case("json")
                }) || first_non_empty.is_some_and(|l| l.starts_with('{'));
            if is_jsonl {
                map.parse_jsonl(text, path)?;
            } else {
                map.parse_tsv(text, path)?;
            }
        }
        map.finalize();
        let receipt = hex_bytes(digest_ctx.finish().as_ref());
        Ok((map, Some(receipt)))
    }

    fn parse_tsv(&mut self, text: &str, path: &Path) -> Result<()> {
        for (idx, raw_line) in text.lines().enumerate() {
            let line = raw_line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').map(str::trim).collect();
            if idx == 0 && looks_like_synonym_header(&cols) {
                continue;
            }
            match cols.as_slice() {
                [kind, a, b, ..] => {
                    let domain = parse_alias_domain(kind, a, b).with_context(|| {
                        format!(
                            "{}:{}: unknown synonym kind {kind:?}",
                            path.display(),
                            idx + 1
                        )
                    })?;
                    self.add_pair(domain, a, b);
                }
                [a, b] => {
                    let domain = infer_alias_domain(a, b);
                    self.add_pair(domain, a, b);
                }
                _ => bail!(
                    "{}:{}: expected 2 or 3 tab-separated columns",
                    path.display(),
                    idx + 1
                ),
            }
        }
        Ok(())
    }

    fn parse_jsonl(&mut self, text: &str, path: &Path) -> Result<()> {
        for (idx, raw_line) in text.lines().enumerate() {
            let line = raw_line.trim();
            if line.is_empty() {
                continue;
            }
            let v: Value = serde_json::from_str(line)
                .with_context(|| format!("{}:{}", path.display(), idx + 1))?;
            let kind = v.get("kind").and_then(Value::as_str).unwrap_or("");
            if let Some(arr) = v.get("accessions").and_then(Value::as_array) {
                let items: Vec<&str> = arr.iter().filter_map(Value::as_str).collect();
                if items.len() >= 2 {
                    let domain = if kind.is_empty() {
                        infer_alias_domain(items[0], items[1])
                    } else {
                        parse_alias_domain(kind, items[0], items[1]).with_context(|| {
                            format!(
                                "{}:{}: unknown synonym kind {kind:?}",
                                path.display(),
                                idx + 1
                            )
                        })?
                    };
                    let mut row_refused = false;
                    for pair in items.windows(2) {
                        if !self.add_pair_checked(domain, pair[0], pair[1]) {
                            row_refused = true;
                        }
                    }
                    if row_refused {
                        self.refused_count += 1;
                    }
                } else {
                    self.refused_count += 1;
                }
            } else if let (Some(a), Some(b)) = (
                v.get("a")
                    .or_else(|| v.get("accession_a"))
                    .and_then(Value::as_str),
                v.get("b")
                    .or_else(|| v.get("accession_b"))
                    .and_then(Value::as_str),
            ) {
                let domain = if kind.is_empty() {
                    infer_alias_domain(a, b)
                } else {
                    parse_alias_domain(kind, a, b).with_context(|| {
                        format!(
                            "{}:{}: unknown synonym kind {kind:?}",
                            path.display(),
                            idx + 1
                        )
                    })?
                };
                self.add_pair(domain, a, b);
            } else {
                bail!(
                    "{}:{}: synonym JSONL line must carry `accessions` or `a`/`b` (`accession_a`/`accession_b`)",
                    path.display(),
                    idx + 1
                );
            }
        }
        Ok(())
    }
}

fn looks_like_synonym_header(cols: &[&str]) -> bool {
    let low: Vec<String> = cols.iter().map(|c| c.to_ascii_lowercase()).collect();
    matches!(
        low.first().map(String::as_str),
        Some("kind" | "domain" | "type" | "accession_a" | "alias" | "source" | "from")
    )
}

fn parse_alias_domain(kind: &str, a: &str, b: &str) -> Result<AliasDomain> {
    match kind.trim().to_ascii_lowercase().as_str() {
        "sample" | "biosample" | "sra" | "run" | "run_to_sample" | "sample_run" | "experiment" => {
            Ok(AliasDomain::Sample)
        }
        "study" | "bioproject" | "project" => Ok(AliasDomain::Study),
        "assembly" | "gca_gcf" => Ok(AliasDomain::Assembly),
        "" => Ok(infer_alias_domain(a, b)),
        other => bail!("unsupported alias domain {other:?}"),
    }
}

fn infer_alias_domain(a: &str, b: &str) -> AliasDomain {
    for tok in [a, b] {
        let up = tok.trim().to_ascii_uppercase();
        if up.starts_with("PRJ")
            || up.starts_with("ERP")
            || up.starts_with("SRP")
            || up.starts_with("DRP")
        {
            return AliasDomain::Study;
        }
        if up.starts_with("GCA_") || up.starts_with("GCF_") || up.starts_with("ASM:") {
            return AliasDomain::Assembly;
        }
    }
    AliasDomain::Sample
}

// ---------------------------------------------------------------- thresholds

/// Species-specific genomic Mash distance thresholds.
///
/// `near_dup_threshold` separates near-duplicate sequence copies from distinct
/// isolates; `close_relative_threshold` bounds the close-relative review band
/// (`near_dup_threshold < d <= close_relative_threshold`). The built-in default
/// pair (`0.0005`, `0.001`) is an unvalidated default.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpeciesThresholds {
    pub near_dup_threshold: f64,
    pub close_relative_threshold: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sketch_size: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub basis: Option<String>,
}

impl SpeciesThresholds {
    pub fn validate(&self, label: &str) -> Result<()> {
        ensure!(
            self.near_dup_threshold.is_finite()
                && self.close_relative_threshold.is_finite()
                && self.near_dup_threshold >= 0.0
                && self.close_relative_threshold <= 1.0
                && self.near_dup_threshold <= self.close_relative_threshold,
            "invalid thresholds for {label}: require 0.0 <= near_dup ({}) <= close_relative ({}) <= 1.0",
            self.near_dup_threshold,
            self.close_relative_threshold
        );
        if let Some(s) = self.sketch_size {
            ensure!(
                s >= 1,
                "invalid sketch_size for {label}: require sketch_size >= 1, got {s}"
            );
        }
        Ok(())
    }
}

/// On-disk JSON format for `--thresholds`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ThresholdFile {
    #[serde(default = "default_thresholds_schema")]
    pub schema: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub k_sketch: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wilson_z: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub recommended_default_sketch_size: Option<usize>,
    #[serde(default)]
    pub default: Option<SpeciesThresholds>,
    #[serde(default)]
    pub species: BTreeMap<String, SpeciesThresholds>,
}

fn default_thresholds_schema() -> String {
    THRESHOLDS_SCHEMA.to_string()
}

/// Resolved threshold policy combining species-specific overrides with an
/// unvalidated default fallback.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ThresholdPolicy {
    pub default: SpeciesThresholds,
    /// Map keyed by normalized species slug (`curate::slug`).
    pub species: BTreeMap<String, SpeciesThresholds>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub required_sketch_size: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub required_k_sketch: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub config_sha256: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ResolvedThresholds {
    pub near_dup_threshold: f64,
    pub close_relative_threshold: f64,
    /// `"species"` when matched in `--thresholds`, `"default"` otherwise.
    pub source: String,
}

impl ThresholdPolicy {
    pub fn from_defaults(near_dup: f64, close_relative: f64) -> Result<Self> {
        let default = SpeciesThresholds {
            near_dup_threshold: near_dup,
            close_relative_threshold: close_relative,
            sketch_size: None,
            basis: Some(
                "unvalidated default cut-offs; sourcing validated cut-offs on real records requires a separate approved protocol"
                    .to_string(),
            ),
        };
        default.validate("default")?;
        Ok(ThresholdPolicy {
            default,
            species: BTreeMap::new(),
            required_sketch_size: None,
            required_k_sketch: None,
            config_sha256: None,
        })
    }

    pub fn load(
        path: Option<&Path>,
        fallback_near_dup: f64,
        fallback_close_relative: f64,
    ) -> Result<Self> {
        let mut policy = Self::from_defaults(fallback_near_dup, fallback_close_relative)?;
        let Some(path) = path else {
            return Ok(policy);
        };
        let bytes =
            std::fs::read(path).with_context(|| format!("read thresholds {}", path.display()))?;
        let file: ThresholdFile = serde_json::from_slice(&bytes)
            .with_context(|| format!("parse thresholds {}", path.display()))?;
        ensure!(
            file.schema == THRESHOLDS_SCHEMA,
            "{}: unsupported thresholds schema {:?}, expected {THRESHOLDS_SCHEMA:?}",
            path.display(),
            file.schema
        );
        if let Some(ks) = file.k_sketch {
            ensure!(
                (MIN_K..=MAX_K).contains(&ks),
                "{}: invalid k_sketch {ks}, expected in {MIN_K}..={MAX_K}",
                path.display()
            );
            policy.required_k_sketch = Some(ks);
        }
        if let Some(s) = file.recommended_default_sketch_size {
            ensure!(
                s >= 1,
                "{}: invalid recommended_default_sketch_size {s}",
                path.display()
            );
            policy.required_sketch_size = Some(s);
        }
        if let Some(d) = file.default {
            d.validate("default")?;
            if let Some(ds) = d.sketch_size {
                if let Some(req) = policy.required_sketch_size {
                    ensure!(
                        ds == req,
                        "{}: default.sketch_size ({ds}) disagrees with recommended_default_sketch_size ({req})",
                        path.display()
                    );
                } else {
                    policy.required_sketch_size = Some(ds);
                }
            }
            policy.default = d;
        }
        for (name, t) in file.species {
            t.validate(&name)?;
            let slug = curate::slug(&name);
            ensure!(
                !slug.is_empty(),
                "{}: empty species key {name:?}",
                path.display()
            );
            policy.species.insert(slug, t);
        }
        policy.config_sha256 = Some(sha256(&bytes));
        Ok(policy)
    }

    /// Fail-closed check ensuring the active `(k_sketch, sketch_size)` match
    /// any `k_sketch` / `sketch_size` pinned in the threshold configuration.
    pub fn validate_sketch_params(&self, k_sketch: usize, sketch_size: usize) -> Result<()> {
        if let Some(req_k) = self.required_k_sketch {
            ensure!(
                k_sketch == req_k,
                "thresholds file requires k_sketch={req_k}, but active k_sketch is {k_sketch}"
            );
        }
        if let Some(req_s) = self.required_sketch_size {
            ensure!(
                sketch_size == req_s,
                "thresholds file requires sketch_size={req_s}, but active sketch_size is {sketch_size}; pass --sketch-size {req_s} (or rebuild reference index at s={req_s})"
            );
        }
        for (slug, t) in &self.species {
            if let Some(sp_s) = t.sketch_size {
                ensure!(
                    sketch_size == sp_s,
                    "thresholds file species {slug:?} requires sketch_size={sp_s}, but active sketch_size is {sketch_size}"
                );
            }
        }
        Ok(())
    }

    pub fn for_species(&self, species_slug: Option<&str>) -> ResolvedThresholds {
        if let Some(slug) = species_slug
            && let Some(t) = self.species.get(slug)
        {
            return ResolvedThresholds {
                near_dup_threshold: t.near_dup_threshold,
                close_relative_threshold: t.close_relative_threshold,
                source: "species".to_string(),
            };
        }
        ResolvedThresholds {
            near_dup_threshold: self.default.near_dup_threshold,
            close_relative_threshold: self.default.close_relative_threshold,
            source: "default".to_string(),
        }
    }
}

// ---------------------------------------------------------------- fast inverted MinHash index

/// Inverted posting index over a deterministic prefix of each bottom-`s`
/// MinHash sketch for sub-millisecond candidate filtering before exact
/// [`cluster::mash_distance`] verification.
///
/// For any configured cut-off and sketch size, [`band_search_plan`] computes the
/// exact minimum shared hash count `min_shared` directly from
/// [`mash_distance_band`]. When `min_shared >= 1`, indexing the lowest
/// `prefix_len = (max_mismatches + 1).min(sketch_size)` hashes (floored by the
/// requested `index_hashes`, default `64`) guarantees by the pigeonhole
/// principle that every pair inside either Wilson error band shares at least
/// one indexed prefix hash (zero missed pairs). Index postings scale linearly
/// with `prefix_len` (`64` hashes/genome at default `s = 1,000` / `0.001` where
/// the exact minimum required prefix is `63`, `87` at `s = 1,000` / `0.0015`,
/// and `113` at `s = 2,000` / `0.001`). When `min_shared == 0` or a query needs
/// a wider prefix than built, lookup falls back to comparing every reference
/// (`O(N_ref)` comparisons per query). Sketches shorter than `index_hashes` are
/// also checked directly.
pub struct SketchIndex {
    k: usize,
    sketch_size: usize,
    index_hashes: usize,
    full_scan: bool,
    sketches: Vec<Vec<u64>>,
    postings: FxHashMap<u64, Vec<u32>>,
    short_refs: Vec<u32>,
}

/// Thread-local scratch space for zero-allocation [`SketchIndex::query_with_scratch`].
pub struct QueryScratch {
    counts: Vec<u32>,
    touched: Vec<u32>,
}

impl QueryScratch {
    pub fn new(n_refs: usize) -> Self {
        QueryScratch {
            counts: vec![0; n_refs],
            touched: Vec::new(),
        }
    }
}

fn min_shared_for_distance(sketch_size: usize, k: usize, max_distance: f64) -> Option<usize> {
    if sketch_size == 0 || !max_distance.is_finite() || max_distance < 0.0 {
        return None;
    }
    if max_distance >= 1.0 {
        return Some(0);
    }
    let mut lo = 0usize;
    let mut hi = sketch_size + 1;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let j = mid as f64 / sketch_size as f64;
        if cluster::mash_distance(j, k) <= max_distance {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    (lo <= sketch_size).then_some(lo)
}

impl SketchIndex {
    pub fn build(
        sketches: Vec<Vec<u64>>,
        k: usize,
        sketch_size: usize,
        index_hashes: usize,
    ) -> Self {
        let index_hashes = index_hashes.max(1).min(sketch_size.max(1));
        let mut postings: FxHashMap<u64, Vec<u32>> = FxHashMap::default();
        let mut short_refs = Vec::new();
        for (idx, sketch) in sketches.iter().enumerate() {
            if sketch.is_empty() {
                continue;
            }
            if sketch.len() < index_hashes {
                short_refs.push(idx as u32);
            }
            for &h in sketch.iter().take(index_hashes) {
                postings.entry(h).or_default().push(idx as u32);
            }
        }
        SketchIndex {
            k,
            sketch_size,
            index_hashes,
            full_scan: false,
            sketches,
            postings,
            short_refs,
        }
    }

    /// Builds a [`SketchIndex`] that skips posting construction and compares
    /// every reference sketch on each query (used when every active cut-off has
    /// `min_shared == 0`).
    pub fn build_full_scan(sketches: Vec<Vec<u64>>, k: usize, sketch_size: usize) -> Self {
        SketchIndex {
            k,
            sketch_size,
            index_hashes: 0,
            full_scan: true,
            sketches,
            postings: FxHashMap::default(),
            short_refs: Vec::new(),
        }
    }

    pub fn index_hashes(&self) -> usize {
        self.index_hashes
    }

    pub fn is_full_scan(&self) -> bool {
        self.full_scan
    }

    pub fn len(&self) -> usize {
        self.sketches.len()
    }

    pub fn is_empty(&self) -> bool {
        self.sketches.is_empty()
    }

    /// Returns all `(ref_index, mash_distance)` with `mash_distance <= max_distance`,
    /// sorted ascending by `(mash_distance, ref_index)`.
    pub fn query(&self, sketch: &[u64], max_distance: f64) -> Vec<(usize, f64)> {
        let mut scratch = QueryScratch::new(self.sketches.len());
        self.query_with_scratch(sketch, max_distance, &mut scratch)
    }

    /// [`Self::query`] reusing caller-owned scratch counters.
    pub fn query_with_scratch(
        &self,
        sketch: &[u64],
        max_distance: f64,
        scratch: &mut QueryScratch,
    ) -> Vec<(usize, f64)> {
        let mut hits = Vec::new();
        self.for_each_hit_with_scratch(sketch, max_distance, scratch, |idx, d, _, _| {
            hits.push((idx, d));
        });
        hits.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
        hits
    }

    /// Visits every `(ref_index, mash_distance, shared, seen)` with
    /// `mash_distance <= max_distance` without allocating a full hit vector.
    pub fn for_each_hit_with_scratch(
        &self,
        sketch: &[u64],
        max_distance: f64,
        scratch: &mut QueryScratch,
        mut visit: impl FnMut(usize, f64, usize, usize),
    ) {
        if sketch.is_empty()
            || self.sketches.is_empty()
            || !max_distance.is_finite()
            || max_distance < 0.0
        {
            return;
        }
        let Some(min_shared) = min_shared_for_distance(self.sketch_size, self.k, max_distance)
        else {
            return;
        };
        let m_max = self.sketch_size.saturating_sub(min_shared);
        let needed_prefix = (m_max + 1).min(self.sketch_size);
        let needs_full_scan =
            self.full_scan || min_shared == 0 || needed_prefix > self.index_hashes;
        if needs_full_scan {
            for (i, ref_s) in self.sketches.iter().enumerate() {
                if ref_s.is_empty() {
                    continue;
                }
                let (shared, seen) = jaccard_counts(sketch, ref_s, self.sketch_size);
                let j = if seen == 0 {
                    0.0
                } else {
                    shared as f64 / seen as f64
                };
                let d = cluster::mash_distance(j, self.k);
                if d <= max_distance {
                    visit(i, d, shared, seen);
                }
            }
            return;
        }

        if scratch.counts.len() < self.sketches.len() {
            scratch.counts.resize(self.sketches.len(), 0);
        }

        let b = self.index_hashes;
        // Exact pigeonhole lower bound: when both sketches hold >= B values and
        // m_max < B, at least B - m_max shared hashes appear in both B-prefixes.
        // If either sketch is shorter than B, at least 1 shared hash appears in
        // both prefixes (and refs shorter than B are also scanned directly).
        let min_hits = if sketch.len() >= b {
            (b - m_max) as u32
        } else {
            1u32
        };

        for &h in sketch.iter().take(b) {
            if let Some(list) = self.postings.get(&h) {
                for &ref_idx in list {
                    let c = &mut scratch.counts[ref_idx as usize];
                    if *c == 0 {
                        scratch.touched.push(ref_idx);
                    }
                    *c += 1;
                }
            }
        }

        let has_short = !self.short_refs.is_empty();
        let mut checked_short: FxHashSet<u32> = FxHashSet::default();
        for &ref_idx in &scratch.touched {
            let count = scratch.counts[ref_idx as usize];
            let idx = ref_idx as usize;
            let ref_s = &self.sketches[idx];
            if count >= min_hits || ref_s.len() < b {
                if has_short && ref_s.len() < b {
                    checked_short.insert(ref_idx);
                }
                let (shared, seen) = jaccard_counts(sketch, ref_s, self.sketch_size);
                let j = if seen == 0 {
                    0.0
                } else {
                    shared as f64 / seen as f64
                };
                let d = cluster::mash_distance(j, self.k);
                if d <= max_distance {
                    visit(idx, d, shared, seen);
                }
            }
        }
        for &ref_idx in &scratch.touched {
            scratch.counts[ref_idx as usize] = 0;
        }
        scratch.touched.clear();

        for &ref_idx in &self.short_refs {
            if checked_short.contains(&ref_idx) {
                continue;
            }
            let idx = ref_idx as usize;
            let ref_s = &self.sketches[idx];
            let (shared, seen) = jaccard_counts(sketch, ref_s, self.sketch_size);
            let j = if seen == 0 {
                0.0
            } else {
                shared as f64 / seen as f64
            };
            let d = cluster::mash_distance(j, self.k);
            if d <= max_distance {
                visit(idx, d, shared, seen);
            }
        }
    }
}

/// Counts `(shared, seen)` over the bottom-`s` union of two sorted MinHash
/// sketches, matching [`cluster::jaccard`] exactly (`shared as f64 / seen as f64`).
pub fn jaccard_counts(a: &[u64], b: &[u64], s: usize) -> (usize, usize) {
    let (mut i, mut j, mut seen, mut shared) = (0, 0, 0, 0);
    while seen < s && i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            Ordering::Less => i += 1,
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                shared += 1;
                i += 1;
                j += 1;
            }
        }
        seen += 1;
    }
    let seen = (seen + (a.len() - i) + (b.len() - j)).min(s);
    (shared, seen)
}

/// Computes `(d_point, d_lo, d_hi)` for a bottom-`s` MinHash comparison using
/// the Wilson score confidence interval on `shared / seen` at normal quantile
/// `z`. When `subsampled == false` (both sketches hold complete k-mer sets with
/// `seen < s`), sampling variance is zero and `d_lo == d_hi == d_point`.
pub fn mash_distance_band(
    shared: usize,
    seen: usize,
    k: usize,
    z: f64,
    subsampled: bool,
) -> (f64, f64, f64) {
    if seen == 0 {
        return (1.0, 1.0, 1.0);
    }
    let p = shared as f64 / seen as f64;
    let d_point = cluster::mash_distance(p, k);
    if !subsampled || !z.is_finite() || z <= 0.0 {
        return (d_point, d_point, d_point);
    }
    let n = seen as f64;
    let z2 = z * z;
    let denom = 1.0 + z2 / n;
    let center = p + z2 / (2.0 * n);
    let half = z * ((p * (1.0 - p)) / n + z2 / (4.0 * n * n)).sqrt();
    let j_lo = ((center - half) / denom).clamp(0.0, 1.0);
    let j_hi = ((center + half) / denom).clamp(0.0, 1.0);
    // Mash distance decreases monotonically as Jaccard increases.
    let d_lo = cluster::mash_distance(j_hi, k);
    let d_hi = cluster::mash_distance(j_lo, k);
    (d_point, d_lo.min(d_point), d_hi.max(d_point))
}

/// Exact candidate-search plan derived directly from [`mash_distance_band`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BandSearchPlan {
    /// No sketch pair can satisfy `d_lo <= cutoff` (e.g. negative/non-finite
    /// cut-off or `sketch_size == 0`).
    Empty,
    /// Every pair with `d_lo <= cutoff` shares at least `min_shared >= 1`
    /// hashes and has at most `max_mismatches = sketch_size - min_shared`
    /// mismatches, so indexing `prefix_len = (max_mismatches + 1).min(sketch_size)`
    /// lowest hashes guarantees at least one shared prefix hash.
    Prefix {
        min_shared: usize,
        max_mismatches: usize,
        prefix_len: usize,
        max_distance: f64,
    },
    /// Even `0` shared hashes satisfies `d_lo <= cutoff`; every sketch must be
    /// compared directly.
    FullScan,
}

/// Returns the exact smallest number of shared hashes `shared` in
/// `0..=sketch_size` whose lower Wilson score bound from
/// [`mash_distance_band`] (with `subsampled = true`) satisfies `d_lo <= cutoff`.
///
/// Returns `None` when `sketch_size == 0`, `cutoff` is not finite, or
/// `cutoff < 0.0`. Returns `Some(0)` when even zero shared hashes sits inside
/// the error band (`d_lo <= cutoff`), requiring a full scan.
pub fn min_shared_for_band(sketch_size: usize, k: usize, z: f64, cutoff: f64) -> Option<usize> {
    if sketch_size == 0 || !cutoff.is_finite() || cutoff < 0.0 {
        return None;
    }
    if cutoff >= 1.0 {
        return Some(0);
    }
    // `mash_distance_band(shared, sketch_size, k, z, true).1` (`d_lo`) decreases
    // monotonically as `shared` increases from `0` to `sketch_size`.
    let mut lo = 0usize;
    let mut hi = sketch_size + 1;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let (_, d_lo, _) = mash_distance_band(mid, sketch_size, k, z, true);
        if d_lo <= cutoff {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    (lo <= sketch_size).then_some(lo)
}

/// Computes the exact [`BandSearchPlan`] directly from [`mash_distance_band`]
/// for any `(sketch_size, k, z, cutoff)` so candidate search skips zero pairs
/// inside the Wilson score error band.
pub fn band_search_plan(sketch_size: usize, k: usize, z: f64, cutoff: f64) -> BandSearchPlan {
    let Some(min_shared) = min_shared_for_band(sketch_size, k, z, cutoff) else {
        return BandSearchPlan::Empty;
    };
    if min_shared == 0 {
        return BandSearchPlan::FullScan;
    }
    let max_mismatches = sketch_size.saturating_sub(min_shared);
    let prefix_len = (max_mismatches + 1).min(sketch_size);
    let d_at_min_shared = cluster::mash_distance(min_shared as f64 / sketch_size as f64, k);
    let max_distance = d_at_min_shared.max(cutoff).min(1.0);
    if max_distance >= 1.0 {
        return BandSearchPlan::FullScan;
    }
    BandSearchPlan::Prefix {
        min_shared,
        max_mismatches,
        prefix_len,
        max_distance,
    }
}

/// Exact upper observable Mash distance whose lower Wilson score bound at
/// `(k, sketch_size, z)` can still satisfy `d_lo <= cutoff`, computed directly
/// via [`mash_distance_band`]. Used to expand [`SketchIndex`] candidate
/// retrieval so no pair inside a cut-off error band is pruned before evaluation.
pub fn search_max_distance(cutoff: f64, k: usize, sketch_size: usize, z: f64) -> f64 {
    if !cutoff.is_finite() || cutoff < 0.0 {
        return cutoff;
    }
    if cutoff == 0.0 || sketch_size == 0 || !z.is_finite() || z <= 0.0 {
        return cutoff.clamp(0.0, 1.0);
    }
    match band_search_plan(sketch_size, k, z, cutoff) {
        BandSearchPlan::Empty => cutoff,
        BandSearchPlan::FullScan => 1.0,
        BandSearchPlan::Prefix { max_distance, .. } => max_distance,
    }
}

fn build_sketch_index_for_cutoffs(
    sketches: Vec<Vec<u64>>,
    k_sketch: usize,
    sketch_size: usize,
    requested_index_hashes: usize,
    cutoffs: impl IntoIterator<Item = f64>,
) -> SketchIndex {
    let mut required_prefix = 0usize;
    let mut saw_prefix_cutoff = false;
    let mut saw_full_scan_cutoff = false;
    for cutoff in cutoffs {
        match band_search_plan(sketch_size, k_sketch, SKETCH_ERROR_BAND_Z, cutoff) {
            BandSearchPlan::Empty => {}
            BandSearchPlan::Prefix { prefix_len, .. } => {
                saw_prefix_cutoff = true;
                required_prefix = required_prefix.max(prefix_len);
            }
            BandSearchPlan::FullScan => {
                saw_full_scan_cutoff = true;
            }
        }
    }
    if saw_full_scan_cutoff && !saw_prefix_cutoff {
        return SketchIndex::build_full_scan(sketches, k_sketch, sketch_size);
    }
    let effective_prefix = requested_index_hashes
        .max(required_prefix)
        .max(1)
        .min(sketch_size.max(1));
    SketchIndex::build(sketches, k_sketch, sketch_size, effective_prefix)
}

// ---------------------------------------------------------------- flexible metadata ingestion

/// One genome metadata/provenance input row (compatible with `genomes.jsonl`,
/// sidecar `genome_provenance.jsonl`, and external portal query JSONL).
#[derive(Clone, Debug, Default)]
pub struct MetadataRow {
    pub genome_id: String,
    pub species: Option<String>,
    pub species_slug: Option<String>,
    pub assembly_accessions: Vec<String>,
    pub biosample_accessions: Vec<String>,
    pub sra_accessions: Vec<String>,
    pub bioproject_accessions: Vec<String>,
    pub pmids: Vec<String>,
    pub malformed: MalformedAccessionCounts,
    pub strain: Option<String>,
    pub subject_id: Option<String>,
    pub fasta_path: Option<PathBuf>,
    pub fnv64_k31: Option<String>,
    pub sha256_k31: Option<String>,
    pub assembly_sha256: Option<String>,
    pub n_kmers: Option<u64>,
    pub contigs: Option<u32>,
    pub bp: Option<u64>,
    pub sketch_k21: Option<Vec<u64>>,
    pub sketch_k31: Option<Vec<u64>>,
}

fn value_strings(v: &Value) -> Vec<String> {
    match v {
        Value::Null => Vec::new(),
        Value::String(s) => {
            let t = s.trim();
            if t.is_empty() {
                Vec::new()
            } else {
                vec![t.to_string()]
            }
        }
        Value::Number(n) => vec![n.to_string()],
        Value::Bool(_) | Value::Object(_) => Vec::new(),
        Value::Array(items) => items.iter().flat_map(value_strings).collect(),
    }
}

fn first_string(obj: &serde_json::Map<String, Value>, keys: &[&str]) -> Option<String> {
    for &key in keys {
        if let Some(v) = obj.get(key)
            && let Some(s) = value_strings(v).into_iter().next()
        {
            return Some(s);
        }
    }
    None
}

fn collect_strings(obj: &serde_json::Map<String, Value>, keys: &[&str]) -> Vec<String> {
    let mut out = Vec::new();
    for &key in keys {
        if let Some(v) = obj.get(key) {
            out.extend(value_strings(v));
        }
    }
    out
}

fn optional_u64(obj: &serde_json::Map<String, Value>, key: &str) -> Option<u64> {
    obj.get(key).and_then(|v| match v {
        Value::Number(n) => n.as_u64(),
        Value::String(s) => s.trim().parse::<u64>().ok(),
        _ => None,
    })
}

fn optional_u64_vec(obj: &serde_json::Map<String, Value>, key: &str) -> Result<Option<Vec<u64>>> {
    let Some(v) = obj.get(key) else {
        return Ok(None);
    };
    if v.is_null() {
        return Ok(None);
    }
    let arr = v
        .as_array()
        .with_context(|| format!("{key} must be an array of integers"))?;
    let mut out = Vec::with_capacity(arr.len());
    for item in arr {
        let n = item
            .as_u64()
            .with_context(|| format!("{key} contains non-u64 element {item}"))?;
        out.push(n);
    }
    Ok(Some(out))
}

fn ensure_consistent_k31_sketch(
    genome_id: &str,
    n_kmers: Option<u64>,
    sketch_k31: Option<&[u64]>,
    has_kset_digest: bool,
    source: &str,
) -> Result<()> {
    if let (Some(n), Some(sk)) = (n_kmers, sketch_k31) {
        ensure!(
            !(n > 0 && sk.is_empty()),
            "{genome_id}: {source} has empty sketch_k31 while n_kmers is {n}"
        );
    }
    ensure!(
        !(has_kset_digest && n_kmers.is_none() && sketch_k31.is_some_and(<[u64]>::is_empty)),
        "{genome_id}: {source} has empty sketch_k31 and no n_kmers beside its k-mer digest"
    );
    Ok(())
}

fn parse_metadata_line(line: &str) -> Result<MetadataRow> {
    let v: Value = serde_json::from_str(line)?;
    let obj = v.as_object().context("JSONL row must be a JSON object")?;
    let genome_id = first_string(obj, &["genome_id", "sample_id", "id"])
        .context("row has no genome_id, sample_id, or id")?;
    let raw_species = first_string(obj, &["species"]);
    let raw_genome_name = first_string(obj, &["genome_name"]);
    let species = normalize_species(raw_species.as_deref(), raw_genome_name.as_deref());
    let species_slug = species
        .as_deref()
        .map(curate::slug)
        .filter(|s| !s.is_empty());

    let (assembly_accessions, mal_asm) = normalize_assembly_keys_checked(&collect_strings(
        obj,
        &[
            "assembly_accession",
            "assembly_accessions",
            "assembly_aliases",
            "refseq_assembly_accession",
        ],
    ));
    let (biosample_accessions, mal_bio) = normalize_biosample_keys_checked(&collect_strings(
        obj,
        &[
            "biosample_accession",
            "biosample_accessions",
            "biosample_aliases",
            "biosample",
        ],
    ));
    let (sra_accessions, mal_sra) = normalize_sra_keys_checked(&collect_strings(
        obj,
        &[
            "sra_accession",
            "sra_accessions",
            "run_accession",
            "ena_run",
        ],
    ));
    let (bioproject_accessions, mal_bp) = normalize_bioproject_keys_checked(&collect_strings(
        obj,
        &[
            "bioproject_accession",
            "bioproject_accessions",
            "bioproject_aliases",
            "study_accession",
        ],
    ));
    let (pmids, mal_pmid) = normalize_pmid_keys_checked(&collect_strings(
        obj,
        &["pmid", "pmids", "publication", "publications", "pubmed_id"],
    ));
    let malformed = MalformedAccessionCounts {
        total: mal_asm + mal_bio + mal_sra + mal_bp + mal_pmid,
        assembly: mal_asm,
        biosample: mal_bio,
        sra: mal_sra,
        bioproject: mal_bp,
        pmid: mal_pmid,
    };
    let strain = normalize_strain(first_string(obj, &["strain"]).as_deref());
    let subject_id =
        normalize_subject_id(first_string(obj, &["subject_id", "patient_id"]).as_deref());
    let fasta_path = first_string(obj, &["fasta_path"])
        .filter(|s| !is_placeholder(s))
        .map(PathBuf::from);

    let fnv64_k31 = first_string(obj, &["fnv64_k31", "kset_digest"])
        .filter(|s| !is_placeholder(s))
        .map(|s| s.to_ascii_lowercase());
    let sha256_k31 = first_string(obj, &["sha256_k31"])
        .filter(|s| !is_placeholder(s))
        .map(|s| s.to_ascii_lowercase());
    let assembly_sha256 = first_string(obj, &["assembly_sha256"])
        .filter(|s| !is_placeholder(s))
        .map(|s| s.to_ascii_lowercase());
    let n_kmers = optional_u64(obj, "n_kmers");
    let contigs = optional_u64(obj, "contigs").and_then(|c| u32::try_from(c).ok());
    let bp = optional_u64(obj, "bp").or_else(|| optional_u64(obj, "genome_length"));
    let sketch_k21 = optional_u64_vec(obj, "sketch_k21")?;
    let sketch_k31 = optional_u64_vec(obj, "sketch_k31")?;
    ensure_consistent_k31_sketch(
        &genome_id,
        n_kmers,
        sketch_k31.as_deref(),
        fnv64_k31.is_some() || sha256_k31.is_some(),
        "metadata row",
    )?;

    Ok(MetadataRow {
        genome_id,
        species,
        species_slug,
        assembly_accessions,
        biosample_accessions,
        sra_accessions,
        bioproject_accessions,
        pmids,
        malformed,
        strain,
        subject_id,
        fasta_path,
        fnv64_k31,
        sha256_k31,
        assembly_sha256,
        n_kmers,
        contigs,
        bp,
        sketch_k21,
        sketch_k31,
    })
}

fn merge_sorted_vec(dst: &mut Vec<String>, src: Vec<String>) {
    if src.is_empty() {
        return;
    }
    let mut set: BTreeSet<String> = dst.drain(..).collect();
    set.extend(src);
    *dst = set.into_iter().collect();
}

fn merge_metadata_row(dst: &mut MetadataRow, src: MetadataRow) {
    if dst.species.is_none() {
        dst.species = src.species;
        dst.species_slug = src.species_slug;
    }
    merge_sorted_vec(&mut dst.assembly_accessions, src.assembly_accessions);
    merge_sorted_vec(&mut dst.biosample_accessions, src.biosample_accessions);
    merge_sorted_vec(&mut dst.sra_accessions, src.sra_accessions);
    merge_sorted_vec(&mut dst.bioproject_accessions, src.bioproject_accessions);
    merge_sorted_vec(&mut dst.pmids, src.pmids);
    dst.malformed.add_assign(&src.malformed);
    if dst.strain.is_none() {
        dst.strain = src.strain;
    }
    if dst.subject_id.is_none() {
        dst.subject_id = src.subject_id;
    }
    if dst.fasta_path.is_none() {
        dst.fasta_path = src.fasta_path;
    }
    if dst.fnv64_k31.is_none() {
        dst.fnv64_k31 = src.fnv64_k31;
    }
    if dst.sha256_k31.is_none() {
        dst.sha256_k31 = src.sha256_k31;
    }
    if dst.assembly_sha256.is_none() {
        dst.assembly_sha256 = src.assembly_sha256;
    }
    if dst.n_kmers.is_none() {
        dst.n_kmers = src.n_kmers;
    }
    if dst.contigs.is_none() {
        dst.contigs = src.contigs;
    }
    if dst.bp.is_none() {
        dst.bp = src.bp;
    }
    if dst.sketch_k21.is_none() {
        dst.sketch_k21 = src.sketch_k21;
    }
    if dst.sketch_k31.is_none() {
        dst.sketch_k31 = src.sketch_k31;
    }
}

fn read_metadata_jsonl(path: &Path) -> Result<Vec<MetadataRow>> {
    let reader = BufReader::new(
        File::open(path).with_context(|| format!("open metadata JSONL {}", path.display()))?,
    );
    let mut rows = Vec::new();
    for (idx, line) in reader.lines().enumerate() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        rows.push(
            parse_metadata_line(trimmed)
                .with_context(|| format!("{}:{}", path.display(), idx + 1))?,
        );
    }
    Ok(rows)
}

fn validate_safe_genome_id_filename(genome_id: &str, flag_name: &str) -> Result<()> {
    ensure!(
        !genome_id.is_empty()
            && !genome_id.contains('/')
            && !genome_id.contains('\\')
            && !genome_id.contains('\0')
            && !genome_id.contains("..")
            && genome_id != ".",
        "{genome_id}: unsafe genome_id for file lookup under {flag_name}"
    );
    let mut comps = Path::new(genome_id).components();
    match (comps.next(), comps.next()) {
        (Some(Component::Normal(_)), None) => Ok(()),
        _ => bail!("{genome_id}: unsafe genome_id path components under {flag_name}"),
    }
}

fn validate_relative_subpath(rel: &Path, label: &str, flag_name: &str) -> Result<()> {
    let raw = rel.to_string_lossy();
    ensure!(
        !raw.is_empty() && !raw.contains('\0') && !raw.contains('\\'),
        "{label}: invalid path under {flag_name}"
    );
    ensure!(
        !rel.is_absolute(),
        "{label}: absolute path {} is refused; paths must resolve under {flag_name}",
        rel.display()
    );
    let mut saw_normal = false;
    for comp in rel.components() {
        match comp {
            Component::Normal(_) => saw_normal = true,
            Component::CurDir => {}
            Component::ParentDir | Component::RootDir | Component::Prefix(_) => {
                bail!(
                    "{label}: path {} escapes {flag_name} and is refused",
                    rel.display()
                );
            }
        }
    }
    ensure!(
        saw_normal,
        "{label}: path {} must name a file under {flag_name}",
        rel.display()
    );
    Ok(())
}

fn canonical_allowed_dir(dir: &Path, flag_name: &str) -> Result<PathBuf> {
    let canon = std::fs::canonicalize(dir)
        .with_context(|| format!("resolve {flag_name} directory {}", dir.display()))?;
    ensure!(
        canon.is_dir(),
        "{flag_name} path {} is not a directory",
        dir.display()
    );
    Ok(canon)
}

fn resolve_contained_file(
    canon_dir: &Path,
    rel: &Path,
    flag_name: &str,
    label: &str,
) -> Result<Option<PathBuf>> {
    validate_relative_subpath(rel, label, flag_name)?;
    let mut prefix = canon_dir.to_path_buf();
    for comp in rel.components() {
        if let Component::Normal(seg) = comp {
            prefix.push(seg);
            match std::fs::symlink_metadata(&prefix) {
                Ok(_) => {
                    let canon = std::fs::canonicalize(&prefix).with_context(|| {
                        format!(
                            "{label}: cannot resolve {} inside {flag_name}",
                            rel.display()
                        )
                    })?;
                    ensure!(
                        canon.starts_with(canon_dir),
                        "{label}: path {} escapes {flag_name} directory",
                        rel.display()
                    );
                }
                Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
                Err(e) => {
                    return Err(e).with_context(|| {
                        format!("{label}: inspect path {} under {flag_name}", rel.display())
                    });
                }
            }
        }
    }
    let canon = std::fs::canonicalize(&prefix)
        .with_context(|| format!("{label}: resolve {} under {flag_name}", rel.display()))?;
    ensure!(
        canon.starts_with(canon_dir),
        "{label}: path {} escapes {flag_name} directory",
        rel.display()
    );
    ensure!(
        canon.is_file(),
        "{label}: resolved path {} under {flag_name} is not a regular file",
        rel.display()
    );
    Ok(Some(canon))
}

fn resolve_fasta_for(
    genome_id: &str,
    explicit: Option<&Path>,
    canon_fasta_dir: Option<&Path>,
    flag_name: &str,
) -> Result<Option<PathBuf>> {
    if let Some(p) = explicit {
        validate_relative_subpath(p, genome_id, flag_name)?;
        let Some(dir) = canon_fasta_dir else {
            bail!(
                "{genome_id}: explicit fasta_path {} refused because {flag_name} was not provided",
                p.display()
            );
        };
        let resolved = resolve_contained_file(dir, p, flag_name, genome_id)?;
        let Some(path) = resolved else {
            bail!(
                "{genome_id}: explicit fasta_path {} does not exist under {flag_name}",
                p.display()
            );
        };
        return Ok(Some(path));
    }
    let Some(dir) = canon_fasta_dir else {
        return Ok(None);
    };
    validate_safe_genome_id_filename(genome_id, flag_name)?;
    for ext in ["fna.gz", "fna", "fa.gz", "fa", "fasta.gz", "fasta"] {
        let rel = PathBuf::from(format!("{genome_id}.{ext}"));
        if let Some(candidate) = resolve_contained_file(dir, &rel, flag_name, genome_id)? {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

// ---------------------------------------------------------------- reference index (`grm dedup index`)

/// One canonical reference record stored in `<index>/records.jsonl`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct IndexRecord {
    pub genome_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub species: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub species_slug: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub assembly_accessions: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub biosample_accessions: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sra_accessions: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bioproject_accessions: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pmids: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub strain: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subject_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fnv64_k31: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sha256_k31: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub assembly_sha256: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub n_kmers: Option<u64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub contigs: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bp: Option<u64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sketch_k21: Option<Vec<u64>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sketch_k31: Option<Vec<u64>>,
}

impl IndexRecord {
    /// True when the record holds no assembly, BioSample, or SRA accession.
    pub fn missing_accessions(&self) -> bool {
        self.assembly_accessions.is_empty()
            && self.biosample_accessions.is_empty()
            && self.sra_accessions.is_empty()
    }

    /// True when the record carries a non-empty MinHash sketch capable of
    /// ruling out genomic near-duplicates. Digests alone (`sha256_k31`,
    /// `fnv64_k31`, `assembly_sha256`) can detect exact copies but cannot rule
    /// out near copies.
    pub fn has_sequence_fingerprint(&self) -> bool {
        self.sketch_k21.as_ref().is_some_and(|s| !s.is_empty())
    }
}

/// Summary coverage counts for a reference index.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct IndexCounts {
    pub records: usize,
    pub with_assembly_accession: usize,
    pub with_biosample_accession: usize,
    pub with_sra_accession: usize,
    pub with_bioproject: usize,
    pub with_pmid: usize,
    pub with_strain: usize,
    pub with_subject_id: usize,
    pub accession_gap: usize,
    pub with_fnv64_k31: usize,
    pub with_sha256_k31: usize,
    pub with_assembly_sha256: usize,
    pub with_sketch_k21: usize,
    pub with_sketch_k31: usize,
    #[serde(default)]
    pub malformed_accessions: MalformedAccessionCounts,
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SpeciesIndexCounts {
    pub records: usize,
    pub accession_gap: usize,
    pub with_sketch_k21: usize,
    pub with_kset_digest: usize,
}

/// Versioned reference index manifest (`<index>/manifest.json`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct IndexManifest {
    pub schema: String,
    pub source_label: String,
    pub sealed_set_status: String,
    pub k_digest: usize,
    pub k_sketch: usize,
    pub sketch_size: usize,
    pub records_file: String,
    pub records_bytes: u64,
    pub records_sha256: String,
    pub index_sha256: String,
    pub counts: IndexCounts,
    pub per_species: BTreeMap<String, SpeciesIndexCounts>,
}

/// Configuration for [`build_index`].
#[derive(Clone, Debug)]
pub struct IndexConfig {
    pub metadata: Vec<PathBuf>,
    pub provenance: Option<PathBuf>,
    pub genome_ids: Option<PathBuf>,
    pub fasta_dir: Option<PathBuf>,
    pub counted: Vec<PathBuf>,
    pub sketches_dir: Option<PathBuf>,
    pub source_label: String,
    pub k_digest: usize,
    pub k_sketch: usize,
    pub sketch_size: usize,
    pub threads: Option<usize>,
    pub out_dir: PathBuf,
}

impl Default for IndexConfig {
    fn default() -> Self {
        IndexConfig {
            metadata: Vec::new(),
            provenance: None,
            genome_ids: None,
            fasta_dir: None,
            counted: Vec::new(),
            sketches_dir: None,
            source_label: "reference".to_string(),
            k_digest: DEFAULT_K_DIGEST,
            k_sketch: DEFAULT_K_SKETCH,
            sketch_size: DEFAULT_SKETCH_SIZE,
            threads: None,
            out_dir: PathBuf::new(),
        }
    }
}

/// A loaded and receipt-verified reference index.
#[derive(Clone, Debug)]
pub struct LoadedIndex {
    pub path: PathBuf,
    pub manifest: IndexManifest,
    pub records: Vec<IndexRecord>,
}

fn run_in_pool<R: Send>(threads: Option<usize>, f: impl FnOnce() -> R + Send) -> Result<R> {
    if let Some(n) = threads {
        ensure!(n >= 1, "--threads must be at least 1");
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .context("build rayon thread pool")?;
        Ok(pool.install(f))
    } else {
        Ok(f())
    }
}

fn load_counted_paths(
    paths: &[PathBuf],
    expected_k: usize,
) -> Result<FxHashMap<String, CountedInfo>> {
    let mut files = Vec::new();
    for p in paths {
        if p.is_file() {
            files.push(p.clone());
        } else if p.is_dir() {
            let canon_dir = canonical_allowed_dir(p, "--counted")?;
            if let Some(direct) = resolve_contained_file(
                &canon_dir,
                Path::new("counted.json"),
                "--counted",
                "counted",
            )? {
                files.push(direct);
            } else {
                let mut children = Vec::new();
                for entry in std::fs::read_dir(&canon_dir)
                    .with_context(|| format!("read counted directory {}", p.display()))?
                {
                    let entry = entry?;
                    let child_name = entry.file_name();
                    let child_path = canon_dir.join(&child_name);
                    let child_meta = std::fs::symlink_metadata(&child_path)
                        .context("inspect child entry under --counted")?;
                    if child_meta.file_type().is_symlink() {
                        let child_canon = std::fs::canonicalize(&child_path)
                            .context("resolve symlinked child entry under --counted")?;
                        ensure!(
                            child_canon.starts_with(&canon_dir),
                            "child entry escapes --counted directory"
                        );
                        if !child_canon.is_dir() {
                            continue;
                        }
                    } else if !child_meta.is_dir() {
                        continue;
                    }
                    let rel = Path::new(&child_name).join("counted.json");
                    if let Some(c) =
                        resolve_contained_file(&canon_dir, &rel, "--counted", "counted")?
                    {
                        children.push(c);
                    }
                }
                children.sort();
                files.extend(children);
            }
        } else {
            bail!("--counted path does not exist: {}", p.display());
        }
    }
    let mut map: FxHashMap<String, CountedInfo> = FxHashMap::default();
    for file in files {
        let bytes = std::fs::read(&file).with_context(|| format!("read {}", file.display()))?;
        let summary: CountSummary =
            serde_json::from_slice(&bytes).with_context(|| format!("parse {}", file.display()))?;
        ensure!(
            summary.k == expected_k,
            "{}: counted at k={}, index expects k_digest={expected_k}",
            file.display(),
            summary.k
        );
        let source = file.display().to_string();
        for g in summary.genomes {
            ensure_consistent_k31_sketch(
                &g.genome_id,
                Some(g.n_kmers),
                g.sketch.as_deref(),
                g.kset_digest.is_some(),
                &source,
            )?;
            let info = CountedInfo {
                fnv64_k31: g.kset_digest,
                n_kmers: g.n_kmers,
                contigs: g.stats.contigs,
                bp: g.stats.length,
                sketch_k31: g.sketch,
            };
            map.insert(g.genome_id, info);
        }
    }
    Ok(map)
}

struct CountedInfo {
    fnv64_k31: Option<String>,
    n_kmers: u64,
    contigs: u32,
    bp: u64,
    sketch_k31: Option<Vec<u64>>,
}

fn load_species_sketch(
    canon_dir: &Path,
    genome_id: &str,
    k_sketch: usize,
    sketch_size: usize,
    flag_name: &str,
) -> Result<Option<GenomeSketch>> {
    validate_safe_genome_id_filename(genome_id, flag_name)?;
    let rel = PathBuf::from(format!("{genome_id}.json"));
    let Some(path) = resolve_contained_file(canon_dir, &rel, flag_name, genome_id)? else {
        return Ok(None);
    };
    let bytes = std::fs::read(&path).with_context(|| format!("read {}", path.display()))?;
    let s: GenomeSketch =
        serde_json::from_slice(&bytes).with_context(|| format!("parse {}", path.display()))?;
    ensure!(
        s.k == k_sketch && s.sketch_size == sketch_size && s.genome_id == genome_id,
        "{}: sketch metadata (id={}, k={}, s={}) does not match expected ({genome_id}, k={k_sketch}, s={sketch_size})",
        path.display(),
        s.genome_id,
        s.k,
        s.sketch_size
    );
    Ok(Some(s))
}

fn read_id_allowlist(path: &Path) -> Result<BTreeSet<String>> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("read genome id list {}", path.display()))?;
    Ok(text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(String::from)
        .collect())
}

fn compute_index_receipt(
    schema: &str,
    source_label: &str,
    k_digest: usize,
    k_sketch: usize,
    sketch_size: usize,
    records_sha256: &str,
) -> String {
    let payload = format!(
        "{schema}\n{source_label}\n{k_digest}\n{k_sketch}\n{sketch_size}\n{records_sha256}\n"
    );
    sha256(payload.as_bytes())
}

struct SerializedIndexItem {
    line: Vec<u8>,
    species_slug: Option<String>,
    has_assembly_accession: bool,
    has_biosample_accession: bool,
    has_sra_accession: bool,
    has_bioproject: bool,
    has_pmid: bool,
    has_strain: bool,
    has_subject_id: bool,
    accession_gap: bool,
    has_fnv64_k31: bool,
    has_sha256_k31: bool,
    has_assembly_sha256: bool,
    has_sketch_k21: bool,
    has_sketch_k31: bool,
    malformed: MalformedAccessionCounts,
}

/// Builds a compact versioned reference index (`grm-dedup-index-v1`) on disk
/// without modifying any input metadata file (`genomes.jsonl` stays untouched).
/// Fingerprints and serializes records in bounded deterministic batches so peak
/// memory does not grow with the full output JSONL size.
pub fn build_index(cfg: &IndexConfig) -> Result<IndexManifest> {
    ensure!(
        (MIN_K..=MAX_K).contains(&cfg.k_digest),
        "k_digest must be within {MIN_K}..={MAX_K}, got {}",
        cfg.k_digest
    );
    ensure!(
        (MIN_K..=MAX_K).contains(&cfg.k_sketch),
        "k_sketch must be within {MIN_K}..={MAX_K}, got {}",
        cfg.k_sketch
    );
    ensure!(
        !cfg.metadata.is_empty() || cfg.provenance.is_some(),
        "provide at least one --metadata JSONL or --provenance sidecar JSONL"
    );

    let canon_fasta_dir = cfg
        .fasta_dir
        .as_deref()
        .map(|d| canonical_allowed_dir(d, "--fasta-dir"))
        .transpose()?;
    let canon_sketches_dir = cfg
        .sketches_dir
        .as_deref()
        .map(|d| canonical_allowed_dir(d, "--sketches-dir"))
        .transpose()?;

    let allowlist = cfg
        .genome_ids
        .as_deref()
        .map(read_id_allowlist)
        .transpose()?;

    let mut rows_by_id: FxHashMap<String, MetadataRow> = FxHashMap::default();
    let mut input_files: Vec<&Path> = cfg.metadata.iter().map(PathBuf::as_path).collect();
    if let Some(prov) = cfg.provenance.as_deref() {
        input_files.push(prov);
    }
    for path in input_files {
        for row in read_metadata_jsonl(path)? {
            if let Some(ref allowed) = allowlist
                && !allowed.contains(&row.genome_id)
            {
                continue;
            }
            rows_by_id
                .entry(row.genome_id.clone())
                .and_modify(|existing| merge_metadata_row(existing, row.clone()))
                .or_insert(row);
        }
    }
    if let Some(allowed) = allowlist {
        for id in allowed {
            rows_by_id.entry(id.clone()).or_insert_with(|| MetadataRow {
                genome_id: id,
                ..Default::default()
            });
        }
    }

    let counted_map = load_counted_paths(&cfg.counted, cfg.k_digest)?;
    let mut rows: Vec<MetadataRow> = rows_by_id.into_values().collect();
    rows.sort_by(|a, b| compare_genome_ids(&a.genome_id, &b.genome_id));

    for row in &rows {
        let row_has_kset_digest = row.fnv64_k31.is_some() || row.sha256_k31.is_some();
        ensure_consistent_k31_sketch(
            &row.genome_id,
            row.n_kmers,
            row.sketch_k31.as_deref(),
            row_has_kset_digest,
            "merged metadata",
        )?;
        if let Some(c) = counted_map.get(&row.genome_id) {
            ensure_consistent_k31_sketch(
                &row.genome_id,
                row.n_kmers.or(Some(c.n_kmers)),
                row.sketch_k31.as_deref().or(c.sketch_k31.as_deref()),
                row_has_kset_digest || c.fnv64_k31.is_some(),
                "merged metadata and counted.json",
            )?;
        }
    }

    std::fs::create_dir_all(&cfg.out_dir)
        .with_context(|| format!("create index dir {}", cfg.out_dir.display()))?;
    let records_path = cfg.out_dir.join("records.jsonl");
    let records_tmp = records_path.with_extension(format!("part.{}", std::process::id()));
    let manifest_path = cfg.out_dir.join("manifest.json");

    let mut counts = IndexCounts {
        records: rows.len(),
        ..Default::default()
    };
    let mut per_species: BTreeMap<String, SpeciesIndexCounts> = BTreeMap::new();
    let mut records_bytes: u64 = 0;
    let mut sha_ctx = ring::digest::Context::new(&ring::digest::SHA256);

    let write_result: Result<()> = (|| {
        let out_file = File::create(&records_tmp)
            .with_context(|| format!("create {}", records_tmp.display()))?;
        let mut writer = BufWriter::with_capacity(1024 * 1024, out_file);
        let mut iter = rows.into_iter();
        run_in_pool(cfg.threads, || -> Result<()> {
            loop {
                let batch: Vec<MetadataRow> = iter.by_ref().take(INDEX_BATCH_SIZE).collect();
                if batch.is_empty() {
                    break;
                }
                let serialized_batch: Vec<SerializedIndexItem> = batch
                    .into_par_iter()
                    .map_init(
                        || (Vec::<u64>::new(), Vec::<u64>::new()),
                        |(values, scratch), mut row| -> Result<SerializedIndexItem> {
                            let malformed = std::mem::take(&mut row.malformed);
                            let fasta = resolve_fasta_for(
                                &row.genome_id,
                                row.fasta_path.as_deref(),
                                canon_fasta_dir.as_deref(),
                                "--fasta-dir",
                            )?;
                            let fp: Option<FastaFingerprint> = match fasta {
                                Some(path) => Some(
                                    kset::fingerprint_fasta_into(
                                        &path,
                                        cfg.k_digest,
                                        cfg.k_sketch,
                                        cfg.sketch_size,
                                        values,
                                        scratch,
                                    )
                                    .with_context(|| format!("fingerprint {}", path.display()))?,
                                ),
                                None => None,
                            };
                            if let Some(fp) = fp {
                                if let Some(c) = counted_map.get(&row.genome_id)
                                    && let Some(ref counted_digest) = c.fnv64_k31
                                {
                                    ensure!(
                                        counted_digest == &fp.fnv64_k31,
                                        "{}: FASTA fnv64_k31 ({}) disagrees with counted.json kset_digest ({counted_digest})",
                                        row.genome_id,
                                        fp.fnv64_k31
                                    );
                                }
                                row.fnv64_k31 = Some(fp.fnv64_k31);
                                row.sha256_k31 = Some(fp.sha256_k31);
                                row.assembly_sha256 = Some(fp.assembly_sha256);
                                row.n_kmers = Some(fp.n_kmers);
                                row.contigs = Some(fp.contigs);
                                row.bp = Some(fp.bp);
                                row.sketch_k21 = Some(fp.sketch_k21);
                                row.sketch_k31 = fp.sketch_k31;
                            } else {
                                if let Some(c) = counted_map.get(&row.genome_id) {
                                    if row.fnv64_k31.is_none() {
                                        row.fnv64_k31.clone_from(&c.fnv64_k31);
                                    }
                                    if row.n_kmers.is_none() {
                                        row.n_kmers = Some(c.n_kmers);
                                    }
                                    if row.contigs.is_none() {
                                        row.contigs = Some(c.contigs);
                                    }
                                    if row.bp.is_none() {
                                        row.bp = Some(c.bp);
                                    }
                                    if row.sketch_k31.is_none() {
                                        row.sketch_k31.clone_from(&c.sketch_k31);
                                    }
                                }
                                if row.sketch_k21.is_none()
                                    && let Some(dir) = canon_sketches_dir.as_deref()
                                    && let Some(sk) = load_species_sketch(
                                        dir,
                                        &row.genome_id,
                                        cfg.k_sketch,
                                        cfg.sketch_size,
                                        "--sketches-dir",
                                    )?
                                {
                                    if row.bp.is_none() {
                                        row.bp = Some(sk.length);
                                    }
                                    row.sketch_k21 = Some(sk.sketch);
                                }
                            }
                            let rec = IndexRecord {
                                genome_id: row.genome_id,
                                species: row.species,
                                species_slug: row.species_slug,
                                assembly_accessions: row.assembly_accessions,
                                biosample_accessions: row.biosample_accessions,
                                sra_accessions: row.sra_accessions,
                                bioproject_accessions: row.bioproject_accessions,
                                pmids: row.pmids,
                                strain: row.strain,
                                subject_id: row.subject_id,
                                fnv64_k31: row.fnv64_k31,
                                sha256_k31: row.sha256_k31,
                                assembly_sha256: row.assembly_sha256,
                                n_kmers: row.n_kmers,
                                contigs: row.contigs,
                                bp: row.bp,
                                sketch_k21: row.sketch_k21,
                                sketch_k31: row.sketch_k31,
                            };
                            ensure_consistent_k31_sketch(
                                &rec.genome_id,
                                rec.n_kmers,
                                rec.sketch_k31.as_deref(),
                                rec.fnv64_k31.is_some() || rec.sha256_k31.is_some(),
                                "index record",
                            )?;
                            let mut line = serde_json::to_vec(&rec)?;
                            line.push(b'\n');
                            Ok(SerializedIndexItem {
                                line,
                                species_slug: rec.species_slug.clone(),
                                has_assembly_accession: !rec.assembly_accessions.is_empty(),
                                has_biosample_accession: !rec.biosample_accessions.is_empty(),
                                has_sra_accession: !rec.sra_accessions.is_empty(),
                                has_bioproject: !rec.bioproject_accessions.is_empty(),
                                has_pmid: !rec.pmids.is_empty(),
                                has_strain: rec.strain.is_some(),
                                has_subject_id: rec.subject_id.is_some(),
                                accession_gap: rec.missing_accessions(),
                                has_fnv64_k31: rec.fnv64_k31.is_some(),
                                has_sha256_k31: rec.sha256_k31.is_some(),
                                has_assembly_sha256: rec.assembly_sha256.is_some(),
                                has_sketch_k21: rec.sketch_k21.as_ref().is_some_and(|s| !s.is_empty()),
                                has_sketch_k31: rec.sketch_k31.as_ref().is_some_and(|s| !s.is_empty()),
                                malformed,
                            })
                        },
                    )
                    .collect::<Result<Vec<_>>>()?;

                for item in serialized_batch {
                    counts.with_assembly_accession += usize::from(item.has_assembly_accession);
                    counts.with_biosample_accession += usize::from(item.has_biosample_accession);
                    counts.with_sra_accession += usize::from(item.has_sra_accession);
                    counts.with_bioproject += usize::from(item.has_bioproject);
                    counts.with_pmid += usize::from(item.has_pmid);
                    counts.with_strain += usize::from(item.has_strain);
                    counts.with_subject_id += usize::from(item.has_subject_id);
                    counts.accession_gap += usize::from(item.accession_gap);
                    counts.with_fnv64_k31 += usize::from(item.has_fnv64_k31);
                    counts.with_sha256_k31 += usize::from(item.has_sha256_k31);
                    counts.with_assembly_sha256 += usize::from(item.has_assembly_sha256);
                    counts.with_sketch_k21 += usize::from(item.has_sketch_k21);
                    counts.with_sketch_k31 += usize::from(item.has_sketch_k31);
                    counts.malformed_accessions.add_assign(&item.malformed);

                    let sp_key = item.species_slug.unwrap_or_else(|| "unknown".to_string());
                    let sp = per_species.entry(sp_key).or_default();
                    sp.records += 1;
                    sp.accession_gap += usize::from(item.accession_gap);
                    sp.with_sketch_k21 += usize::from(item.has_sketch_k21);
                    sp.with_kset_digest += usize::from(item.has_sha256_k31 || item.has_fnv64_k31);

                    sha_ctx.update(&item.line);
                    records_bytes += item.line.len() as u64;
                    writer
                        .write_all(&item.line)
                        .with_context(|| format!("write {}", records_tmp.display()))?;
                }
            }
            Ok(())
        })??;
        writer
            .flush()
            .with_context(|| format!("flush {}", records_tmp.display()))?;
        Ok(())
    })();

    if let Err(err) = write_result {
        let _ = std::fs::remove_file(&records_tmp);
        return Err(err);
    }

    let records_sha256 = hex_bytes(sha_ctx.finish().as_ref());
    let index_sha256 = compute_index_receipt(
        INDEX_SCHEMA,
        &cfg.source_label,
        cfg.k_digest,
        cfg.k_sketch,
        cfg.sketch_size,
        &records_sha256,
    );
    let manifest = IndexManifest {
        schema: INDEX_SCHEMA.to_string(),
        source_label: cfg.source_label.clone(),
        sealed_set_status: SEALED_SET_STATUS.to_string(),
        k_digest: cfg.k_digest,
        k_sketch: cfg.k_sketch,
        sketch_size: cfg.sketch_size,
        records_file: "records.jsonl".to_string(),
        records_bytes,
        records_sha256,
        index_sha256,
        counts,
        per_species,
    };

    std::fs::rename(&records_tmp, &records_path).with_context(|| {
        format!(
            "rename {} to {}",
            records_tmp.display(),
            records_path.display()
        )
    })?;
    write_atomic(&manifest_path, &serde_json::to_vec_pretty(&manifest)?)?;
    Ok(manifest)
}

/// Loads a versioned reference index from its directory or `manifest.json`,
/// verifying path containment, schema, byte count, and SHA-256 receipts while
/// reading `records.jsonl` line-by-line.
pub fn load_index(path: &Path) -> Result<LoadedIndex> {
    let (dir, manifest_rel) = if path.is_dir() {
        (path.to_path_buf(), PathBuf::from("manifest.json"))
    } else {
        let dir = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."))
            .to_path_buf();
        let file_name = path
            .file_name()
            .context("reference manifest path has no file name")?;
        (dir, PathBuf::from(file_name))
    };
    let canon_dir = canonical_allowed_dir(&dir, "--reference")?;
    let manifest_path =
        resolve_contained_file(&canon_dir, &manifest_rel, "--reference", "manifest")?
            .context("missing index manifest under --reference")?;
    let manifest_bytes = std::fs::read(&manifest_path)
        .with_context(|| format!("read index manifest {}", manifest_path.display()))?;
    let manifest: IndexManifest = serde_json::from_slice(&manifest_bytes)
        .with_context(|| format!("parse index manifest {}", manifest_path.display()))?;
    ensure!(
        manifest.schema == INDEX_SCHEMA,
        "{}: unsupported index schema {:?}, expected {INDEX_SCHEMA:?}",
        manifest_path.display(),
        manifest.schema
    );
    let records_path = resolve_contained_file(
        &canon_dir,
        Path::new(&manifest.records_file),
        "--reference",
        "manifest.records_file",
    )?
    .with_context(|| {
        format!(
            "{}: missing records file {}",
            manifest_path.display(),
            manifest.records_file
        )
    })?;

    let mut reader = BufReader::with_capacity(
        1024 * 1024,
        File::open(&records_path)
            .with_context(|| format!("open index records {}", records_path.display()))?,
    );
    let mut sha_ctx = ring::digest::Context::new(&ring::digest::SHA256);
    let mut bytes_read: u64 = 0;
    let mut records = Vec::with_capacity(manifest.counts.records);
    let mut line_buf = Vec::new();
    let mut line_no = 0usize;
    loop {
        line_buf.clear();
        let n = reader
            .read_until(b'\n', &mut line_buf)
            .with_context(|| format!("read index records {}", records_path.display()))?;
        if n == 0 {
            break;
        }
        line_no += 1;
        bytes_read += n as u64;
        sha_ctx.update(&line_buf);
        let line_str = std::str::from_utf8(&line_buf)
            .with_context(|| format!("{}:{line_no} is not UTF-8", records_path.display()))?;
        let trimmed = line_str.trim();
        if trimmed.is_empty() {
            continue;
        }
        let rec = serde_json::from_str::<IndexRecord>(trimmed)
            .with_context(|| format!("{}:{line_no}", records_path.display()))?;
        ensure_consistent_k31_sketch(
            &rec.genome_id,
            rec.n_kmers,
            rec.sketch_k31.as_deref(),
            rec.fnv64_k31.is_some() || rec.sha256_k31.is_some(),
            &format!("{}:{line_no}", records_path.display()),
        )?;
        records.push(rec);
    }
    let actual_sha = hex_bytes(sha_ctx.finish().as_ref());
    ensure!(
        bytes_read == manifest.records_bytes && actual_sha == manifest.records_sha256,
        "{}: records file SHA-256 or size does not match {}",
        records_path.display(),
        manifest_path.display()
    );
    let expected_receipt = compute_index_receipt(
        &manifest.schema,
        &manifest.source_label,
        manifest.k_digest,
        manifest.k_sketch,
        manifest.sketch_size,
        &manifest.records_sha256,
    );
    ensure!(
        manifest.index_sha256 == expected_receipt,
        "{}: index_sha256 receipt mismatch",
        manifest_path.display()
    );
    ensure!(
        records.len() == manifest.counts.records,
        "{}: manifest lists {} records, file holds {}",
        records_path.display(),
        manifest.counts.records,
        records.len()
    );
    Ok(LoadedIndex {
        path: dir,
        manifest,
        records,
    })
}

// ---------------------------------------------------------------- screening (`grm dedup screen`)

/// Configuration for [`screen`].
#[derive(Clone, Debug)]
pub struct ScreenConfig {
    pub references: Vec<PathBuf>,
    pub query: PathBuf,
    pub query_fasta_dir: Option<PathBuf>,
    pub query_sketches_dir: Option<PathBuf>,
    pub synonym_maps: Vec<PathBuf>,
    pub thresholds: Option<PathBuf>,
    pub fallback_near_dup: f64,
    pub fallback_close_relative: f64,
    pub k_digest: usize,
    pub k_sketch: usize,
    pub sketch_size: usize,
    pub index_hashes: usize,
    /// Opt-in Stage-2 exact k-mer tie-break FASTA directory for reference
    /// genomes when a pair lands inside the ambiguous Wilson error band
    /// (Wave 8E ultra-clonal M. tuberculosis tie-breaker). Off (`None`) by default.
    pub stage2_exact_ref_fasta_dir: Option<PathBuf>,
    /// Exact k-mer length for Stage-2 tie-break (`21` or `31`; default `21`).
    pub stage2_exact_k: usize,
    pub threads: Option<usize>,
    pub out_dir: PathBuf,
}

impl Default for ScreenConfig {
    fn default() -> Self {
        ScreenConfig {
            references: Vec::new(),
            query: PathBuf::new(),
            query_fasta_dir: None,
            query_sketches_dir: None,
            synonym_maps: Vec::new(),
            thresholds: None,
            fallback_near_dup: DEFAULT_NEAR_DUP_THRESHOLD,
            fallback_close_relative: DEFAULT_CLOSE_RELATIVE_THRESHOLD,
            k_digest: DEFAULT_K_DIGEST,
            k_sketch: DEFAULT_K_SKETCH,
            sketch_size: DEFAULT_SKETCH_SIZE,
            index_hashes: DEFAULT_INDEX_HASHES,
            stage2_exact_ref_fasta_dir: None,
            stage2_exact_k: DEFAULT_K_SKETCH,
            threads: None,
            out_dir: PathBuf::new(),
        }
    }
}

/// Exact Stage-2 classification for a query-reference pair that fell inside
/// the ambiguous Stage-1 MinHash Wilson error band.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Stage2Outcome {
    NearDup,
    CloseRelative,
    Clean,
}

/// Full exact canonical k-mer Jaccard and Mash distance summary computed by
/// Stage-2 tie-breaking on an ambiguous Wilson-band pair.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExactKmerTieBreak {
    pub k: usize,
    pub shared_kmers: u64,
    pub union_kmers: u64,
    pub jaccard: f64,
    pub exact_mash_distance: f64,
    pub outcome: Stage2Outcome,
}

/// Extract sorted, deduplicated canonical k-mer hashes for exact Stage-2
/// Jaccard comparison (`k = 21` or `k = 31`).
pub fn exact_canonical_kmers(path: &Path, k: usize) -> Result<Vec<u64>> {
    ensure!(
        k == 21 || k == 31,
        "Stage-2 exact k-mer tie-break supports k=21 or k=31, got k={k}"
    );
    let space = crate::dna::KmerSpace::new(k);
    let (kmers, _) = kset::count_file(path, &space, 1)?;
    ensure!(
        !kmers.is_empty(),
        "Stage-2 FASTA {} yielded 0 canonical {k}-mers",
        path.display()
    );
    Ok(kmers)
}

/// Exact two-pointer sorted set intersection / union Jaccard and exact Mash
/// distance between two canonical k-mer sets (zero MinHash sampling error).
pub fn exact_kmer_jaccard_and_distance(a: &[u64], b: &[u64], k: usize) -> (u64, u64, f64, f64) {
    let (mut i, mut j) = (0usize, 0usize);
    let mut shared = 0u64;
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            Ordering::Equal => {
                shared += 1;
                i += 1;
                j += 1;
            }
            Ordering::Less => i += 1,
            Ordering::Greater => j += 1,
        }
    }
    let union = (a.len() as u64) + (b.len() as u64) - shared;
    let jaccard = if union == 0 {
        0.0
    } else {
        shared as f64 / union as f64
    };
    let dist = cluster::mash_distance(jaccard, k);
    (shared, union, jaccard, dist)
}

/// Resolve a Stage-1 Wilson-band pair using exact full-genome `k=21` or `k=31`
/// k-mer Jaccard distance against `thresholds` (zero sampling variance).
pub fn resolve_wilson_band_exact(
    query_fasta: &Path,
    ref_fasta: &Path,
    k: usize,
    thresholds: &ResolvedThresholds,
) -> Result<ExactKmerTieBreak> {
    let qa = exact_canonical_kmers(query_fasta, k)?;
    let rb = exact_canonical_kmers(ref_fasta, k)?;
    let (shared_kmers, union_kmers, jaccard, exact_mash_distance) =
        exact_kmer_jaccard_and_distance(&qa, &rb, k);
    let outcome = if exact_mash_distance <= thresholds.near_dup_threshold {
        Stage2Outcome::NearDup
    } else if exact_mash_distance <= thresholds.close_relative_threshold {
        Stage2Outcome::CloseRelative
    } else {
        Stage2Outcome::Clean
    };
    Ok(ExactKmerTieBreak {
        k,
        shared_kmers,
        union_kmers,
        jaccard,
        exact_mash_distance,
        outcome,
    })
}

/// Primary disposition assigned to each query genome in the sequential funnel.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Disposition {
    #[serde(rename = "certified_clean")]
    CertifiedClean,
    #[serde(rename = "excluded_C4_ref_metadata")]
    ExcludedRefMetadata,
    #[serde(rename = "excluded_EXACT_ASSEMBLY")]
    ExcludedExactAssembly,
    #[serde(rename = "excluded_EXACT_KSET")]
    ExcludedExactKset,
    #[serde(rename = "excluded_D3_mash_near_dup")]
    ExcludedMashNearDup,
    #[serde(rename = "excluded_D4_within_batch_dup")]
    ExcludedWithinBatchDup,
    #[serde(rename = "excluded_UNRESOLVED_OVERLAP")]
    ExcludedUnresolvedOverlap,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RefKeyHit {
    pub ref_id: String,
    pub source_label: String,
    pub matched_key: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub canonical_key: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RefDistanceHit {
    pub ref_id: String,
    pub source_label: String,
    pub mash_distance: f64,
    pub distance_lo: f64,
    pub distance_hi: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cutoff_band: Option<String>,
    pub ref_missing_accessions: bool,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

/// Exact total reference hit counts per layer before top-K truncation
/// (`MAX_HITS_PER_LAYER`).
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct RefLayerHitCounts {
    #[serde(default, skip_serializing_if = "is_zero")]
    pub d1_assembly: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub d2_biosample_sra: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub strain_same_species: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub exact_assembly: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub exact_kset: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub near_dup: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub close_relative: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub cutoff_band: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub shared_bioproject: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub shared_pmid: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub shared_subject: usize,
}

impl RefLayerHitCounts {
    fn is_all_zero(&self) -> bool {
        self.d1_assembly == 0
            && self.d2_biosample_sra == 0
            && self.strain_same_species == 0
            && self.exact_assembly == 0
            && self.exact_kset == 0
            && self.near_dup == 0
            && self.close_relative == 0
            && self.cutoff_band == 0
            && self.shared_bioproject == 0
            && self.shared_pmid == 0
            && self.shared_subject == 0
    }
}

/// Separate reference-matching evidence layers for one query genome.
///
/// Each layer keeps at most [`MAX_HITS_PER_LAYER`] deterministic top hits; exact
/// pre-truncation hit counts across every layer are stored in `total_hits`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct RefMatchLayers {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub d1_assembly: Vec<RefKeyHit>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub d2_biosample_sra: Vec<RefKeyHit>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub strain_same_species: Vec<RefKeyHit>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub exact_assembly: Vec<RefKeyHit>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub exact_kset: Vec<RefKeyHit>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub near_dup: Vec<RefDistanceHit>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub close_relative: Vec<RefDistanceHit>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cutoff_band: Vec<RefDistanceHit>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shared_bioproject: Vec<RefKeyHit>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shared_pmid: Vec<RefKeyHit>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shared_subject: Vec<RefKeyHit>,
    #[serde(default, skip_serializing_if = "RefLayerHitCounts::is_all_zero")]
    pub total_hits: RefLayerHitCounts,
}

/// One row of `<out>/decisions.jsonl`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct QueryDecision {
    pub genome_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub species: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub species_slug: Option<String>,
    pub disposition: Disposition,
    pub certified_clean: bool,
    pub matched_layers: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub study_tags: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub review_tags: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub unresolved_reasons: Vec<String>,
    pub ref_matches: RefMatchLayers,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nearest_ref_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nearest_ref_distance: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub within_batch_component_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub within_batch_representative_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subject_id: Option<String>,
    pub split_group_id: String,
    pub thresholds_used: ResolvedThresholds,
}

/// Exact funnel accounting.
///
/// The sequential exclusion stages satisfy:
/// `C4_ref_metadata + EXACT_ASSEMBLY + EXACT_KSET + D3_mash_near_dup +
/// D4_within_batch_dup + UNRESOLVED_OVERLAP + certified_clean == total_queries`.
///
/// `D1_ref_assembly` and `D2_ref_biosample_sra` report metadata match counts
/// across queries; `CLOSE_RELATIVE`, `SHARED_BIOPROJECT`, `SHARED_PMID`, and
/// `ACCESSION_GAP` are non-exclusive review and study tag counts.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[allow(non_snake_case)]
pub struct FunnelCounts {
    pub total_queries: usize,
    pub C4_ref_metadata: usize,
    pub D1_ref_assembly: usize,
    pub D2_ref_biosample_sra: usize,
    pub EXACT_ASSEMBLY: usize,
    pub EXACT_KSET: usize,
    pub D3_mash_near_dup: usize,
    pub CLOSE_RELATIVE: usize,
    pub D4_within_batch_dup: usize,
    pub UNRESOLVED_OVERLAP: usize,
    pub SHARED_BIOPROJECT: usize,
    pub SHARED_PMID: usize,
    pub ACCESSION_GAP: usize,
    pub certified_clean: usize,
}

/// Non-exclusive marginal hit counts for every independent identity and tag
/// layer across all queries (regardless of sequential stage order).
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[allow(non_snake_case)]
pub struct LayerCounts {
    pub D1_ref_assembly: usize,
    pub D2_ref_biosample_sra: usize,
    pub STRAIN_ref_same_species: usize,
    pub STRAIN_ref_only: usize,
    pub EXACT_ASSEMBLY: usize,
    pub EXACT_KSET: usize,
    pub D3_mash_near_dup: usize,
    pub CLOSE_RELATIVE: usize,
    #[serde(default)]
    pub CUTOFF_ERROR_BAND: usize,
    pub SHARED_BIOPROJECT: usize,
    pub SHARED_PMID: usize,
    pub SHARED_SUBJECT: usize,
}

/// Review and study tags counted strictly within `certified_clean`.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[allow(non_snake_case)]
pub struct CleanTagCounts {
    pub SHARED_BIOPROJECT: usize,
    pub SHARED_PMID: usize,
    pub CLOSE_RELATIVE: usize,
    pub ACCESSION_GAP: usize,
    pub with_subject_group: usize,
}

/// Coverage record for one check executed during `grm dedup screen`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CheckCoverage {
    pub check: String,
    pub queries_covered: usize,
    pub references_covered: usize,
}

/// Checks executed during screening and the record/query counts each covered.
/// Records executed check scope only and never states an overlap verdict.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ClaimScope {
    pub queries_screened: usize,
    pub reference_records_checked: usize,
    pub checks_run: Vec<CheckCoverage>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ReferenceSummary {
    pub path: String,
    pub source_label: String,
    pub index_sha256: String,
    pub record_count: usize,
    pub accession_gap_count: usize,
    pub accession_gap_share: f64,
    pub with_sketch_k21: usize,
    pub with_kset_digest: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SpeciesScreenSummary {
    pub funnel: FunnelCounts,
    pub layer_counts: LayerCounts,
    pub certified_clean_tags: CleanTagCounts,
    pub thresholds_used: ResolvedThresholds,
}

/// One within-batch duplicate connected component (`<out>/components.json`).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct BatchComponent {
    pub component_id: String,
    pub representative_id: String,
    pub members: Vec<String>,
    pub dropped: Vec<String>,
    pub edge_reasons: Vec<String>,
}

/// One longitudinal patient group (`<out>/subject_groups.json`).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SubjectGroup {
    pub subject_id: String,
    pub split_group_id: String,
    pub all_members: Vec<String>,
    pub certified_clean_members: Vec<String>,
}

/// Top-level screen summary written to `<out>/summary.json`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ScreenSummary {
    pub schema: String,
    pub claim_scope: ClaimScope,
    pub sealed_set_status: String,
    pub k_digest: usize,
    pub k_sketch: usize,
    pub sketch_size: usize,
    pub index_hashes: usize,
    pub sketch_error_band_z: f64,
    pub max_hits_per_layer: usize,
    pub references: Vec<ReferenceSummary>,
    pub thresholds: ThresholdPolicy,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub synonym_map_sha256: Option<String>,
    pub synonym_pairs_loaded: usize,
    #[serde(default)]
    pub synonym_rows_refused: usize,
    #[serde(default)]
    pub malformed_query_accessions: MalformedAccessionCounts,
    pub funnel: FunnelCounts,
    pub layer_counts: LayerCounts,
    pub certified_clean_tags: CleanTagCounts,
    pub within_batch_components: usize,
    pub subject_groups: usize,
    pub per_species: BTreeMap<String, SpeciesScreenSummary>,
}

/// Result returned by [`screen`]. Per-query decisions are written to
/// `<out>/decisions.jsonl` as each query finishes instead of being buffered in
/// RAM; call [`read_decisions`] to load them when needed.
pub struct ScreenResult {
    pub summary: ScreenSummary,
    pub decisions_path: PathBuf,
    pub components: Vec<BatchComponent>,
    pub subject_groups: Vec<SubjectGroup>,
}

/// Loads serialized [`QueryDecision`] records from a `decisions.jsonl` file.
pub fn read_decisions(path: &Path) -> Result<Vec<QueryDecision>> {
    let reader = BufReader::new(File::open(path).context("open decisions JSONL")?);
    let mut out = Vec::new();
    for line in reader.lines() {
        let line = line.context("read decisions JSONL")?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        out.push(serde_json::from_str::<QueryDecision>(trimmed).context("parse decision JSONL")?);
    }
    Ok(out)
}

struct RefEntry {
    source_label: String,
    rec: IndexRecord,
}

#[derive(Default)]
struct RefCoverageCounts {
    with_assembly: usize,
    with_biosample_sra: usize,
    with_species_strain: usize,
    with_assembly_sha256: usize,
    with_kset_digest: usize,
    with_sketch_k21: usize,
    with_study: usize,
    with_subject: usize,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
struct QueryRefMatch {
    layers: RefMatchLayers,
    has_near_dup_cutoff_band: bool,
    has_close_relative_cutoff_band: bool,
    has_close_relative_unaccessioned_ref: bool,
}

#[derive(Clone, Copy)]
struct DistCand {
    dist: f64,
    rank: usize,
    ri: usize,
    d_lo: f64,
    d_hi: f64,
    band: Option<&'static str>,
}

fn cmp_dist_cand(a: &DistCand, b: &DistCand) -> Ordering {
    a.dist.total_cmp(&b.dist).then_with(|| a.rank.cmp(&b.rank))
}

fn push_top_k_dist(top: &mut Vec<DistCand>, cand: DistCand, k: usize) {
    if k == 0 {
        return;
    }
    if top.len() == k && cmp_dist_cand(&cand, &top[k - 1]) != Ordering::Less {
        return;
    }
    let pos = top
        .binary_search_by(|existing| cmp_dist_cand(existing, &cand))
        .unwrap_or_else(|e| e);
    if pos < k {
        if top.len() == k {
            top.pop();
        }
        top.insert(pos, cand);
    }
}

struct KeyCand<'a> {
    rank: usize,
    ri: usize,
    matched_key: &'a str,
    canonical_key: Option<&'a str>,
}

fn cmp_key_cand(a: &KeyCand<'_>, b: &KeyCand<'_>) -> Ordering {
    a.rank
        .cmp(&b.rank)
        .then_with(|| a.matched_key.cmp(b.matched_key))
}

fn push_top_k_key<'a>(top: &mut Vec<KeyCand<'a>>, cand: KeyCand<'a>, k: usize) {
    if k == 0 {
        return;
    }
    if top.len() == k && cmp_key_cand(&cand, &top[k - 1]) != Ordering::Less {
        return;
    }
    let pos = top
        .binary_search_by(|existing| cmp_key_cand(existing, &cand))
        .unwrap_or_else(|e| e);
    if pos < k {
        if top.len() == k {
            top.pop();
        }
        top.insert(pos, cand);
    }
}

/// Compares two optional sorted bottom-k k31 sketches over only their shared
/// shorter prefix (`a.len().min(b.len())`) for both the reference exact-kset
/// check (`RefTables::match_query`) and the within-batch exact-kset check
/// (`build_within_batch_components`), so a 1,000-entry `counted.json` sketch
/// and a shorter FASTA sketch agree when they come from the same k-mer set.
///
/// `build_index`, `load_index`, and `screen` stop at load with an error on any
/// input record carrying an empty `sketch_k31` with `n_kmers > 0`, or with no
/// `n_kmers` beside a k-mer digest, while this helper keeps the empty-sketch
/// clause as a guard.
///
/// Returns `false` if either sketch is empty while its side counts more than
/// `0` k-mers, or if only one of the two present sketches is empty, so an
/// empty sketch never vacuously agrees over a zero-length prefix. Returns
/// `true` when one or both sketches are absent (`None`) and no present sketch
/// is empty with more than `0` k-mers, or when both sketches are empty with
/// `0` (or absent) k-mers.
fn k31_sketches_agree(
    a: Option<&[u64]>,
    a_kmers: Option<u64>,
    b: Option<&[u64]>,
    b_kmers: Option<u64>,
) -> bool {
    if (a.is_some_and(|s| s.is_empty()) && a_kmers.is_some_and(|n| n > 0))
        || (b.is_some_and(|s| s.is_empty()) && b_kmers.is_some_and(|n| n > 0))
    {
        return false;
    }
    let (Some(a), Some(b)) = (a, b) else {
        return true;
    };
    if a.is_empty() != b.is_empty() {
        return false;
    }
    let prefix_len = a.len().min(b.len());
    a[..prefix_len] == b[..prefix_len]
}

struct RefTables {
    entries: Vec<RefEntry>,
    entry_rank: Vec<usize>,
    by_assembly: FxHashMap<String, Vec<(usize, String)>>,
    by_sample_sra: FxHashMap<String, Vec<(usize, String)>>,
    by_species_strain: FxHashMap<(String, String), Vec<usize>>,
    by_assembly_sha256: FxHashMap<String, Vec<usize>>,
    by_kset_sha256: FxHashMap<String, Vec<usize>>,
    by_kset_fnv64: FxHashMap<String, Vec<usize>>,
    by_bioproject: FxHashMap<String, Vec<(usize, String)>>,
    by_pmid: FxHashMap<String, Vec<usize>>,
    by_subject: FxHashMap<String, Vec<usize>>,
    sketch_index: SketchIndex,
    k_sketch: usize,
    sketch_size: usize,
    any_has_sequence: bool,
    coverage: RefCoverageCounts,
}

impl RefTables {
    fn build(
        loaded: Vec<LoadedIndex>,
        synonyms: &SynonymMap,
        thresholds: &ThresholdPolicy,
        k_sketch: usize,
        sketch_size: usize,
        index_hashes: usize,
    ) -> Self {
        let mut entries = Vec::new();
        for idx in loaded {
            let label = idx.manifest.source_label;
            for rec in idx.records {
                entries.push(RefEntry {
                    source_label: label.clone(),
                    rec,
                });
            }
        }
        let mut order: Vec<usize> = (0..entries.len()).collect();
        order.sort_by(|&a, &b| {
            compare_genome_ids(&entries[a].rec.genome_id, &entries[b].rec.genome_id)
                .then_with(|| entries[a].source_label.cmp(&entries[b].source_label))
                .then_with(|| a.cmp(&b))
        });
        let mut entry_rank = vec![0usize; entries.len()];
        for (rank, idx) in order.into_iter().enumerate() {
            entry_rank[idx] = rank;
        }
        let mut by_assembly: FxHashMap<String, Vec<(usize, String)>> = FxHashMap::default();
        let mut by_sample_sra: FxHashMap<String, Vec<(usize, String)>> = FxHashMap::default();
        let mut by_species_strain: FxHashMap<(String, String), Vec<usize>> = FxHashMap::default();
        let mut by_assembly_sha256: FxHashMap<String, Vec<usize>> = FxHashMap::default();
        let mut by_kset_sha256: FxHashMap<String, Vec<usize>> = FxHashMap::default();
        let mut by_kset_fnv64: FxHashMap<String, Vec<usize>> = FxHashMap::default();
        let mut by_bioproject: FxHashMap<String, Vec<(usize, String)>> = FxHashMap::default();
        let mut by_pmid: FxHashMap<String, Vec<usize>> = FxHashMap::default();
        let mut by_subject: FxHashMap<String, Vec<usize>> = FxHashMap::default();
        let mut sketches = Vec::with_capacity(entries.len());
        let mut any_has_sequence = false;
        let mut coverage = RefCoverageCounts::default();

        for (i, entry) in entries.iter_mut().enumerate() {
            let rec = &mut entry.rec;
            let has_sk21 = rec.has_sequence_fingerprint();
            if has_sk21 {
                any_has_sequence = true;
                coverage.with_sketch_k21 += 1;
            }
            if !rec.assembly_accessions.is_empty() {
                coverage.with_assembly += 1;
            }
            if !rec.biosample_accessions.is_empty() || !rec.sra_accessions.is_empty() {
                coverage.with_biosample_sra += 1;
            }
            if rec.assembly_sha256.is_some() {
                coverage.with_assembly_sha256 += 1;
            }
            if rec.sha256_k31.is_some() || rec.fnv64_k31.is_some() {
                coverage.with_kset_digest += 1;
            }
            if !rec.bioproject_accessions.is_empty() || !rec.pmids.is_empty() {
                coverage.with_study += 1;
            }
            if rec.subject_id.is_some() {
                coverage.with_subject += 1;
            }

            for raw in &rec.assembly_accessions {
                let canon = synonyms.resolve_assembly(raw).to_string();
                by_assembly.entry(canon).or_default().push((i, raw.clone()));
            }
            for raw in rec
                .biosample_accessions
                .iter()
                .chain(rec.sra_accessions.iter())
            {
                let canon = synonyms.resolve_sample(raw).to_string();
                by_sample_sra
                    .entry(canon)
                    .or_default()
                    .push((i, raw.clone()));
            }
            if rec
                .species
                .as_deref()
                .is_some_and(is_valid_two_word_species)
                && let (Some(sp), Some(strain)) = (&rec.species_slug, &rec.strain)
            {
                coverage.with_species_strain += 1;
                by_species_strain
                    .entry((sp.clone(), strain.clone()))
                    .or_default()
                    .push(i);
            }
            if let Some(ref h) = rec.assembly_sha256 {
                by_assembly_sha256.entry(h.clone()).or_default().push(i);
            }
            if let Some(ref h) = rec.sha256_k31 {
                by_kset_sha256.entry(h.clone()).or_default().push(i);
            }
            if let Some(ref h) = rec.fnv64_k31 {
                by_kset_fnv64.entry(h.clone()).or_default().push(i);
            }
            for raw in &rec.bioproject_accessions {
                let canon = synonyms.resolve_study(raw).to_string();
                by_bioproject
                    .entry(canon)
                    .or_default()
                    .push((i, raw.clone()));
            }
            for pmid in &rec.pmids {
                by_pmid.entry(pmid.clone()).or_default().push(i);
            }
            if let Some(ref subj) = rec.subject_id {
                by_subject.entry(subj.clone()).or_default().push(i);
            }
            sketches.push(rec.sketch_k21.take().unwrap_or_default());
        }

        let ref_cutoffs = std::iter::once(&thresholds.default)
            .chain(thresholds.species.values())
            .map(|t| t.near_dup_threshold.max(t.close_relative_threshold));
        let sketch_index = build_sketch_index_for_cutoffs(
            sketches,
            k_sketch,
            sketch_size,
            index_hashes,
            ref_cutoffs,
        );
        RefTables {
            entries,
            entry_rank,
            by_assembly,
            by_sample_sra,
            by_species_strain,
            by_assembly_sha256,
            by_kset_sha256,
            by_kset_fnv64,
            by_bioproject,
            by_pmid,
            by_subject,
            sketch_index,
            k_sketch,
            sketch_size,
            any_has_sequence,
            coverage,
        }
    }

    fn materialize_key_hits(&self, cands: Vec<KeyCand<'_>>) -> Vec<RefKeyHit> {
        cands
            .into_iter()
            .map(|c| RefKeyHit {
                ref_id: self.entries[c.ri].rec.genome_id.clone(),
                source_label: self.entries[c.ri].source_label.clone(),
                matched_key: c.matched_key.to_string(),
                canonical_key: c.canonical_key.map(str::to_string),
            })
            .collect()
    }

    fn materialize_dist_hits(&self, cands: Vec<DistCand>) -> Vec<RefDistanceHit> {
        cands
            .into_iter()
            .map(|c| {
                let entry = &self.entries[c.ri];
                RefDistanceHit {
                    ref_id: entry.rec.genome_id.clone(),
                    source_label: entry.source_label.clone(),
                    mash_distance: c.dist,
                    distance_lo: c.d_lo,
                    distance_hi: c.d_hi,
                    cutoff_band: c.band.map(str::to_string),
                    ref_missing_accessions: entry.rec.missing_accessions(),
                }
            })
            .collect()
    }

    #[allow(clippy::too_many_arguments)]
    fn match_query(
        &self,
        q: &IndexRecord,
        synonyms: &SynonymMap,
        thresholds: &ResolvedThresholds,
        scratch: &mut QueryScratch,
        query_fasta: Option<&Path>,
        stage2_ref_fasta_dir: Option<&Path>,
        stage2_k: usize,
    ) -> QueryRefMatch {
        let cap = MAX_HITS_PER_LAYER;
        let mut out = RefMatchLayers::default();
        let mut has_near_dup_cutoff_band = false;
        let mut has_close_relative_cutoff_band = false;
        let mut has_close_relative_unaccessioned_ref = false;

        // D1: assembly accession matches
        let mut top_d1: Vec<KeyCand<'_>> = Vec::new();
        let mut seen_d1: FxHashSet<(usize, &str)> = FxHashSet::default();
        for raw in &q.assembly_accessions {
            let canon = synonyms.resolve_assembly(raw);
            if let Some(list) = self.by_assembly.get(canon) {
                for (ri, _) in list {
                    if seen_d1.insert((*ri, canon)) {
                        out.total_hits.d1_assembly += 1;
                        push_top_k_key(
                            &mut top_d1,
                            KeyCand {
                                rank: self.entry_rank[*ri],
                                ri: *ri,
                                matched_key: raw.as_str(),
                                canonical_key: (canon != raw.as_str()).then_some(canon),
                            },
                            cap,
                        );
                    }
                }
            }
        }
        out.d1_assembly = self.materialize_key_hits(top_d1);

        // D2: BioSample / SRA / INSDC alias matches
        let mut top_d2: Vec<KeyCand<'_>> = Vec::new();
        let mut seen_d2: FxHashSet<(usize, &str)> = FxHashSet::default();
        for raw in q.biosample_accessions.iter().chain(q.sra_accessions.iter()) {
            let canon = synonyms.resolve_sample(raw);
            if let Some(list) = self.by_sample_sra.get(canon) {
                for (ri, _) in list {
                    if seen_d2.insert((*ri, canon)) {
                        out.total_hits.d2_biosample_sra += 1;
                        push_top_k_key(
                            &mut top_d2,
                            KeyCand {
                                rank: self.entry_rank[*ri],
                                ri: *ri,
                                matched_key: raw.as_str(),
                                canonical_key: (canon != raw.as_str()).then_some(canon),
                            },
                            cap,
                        );
                    }
                }
            }
        }
        out.d2_biosample_sra = self.materialize_key_hits(top_d2);

        // STRAIN: same valid two-word species + normalized strain (routed to
        // UNRESOLVED_OVERLAP when no accession or sequence identity holds).
        let mut top_strain: Vec<KeyCand<'_>> = Vec::new();
        if q.species.as_deref().is_some_and(is_valid_two_word_species)
            && let (Some(sp), Some(strain)) = (&q.species_slug, &q.strain)
            && let Some(list) = self.by_species_strain.get(&(sp.clone(), strain.clone()))
        {
            for &ri in list {
                out.total_hits.strain_same_species += 1;
                push_top_k_key(
                    &mut top_strain,
                    KeyCand {
                        rank: self.entry_rank[ri],
                        ri,
                        matched_key: strain.as_str(),
                        canonical_key: None,
                    },
                    cap,
                );
            }
        }
        out.strain_same_species = self.materialize_key_hits(top_strain);

        // EXACT_ASSEMBLY: normalized assembly content SHA-256
        let mut top_exact_asm: Vec<KeyCand<'_>> = Vec::new();
        if let Some(ref h) = q.assembly_sha256
            && let Some(list) = self.by_assembly_sha256.get(h)
        {
            for &ri in list {
                out.total_hits.exact_assembly += 1;
                push_top_k_key(
                    &mut top_exact_asm,
                    KeyCand {
                        rank: self.entry_rank[ri],
                        ri,
                        matched_key: h.as_str(),
                        canonical_key: Some("assembly_sha256"),
                    },
                    cap,
                );
            }
        }
        out.exact_assembly = self.materialize_key_hits(top_exact_asm);

        // EXACT_KSET: prefer sha256_k31 when both carry it; fall back to
        // fnv64_k31 (+ n_kmers check when available) when one side came from
        // counted.json without SHA-256.
        let mut top_exact_kset: Vec<KeyCand<'_>> = Vec::new();
        let mut seen_kset: FxHashSet<usize> = FxHashSet::default();
        if let Some(ref sha) = q.sha256_k31
            && let Some(list) = self.by_kset_sha256.get(sha)
        {
            for &ri in list {
                if seen_kset.insert(ri) {
                    out.total_hits.exact_kset += 1;
                    push_top_k_key(
                        &mut top_exact_kset,
                        KeyCand {
                            rank: self.entry_rank[ri],
                            ri,
                            matched_key: sha.as_str(),
                            canonical_key: Some("sha256_k31"),
                        },
                        cap,
                    );
                }
            }
        }
        if let Some(ref fnv) = q.fnv64_k31
            && let Some(list) = self.by_kset_fnv64.get(fnv)
        {
            for &ri in list {
                if seen_kset.contains(&ri) {
                    continue;
                }
                let ref_rec = &self.entries[ri].rec;
                // If both carry sha256_k31 and they disagreed, treat as an FNV
                // collision and do NOT call EXACT_KSET.
                if let (Some(qa), Some(ra)) = (&q.sha256_k31, &ref_rec.sha256_k31)
                    && qa != ra
                {
                    continue;
                }
                if let (Some(qn), Some(rn)) = (q.n_kmers, ref_rec.n_kmers)
                    && qn != rn
                {
                    continue;
                }
                if !k31_sketches_agree(
                    q.sketch_k31.as_deref(),
                    q.n_kmers,
                    ref_rec.sketch_k31.as_deref(),
                    ref_rec.n_kmers,
                ) {
                    continue;
                }
                if seen_kset.insert(ri) {
                    out.total_hits.exact_kset += 1;
                    push_top_k_key(
                        &mut top_exact_kset,
                        KeyCand {
                            rank: self.entry_rank[ri],
                            ri,
                            matched_key: fnv.as_str(),
                            canonical_key: Some("fnv64_k31"),
                        },
                        cap,
                    );
                }
            }
        }
        out.exact_kset = self.materialize_key_hits(top_exact_kset);

        // Genomic Mash distance: NEAR_DUP vs CLOSE_RELATIVE with Wilson score
        // sketch error band around both cut-offs. Expand search radius to cover
        // the outer edge of the close_relative cut-off band so no boundary pair
        // is pruned before evaluation, keeping only the bounded top-K nearest
        // hits per layer while recording exact total hit counts and gate flags.
        if let Some(ref sketch) = q.sketch_k21
            && !sketch.is_empty()
        {
            let t_max = thresholds
                .near_dup_threshold
                .max(thresholds.close_relative_threshold);
            let max_search =
                search_max_distance(t_max, self.k_sketch, self.sketch_size, SKETCH_ERROR_BAND_Z);
            let mut top_near: Vec<DistCand> = Vec::new();
            let mut top_close: Vec<DistCand> = Vec::new();
            let mut top_band: Vec<DistCand> = Vec::new();
            let mut stage2_query_kmers: Option<Option<Vec<u64>>> = None;
            let stage2_active = query_fasta.is_some() && stage2_ref_fasta_dir.is_some();
            self.sketch_index.for_each_hit_with_scratch(
                sketch,
                max_search,
                scratch,
                |ri, dist, shared, seen| {
                    let (_, d_lo, d_hi) = mash_distance_band(
                        shared,
                        seen,
                        self.k_sketch,
                        SKETCH_ERROR_BAND_Z,
                        seen == self.sketch_size,
                    );
                    let rank = self.entry_rank[ri];
                    let in_near_band = !((dist == 0.0 && dist <= thresholds.near_dup_threshold)
                        || d_hi <= thresholds.near_dup_threshold)
                        && d_lo <= thresholds.near_dup_threshold;
                    let in_close_band = !in_near_band
                        && d_lo > thresholds.near_dup_threshold
                        && d_hi > thresholds.close_relative_threshold
                        && d_lo <= thresholds.close_relative_threshold;

                    if (in_near_band || in_close_band) && stage2_active {
                        let q_kmers = stage2_query_kmers.get_or_insert_with(|| {
                            query_fasta.and_then(|qp| exact_canonical_kmers(qp, stage2_k).ok())
                        });
                        let ref_id = &self.entries[ri].rec.genome_id;
                        let ref_fasta = resolve_fasta_for(
                            ref_id,
                            None,
                            stage2_ref_fasta_dir,
                            "--stage2-exact-ref-fasta-dir",
                        )
                        .ok()
                        .flatten();
                        if let (Some(qa), Some(rf)) = (q_kmers.as_deref(), ref_fasta.as_deref())
                            && let Ok(rb) = exact_canonical_kmers(rf, stage2_k)
                        {
                            let (_, _, _, d_exact) =
                                exact_kmer_jaccard_and_distance(qa, &rb, stage2_k);
                            if d_exact <= thresholds.near_dup_threshold {
                                out.total_hits.near_dup += 1;
                                push_top_k_dist(
                                    &mut top_near,
                                    DistCand {
                                        dist: d_exact,
                                        rank,
                                        ri,
                                        d_lo: d_exact,
                                        d_hi: d_exact,
                                        band: None,
                                    },
                                    cap,
                                );
                            } else if d_exact <= thresholds.close_relative_threshold {
                                out.total_hits.close_relative += 1;
                                if self.entries[ri].rec.missing_accessions() {
                                    has_close_relative_unaccessioned_ref = true;
                                }
                                push_top_k_dist(
                                    &mut top_close,
                                    DistCand {
                                        dist: d_exact,
                                        rank,
                                        ri,
                                        d_lo: d_exact,
                                        d_hi: d_exact,
                                        band: None,
                                    },
                                    cap,
                                );
                            }
                            return;
                        }
                        // Missing or unreadable FASTA in Stage-2 fails closed into cutoff_band.
                    }

                    if (dist == 0.0 && dist <= thresholds.near_dup_threshold)
                        || d_hi <= thresholds.near_dup_threshold
                    {
                        out.total_hits.near_dup += 1;
                        push_top_k_dist(
                            &mut top_near,
                            DistCand {
                                dist,
                                rank,
                                ri,
                                d_lo,
                                d_hi,
                                band: None,
                            },
                            cap,
                        );
                    } else if d_lo <= thresholds.near_dup_threshold {
                        out.total_hits.cutoff_band += 1;
                        has_near_dup_cutoff_band = true;
                        push_top_k_dist(
                            &mut top_band,
                            DistCand {
                                dist,
                                rank,
                                ri,
                                d_lo,
                                d_hi,
                                band: Some("near_dup_cutoff"),
                            },
                            cap,
                        );
                    } else if d_hi <= thresholds.close_relative_threshold {
                        out.total_hits.close_relative += 1;
                        if self.entries[ri].rec.missing_accessions() {
                            has_close_relative_unaccessioned_ref = true;
                        }
                        push_top_k_dist(
                            &mut top_close,
                            DistCand {
                                dist,
                                rank,
                                ri,
                                d_lo,
                                d_hi,
                                band: None,
                            },
                            cap,
                        );
                    } else if d_lo <= thresholds.close_relative_threshold {
                        out.total_hits.cutoff_band += 1;
                        has_close_relative_cutoff_band = true;
                        push_top_k_dist(
                            &mut top_band,
                            DistCand {
                                dist,
                                rank,
                                ri,
                                d_lo,
                                d_hi,
                                band: Some("close_relative_cutoff"),
                            },
                            cap,
                        );
                    }
                },
            );
            out.near_dup = self.materialize_dist_hits(top_near);
            out.close_relative = self.materialize_dist_hits(top_close);
            out.cutoff_band = self.materialize_dist_hits(top_band);
        }

        // Study-overlap tags (never conflated with isolate identity)
        let mut top_bp: Vec<KeyCand<'_>> = Vec::new();
        let mut seen_bp: FxHashSet<(usize, &str)> = FxHashSet::default();
        for raw in &q.bioproject_accessions {
            let canon = synonyms.resolve_study(raw);
            if let Some(list) = self.by_bioproject.get(canon) {
                for (ri, _) in list {
                    if seen_bp.insert((*ri, canon)) {
                        out.total_hits.shared_bioproject += 1;
                        push_top_k_key(
                            &mut top_bp,
                            KeyCand {
                                rank: self.entry_rank[*ri],
                                ri: *ri,
                                matched_key: raw.as_str(),
                                canonical_key: (canon != raw.as_str()).then_some(canon),
                            },
                            cap,
                        );
                    }
                }
            }
        }
        out.shared_bioproject = self.materialize_key_hits(top_bp);

        let mut top_pmid: Vec<KeyCand<'_>> = Vec::new();
        let mut seen_pmid: FxHashSet<(usize, &str)> = FxHashSet::default();
        for pmid in &q.pmids {
            if let Some(list) = self.by_pmid.get(pmid) {
                for &ri in list {
                    if seen_pmid.insert((ri, pmid.as_str())) {
                        out.total_hits.shared_pmid += 1;
                        push_top_k_key(
                            &mut top_pmid,
                            KeyCand {
                                rank: self.entry_rank[ri],
                                ri,
                                matched_key: pmid.as_str(),
                                canonical_key: None,
                            },
                            cap,
                        );
                    }
                }
            }
        }
        out.shared_pmid = self.materialize_key_hits(top_pmid);

        // Longitudinal patient overlap against reference
        let mut top_subj: Vec<KeyCand<'_>> = Vec::new();
        if let Some(ref subj) = q.subject_id
            && let Some(list) = self.by_subject.get(subj)
        {
            for &ri in list {
                out.total_hits.shared_subject += 1;
                push_top_k_key(
                    &mut top_subj,
                    KeyCand {
                        rank: self.entry_rank[ri],
                        ri,
                        matched_key: subj.as_str(),
                        canonical_key: None,
                    },
                    cap,
                );
            }
        }
        out.shared_subject = self.materialize_key_hits(top_subj);

        QueryRefMatch {
            layers: out,
            has_near_dup_cutoff_band,
            has_close_relative_cutoff_band,
            has_close_relative_unaccessioned_ref,
        }
    }
}

struct SurvivorRecord {
    query_idx: usize,
    genome_id: String,
    species: Option<String>,
    species_slug: Option<String>,
    assembly_accessions: Vec<String>,
    biosample_accessions: Vec<String>,
    sra_accessions: Vec<String>,
    assembly_sha256: Option<String>,
    sha256_k31: Option<String>,
    fnv64_k31: Option<String>,
    n_kmers: Option<u64>,
    sketch_k21: Option<Vec<u64>>,
    sketch_k31: Option<Vec<u64>>,
    subject_id: Option<String>,
    missing_accessions: bool,
    has_sequence_fingerprint: bool,
    thresholds_used: ResolvedThresholds,
}

#[derive(Default)]
struct QueryCoverageCounts {
    with_assembly: usize,
    with_biosample_sra: usize,
    with_species_strain: usize,
    with_assembly_sha256: usize,
    with_kset_digest: usize,
    with_sketch_k21: usize,
    with_study: usize,
    with_subject: usize,
}

impl QueryCoverageCounts {
    fn observe(&mut self, q: &IndexRecord) {
        if !q.assembly_accessions.is_empty() {
            self.with_assembly += 1;
        }
        if !q.biosample_accessions.is_empty() || !q.sra_accessions.is_empty() {
            self.with_biosample_sra += 1;
        }
        if q.species.as_deref().is_some_and(is_valid_two_word_species)
            && q.species_slug.is_some()
            && q.strain.is_some()
        {
            self.with_species_strain += 1;
        }
        if q.assembly_sha256.is_some() {
            self.with_assembly_sha256 += 1;
        }
        if q.sha256_k31.is_some() || q.fnv64_k31.is_some() {
            self.with_kset_digest += 1;
        }
        if q.has_sequence_fingerprint() {
            self.with_sketch_k21 += 1;
        }
        if !q.bioproject_accessions.is_empty() || !q.pmids.is_empty() {
            self.with_study += 1;
        }
        if q.subject_id.is_some() {
            self.with_subject += 1;
        }
    }
}

struct ScreenTallies {
    funnel: FunnelCounts,
    layer_counts: LayerCounts,
    clean_tags: CleanTagCounts,
    per_species: BTreeMap<String, SpeciesScreenSummary>,
    subject_map: BTreeMap<String, (Vec<String>, Vec<String>)>,
}

impl ScreenTallies {
    fn new(total_queries: usize) -> Self {
        ScreenTallies {
            funnel: FunnelCounts {
                total_queries,
                ..Default::default()
            },
            layer_counts: LayerCounts::default(),
            clean_tags: CleanTagCounts::default(),
            per_species: BTreeMap::new(),
            subject_map: BTreeMap::new(),
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn build_decision(
        &mut self,
        genome_id: String,
        species: Option<String>,
        species_slug: Option<String>,
        subject_id: Option<String>,
        missing_accessions: bool,
        disp: Disposition,
        unresolved_reasons: Vec<String>,
        within_batch_band: bool,
        ref_matches: RefMatchLayers,
        comp: Option<(String, String)>,
        thresholds_used: ResolvedThresholds,
    ) -> QueryDecision {
        let clean = disp == Disposition::CertifiedClean;
        let has_band = !ref_matches.cutoff_band.is_empty() || within_batch_band;

        let mut matched_layers = Vec::new();
        if !ref_matches.d1_assembly.is_empty() {
            matched_layers.push("D1_ref_assembly".to_string());
        }
        if !ref_matches.d2_biosample_sra.is_empty() {
            matched_layers.push("D2_ref_biosample_sra".to_string());
        }
        if !ref_matches.strain_same_species.is_empty() {
            matched_layers.push("STRAIN".to_string());
        }
        if !ref_matches.exact_assembly.is_empty() {
            matched_layers.push("EXACT_ASSEMBLY".to_string());
        }
        if !ref_matches.exact_kset.is_empty() {
            matched_layers.push("EXACT_KSET".to_string());
        }
        if !ref_matches.near_dup.is_empty() {
            matched_layers.push("NEAR_DUP".to_string());
        }
        if !ref_matches.close_relative.is_empty() {
            matched_layers.push("CLOSE_RELATIVE".to_string());
        }
        if has_band {
            matched_layers.push("CUTOFF_ERROR_BAND".to_string());
        }
        if disp == Disposition::ExcludedWithinBatchDup {
            matched_layers.push("D4_within_batch_dup".to_string());
        }

        let mut study_tags = Vec::new();
        if !ref_matches.shared_bioproject.is_empty() {
            study_tags.push("SHARED_BIOPROJECT".to_string());
        }
        if !ref_matches.shared_pmid.is_empty() {
            study_tags.push("SHARED_PMID".to_string());
        }

        let mut review_tags = Vec::new();
        if !ref_matches.close_relative.is_empty() {
            review_tags.push("CLOSE_RELATIVE".to_string());
        }
        if has_band {
            review_tags.push("CUTOFF_ERROR_BAND".to_string());
        }
        if missing_accessions {
            review_tags.push("ACCESSION_GAP".to_string());
        }
        if !ref_matches.shared_subject.is_empty() {
            review_tags.push("SHARED_SUBJECT".to_string());
        }

        let nearest = [
            ref_matches.near_dup.first(),
            ref_matches.close_relative.first(),
            ref_matches.cutoff_band.first(),
        ]
        .into_iter()
        .flatten()
        .min_by(|a, b| {
            a.mash_distance
                .total_cmp(&b.mash_distance)
                .then_with(|| compare_genome_ids(&a.ref_id, &b.ref_id))
        });
        let nearest_ref_id = nearest.map(|h| h.ref_id.clone());
        let nearest_ref_distance = nearest.map(|h| h.mash_distance);
        let (comp_id, rep_id) = match comp {
            Some((cid, rid)) => (Some(cid), Some(rid)),
            None => (None, None),
        };
        let split_group_id = match &subject_id {
            Some(subj) => format!("subject:{subj}"),
            None => format!("isolate:{genome_id}"),
        };
        if let Some(ref subj) = subject_id {
            let entry = self.subject_map.entry(subj.clone()).or_default();
            entry.0.push(genome_id.clone());
            if clean {
                entry.1.push(genome_id.clone());
            }
        }

        let sp_key = species_slug
            .clone()
            .unwrap_or_else(|| "unknown".to_string());
        let sp_summary = self
            .per_species
            .entry(sp_key)
            .or_insert_with(|| SpeciesScreenSummary {
                funnel: FunnelCounts::default(),
                layer_counts: LayerCounts::default(),
                certified_clean_tags: CleanTagCounts::default(),
                thresholds_used: thresholds_used.clone(),
            });
        sp_summary.funnel.total_queries += 1;

        let has_subject = subject_id.is_some();
        for (f, lc, ct) in [
            (
                &mut self.funnel,
                &mut self.layer_counts,
                &mut self.clean_tags,
            ),
            (
                &mut sp_summary.funnel,
                &mut sp_summary.layer_counts,
                &mut sp_summary.certified_clean_tags,
            ),
        ] {
            tally_counts(
                f,
                lc,
                ct,
                disp,
                missing_accessions,
                has_subject,
                within_batch_band,
                &ref_matches,
            );
        }

        QueryDecision {
            genome_id,
            species,
            species_slug,
            disposition: disp,
            certified_clean: clean,
            matched_layers,
            study_tags,
            review_tags,
            unresolved_reasons,
            ref_matches,
            nearest_ref_id,
            nearest_ref_distance,
            within_batch_component_id: comp_id,
            within_batch_representative_id: rep_id,
            subject_id,
            split_group_id,
            thresholds_used,
        }
    }
}

fn write_framed_record(w: &mut BufWriter<File>, query_idx: usize, payload: &[u8]) -> Result<()> {
    w.write_all(&(query_idx as u64).to_le_bytes())
        .context("write staging header")?;
    w.write_all(&(payload.len() as u64).to_le_bytes())
        .context("write staging length")?;
    w.write_all(payload).context("write staging payload")?;
    Ok(())
}

fn read_framed_record(r: &mut BufReader<File>, buf: &mut Vec<u8>) -> Result<Option<usize>> {
    let mut hdr = [0u8; 16];
    let mut filled = 0usize;
    while filled < hdr.len() {
        let n = r.read(&mut hdr[filled..]).context("read staging header")?;
        if n == 0 {
            ensure!(filled == 0, "truncated staging record header");
            return Ok(None);
        }
        filled += n;
    }
    let query_idx = u64::from_le_bytes(hdr[0..8].try_into().unwrap()) as usize;
    let len = u64::from_le_bytes(hdr[8..16].try_into().unwrap()) as usize;
    buf.resize(len, 0);
    r.read_exact(buf).context("read staging payload")?;
    Ok(Some(query_idx))
}

fn stage14_disposition(layers: &RefMatchLayers) -> Option<Disposition> {
    if !layers.d1_assembly.is_empty() || !layers.d2_biosample_sra.is_empty() {
        Some(Disposition::ExcludedRefMetadata)
    } else if !layers.exact_assembly.is_empty() {
        Some(Disposition::ExcludedExactAssembly)
    } else if !layers.exact_kset.is_empty() {
        Some(Disposition::ExcludedExactKset)
    } else if !layers.near_dup.is_empty() {
        Some(Disposition::ExcludedMashNearDup)
    } else {
        None
    }
}

/// Screens a query batch against one or more reference indices, performs
/// within-batch connected-component deduplication and longitudinal patient
/// grouping, and writes `summary.json`, `decisions.jsonl`, `components.json`,
/// and `subject_groups.json` under `cfg.out_dir`.
///
/// Queries are fingerprinted and matched in bounded batches (`SCREEN_BATCH_SIZE`),
/// each layer retains at most `MAX_HITS_PER_LAYER` deterministic top hits (with
/// exact total hit counts in `total_hits`), and each finished decision is written
/// directly to `decisions.jsonl` instead of buffering all decisions in RAM.
pub fn screen(cfg: &ScreenConfig) -> Result<ScreenResult> {
    ensure!(
        (MIN_K..=MAX_K).contains(&cfg.k_digest),
        "k_digest must be within {MIN_K}..={MAX_K}, got {}",
        cfg.k_digest
    );
    ensure!(
        (MIN_K..=MAX_K).contains(&cfg.k_sketch),
        "k_sketch must be within {MIN_K}..={MAX_K}, got {}",
        cfg.k_sketch
    );

    let canon_query_fasta_dir = cfg
        .query_fasta_dir
        .as_deref()
        .map(|d| canonical_allowed_dir(d, "--query-fasta-dir"))
        .transpose()?;
    let canon_query_sketches_dir = cfg
        .query_sketches_dir
        .as_deref()
        .map(|d| canonical_allowed_dir(d, "--query-sketches-dir"))
        .transpose()?;
    let canon_stage2_ref_fasta_dir = cfg
        .stage2_exact_ref_fasta_dir
        .as_deref()
        .map(|d| canonical_allowed_dir(d, "--stage2-exact-ref-fasta-dir"))
        .transpose()?;
    if canon_stage2_ref_fasta_dir.is_some() {
        ensure!(
            cfg.stage2_exact_k == 21 || cfg.stage2_exact_k == 31,
            "--stage2-exact-k must be 21 or 31, got {}",
            cfg.stage2_exact_k
        );
    }

    let loaded_refs: Vec<LoadedIndex> = cfg
        .references
        .iter()
        .map(|p| load_index(p))
        .collect::<Result<_>>()?;
    let (k_digest, k_sketch, sketch_size) = if let Some(first) = loaded_refs.first() {
        for other in &loaded_refs[1..] {
            ensure!(
                other.manifest.k_digest == first.manifest.k_digest
                    && other.manifest.k_sketch == first.manifest.k_sketch
                    && other.manifest.sketch_size == first.manifest.sketch_size,
                "reference index {} (k_digest={}, k_sketch={}, sketch_size={}) disagrees with {} (k_digest={}, k_sketch={}, sketch_size={})",
                other.path.display(),
                other.manifest.k_digest,
                other.manifest.k_sketch,
                other.manifest.sketch_size,
                first.path.display(),
                first.manifest.k_digest,
                first.manifest.k_sketch,
                first.manifest.sketch_size,
            );
        }
        (
            first.manifest.k_digest,
            first.manifest.k_sketch,
            first.manifest.sketch_size,
        )
    } else {
        (cfg.k_digest, cfg.k_sketch, cfg.sketch_size)
    };

    let (synonyms, synonym_map_sha256) = SynonymMap::load(&cfg.synonym_maps)?;
    let thresholds = ThresholdPolicy::load(
        cfg.thresholds.as_deref(),
        cfg.fallback_near_dup,
        cfg.fallback_close_relative,
    )?;
    thresholds.validate_sketch_params(k_sketch, sketch_size)?;

    let ref_summaries: Vec<ReferenceSummary> = loaded_refs
        .iter()
        .map(|idx| {
            let n = idx.manifest.counts.records;
            let gap = idx.manifest.counts.accession_gap;
            ReferenceSummary {
                path: idx.path.display().to_string(),
                source_label: idx.manifest.source_label.clone(),
                index_sha256: idx.manifest.index_sha256.clone(),
                record_count: n,
                accession_gap_count: gap,
                accession_gap_share: if n == 0 { 0.0 } else { gap as f64 / n as f64 },
                with_sketch_k21: idx.manifest.counts.with_sketch_k21,
                with_kset_digest: idx
                    .records
                    .iter()
                    .filter(|r| r.sha256_k31.is_some() || r.fnv64_k31.is_some())
                    .count(),
            }
        })
        .collect();
    let ref_tables = RefTables::build(
        loaded_refs,
        &synonyms,
        &thresholds,
        k_sketch,
        sketch_size,
        cfg.index_hashes,
    );

    // Load and deduplicate query rows by genome_id, then sort deterministically.
    let mut query_by_id: FxHashMap<String, MetadataRow> = FxHashMap::default();
    for row in read_metadata_jsonl(&cfg.query)? {
        query_by_id
            .entry(row.genome_id.clone())
            .and_modify(|existing| merge_metadata_row(existing, row.clone()))
            .or_insert(row);
    }
    let mut query_rows: Vec<MetadataRow> = query_by_id.into_values().collect();
    query_rows.sort_by(|a, b| compare_genome_ids(&a.genome_id, &b.genome_id));

    for row in &query_rows {
        ensure_consistent_k31_sketch(
            &row.genome_id,
            row.n_kmers,
            row.sketch_k31.as_deref(),
            row.fnv64_k31.is_some() || row.sha256_k31.is_some(),
            "merged query metadata",
        )?;
    }

    let total_queries = query_rows.len();
    let mut malformed_query_accessions = MalformedAccessionCounts::default();
    for row in &query_rows {
        malformed_query_accessions.add_assign(&row.malformed);
    }

    std::fs::create_dir_all(&cfg.out_dir)
        .with_context(|| format!("create screen out dir {}", cfg.out_dir.display()))?;
    let pid = std::process::id();
    let decisions_path = cfg.out_dir.join("decisions.jsonl");
    let decisions_tmp = decisions_path.with_extension(format!("part.{pid}"));
    let excluded_tmp = cfg.out_dir.join(format!("excluded.part.{pid}"));
    let survivors_tmp = cfg.out_dir.join(format!("survivors.part.{pid}"));

    struct ScreenRunOutcome {
        tallies: ScreenTallies,
        q_cov: QueryCoverageCounts,
        components: Vec<BatchComponent>,
        survivor_count: usize,
        within_batch_index_hashes: Option<usize>,
    }

    let run_result = (|| -> Result<ScreenRunOutcome> {
        let mut decisions_writer = BufWriter::with_capacity(
            1024 * 1024,
            File::create(&decisions_tmp)
                .with_context(|| format!("create {}", decisions_tmp.display()))?,
        );
        let mut excluded_writer: Option<BufWriter<File>> = None;
        let mut survivors_writer: Option<BufWriter<File>> = None;
        let mut tallies = ScreenTallies::new(total_queries);
        let mut q_cov = QueryCoverageCounts::default();
        let mut survivors: Vec<SurvivorRecord> = Vec::new();
        let mut staging_buf: Vec<u8> = Vec::new();

        // Phase 1: fingerprint and match references in bounded batches, writing
        // Stage 1..4 excluded decisions immediately and releasing per-batch RAM.
        let mut row_iter = query_rows.into_iter().enumerate();
        run_in_pool(cfg.threads, || -> Result<()> {
            loop {
                let batch: Vec<(usize, MetadataRow)> =
                    row_iter.by_ref().take(SCREEN_BATCH_SIZE).collect();
                if batch.is_empty() {
                    break;
                }
                let matched_batch: Vec<(usize, IndexRecord, ResolvedThresholds, QueryRefMatch)> =
                    batch
                        .into_par_iter()
                        .map_init(
                            || {
                                (
                                    Vec::<u64>::new(),
                                    Vec::<u64>::new(),
                                    QueryScratch::new(ref_tables.entries.len()),
                                )
                            },
                            |(values, scratch_u64, q_scratch), (q_idx, mut row)| {
                                let fasta = resolve_fasta_for(
                                    &row.genome_id,
                                    row.fasta_path.as_deref(),
                                    canon_query_fasta_dir.as_deref(),
                                    "--query-fasta-dir",
                                )?;
                                if let Some(ref path) = fasta {
                                    let fp = kset::fingerprint_fasta_into(
                                        path,
                                        k_digest,
                                        k_sketch,
                                        sketch_size,
                                        values,
                                        scratch_u64,
                                    )
                                    .with_context(|| {
                                        format!("fingerprint query {}", path.display())
                                    })?;
                                    row.fnv64_k31 = Some(fp.fnv64_k31);
                                    row.sha256_k31 = Some(fp.sha256_k31);
                                    row.assembly_sha256 = Some(fp.assembly_sha256);
                                    row.n_kmers = Some(fp.n_kmers);
                                    row.contigs = Some(fp.contigs);
                                    row.bp = Some(fp.bp);
                                    row.sketch_k21 = Some(fp.sketch_k21);
                                    row.sketch_k31 = fp.sketch_k31;
                                } else if row.sketch_k21.is_none()
                                    && let Some(dir) = canon_query_sketches_dir.as_deref()
                                    && let Some(sk) = load_species_sketch(
                                        dir,
                                        &row.genome_id,
                                        k_sketch,
                                        sketch_size,
                                        "--query-sketches-dir",
                                    )?
                                {
                                    if row.bp.is_none() {
                                        row.bp = Some(sk.length);
                                    }
                                    row.sketch_k21 = Some(sk.sketch);
                                }
                                let q = IndexRecord {
                                    genome_id: row.genome_id,
                                    species: row.species,
                                    species_slug: row.species_slug,
                                    assembly_accessions: row.assembly_accessions,
                                    biosample_accessions: row.biosample_accessions,
                                    sra_accessions: row.sra_accessions,
                                    bioproject_accessions: row.bioproject_accessions,
                                    pmids: row.pmids,
                                    strain: row.strain,
                                    subject_id: row.subject_id,
                                    fnv64_k31: row.fnv64_k31,
                                    sha256_k31: row.sha256_k31,
                                    assembly_sha256: row.assembly_sha256,
                                    n_kmers: row.n_kmers,
                                    contigs: row.contigs,
                                    bp: row.bp,
                                    sketch_k21: row.sketch_k21,
                                    sketch_k31: row.sketch_k31,
                                };
                                ensure_consistent_k31_sketch(
                                    &q.genome_id,
                                    q.n_kmers,
                                    q.sketch_k31.as_deref(),
                                    q.fnv64_k31.is_some() || q.sha256_k31.is_some(),
                                    "query record",
                                )?;
                                let t_used = thresholds.for_species(q.species_slug.as_deref());
                                let q_match = ref_tables.match_query(
                                    &q,
                                    &synonyms,
                                    &t_used,
                                    q_scratch,
                                    fasta.as_deref(),
                                    canon_stage2_ref_fasta_dir.as_deref(),
                                    cfg.stage2_exact_k,
                                );
                                Ok((q_idx, q, t_used, q_match))
                            },
                        )
                        .collect::<Result<Vec<_>>>()?;

                for (q_idx, q, t_used, q_match) in matched_batch {
                    q_cov.observe(&q);
                    let missing_accessions = q.missing_accessions();
                    if let Some(disp) = stage14_disposition(&q_match.layers) {
                        let decision = tallies.build_decision(
                            q.genome_id,
                            q.species,
                            q.species_slug,
                            q.subject_id,
                            missing_accessions,
                            disp,
                            Vec::new(),
                            false,
                            q_match.layers,
                            None,
                            t_used,
                        );
                        if survivors.is_empty() {
                            serde_json::to_writer(&mut decisions_writer, &decision)?;
                            decisions_writer.write_all(b"\n")?;
                        } else {
                            let ew = match excluded_writer {
                                Some(ref mut w) => w,
                                None => excluded_writer.insert(BufWriter::with_capacity(
                                    256 * 1024,
                                    File::create(&excluded_tmp)
                                        .context("create excluded decision staging file")?,
                                )),
                            };
                            staging_buf.clear();
                            serde_json::to_writer(&mut staging_buf, &decision)?;
                            staging_buf.push(b'\n');
                            write_framed_record(ew, q_idx, &staging_buf)?;
                        }
                    } else {
                        let sw = match survivors_writer {
                            Some(ref mut w) => w,
                            None => survivors_writer.insert(BufWriter::with_capacity(
                                256 * 1024,
                                File::create(&survivors_tmp)
                                    .context("create survivor match staging file")?,
                            )),
                        };
                        staging_buf.clear();
                        serde_json::to_writer(&mut staging_buf, &q_match)?;
                        write_framed_record(sw, q_idx, &staging_buf)?;
                        let has_sequence_fingerprint = q.has_sequence_fingerprint();
                        survivors.push(SurvivorRecord {
                            query_idx: q_idx,
                            genome_id: q.genome_id,
                            species: q.species,
                            species_slug: q.species_slug,
                            assembly_accessions: q.assembly_accessions,
                            biosample_accessions: q.biosample_accessions,
                            sra_accessions: q.sra_accessions,
                            assembly_sha256: q.assembly_sha256,
                            sha256_k31: q.sha256_k31,
                            fnv64_k31: q.fnv64_k31,
                            n_kmers: q.n_kmers,
                            sketch_k21: q.sketch_k21,
                            sketch_k31: q.sketch_k31,
                            subject_id: q.subject_id,
                            missing_accessions,
                            has_sequence_fingerprint,
                            thresholds_used: t_used,
                        });
                    }
                }
            }
            Ok(())
        })??;

        if let Some(mut ew) = excluded_writer {
            ew.flush().context("flush excluded decision staging file")?;
        }
        if let Some(mut sw) = survivors_writer {
            sw.flush().context("flush survivor match staging file")?;
        }

        let survivor_count = survivors.len();
        if survivor_count == 0 {
            decisions_writer.flush()?;
            return Ok(ScreenRunOutcome {
                tallies,
                q_cov,
                components: Vec::new(),
                survivor_count: 0,
                within_batch_index_hashes: None,
            });
        }

        // Phase 2 (Stage 5): within-batch connected components and error band
        // over survivors using bounded O(N) memory.
        let WithinBatchResult {
            components,
            assignment: comp_assignment,
            within_batch_band,
            index_hashes: within_batch_index_hashes,
        } = run_in_pool(cfg.threads, || {
            build_within_batch_components(
                &survivors,
                &synonyms,
                k_sketch,
                sketch_size,
                cfg.index_hashes,
            )
        })?;

        // Phase 3 (Stage 6): merge excluded staging stream and finalized
        // survivors in exact sorted query_idx order, writing each decision out
        // and immediately dropping it.
        let has_references = !ref_tables.entries.is_empty();
        let mut excluded_reader = if excluded_tmp.exists() {
            Some(BufReader::with_capacity(
                256 * 1024,
                File::open(&excluded_tmp).context("open excluded decision staging file")?,
            ))
        } else {
            None
        };
        let mut next_excluded_buf: Vec<u8> = Vec::new();
        let mut next_excluded_idx = match excluded_reader.as_mut() {
            Some(r) => read_framed_record(r, &mut next_excluded_buf)?,
            None => None,
        };
        let mut survivors_reader = BufReader::with_capacity(
            256 * 1024,
            File::open(&survivors_tmp).context("open survivor match staging file")?,
        );
        let mut match_buf: Vec<u8> = Vec::new();

        for (pos, surv) in survivors.into_iter().enumerate() {
            while let Some(ex_idx) = next_excluded_idx
                && ex_idx < surv.query_idx
            {
                decisions_writer.write_all(&next_excluded_buf)?;
                next_excluded_idx = match excluded_reader.as_mut() {
                    Some(r) => read_framed_record(r, &mut next_excluded_buf)?,
                    None => None,
                };
            }

            let staged_idx = read_framed_record(&mut survivors_reader, &mut match_buf)?
                .context("missing staged survivor match record")?;
            ensure!(
                staged_idx == surv.query_idx,
                "staged survivor index mismatch"
            );
            let q_match: QueryRefMatch =
                serde_json::from_slice(&match_buf).context("parse staged survivor match")?;

            let comp = comp_assignment.get(&pos).cloned();
            let wb_dup = comp
                .as_ref()
                .is_some_and(|(_, rep_id)| &surv.genome_id != rep_id);
            let wb_band = within_batch_band[pos];

            let (disp, unresolved_reasons) = if wb_dup {
                (Disposition::ExcludedWithinBatchDup, Vec::new())
            } else {
                let mut reasons = Vec::new();
                if !surv.has_sequence_fingerprint {
                    reasons.push("missing_sequence_fingerprint".to_string());
                }
                if !q_match.layers.strain_same_species.is_empty() {
                    reasons.push("strain_only_reference_match".to_string());
                }
                if q_match.has_near_dup_cutoff_band {
                    reasons.push("near_dup_cutoff_error_band".to_string());
                }
                if q_match.has_close_relative_cutoff_band {
                    reasons.push("close_relative_cutoff_error_band".to_string());
                }
                if wb_band {
                    reasons.push("within_batch_near_dup_cutoff_error_band".to_string());
                }
                if !q_match.layers.shared_subject.is_empty() {
                    reasons.push("shared_subject_with_reference".to_string());
                }
                if !q_match.layers.close_relative.is_empty() {
                    if surv.missing_accessions {
                        reasons.push("missing_accessions_with_close_relative".to_string());
                    }
                    if q_match.has_close_relative_unaccessioned_ref {
                        reasons.push("close_relative_to_unaccessioned_reference".to_string());
                    }
                }
                if has_references && !ref_tables.any_has_sequence && surv.missing_accessions {
                    reasons.push("missing_accessions_against_metadata_only_reference".to_string());
                }
                if !reasons.is_empty() {
                    (Disposition::ExcludedUnresolvedOverlap, reasons)
                } else {
                    (Disposition::CertifiedClean, reasons)
                }
            };

            let decision = tallies.build_decision(
                surv.genome_id,
                surv.species,
                surv.species_slug,
                surv.subject_id,
                surv.missing_accessions,
                disp,
                unresolved_reasons,
                wb_band,
                q_match.layers,
                comp,
                surv.thresholds_used,
            );
            serde_json::to_writer(&mut decisions_writer, &decision)?;
            decisions_writer.write_all(b"\n")?;
        }

        while next_excluded_idx.is_some() {
            decisions_writer.write_all(&next_excluded_buf)?;
            next_excluded_idx = match excluded_reader.as_mut() {
                Some(r) => read_framed_record(r, &mut next_excluded_buf)?,
                None => None,
            };
        }

        decisions_writer.flush()?;
        Ok(ScreenRunOutcome {
            tallies,
            q_cov,
            components,
            survivor_count,
            within_batch_index_hashes,
        })
    })();

    let _ = std::fs::remove_file(&excluded_tmp);
    let _ = std::fs::remove_file(&survivors_tmp);
    let ScreenRunOutcome {
        tallies,
        q_cov,
        components,
        survivor_count,
        within_batch_index_hashes,
    } = match run_result {
        Ok(res) => res,
        Err(err) => {
            let _ = std::fs::remove_file(&decisions_tmp);
            return Err(err);
        }
    };

    // Build claim_scope naming only the checks that ran and the query/reference
    // counts each covered, with no overlap verdict.
    let has_references = !ref_tables.entries.is_empty();
    let mut checks_run = Vec::new();
    if has_references {
        let rc = &ref_tables.coverage;
        if rc.with_assembly > 0 {
            checks_run.push(CheckCoverage {
                check: "ref_assembly_accession".to_string(),
                queries_covered: q_cov.with_assembly,
                references_covered: rc.with_assembly,
            });
        }
        if rc.with_biosample_sra > 0 {
            checks_run.push(CheckCoverage {
                check: "ref_biosample_sra_accession".to_string(),
                queries_covered: q_cov.with_biosample_sra,
                references_covered: rc.with_biosample_sra,
            });
        }
        if rc.with_species_strain > 0 {
            checks_run.push(CheckCoverage {
                check: "ref_same_species_strain".to_string(),
                queries_covered: q_cov.with_species_strain,
                references_covered: rc.with_species_strain,
            });
        }
        if rc.with_assembly_sha256 > 0 {
            checks_run.push(CheckCoverage {
                check: "ref_exact_assembly_sha256".to_string(),
                queries_covered: q_cov.with_assembly_sha256,
                references_covered: rc.with_assembly_sha256,
            });
        }
        if rc.with_kset_digest > 0 {
            checks_run.push(CheckCoverage {
                check: "ref_exact_kset_digest".to_string(),
                queries_covered: q_cov.with_kset_digest,
                references_covered: rc.with_kset_digest,
            });
        }
        if rc.with_sketch_k21 > 0 {
            checks_run.push(CheckCoverage {
                check: "ref_mash_sketch_k21".to_string(),
                queries_covered: q_cov.with_sketch_k21,
                references_covered: rc.with_sketch_k21,
            });
        }
        if rc.with_study > 0 {
            checks_run.push(CheckCoverage {
                check: "ref_study_bioproject_pmid".to_string(),
                queries_covered: q_cov.with_study,
                references_covered: rc.with_study,
            });
        }
        if rc.with_subject > 0 {
            checks_run.push(CheckCoverage {
                check: "ref_subject_id".to_string(),
                queries_covered: q_cov.with_subject,
                references_covered: rc.with_subject,
            });
        }
    }
    if survivor_count >= 2 {
        checks_run.push(CheckCoverage {
            check: "within_batch_dedup".to_string(),
            queries_covered: survivor_count,
            references_covered: 0,
        });
    }
    let claim_scope = ClaimScope {
        queries_screened: total_queries,
        reference_records_checked: ref_tables.entries.len(),
        checks_run,
    };

    let subject_groups: Vec<SubjectGroup> = tallies
        .subject_map
        .into_iter()
        .map(
            |(subject_id, (mut all_members, mut certified_clean_members))| {
                all_members.sort_by(|a, b| compare_genome_ids(a, b));
                certified_clean_members.sort_by(|a, b| compare_genome_ids(a, b));
                SubjectGroup {
                    split_group_id: format!("subject:{subject_id}"),
                    subject_id,
                    all_members,
                    certified_clean_members,
                }
            },
        )
        .collect();

    let effective_index_hashes = if has_references {
        ref_tables.sketch_index.index_hashes()
    } else {
        within_batch_index_hashes.unwrap_or_else(|| ref_tables.sketch_index.index_hashes())
    };

    let summary = ScreenSummary {
        schema: SCREEN_SCHEMA.to_string(),
        claim_scope,
        sealed_set_status: SEALED_SET_STATUS.to_string(),
        k_digest,
        k_sketch,
        sketch_size,
        index_hashes: effective_index_hashes,
        sketch_error_band_z: SKETCH_ERROR_BAND_Z,
        max_hits_per_layer: MAX_HITS_PER_LAYER,
        references: ref_summaries,
        thresholds,
        synonym_map_sha256,
        synonym_pairs_loaded: synonyms.pair_count(),
        synonym_rows_refused: synonyms.refused_count(),
        malformed_query_accessions,
        funnel: tallies.funnel,
        layer_counts: tallies.layer_counts,
        certified_clean_tags: tallies.clean_tags,
        within_batch_components: components.len(),
        subject_groups: subject_groups.len(),
        per_species: tallies.per_species,
    };

    std::fs::rename(&decisions_tmp, &decisions_path).with_context(|| {
        format!(
            "rename {} to {}",
            decisions_tmp.display(),
            decisions_path.display()
        )
    })?;
    write_atomic(
        &cfg.out_dir.join("components.json"),
        &serde_json::to_vec_pretty(&components)?,
    )?;
    write_atomic(
        &cfg.out_dir.join("subject_groups.json"),
        &serde_json::to_vec_pretty(&subject_groups)?,
    )?;
    write_atomic(
        &cfg.out_dir.join("summary.json"),
        &serde_json::to_vec_pretty(&summary)?,
    )?;

    Ok(ScreenResult {
        summary,
        decisions_path,
        components,
        subject_groups,
    })
}

#[allow(clippy::too_many_arguments)]
fn tally_counts(
    funnel: &mut FunnelCounts,
    layers: &mut LayerCounts,
    clean_tags: &mut CleanTagCounts,
    disp: Disposition,
    has_gap: bool,
    has_subject: bool,
    within_batch_band: bool,
    m: &RefMatchLayers,
) {
    match disp {
        Disposition::ExcludedRefMetadata => funnel.C4_ref_metadata += 1,
        Disposition::ExcludedExactAssembly => funnel.EXACT_ASSEMBLY += 1,
        Disposition::ExcludedExactKset => funnel.EXACT_KSET += 1,
        Disposition::ExcludedMashNearDup => funnel.D3_mash_near_dup += 1,
        Disposition::ExcludedWithinBatchDup => funnel.D4_within_batch_dup += 1,
        Disposition::ExcludedUnresolvedOverlap => funnel.UNRESOLVED_OVERLAP += 1,
        Disposition::CertifiedClean => funnel.certified_clean += 1,
    }
    let has_d1 = !m.d1_assembly.is_empty();
    let has_d2 = !m.d2_biosample_sra.is_empty();
    let has_strain = !m.strain_same_species.is_empty();
    let has_close = !m.close_relative.is_empty();
    let has_band = !m.cutoff_band.is_empty() || within_batch_band;
    let has_bp = !m.shared_bioproject.is_empty();
    let has_pmid = !m.shared_pmid.is_empty();

    funnel.D1_ref_assembly += usize::from(has_d1);
    funnel.D2_ref_biosample_sra += usize::from(has_d2);
    funnel.CLOSE_RELATIVE += usize::from(has_close);
    funnel.SHARED_BIOPROJECT += usize::from(has_bp);
    funnel.SHARED_PMID += usize::from(has_pmid);
    funnel.ACCESSION_GAP += usize::from(has_gap);

    layers.D1_ref_assembly += usize::from(has_d1);
    layers.D2_ref_biosample_sra += usize::from(has_d2);
    layers.STRAIN_ref_same_species += usize::from(has_strain);
    layers.STRAIN_ref_only += usize::from(has_strain && !has_d1 && !has_d2);
    layers.EXACT_ASSEMBLY += usize::from(!m.exact_assembly.is_empty());
    layers.EXACT_KSET += usize::from(!m.exact_kset.is_empty());
    layers.D3_mash_near_dup += usize::from(!m.near_dup.is_empty());
    layers.CLOSE_RELATIVE += usize::from(has_close);
    layers.CUTOFF_ERROR_BAND += usize::from(has_band);
    layers.SHARED_BIOPROJECT += usize::from(has_bp);
    layers.SHARED_PMID += usize::from(has_pmid);
    layers.SHARED_SUBJECT += usize::from(!m.shared_subject.is_empty());

    if disp == Disposition::CertifiedClean {
        clean_tags.SHARED_BIOPROJECT += usize::from(has_bp);
        clean_tags.SHARED_PMID += usize::from(has_pmid);
        clean_tags.CLOSE_RELATIVE += usize::from(has_close);
        clean_tags.ACCESSION_GAP += usize::from(has_gap);
        clean_tags.with_subject_group += usize::from(has_subject);
    }
}

const REASON_ASM: u8 = 1 << 0;
const REASON_SAMPLE: u8 = 1 << 1;
const REASON_EXACT_ASM: u8 = 1 << 2;
const REASON_EXACT_KSET_FNV: u8 = 1 << 3;
const REASON_EXACT_KSET_SHA: u8 = 1 << 4;
const REASON_MASH_NEAR_DUP: u8 = 1 << 5;

fn reasons_from_mask(mask: u8) -> Vec<String> {
    const NAMES: [(u8, &str); 6] = [
        (REASON_ASM, "assembly_accession"),
        (REASON_SAMPLE, "biosample_or_sra"),
        (REASON_EXACT_ASM, "exact_assembly"),
        (REASON_EXACT_KSET_FNV, "exact_kset_fnv64"),
        (REASON_EXACT_KSET_SHA, "exact_kset_sha256"),
        (REASON_MASH_NEAR_DUP, "mash_near_dup"),
    ];
    NAMES
        .iter()
        .filter(|&&(bit, _)| mask & bit != 0)
        .map(|&(_, name)| name.to_string())
        .collect()
}

struct WithinBatchResult {
    components: Vec<BatchComponent>,
    assignment: FxHashMap<usize, (String, String)>,
    within_batch_band: Vec<bool>,
    index_hashes: Option<usize>,
}

/// Union-Find connected-component deduplication over surviving queries across:
/// - normalized/alias-resolved assembly accessions,
/// - normalized/alias-resolved BioSample and SRA accessions,
/// - exact normalized assembly SHA-256,
/// - exact canonical k-mer digest (`sha256_k31` or verified `fnv64_k31`),
/// - genomic Mash distance with [`mash_distance_band`]: pairs whose upper bound
///   is at or below `min(near_dup_a, near_dup_b)` (or sketch distance `0.0 <=
///   min(near_dup_a, near_dup_b)`) link into one component, while unlinked
///   pairs straddling that cut-off mark both queries for `UNRESOLVED_OVERLAP`.
fn build_within_batch_components(
    survivors: &[SurvivorRecord],
    synonyms: &SynonymMap,
    k_sketch: usize,
    sketch_size: usize,
    index_hashes: usize,
) -> WithinBatchResult {
    let n = survivors.len();
    if n < 2 {
        return WithinBatchResult {
            components: Vec::new(),
            assignment: FxHashMap::default(),
            within_batch_band: vec![false; n],
            index_hashes: None,
        };
    }
    let mut uf = UnionFind::new(n);
    let mut node_reasons: Vec<u8> = vec![0u8; n];

    let mut link_bucket = |map: FxHashMap<String, Vec<usize>>, reason_bit: u8| {
        for group in map.values() {
            if group.len() < 2 {
                continue;
            }
            let first = group[0];
            node_reasons[first] |= reason_bit;
            for &other in &group[1..] {
                uf.union(first, other);
                node_reasons[other] |= reason_bit;
            }
        }
    };

    let mut by_asm: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    let mut by_sample: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    let mut by_asm_sha: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    let mut by_kset_sha: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    let mut by_kset_fnv: FxHashMap<String, Vec<usize>> = FxHashMap::default();

    for (pos, q) in survivors.iter().enumerate() {
        for raw in &q.assembly_accessions {
            by_asm
                .entry(synonyms.resolve_assembly(raw).to_string())
                .or_default()
                .push(pos);
        }
        for raw in q.biosample_accessions.iter().chain(q.sra_accessions.iter()) {
            by_sample
                .entry(synonyms.resolve_sample(raw).to_string())
                .or_default()
                .push(pos);
        }
        if let Some(ref h) = q.assembly_sha256 {
            by_asm_sha.entry(h.clone()).or_default().push(pos);
        }
        if let Some(ref h) = q.sha256_k31 {
            by_kset_sha.entry(h.clone()).or_default().push(pos);
        }
        if let Some(ref h) = q.fnv64_k31 {
            by_kset_fnv.entry(h.clone()).or_default().push(pos);
        }
    }

    link_bucket(by_asm, REASON_ASM);
    link_bucket(by_sample, REASON_SAMPLE);
    link_bucket(by_asm_sha, REASON_EXACT_ASM);
    link_bucket(by_kset_sha, REASON_EXACT_KSET_SHA);

    // FNV-only fallback when at least one side lacks sha256_k31, verifying
    // no sha256_k31 disagreement and matching n_kmers / sketch_k31.
    for group in by_kset_fnv.values() {
        if group.len() < 2 {
            continue;
        }
        for a_idx in 0..group.len() {
            let pa = group[a_idx];
            let qa = &survivors[pa];
            for &pb in &group[a_idx + 1..] {
                let qb = &survivors[pb];
                if let (Some(sa), Some(sb)) = (&qa.sha256_k31, &qb.sha256_k31)
                    && sa != sb
                {
                    continue;
                }
                if let (Some(na), Some(nb)) = (qa.n_kmers, qb.n_kmers)
                    && na != nb
                {
                    continue;
                }
                if !k31_sketches_agree(
                    qa.sketch_k31.as_deref(),
                    qa.n_kmers,
                    qb.sketch_k31.as_deref(),
                    qb.n_kmers,
                ) {
                    continue;
                }
                uf.union(pa, pb);
                node_reasons[pa] |= REASON_EXACT_KSET_FNV;
                node_reasons[pb] |= REASON_EXACT_KSET_FNV;
            }
        }
    }

    // Fast within-batch genomic near-duplicate links and error-band detection
    // via SketchIndex in bounded chunks so memory stays O(N).
    let mut had_band: Vec<bool> = vec![false; n];
    let sketches: Vec<Vec<u64>> = survivors
        .iter()
        .map(|q| q.sketch_k21.clone().unwrap_or_default())
        .collect();
    let batch_index = if sketches.iter().any(|s| !s.is_empty()) {
        let mut seen_cutoffs: FxHashSet<u64> = FxHashSet::default();
        let mut wb_cutoffs: Vec<f64> = Vec::new();
        for (q, sk) in survivors.iter().zip(sketches.iter()) {
            if !sk.is_empty() {
                let t = q.thresholds_used.near_dup_threshold;
                if seen_cutoffs.insert(t.to_bits()) {
                    wb_cutoffs.push(t);
                }
            }
        }
        Some(build_sketch_index_for_cutoffs(
            sketches,
            k_sketch,
            sketch_size,
            index_hashes,
            wb_cutoffs,
        ))
    } else {
        None
    };
    let batch_index_hashes = batch_index.as_ref().map(SketchIndex::index_hashes);

    if let Some(ref batch_index) = batch_index {
        const WB_CHUNK: usize = 64;
        for start in (0..n).step_by(WB_CHUNK) {
            let end = (start + WB_CHUNK).min(n);
            let chunk_edges: Vec<(usize, Vec<usize>, Vec<usize>)> = (start..end)
                .into_par_iter()
                .map_init(
                    || QueryScratch::new(n),
                    |scratch, pos| {
                        let Some(ref sk) = survivors[pos].sketch_k21 else {
                            return (pos, Vec::new(), Vec::new());
                        };
                        if sk.is_empty() {
                            return (pos, Vec::new(), Vec::new());
                        }
                        let t_a = survivors[pos].thresholds_used.near_dup_threshold;
                        let max_search =
                            search_max_distance(t_a, k_sketch, sketch_size, SKETCH_ERROR_BAND_Z);
                        let mut linked = Vec::new();
                        let mut band = Vec::new();
                        batch_index.for_each_hit_with_scratch(
                            sk,
                            max_search,
                            scratch,
                            |other_pos, dist, shared, seen| {
                                if other_pos <= pos {
                                    return;
                                }
                                let t_b = survivors[other_pos].thresholds_used.near_dup_threshold;
                                let t_min = t_a.min(t_b);
                                let (_, d_lo, d_hi) = mash_distance_band(
                                    shared,
                                    seen,
                                    k_sketch,
                                    SKETCH_ERROR_BAND_Z,
                                    seen == sketch_size,
                                );
                                if (dist == 0.0 && dist <= t_min) || d_hi <= t_min {
                                    linked.push(other_pos);
                                } else if d_lo <= t_min {
                                    band.push(other_pos);
                                }
                            },
                        );
                        (pos, linked, band)
                    },
                )
                .collect();

            for (pos, linked, band) in chunk_edges {
                if !linked.is_empty() {
                    node_reasons[pos] |= REASON_MASH_NEAR_DUP;
                    for other in linked {
                        uf.union(pos, other);
                        node_reasons[other] |= REASON_MASH_NEAR_DUP;
                    }
                }
                if !band.is_empty() {
                    had_band[pos] = true;
                    for other in band {
                        had_band[other] = true;
                    }
                }
            }
        }
    }

    // Group survivors by Union-Find root.
    let mut by_root: FxHashMap<usize, Vec<usize>> = FxHashMap::default();
    let mut reasons_by_root: FxHashMap<usize, u8> = FxHashMap::default();
    for (pos, &mask) in node_reasons.iter().enumerate() {
        let r = uf.find(pos);
        by_root.entry(r).or_default().push(pos);
        *reasons_by_root.entry(r).or_default() |= mask;
    }

    let mut comp_size: FxHashMap<usize, usize> = FxHashMap::default();
    let mut rep_by_root: FxHashMap<usize, usize> = FxHashMap::default();
    let mut raw_components: Vec<(Vec<usize>, Vec<String>)> = Vec::new();
    for (root, mut member_positions) in by_root {
        comp_size.insert(root, member_positions.len());
        if member_positions.len() < 2 {
            rep_by_root.insert(root, member_positions[0]);
            continue;
        }
        member_positions
            .sort_by(|&a, &b| compare_genome_ids(&survivors[a].genome_id, &survivors[b].genome_id));
        rep_by_root.insert(root, member_positions[0]);
        let reasons = reasons_from_mask(reasons_by_root.remove(&root).unwrap_or(0));
        raw_components.push((member_positions, reasons));
    }
    raw_components.sort_by(|a, b| {
        compare_genome_ids(&survivors[a.0[0]].genome_id, &survivors[b.0[0]].genome_id)
    });

    // Only band pairs between distinct connected components mark unresolved
    // within-batch overlap; singleton survivors with had_band are immediately
    // unresolved, while multi-member representatives check for an outside band
    // partner so a component's own dropped duplicate never flags its keeper.
    let mut within_batch_band = vec![false; n];
    if let Some(ref batch_index) = batch_index {
        let mut scratch = QueryScratch::new(n);
        for pos in 0..n {
            if !had_band[pos] {
                continue;
            }
            let root = uf.find(pos);
            if comp_size.get(&root).copied().unwrap_or(1) == 1 {
                within_batch_band[pos] = true;
                continue;
            }
            if rep_by_root.get(&root).copied() != Some(pos) {
                continue;
            }
            let Some(ref sk) = survivors[pos].sketch_k21 else {
                continue;
            };
            if sk.is_empty() {
                continue;
            }
            let t_a = survivors[pos].thresholds_used.near_dup_threshold;
            let max_search = search_max_distance(t_a, k_sketch, sketch_size, SKETCH_ERROR_BAND_Z);
            let mut external_band = false;
            batch_index.for_each_hit_with_scratch(
                sk,
                max_search,
                &mut scratch,
                |other_pos, dist, shared, seen| {
                    if external_band || uf.find(other_pos) == root {
                        return;
                    }
                    let t_b = survivors[other_pos].thresholds_used.near_dup_threshold;
                    let t_min = t_a.min(t_b);
                    let (_, d_lo, d_hi) = mash_distance_band(
                        shared,
                        seen,
                        k_sketch,
                        SKETCH_ERROR_BAND_Z,
                        seen == sketch_size,
                    );
                    if !((dist == 0.0 && dist <= t_min) || d_hi <= t_min) && d_lo <= t_min {
                        external_band = true;
                    }
                },
            );
            within_batch_band[pos] = external_band;
        }
    }

    let mut components = Vec::with_capacity(raw_components.len());
    let mut assignment: FxHashMap<usize, (String, String)> = FxHashMap::default();
    for (idx, (member_positions, edge_reasons)) in raw_components.into_iter().enumerate() {
        let component_id = format!("C{:06}", idx + 1);
        let rep_id = survivors[member_positions[0]].genome_id.clone();
        let members: Vec<String> = member_positions
            .iter()
            .map(|&pos| survivors[pos].genome_id.clone())
            .collect();
        let dropped: Vec<String> = members[1..].to_vec();
        for &pos in &member_positions {
            assignment.insert(pos, (component_id.clone(), rep_id.clone()));
        }
        components.push(BatchComponent {
            component_id,
            representative_id: rep_id,
            members,
            dropped,
            edge_reasons,
        });
    }
    WithinBatchResult {
        components,
        assignment,
        within_batch_band,
        index_hashes: batch_index_hashes,
    }
}

fn hex_bytes(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn write_atomic(path: &Path, bytes: &[u8]) -> Result<()> {
    ensure_parent(path)?;
    let tmp = path.with_extension(format!("part.{}", std::process::id()));
    std::fs::write(&tmp, bytes).with_context(|| format!("write {}", tmp.display()))?;
    std::fs::rename(&tmp, path)
        .with_context(|| format!("rename {} to {}", tmp.display(), path.display()))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::KmerSpace;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    /// Seeded generator of synthetic 12-digit accessions and genome identifiers
    /// in shapes no public database assigns.
    struct SynGen {
        rng: ChaCha8Rng,
    }

    impl SynGen {
        fn new(seed: u64) -> Self {
            SynGen {
                rng: ChaCha8Rng::seed_from_u64(seed),
            }
        }

        fn digits12(&mut self) -> u64 {
            900_000_000_000 + self.rng.random_range(0..99_999_999_999)
        }

        fn genome_id(&mut self, tag: &str) -> String {
            format!("syn_{tag}_{:012}", self.digits12())
        }

        fn acc(&mut self, prefix: &str) -> String {
            format!("{prefix}{:012}", self.digits12())
        }

        fn short_acc(&mut self, prefix: &str) -> String {
            let n: u32 = self.rng.random_range(100..999);
            format!("{prefix}{n}")
        }

        fn asm_pair(&mut self) -> (String, String, String) {
            let core = self.digits12();
            let gca = format!("{}_{core:012}.1", "GCA");
            let gcf = format!("{}_{core:012}.2", "GCF");
            let canon = format!("ASM:{core:012}");
            (gca, gcf, canon)
        }

        fn pmid(&mut self) -> String {
            format!("{:012}", self.digits12())
        }

        fn dna(&mut self, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| b"ACGT"[self.rng.random_range(0..4)])
                .collect()
        }

        fn mutate_exact(&mut self, seq: &[u8], n_subs: usize) -> Vec<u8> {
            let mut out = seq.to_vec();
            let mut used = FxHashSet::default();
            while used.len() < n_subs.min(out.len()) {
                let pos = self.rng.random_range(0..out.len());
                if used.insert(pos) {
                    let cur = out[pos];
                    let alt: Vec<u8> = b"ACGT".iter().copied().filter(|&x| x != cur).collect();
                    out[pos] = alt[self.rng.random_range(0..3)];
                }
            }
            out
        }
    }

    fn write_fasta(dir: &Path, name: &str, contigs: &[&[u8]]) -> PathBuf {
        let path = dir.join(format!("{name}.fna"));
        let mut buf = Vec::new();
        for (i, c) in contigs.iter().enumerate() {
            buf.extend_from_slice(format!(">c{i}\n").as_bytes());
            buf.extend_from_slice(c);
            buf.push(b'\n');
        }
        std::fs::write(&path, buf).unwrap();
        path
    }

    fn write_jsonl_rows(path: &Path, rows: &[Value]) {
        let mut buf = String::new();
        for r in rows {
            buf.push_str(&serde_json::to_string(r).unwrap());
            buf.push('\n');
        }
        std::fs::write(path, buf).unwrap();
    }

    #[test]
    fn accession_normalization_and_genome_id_order_match_r0() {
        // All inputs, genome ids, and accessions in this test are synthetic/made-up.
        let mut g = SynGen::new(1001);
        let (gca, gcf, canon_asm) = g.asm_pair();
        assert_eq!(
            normalize_assembly_token(&gca.to_ascii_lowercase()).as_deref(),
            Some(canon_asm.as_str())
        );
        assert_eq!(
            normalize_assembly_token(&format!("  {gcf}  ")).as_deref(),
            Some(canon_asm.as_str())
        );
        let err_tok = g.acc("ERR");
        let srr_tok = g.acc("SRR");
        let drr_tok = g.acc("DRR");
        let combined = format!(
            "{}, {}; {}  {}",
            err_tok.to_ascii_lowercase(),
            srr_tok.to_ascii_lowercase(),
            drr_tok.to_ascii_lowercase(),
            err_tok
        );
        let mut expected_sra = vec![drr_tok.clone(), err_tok.clone(), srr_tok.clone()];
        expected_sra.sort();
        assert_eq!(normalize_sra_keys(&[combined]), expected_sra);
        assert_eq!(
            normalize_strain(Some("  syn-st\t ALPHA-1  ")).as_deref(),
            Some("SYN-ST ALPHA-1")
        );
        assert_eq!(normalize_strain(Some("N/A")), None);

        // Transitive R0 genome id order on mixed numeric-pair and non-numeric ids.
        let id_a = format!("{}.{}", 900_000_002u64, 10u64);
        let id_b = format!("{}.{}", 900_000_010u64, 2u64);
        let id_c = format!("{}.{}", 900_000_562u64, 20u64);
        let id_d = format!("{}.{}", 900_000_562u64, 100u64);
        let id_e = format!("{}_extra", id_a);
        let id_f = g.genome_id("a");
        let id_g = g.genome_id("b");
        let mut ids = vec![
            id_g.clone(),
            id_d.clone(),
            id_c.clone(),
            id_b.clone(),
            id_f.clone(),
            id_a.clone(),
            id_e.clone(),
        ];
        ids.sort_by(|a, b| compare_genome_ids(a, b));
        assert_eq!(ids, vec![id_a, id_b, id_c, id_d, id_e, id_f, id_g]);
    }

    #[test]
    fn placeholder_forms_are_rejected_before_splitting_and_across_all_fields() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 1, D05 ("UNKNOWN"), and D10 ("BIOPROJECT:NA" placeholder vs malformed).
        let placeholders = [
            "",
            " ",
            "-",
            "--",
            "---",
            ".",
            "..",
            "...",
            "?",
            "??",
            "n/a",
            "N/A",
            "na",
            "NA",
            "n.a.",
            "N.A.",
            "n.d.",
            "nd",
            "nan",
            "none",
            "null",
            "nil",
            "missing",
            "unknown",
            "UNKNOWN",
            "unk",
            "unavailable",
            "not available",
            "Not Applicable",
            "not collected",
            "not determined",
            "not provided",
            "not reported",
            "not specified",
            "no data",
            "not_available",
            "not_applicable",
            "not_collected",
            "not_determined",
            "not_provided",
            "not_reported",
            "not_specified",
            "no_data",
            "tbd",
            "pending",
            "unassigned",
            "unspecified",
            "empty",
            "blank",
            "other",
            "various",
            "mixed",
            "unclassified",
            "undetected",
            "unverified",
        ];
        for ph in placeholders {
            assert!(is_placeholder(ph), "expected placeholder: {ph:?}");
            let v = vec![ph.to_string()];
            assert_eq!(
                normalize_assembly_keys_checked(&v),
                (vec![], 0),
                "asm {ph:?}"
            );
            assert_eq!(
                normalize_biosample_keys_checked(&v),
                (vec![], 0),
                "bio {ph:?}"
            );
            assert_eq!(normalize_sra_keys_checked(&v), (vec![], 0), "sra {ph:?}");
            assert_eq!(
                normalize_bioproject_keys_checked(&v),
                (vec![], 0),
                "bp {ph:?}"
            );
            assert_eq!(normalize_pmid_keys_checked(&v), (vec![], 0), "pmid {ph:?}");
            assert_eq!(normalize_strain(Some(ph)), None, "strain {ph:?}");
            assert_eq!(normalize_subject_id(Some(ph)), None, "subj {ph:?}");
        }
        // D10: BIOPROJECT:NA is a placeholder (ignored, 0 malformed, 0 keys).
        assert_eq!(
            normalize_bioproject_keys_checked(&["BIOPROJECT:NA".into()]),
            (vec![], 0)
        );
        assert_eq!(
            normalize_bioproject_keys_checked(&["BIOPROJECT:not available".into()]),
            (vec![], 0)
        );
        assert_eq!(
            normalize_biosample_keys_checked(&["BIOSAMPLE:not collected".into()]),
            (vec![], 0)
        );

        // End-to-end screen check: two unrelated genomes carrying identical
        // placeholder strings in every field must NEVER merge or share tags.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(1002);
        let ref_fa = dir.path().join("ref_fa");
        let q_fa = dir.path().join("q_fa");
        std::fs::create_dir_all(&ref_fa).unwrap();
        std::fs::create_dir_all(&q_fa).unwrap();

        let mut ref_rows = Vec::new();
        let mut q_rows = Vec::new();
        let test_forms = [
            "not available",
            "not applicable",
            "not collected",
            "not determined",
            "no data",
            "UNKNOWN",
            "?",
            "--",
            "n.a.",
            "not_provided",
        ];
        for (idx, form) in test_forms.iter().enumerate() {
            let rid = g.genome_id(&format!("rph{idx}"));
            let qid = g.genome_id(&format!("qph{idx}"));
            write_fasta(&ref_fa, &rid, &[&g.dna(20_000)]);
            write_fasta(&q_fa, &qid, &[&g.dna(20_000)]);
            let valid_ref_bio = g.acc("SAMN");
            let valid_q_bio = g.acc("SAMN");
            let bp_form = if idx == 0 { "BIOPROJECT:NA" } else { *form };
            ref_rows.push(serde_json::json!({
                "genome_id": rid,
                "species": "Escherichia coli",
                "assembly_accession": form,
                "biosample_accession": format!("{form}; {valid_ref_bio}"),
                "sra_accession": form,
                "bioproject_accession": bp_form,
                "pmid": form,
                "strain": form,
                "subject_id": form,
            }));
            q_rows.push(serde_json::json!({
                "genome_id": qid,
                "species": "Escherichia coli",
                "assembly_accession": form,
                "biosample_accession": format!("{form}; {valid_q_bio}"),
                "sra_accession": form,
                "bioproject_accession": bp_form,
                "pmid": form,
                "strain": form,
                "subject_id": form,
            }));
        }
        let ref_meta = dir.path().join("ref.jsonl");
        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(&ref_meta, &ref_rows);
        write_jsonl_rows(&q_meta, &q_rows);

        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            fasta_dir: Some(ref_fa),
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            query_fasta_dir: Some(q_fa),
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res.summary.funnel.certified_clean, test_forms.len());
        assert_eq!(res.summary.funnel.C4_ref_metadata, 0);
        assert_eq!(res.summary.funnel.SHARED_BIOPROJECT, 0);
        assert_eq!(res.summary.funnel.SHARED_PMID, 0);
        assert_eq!(res.summary.layer_counts.STRAIN_ref_same_species, 0);
    }

    #[test]
    fn strain_only_match_goes_to_unresolved_and_requires_two_word_species() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 2 and D11.
        assert_eq!(normalize_species(Some("Unknown"), None), None);
        assert_eq!(normalize_species(Some("Bacterium"), None), None);
        assert_eq!(normalize_species(Some("Escherichia"), None), None);
        assert_eq!(normalize_species(Some("Escherichia sp."), None), None);
        assert_eq!(normalize_species(Some("Escherichia spp."), None), None);
        assert_eq!(normalize_species(Some("Escherichia sp"), None), None);
        assert_eq!(
            normalize_species(Some("Escherichia coli str. Syn"), None).as_deref(),
            Some("Escherichia coli")
        );

        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(1003);
        let ref_fa = dir.path().join("ref_fa");
        let q_fa = dir.path().join("q_fa");
        std::fs::create_dir_all(&ref_fa).unwrap();
        std::fs::create_dir_all(&q_fa).unwrap();

        let rid_two = g.genome_id("rtwo");
        let rid_one = g.genome_id("rone");
        let qid_two = g.genome_id("qtwo");
        let qid_one = g.genome_id("qone");
        for (d, id) in [
            (&ref_fa, &rid_two),
            (&ref_fa, &rid_one),
            (&q_fa, &qid_two),
            (&q_fa, &qid_one),
        ] {
            write_fasta(d, id, &[&g.dna(25_000)]);
        }

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[
                serde_json::json!({
                    "genome_id": rid_two,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "strain": "SYN-SHARED-STRAIN"
                }),
                serde_json::json!({
                    "genome_id": rid_one,
                    "species": "Bacterium",
                    "biosample_accession": g.acc("SAMN"),
                    "strain": "SYN-ONEWORD-STRAIN"
                }),
            ],
        );
        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({
                    "genome_id": qid_two,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "strain": "  syn-shared-strain  "
                }),
                serde_json::json!({
                    "genome_id": qid_one,
                    "species": "Bacterium",
                    "biosample_accession": g.acc("SAMN"),
                    "strain": "SYN-ONEWORD-STRAIN"
                }),
            ],
        );

        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            fasta_dir: Some(ref_fa),
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            query_fasta_dir: Some(q_fa),
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();
        // Two-word species strain-only match -> UNRESOLVED_OVERLAP, NOT C4!
        assert_eq!(
            by_id[qid_two.as_str()].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id[qid_two.as_str()]
                .unresolved_reasons
                .contains(&"strain_only_reference_match".to_string())
        );
        assert_eq!(res.summary.funnel.C4_ref_metadata, 0);
        // One-word species -> NO strain match at all -> CertifiedClean!
        assert_eq!(
            by_id[qid_one.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert!(
            by_id[qid_one.as_str()]
                .ref_matches
                .strain_same_species
                .is_empty()
        );
    }

    #[test]
    fn accession_shape_validation_rejects_and_counts_malformed_tokens() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 3: bare numbers, short numbers, and cross-field prefixes.
        let mut g = SynGen::new(1004);
        let bare = format!("{}", g.digits12());
        let short_samn = g.short_acc("SAMN");
        let short_err = g.short_acc("ERR");
        let short_gca = format!("{}_{}", "GCA", g.rng.random_range(1000..9999));
        let valid_prj = g.acc("PRJNA");
        let valid_srp = g.acc("SRP");
        let valid_samn = g.acc("SAMN");
        let valid_err = g.acc("ERR");
        let (valid_gca, _, canon_asm) = g.asm_pair();

        // Bare number, short number, and wrong-field prefixes must be rejected and counted.
        let (asm_ok, asm_bad) = normalize_assembly_keys_checked(&[
            bare.clone(),
            short_gca.clone(),
            valid_samn.clone(),
            valid_gca.clone(),
        ]);
        assert_eq!(asm_ok, vec![canon_asm]);
        assert_eq!(asm_bad, 3);

        let (bio_ok, bio_bad) = normalize_biosample_keys_checked(&[
            bare.clone(),
            short_samn.clone(),
            valid_prj.clone(),
            valid_err.clone(),
            valid_samn.clone(),
        ]);
        assert_eq!(bio_ok, vec![valid_samn.clone()]);
        assert_eq!(bio_bad, 4);

        // Project/study in run/sra field MUST be rejected!
        let (sra_ok, sra_bad) = normalize_sra_keys_checked(&[
            bare.clone(),
            short_err.clone(),
            valid_prj.clone(),
            valid_srp.clone(),
            valid_samn.clone(),
            valid_err.clone(),
        ]);
        assert_eq!(sra_ok, vec![valid_err.clone()]);
        assert_eq!(sra_bad, 5);

        let (bp_ok, bp_bad) = normalize_bioproject_keys_checked(&[
            bare.clone(),
            g.short_acc("PRJ"),
            valid_err.clone(),
            valid_prj.clone(),
        ]);
        assert_eq!(bp_ok, vec![valid_prj.clone()]);
        assert_eq!(bp_bad, 3);

        // End-to-end: look-alike bare/short/cross-field tokens never merge records
        // and are counted in manifest + summary malformed_accessions.
        let dir = tempfile::tempdir().unwrap();
        let ref_fa = dir.path().join("ref_fa");
        let q_fa = dir.path().join("q_fa");
        std::fs::create_dir_all(&ref_fa).unwrap();
        std::fs::create_dir_all(&q_fa).unwrap();
        let rid = g.genome_id("rmal");
        let qid = g.genome_id("qmal");
        write_fasta(&ref_fa, &rid, &[&g.dna(20_000)]);
        write_fasta(&q_fa, &qid, &[&g.dna(20_000)]);

        let ref_meta = dir.path().join("ref.jsonl");
        let q_meta = dir.path().join("q.jsonl");
        let make_row = |id: &str, valid_bio: String| {
            serde_json::json!({
                "genome_id": id,
                "species": "Escherichia coli",
                "assembly_accession": short_gca,
                "biosample_accession": format!("{bare}; {short_samn}; {valid_bio}"),
                "sra_accession": format!("{valid_prj}; {valid_srp}; {short_err}"),
            })
        };
        write_jsonl_rows(&ref_meta, &[make_row(&rid, g.acc("SAMN"))]);
        write_jsonl_rows(&q_meta, &[make_row(&qid, g.acc("SAMN"))]);

        let idx_dir = dir.path().join("idx");
        let manifest = build_index(&IndexConfig {
            metadata: vec![ref_meta],
            fasta_dir: Some(ref_fa),
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(manifest.counts.malformed_accessions.assembly, 1);
        assert_eq!(manifest.counts.malformed_accessions.biosample, 2);
        assert_eq!(manifest.counts.malformed_accessions.sra, 3);
        assert_eq!(manifest.counts.malformed_accessions.total, 6);

        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            query_fasta_dir: Some(q_fa),
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        assert_eq!(decisions[0].disposition, Disposition::CertifiedClean);
        assert_eq!(res.summary.malformed_query_accessions.total, 6);
        assert_eq!(res.summary.malformed_query_accessions.sra, 3);
    }

    #[test]
    fn digest_only_queries_never_certify_clean_but_exact_digests_still_exclude() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 4, D27 (empty sketch), and D31 (fnv64_k31 + n_kmers check).
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(1005);
        let ref_fa = dir.path().join("ref_fa");
        std::fs::create_dir_all(&ref_fa).unwrap();
        let rid = g.genome_id("rdig");
        let ref_seq = g.dna(30_000);
        let ref_path = write_fasta(&ref_fa, &rid, &[&ref_seq]);
        let ref_fp = kset::fingerprint_fasta(&ref_path, 31, 21, 1000).unwrap();

        // Build 4 distinct 2-SNP near copies of ref_seq so the 4 digest-only
        // queries do not collapse with one another in within-batch Stage 5.
        let near_fps: Vec<FastaFingerprint> = (0..4)
            .map(|i| {
                let s = g.mutate_exact(&ref_seq, 2);
                let p = write_fasta(dir.path(), &format!("tmp_near_{i}"), &[&s]);
                let fp = kset::fingerprint_fasta(&p, 31, 21, 1000).unwrap();
                assert_ne!(fp.assembly_sha256, ref_fp.assembly_sha256);
                assert_ne!(fp.sha256_k31, ref_fp.sha256_k31);
                fp
            })
            .collect();

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": rid,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            fasta_dir: Some(ref_fa),
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        // 4 digest-only non-matching near-copy forms -> ALL must go to UNRESOLVED_OVERLAP.
        let q_asm_only = g.genome_id("qasm");
        let q_sha_only = g.genome_id("qsha");
        let q_both_dig = g.genome_id("qboth");
        let q_fnv_only = g.genome_id("qfnv");
        let q_empty_sk = g.genome_id("qempty");
        // Exact digest-only matches -> STILL excluded as EXACT_ASSEMBLY / EXACT_KSET!
        let q_exact_asm = g.genome_id("qexasm");
        let q_exact_fnv = g.genome_id("qexfnv");
        let q_bad_nkmers = g.genome_id("qbadnk");

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({
                    "genome_id": q_asm_only,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "assembly_sha256": near_fps[0].assembly_sha256,
                }),
                serde_json::json!({
                    "genome_id": q_sha_only,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sha256_k31": near_fps[1].sha256_k31,
                }),
                serde_json::json!({
                    "genome_id": q_both_dig,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "assembly_sha256": near_fps[2].assembly_sha256,
                    "sha256_k31": near_fps[2].sha256_k31,
                }),
                serde_json::json!({
                    "genome_id": q_fnv_only,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": near_fps[3].fnv64_k31,
                    "n_kmers": near_fps[3].n_kmers,
                }),
                serde_json::json!({
                    "genome_id": q_empty_sk,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": [],
                }),
                serde_json::json!({
                    "genome_id": q_exact_asm,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "assembly_sha256": ref_fp.assembly_sha256,
                }),
                serde_json::json!({
                    "genome_id": q_exact_fnv,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": ref_fp.fnv64_k31,
                    "n_kmers": ref_fp.n_kmers,
                }),
                serde_json::json!({
                    "genome_id": q_bad_nkmers,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": ref_fp.fnv64_k31,
                    "n_kmers": ref_fp.n_kmers + 1,
                }),
            ],
        );

        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();
        for qid in [
            &q_asm_only,
            &q_sha_only,
            &q_both_dig,
            &q_fnv_only,
            &q_empty_sk,
            &q_bad_nkmers,
        ] {
            assert_eq!(
                by_id[qid.as_str()].disposition,
                Disposition::ExcludedUnresolvedOverlap,
                "{qid} must not certify clean"
            );
            assert!(
                by_id[qid.as_str()]
                    .unresolved_reasons
                    .contains(&"missing_sequence_fingerprint".to_string())
            );
        }
        assert_eq!(
            by_id[q_exact_asm.as_str()].disposition,
            Disposition::ExcludedExactAssembly
        );
        assert_eq!(
            by_id[q_exact_fnv.as_str()].disposition,
            Disposition::ExcludedExactKset
        );
        assert!(
            by_id[q_bad_nkmers.as_str()]
                .ref_matches
                .exact_kset
                .is_empty()
        );
        assert_eq!(res.summary.funnel.certified_clean, 0);
    }

    #[test]
    fn path_containment_refuses_all_five_routes_and_symlink_escapes() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 5: all 5 closed-set routes plus symlink escapes on index and screen.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(1006);

        let sealed_dir = dir.path().join("sealed");
        let ref_fa = dir.path().join("ref_fa");
        let q_fa = dir.path().join("q_fa");
        let q_sk = dir.path().join("q_sk");
        for d in [&sealed_dir, &ref_fa, &q_fa, &q_sk] {
            std::fs::create_dir_all(d).unwrap();
        }
        let sealed_fna = write_fasta(&sealed_dir, "closed_secret", &[&g.dna(5_000)]);
        let sealed_sk_path = sealed_dir.join("closed_secret.json");
        std::fs::write(&sealed_sk_path, b"{\"not_opened\":true}").unwrap();

        // Build a valid minimal reference index.
        let rid = g.genome_id("rbase");
        write_fasta(&ref_fa, &rid, &[&g.dna(5_000)]);
        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": rid,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            fasta_dir: Some(ref_fa.clone()),
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        // Route 1: query with absolute fasta_path (both with and without --query-fasta-dir).
        let q1 = dir.path().join("q1.jsonl");
        write_jsonl_rows(
            &q1,
            &[serde_json::json!({
                "genome_id": g.genome_id("r1"),
                "fasta_path": sealed_fna.to_str().unwrap(),
            })],
        );
        assert!(
            screen(&ScreenConfig {
                references: vec![idx_dir.clone()],
                query: q1.clone(),
                query_fasta_dir: Some(q_fa.clone()),
                out_dir: dir.path().join("out1a"),
                ..Default::default()
            })
            .is_err()
        );
        assert!(
            screen(&ScreenConfig {
                references: vec![idx_dir.clone()],
                query: q1,
                query_fasta_dir: None,
                out_dir: dir.path().join("out1b"),
                ..Default::default()
            })
            .is_err()
        );

        // Route 2: query fasta_path with ../ traversal.
        let q2 = dir.path().join("q2.jsonl");
        write_jsonl_rows(
            &q2,
            &[serde_json::json!({
                "genome_id": g.genome_id("r2"),
                "fasta_path": "../sealed/closed_secret.fna",
            })],
        );
        assert!(
            screen(&ScreenConfig {
                references: vec![idx_dir.clone()],
                query: q2,
                query_fasta_dir: Some(q_fa.clone()),
                out_dir: dir.path().join("out2"),
                ..Default::default()
            })
            .is_err()
        );

        // Route 3: query genome_id with ../ (FASTA route).
        let q3 = dir.path().join("q3.jsonl");
        write_jsonl_rows(
            &q3,
            &[serde_json::json!({
                "genome_id": "../sealed/closed_secret",
            })],
        );
        assert!(
            screen(&ScreenConfig {
                references: vec![idx_dir.clone()],
                query: q3,
                query_fasta_dir: Some(q_fa.clone()),
                out_dir: dir.path().join("out3"),
                ..Default::default()
            })
            .is_err()
        );

        // Route 4: query sketch lookup by genome_id with ../ traversal.
        let q4 = dir.path().join("q4.jsonl");
        write_jsonl_rows(
            &q4,
            &[serde_json::json!({
                "genome_id": "../sealed/closed_secret",
            })],
        );
        let err4 = screen(&ScreenConfig {
            references: vec![idx_dir.clone()],
            query: q4,
            query_sketches_dir: Some(q_sk.clone()),
            out_dir: dir.path().join("out4"),
            ..Default::default()
        })
        .err()
        .unwrap();
        assert!(
            format!("{err4:#}").contains("unsafe genome_id"),
            "route 4 must refuse before opening: {err4:#}"
        );

        // Route 5: grm dedup index with absolute fasta_path and ../ fasta_path.
        let idx_abs_meta = dir.path().join("idx_abs.jsonl");
        write_jsonl_rows(
            &idx_abs_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("iabs"),
                "fasta_path": sealed_fna.to_str().unwrap(),
            })],
        );
        assert!(
            build_index(&IndexConfig {
                metadata: vec![idx_abs_meta],
                fasta_dir: Some(ref_fa.clone()),
                out_dir: dir.path().join("idx_out_abs"),
                ..Default::default()
            })
            .is_err()
        );
        let idx_rel_meta = dir.path().join("idx_rel.jsonl");
        write_jsonl_rows(
            &idx_rel_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("irel"),
                "fasta_path": "../sealed/closed_secret.fna",
            })],
        );
        assert!(
            build_index(&IndexConfig {
                metadata: vec![idx_rel_meta],
                fasta_dir: Some(ref_fa.clone()),
                out_dir: dir.path().join("idx_out_rel"),
                ..Default::default()
            })
            .is_err()
        );
        // Relative explicit fasta_path without --fasta-dir must also be refused.
        let idx_nodir_meta = dir.path().join("idx_nodir.jsonl");
        write_jsonl_rows(
            &idx_nodir_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("inodir"),
                "fasta_path": "closed_secret.fna",
            })],
        );
        assert!(
            build_index(&IndexConfig {
                metadata: vec![idx_nodir_meta],
                fasta_dir: None,
                out_dir: dir.path().join("idx_out_nodir"),
                ..Default::default()
            })
            .is_err()
        );

        // Route 6: symlink inside allowed directory pointing outside (index + screen).
        #[cfg(unix)]
        {
            let q_link_id = g.genome_id("qlink");
            std::os::unix::fs::symlink(&sealed_fna, q_fa.join(format!("{q_link_id}.fna"))).unwrap();
            let q6 = dir.path().join("q6.jsonl");
            write_jsonl_rows(&q6, &[serde_json::json!({ "genome_id": q_link_id })]);
            assert!(
                screen(&ScreenConfig {
                    references: vec![idx_dir.clone()],
                    query: q6,
                    query_fasta_dir: Some(q_fa.clone()),
                    out_dir: dir.path().join("out6"),
                    ..Default::default()
                })
                .is_err()
            );

            let r_link_id = g.genome_id("rlink");
            std::os::unix::fs::symlink(&sealed_fna, ref_fa.join(format!("{r_link_id}.fna")))
                .unwrap();
            let r6 = dir.path().join("r6.jsonl");
            write_jsonl_rows(&r6, &[serde_json::json!({ "genome_id": r_link_id })]);
            assert!(
                build_index(&IndexConfig {
                    metadata: vec![r6],
                    fasta_dir: Some(ref_fa.clone()),
                    out_dir: dir.path().join("idx_out_link"),
                    ..Default::default()
                })
                .is_err()
            );

            let sk_link_id = g.genome_id("sklink");
            std::os::unix::fs::symlink(&sealed_sk_path, q_sk.join(format!("{sk_link_id}.json")))
                .unwrap();
            let q6sk = dir.path().join("q6sk.jsonl");
            write_jsonl_rows(&q6sk, &[serde_json::json!({ "genome_id": sk_link_id })]);
            assert!(
                screen(&ScreenConfig {
                    references: vec![idx_dir],
                    query: q6sk,
                    query_sketches_dir: Some(q_sk),
                    out_dir: dir.path().join("out6sk"),
                    ..Default::default()
                })
                .is_err()
            );
        }
    }

    #[test]
    fn synonym_map_resolves_transitive_aliases_and_infers_two_column_domains() {
        // All inputs, genome ids, and accessions in this test are synthetic/made-up.
        // Covers D13 (prefix canonical rank), D16 (study prefix inference), D17 (assembly prefix inference).
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(1007);
        let samea = g.acc("SAMEA");
        let ers = g.acc("ERS");
        let err = g.acc("ERR");
        let samn = g.acc("SAMN");
        let srs = g.acc("SRS");
        let prjeb = g.acc("PRJEB");
        let erp = g.acc("ERP");
        let (gca_a, _, canon_a) = g.asm_pair();
        let (gca_b, _, canon_b) = g.asm_pair();

        // 3-column TSV + 2-column TSV (no kind column) testing domain inference (D16, D17).
        let tsv3 = dir.path().join("aliases3.tsv");
        std::fs::write(
            &tsv3,
            format!(
                "kind\taccession_a\taccession_b\n\
                 sample\t{samea}\t{ers}\n\
                 run_to_sample\t{err}\t{ers}\n\
                 sample\t{samn}\t{srs}\n"
            ),
        )
        .unwrap();
        let tsv2 = dir.path().join("aliases2.tsv");
        std::fs::write(&tsv2, format!("{prjeb}\t{erp}\n{gca_a}\t{gca_b}\n")).unwrap();

        let (map, receipt) = SynonymMap::load(&[tsv3, tsv2]).unwrap();
        assert!(receipt.is_some());
        assert_eq!(map.pair_count(), 5);
        // D13: SAM*/PRJ*/ASM: prefixes must outrank ERS/SRS/ERP even though "ERS" < "SAMEA" lexically!
        assert_eq!(map.resolve_sample(&ers), samea);
        assert_eq!(map.resolve_sample(&err), samea);
        assert_eq!(map.resolve_sample(&srs), samn);
        // D16: 2-column study pair inferred into Study domain, PRJ* outranks ERP.
        assert_eq!(map.resolve_study(&erp), prjeb);
        // D17: 2-column assembly pair inferred into Assembly domain.
        assert_eq!(
            map.resolve_assembly(&canon_a),
            map.resolve_assembly(&canon_b)
        );
        assert!(map.resolve_assembly(&canon_a).starts_with("ASM:"));
    }

    #[test]
    fn sketch_index_matches_brute_force_and_pins_boundary_conditions() {
        // All inputs and sequences in this test are synthetic/made-up.
        // Covers D03, D19, D20, D21, D25, D26.
        let mut g = SynGen::new(1008);
        let space = KmerSpace::new(21);
        let sketch_of = |seq: &[u8]| -> Vec<u64> {
            let mut vals = Vec::new();
            space.for_each_canonical(seq, |x| vals.push(space.mix(x)));
            vals.sort_unstable();
            vals.dedup();
            vals.truncate(1000);
            vals
        };

        let root_a = g.dna(100_000);
        let root_b = g.dna(100_000);
        let tiny = g.dna(60); // shorter than index_hashes=64
        let refs = vec![
            sketch_of(&root_a),
            sketch_of(&g.mutate_exact(&root_a, 20)),
            sketch_of(&g.mutate_exact(&root_a, 80)),
            sketch_of(&g.mutate_exact(&root_a, 400)),
            sketch_of(&root_b),
            sketch_of(&tiny),
        ];
        let queries = vec![
            sketch_of(&root_a),
            sketch_of(&g.mutate_exact(&root_a, 30)),
            sketch_of(&g.mutate_exact(&root_b, 50)),
            sketch_of(&tiny),
        ];

        let index = SketchIndex::build(refs.clone(), 21, 1000, 64);
        for d_max in [0.0, 0.0002, 0.0005, 0.001, 0.01, 1.0] {
            for q in &queries {
                let got = index.query(q, d_max);
                let mut want: Vec<(usize, f64)> = refs
                    .iter()
                    .enumerate()
                    .filter_map(|(i, r)| {
                        let d = cluster::mash_distance(cluster::jaccard(q, r, 1000), 21);
                        (d <= d_max).then_some((i, d))
                    })
                    .collect();
                want.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
                assert_eq!(got, want, "d_max={d_max}");
            }
        }

        // D20 & D26: distance 0.0 at cut-off 0.0 and 0.0002 must return the identical ref.
        let id_hits_0 = index.query(&refs[0], 0.0);
        assert_eq!(id_hits_0.len(), 1);
        assert_eq!(id_hits_0[0].0, 0);
        assert_eq!(id_hits_0[0].1, 0.0);
        assert!(!index.query(&refs[0], 0.0002).is_empty());

        // D21: disjoint sketches at d == 1.0 with max_distance == 1.0 must be returned (<= not <).
        let disjoint_a: Vec<u64> = (1..=1000).map(|x| x * 2).collect();
        let disjoint_b: Vec<u64> = (1..=1000).map(|x| x * 2 + 1).collect();
        let disj_idx = SketchIndex::build(vec![disjoint_a], 21, 1000, 64);
        let disj_hits = disj_idx.query(&disjoint_b, 1.0);
        assert_eq!(disj_hits, vec![(0, 1.0)]);

        // D19 & D03: 8 changed lowest hashes (992/1000 shared, d ~ 0.00019) must be found
        // when index_hashes == 64 (would miss if index_hashes were capped at 2 or lowered to 8).
        let base_sk: Vec<u64> = (100..1100).map(|x| x * 10).collect();
        let mut shifted8 = base_sk.clone();
        for (i, slot) in shifted8.iter_mut().enumerate().take(8) {
            *slot = (i as u64) * 10 + 1;
        }
        shifted8.sort_unstable();
        let idx64 = SketchIndex::build(vec![base_sk.clone()], 21, 1000, DEFAULT_INDEX_HASHES);
        let hits8 = idx64.query(&shifted8, 0.0005);
        assert_eq!(hits8.len(), 1, "8 changed lowest hashes must be found");

        // D25: pin exact `count == min_hits` retention on the postings path
        // (max_distance = 0.001, b = 64, m_max = 40 -> min_hits = 24) and
        // full-scan retention when max_distance = 0.01 exceeds b = 64.
        let mut ref_d25_post: Vec<u64> = (1..=40).map(|x| x * 2).collect();
        for x in 1000..1960 {
            ref_d25_post.push(x);
        }
        assert_eq!(ref_d25_post.len(), 1000);
        let mut qry_d25_post: Vec<u64> = (1000..1960).collect();
        for x in 5000..5040 {
            qry_d25_post.push(x);
        }
        assert_eq!(qry_d25_post.len(), 1000);
        let idx_d25_post = SketchIndex::build(vec![ref_d25_post], 21, 1000, 64);
        assert_eq!(
            idx_d25_post.query(&qry_d25_post, 0.001).len(),
            1,
            "count == min_hits (24) on postings path must be retained"
        );

        let mut ref_d25: Vec<u64> = (1..=63).map(|x| x * 2).collect();
        ref_d25.push(1000);
        for x in 1001..1937 {
            ref_d25.push(x);
        }
        assert_eq!(ref_d25.len(), 1000);
        let mut qry_d25: Vec<u64> = (1..=63).map(|x| x * 2 + 1).collect();
        qry_d25.push(1000);
        for x in 1001..1937 {
            qry_d25.push(x);
        }
        assert_eq!(qry_d25.len(), 1000);
        let idx_d25 = SketchIndex::build(vec![ref_d25], 21, 1000, 64);
        let hits_d25 = idx_d25.query(&qry_d25, 0.01);
        assert_eq!(
            hits_d25.len(),
            1,
            "pair sharing 1 hash in [..64] at max_distance=0.01 must be retained"
        );
    }

    #[test]
    fn sketch_error_band_routes_boundary_pairs_to_unresolved_and_preserves_zero_cutoff() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 7, D02, D03, D33, and search_max_distance zero-false-negative invariant.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(1009);
        let ref_fa = dir.path().join("ref_fa");
        let q_fa = dir.path().join("q_fa");
        std::fs::create_dir_all(&ref_fa).unwrap();
        std::fs::create_dir_all(&q_fa).unwrap();

        let rid = g.genome_id("rband");
        let base_seq = g.dna(100_000);
        let ref_path = write_fasta(&ref_fa, &rid, &[&base_seq]);
        let ref_fp = kset::fingerprint_fasta(&ref_path, 31, 21, 1000).unwrap();

        // Construct sketches directly for exact, deterministic boundary control:
        // - q_zero: identical sketch (0 mismatches, d=0.0) -> NEAR_DUP even at t_near=0.0 (D33!)
        // - q_near_band: 22 mismatches out of 1000 (d=0.000533, straddles t_near=0.0005) -> UNRESOLVED_OVERLAP
        // - q_close_band_above: 45 mismatches out of 1000 (d=0.00111, ABOVE t_close=0.0010 but d_lo <= 0.0010!)
        //   -> tests expanded search_max_distance AND UNRESOLVED_OVERLAP!
        // - q_distant_d02: 190 mismatches out of 1000 (d~0.0050, far above 0.001 band, well below 0.01!)
        //   -> CertifiedClean with NO close_relative under default 0.001; kills D02 (0.001 -> 0.01)!
        // - q_shifted8_d03: 8 lowest hashes changed (992/1000 shared, d~0.000191) -> NOT clean under b=64; kills D03!
        let mut sk_near_band = ref_fp.sketch_k21.clone();
        for i in 0..22 {
            sk_near_band[999 - i] = u64::MAX - 10_000 - i as u64;
        }
        sk_near_band.sort_unstable();

        let mut sk_close_band = ref_fp.sketch_k21.clone();
        for i in 0..45 {
            sk_close_band[999 - i] = u64::MAX - 20_000 - i as u64;
        }
        sk_close_band.sort_unstable();

        let mut sk_distant_d02 = ref_fp.sketch_k21.clone();
        for i in 0..190 {
            sk_distant_d02[999 - i] = u64::MAX - 30_000 - i as u64;
        }
        sk_distant_d02.sort_unstable();

        let mut sk_shifted8 = ref_fp.sketch_k21.clone();
        for (i, slot) in sk_shifted8.iter_mut().enumerate().take(8) {
            *slot = i as u64 + 1;
        }
        sk_shifted8.sort_unstable();

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": rid,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": ref_fp.sketch_k21,
            })],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_near_band_id = g.genome_id("qnb");
        let q_close_band_id = g.genome_id("qcb");
        let q_distant_id = g.genome_id("qd02");
        let q_shifted8_id = g.genome_id("qd03");
        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({
                    "genome_id": q_near_band_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_near_band,
                }),
                serde_json::json!({
                    "genome_id": q_close_band_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_close_band,
                }),
                serde_json::json!({
                    "genome_id": q_distant_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_distant_d02,
                }),
                serde_json::json!({
                    "genome_id": q_shifted8_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_shifted8,
                }),
            ],
        );

        let res = screen(&ScreenConfig {
            references: vec![idx_dir.clone()],
            query: q_meta,
            out_dir: dir.path().join("out_default"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();

        assert_eq!(
            by_id[q_near_band_id.as_str()].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id[q_near_band_id.as_str()]
                .unresolved_reasons
                .contains(&"near_dup_cutoff_error_band".to_string())
        );

        assert_eq!(
            by_id[q_close_band_id.as_str()].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id[q_close_band_id.as_str()]
                .unresolved_reasons
                .contains(&"close_relative_cutoff_error_band".to_string())
        );
        // Verify point estimate was actually > 0.001 yet caught by expanded search radius!
        assert!(
            by_id[q_close_band_id.as_str()]
                .nearest_ref_distance
                .unwrap()
                > 0.001
        );

        // Kills D02: at default close_relative=0.001, d~0.005 is CertifiedClean with NO close tag.
        assert_eq!(
            by_id[q_distant_id.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert!(
            by_id[q_distant_id.as_str()]
                .ref_matches
                .close_relative
                .is_empty()
        );
        assert!(
            by_id[q_distant_id.as_str()]
                .ref_matches
                .cutoff_band
                .is_empty()
        );
        assert!(
            !by_id[q_distant_id.as_str()]
                .review_tags
                .contains(&"CLOSE_RELATIVE".to_string())
        );

        // Kills D03: 8 changed lowest hashes must NOT escape as CertifiedClean.
        assert_ne!(
            by_id[q_shifted8_id.as_str()].disposition,
            Disposition::CertifiedClean
        );

        // Kills D33: distance-0 copy at cut-off near_dup=0.0, close=0.001 must be ExcludedMashNearDup!
        let q_zero_id = g.genome_id("qzero");
        let q_zero_meta = dir.path().join("q_zero.jsonl");
        write_jsonl_rows(
            &q_zero_meta,
            &[serde_json::json!({
                "genome_id": q_zero_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": ref_fp.sketch_k21,
            })],
        );
        let res_zero = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_zero_meta,
            fallback_near_dup: 0.0,
            fallback_close_relative: 0.001,
            out_dir: dir.path().join("out_zero"),
            ..Default::default()
        })
        .unwrap();
        let decisions_zero = read_decisions(&res_zero.decisions_path).unwrap();
        assert_eq!(
            decisions_zero[0].disposition,
            Disposition::ExcludedMashNearDup
        );
    }

    #[test]
    fn end_to_end_index_and_screen_enforces_all_layers_and_funnel_gates() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(777);
        let ref_fasta_dir = dir.path().join("ref_fasta");
        let query_fasta_dir = dir.path().join("query_fasta");
        std::fs::create_dir_all(&ref_fasta_dir).unwrap();
        std::fs::create_dir_all(&query_fasta_dir).unwrap();

        let id_r1 = g.genome_id("r1");
        let id_r2 = g.genome_id("r2");
        let id_r3 = g.genome_id("r3");
        let id_r4 = g.genome_id("r4");
        let seq_r1 = g.dna(80_000);
        let seq_r2 = g.dna(80_000);
        let seq_r3 = g.dna(80_000);
        let seq_r4 = g.dna(80_000);
        write_fasta(&ref_fasta_dir, &id_r1, &[&seq_r1]);
        write_fasta(&ref_fasta_dir, &id_r2, &[&seq_r2]);
        write_fasta(&ref_fasta_dir, &id_r3, &[&seq_r3]);
        write_fasta(&ref_fasta_dir, &id_r4, &[&seq_r4]);

        let samea_r1 = g.acc("SAMEA");
        let ers_r1 = g.acc("ERS");
        let err_r1 = g.acc("ERR");
        let (gca_r1, gcf_r1, _) = g.asm_pair();
        let prjeb_r1 = g.acc("PRJEB");
        let erp_r1 = g.acc("ERP");
        let pmid_r1 = g.pmid();
        let (gca_r3, _, _) = g.asm_pair();

        let genomes_jsonl = dir.path().join("genomes.jsonl");
        write_jsonl_rows(
            &genomes_jsonl,
            &[
                serde_json::json!({
                    "genome_id": id_r1,
                    "species": "Escherichia coli",
                    "biosample_accession": samea_r1,
                    "assembly_accession": gca_r1,
                }),
                serde_json::json!({
                    "genome_id": id_r2,
                    "species": "Escherichia coli",
                }),
                serde_json::json!({
                    "genome_id": id_r3,
                    "species": "Mycobacterium tuberculosis",
                    "biosample_accession": g.acc("SAMN"),
                    "assembly_accession": gca_r3,
                }),
                serde_json::json!({
                    "genome_id": id_r4,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                }),
            ],
        );
        let genomes_sha_before = sha256(&std::fs::read(&genomes_jsonl).unwrap());

        let prov_jsonl = dir.path().join("genome_provenance.jsonl");
        write_jsonl_rows(
            &prov_jsonl,
            &[
                serde_json::json!({
                    "genome_id": id_r1,
                    "bioproject_accession": prjeb_r1,
                    "pmid": pmid_r1,
                    "subject_id": "SYN_PAT_REF",
                }),
                serde_json::json!({
                    "genome_id": id_r4,
                    "strain": "SYN-REF-4",
                }),
            ],
        );

        let ref_index_dir = dir.path().join("ref_index");
        let manifest = build_index(&IndexConfig {
            metadata: vec![genomes_jsonl.clone()],
            provenance: Some(prov_jsonl),
            fasta_dir: Some(ref_fasta_dir),
            source_label: "syn-dev".to_string(),
            out_dir: ref_index_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(manifest.schema, INDEX_SCHEMA);
        assert_eq!(manifest.sealed_set_status, SEALED_SET_STATUS);
        assert_eq!(manifest.counts.records, 4);
        assert_eq!(manifest.counts.accession_gap, 1);
        assert_eq!(
            sha256(&std::fs::read(&genomes_jsonl).unwrap()),
            genomes_sha_before
        );

        let syn_path = dir.path().join("synonyms.tsv");
        std::fs::write(
            &syn_path,
            format!(
                "kind\taccession_a\taccession_b\n\
                 sample\t{samea_r1}\t{ers_r1}\n\
                 run_to_sample\t{err_r1}\t{ers_r1}\n\
                 study\t{prjeb_r1}\t{erp_r1}\n"
            ),
        )
        .unwrap();

        // Species-specific thresholds with wide enough bands for 1,000-hash resolution:
        // default near_dup=0.0015 / close=0.0040; E. coli near_dup=0.0005 / close=0.0035;
        // Mtb tighter near_dup=0.0001 / close=0.0030.
        let thresh_path = dir.path().join("thresholds.json");
        std::fs::write(
            &thresh_path,
            r#"{
                "schema": "grm-dedup-thresholds-v1",
                "default": {"near_dup_threshold": 0.0015, "close_relative_threshold": 0.0040},
                "species": {
                    "escherichia_coli": {"near_dup_threshold": 0.0005, "close_relative_threshold": 0.0035},
                    "mycobacterium_tuberculosis": {"near_dup_threshold": 0.0001, "close_relative_threshold": 0.0030}
                }
            }"#,
        )
        .unwrap();

        let seq_clean_1 = g.dna(80_000);
        let seq_clean_2 = g.dna(80_000);
        let seq_clean_3 = g.dna(80_000);
        let seq_strain = g.dna(80_000);
        let seq_wb_a = g.dna(80_000);
        let seq_near_r1 = g.mutate_exact(&seq_r1, 2); // ~0.000025 -> clear NEAR_DUP (d_hi <= 0.0005)
        let seq_close_r1 = g.mutate_exact(&seq_r1, 140); // ~0.00175 -> clear CLOSE_RELATIVE in (0.0005, 0.0035]
        let seq_close_r1_b = g.mutate_exact(&seq_r1, 140); // distinct from seq_close_r1
        let seq_close_r2 = g.mutate_exact(&seq_r2, 140); // close to unaccessioned r2 -> UNRESOLVED_OVERLAP
        let seq_mtb_close = g.mutate_exact(&seq_r3, 100); // ~0.00125 -> clear CLOSE_RELATIVE under Mtb 0.0001..0.0030
        let seq_pat_ref = g.dna(80_000);

        let q_d1 = g.genome_id("qd1");
        let q_d2_alias = g.genome_id("qd2");
        let q_strain = g.genome_id("qstr");
        let q_exact_asm = g.genome_id("qexasm");
        let q_exact_kset = g.genome_id("qexkset");
        let q_near_dup = g.genome_id("qnear");
        let q_close_clean = g.genome_id("qclclean");
        let q_close_unres_qgap = g.genome_id("qclqgap");
        let q_close_unres_rgap = g.genome_id("qclrgap");
        let q_missing_fasta = g.genome_id("qnofa");
        let q_study_tag = g.genome_id("qstudy");
        // Guarantee deterministic ordering q_wb_1 < q_wb_2.
        let q_wb_1 = format!("syn_wb_a_{:012}", g.digits12());
        let q_wb_2 = format!("syn_wb_b_{:012}", g.digits12());
        let q_pat_1 = format!("syn_pat_a_{:012}", g.digits12());
        let q_pat_2 = format!("syn_pat_b_{:012}", g.digits12());
        let q_mtb_close = g.genome_id("qmtb");
        let q_pat_ref = g.genome_id("qpatref");

        write_fasta(&query_fasta_dir, &q_d1, &[&seq_clean_1]);
        write_fasta(&query_fasta_dir, &q_d2_alias, &[&seq_clean_1]);
        write_fasta(&query_fasta_dir, &q_strain, &[&seq_strain]);
        write_fasta(&query_fasta_dir, &q_exact_asm, &[&seq_r1]);
        write_fasta(&query_fasta_dir, &q_exact_kset, &[&seq_r1, &seq_r1]);
        write_fasta(&query_fasta_dir, &q_near_dup, &[&seq_near_r1]);
        write_fasta(&query_fasta_dir, &q_close_clean, &[&seq_close_r1]);
        write_fasta(&query_fasta_dir, &q_close_unres_qgap, &[&seq_close_r1_b]);
        write_fasta(&query_fasta_dir, &q_close_unres_rgap, &[&seq_close_r2]);
        write_fasta(&query_fasta_dir, &q_study_tag, &[&seq_clean_1]);
        write_fasta(&query_fasta_dir, &q_wb_1, &[&seq_wb_a]);
        write_fasta(&query_fasta_dir, &q_wb_2, &[&seq_wb_a]);
        write_fasta(&query_fasta_dir, &q_pat_1, &[&seq_clean_2]);
        write_fasta(&query_fasta_dir, &q_pat_2, &[&seq_clean_3]);
        write_fasta(&query_fasta_dir, &q_mtb_close, &[&seq_mtb_close]);
        write_fasta(&query_fasta_dir, &q_pat_ref, &[&seq_pat_ref]);

        let query_jsonl = dir.path().join("queries.jsonl");
        write_jsonl_rows(
            &query_jsonl,
            &[
                serde_json::json!({"genome_id": q_d1, "species": "Escherichia coli", "assembly_accession": gcf_r1}),
                serde_json::json!({"genome_id": q_d2_alias, "species": "Escherichia coli", "sra_accession": err_r1}),
                serde_json::json!({"genome_id": q_strain, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "strain": "  syn-ref-4 "}),
                serde_json::json!({"genome_id": q_exact_asm, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": q_exact_kset, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": q_near_dup, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": q_close_clean, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": q_close_unres_qgap, "species": "Escherichia coli"}),
                serde_json::json!({"genome_id": q_close_unres_rgap, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": q_missing_fasta, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": q_study_tag, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "bioproject_accession": erp_r1, "pmid": pmid_r1}),
                serde_json::json!({"genome_id": q_wb_1, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": q_wb_2, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": q_pat_1, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "subject_id": "SYN_SUBJ_EXT"}),
                serde_json::json!({"genome_id": q_pat_2, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "subject_id": "SYN_SUBJ_EXT"}),
                serde_json::json!({"genome_id": q_mtb_close, "species": "Mycobacterium tuberculosis", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": q_pat_ref, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "subject_id": "SYN_PAT_REF"}),
            ],
        );

        let screen_out = dir.path().join("screen_out");
        let res = screen(&ScreenConfig {
            references: vec![ref_index_dir],
            query: query_jsonl,
            query_fasta_dir: Some(query_fasta_dir),
            synonym_maps: vec![syn_path],
            thresholds: Some(thresh_path),
            out_dir: screen_out.clone(),
            ..Default::default()
        })
        .unwrap();

        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();

        assert_eq!(
            by_id[q_d1.as_str()].disposition,
            Disposition::ExcludedRefMetadata
        );
        assert!(
            by_id[q_d1.as_str()]
                .matched_layers
                .contains(&"D1_ref_assembly".to_string())
        );

        assert_eq!(
            by_id[q_d2_alias.as_str()].disposition,
            Disposition::ExcludedRefMetadata
        );
        assert!(
            by_id[q_d2_alias.as_str()]
                .matched_layers
                .contains(&"D2_ref_biosample_sra".to_string())
        );
        // D13: canonical_key in decision should resolve to SAMEA* prefix!
        assert_eq!(
            by_id[q_d2_alias.as_str()].ref_matches.d2_biosample_sra[0]
                .canonical_key
                .as_deref(),
            Some(samea_r1.as_str())
        );

        // Finding 2: strain-only match goes to UNRESOLVED_OVERLAP, NOT C4!
        assert_eq!(
            by_id[q_strain.as_str()].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id[q_strain.as_str()]
                .matched_layers
                .contains(&"STRAIN".to_string())
        );
        assert!(
            by_id[q_strain.as_str()]
                .unresolved_reasons
                .contains(&"strain_only_reference_match".to_string())
        );

        assert_eq!(
            by_id[q_exact_asm.as_str()].disposition,
            Disposition::ExcludedExactAssembly
        );
        assert!(
            by_id[q_exact_asm.as_str()]
                .matched_layers
                .contains(&"EXACT_ASSEMBLY".to_string())
        );
        assert!(
            by_id[q_exact_asm.as_str()]
                .matched_layers
                .contains(&"EXACT_KSET".to_string())
        );

        assert_eq!(
            by_id[q_exact_kset.as_str()].disposition,
            Disposition::ExcludedExactKset
        );
        assert!(
            !by_id[q_exact_kset.as_str()]
                .matched_layers
                .contains(&"EXACT_ASSEMBLY".to_string())
        );
        assert!(
            by_id[q_exact_kset.as_str()]
                .matched_layers
                .contains(&"EXACT_KSET".to_string())
        );

        assert_eq!(
            by_id[q_near_dup.as_str()].disposition,
            Disposition::ExcludedMashNearDup
        );

        assert_eq!(
            by_id[q_close_clean.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert!(
            by_id[q_close_clean.as_str()]
                .review_tags
                .contains(&"CLOSE_RELATIVE".to_string())
        );

        assert_eq!(
            by_id[q_close_unres_qgap.as_str()].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id[q_close_unres_qgap.as_str()]
                .unresolved_reasons
                .contains(&"missing_accessions_with_close_relative".to_string())
        );

        assert_eq!(
            by_id[q_close_unres_rgap.as_str()].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id[q_close_unres_rgap.as_str()]
                .unresolved_reasons
                .contains(&"close_relative_to_unaccessioned_reference".to_string())
        );

        assert_eq!(
            by_id[q_missing_fasta.as_str()].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id[q_missing_fasta.as_str()]
                .unresolved_reasons
                .contains(&"missing_sequence_fingerprint".to_string())
        );

        assert_eq!(
            by_id[q_study_tag.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert!(
            by_id[q_study_tag.as_str()]
                .study_tags
                .contains(&"SHARED_BIOPROJECT".to_string())
        );
        assert!(
            by_id[q_study_tag.as_str()]
                .study_tags
                .contains(&"SHARED_PMID".to_string())
        );

        assert_eq!(
            by_id[q_wb_1.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert_eq!(
            by_id[q_wb_2.as_str()].disposition,
            Disposition::ExcludedWithinBatchDup
        );
        assert_eq!(
            by_id[q_wb_2.as_str()]
                .within_batch_representative_id
                .as_deref(),
            Some(q_wb_1.as_str())
        );

        assert_eq!(
            by_id[q_pat_1.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert_eq!(
            by_id[q_pat_2.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert_eq!(
            by_id[q_pat_1.as_str()].split_group_id,
            "subject:SYN_SUBJ_EXT"
        );
        assert_eq!(
            by_id[q_pat_2.as_str()].split_group_id,
            "subject:SYN_SUBJ_EXT"
        );
        let subj_ext = res
            .subject_groups
            .iter()
            .find(|s| s.subject_id == "SYN_SUBJ_EXT")
            .unwrap();
        assert_eq!(
            subj_ext.certified_clean_members,
            vec![q_pat_1.clone(), q_pat_2.clone()]
        );

        assert_eq!(
            by_id[q_pat_ref.as_str()].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id[q_pat_ref.as_str()]
                .unresolved_reasons
                .contains(&"shared_subject_with_reference".to_string())
        );

        // Species-specific threshold kept Mtb close relative separate from near_dup!
        assert_eq!(
            by_id[q_mtb_close.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert_eq!(
            by_id[q_mtb_close.as_str()].thresholds_used.source,
            "species"
        );
        assert_eq!(
            by_id[q_mtb_close.as_str()]
                .thresholds_used
                .near_dup_threshold,
            0.0001
        );
        assert!(
            by_id[q_mtb_close.as_str()]
                .review_tags
                .contains(&"CLOSE_RELATIVE".to_string())
        );

        // Funnel partition invariant.
        let f = &res.summary.funnel;
        assert_eq!(f.total_queries, 17);
        assert_eq!(
            f.C4_ref_metadata
                + f.EXACT_ASSEMBLY
                + f.EXACT_KSET
                + f.D3_mash_near_dup
                + f.D4_within_batch_dup
                + f.UNRESOLVED_OVERLAP
                + f.certified_clean,
            f.total_queries
        );
        assert_eq!(f.C4_ref_metadata, 2);
        assert_eq!(f.D1_ref_assembly, 1);
        assert_eq!(f.D2_ref_biosample_sra, 1);
        assert_eq!(f.EXACT_ASSEMBLY, 1);
        assert_eq!(f.EXACT_KSET, 1);
        assert_eq!(f.D3_mash_near_dup, 1);
        assert_eq!(f.D4_within_batch_dup, 1);
        assert_eq!(f.UNRESOLVED_OVERLAP, 5);
        assert_eq!(f.certified_clean, 6);
        assert_eq!(f.SHARED_BIOPROJECT, 1);
        assert_eq!(f.SHARED_PMID, 1);
        // Finding 6: claim_scope lists only checks run and counts, with zero overlap verdict.
        assert_eq!(res.summary.claim_scope.queries_screened, 17);
        assert_eq!(res.summary.claim_scope.reference_records_checked, 4);
        assert!(!res.summary.claim_scope.checks_run.is_empty());
        let claim_json = serde_json::to_string(&res.summary.claim_scope).unwrap();
        assert!(!claim_json.contains("zero_detected_overlap"));
        assert!(!claim_json.to_ascii_lowercase().contains("overlap"));
        assert_eq!(res.summary.sealed_set_status, SEALED_SET_STATUS);
        assert_eq!(res.summary.layer_counts.STRAIN_ref_only, 1);
        assert_eq!(res.summary.layer_counts.SHARED_SUBJECT, 1);

        for name in [
            "summary.json",
            "decisions.jsonl",
            "components.json",
            "subject_groups.json",
        ] {
            assert!(screen_out.join(name).is_file(), "missing {name}");
        }
    }

    #[test]
    fn sha256_k31_prevents_false_exact_kset_match_on_fnv64_collision() {
        // All inputs, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(1010);
        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("rcol"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": "deadbeef01234567",
                "sha256_k31": "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
                "n_kmers": 1000,
                "sketch_k21": [1, 2, 3],
            })],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let query_meta = dir.path().join("query.jsonl");
        write_jsonl_rows(
            &query_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("qcol"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": "deadbeef01234567",
                "sha256_k31": "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb",
                "n_kmers": 1000,
                "sketch_k21": [10, 20, 30],
            })],
        );
        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: query_meta,
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        assert_eq!(decisions[0].disposition, Disposition::CertifiedClean);
        assert!(decisions[0].ref_matches.exact_kset.is_empty());
    }

    #[test]
    fn load_index_rejects_tampered_records_and_uses_counted_and_sketches() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers D28 (FASTA vs counted.json digest check), D29 (record count ==), D45 (byte count ==).
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(55);
        let gid = g.genome_id("cnt");
        let gid2 = g.genome_id("cnt2");
        let seq = g.dna(10_000);
        let seq2 = g.dna(10_000);
        let fa_dir = dir.path().join("fa");
        std::fs::create_dir_all(&fa_dir).unwrap();
        let fna = write_fasta(&fa_dir, &gid, &[&seq]);
        let _fna2 = write_fasta(&fa_dir, &gid2, &[&seq2]);
        let fp = kset::fingerprint_fasta(&fna, 31, 21, 1000).unwrap();

        let counted_path = dir.path().join("counted.json");
        let counted = CountSummary {
            k: 31,
            genomes: vec![species::Counted {
                genome_id: gid.clone(),
                n_kmers: fp.n_kmers,
                stats: crate::fasta::SeqStats {
                    length: fp.bp,
                    contigs: fp.contigs,
                    gc: 0.5,
                    n50: fp.bp,
                    ambiguous: 0,
                },
                catalog_version: String::new(),
                kset_digest: Some(fp.fnv64_k31.clone()),
                sketch: fp.sketch_k31.clone(),
                genes: vec![],
            }],
            missing_fasta: vec![],
            failed: vec![],
            pending: vec![],
        };
        std::fs::write(&counted_path, serde_json::to_vec(&counted).unwrap()).unwrap();

        // D28: matching FASTA + counted.json succeeds; mismatched digest fails!
        let meta_both = dir.path().join("meta_both.jsonl");
        write_jsonl_rows(
            &meta_both,
            &[
                serde_json::json!({"genome_id": gid, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": gid2, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
            ],
        );
        let idx_ok = dir.path().join("idx_ok");
        build_index(&IndexConfig {
            metadata: vec![meta_both.clone()],
            fasta_dir: Some(fa_dir.clone()),
            counted: vec![counted_path.clone()],
            out_dir: idx_ok.clone(),
            ..Default::default()
        })
        .unwrap();

        // Tamper counted.json digest -> build_index must refuse (D28 negative check).
        let bad_counted_path = dir.path().join("bad_counted.json");
        let mut bad_counted = counted.clone();
        bad_counted.genomes[0].kset_digest = Some("0000000000000000".to_string());
        std::fs::write(&bad_counted_path, serde_json::to_vec(&bad_counted).unwrap()).unwrap();
        assert!(
            build_index(&IndexConfig {
                metadata: vec![meta_both.clone()],
                fasta_dir: Some(fa_dir),
                counted: vec![bad_counted_path],
                out_dir: dir.path().join("idx_bad_d28"),
                ..Default::default()
            })
            .is_err()
        );

        // Build index from counted.json + sketches_dir without FASTA dir.
        let sketches_dir = dir.path().join("sketches");
        std::fs::create_dir_all(&sketches_dir).unwrap();
        let sk = GenomeSketch {
            genome_id: gid.clone(),
            k: 21,
            sketch_size: 1000,
            length: fp.bp,
            gc: 0.5,
            sketch: fp.sketch_k21.clone(),
        };
        std::fs::write(
            sketches_dir.join(format!("{gid}.json")),
            serde_json::to_vec(&sk).unwrap(),
        )
        .unwrap();
        let meta_one = dir.path().join("meta_one.jsonl");
        write_jsonl_rows(
            &meta_one,
            &[
                serde_json::json!({"genome_id": gid, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
            ],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![meta_one],
            counted: vec![counted_path],
            sketches_dir: Some(sketches_dir),
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let loaded = load_index(&idx_dir).unwrap();
        assert_eq!(loaded.records.len(), 1);
        assert_eq!(
            loaded.records[0].fnv64_k31.as_deref(),
            Some(fp.fnv64_k31.as_str())
        );
        assert_eq!(
            loaded.records[0].sketch_k21.as_deref(),
            Some(fp.sketch_k21.as_slice())
        );

        // D29: manifest counts.records lowered by 1 (while records_sha256 and index_sha256
        // stay intact!) MUST be rejected by exact == check.
        let idx_d29 = dir.path().join("idx_d29");
        std::fs::create_dir_all(&idx_d29).unwrap();
        std::fs::copy(idx_ok.join("records.jsonl"), idx_d29.join("records.jsonl")).unwrap();
        let mut m29: IndexManifest =
            serde_json::from_slice(&std::fs::read(idx_ok.join("manifest.json")).unwrap()).unwrap();
        m29.counts.records -= 1;
        std::fs::write(
            idx_d29.join("manifest.json"),
            serde_json::to_vec_pretty(&m29).unwrap(),
        )
        .unwrap();
        assert!(
            load_index(&idx_d29).is_err(),
            "D29: count 1 too low must fail"
        );

        // D45: manifest records_bytes lowered by 1 (while records_sha256 and index_sha256
        // stay intact!) MUST be rejected by exact == check.
        let idx_d45 = dir.path().join("idx_d45");
        std::fs::create_dir_all(&idx_d45).unwrap();
        std::fs::copy(idx_ok.join("records.jsonl"), idx_d45.join("records.jsonl")).unwrap();
        let mut m45: IndexManifest =
            serde_json::from_slice(&std::fs::read(idx_ok.join("manifest.json")).unwrap()).unwrap();
        m45.records_bytes -= 1;
        std::fs::write(
            idx_d45.join("manifest.json"),
            serde_json::to_vec_pretty(&m45).unwrap(),
        )
        .unwrap();
        assert!(
            load_index(&idx_d45).is_err(),
            "D45: byte count 1 too low must fail"
        );

        // Tampering records.jsonl must fail SHA-256 verification.
        let mut bytes = std::fs::read(idx_dir.join("records.jsonl")).unwrap();
        bytes.push(b' ');
        std::fs::write(idx_dir.join("records.jsonl"), bytes).unwrap();
        assert!(load_index(&idx_dir).is_err());
    }

    #[test]
    fn screen_enforces_ref_sequence_gate_multi_ref_k_parity_within_batch_min_and_thread_determinism()
     {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers D16 (2-col study), D17 (2-col assembly), D39 (any_has_sequence),
        // D41 (within-batch min threshold), D44 (two references k_digest check), and Finding 10 determinism.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(1011);
        let ref_fa_a = dir.path().join("ref_fa_a");
        let ref_fa_b = dir.path().join("ref_fa_b");
        let q_fa = dir.path().join("q_fa");
        for d in [&ref_fa_a, &ref_fa_b, &q_fa] {
            std::fs::create_dir_all(d).unwrap();
        }

        let r_a = g.genome_id("ra");
        let r_b = g.genome_id("rb");
        write_fasta(&ref_fa_a, &r_a, &[&g.dna(40_000)]);
        write_fasta(&ref_fa_b, &r_b, &[&g.dna(40_000)]);

        let (gca_r, _, _) = g.asm_pair();
        let (gca_q_alias, _, _) = g.asm_pair();
        let prjeb_r = g.acc("PRJEB");
        let erp_q = g.acc("ERP");

        let meta_a = dir.path().join("meta_a.jsonl");
        let meta_b = dir.path().join("meta_b.jsonl");
        write_jsonl_rows(
            &meta_a,
            &[serde_json::json!({
                "genome_id": r_a,
                "species": "Escherichia coli",
                "assembly_accession": gca_r,
                "bioproject_accession": prjeb_r,
            })],
        );
        write_jsonl_rows(
            &meta_b,
            &[serde_json::json!({
                "genome_id": r_b,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );

        // Build two indices at k_digest=31 (testing D44 positive + multi-thread byte parity!)
        let idx_a1 = dir.path().join("idx_a1");
        let idx_a2 = dir.path().join("idx_a2");
        let idx_b = dir.path().join("idx_b");
        let idx_diff_k = dir.path().join("idx_diff_k");
        build_index(&IndexConfig {
            metadata: vec![meta_a.clone()],
            fasta_dir: Some(ref_fa_a.clone()),
            threads: Some(1),
            out_dir: idx_a1.clone(),
            ..Default::default()
        })
        .unwrap();
        build_index(&IndexConfig {
            metadata: vec![meta_a.clone()],
            fasta_dir: Some(ref_fa_a),
            threads: Some(4),
            out_dir: idx_a2.clone(),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(
            std::fs::read(idx_a1.join("records.jsonl")).unwrap(),
            std::fs::read(idx_a2.join("records.jsonl")).unwrap()
        );
        assert_eq!(
            std::fs::read(idx_a1.join("manifest.json")).unwrap(),
            std::fs::read(idx_a2.join("manifest.json")).unwrap()
        );

        build_index(&IndexConfig {
            metadata: vec![meta_b.clone()],
            fasta_dir: Some(ref_fa_b.clone()),
            source_label: "ref-b".to_string(),
            out_dir: idx_b.clone(),
            ..Default::default()
        })
        .unwrap();
        build_index(&IndexConfig {
            metadata: vec![meta_b.clone()],
            fasta_dir: Some(ref_fa_b),
            k_digest: 27,
            source_label: "ref-k27".to_string(),
            out_dir: idx_diff_k.clone(),
            ..Default::default()
        })
        .unwrap();

        // 2-column synonym map (no kind column!) exercising D16 and D17 end-to-end.
        let syn2 = dir.path().join("syn2.tsv");
        std::fs::write(
            &syn2,
            format!("{prjeb_r}\t{erp_q}\n{gca_r}\t{gca_q_alias}\n"),
        )
        .unwrap();

        // Thresholds for D41: species A tight (0.0001), species B wide (0.005).
        let thresh = dir.path().join("thresh.json");
        std::fs::write(
            &thresh,
            r#"{
                "schema": "grm-dedup-thresholds-v1",
                "default": {"near_dup_threshold": 0.0005, "close_relative_threshold": 0.001},
                "species": {
                    "escherichia_coli": {"near_dup_threshold": 0.0001, "close_relative_threshold": 0.0005},
                    "klebsiella_pneumoniae": {"near_dup_threshold": 0.005, "close_relative_threshold": 0.01}
                }
            }"#,
        )
        .unwrap();

        // Queries:
        // - q_unacc_d39: unaccessioned query WITH valid FASTA against sketched references -> CertifiedClean (kills D39!)
        // - q_d16: clean query with 2-col study alias erp_q -> SHARED_BIOPROJECT (kills D16!)
        // - q_d17: query with 2-col assembly alias gca_q_alias -> ExcludedRefMetadata / D1 (kills D17!)
        // - q_wb_kp & q_wb_ec: two surviving queries of different species at Mash ~0.001
        //   (between 0.0001 and 0.005), ordered so the wider-threshold species (t_a=0.005)
        //   precedes the tighter-threshold species (t_b=0.0001).
        //   min(0.005, 0.0001)=0.0001 keeps BOTH CertifiedClean; max() wrongly merges them (kills D41!).
        let q_unacc = g.genome_id("qunacc");
        let q_d16 = g.genome_id("qd16");
        let q_d17 = g.genome_id("qd17");
        let q_wb_kp = g.genome_id("a_kp");
        let q_wb_ec = g.genome_id("z_ec");
        let wb_base = g.dna(80_000);
        let wb_mut = g.mutate_exact(&wb_base, 80); // ~0.001 Mash distance
        write_fasta(&q_fa, &q_unacc, &[&g.dna(40_000)]);
        write_fasta(&q_fa, &q_d16, &[&g.dna(40_000)]);
        write_fasta(&q_fa, &q_d17, &[&g.dna(40_000)]);
        write_fasta(&q_fa, &q_wb_ec, &[&wb_base]);
        write_fasta(&q_fa, &q_wb_kp, &[&wb_mut]);

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({"genome_id": q_unacc, "species": "Escherichia coli"}),
                serde_json::json!({"genome_id": q_d16, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "bioproject_accession": erp_q}),
                serde_json::json!({"genome_id": q_d17, "species": "Escherichia coli", "assembly_accession": gca_q_alias}),
                serde_json::json!({"genome_id": q_wb_ec, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN")}),
                serde_json::json!({"genome_id": q_wb_kp, "species": "Klebsiella pneumoniae", "biosample_accession": g.acc("SAMN")}),
            ],
        );

        // D44 positive: two matching k_digest=31 indices succeed!
        let res = screen(&ScreenConfig {
            references: vec![idx_a1.clone(), idx_b],
            query: q_meta.clone(),
            query_fasta_dir: Some(q_fa.clone()),
            synonym_maps: vec![syn2],
            thresholds: Some(thresh),
            out_dir: dir.path().join("out_multi"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();
        assert_eq!(
            by_id[q_unacc.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert!(
            by_id[q_d16.as_str()]
                .study_tags
                .contains(&"SHARED_BIOPROJECT".to_string())
        );
        assert_eq!(
            by_id[q_d17.as_str()].disposition,
            Disposition::ExcludedRefMetadata
        );
        assert!(
            by_id[q_d17.as_str()]
                .matched_layers
                .contains(&"D1_ref_assembly".to_string())
        );
        assert_eq!(
            by_id[q_wb_ec.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert_eq!(
            by_id[q_wb_kp.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert_eq!(res.summary.funnel.D4_within_batch_dup, 0);

        // D44 negative: mismatched k_digest between two references must fail!
        assert!(
            screen(&ScreenConfig {
                references: vec![idx_a1, idx_diff_k],
                query: q_meta.clone(),
                query_fasta_dir: Some(q_fa.clone()),
                out_dir: dir.path().join("out_diff_k"),
                ..Default::default()
            })
            .is_err()
        );

        // D39 negative: against a metadata-only reference index, unaccessioned query
        // must go to UNRESOLVED_OVERLAP.
        let idx_meta_only = dir.path().join("idx_meta_only");
        build_index(&IndexConfig {
            metadata: vec![meta_a],
            out_dir: idx_meta_only.clone(),
            ..Default::default()
        })
        .unwrap();
        let res_mo = screen(&ScreenConfig {
            references: vec![idx_meta_only],
            query: q_meta,
            query_fasta_dir: Some(q_fa),
            out_dir: dir.path().join("out_mo"),
            ..Default::default()
        })
        .unwrap();
        let mo_decisions = read_decisions(&res_mo.decisions_path).unwrap();
        let mo_unacc = mo_decisions
            .iter()
            .find(|d| d.genome_id == q_unacc)
            .unwrap();
        assert_eq!(mo_unacc.disposition, Disposition::ExcludedUnresolvedOverlap);
        assert!(
            mo_unacc
                .unresolved_reasons
                .contains(&"missing_accessions_against_metadata_only_reference".to_string())
        );
        // claim_scope on metadata-only reference must NOT claim ref_mash_sketch_k21 ran.
        assert!(
            !res_mo
                .summary
                .claim_scope
                .checks_run
                .iter()
                .any(|c| c.check == "ref_mash_sketch_k21")
        );
    }

    #[test]
    fn bounded_hits_and_decision_writing_keep_top_k_nearest_and_exact_totals() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 1: top-K hit cap per query per layer, exact total_hits counts,
        // pre-truncation gate flags, and deterministic 1-thread vs 4-thread disk output.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2001);

        let base_sk: Vec<u64> = (1000..2000).map(|x| x * 100).collect();
        let make_sk = |mismatches: usize, tag: u64| -> Vec<u64> {
            let mut s = base_sk.clone();
            for i in 0..mismatches {
                s[999 - i] = u64::MAX - (tag * 10_000) - i as u64;
            }
            s.sort_unstable();
            s
        };

        let shared_bp = g.acc("PRJEB");
        let mut ref_rows = Vec::new();
        // 40 clonal near-dup references (0..=3 mismatches, all sharing shared_bp).
        let mut clonal_ids = Vec::new();
        for i in 0..40usize {
            let rid = format!("syn_clonal_r{:03}", i);
            clonal_ids.push(rid.clone());
            ref_rows.push(serde_json::json!({
                "genome_id": rid,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "bioproject_accession": shared_bp,
                "sketch_k21": make_sk(i % 4, (i + 1) as u64),
            }));
        }

        // 25 close-relative references around a second base sketch (m = 45..69 under wide close=0.006, near=0.0005).
        // The 24 nearest have accessions; the 25th (farthest, outside top-16) lacks accessions!
        let base_close: Vec<u64> = (10_000..11_000).map(|x| x * 100).collect();
        for i in 0..25usize {
            let rid = format!("syn_close_r{:03}", i);
            let mut sk = base_close.clone();
            let mm = 45 + i; // all unambiguously in close_relative under near=0.0005, close=0.006
            for j in 0..mm {
                sk[999 - j] = u64::MAX - 500_000 - (i as u64 * 1000) - j as u64;
            }
            sk.sort_unstable();
            if i < 24 {
                ref_rows.push(serde_json::json!({
                    "genome_id": rid,
                    "species": "Klebsiella pneumoniae",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk,
                }));
            } else {
                ref_rows.push(serde_json::json!({
                    "genome_id": rid,
                    "species": "Klebsiella pneumoniae",
                    "sketch_k21": sk,
                }));
            }
        }

        // 20 near_dup_cutoff band refs (m=10) + 5 close_relative_cutoff band refs (m=50) around a third base sketch.
        let base_band: Vec<u64> = (20_000..21_000).map(|x| x * 100).collect();
        for i in 0..25usize {
            let rid = format!("syn_band_r{:03}", i);
            let mut sk = base_band.clone();
            let mm = if i < 20 { 10 } else { 50 };
            for j in 0..mm {
                sk[999 - j] = u64::MAX - 900_000 - (i as u64 * 1000) - j as u64;
            }
            sk.sort_unstable();
            ref_rows.push(serde_json::json!({
                "genome_id": rid,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": sk,
            }));
        }

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(&ref_meta, &ref_rows);
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let thresh = dir.path().join("thresh.json");
        std::fs::write(
            &thresh,
            r#"{
                "schema": "grm-dedup-thresholds-v1",
                "default": {"near_dup_threshold": 0.0005, "close_relative_threshold": 0.001},
                "species": {
                    "klebsiella_pneumoniae": {"near_dup_threshold": 0.0005, "close_relative_threshold": 0.006}
                }
            }"#,
        )
        .unwrap();

        // Order genome ids to interleave excluded -> survivor -> excluded -> survivor.
        let q_a_excl = "syn_q_01_excl".to_string();
        let q_b_close = "syn_q_02_close".to_string();
        let q_c_excl2 = "syn_q_03_excl2".to_string();
        let q_d_band = "syn_q_04_band".to_string();
        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({
                    "genome_id": q_a_excl,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "bioproject_accession": shared_bp,
                    "sketch_k21": base_sk,
                }),
                serde_json::json!({
                    "genome_id": q_b_close,
                    "species": "Klebsiella pneumoniae",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": base_close,
                }),
                serde_json::json!({
                    "genome_id": q_c_excl2,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "bioproject_accession": shared_bp,
                    "sketch_k21": base_sk,
                }),
                serde_json::json!({
                    "genome_id": q_d_band,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": base_band,
                }),
            ],
        );

        let out1 = dir.path().join("out_t1");
        let out4 = dir.path().join("out_t4");
        let res1 = screen(&ScreenConfig {
            references: vec![idx_dir.clone()],
            query: q_meta.clone(),
            thresholds: Some(thresh.clone()),
            threads: Some(1),
            out_dir: out1.clone(),
            ..Default::default()
        })
        .unwrap();
        let _res4 = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            thresholds: Some(thresh),
            threads: Some(4),
            out_dir: out4.clone(),
            ..Default::default()
        })
        .unwrap();

        assert_eq!(res1.summary.max_hits_per_layer, MAX_HITS_PER_LAYER);
        for fname in [
            "decisions.jsonl",
            "components.json",
            "subject_groups.json",
            "summary.json",
        ] {
            assert_eq!(
                std::fs::read(out1.join(fname)).unwrap(),
                std::fs::read(out4.join(fname)).unwrap(),
                "1-thread vs 4-thread parity mismatch on {fname}"
            );
        }

        let decisions = read_decisions(&res1.decisions_path).unwrap();
        let ids_in_order: Vec<&str> = decisions.iter().map(|d| d.genome_id.as_str()).collect();
        assert_eq!(
            ids_in_order,
            vec![
                q_a_excl.as_str(),
                q_b_close.as_str(),
                q_c_excl2.as_str(),
                q_d_band.as_str()
            ]
        );
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();

        // Top-K capped at MAX_HITS_PER_LAYER while total_hits reports exact 40.
        for qid in [q_a_excl.as_str(), q_c_excl2.as_str()] {
            let d = by_id[qid];
            assert_eq!(d.disposition, Disposition::ExcludedMashNearDup);
            assert_eq!(d.ref_matches.near_dup.len(), MAX_HITS_PER_LAYER);
            assert_eq!(d.ref_matches.total_hits.near_dup, 40);
            assert_eq!(d.ref_matches.shared_bioproject.len(), MAX_HITS_PER_LAYER);
            assert_eq!(d.ref_matches.total_hits.shared_bioproject, 40);
            // Nearest 10 hits have distance 0.0 (indices 0,4,8,...,36), next 6 have 1 mismatch.
            for win in d.ref_matches.near_dup.windows(2) {
                assert!(
                    win[0].mash_distance < win[1].mash_distance
                        || (win[0].mash_distance == win[1].mash_distance
                            && compare_genome_ids(&win[0].ref_id, &win[1].ref_id)
                                == Ordering::Less)
                );
            }
            assert_eq!(d.ref_matches.near_dup[0].mash_distance, 0.0);
            assert_eq!(d.ref_matches.near_dup[0].ref_id, clonal_ids[0]);
            assert_eq!(d.ref_matches.shared_bioproject[0].ref_id, clonal_ids[0]);
        }

        // Unaccessioned 25th close-relative reference outside top-16 still triggers unresolved!
        let d_close = by_id[q_b_close.as_str()];
        assert_eq!(d_close.disposition, Disposition::ExcludedUnresolvedOverlap);
        assert_eq!(d_close.ref_matches.close_relative.len(), MAX_HITS_PER_LAYER);
        assert_eq!(d_close.ref_matches.total_hits.close_relative, 25);
        assert!(
            d_close
                .unresolved_reasons
                .contains(&"close_relative_to_unaccessioned_reference".to_string())
        );

        // Close-relative band hits outside top-16 still emit both band reasons!
        let d_band = by_id[q_d_band.as_str()];
        assert_eq!(d_band.disposition, Disposition::ExcludedUnresolvedOverlap);
        assert_eq!(d_band.ref_matches.cutoff_band.len(), MAX_HITS_PER_LAYER);
        assert_eq!(d_band.ref_matches.total_hits.cutoff_band, 25);
        assert!(
            d_band
                .unresolved_reasons
                .contains(&"near_dup_cutoff_error_band".to_string())
        );
        assert!(
            d_band
                .unresolved_reasons
                .contains(&"close_relative_cutoff_error_band".to_string())
        );
    }

    #[test]
    fn within_batch_error_band_links_clear_near_flags_band_and_keeps_clean() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 2 (within-batch mash_distance_band) and X04 (within-batch search radius).
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2002);

        let make_base = |offset: u64| -> Vec<u64> { (0..1000).map(|i| offset + i * 100).collect() };
        let mutate_sk = |base: &[u64], mm: usize, tag: u64| -> Vec<u64> {
            let mut s = base.to_vec();
            for i in 0..mm {
                s[999 - i] = u64::MAX - tag * 10_000 - i as u64;
            }
            s.sort_unstable();
            s
        };

        let b_link = make_base(1_000_000);
        let b_band_below = make_base(2_000_000);
        let b_band_above = make_base(3_000_000);
        let b_clean = make_base(4_000_000);
        let b_x04 = make_base(5_000_000);
        let b_same_bio = make_base(6_000_000);

        let shared_bio = g.acc("SAMN");
        let thresh = dir.path().join("thresh.json");
        std::fs::write(
            &thresh,
            r#"{
                "schema": "grm-dedup-thresholds-v1",
                "default": {"near_dup_threshold": 0.0005, "close_relative_threshold": 0.001},
                "species": {
                    "klebsiella_pneumoniae": {"near_dup_threshold": 0.005, "close_relative_threshold": 0.01}
                }
            }"#,
        )
        .unwrap();

        // X04: under near_dup=0.005, search_max_distance(0.005,21,1000,3.5) ~= 0.00642, half ~= 0.00321.
        // Pick 135 mismatches out of 1000 -> J=0.865 -> d_pt=0.00358, d_hi=0.00487 <= 0.005!
        // Since d_pt=0.00358 > 0.00321, halving the within-batch search radius misses this pair!
        let (d_x04, _, d_x04_hi) = mash_distance_band(865, 1000, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(d_x04 > 0.5 * search_max_distance(0.005, 21, 1000, SKETCH_ERROR_BAND_Z));
        assert!(d_x04_hi <= 0.005);

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                // Pair A: 2 mismatches (d_hi <= 0.0005) -> LINKED.
                serde_json::json!({"genome_id": "syn_wb_a1", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": b_link}),
                serde_json::json!({"genome_id": "syn_wb_a2", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": mutate_sk(&b_link, 2, 1)}),
                // Pair B: 12 mismatches (d_pt < 0.0005 < d_hi) -> BOTH UNRESOLVED_OVERLAP.
                serde_json::json!({"genome_id": "syn_wb_b1", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": b_band_below}),
                serde_json::json!({"genome_id": "syn_wb_b2", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": mutate_sk(&b_band_below, 12, 2)}),
                // Pair C: 28 mismatches (d_lo <= 0.0005 < d_pt) -> BOTH UNRESOLVED_OVERLAP.
                serde_json::json!({"genome_id": "syn_wb_c1", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": b_band_above}),
                serde_json::json!({"genome_id": "syn_wb_c2", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": mutate_sk(&b_band_above, 28, 3)}),
                // Pair D: 50 mismatches (d_lo > 0.0005) -> BOTH CertifiedClean.
                serde_json::json!({"genome_id": "syn_wb_d1", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": b_clean}),
                serde_json::json!({"genome_id": "syn_wb_d2", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": mutate_sk(&b_clean, 50, 4)}),
                // Pair E (X04): 135 mismatches under near_dup=0.005 (d=0.00358, d_hi=0.00487 <= 0.005) -> LINKED.
                serde_json::json!({"genome_id": "syn_wb_e1", "species": "Klebsiella pneumoniae", "biosample_accession": g.acc("SAMN"), "sketch_k21": b_x04}),
                serde_json::json!({"genome_id": "syn_wb_e2", "species": "Klebsiella pneumoniae", "biosample_accession": g.acc("SAMN"), "sketch_k21": mutate_sk(&b_x04, 135, 5)}),
                // Pair F: already linked by shared BioSample with 12-mismatch sketch -> keeper stays CertifiedClean!
                serde_json::json!({"genome_id": "syn_wb_f1", "species": "Escherichia coli", "biosample_accession": shared_bio, "sketch_k21": b_same_bio}),
                serde_json::json!({"genome_id": "syn_wb_f2", "species": "Escherichia coli", "biosample_accession": shared_bio, "sketch_k21": mutate_sk(&b_same_bio, 12, 6)}),
            ],
        );

        let res = screen(&ScreenConfig {
            references: vec![],
            query: q_meta,
            thresholds: Some(thresh),
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();

        // Pair A linked
        assert_eq!(by_id["syn_wb_a1"].disposition, Disposition::CertifiedClean);
        assert_eq!(
            by_id["syn_wb_a2"].disposition,
            Disposition::ExcludedWithinBatchDup
        );
        assert_eq!(
            by_id["syn_wb_a2"].within_batch_representative_id.as_deref(),
            Some("syn_wb_a1")
        );

        // Pair B & Pair C -> ALL 4 UNRESOLVED_OVERLAP with within_batch_near_dup_cutoff_error_band
        for qid in ["syn_wb_b1", "syn_wb_b2", "syn_wb_c1", "syn_wb_c2"] {
            assert_eq!(
                by_id[qid].disposition,
                Disposition::ExcludedUnresolvedOverlap,
                "{qid} must be UNRESOLVED_OVERLAP"
            );
            assert!(
                by_id[qid]
                    .unresolved_reasons
                    .contains(&"within_batch_near_dup_cutoff_error_band".to_string())
            );
            assert!(
                by_id[qid]
                    .review_tags
                    .contains(&"CUTOFF_ERROR_BAND".to_string())
            );
            assert!(by_id[qid].within_batch_component_id.is_none());
        }

        // Pair D clean
        assert_eq!(by_id["syn_wb_d1"].disposition, Disposition::CertifiedClean);
        assert_eq!(by_id["syn_wb_d2"].disposition, Disposition::CertifiedClean);

        // Pair E (X04) linked
        assert_eq!(by_id["syn_wb_e1"].disposition, Disposition::CertifiedClean);
        assert_eq!(
            by_id["syn_wb_e2"].disposition,
            Disposition::ExcludedWithinBatchDup
        );

        // Pair F: representative stays CertifiedClean despite component-internal band
        assert_eq!(by_id["syn_wb_f1"].disposition, Disposition::CertifiedClean);
        assert_eq!(
            by_id["syn_wb_f2"].disposition,
            Disposition::ExcludedWithinBatchDup
        );

        assert_eq!(res.summary.funnel.D4_within_batch_dup, 3);
        assert_eq!(res.summary.funnel.UNRESOLVED_OVERLAP, 4);
        assert_eq!(res.summary.funnel.certified_clean, 5);
        assert_eq!(res.summary.layer_counts.CUTOFF_ERROR_BAND, 4);
    }

    #[test]
    fn containment_refuses_symlinked_manifest_counted_routes_and_parent_dir_reentry() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 4 (3 remaining containment routes) and N21 (../name re-entering dir).
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2003);

        let outside = dir.path().join("outside");
        let ref_fa = dir.path().join("ref_fa");
        let q_fa = dir.path().join("q_fa");
        std::fs::create_dir_all(&outside).unwrap();
        std::fs::create_dir_all(&ref_fa).unwrap();
        std::fs::create_dir_all(&q_fa).unwrap();
        std::fs::create_dir_all(q_fa.join("sub")).unwrap();

        let rid = g.genome_id("rcnt");
        let seq = g.dna(5_000);
        let ref_fna = write_fasta(&ref_fa, &rid, &[&seq]);
        let fp = kset::fingerprint_fasta(&ref_fna, 31, 21, 1000).unwrap();

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": rid,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );

        let counted = CountSummary {
            k: 31,
            genomes: vec![species::Counted {
                genome_id: rid.clone(),
                n_kmers: fp.n_kmers,
                stats: crate::fasta::SeqStats {
                    length: fp.bp,
                    contigs: fp.contigs,
                    gc: 0.5,
                    n50: fp.bp,
                    ambiguous: 0,
                },
                catalog_version: String::new(),
                kset_digest: Some(fp.fnv64_k31.clone()),
                sketch: fp.sketch_k31.clone(),
                genes: vec![],
            }],
            missing_fasta: vec![],
            failed: vec![],
            pending: vec![],
        };
        let counted_bytes = serde_json::to_vec(&counted).unwrap();

        // Positive check: regular direct counted.json and regular child/counted.json both load.
        let counted_direct_ok = dir.path().join("counted_direct_ok");
        std::fs::create_dir_all(&counted_direct_ok).unwrap();
        std::fs::write(counted_direct_ok.join("counted.json"), &counted_bytes).unwrap();
        let idx_ok = dir.path().join("idx_ok");
        build_index(&IndexConfig {
            metadata: vec![ref_meta.clone()],
            counted: vec![counted_direct_ok],
            out_dir: idx_ok.clone(),
            ..Default::default()
        })
        .unwrap();

        let counted_child_ok = dir.path().join("counted_child_ok");
        std::fs::create_dir_all(counted_child_ok.join("sp_a")).unwrap();
        std::fs::write(
            counted_child_ok.join("sp_a").join("counted.json"),
            &counted_bytes,
        )
        .unwrap();
        build_index(&IndexConfig {
            metadata: vec![ref_meta.clone()],
            counted: vec![counted_child_ok],
            out_dir: dir.path().join("idx_child_ok"),
            ..Default::default()
        })
        .unwrap();

        // N21: "../ok.fna" where q_fa ALSO contains "ok.fna" MUST be refused by Component::ParentDir
        // (if ParentDir were ignored, resolve_contained_file's Normal-only walk would open q_fa/ok.fna!).
        write_fasta(&q_fa, "ok", &[&seq]);
        write_fasta(&q_fa.join("sub"), "ok", &[&seq]);
        for rel in ["../ok.fna", "../q_fa/ok.fna", "sub/../ok.fna"] {
            let q_meta = dir.path().join(format!("q_n21_{}.jsonl", rel.len()));
            write_jsonl_rows(
                &q_meta,
                &[serde_json::json!({
                    "genome_id": g.genome_id("qn21"),
                    "fasta_path": rel,
                })],
            );
            let err = screen(&ScreenConfig {
                references: vec![idx_ok.clone()],
                query: q_meta,
                query_fasta_dir: Some(q_fa.clone()),
                out_dir: dir.path().join(format!("out_n21_{}", rel.len())),
                ..Default::default()
            })
            .err()
            .expect("N21: parent traversal must be refused");
            assert!(
                format!("{err:#}").contains("escapes"),
                "N21: {rel} must be refused as escaping --query-fasta-dir, got: {err:#}"
            );
        }

        #[cfg(unix)]
        {
            // Finding 4 Route 1: symlinked manifest.json under --reference -> refused!
            let outside_manifest = outside.join("manifest.json");
            std::fs::copy(idx_ok.join("manifest.json"), &outside_manifest).unwrap();
            let idx_sym_manifest = dir.path().join("idx_sym_manifest");
            std::fs::create_dir_all(&idx_sym_manifest).unwrap();
            std::fs::copy(
                idx_ok.join("records.jsonl"),
                idx_sym_manifest.join("records.jsonl"),
            )
            .unwrap();
            std::os::unix::fs::symlink(&outside_manifest, idx_sym_manifest.join("manifest.json"))
                .unwrap();
            assert!(
                load_index(&idx_sym_manifest).is_err(),
                "symlinked manifest.json under --reference dir must be refused"
            );
            assert!(
                load_index(&idx_sym_manifest.join("manifest.json")).is_err(),
                "symlinked manifest.json passed directly must be refused"
            );

            // Finding 4 Route 2: symlinked direct counted.json under --counted -> refused!
            let outside_counted = outside.join("counted.json");
            std::fs::write(&outside_counted, &counted_bytes).unwrap();
            let counted_sym_direct = dir.path().join("counted_sym_direct");
            std::fs::create_dir_all(&counted_sym_direct).unwrap();
            std::os::unix::fs::symlink(&outside_counted, counted_sym_direct.join("counted.json"))
                .unwrap();
            assert!(
                build_index(&IndexConfig {
                    metadata: vec![ref_meta.clone()],
                    counted: vec![counted_sym_direct],
                    out_dir: dir.path().join("idx_sym_direct"),
                    ..Default::default()
                })
                .is_err(),
                "symlinked direct counted.json under --counted must be refused"
            );

            // Finding 4 Route 3a: symlinked child directory under --counted -> refused!
            let outside_sp = outside.join("sp_outside");
            std::fs::create_dir_all(&outside_sp).unwrap();
            std::fs::write(outside_sp.join("counted.json"), &counted_bytes).unwrap();
            let counted_sym_child_dir = dir.path().join("counted_sym_child_dir");
            std::fs::create_dir_all(&counted_sym_child_dir).unwrap();
            std::os::unix::fs::symlink(&outside_sp, counted_sym_child_dir.join("sp_link")).unwrap();
            assert!(
                build_index(&IndexConfig {
                    metadata: vec![ref_meta.clone()],
                    counted: vec![counted_sym_child_dir],
                    out_dir: dir.path().join("idx_sym_child_dir"),
                    ..Default::default()
                })
                .is_err(),
                "symlinked child folder under --counted must be refused"
            );

            // Finding 4 Route 3b: symlinked counted.json inside regular child folder under --counted -> refused!
            let counted_sym_child_file = dir.path().join("counted_sym_child_file");
            std::fs::create_dir_all(counted_sym_child_file.join("sp_real")).unwrap();
            std::os::unix::fs::symlink(
                &outside_counted,
                counted_sym_child_file.join("sp_real").join("counted.json"),
            )
            .unwrap();
            assert!(
                build_index(&IndexConfig {
                    metadata: vec![ref_meta],
                    counted: vec![counted_sym_child_file],
                    out_dir: dir.path().join("idx_sym_child_file"),
                    ..Default::default()
                })
                .is_err(),
                "symlinked child counted.json under --counted must be refused"
            );
        }
    }

    #[test]
    fn synonym_map_counts_refused_rows_and_infers_prj_only_two_column_study() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 6 (synonym_rows_refused in summary.json) and Finding 9 (D16: PRJ-only 2-col study).
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2004);

        let prj_ref = g.acc("PRJNA");
        let prj_qry = g.acc("PRJEB");
        let samea = g.acc("SAMEA");
        let ers = g.acc("ERS");
        let (gca_same, gcf_same, _) = g.asm_pair();
        let bad_short_samn = g.short_acc("SAMN");
        let bad_err = g.acc("ERR");
        let bare = format!("{}", g.digits12());

        // 2-column TSV: BOTH study tokens start with PRJ (kills D16!), plus valid sample pair,
        // valid same-core assembly pair (not refused), and 4 shape-invalid rows (refused!).
        let syn_tsv = dir.path().join("syn_mixed.tsv");
        std::fs::write(
            &syn_tsv,
            format!(
                "{prj_ref}\t{prj_qry}\n\
                 {samea}\t{ers}\n\
                 {gca_same}\t{gcf_same}\n\
                 {bad_short_samn}\t{ers}\n\
                 {bare}\t{samea}\n\
                 NA\t{ers}\n\
                 study\t{bad_err}\t{prj_ref}\n"
            ),
        )
        .unwrap();

        // Also test JSONL refusal counts directly (1 valid pair + 2 refused rows).
        let syn_jsonl = dir.path().join("syn_mixed.jsonl");
        std::fs::write(
            &syn_jsonl,
            format!(
                "{}\n{}\n{}\n",
                serde_json::json!({"kind": "study", "a": prj_ref, "b": prj_qry}),
                serde_json::json!({"kind": "sample", "accessions": [samea]}),
                serde_json::json!({"kind": "sample", "accessions": [samea, bad_short_samn]}),
            ),
        )
        .unwrap();
        let (jmap, _) = SynonymMap::load(&[syn_jsonl]).unwrap();
        assert_eq!(jmap.pair_count(), 1);
        assert_eq!(jmap.refused_count(), 2);

        let ref_fa = dir.path().join("ref_fa");
        let q_fa = dir.path().join("q_fa");
        std::fs::create_dir_all(&ref_fa).unwrap();
        std::fs::create_dir_all(&q_fa).unwrap();
        let rid = g.genome_id("rd16");
        let qid = g.genome_id("qd16");
        write_fasta(&ref_fa, &rid, &[&g.dna(10_000)]);
        write_fasta(&q_fa, &qid, &[&g.dna(10_000)]);

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": rid,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "bioproject_accession": prj_ref,
            })],
        );
        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[serde_json::json!({
                "genome_id": qid,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "bioproject_accession": prj_qry,
            })],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            fasta_dir: Some(ref_fa),
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let out_dir = dir.path().join("out");
        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            query_fasta_dir: Some(q_fa),
            synonym_maps: vec![syn_tsv],
            out_dir: out_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res.summary.synonym_pairs_loaded, 2);
        assert_eq!(res.summary.synonym_rows_refused, 4);
        let sum_json: Value =
            serde_json::from_slice(&std::fs::read(out_dir.join("summary.json")).unwrap()).unwrap();
        assert_eq!(sum_json["synonym_pairs_loaded"], 2);
        assert_eq!(sum_json["synonym_rows_refused"], 4);

        let decisions = read_decisions(&res.decisions_path).unwrap();
        assert_eq!(decisions[0].disposition, Disposition::CertifiedClean);
        assert!(
            decisions[0]
                .study_tags
                .contains(&"SHARED_BIOPROJECT".to_string()),
            "D16: PRJ-only 2-column synonym pair must fire SHARED_BIOPROJECT"
        );
    }

    #[test]
    fn mash_distance_band_pins_default_edges_wilson_values_and_surviving_band_faults() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 8 (exact 5..=36 and 19..=62 edges) and faults N17, N18, N19, X01, X02, X03, X05.
        let mut near_calls = Vec::new();
        let mut near_band = Vec::new();
        let mut close_band = Vec::new();
        let mut close_calls = Vec::new();
        let mut clean = Vec::new();
        for m in 0..=100usize {
            let (d_pt, d_lo, d_hi) =
                mash_distance_band(1000 - m, 1000, 21, SKETCH_ERROR_BAND_Z, true);
            if d_pt == 0.0 || d_hi <= DEFAULT_NEAR_DUP_THRESHOLD {
                near_calls.push(m);
            }
            if d_lo <= DEFAULT_NEAR_DUP_THRESHOLD && DEFAULT_NEAR_DUP_THRESHOLD < d_hi {
                near_band.push(m);
            }
            if d_lo <= DEFAULT_CLOSE_RELATIVE_THRESHOLD && DEFAULT_CLOSE_RELATIVE_THRESHOLD < d_hi {
                close_band.push(m);
            }
            if d_lo > DEFAULT_NEAR_DUP_THRESHOLD && d_hi <= DEFAULT_CLOSE_RELATIVE_THRESHOLD {
                close_calls.push(m);
            }
            if d_lo > DEFAULT_CLOSE_RELATIVE_THRESHOLD {
                clean.push(m);
            }
        }
        assert_eq!(near_calls, (0..=4).collect::<Vec<_>>());
        assert_eq!(near_band, (5..=36).collect::<Vec<_>>());
        assert_eq!(close_band, (19..=62).collect::<Vec<_>>());
        assert!(close_calls.is_empty());
        assert_eq!(clean, (63..=100).collect::<Vec<_>>());

        // N18: pin mash_distance_band against independent hand-computed Wilson intervals.
        for (shared, seen) in [
            (1000, 1000),
            (995, 1000),
            (980, 1000),
            (950, 1000),
            (500, 1000),
        ] {
            let (d_pt, d_lo, d_hi) =
                mash_distance_band(shared, seen, 21, SKETCH_ERROR_BAND_Z, true);
            let p = shared as f64 / seen as f64;
            let n = seen as f64;
            let z = 3.5_f64;
            let z2 = z * z;
            let denom = 1.0 + z2 / n;
            let center = p + z2 / (2.0 * n);
            let half = z * (p * (1.0 - p) / n + z2 / (4.0 * n * n)).sqrt();
            let j_lo = ((center - half) / denom).clamp(0.0, 1.0);
            let j_hi = ((center + half) / denom).clamp(0.0, 1.0);
            let want_pt = cluster::mash_distance(p, 21);
            let want_lo = cluster::mash_distance(j_hi, 21).min(want_pt);
            let want_hi = cluster::mash_distance(j_lo, 21).max(want_pt);
            assert!((d_pt - want_pt).abs() < 1e-12);
            assert!((d_lo - want_lo).abs() < 1e-12);
            assert!((d_hi - want_hi).abs() < 1e-12);
        }

        // N19: search_max_distance reaches the outer edge of the band (m = 62, d_pt ~= 0.001548).
        let (d_62, d_62_lo, _) = mash_distance_band(938, 1000, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(d_62_lo <= DEFAULT_CLOSE_RELATIVE_THRESHOLD);
        let search_r = search_max_distance(
            DEFAULT_CLOSE_RELATIVE_THRESHOLD,
            21,
            1000,
            SKETCH_ERROR_BAND_Z,
        );
        assert!(
            search_r >= d_62,
            "search_max_distance ({search_r}) must reach m=62 edge ({d_62})"
        );
        let (d_63, d_63_lo, _) = mash_distance_band(937, 1000, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(d_63_lo > DEFAULT_CLOSE_RELATIVE_THRESHOLD);
        assert!(search_r < d_63);

        // N17: jaccard_counts on sketches shorter than sketch_size (tail elements counted in seen).
        assert_eq!(jaccard_counts(&[1, 2, 3, 4, 5], &[1, 2, 3], 1000), (3, 5));
        assert_eq!(jaccard_counts(&[1, 2, 3], &[1, 2, 3, 4, 5], 1000), (3, 5));
        let mut g = SynGen::new(2005);
        let short_a = g.dna(700);
        let short_b = g.mutate_exact(&short_a, 1);
        let space = KmerSpace::new(21);
        let sketch_of = |seq: &[u8]| -> Vec<u64> {
            let mut v = Vec::new();
            space.for_each_canonical(seq, |x| v.push(space.mix(x)));
            v.sort_unstable();
            v.dedup();
            v.truncate(1000);
            v
        };
        let sk_short_a = sketch_of(&short_a);
        let sk_short_b = sketch_of(&short_b);
        assert!(sk_short_a.len() < 1000 && sk_short_b.len() < 1000);
        let (sh_short, seen_short) = jaccard_counts(&sk_short_a, &sk_short_b, 1000);
        assert!(seen_short < 1000);
        assert!(
            ((sh_short as f64 / seen_short as f64)
                - cluster::jaccard(&sk_short_a, &sk_short_b, 1000))
            .abs()
                < 1e-12
        );

        // End-to-end screen killing X01, X02, X03, X05, and N19!
        let dir = tempfile::tempdir().unwrap();
        let base_sk: Vec<u64> = (5000..6000).map(|x| x * 100).collect();
        let make_m = |mm: usize, tag: u64| -> Vec<u64> {
            let mut s = base_sk.clone();
            for i in 0..mm {
                s[999 - i] = u64::MAX - tag * 10_000 - i as u64;
            }
            s.sort_unstable();
            s
        };

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[
                serde_json::json!({
                    "genome_id": g.genome_id("rfull"),
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": base_sk,
                }),
                serde_json::json!({
                    "genome_id": g.genome_id("rshort"),
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_short_a,
                }),
            ],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_x01 = g.genome_id("qx01");
        let q_x02 = g.genome_id("qx02");
        let q_x03 = g.genome_id("qx03");
        let q_x05_lo = g.genome_id("qx05lo");
        let q_x05_hi = g.genome_id("qx05hi");
        let q_n19 = g.genome_id("qn19");
        let q_m4 = g.genome_id("qm4");
        let q_m63 = g.genome_id("qm63");

        // Verify X01 pair has d_pt > 0.001 when exact, but d_lo <= 0.001 if wrongly treated as subsampled.
        let (x01_pt, x01_lo_sub, _) =
            mash_distance_band(sh_short, seen_short, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(x01_pt > DEFAULT_CLOSE_RELATIVE_THRESHOLD);
        assert!(x01_lo_sub <= DEFAULT_CLOSE_RELATIVE_THRESHOLD);

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({"genome_id": q_x01, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": sk_short_b}),
                serde_json::json!({"genome_id": q_x02, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": make_m(10, 1)}),
                serde_json::json!({"genome_id": q_x03, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": make_m(38, 2)}),
                serde_json::json!({"genome_id": q_x05_lo, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": make_m(5, 3)}),
                serde_json::json!({"genome_id": q_x05_hi, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": make_m(58, 4)}),
                serde_json::json!({"genome_id": q_n19, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": make_m(62, 5)}),
                serde_json::json!({"genome_id": q_m4, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": make_m(4, 6)}),
                serde_json::json!({"genome_id": q_m63, "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": make_m(63, 7)}),
            ],
        );
        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();

        // X01: complete 700 bp sketch stays a point above 0.001 -> CertifiedClean!
        assert_eq!(
            by_id[q_x01.as_str()].disposition,
            Disposition::CertifiedClean
        );
        // X02: point distance < 0.0005, upper bound > 0.0005 -> UNRESOLVED_OVERLAP!
        assert_eq!(
            by_id[q_x02.as_str()].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id[q_x02.as_str()]
                .unresolved_reasons
                .contains(&"near_dup_cutoff_error_band".to_string())
        );
        // X03: point distance < 0.001 (d_lo > 0.0005), upper bound > 0.001 -> UNRESOLVED_OVERLAP!
        assert_eq!(
            by_id[q_x03.as_str()].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id[q_x03.as_str()]
                .unresolved_reasons
                .contains(&"close_relative_cutoff_error_band".to_string())
        );
        // X05 & N19: m=5, m=58, m=62 inside z=3.5 band (outside at z=2.0 or without z in search_max_distance)!
        for qid in [q_x05_lo.as_str(), q_x05_hi.as_str(), q_n19.as_str()] {
            assert_eq!(
                by_id[qid].disposition,
                Disposition::ExcludedUnresolvedOverlap,
                "{qid} must be UNRESOLVED_OVERLAP at z=3.5"
            );
        }
        // Exact boundary confirmation: m=4 is ExcludedMashNearDup, m=63 is CertifiedClean!
        assert_eq!(
            by_id[q_m4.as_str()].disposition,
            Disposition::ExcludedMashNearDup
        );
        assert_eq!(
            by_id[q_m63.as_str()].disposition,
            Disposition::CertifiedClean
        );
    }

    #[test]
    fn normalization_edge_cases_kill_surviving_faults_n02_n03_n08_n09_n11_n14_n15() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers surviving faults N02, N03, N08, N09, N11, N14, N15.
        let mut g = SynGen::new(2006);

        // N03: '|'-separated list in EACH accession field.
        let (gca1, _, canon1) = g.asm_pair();
        let (gca2, _, canon2) = g.asm_pair();
        let mut want_asm = vec![canon1, canon2];
        want_asm.sort();
        assert_eq!(
            normalize_assembly_keys_checked(&[format!("{gca1}|{gca2}")]),
            (want_asm, 0)
        );

        let samn1 = g.acc("SAMN");
        let samn2 = g.acc("SAMN");
        let mut want_bio = vec![samn1.clone(), samn2.clone()];
        want_bio.sort();
        assert_eq!(
            normalize_biosample_keys_checked(&[format!("{samn1}|{samn2}")]),
            (want_bio, 0)
        );

        let err1 = g.acc("ERR");
        let srr1 = g.acc("SRR");
        let mut want_sra = vec![err1.clone(), srr1.clone()];
        want_sra.sort();
        assert_eq!(
            normalize_sra_keys_checked(&[format!("{err1}|{srr1}")]),
            (want_sra, 0)
        );

        let prj1 = g.acc("PRJNA");
        let prj2 = g.acc("PRJEB");
        let mut want_bp = vec![prj1.clone(), prj2.clone()];
        want_bp.sort();
        assert_eq!(
            normalize_bioproject_keys_checked(&[format!("{prj1}|{prj2}")]),
            (want_bp, 0)
        );

        let pmid1 = g.pmid();
        let pmid2 = g.pmid();
        let mut want_pmid = vec![pmid1.clone(), pmid2.clone()];
        want_pmid.sort();
        assert_eq!(
            normalize_pmid_keys_checked(&[format!("{pmid1}|{pmid2}")]),
            (want_pmid, 0)
        );

        // N11: BIOSAMPLE: prefixed BioSample token.
        let samea = g.acc("SAMEA");
        let mut want_pref = vec![samn1.clone(), samea.clone()];
        want_pref.sort();
        assert_eq!(
            normalize_biosample_keys_checked(&[
                format!("BIOSAMPLE:{samn1}"),
                format!("biosample:{samea}"),
            ]),
            (want_pref, 0)
        );

        // N08: 3-digit project ID counted malformed; 4-digit project ID accepted.
        let prj_3digit = g.short_acc("PRJNA");
        let prj_4digit = format!("{}{}", "PRJNA", g.rng.random_range(1000..9999));
        assert_eq!(
            normalize_bioproject_keys_checked(&[prj_3digit, prj_4digit.clone()]),
            (vec![prj_4digit], 1)
        );

        // N09 & N14: 4-digit paper ID and letter-only paper ID counted malformed; 5-digit accepted.
        let pmid_4digit = format!("{}", g.rng.random_range(1000..9999));
        let pmid_5digit = format!("{}", g.rng.random_range(10_000..99_999));
        assert_eq!(
            normalize_pmid_keys_checked(&[
                pmid_4digit,
                "ALPHAONLY".to_string(),
                "PMID:SYNWORD".to_string(),
                pmid_5digit.clone(),
            ]),
            (vec![pmid_5digit], 3)
        );

        // N02 & N15: punctuation+spaces strain and epithet "spp" (no period) certify distinct pairs clean.
        assert_eq!(normalize_strain(Some("- - / .")), None);
        assert_eq!(normalize_species(Some("Escherichia spp"), None), None);

        let dir = tempfile::tempdir().unwrap();
        let ref_fa = dir.path().join("ref_fa");
        let q_fa = dir.path().join("q_fa");
        std::fs::create_dir_all(&ref_fa).unwrap();
        std::fs::create_dir_all(&q_fa).unwrap();
        let r_n02 = g.genome_id("rn02");
        let q_n02 = g.genome_id("qn02");
        let r_n15 = g.genome_id("rn15");
        let q_n15 = g.genome_id("qn15");
        for (d, id) in [
            (&ref_fa, &r_n02),
            (&q_fa, &q_n02),
            (&ref_fa, &r_n15),
            (&q_fa, &q_n15),
        ] {
            write_fasta(d, id, &[&g.dna(15_000)]);
        }
        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[
                serde_json::json!({
                    "genome_id": r_n02,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "strain": "- - / .",
                }),
                serde_json::json!({
                    "genome_id": r_n15,
                    "species": "Escherichia spp",
                    "biosample_accession": g.acc("SAMN"),
                    "strain": "SYN-SPP-STRAIN",
                }),
            ],
        );
        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({
                    "genome_id": q_n02,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "strain": "- - / .",
                }),
                serde_json::json!({
                    "genome_id": q_n15,
                    "species": "Escherichia spp",
                    "biosample_accession": g.acc("SAMN"),
                    "strain": "SYN-SPP-STRAIN",
                }),
            ],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            fasta_dir: Some(ref_fa),
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            query_fasta_dir: Some(q_fa),
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();
        assert_eq!(
            by_id[q_n02.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert!(
            by_id[q_n02.as_str()]
                .ref_matches
                .strain_same_species
                .is_empty()
        );
        assert_eq!(
            by_id[q_n15.as_str()].disposition,
            Disposition::CertifiedClean
        );
        assert!(
            by_id[q_n15.as_str()]
                .ref_matches
                .strain_same_species
                .is_empty()
        );
    }

    #[test]
    fn top_k_dist_replaces_full_buffer_when_nearer_hits_arrive_later() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 9 (K03 at push_top_k_dist): nearer hits arriving after the 16 places
        // fill must displace farther hits so the query keeps the 16 nearest.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2010);

        let base_sk: Vec<u64> = (30_000..31_000).map(|x| x * 100).collect();
        let make_sk = |mismatches: usize, tag: u64| -> Vec<u64> {
            let mut s = base_sk.clone();
            for i in 0..mismatches {
                s[999 - i] = u64::MAX - (tag * 10_000) - i as u64;
            }
            s.sort_unstable();
            s
        };

        // Reference ids sort lexicographically: r000..r015 arrive first and fill all 16 slots
        // (r000 at 1 mismatch, r001..r015 at 3 mismatches); then r016 (0 mismatches) and
        // r017..r031 (2 mismatches) arrive later and must displace all 3-mismatch hits.
        let mut ref_rows = Vec::new();
        for i in 0..32usize {
            let rid = format!("syn_k03_r{i:03}");
            let mm = match i {
                0 => 1,
                1..=15 => 3,
                16 => 0,
                _ => 2,
            };
            ref_rows.push(serde_json::json!({
                "genome_id": rid,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": make_sk(mm, (i + 1) as u64),
            }));
        }

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(&ref_meta, &ref_rows);
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[serde_json::json!({
                "genome_id": "syn_k03_q",
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": base_sk,
            })],
        );

        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        assert_eq!(decisions.len(), 1);
        let d = &decisions[0];
        assert_eq!(d.disposition, Disposition::ExcludedMashNearDup);
        assert!(!d.certified_clean);
        assert_eq!(d.ref_matches.total_hits.near_dup, 32);
        assert_eq!(d.ref_matches.near_dup.len(), MAX_HITS_PER_LAYER);

        let got_ids: Vec<&str> = d
            .ref_matches
            .near_dup
            .iter()
            .map(|h| h.ref_id.as_str())
            .collect();
        let mut want_ids = vec!["syn_k03_r016".to_string(), "syn_k03_r000".to_string()];
        for i in 17..=30usize {
            want_ids.push(format!("syn_k03_r{i:03}"));
        }
        let want_refs: Vec<&str> = want_ids.iter().map(String::as_str).collect();
        assert_eq!(got_ids, want_refs);
        assert_eq!(d.ref_matches.near_dup[0].mash_distance, 0.0);
        assert!(d.ref_matches.near_dup[1].mash_distance > 0.0);
        assert!(d.ref_matches.near_dup[2].mash_distance > d.ref_matches.near_dup[1].mash_distance);
    }

    #[test]
    fn top_k_key_keeps_smallest_ids_across_interleaved_accessions() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 10 (K05 at push_top_k_key): 2 accessions whose hits interleave by id
        // must yield the 16 smallest reference ids.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2011);

        let (gca_1, _, canon_1) = g.asm_pair();
        let (gca_2, _, canon_2) = g.asm_pair();
        let (gca_first, gca_second) = if canon_1 < canon_2 {
            (gca_1, gca_2)
        } else {
            (gca_2, gca_1)
        };

        // Odd ids carry the lexicographically smaller accession so they arrive first and fill
        // all 16 slots; even ids carry the larger accession and arrive second.
        let mut ref_rows = Vec::new();
        for i in 0..32usize {
            let rid = format!("syn_k05_r{i:03}");
            let asm = if i % 2 == 1 { &gca_first } else { &gca_second };
            ref_rows.push(serde_json::json!({
                "genome_id": rid,
                "species": "Escherichia coli",
                "assembly_accession": asm,
                "biosample_accession": g.acc("SAMN"),
            }));
        }

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(&ref_meta, &ref_rows);
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[serde_json::json!({
                "genome_id": "syn_k05_q",
                "species": "Escherichia coli",
                "assembly_accession": format!("{gca_first};{gca_second}"),
                "biosample_accession": g.acc("SAMN"),
            })],
        );

        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        assert_eq!(decisions.len(), 1);
        let d = &decisions[0];
        assert_eq!(d.disposition, Disposition::ExcludedRefMetadata);
        assert!(!d.certified_clean);
        assert_eq!(d.ref_matches.total_hits.d1_assembly, 32);
        assert_eq!(d.ref_matches.d1_assembly.len(), MAX_HITS_PER_LAYER);

        let got_ids: Vec<&str> = d
            .ref_matches
            .d1_assembly
            .iter()
            .map(|h| h.ref_id.as_str())
            .collect();
        let want_ids: Vec<String> = (0..16usize).map(|i| format!("syn_k05_r{i:03}")).collect();
        let want_refs: Vec<&str> = want_ids.iter().map(String::as_str).collect();
        assert_eq!(got_ids, want_refs);
    }

    #[test]
    fn distance_hit_materializes_lower_bound_and_close_relative_band_label() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 11 (K07: distance_lo materialized from d_lo <= mash_distance) and
        // Finding 12 (K10: close-band hit carries cutoff_band = Some("close_relative_cutoff")).
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2012);

        let base_sk: Vec<u64> = (40_000..41_000).map(|x| x * 100).collect();
        let make_sk = |mismatches: usize, tag: u64| -> Vec<u64> {
            let mut s = base_sk.clone();
            for i in 0..mismatches {
                s[999 - i] = u64::MAX - (tag * 10_000) - i as u64;
            }
            s.sort_unstable();
            s
        };

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": "syn_k07_r0",
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": base_sk,
            })],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        // 2 mismatches -> near_dup; 20 mismatches -> near_dup_cutoff band;
        // 45 mismatches -> close_relative_cutoff band (d_lo > 0.0005 and d_lo <= 0.001 < d_hi).
        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({
                    "genome_id": "syn_k07_q_near",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": make_sk(2, 1),
                }),
                serde_json::json!({
                    "genome_id": "syn_k07_q_nband",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": make_sk(20, 2),
                }),
                serde_json::json!({
                    "genome_id": "syn_k10_q_cband",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": make_sk(45, 3),
                }),
            ],
        );

        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();

        let d_near = by_id["syn_k07_q_near"];
        assert_eq!(d_near.ref_matches.near_dup.len(), 1);
        let h_near = &d_near.ref_matches.near_dup[0];
        let (pt2, lo2, hi2) = mash_distance_band(998, 1000, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(h_near.distance_lo <= h_near.mash_distance);
        assert!(h_near.mash_distance < h_near.distance_hi);
        assert!((h_near.distance_lo - lo2).abs() < 1e-12);
        assert!((h_near.mash_distance - pt2).abs() < 1e-12);
        assert!((h_near.distance_hi - hi2).abs() < 1e-12);
        assert!(h_near.cutoff_band.is_none());

        let d_nband = by_id["syn_k07_q_nband"];
        assert_eq!(d_nband.ref_matches.cutoff_band.len(), 1);
        let h_nband = &d_nband.ref_matches.cutoff_band[0];
        let (pt20, lo20, hi20) = mash_distance_band(980, 1000, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(0.0 < h_nband.distance_lo && h_nband.distance_lo < h_nband.mash_distance);
        assert!(h_nband.mash_distance < h_nband.distance_hi);
        assert!((h_nband.distance_lo - lo20).abs() < 1e-12);
        assert!((h_nband.mash_distance - pt20).abs() < 1e-12);
        assert!((h_nband.distance_hi - hi20).abs() < 1e-12);
        assert_eq!(h_nband.cutoff_band.as_deref(), Some("near_dup_cutoff"));

        let d_cband = by_id["syn_k10_q_cband"];
        assert_eq!(d_cband.disposition, Disposition::ExcludedUnresolvedOverlap);
        assert!(!d_cband.certified_clean);
        assert_eq!(d_cband.ref_matches.cutoff_band.len(), 1);
        let h_cband = &d_cband.ref_matches.cutoff_band[0];
        let (pt45, lo45, hi45) = mash_distance_band(955, 1000, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(0.0 < h_cband.distance_lo && h_cband.distance_lo < h_cband.mash_distance);
        assert!(h_cband.mash_distance < h_cband.distance_hi);
        assert!((h_cband.distance_lo - lo45).abs() < 1e-12);
        assert!((h_cband.mash_distance - pt45).abs() < 1e-12);
        assert!((h_cband.distance_hi - hi45).abs() < 1e-12);
        assert_eq!(
            h_cband.cutoff_band.as_deref(),
            Some("close_relative_cutoff")
        );
    }

    #[test]
    fn within_batch_rep_external_band_goes_unresolved_and_non_rep_goes_d4() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 13 (W05: rep vs non-rep guard) and Finding 14 (W09: external band check).
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2013);

        let make_base = |offset: u64| -> Vec<u64> { (0..1000).map(|i| offset + i * 100).collect() };
        let mutate_range = |base: &[u64], start: usize, count: usize, tag: u64| -> Vec<u64> {
            let mut s = base.to_vec();
            for i in 0..count {
                s[start + i] = u64::MAX - tag * 10_000 - i as u64;
            }
            s.sort_unstable();
            s
        };

        let thresh = dir.path().join("thresh.json");
        std::fs::write(
            &thresh,
            r#"{
                "schema": "grm-dedup-thresholds-v1",
                "default": {"near_dup_threshold": 0.0005, "close_relative_threshold": 0.001},
                "species": {
                    "klebsiella_pneumoniae": {"near_dup_threshold": 0.005, "close_relative_threshold": 0.01}
                }
            }"#,
        )
        .unwrap();

        // Case A: component {syn_w_a1 (rep), syn_w_a2 (member)} linked by 2 mismatches, while
        // outside singleton syn_w_a3 sits at 25 mismatches from rep (d_lo <= 0.0005 < dist < d_hi)
        // and 27 mismatches from member. Rep goes UNRESOLVED_OVERLAP; member goes D4 without
        // CUTOFF_ERROR_BAND; outside singleton goes UNRESOLVED_OVERLAP.
        let base_a = make_base(10_000_000);
        let sk_a_rep = base_a.clone();
        let sk_a_mem = mutate_range(&base_a, 900, 2, 1);
        let sk_a_out = mutate_range(&base_a, 975, 25, 2);

        // Case B: component {syn_w_b1 (rep, t_a=0.005), syn_w_b2 (member, t_a=0.005)} linked by
        // shared BioSample with an internal band (181 mismatches -> had_band[rep] == true), plus
        // an outside query syn_w_b3 (t_b=0.0005) at 50 mismatches: inside search radius of t_a,
        // yet d_lo > t_min = 0.0005, so rep stays CertifiedClean.
        let base_b = make_base(20_000_000);
        let shared_bio_b = g.acc("SAMN");
        let sk_b_rep = base_b.clone();
        let sk_b_mem = mutate_range(&base_b, 800, 181, 3);
        let sk_b_out = mutate_range(&base_b, 950, 50, 4);
        let (d_b_out, d_b_out_lo, _) = mash_distance_band(950, 1000, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(d_b_out <= search_max_distance(0.005, 21, 1000, SKETCH_ERROR_BAND_Z));
        assert!(d_b_out_lo > 0.0005);

        // Case C: component {syn_w_c1 (rep), syn_w_c2 (member)} linked by shared BioSample where
        // only the non-representative member sits in the band with outside singleton syn_w_c3.
        let base_c_rep = make_base(30_000_000);
        let base_c_mem = make_base(40_000_000);
        let shared_bio_c = g.acc("SAMN");
        let sk_c_out = mutate_range(&base_c_mem, 988, 12, 5);

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({"genome_id": "syn_w_a1", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": sk_a_rep}),
                serde_json::json!({"genome_id": "syn_w_a2", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": sk_a_mem}),
                serde_json::json!({"genome_id": "syn_w_a3", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": sk_a_out}),
                serde_json::json!({"genome_id": "syn_w_b1", "species": "Klebsiella pneumoniae", "biosample_accession": shared_bio_b, "sketch_k21": sk_b_rep}),
                serde_json::json!({"genome_id": "syn_w_b2", "species": "Klebsiella pneumoniae", "biosample_accession": shared_bio_b, "sketch_k21": sk_b_mem}),
                serde_json::json!({"genome_id": "syn_w_b3", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": sk_b_out}),
                serde_json::json!({"genome_id": "syn_w_c1", "species": "Escherichia coli", "biosample_accession": shared_bio_c, "sketch_k21": base_c_rep}),
                serde_json::json!({"genome_id": "syn_w_c2", "species": "Escherichia coli", "biosample_accession": shared_bio_c, "sketch_k21": base_c_mem}),
                serde_json::json!({"genome_id": "syn_w_c3", "species": "Escherichia coli", "biosample_accession": g.acc("SAMN"), "sketch_k21": sk_c_out}),
            ],
        );

        let res = screen(&ScreenConfig {
            references: vec![],
            query: q_meta,
            thresholds: Some(thresh),
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();

        // Case A assertions
        let rep_a = by_id["syn_w_a1"];
        assert_eq!(rep_a.disposition, Disposition::ExcludedUnresolvedOverlap);
        assert!(!rep_a.certified_clean);
        assert!(
            rep_a
                .unresolved_reasons
                .contains(&"within_batch_near_dup_cutoff_error_band".to_string())
        );
        assert!(rep_a.review_tags.contains(&"CUTOFF_ERROR_BAND".to_string()));
        assert_eq!(
            rep_a.within_batch_representative_id.as_deref(),
            Some("syn_w_a1")
        );

        let mem_a = by_id["syn_w_a2"];
        assert_eq!(mem_a.disposition, Disposition::ExcludedWithinBatchDup);
        assert!(!mem_a.certified_clean);
        assert_eq!(
            mem_a.within_batch_representative_id.as_deref(),
            Some("syn_w_a1")
        );
        assert!(!mem_a.review_tags.contains(&"CUTOFF_ERROR_BAND".to_string()));
        assert!(
            !mem_a
                .matched_layers
                .contains(&"CUTOFF_ERROR_BAND".to_string())
        );

        let out_a = by_id["syn_w_a3"];
        assert_eq!(out_a.disposition, Disposition::ExcludedUnresolvedOverlap);
        assert!(!out_a.certified_clean);
        assert!(
            out_a
                .unresolved_reasons
                .contains(&"within_batch_near_dup_cutoff_error_band".to_string())
        );

        // Case B assertions
        let rep_b = by_id["syn_w_b1"];
        assert_eq!(rep_b.disposition, Disposition::CertifiedClean);
        assert!(rep_b.certified_clean);
        assert!(!rep_b.review_tags.contains(&"CUTOFF_ERROR_BAND".to_string()));
        assert_eq!(
            by_id["syn_w_b2"].disposition,
            Disposition::ExcludedWithinBatchDup
        );
        assert_eq!(by_id["syn_w_b3"].disposition, Disposition::CertifiedClean);

        // Case C assertions
        assert_eq!(by_id["syn_w_c1"].disposition, Disposition::CertifiedClean);
        assert!(by_id["syn_w_c1"].certified_clean);
        assert_eq!(
            by_id["syn_w_c2"].disposition,
            Disposition::ExcludedWithinBatchDup
        );
        assert!(!by_id["syn_w_c2"].certified_clean);
        assert_eq!(
            by_id["syn_w_c3"].disposition,
            Disposition::ExcludedUnresolvedOverlap
        );
        assert!(
            by_id["syn_w_c3"]
                .unresolved_reasons
                .contains(&"within_batch_near_dup_cutoff_error_band".to_string())
        );
    }

    #[test]
    fn excluded_decisions_serialize_certified_clean_false_and_single_d1_total_hits() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 15 (B02: certified_clean == false on excluded record), Finding 16
        // (Z01: layer total of 1 is serialized), and Finding 17 (Z02: record with 1 assembly hit
        // and no other keeps its total_hits object).
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2014);

        let (gca_shared, _, _) = g.asm_pair();
        let (gca_clean, _, _) = g.asm_pair();
        let sk_ref: Vec<u64> = (50_000..51_000).map(|x| x * 100).collect();
        let sk_q1: Vec<u64> = (60_000..61_000).map(|x| x * 100).collect();
        let sk_q2: Vec<u64> = (70_000..71_000).map(|x| x * 100).collect();

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": "syn_bz_ref",
                "species": "Escherichia coli",
                "assembly_accession": gca_shared,
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": sk_ref,
            })],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({
                    "genome_id": "syn_bz_q_d1",
                    "species": "Klebsiella pneumoniae",
                    "assembly_accession": gca_shared,
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_q1,
                }),
                serde_json::json!({
                    "genome_id": "syn_bz_q_clean",
                    "species": "Klebsiella pneumoniae",
                    "assembly_accession": gca_clean,
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_q2,
                }),
            ],
        );

        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();

        let decisions = read_decisions(&res.decisions_path).unwrap();
        let by_id: FxHashMap<&str, &QueryDecision> = decisions
            .iter()
            .map(|d| (d.genome_id.as_str(), d))
            .collect();

        let raw_lines: Vec<Value> = std::fs::read_to_string(&res.decisions_path)
            .unwrap()
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| serde_json::from_str(l).unwrap())
            .collect();
        let raw_by_id: FxHashMap<&str, &Value> = raw_lines
            .iter()
            .map(|v| (v["genome_id"].as_str().unwrap(), v))
            .collect();

        let d_excl = by_id["syn_bz_q_d1"];
        assert_eq!(d_excl.disposition, Disposition::ExcludedRefMetadata);
        assert!(!d_excl.certified_clean);
        assert_eq!(d_excl.ref_matches.d1_assembly.len(), 1);
        assert_eq!(d_excl.ref_matches.total_hits.d1_assembly, 1);

        let raw_excl = raw_by_id["syn_bz_q_d1"];
        assert_eq!(raw_excl["certified_clean"], serde_json::json!(false));
        let totals_obj = raw_excl["ref_matches"]
            .get("total_hits")
            .expect("total_hits must be serialized when d1_assembly == 1")
            .as_object()
            .unwrap();
        assert_eq!(totals_obj.len(), 1);
        assert_eq!(totals_obj["d1_assembly"], serde_json::json!(1));

        let d_clean = by_id["syn_bz_q_clean"];
        assert_eq!(d_clean.disposition, Disposition::CertifiedClean);
        assert!(d_clean.certified_clean);
        let raw_clean = raw_by_id["syn_bz_q_clean"];
        assert_eq!(raw_clean["certified_clean"], serde_json::json!(true));
        assert!(raw_clean["ref_matches"].get("total_hits").is_none());
    }

    #[test]
    fn summary_coverage_counts_fnv64_only_and_sha256_only_queries() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 18 (O01 at QueryCoverageCounts::observe): a query carrying only the
        // 64-bit fnv64_k31 digest must count in claim_scope ref_exact_kset_digest coverage.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2015);

        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": "syn_o01_ref",
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": "0123456789abcdef",
            })],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({
                    "genome_id": "syn_o01_q_fnv_only",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": "fedcba9876543210",
                }),
                serde_json::json!({
                    "genome_id": "syn_o01_q_sha_only",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sha256_k31": "a".repeat(64),
                }),
                serde_json::json!({
                    "genome_id": "syn_o01_q_none",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                }),
            ],
        );

        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let kset_cov = res
            .summary
            .claim_scope
            .checks_run
            .iter()
            .find(|c| c.check == "ref_exact_kset_digest")
            .expect("ref_exact_kset_digest must appear in claim_scope.checks_run");
        assert_eq!(kset_cov.references_covered, 1);
        assert_eq!(kset_cov.queries_covered, 2);
    }

    #[test]
    fn within_batch_near_dup_component_lists_mash_near_dup_reason() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers Finding 19 (R01 at reasons_from_mask): a near-copy component must list
        // "mash_near_dup" in components.json edge_reasons.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2016);

        let base_sk: Vec<u64> = (80_000..81_000).map(|x| x * 100).collect();
        let mut near_sk = base_sk.clone();
        near_sk[999] = u64::MAX - 101;
        near_sk[998] = u64::MAX - 102;
        near_sk.sort_unstable();

        let (gca_shared, _, _) = g.asm_pair();
        let sk_far_a: Vec<u64> = (90_000..91_000).map(|x| x * 100).collect();
        let sk_far_b: Vec<u64> = (100_000..101_000).map(|x| x * 100).collect();

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({
                    "genome_id": "syn_r01_m1",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": base_sk,
                }),
                serde_json::json!({
                    "genome_id": "syn_r01_m2",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": near_sk,
                }),
                serde_json::json!({
                    "genome_id": "syn_r01_a1",
                    "species": "Escherichia coli",
                    "assembly_accession": gca_shared,
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_far_a,
                }),
                serde_json::json!({
                    "genome_id": "syn_r01_a2",
                    "species": "Escherichia coli",
                    "assembly_accession": gca_shared,
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_far_b,
                }),
            ],
        );

        let out_dir = dir.path().join("out");
        let res = screen(&ScreenConfig {
            references: vec![],
            query: q_meta,
            out_dir: out_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        let comps: Vec<BatchComponent> =
            serde_json::from_slice(&std::fs::read(out_dir.join("components.json")).unwrap())
                .unwrap();
        assert_eq!(comps, res.components);
        assert_eq!(comps.len(), 2);

        let near_comp = comps
            .iter()
            .find(|c| c.representative_id == "syn_r01_m1")
            .expect("near-dup component must be written");
        assert_eq!(near_comp.members, vec!["syn_r01_m1", "syn_r01_m2"]);
        assert_eq!(near_comp.edge_reasons, vec!["mash_near_dup".to_string()]);

        let asm_comp = comps
            .iter()
            .find(|c| c.representative_id == "syn_r01_a1")
            .expect("assembly component must be written");
        assert_eq!(asm_comp.members, vec!["syn_r01_a1", "syn_r01_a2"]);
        assert_eq!(
            asm_comp.edge_reasons,
            vec!["assembly_accession".to_string()]
        );
    }

    #[test]
    fn candidate_search_catches_disjoint_prefix_64_at_close_cutoff_0015_and_s2000() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Pins exact BandSearchPlan prefix lengths computed from mash_distance_band and verifies
        // zero missed error-band pairs when the lowest 64 hashes are completely disjoint under
        // close_relative_threshold = 0.0015 (s = 1000) and default 0.001 (s = 2000).
        let plan_default = band_search_plan(
            DEFAULT_SKETCH_SIZE,
            DEFAULT_K_SKETCH,
            SKETCH_ERROR_BAND_Z,
            DEFAULT_CLOSE_RELATIVE_THRESHOLD,
        );
        assert!(matches!(
            plan_default,
            BandSearchPlan::Prefix {
                min_shared: 938,
                max_mismatches: 62,
                prefix_len: 63,
                ..
            }
        ));
        let plan_0015 = band_search_plan(1000, 21, SKETCH_ERROR_BAND_Z, 0.0015);
        assert!(matches!(
            plan_0015,
            BandSearchPlan::Prefix {
                min_shared: 914,
                max_mismatches: 86,
                prefix_len: 87,
                ..
            }
        ));
        let plan_s2000 = band_search_plan(2000, 21, SKETCH_ERROR_BAND_Z, 0.001);
        assert!(matches!(
            plan_s2000,
            BandSearchPlan::Prefix {
                min_shared: 1888,
                max_mismatches: 112,
                prefix_len: 113,
                ..
            }
        ));

        let make_prefix_disjoint_pair =
            |s: usize, ref_low_unique: usize, qry_low_unique: usize| -> (Vec<u64>, Vec<u64>) {
                let shared_n = s - ref_low_unique - qry_low_unique;
                let mut ref_sk: Vec<u64> = (1..=ref_low_unique as u64).map(|x| x * 2).collect();
                for x in 10_000..(10_000 + shared_n as u64) {
                    ref_sk.push(x);
                }
                for x in 50_000..(50_000 + qry_low_unique as u64) {
                    ref_sk.push(x);
                }
                let mut qry_sk: Vec<u64> = (1..=qry_low_unique as u64).map(|x| x * 2 + 1).collect();
                for x in 10_000..(10_000 + shared_n as u64) {
                    qry_sk.push(x);
                }
                for x in 80_000..(80_000 + ref_low_unique as u64) {
                    qry_sk.push(x);
                }
                assert_eq!(ref_sk.len(), s);
                assert_eq!(qry_sk.len(), s);
                (ref_sk, qry_sk)
            };

        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2178);

        // (a) Hosted-review pair at ~0.001601 under close cut-off 0.0015 whose lowest 64 hashes
        // are completely disjoint, plus exact outer band edge (m = 86, lowest 86 disjoint).
        let (ref_64, qry_64) = make_prefix_disjoint_pair(1000, 64, 0);
        let (sh64, seen64) = jaccard_counts(&ref_64, &qry_64, 1000);
        assert_eq!((sh64, seen64), (936, 1000));
        let (d64, lo64, hi64) = mash_distance_band(sh64, seen64, 21, SKETCH_ERROR_BAND_Z, true);
        assert!((d64 - 0.0016011).abs() < 1e-5);
        assert!(lo64 <= 0.0015 && 0.0015 < hi64);
        assert!(
            ref_64[..64].iter().all(|h| !qry_64[..64].contains(h)),
            "lowest 64 hashes must be completely disjoint"
        );

        let (ref_86, qry_86) = make_prefix_disjoint_pair(1000, 86, 0);
        let (sh86, seen86) = jaccard_counts(&ref_86, &qry_86, 1000);
        assert_eq!((sh86, seen86), (914, 1000));
        let (_, lo86, hi86) = mash_distance_band(sh86, seen86, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(lo86 <= 0.0015 && 0.0015 < hi86);
        assert!(ref_86[..86].iter().all(|h| !qry_86[..86].contains(h)));

        let ref_meta_0015 = dir.path().join("ref_0015.jsonl");
        write_jsonl_rows(
            &ref_meta_0015,
            &[
                serde_json::json!({
                    "genome_id": "syn_r178_ref64",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": ref_64,
                }),
                serde_json::json!({
                    "genome_id": "syn_r178_ref86",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": ref_86,
                }),
            ],
        );
        let idx_0015 = dir.path().join("idx_0015");
        build_index(&IndexConfig {
            metadata: vec![ref_meta_0015],
            out_dir: idx_0015.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_meta_0015 = dir.path().join("q_0015.jsonl");
        write_jsonl_rows(
            &q_meta_0015,
            &[
                serde_json::json!({
                    "genome_id": "syn_r178_q64",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": qry_64,
                }),
                serde_json::json!({
                    "genome_id": "syn_r178_q86",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": qry_86,
                }),
            ],
        );

        let res_0015 = screen(&ScreenConfig {
            references: vec![idx_0015.clone()],
            query: q_meta_0015.clone(),
            fallback_near_dup: 0.0005,
            fallback_close_relative: 0.0015,
            out_dir: dir.path().join("out_0015"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_0015.summary.index_hashes, 87);
        assert_eq!(res_0015.summary.funnel.certified_clean, 0);
        assert_eq!(res_0015.summary.funnel.UNRESOLVED_OVERLAP, 2);
        let dec_0015 = read_decisions(&res_0015.decisions_path).unwrap();
        let by_id_0015: FxHashMap<&str, &QueryDecision> =
            dec_0015.iter().map(|d| (d.genome_id.as_str(), d)).collect();
        for qid in ["syn_r178_q64", "syn_r178_q86"] {
            let d = by_id_0015[qid];
            assert_eq!(
                d.disposition,
                Disposition::ExcludedUnresolvedOverlap,
                "{qid}"
            );
            assert!(!d.certified_clean, "{qid}");
            assert!(
                d.unresolved_reasons
                    .contains(&"close_relative_cutoff_error_band".to_string()),
                "{qid}"
            );
            assert!(
                d.ref_matches
                    .cutoff_band
                    .iter()
                    .any(|h| h.cutoff_band.as_deref() == Some("close_relative_cutoff")),
                "{qid}"
            );
        }

        // Default setting (s = 1000, t_close = 0.001) keeps index_hashes == 64 (zero default overhead).
        let res_def = screen(&ScreenConfig {
            references: vec![idx_0015],
            query: q_meta_0015,
            out_dir: dir.path().join("out_def"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_def.summary.index_hashes, DEFAULT_INDEX_HASHES);

        // (b) 2,000-hash sketches at default cut-off 0.001 whose lowest 64 hashes differ completely
        // (104 mismatches and exact outer edge 112 mismatches) must both be caught and NOT clean.
        let (ref_2k_104, qry_2k_104) = make_prefix_disjoint_pair(2000, 64, 40);
        assert!(
            ref_2k_104[..64]
                .iter()
                .all(|h| !qry_2k_104[..64].contains(h))
        );
        let (ref_2k_112, qry_2k_112) = make_prefix_disjoint_pair(2000, 112, 0);
        assert!(
            ref_2k_112[..112]
                .iter()
                .all(|h| !qry_2k_112[..112].contains(h))
        );
        let (sh2k, seen2k) = jaccard_counts(&ref_2k_112, &qry_2k_112, 2000);
        assert_eq!((sh2k, seen2k), (1888, 2000));
        let (_, lo2k, hi2k) = mash_distance_band(sh2k, seen2k, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(
            lo2k <= DEFAULT_CLOSE_RELATIVE_THRESHOLD && DEFAULT_CLOSE_RELATIVE_THRESHOLD < hi2k
        );

        let ref_meta_2k = dir.path().join("ref_2k.jsonl");
        write_jsonl_rows(
            &ref_meta_2k,
            &[
                serde_json::json!({
                    "genome_id": "syn_r178_ref2k_104",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": ref_2k_104,
                }),
                serde_json::json!({
                    "genome_id": "syn_r178_ref2k_112",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": ref_2k_112,
                }),
            ],
        );
        let idx_2k = dir.path().join("idx_2k");
        build_index(&IndexConfig {
            metadata: vec![ref_meta_2k],
            sketch_size: 2000,
            out_dir: idx_2k.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_meta_2k = dir.path().join("q_2k.jsonl");
        write_jsonl_rows(
            &q_meta_2k,
            &[
                serde_json::json!({
                    "genome_id": "syn_r178_q2k_104",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": qry_2k_104,
                }),
                serde_json::json!({
                    "genome_id": "syn_r178_q2k_112",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": qry_2k_112,
                }),
            ],
        );

        let res_2k = screen(&ScreenConfig {
            references: vec![idx_2k],
            query: q_meta_2k,
            out_dir: dir.path().join("out_2k"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_2k.summary.sketch_size, 2000);
        assert_eq!(res_2k.summary.index_hashes, 113);
        assert_eq!(res_2k.summary.funnel.certified_clean, 0);
        assert_eq!(res_2k.summary.funnel.UNRESOLVED_OVERLAP, 2);
        let dec_2k = read_decisions(&res_2k.decisions_path).unwrap();
        for d in &dec_2k {
            assert_eq!(d.disposition, Disposition::ExcludedUnresolvedOverlap);
            assert!(!d.certified_clean);
            assert!(
                d.unresolved_reasons
                    .contains(&"close_relative_cutoff_error_band".to_string())
            );
        }
    }

    #[test]
    fn candidate_search_full_scan_boundary_predicates_and_within_batch_disjoint_prefix_64() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers:
        // (1) min_shared == 0 full-scan fallback at extreme cut-off and short sketch size,
        // (2) query-time full-scan fallback when SketchIndex was built with a narrower prefix,
        // (3) within-batch band detection for pairs whose lowest 64 hashes differ completely
        //     under near_dup = 0.0015 (s = 1000) and near_dup = 0.001 (s = 2000).
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2179);

        // (1a) Extreme cut-off at s = 1000: even 0 shared hashes sits inside the Wilson band.
        assert_eq!(
            min_shared_for_band(1000, 21, SKETCH_ERROR_BAND_Z, 1.0),
            Some(0)
        );
        assert_eq!(
            min_shared_for_band(1000, 21, SKETCH_ERROR_BAND_Z, 0.25),
            Some(0)
        );
        assert_eq!(
            band_search_plan(1000, 21, SKETCH_ERROR_BAND_Z, 0.25),
            BandSearchPlan::FullScan
        );
        let disj_ref: Vec<u64> = (1..=1000).map(|x| x * 2).collect();
        let disj_qry: Vec<u64> = (1..=1000).map(|x| x * 2 + 1).collect();
        let ref_meta_fs = dir.path().join("ref_fs.jsonl");
        write_jsonl_rows(
            &ref_meta_fs,
            &[serde_json::json!({
                "genome_id": "syn_r178_fs_ref",
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": disj_ref,
            })],
        );
        let idx_fs = dir.path().join("idx_fs");
        build_index(&IndexConfig {
            metadata: vec![ref_meta_fs],
            out_dir: idx_fs.clone(),
            ..Default::default()
        })
        .unwrap();
        let q_meta_fs = dir.path().join("q_fs.jsonl");
        write_jsonl_rows(
            &q_meta_fs,
            &[serde_json::json!({
                "genome_id": "syn_r178_fs_q",
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": disj_qry,
            })],
        );
        let res_fs = screen(&ScreenConfig {
            references: vec![idx_fs],
            query: q_meta_fs,
            fallback_near_dup: 0.0005,
            fallback_close_relative: 0.25,
            out_dir: dir.path().join("out_fs"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_fs.summary.index_hashes, 0);
        assert_eq!(res_fs.summary.funnel.certified_clean, 0);
        assert_eq!(res_fs.summary.funnel.UNRESOLVED_OVERLAP, 1);
        let dec_fs = read_decisions(&res_fs.decisions_path).unwrap();
        assert!(
            dec_fs[0]
                .unresolved_reasons
                .contains(&"close_relative_cutoff_error_band".to_string())
        );

        // (1b) Short sketch (s = 10) at cut-off 0.05 -> min_shared == 0 -> full-scan finds disjoint pair.
        assert_eq!(
            min_shared_for_band(10, 21, SKETCH_ERROR_BAND_Z, 0.05),
            Some(0)
        );
        let short_ref: Vec<u64> = (1..=10).map(|x| x * 2).collect();
        let short_qry: Vec<u64> = (1..=10).map(|x| x * 2 + 1).collect();
        let ref_meta_short = dir.path().join("ref_short.jsonl");
        write_jsonl_rows(
            &ref_meta_short,
            &[serde_json::json!({
                "genome_id": "syn_r178_short_ref",
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": short_ref,
            })],
        );
        let idx_short = dir.path().join("idx_short");
        build_index(&IndexConfig {
            metadata: vec![ref_meta_short],
            sketch_size: 10,
            out_dir: idx_short.clone(),
            ..Default::default()
        })
        .unwrap();
        let q_meta_short = dir.path().join("q_short.jsonl");
        write_jsonl_rows(
            &q_meta_short,
            &[serde_json::json!({
                "genome_id": "syn_r178_short_q",
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": short_qry,
            })],
        );
        let res_short = screen(&ScreenConfig {
            references: vec![idx_short],
            query: q_meta_short,
            fallback_near_dup: 0.0005,
            fallback_close_relative: 0.05,
            out_dir: dir.path().join("out_short"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_short.summary.index_hashes, 0);
        assert_eq!(res_short.summary.funnel.UNRESOLVED_OVERLAP, 1);

        // (2) Direct SketchIndex built with narrow prefix (64) falls back to full scan when
        // queried at max_distance requiring a wider prefix (m = 64 -> needed_prefix = 65 > 64).
        let mut narrow_ref: Vec<u64> = (1..=64).map(|x| x * 2).collect();
        narrow_ref.extend(10_000..10_936);
        let mut narrow_qry: Vec<u64> = (10_000..10_936).collect();
        narrow_qry.extend(50_000..50_064);
        assert!(
            narrow_ref[..64]
                .iter()
                .all(|h| !narrow_qry[..64].contains(h))
        );
        let narrow_idx = SketchIndex::build(vec![narrow_ref.clone()], 21, 1000, 64);
        let full_scan_idx = SketchIndex::build_full_scan(vec![narrow_ref.clone()], 21, 1000);
        assert!(full_scan_idx.is_full_scan());
        assert!(!narrow_idx.is_full_scan());
        assert_eq!(jaccard_counts(&narrow_ref, &narrow_qry, 1000), (936, 1000));
        let radius_936 = cluster::mash_distance(936.0 / 1000.0, 21);
        let boundary_hits = narrow_idx.query(&narrow_qry, radius_936);
        assert_eq!(
            boundary_hits.len(),
            1,
            "narrow SketchIndex must fall back to full scan at exact m_max == index_hashes boundary (needed_prefix = 65 > 64)"
        );
        let narrow_hits = narrow_idx.query(&narrow_qry, 0.0022);
        assert_eq!(
            narrow_hits.len(),
            1,
            "narrow SketchIndex must fall back to full scan when needed_prefix > index_hashes"
        );

        // (3a) Within-batch pair whose lowest 64 hashes differ completely under near_dup = 0.0015 (s = 1000).
        let q_wb_0015 = dir.path().join("q_wb_0015.jsonl");
        write_jsonl_rows(
            &q_wb_0015,
            &[
                serde_json::json!({
                    "genome_id": "syn_r178_wb1",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": narrow_ref,
                }),
                serde_json::json!({
                    "genome_id": "syn_r178_wb2",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": narrow_qry,
                }),
            ],
        );
        let res_wb_0015 = screen(&ScreenConfig {
            references: vec![],
            query: q_wb_0015,
            fallback_near_dup: 0.0015,
            fallback_close_relative: 0.002,
            out_dir: dir.path().join("out_wb_0015"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_wb_0015.summary.index_hashes, 87);
        assert_eq!(res_wb_0015.summary.funnel.certified_clean, 0);
        assert_eq!(res_wb_0015.summary.funnel.UNRESOLVED_OVERLAP, 2);
        for d in read_decisions(&res_wb_0015.decisions_path).unwrap() {
            assert_eq!(d.disposition, Disposition::ExcludedUnresolvedOverlap);
            assert!(
                d.unresolved_reasons
                    .contains(&"within_batch_near_dup_cutoff_error_band".to_string())
            );
        }

        // (3b) Within-batch pair at s = 2000, near_dup = 0.001 whose lowest 64 hashes differ completely.
        let mut wb2k_a: Vec<u64> = (1..=64).map(|x| x * 2).collect();
        wb2k_a.extend(10_000..11_896);
        wb2k_a.extend(50_000..50_040);
        let mut wb2k_b: Vec<u64> = (1..=40).map(|x| x * 2 + 1).collect();
        wb2k_b.extend(10_000..11_896);
        wb2k_b.extend(80_000..80_064);
        assert!(wb2k_a[..64].iter().all(|h| !wb2k_b[..64].contains(h)));
        let q_wb_2k = dir.path().join("q_wb_2k.jsonl");
        write_jsonl_rows(
            &q_wb_2k,
            &[
                serde_json::json!({
                    "genome_id": "syn_r178_wb2k_1",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": wb2k_a,
                }),
                serde_json::json!({
                    "genome_id": "syn_r178_wb2k_2",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": wb2k_b,
                }),
            ],
        );
        let res_wb_2k = screen(&ScreenConfig {
            references: vec![],
            query: q_wb_2k,
            fallback_near_dup: 0.001,
            fallback_close_relative: 0.002,
            sketch_size: 2000,
            out_dir: dir.path().join("out_wb_2k"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_wb_2k.summary.index_hashes, 113);
        assert_eq!(res_wb_2k.summary.funnel.certified_clean, 0);
        assert_eq!(res_wb_2k.summary.funnel.UNRESOLVED_OVERLAP, 2);
        for d in read_decisions(&res_wb_2k.decisions_path).unwrap() {
            assert_eq!(d.disposition, Disposition::ExcludedUnresolvedOverlap);
            assert!(
                d.unresolved_reasons
                    .contains(&"within_batch_near_dup_cutoff_error_band".to_string())
            );
        }
    }

    #[test]
    fn candidate_search_mixed_species_override_full_scan_and_exact_cutoff_boundary() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers:
        // (1) Species override reaching full-scan (near_dup = close_relative = 0.18) beside the
        //     default prefix cut-offs (0.0005 / 0.001) at index_hashes = 64 and 1000, with a pair
        //     sharing 0 hashes on both reference-index and within-batch paths.
        // (2) Exact cut-off equal to a pair's own Wilson lower bound d_lo (914 shared of 1000,
        //     lowest 86 hashes completely disjoint) on both reference-index and within-batch paths.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2186);

        assert_eq!(
            min_shared_for_band(1000, 21, SKETCH_ERROR_BAND_Z, 0.18),
            Some(0)
        );
        assert_eq!(
            band_search_plan(1000, 21, SKETCH_ERROR_BAND_Z, 0.18),
            BandSearchPlan::FullScan
        );

        let thresh_mixed = dir.path().join("thresh_mixed_018.json");
        std::fs::write(
            &thresh_mixed,
            r#"{
                "schema": "grm-dedup-thresholds-v1",
                "default": {"near_dup_threshold": 0.0005, "close_relative_threshold": 0.001},
                "species": {
                    "klebsiella_pneumoniae": {"near_dup_threshold": 0.18, "close_relative_threshold": 0.18}
                }
            }"#,
        )
        .unwrap();

        let sk_kp_a: Vec<u64> = (1..=1000).map(|x| x * 3).collect();
        let sk_kp_b: Vec<u64> = (1..=1000).map(|x| x * 3 + 1).collect();
        let sk_ecoli: Vec<u64> = (1..=1000).map(|x| x * 3 + 2).collect();
        assert_eq!(jaccard_counts(&sk_kp_a, &sk_kp_b, 1000), (0, 1000));
        assert_eq!(jaccard_counts(&sk_kp_a, &sk_ecoli, 1000), (0, 1000));
        assert_eq!(jaccard_counts(&sk_kp_b, &sk_ecoli, 1000), (0, 1000));

        // (1a) Reference-index path: species override 0.18 beside default, at index_hashes = 64 and 1000.
        let ref_meta = dir.path().join("ref_mixed.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": "syn_r186_ref_kp",
                "species": "Klebsiella pneumoniae",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": sk_kp_a,
            })],
        );
        let idx_mixed = dir.path().join("idx_mixed");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_mixed.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_ref_mixed = dir.path().join("q_ref_mixed.jsonl");
        write_jsonl_rows(
            &q_ref_mixed,
            &[
                serde_json::json!({
                    "genome_id": "syn_r186_q_kp",
                    "species": "Klebsiella pneumoniae",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_kp_b,
                }),
                serde_json::json!({
                    "genome_id": "syn_r186_q_ecoli",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_ecoli,
                }),
            ],
        );

        for requested_ih in [DEFAULT_INDEX_HASHES, 1000] {
            let res = screen(&ScreenConfig {
                references: vec![idx_mixed.clone()],
                query: q_ref_mixed.clone(),
                thresholds: Some(thresh_mixed.clone()),
                index_hashes: requested_ih,
                out_dir: dir.path().join(format!("out_ref_mixed_{requested_ih}")),
                ..Default::default()
            })
            .unwrap();
            assert_eq!(res.summary.index_hashes, requested_ih);
            assert_eq!(res.summary.funnel.certified_clean, 1);
            assert_eq!(res.summary.funnel.UNRESOLVED_OVERLAP, 1);
            let dec = read_decisions(&res.decisions_path).unwrap();
            let by_id: FxHashMap<&str, &QueryDecision> =
                dec.iter().map(|d| (d.genome_id.as_str(), d)).collect();
            assert_eq!(
                by_id["syn_r186_q_ecoli"].disposition,
                Disposition::CertifiedClean
            );
            let kp_dec = by_id["syn_r186_q_kp"];
            assert_eq!(kp_dec.disposition, Disposition::ExcludedUnresolvedOverlap);
            assert!(
                kp_dec
                    .unresolved_reasons
                    .contains(&"near_dup_cutoff_error_band".to_string())
            );
        }

        // (1b) Within-batch path: species override 0.18 beside default, at index_hashes = 64 and 1000.
        let q_wb_mixed = dir.path().join("q_wb_mixed.jsonl");
        write_jsonl_rows(
            &q_wb_mixed,
            &[
                serde_json::json!({
                    "genome_id": "syn_r186_wb_ecoli",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_ecoli,
                }),
                serde_json::json!({
                    "genome_id": "syn_r186_wb_kp1",
                    "species": "Klebsiella pneumoniae",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_kp_a,
                }),
                serde_json::json!({
                    "genome_id": "syn_r186_wb_kp2",
                    "species": "Klebsiella pneumoniae",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_kp_b,
                }),
            ],
        );

        for requested_ih in [DEFAULT_INDEX_HASHES, 1000] {
            let res = screen(&ScreenConfig {
                references: vec![],
                query: q_wb_mixed.clone(),
                thresholds: Some(thresh_mixed.clone()),
                index_hashes: requested_ih,
                out_dir: dir.path().join(format!("out_wb_mixed_{requested_ih}")),
                ..Default::default()
            })
            .unwrap();
            assert_eq!(res.summary.index_hashes, requested_ih);
            assert_eq!(res.summary.funnel.certified_clean, 1);
            assert_eq!(res.summary.funnel.UNRESOLVED_OVERLAP, 2);
            let dec = read_decisions(&res.decisions_path).unwrap();
            let by_id: FxHashMap<&str, &QueryDecision> =
                dec.iter().map(|d| (d.genome_id.as_str(), d)).collect();
            assert_eq!(
                by_id["syn_r186_wb_ecoli"].disposition,
                Disposition::CertifiedClean
            );
            for qid in ["syn_r186_wb_kp1", "syn_r186_wb_kp2"] {
                let d = by_id[qid];
                assert_eq!(d.disposition, Disposition::ExcludedUnresolvedOverlap);
                assert!(
                    d.unresolved_reasons
                        .contains(&"within_batch_near_dup_cutoff_error_band".to_string())
                );
            }
        }

        // (2) Cut-off strictly equal to a pair's own Wilson lower bound d_lo (914 shared of 1000,
        // lowest 86 hashes completely disjoint so reducing needed_prefix from 87 to 86 misses it).
        let mut ref_86: Vec<u64> = (1..=86).map(|x| x * 2).collect();
        ref_86.extend(10_000..10_914);
        let mut qry_86: Vec<u64> = (10_000..10_914).collect();
        qry_86.extend(80_000..80_086);
        assert_eq!(jaccard_counts(&ref_86, &qry_86, 1000), (914, 1000));
        assert!(ref_86[..86].iter().all(|h| !qry_86[..86].contains(h)));
        let (_, exact_d_lo, exact_d_hi) =
            mash_distance_band(914, 1000, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(exact_d_lo < exact_d_hi);
        assert_eq!(
            min_shared_for_band(1000, 21, SKETCH_ERROR_BAND_Z, exact_d_lo),
            Some(914)
        );

        // (2a) Reference-index path at exact_d_lo.
        let ref_meta_eq = dir.path().join("ref_eq.jsonl");
        write_jsonl_rows(
            &ref_meta_eq,
            &[serde_json::json!({
                "genome_id": "syn_r186_ref_eq",
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": ref_86,
            })],
        );
        let idx_eq = dir.path().join("idx_eq");
        build_index(&IndexConfig {
            metadata: vec![ref_meta_eq],
            out_dir: idx_eq.clone(),
            ..Default::default()
        })
        .unwrap();
        let q_meta_eq = dir.path().join("q_ref_eq.jsonl");
        write_jsonl_rows(
            &q_meta_eq,
            &[serde_json::json!({
                "genome_id": "syn_r186_q_eq",
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": qry_86,
            })],
        );
        let res_ref_eq = screen(&ScreenConfig {
            references: vec![idx_eq],
            query: q_meta_eq,
            fallback_near_dup: 0.0005,
            fallback_close_relative: exact_d_lo,
            out_dir: dir.path().join("out_ref_eq"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_ref_eq.summary.index_hashes, 87);
        assert_eq!(res_ref_eq.summary.funnel.certified_clean, 0);
        assert_eq!(res_ref_eq.summary.funnel.UNRESOLVED_OVERLAP, 1);
        let dec_ref_eq = read_decisions(&res_ref_eq.decisions_path).unwrap();
        assert!(
            dec_ref_eq[0]
                .unresolved_reasons
                .contains(&"close_relative_cutoff_error_band".to_string())
        );

        // (2b) Within-batch path at exact_d_lo.
        let q_wb_eq = dir.path().join("q_wb_eq.jsonl");
        write_jsonl_rows(
            &q_wb_eq,
            &[
                serde_json::json!({
                    "genome_id": "syn_r186_wb_eq1",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": ref_86,
                }),
                serde_json::json!({
                    "genome_id": "syn_r186_wb_eq2",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": qry_86,
                }),
            ],
        );
        let res_wb_eq = screen(&ScreenConfig {
            references: vec![],
            query: q_wb_eq,
            fallback_near_dup: exact_d_lo,
            fallback_close_relative: exact_d_lo,
            out_dir: dir.path().join("out_wb_eq"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_wb_eq.summary.index_hashes, 87);
        assert_eq!(res_wb_eq.summary.funnel.certified_clean, 0);
        assert_eq!(res_wb_eq.summary.funnel.UNRESOLVED_OVERLAP, 2);
        for d in read_decisions(&res_wb_eq.decisions_path).unwrap() {
            assert_eq!(d.disposition, Disposition::ExcludedUnresolvedOverlap);
            assert!(
                d.unresolved_reasons
                    .contains(&"within_batch_near_dup_cutoff_error_band".to_string())
            );
        }
    }

    #[test]
    fn within_batch_index_hashes_override_no_sketch_and_requested_prefix() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Covers:
        // (1) Single query holding species override 0.0015 in a within-batch run -> index_hashes == 87.
        // (2) Within-batch run with no query holding a sketch -> index_hashes falls back to
        //     ref_tables.sketch_index.index_hashes() across index_hashes = 1, 64, and 1000.
        // (3) Within-batch runs at default cut-offs with index_hashes = 64 and 1000 ->
        //     summary index_hashes preserves 64 and 1000 respectively.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2187);

        let sk_a: Vec<u64> = (1..=1000).map(|x| x * 2).collect();
        let sk_b: Vec<u64> = (1..=1000).map(|x| x * 2 + 1).collect();

        // (1) Exactly 1 query holds species override 0.0015 (prefix 87).
        let thresh_single = dir.path().join("thresh_single_0015.json");
        std::fs::write(
            &thresh_single,
            r#"{
                "schema": "grm-dedup-thresholds-v1",
                "default": {"near_dup_threshold": 0.0005, "close_relative_threshold": 0.001},
                "species": {
                    "klebsiella_pneumoniae": {"near_dup_threshold": 0.0015, "close_relative_threshold": 0.002}
                }
            }"#,
        )
        .unwrap();
        let q_single = dir.path().join("q_single_override.jsonl");
        write_jsonl_rows(
            &q_single,
            &[
                serde_json::json!({
                    "genome_id": "syn_r186_w03_ecoli",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_a,
                }),
                serde_json::json!({
                    "genome_id": "syn_r186_w03_kp",
                    "species": "Klebsiella pneumoniae",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_b,
                }),
            ],
        );
        let res_w03 = screen(&ScreenConfig {
            references: vec![],
            query: q_single,
            thresholds: Some(thresh_single),
            out_dir: dir.path().join("out_w03"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_w03.summary.index_hashes, 87);
        assert_eq!(res_w03.summary.funnel.certified_clean, 2);

        // (2) No query has a sketch -> within_batch_index_hashes is None -> fallback to
        //     ref_tables.sketch_index.index_hashes() across index_hashes = 1, 64, and 1000.
        let q_no_sketch = dir.path().join("q_no_sketch.jsonl");
        write_jsonl_rows(
            &q_no_sketch,
            &[
                serde_json::json!({
                    "genome_id": "syn_r186_w06_q1",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                }),
                serde_json::json!({
                    "genome_id": "syn_r186_w06_q2",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                }),
            ],
        );
        for requested_ih in [1usize, DEFAULT_INDEX_HASHES, 1000usize] {
            let res_w06 = screen(&ScreenConfig {
                references: vec![],
                query: q_no_sketch.clone(),
                fallback_near_dup: 0.0,
                fallback_close_relative: 0.0,
                index_hashes: requested_ih,
                out_dir: dir.path().join(format!("out_w06_zero_{requested_ih}")),
                ..Default::default()
            })
            .unwrap();
            assert_eq!(res_w06.summary.index_hashes, requested_ih);
        }
        for (requested_ih, expected_ih) in [
            (1usize, 63usize),
            (DEFAULT_INDEX_HASHES, DEFAULT_INDEX_HASHES),
            (1000usize, 1000usize),
        ] {
            let res_w06_def = screen(&ScreenConfig {
                references: vec![],
                query: q_no_sketch.clone(),
                index_hashes: requested_ih,
                out_dir: dir.path().join(format!("out_w06_def_{requested_ih}")),
                ..Default::default()
            })
            .unwrap();
            assert_eq!(res_w06_def.summary.index_hashes, expected_ih);
            assert!(res_w06_def.summary.index_hashes > 0);
        }

        // (3) Default cut-offs at requested index_hashes = 64 and 1000.
        let q_defaults = dir.path().join("q_wb_defaults.jsonl");
        write_jsonl_rows(
            &q_defaults,
            &[
                serde_json::json!({
                    "genome_id": "syn_r186_w07_q1",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_a,
                }),
                serde_json::json!({
                    "genome_id": "syn_r186_w07_q2",
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": sk_b,
                }),
            ],
        );
        for requested_ih in [DEFAULT_INDEX_HASHES, 1000] {
            let res_w07 = screen(&ScreenConfig {
                references: vec![],
                query: q_defaults.clone(),
                index_hashes: requested_ih,
                out_dir: dir.path().join(format!("out_w07_{requested_ih}")),
                ..Default::default()
            })
            .unwrap();
            assert_eq!(res_w07.summary.index_hashes, requested_ih);
            assert_eq!(res_w07.summary.funnel.certified_clean, 2);
        }
    }

    #[test]
    fn exact_kset_fnv_ref_match_agrees_on_shorter_k31_prefix_and_refuses_mismatches() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2201);
        let seq = g.dna(20_000);

        let ref_id_d1 = g.genome_id("ref_cnt");
        let q_id_d1 = g.genome_id("qry_fa");
        let ref_id_d2 = g.genome_id("ref_fa");
        let q_id_d2 = g.genome_id("qry_cnt");

        let q_fa_dir = dir.path().join("q_fa");
        let ref_fa_dir = dir.path().join("ref_fa");
        std::fs::create_dir_all(&q_fa_dir).unwrap();
        std::fs::create_dir_all(&ref_fa_dir).unwrap();
        let q_fna = write_fasta(&q_fa_dir, &q_id_d1, &[&seq]);
        let _ref_fna = write_fasta(&ref_fa_dir, &ref_id_d2, &[&seq]);

        // Build a synthetic counted.json k31 digest and 1,000-entry sketch via the FASTA fingerprint code (`kset::fingerprint_fasta`).
        let fp_counted = kset::fingerprint_fasta(&q_fna, 31, 21, species::SKETCH).unwrap();
        assert!(fp_counted.n_kmers > 1500);
        assert_eq!(
            fp_counted.sketch_k31.as_ref().unwrap().len(),
            species::SKETCH
        );
        let fp_short = kset::fingerprint_fasta(&q_fna, 31, 21, 500).unwrap();
        assert_eq!(fp_short.sketch_k31.as_ref().unwrap().len(), 500);
        assert_eq!(fp_short.fnv64_k31, fp_counted.fnv64_k31);
        assert_eq!(fp_short.n_kmers, fp_counted.n_kmers);

        let make_counted_file = |path: &Path, gid: &str, sketch: Option<Vec<u64>>| {
            let summary = CountSummary {
                k: 31,
                genomes: vec![species::Counted {
                    genome_id: gid.to_string(),
                    n_kmers: fp_counted.n_kmers,
                    stats: crate::fasta::SeqStats {
                        length: fp_counted.bp,
                        contigs: fp_counted.contigs,
                        gc: 0.5,
                        n50: fp_counted.bp,
                        ambiguous: 0,
                    },
                    catalog_version: String::new(),
                    kset_digest: Some(fp_counted.fnv64_k31.clone()),
                    sketch,
                    genes: vec![],
                }],
                missing_fasta: vec![],
                failed: vec![],
                pending: vec![],
            };
            std::fs::write(path, serde_json::to_vec(&summary).unwrap()).unwrap();
        };

        // Direction 1: shorter sketch on query (500 from FASTA vs 1,000 from counted.json ref).
        let counted_d1_path = dir.path().join("counted_d1.json");
        make_counted_file(&counted_d1_path, &ref_id_d1, fp_counted.sketch_k31.clone());
        let loaded_counted =
            load_counted_paths(std::slice::from_ref(&counted_d1_path), 31).unwrap();
        assert_eq!(
            loaded_counted[&ref_id_d1]
                .sketch_k31
                .as_ref()
                .unwrap()
                .len(),
            1000
        );

        let ref_meta_d1 = dir.path().join("ref_meta_d1.jsonl");
        write_jsonl_rows(
            &ref_meta_d1,
            &[serde_json::json!({
                "genome_id": ref_id_d1,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let idx_d1_dir = dir.path().join("idx_d1");
        build_index(&IndexConfig {
            metadata: vec![ref_meta_d1.clone()],
            counted: vec![counted_d1_path],
            sketch_size: 500,
            out_dir: idx_d1_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        let idx_d1 = load_index(&idx_d1_dir).unwrap();
        assert_eq!(idx_d1.manifest.sketch_size, 500);
        let ref_rec_d1 = &idx_d1.records[0];
        assert_eq!(ref_rec_d1.sketch_k31.as_ref().unwrap().len(), 1000);
        assert!(ref_rec_d1.sketch_k21.is_none());
        assert!(ref_rec_d1.sha256_k31.is_none());
        assert!(ref_rec_d1.assembly_sha256.is_none());

        let q_meta_d1 = dir.path().join("q_meta_d1.jsonl");
        write_jsonl_rows(
            &q_meta_d1,
            &[serde_json::json!({
                "genome_id": q_id_d1,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let res_d1 = screen(&ScreenConfig {
            references: vec![idx_d1_dir],
            query: q_meta_d1.clone(),
            query_fasta_dir: Some(q_fa_dir.clone()),
            sketch_size: 500,
            out_dir: dir.path().join("out_d1"),
            ..Default::default()
        })
        .unwrap();
        let dec_d1 = read_decisions(&res_d1.decisions_path).unwrap();
        assert_eq!(dec_d1.len(), 1);
        assert_eq!(dec_d1[0].disposition, Disposition::ExcludedExactKset);
        assert!(!dec_d1[0].certified_clean);
        assert!(dec_d1[0].matched_layers.contains(&"EXACT_KSET".to_string()));
        assert_eq!(dec_d1[0].ref_matches.exact_kset.len(), 1);
        assert_eq!(dec_d1[0].ref_matches.exact_kset[0].ref_id, ref_id_d1);
        assert_eq!(
            dec_d1[0].ref_matches.exact_kset[0].canonical_key.as_deref(),
            Some("fnv64_k31")
        );

        // Direction 2: shorter sketch on reference (500 from FASTA vs 1,000 from counted.json query).
        let ref_meta_d2_raw = dir.path().join("ref_meta_d2_raw.jsonl");
        write_jsonl_rows(
            &ref_meta_d2_raw,
            &[serde_json::json!({
                "genome_id": ref_id_d2,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let idx_d2_raw_dir = dir.path().join("idx_d2_raw");
        build_index(&IndexConfig {
            metadata: vec![ref_meta_d2_raw],
            fasta_dir: Some(ref_fa_dir),
            sketch_size: 500,
            out_dir: idx_d2_raw_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        let idx_d2_raw = load_index(&idx_d2_raw_dir).unwrap();
        let raw_ref_rec = &idx_d2_raw.records[0];
        assert_eq!(raw_ref_rec.sketch_k31.as_ref().unwrap().len(), 500);

        // Keep only FNV + 500-entry k31 sketch on the reference so only FNV exact-kset can link.
        let ref_meta_d2 = dir.path().join("ref_meta_d2.jsonl");
        write_jsonl_rows(
            &ref_meta_d2,
            &[serde_json::json!({
                "genome_id": raw_ref_rec.genome_id,
                "species": raw_ref_rec.species,
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": raw_ref_rec.fnv64_k31,
                "n_kmers": raw_ref_rec.n_kmers,
                "sketch_k31": raw_ref_rec.sketch_k31,
            })],
        );
        let idx_d2_dir = dir.path().join("idx_d2");
        build_index(&IndexConfig {
            metadata: vec![ref_meta_d2],
            sketch_size: 500,
            out_dir: idx_d2_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        let idx_d2 = load_index(&idx_d2_dir).unwrap();
        let ref_rec_d2 = &idx_d2.records[0];
        assert_eq!(ref_rec_d2.sketch_k31.as_ref().unwrap().len(), 500);
        assert!(ref_rec_d2.sketch_k21.is_none());
        assert!(ref_rec_d2.sha256_k31.is_none());
        assert!(ref_rec_d2.assembly_sha256.is_none());

        let counted_q_d2_path = dir.path().join("counted_q_d2.json");
        make_counted_file(&counted_q_d2_path, &q_id_d2, fp_counted.sketch_k31.clone());
        let q_meta_d2_seed = dir.path().join("q_meta_d2_seed.jsonl");
        write_jsonl_rows(
            &q_meta_d2_seed,
            &[serde_json::json!({
                "genome_id": q_id_d2,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let q_counted_idx_dir = dir.path().join("q_counted_idx");
        build_index(&IndexConfig {
            metadata: vec![q_meta_d2_seed.clone()],
            counted: vec![counted_q_d2_path],
            sketch_size: 500,
            out_dir: q_counted_idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        let q_counted_loaded = load_index(&q_counted_idx_dir).unwrap();
        assert_eq!(
            q_counted_loaded.records[0]
                .sketch_k31
                .as_ref()
                .unwrap()
                .len(),
            1000
        );
        assert!(q_counted_loaded.records[0].sketch_k21.is_none());
        assert!(q_counted_loaded.records[0].sha256_k31.is_none());

        let res_d2 = screen(&ScreenConfig {
            references: vec![idx_d2_dir.clone()],
            query: q_counted_idx_dir.join("records.jsonl"),
            sketch_size: 500,
            out_dir: dir.path().join("out_d2"),
            ..Default::default()
        })
        .unwrap();
        let dec_d2 = read_decisions(&res_d2.decisions_path).unwrap();
        assert_eq!(dec_d2.len(), 1);
        assert_eq!(dec_d2[0].disposition, Disposition::ExcludedExactKset);
        assert!(!dec_d2[0].certified_clean);
        assert!(dec_d2[0].matched_layers.contains(&"EXACT_KSET".to_string()));
        assert_eq!(dec_d2[0].ref_matches.exact_kset.len(), 1);
        assert_eq!(dec_d2[0].ref_matches.exact_kset[0].ref_id, ref_id_d2);
        assert_eq!(
            dec_d2[0].ref_matches.exact_kset[0].canonical_key.as_deref(),
            Some("fnv64_k31")
        );

        // Negative checks in both directions across the first (0), middle (250),
        // and last (499) shared prefix entries while keeping fnv64_k31 and n_kmers equal.
        for mut_idx in [0usize, 250, 499] {
            let mut mutated_sketch = fp_counted.sketch_k31.clone().unwrap();
            mutated_sketch[mut_idx] ^= 1;

            // Direction 1 negative check: shorter query (500) vs mutated longer ref (1,000).
            let counted_d1_neg_path = dir.path().join(format!("counted_d1_neg_{mut_idx}.json"));
            make_counted_file(
                &counted_d1_neg_path,
                &ref_id_d1,
                Some(mutated_sketch.clone()),
            );
            let idx_d1_neg_dir = dir.path().join(format!("idx_d1_neg_{mut_idx}"));
            build_index(&IndexConfig {
                metadata: vec![ref_meta_d1.clone()],
                counted: vec![counted_d1_neg_path],
                sketch_size: 500,
                out_dir: idx_d1_neg_dir.clone(),
                ..Default::default()
            })
            .unwrap();
            let res_d1_neg = screen(&ScreenConfig {
                references: vec![idx_d1_neg_dir],
                query: q_meta_d1.clone(),
                query_fasta_dir: Some(q_fa_dir.clone()),
                sketch_size: 500,
                out_dir: dir.path().join(format!("out_d1_neg_{mut_idx}")),
                ..Default::default()
            })
            .unwrap();
            let dec_d1_neg = read_decisions(&res_d1_neg.decisions_path).unwrap();
            assert_eq!(dec_d1_neg.len(), 1);
            assert!(
                dec_d1_neg[0].ref_matches.exact_kset.is_empty(),
                "d1 mismatch at shared index {mut_idx} must not link"
            );
            assert_eq!(dec_d1_neg[0].disposition, Disposition::CertifiedClean);
            assert!(dec_d1_neg[0].certified_clean);

            // Direction 2 negative check: mutated longer counted.json query (1,000) vs shorter ref (500).
            let counted_q_d2_neg_path = dir.path().join(format!("counted_q_d2_neg_{mut_idx}.json"));
            make_counted_file(&counted_q_d2_neg_path, &q_id_d2, Some(mutated_sketch));
            let q_counted_neg_idx_dir = dir.path().join(format!("q_counted_neg_idx_{mut_idx}"));
            build_index(&IndexConfig {
                metadata: vec![q_meta_d2_seed.clone()],
                counted: vec![counted_q_d2_neg_path],
                sketch_size: 500,
                out_dir: q_counted_neg_idx_dir.clone(),
                ..Default::default()
            })
            .unwrap();
            let res_d2_neg = screen(&ScreenConfig {
                references: vec![idx_d2_dir.clone()],
                query: q_counted_neg_idx_dir.join("records.jsonl"),
                sketch_size: 500,
                out_dir: dir.path().join(format!("out_d2_neg_{mut_idx}")),
                ..Default::default()
            })
            .unwrap();
            let dec_d2_neg = read_decisions(&res_d2_neg.decisions_path).unwrap();
            assert_eq!(dec_d2_neg.len(), 1);
            assert!(
                dec_d2_neg[0].ref_matches.exact_kset.is_empty(),
                "d2 mismatch at shared index {mut_idx} must not link"
            );
            assert_ne!(dec_d2_neg[0].disposition, Disposition::ExcludedExactKset);
        }
    }

    #[test]
    fn exact_kset_fnv_ref_match_refuses_empty_k31_sketch_with_nonzero_kmers() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2204);
        let seq = g.dna(20_000);

        let fa_dir = dir.path().join("fa");
        std::fs::create_dir_all(&fa_dir).unwrap();
        let seed_fna = write_fasta(&fa_dir, "syn_empty_ref_seed", &[&seq]);
        let fp = kset::fingerprint_fasta(&seed_fna, 31, 21, 500).unwrap();
        assert!(fp.n_kmers > 1500);
        let nonempty_sk = fp.sketch_k31.clone().unwrap();
        assert_eq!(nonempty_sk.len(), 500);

        let zero_fna = write_fasta(&fa_dir, "syn_empty_ref_zero", &[b"ACGTACGTAC"]);
        let fp_zero = kset::fingerprint_fasta(&zero_fna, 31, 21, 500).unwrap();
        assert_eq!(fp_zero.n_kmers, 0);
        assert_eq!(fp_zero.sketch_k31.as_deref(), Some(&[][..]));

        let synonyms = SynonymMap::default();
        let thresholds = ThresholdPolicy::load(
            None,
            DEFAULT_NEAR_DUP_THRESHOLD,
            DEFAULT_CLOSE_RELATIVE_THRESHOLD,
        )
        .unwrap();

        let make_rec = |genome_id: String,
                        biosample: String,
                        n_kmers: Option<u64>,
                        sketch_k31: Option<&[u64]>,
                        fnv: &str|
         -> IndexRecord {
            IndexRecord {
                genome_id,
                species: Some("Escherichia coli".to_string()),
                species_slug: Some("escherichia_coli".to_string()),
                assembly_accessions: Vec::new(),
                biosample_accessions: vec![biosample],
                sra_accessions: Vec::new(),
                bioproject_accessions: Vec::new(),
                pmids: Vec::new(),
                strain: None,
                subject_id: None,
                fnv64_k31: Some(fnv.to_string()),
                sha256_k31: None,
                assembly_sha256: None,
                n_kmers,
                contigs: None,
                bp: None,
                sketch_k21: None,
                sketch_k31: sketch_k31.map(|s| s.to_vec()),
            }
        };

        let eval_guard_case = |tag: &str,
                               ref_n_kmers: Option<u64>,
                               ref_sketch: Option<&[u64]>,
                               q_n_kmers: Option<u64>,
                               q_sketch: Option<&[u64]>,
                               fnv: &str,
                               g: &mut SynGen|
         -> QueryDecision {
            let ref_rec = make_rec(
                g.genome_id(&format!("ref_guard_{tag}")),
                g.acc("SAMN"),
                ref_n_kmers,
                ref_sketch,
                fnv,
            );
            let q_rec = make_rec(
                g.genome_id(&format!("qry_guard_{tag}")),
                g.acc("SAMN"),
                q_n_kmers,
                q_sketch,
                fnv,
            );
            let loaded = LoadedIndex {
                path: dir.path().join(format!("mem_idx_{tag}")),
                manifest: IndexManifest {
                    schema: INDEX_SCHEMA.to_string(),
                    source_label: "syn_guard".to_string(),
                    sealed_set_status: SEALED_SET_STATUS.to_string(),
                    k_digest: 31,
                    k_sketch: 21,
                    sketch_size: 500,
                    records_file: "records.jsonl".to_string(),
                    records_bytes: 0,
                    records_sha256: String::new(),
                    index_sha256: String::new(),
                    counts: IndexCounts {
                        records: 1,
                        ..Default::default()
                    },
                    per_species: BTreeMap::new(),
                },
                records: vec![ref_rec],
            };
            let ref_tables = RefTables::build(
                vec![loaded],
                &synonyms,
                &thresholds,
                21,
                500,
                DEFAULT_INDEX_HASHES,
            );
            let t_used = thresholds.for_species(q_rec.species_slug.as_deref());
            let mut scratch = QueryScratch::new(ref_tables.entries.len());
            let q_match = ref_tables.match_query(
                &q_rec,
                &synonyms,
                &t_used,
                &mut scratch,
                None,
                None,
                DEFAULT_K_SKETCH,
            );
            let (disp, unresolved_reasons) = match stage14_disposition(&q_match.layers) {
                Some(disp) => (disp, Vec::new()),
                None => {
                    let mut reasons = Vec::new();
                    if !q_rec.has_sequence_fingerprint() {
                        reasons.push("missing_sequence_fingerprint".to_string());
                    }
                    if !reasons.is_empty() {
                        (Disposition::ExcludedUnresolvedOverlap, reasons)
                    } else {
                        (Disposition::CertifiedClean, reasons)
                    }
                }
            };
            let missing_accessions = q_rec.missing_accessions();
            let mut tallies = ScreenTallies::new(1);
            tallies.build_decision(
                q_rec.genome_id,
                q_rec.species,
                q_rec.species_slug,
                q_rec.subject_id,
                missing_accessions,
                disp,
                unresolved_reasons,
                false,
                q_match.layers,
                None,
                t_used,
            )
        };

        let run_ref_e2e_case = |tag: &str,
                                ref_n_kmers: Option<u64>,
                                ref_sketch: Option<&[u64]>,
                                q_n_kmers: Option<u64>,
                                q_sketch: Option<&[u64]>,
                                fnv: &str,
                                g: &mut SynGen|
         -> QueryDecision {
            let ref_id = g.genome_id(&format!("ref_{tag}"));
            let q_id = g.genome_id(&format!("qry_{tag}"));

            let mut ref_obj = serde_json::json!({
                "genome_id": ref_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fnv,
            });
            if let Some(nk) = ref_n_kmers {
                ref_obj["n_kmers"] = serde_json::json!(nk);
            }
            if let Some(sk) = ref_sketch {
                ref_obj["sketch_k31"] = serde_json::json!(sk);
            }
            let ref_meta = dir.path().join(format!("ref_{tag}.jsonl"));
            write_jsonl_rows(&ref_meta, &[ref_obj]);
            let idx_dir = dir.path().join(format!("idx_{tag}"));
            build_index(&IndexConfig {
                metadata: vec![ref_meta],
                sketch_size: 500,
                out_dir: idx_dir.clone(),
                ..Default::default()
            })
            .unwrap();

            let mut q_obj = serde_json::json!({
                "genome_id": q_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fnv,
            });
            if let Some(nk) = q_n_kmers {
                q_obj["n_kmers"] = serde_json::json!(nk);
            }
            if let Some(sk) = q_sketch {
                q_obj["sketch_k31"] = serde_json::json!(sk);
            }
            let q_meta = dir.path().join(format!("q_{tag}.jsonl"));
            write_jsonl_rows(&q_meta, &[q_obj]);
            let res = screen(&ScreenConfig {
                references: vec![idx_dir],
                query: q_meta,
                sketch_size: 500,
                out_dir: dir.path().join(format!("out_{tag}")),
                ..Default::default()
            })
            .unwrap();
            let dec = read_decisions(&res.decisions_path).unwrap();
            assert_eq!(dec.len(), 1);
            dec.into_iter().next().unwrap()
        };

        let empty: &[u64] = &[];
        // Guard path: all 7 refusal cases carry both exact_kset and disposition assertions.
        // Direction 1: empty query sketch with n_kmers > 0 vs non-empty reference sketch -> refused.
        let d_q_empty = eval_guard_case(
            "q_empty_nz",
            Some(fp.n_kmers),
            Some(&nonempty_sk),
            Some(fp.n_kmers),
            Some(empty),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(d_q_empty.ref_matches.exact_kset.is_empty());
        assert_ne!(d_q_empty.disposition, Disposition::ExcludedExactKset);

        // Direction 2: non-empty query sketch vs empty reference sketch with n_kmers > 0 -> refused.
        let d_r_empty = eval_guard_case(
            "r_empty_nz",
            Some(fp.n_kmers),
            Some(empty),
            Some(fp.n_kmers),
            Some(&nonempty_sk),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(d_r_empty.ref_matches.exact_kset.is_empty());
        assert_ne!(d_r_empty.disposition, Disposition::ExcludedExactKset);

        // Both sides empty with n_kmers > 0 -> refused.
        let d_both_empty = eval_guard_case(
            "both_empty_nz",
            Some(fp.n_kmers),
            Some(empty),
            Some(fp.n_kmers),
            Some(empty),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(d_both_empty.ref_matches.exact_kset.is_empty());
        assert_ne!(d_both_empty.disposition, Disposition::ExcludedExactKset);

        // Asymmetric empty vs non-empty even when the empty side omits n_kmers -> refused.
        let d_q_empty_no_n = eval_guard_case(
            "q_empty_none",
            Some(fp.n_kmers),
            Some(&nonempty_sk),
            None,
            Some(empty),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(d_q_empty_no_n.ref_matches.exact_kset.is_empty());
        assert_ne!(d_q_empty_no_n.disposition, Disposition::ExcludedExactKset);

        let d_r_empty_no_n = eval_guard_case(
            "r_empty_none",
            None,
            Some(empty),
            Some(fp.n_kmers),
            Some(&nonempty_sk),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(d_r_empty_no_n.ref_matches.exact_kset.is_empty());
        assert_ne!(d_r_empty_no_n.disposition, Disposition::ExcludedExactKset);

        // Empty sketch with n_kmers > 0 against an absent sketch on the other side -> refused.
        let d_q_empty_vs_none = eval_guard_case(
            "q_empty_vs_none",
            Some(fp.n_kmers),
            None,
            Some(fp.n_kmers),
            Some(empty),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(d_q_empty_vs_none.ref_matches.exact_kset.is_empty());
        assert_ne!(
            d_q_empty_vs_none.disposition,
            Disposition::ExcludedExactKset
        );

        let d_r_empty_vs_none = eval_guard_case(
            "r_empty_vs_none",
            Some(fp.n_kmers),
            Some(empty),
            Some(fp.n_kmers),
            None,
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(d_r_empty_vs_none.ref_matches.exact_kset.is_empty());
        assert_ne!(
            d_r_empty_vs_none.disposition,
            Disposition::ExcludedExactKset
        );

        // Guard control: both sides empty with 0 k-mers still link via fnv64_k31.
        let d_both_zero = eval_guard_case(
            "both_empty_zero",
            Some(0),
            Some(empty),
            Some(0),
            Some(empty),
            &fp_zero.fnv64_k31,
            &mut g,
        );
        assert_eq!(d_both_zero.ref_matches.exact_kset.len(), 1);
        assert_eq!(d_both_zero.disposition, Disposition::ExcludedExactKset);

        // End-to-end build_index + screen check for the 0-k-mer control, with both exact_kset
        // and disposition assertions. A side with `sketch_k31: []` and no `n_kmers` beside its
        // digest stops on load; the `..._beside_kset_digest_stops_on_load_in_*` tests cover it.
        let d_both_zero_e2e = run_ref_e2e_case(
            "both_empty_zero_e2e",
            Some(0),
            Some(empty),
            Some(0),
            Some(empty),
            &fp_zero.fnv64_k31,
            &mut g,
        );
        assert_eq!(d_both_zero_e2e.ref_matches.exact_kset.len(), 1);
        assert_eq!(d_both_zero_e2e.disposition, Disposition::ExcludedExactKset);
    }

    #[test]
    fn exact_kset_fnv_within_batch_agrees_on_shorter_k31_prefix_and_refuses_mismatches() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2202);
        let seq = g.dna(20_000);

        let fa_dir = dir.path().join("fa");
        std::fs::create_dir_all(&fa_dir).unwrap();
        let seed_fna = write_fasta(&fa_dir, "syn_wb_seed", &[&seq]);
        let fp_counted = kset::fingerprint_fasta(&seed_fna, 31, 21, species::SKETCH).unwrap();
        assert!(fp_counted.n_kmers > 1500);
        assert_eq!(
            fp_counted.sketch_k31.as_ref().unwrap().len(),
            species::SKETCH
        );
        let fp_short = kset::fingerprint_fasta(&seed_fna, 31, 21, 500).unwrap();
        assert_eq!(fp_short.sketch_k31.as_ref().unwrap().len(), 500);

        let run_case = |case_tag: &str,
                        shorter_first: bool,
                        mutate_idx: Option<usize>,
                        g: &mut SynGen|
         -> ScreenResult {
            // Genome ids are sorted by compare_genome_ids inside screen(); pick
            // syn_wb_a_* < syn_wb_b_* so shorter_first places the 500-entry sketch
            // on qa (pa) and !shorter_first places it on qb (pb).
            let id_first = g.genome_id("wb_a");
            let id_second = g.genome_id("wb_b");
            assert_eq!(
                compare_genome_ids(&id_first, &id_second),
                std::cmp::Ordering::Less
            );
            let (fa_id, cnt_id) = if shorter_first {
                (id_first.clone(), id_second.clone())
            } else {
                (id_second.clone(), id_first.clone())
            };

            let case_fa_dir = dir.path().join(format!("fa_{case_tag}"));
            std::fs::create_dir_all(&case_fa_dir).unwrap();
            let _ = write_fasta(&case_fa_dir, &fa_id, &[&seq]);

            let mut cnt_sketch = fp_counted.sketch_k31.clone().unwrap();
            if let Some(idx) = mutate_idx {
                cnt_sketch[idx] ^= 1;
            }
            let counted_path = dir.path().join(format!("counted_{case_tag}.json"));
            let summary = CountSummary {
                k: 31,
                genomes: vec![species::Counted {
                    genome_id: cnt_id.clone(),
                    n_kmers: fp_counted.n_kmers,
                    stats: crate::fasta::SeqStats {
                        length: fp_counted.bp,
                        contigs: fp_counted.contigs,
                        gc: 0.5,
                        n50: fp_counted.bp,
                        ambiguous: 0,
                    },
                    catalog_version: String::new(),
                    kset_digest: Some(fp_counted.fnv64_k31.clone()),
                    sketch: Some(cnt_sketch),
                    genes: vec![],
                }],
                missing_fasta: vec![],
                failed: vec![],
                pending: vec![],
            };
            std::fs::write(&counted_path, serde_json::to_vec(&summary).unwrap()).unwrap();

            // Load the counted.json query through real load_counted_paths + build_index.
            let cnt_seed_meta = dir.path().join(format!("cnt_seed_{case_tag}.jsonl"));
            write_jsonl_rows(
                &cnt_seed_meta,
                &[serde_json::json!({
                    "genome_id": cnt_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                })],
            );
            let cnt_idx_dir = dir.path().join(format!("cnt_idx_{case_tag}"));
            build_index(&IndexConfig {
                metadata: vec![cnt_seed_meta],
                counted: vec![counted_path],
                sketch_size: 500,
                out_dir: cnt_idx_dir.clone(),
                ..Default::default()
            })
            .unwrap();
            let cnt_loaded = load_index(&cnt_idx_dir).unwrap();
            assert_eq!(
                cnt_loaded.records[0].sketch_k31.as_ref().unwrap().len(),
                1000
            );
            assert!(cnt_loaded.records[0].sketch_k21.is_none());
            assert!(cnt_loaded.records[0].sha256_k31.is_none());

            let cnt_line = std::fs::read_to_string(cnt_idx_dir.join("records.jsonl")).unwrap();
            let fa_row = serde_json::json!({
                "genome_id": fa_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            });
            let batch_meta = dir.path().join(format!("batch_{case_tag}.jsonl"));
            let mut combined = String::new();
            combined.push_str(&cnt_line);
            combined.push_str(&serde_json::to_string(&fa_row).unwrap());
            combined.push('\n');
            std::fs::write(&batch_meta, combined).unwrap();

            screen(&ScreenConfig {
                references: vec![],
                query: batch_meta,
                query_fasta_dir: Some(case_fa_dir),
                sketch_size: 500,
                out_dir: dir.path().join(format!("out_{case_tag}")),
                ..Default::default()
            })
            .unwrap()
        };

        // Positive checks in both orderings (500-entry sketch on qa, then on qb).
        for (tag, shorter_first) in [("pos_short_first", true), ("pos_short_second", false)] {
            let res = run_case(tag, shorter_first, None, &mut g);
            assert_eq!(res.components.len(), 1, "{tag}: expected 1 component");
            assert_eq!(res.components[0].members.len(), 2, "{tag}: 2 members");
            assert_eq!(
                res.components[0].edge_reasons,
                vec!["exact_kset_fnv64".to_string()],
                "{tag}: must link strictly via FNV exact-kset"
            );
            assert_eq!(res.summary.funnel.D4_within_batch_dup, 1);
            let dec = read_decisions(&res.decisions_path).unwrap();
            assert_eq!(dec.len(), 2);
            let dup_count = dec
                .iter()
                .filter(|d| {
                    d.disposition == Disposition::ExcludedWithinBatchDup
                        && d.matched_layers
                            .contains(&"D4_within_batch_dup".to_string())
                })
                .count();
            assert_eq!(dup_count, 1, "{tag}: expected 1 within-batch dup decision");
        }

        // Negative checks in both orderings across the first (0), middle (250),
        // and last (499) shared prefix entries.
        for mut_idx in [0usize, 250, 499] {
            for (tag, shorter_first) in [
                (format!("neg_short_first_{mut_idx}"), true),
                (format!("neg_short_second_{mut_idx}"), false),
            ] {
                let res = run_case(&tag, shorter_first, Some(mut_idx), &mut g);
                assert!(
                    res.components.is_empty(),
                    "{tag}: mutated prefix at index {mut_idx} must not link"
                );
                assert_eq!(res.summary.funnel.D4_within_batch_dup, 0);
                let dec = read_decisions(&res.decisions_path).unwrap();
                assert!(
                    dec.iter()
                        .all(|d| d.disposition != Disposition::ExcludedWithinBatchDup),
                    "{tag}: no query should be marked within-batch dup"
                );
            }
        }
    }

    #[test]
    fn exact_kset_fnv_within_batch_refuses_empty_k31_sketch_with_nonzero_kmers() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2205);
        let seq = g.dna(20_000);

        let fa_dir = dir.path().join("fa");
        std::fs::create_dir_all(&fa_dir).unwrap();
        let seed_fna = write_fasta(&fa_dir, "syn_empty_wb_seed", &[&seq]);
        let fp = kset::fingerprint_fasta(&seed_fna, 31, 21, 500).unwrap();
        assert!(fp.n_kmers > 1500);
        let nonempty_sk = fp.sketch_k31.clone().unwrap();
        assert_eq!(nonempty_sk.len(), 500);

        let zero_fna = write_fasta(&fa_dir, "syn_empty_wb_zero", &[b"ACGTACGTAC"]);
        let fp_zero = kset::fingerprint_fasta(&zero_fna, 31, 21, 500).unwrap();
        assert_eq!(fp_zero.n_kmers, 0);
        assert_eq!(fp_zero.sketch_k31.as_deref(), Some(&[][..]));

        let synonyms = SynonymMap::default();
        let default_thresholds = ResolvedThresholds {
            near_dup_threshold: DEFAULT_NEAR_DUP_THRESHOLD,
            close_relative_threshold: DEFAULT_CLOSE_RELATIVE_THRESHOLD,
            source: "default".to_string(),
        };

        let make_survivor = |query_idx: usize,
                             genome_id: String,
                             biosample: String,
                             n_kmers: Option<u64>,
                             sketch_k31: Option<&[u64]>,
                             fnv: &str|
         -> SurvivorRecord {
            SurvivorRecord {
                query_idx,
                genome_id,
                species: Some("Escherichia coli".to_string()),
                species_slug: Some("escherichia_coli".to_string()),
                assembly_accessions: Vec::new(),
                biosample_accessions: vec![biosample],
                sra_accessions: Vec::new(),
                assembly_sha256: None,
                sha256_k31: None,
                fnv64_k31: Some(fnv.to_string()),
                n_kmers,
                sketch_k21: None,
                sketch_k31: sketch_k31.map(|s| s.to_vec()),
                subject_id: None,
                missing_accessions: false,
                has_sequence_fingerprint: false,
                thresholds_used: default_thresholds.clone(),
            }
        };

        let eval_wb_guard_case = |tag: &str,
                                  a_n_kmers: Option<u64>,
                                  a_sketch: Option<&[u64]>,
                                  b_n_kmers: Option<u64>,
                                  b_sketch: Option<&[u64]>,
                                  fnv: &str,
                                  g: &mut SynGen|
         -> WithinBatchResult {
            let id_a = g.genome_id(&format!("wb_guard_a_{tag}"));
            let id_b = g.genome_id(&format!("wb_guard_b_{tag}"));
            assert_eq!(compare_genome_ids(&id_a, &id_b), std::cmp::Ordering::Less);
            let survivors = vec![
                make_survivor(0, id_a, g.acc("SAMN"), a_n_kmers, a_sketch, fnv),
                make_survivor(1, id_b, g.acc("SAMN"), b_n_kmers, b_sketch, fnv),
            ];
            build_within_batch_components(&survivors, &synonyms, 21, 500, DEFAULT_INDEX_HASHES)
        };

        let run_wb_e2e_case = |tag: &str,
                               a_n_kmers: Option<u64>,
                               a_sketch: Option<&[u64]>,
                               b_n_kmers: Option<u64>,
                               b_sketch: Option<&[u64]>,
                               fnv: &str,
                               g: &mut SynGen|
         -> ScreenResult {
            let id_a = g.genome_id(&format!("wb_a_{tag}"));
            let id_b = g.genome_id(&format!("wb_b_{tag}"));
            assert_eq!(compare_genome_ids(&id_a, &id_b), std::cmp::Ordering::Less);

            let mut row_a = serde_json::json!({
                "genome_id": id_a,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fnv,
            });
            if let Some(nk) = a_n_kmers {
                row_a["n_kmers"] = serde_json::json!(nk);
            }
            if let Some(sk) = a_sketch {
                row_a["sketch_k31"] = serde_json::json!(sk);
            }

            let mut row_b = serde_json::json!({
                "genome_id": id_b,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fnv,
            });
            if let Some(nk) = b_n_kmers {
                row_b["n_kmers"] = serde_json::json!(nk);
            }
            if let Some(sk) = b_sketch {
                row_b["sketch_k31"] = serde_json::json!(sk);
            }

            let q_meta = dir.path().join(format!("wb_{tag}.jsonl"));
            write_jsonl_rows(&q_meta, &[row_a, row_b]);
            screen(&ScreenConfig {
                references: vec![],
                query: q_meta,
                sketch_size: 500,
                out_dir: dir.path().join(format!("out_wb_{tag}")),
                ..Default::default()
            })
            .unwrap()
        };

        let empty: &[u64] = &[];
        // Guard path: all 7 refusal cases carry both components and assignment assertions.
        // Direction 1: side A empty with n_kmers > 0 vs side B non-empty -> refused.
        let wb_a_empty = eval_wb_guard_case(
            "a_empty_nz",
            Some(fp.n_kmers),
            Some(empty),
            Some(fp.n_kmers),
            Some(&nonempty_sk),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(wb_a_empty.components.is_empty());
        assert!(wb_a_empty.assignment.is_empty());

        // Direction 2: side A non-empty vs side B empty with n_kmers > 0 -> refused.
        let wb_b_empty = eval_wb_guard_case(
            "b_empty_nz",
            Some(fp.n_kmers),
            Some(&nonempty_sk),
            Some(fp.n_kmers),
            Some(empty),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(wb_b_empty.components.is_empty());
        assert!(wb_b_empty.assignment.is_empty());

        // Both sides empty with n_kmers > 0 -> refused.
        let wb_both_empty = eval_wb_guard_case(
            "both_empty_nz",
            Some(fp.n_kmers),
            Some(empty),
            Some(fp.n_kmers),
            Some(empty),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(wb_both_empty.components.is_empty());
        assert!(wb_both_empty.assignment.is_empty());

        // Asymmetric empty vs non-empty even when the empty side omits n_kmers -> refused.
        let wb_a_empty_no_n = eval_wb_guard_case(
            "a_empty_none",
            None,
            Some(empty),
            Some(fp.n_kmers),
            Some(&nonempty_sk),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(wb_a_empty_no_n.components.is_empty());
        assert!(wb_a_empty_no_n.assignment.is_empty());

        let wb_b_empty_no_n = eval_wb_guard_case(
            "b_empty_none",
            Some(fp.n_kmers),
            Some(&nonempty_sk),
            None,
            Some(empty),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(wb_b_empty_no_n.components.is_empty());
        assert!(wb_b_empty_no_n.assignment.is_empty());

        // Empty sketch with n_kmers > 0 against an absent sketch on the other side -> refused.
        let wb_a_empty_vs_none = eval_wb_guard_case(
            "a_empty_vs_none",
            Some(fp.n_kmers),
            Some(empty),
            Some(fp.n_kmers),
            None,
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(wb_a_empty_vs_none.components.is_empty());
        assert!(wb_a_empty_vs_none.assignment.is_empty());

        let wb_b_empty_vs_none = eval_wb_guard_case(
            "b_empty_vs_none",
            Some(fp.n_kmers),
            None,
            Some(fp.n_kmers),
            Some(empty),
            &fp.fnv64_k31,
            &mut g,
        );
        assert!(wb_b_empty_vs_none.components.is_empty());
        assert!(wb_b_empty_vs_none.assignment.is_empty());

        // Guard control: both sides empty with 0 k-mers still link via fnv64_k31.
        let wb_both_zero = eval_wb_guard_case(
            "both_empty_zero",
            Some(0),
            Some(empty),
            Some(0),
            Some(empty),
            &fp_zero.fnv64_k31,
            &mut g,
        );
        assert_eq!(wb_both_zero.components.len(), 1);
        assert_eq!(
            wb_both_zero.components[0].edge_reasons,
            vec!["exact_kset_fnv64".to_string()]
        );
        assert_eq!(wb_both_zero.assignment.len(), 2);

        // End-to-end screen check for the 0-k-mer control, with both components and
        // D4_within_batch_dup assertions. A side with `sketch_k31: []` and no `n_kmers` beside
        // its digest stops on load; the `..._beside_kset_digest_stops_on_load_in_*` tests cover it.
        let r_both_zero = run_wb_e2e_case(
            "both_empty_zero_e2e",
            Some(0),
            Some(empty),
            Some(0),
            Some(empty),
            &fp_zero.fnv64_k31,
            &mut g,
        );
        assert_eq!(r_both_zero.components.len(), 1);
        assert_eq!(
            r_both_zero.components[0].edge_reasons,
            vec!["exact_kset_fnv64".to_string()]
        );
        assert_eq!(r_both_zero.summary.funnel.D4_within_batch_dup, 1);
    }

    #[test]
    fn empty_k31_sketch_with_nonzero_kmers_stops_on_load_in_build_index() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2206);
        let seq = g.dna(20_000);

        let fa_dir = dir.path().join("fa");
        std::fs::create_dir_all(&fa_dir).unwrap();
        let seed_fna = write_fasta(&fa_dir, "syn_stop_idx_seed", &[&seq]);
        let fp = kset::fingerprint_fasta(&seed_fna, 31, 21, 500).unwrap();
        assert!(fp.n_kmers > 1500);

        let zero_fna = write_fasta(&fa_dir, "syn_stop_idx_zero", &[b"ACGTACGTAC"]);
        let fp_zero = kset::fingerprint_fasta(&zero_fna, 31, 21, 500).unwrap();
        assert_eq!(fp_zero.n_kmers, 0);
        assert_eq!(fp_zero.sketch_k31.as_deref(), Some(&[][..]));

        let write_counted =
            |path: &Path, genome_id: &str, n_kmers: u64, fnv: &str, sketch: Option<Vec<u64>>| {
                let summary = CountSummary {
                    k: 31,
                    genomes: vec![species::Counted {
                        genome_id: genome_id.to_string(),
                        n_kmers,
                        stats: crate::fasta::SeqStats {
                            length: fp.bp,
                            contigs: fp.contigs,
                            gc: 0.5,
                            n50: fp.bp,
                            ambiguous: 0,
                        },
                        catalog_version: String::new(),
                        kset_digest: Some(fnv.to_string()),
                        sketch,
                        genes: vec![],
                    }],
                    missing_fasta: vec![],
                    failed: vec![],
                    pending: vec![],
                };
                std::fs::write(path, serde_json::to_vec(&summary).unwrap()).unwrap();
            };

        let assert_err_msg = |err: anyhow::Error, expected_source: &str| {
            let msg = format!("{err:#}");
            assert!(
                msg.contains("sketch_k31") && msg.contains("n_kmers"),
                "expected sketch_k31/n_kmers error, got: {msg}"
            );
            assert!(
                msg.contains(expected_source),
                "expected error mentioning {expected_source:?}, got: {msg}"
            );
        };

        // 1. Broken counted.json stops on load directly and in build_index across sketch sizes
        //    100, 500, and 1000 (proving build_index stops before creating an index against which
        //    a FASTA copy of that genome could pass as certified_clean, whereas a valid counted.json
        //    excludes that FASTA copy as ExcludedExactKset).
        let q_fa_dir = dir.path().join("q_fa_copy");
        std::fs::create_dir_all(&q_fa_dir).unwrap();
        let copy_id = g.genome_id("fasta_copy");
        let _ = write_fasta(&q_fa_dir, &copy_id, &[&seq]);
        let copy_q_meta = dir.path().join("q_copy_meta.jsonl");
        write_jsonl_rows(
            &copy_q_meta,
            &[serde_json::json!({
                "genome_id": copy_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );

        let unref_id = g.genome_id("cnt_unref");
        let unref_counted = dir.path().join("counted_unref.json");
        write_counted(
            &unref_counted,
            &unref_id,
            fp.n_kmers,
            &fp.fnv64_k31,
            Some(Vec::new()),
        );
        let direct_cnt_err = load_counted_paths(std::slice::from_ref(&unref_counted), 31)
            .err()
            .unwrap();
        assert_err_msg(direct_cnt_err, "counted_unref.json");

        // Even when the broken counted.json genome is absent from metadata, load_counted_paths
        // stops build_index before creating out_dir.
        let good_meta = dir.path().join("good_meta.jsonl");
        write_jsonl_rows(
            &good_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("good_ref"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let unref_idx_dir = dir.path().join("idx_cnt_unref");
        let unref_build_err = build_index(&IndexConfig {
            metadata: vec![good_meta],
            counted: vec![unref_counted],
            out_dir: unref_idx_dir.clone(),
            ..Default::default()
        })
        .unwrap_err();
        assert_err_msg(unref_build_err, "counted_unref.json");
        assert!(!unref_idx_dir.exists());

        let fp_counted_full = kset::fingerprint_fasta(&seed_fna, 31, 21, species::SKETCH).unwrap();
        for sketch_size in [100usize, 500, 1000] {
            let ref_id = g.genome_id(&format!("cnt_ref_{sketch_size}"));
            let cnt_path = dir
                .path()
                .join(format!("counted_broken_{sketch_size}.json"));
            write_counted(
                &cnt_path,
                &ref_id,
                fp.n_kmers,
                &fp.fnv64_k31,
                Some(Vec::new()),
            );
            let ref_meta = dir.path().join(format!("cnt_ref_meta_{sketch_size}.jsonl"));
            write_jsonl_rows(
                &ref_meta,
                &[serde_json::json!({
                    "genome_id": ref_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                })],
            );
            let idx_dir = dir.path().join(format!("idx_cnt_broken_{sketch_size}"));
            let err = build_index(&IndexConfig {
                metadata: vec![ref_meta.clone()],
                counted: vec![cnt_path.clone()],
                sketch_size,
                out_dir: idx_dir.clone(),
                ..Default::default()
            })
            .unwrap_err();
            assert_err_msg(err, &format!("counted_broken_{sketch_size}.json"));
            assert!(!idx_dir.exists());
            assert!(!idx_dir.join("records.jsonl").exists());
            assert!(!idx_dir.join("manifest.json").exists());

            // Also stops before fingerprinting when --fasta-dir holds a matching FASTA copy.
            let ref_fa_dir = dir.path().join(format!("ref_fa_{sketch_size}"));
            std::fs::create_dir_all(&ref_fa_dir).unwrap();
            let _ = write_fasta(&ref_fa_dir, &ref_id, &[&seq]);
            let idx_fa_dir = dir.path().join(format!("idx_cnt_fa_broken_{sketch_size}"));
            let err_fa = build_index(&IndexConfig {
                metadata: vec![ref_meta.clone()],
                fasta_dir: Some(ref_fa_dir),
                counted: vec![cnt_path],
                sketch_size,
                out_dir: idx_fa_dir.clone(),
                ..Default::default()
            })
            .unwrap_err();
            assert_err_msg(err_fa, &format!("counted_broken_{sketch_size}.json"));
            assert!(!idx_fa_dir.exists());

            // Positive control at each sketch size: with a valid counted.json sketch, build_index
            // succeeds and screening the FASTA copy excludes it as ExcludedExactKset (not clean).
            let valid_cnt_path = dir.path().join(format!("counted_valid_{sketch_size}.json"));
            write_counted(
                &valid_cnt_path,
                &ref_id,
                fp_counted_full.n_kmers,
                &fp_counted_full.fnv64_k31,
                fp_counted_full.sketch_k31.clone(),
            );
            let valid_idx_dir = dir.path().join(format!("idx_cnt_valid_{sketch_size}"));
            build_index(&IndexConfig {
                metadata: vec![ref_meta],
                counted: vec![valid_cnt_path],
                sketch_size,
                out_dir: valid_idx_dir.clone(),
                ..Default::default()
            })
            .unwrap();
            let valid_res = screen(&ScreenConfig {
                references: vec![valid_idx_dir],
                query: copy_q_meta.clone(),
                query_fasta_dir: Some(q_fa_dir.clone()),
                sketch_size,
                out_dir: dir.path().join(format!("out_cnt_valid_{sketch_size}")),
                ..Default::default()
            })
            .unwrap();
            let valid_dec = read_decisions(&valid_res.decisions_path).unwrap();
            assert_eq!(valid_dec.len(), 1);
            assert_eq!(valid_dec[0].ref_matches.exact_kset.len(), 1);
            assert_eq!(valid_dec[0].disposition, Disposition::ExcludedExactKset);
        }

        // 2. Broken reference metadata row stops in parse_metadata_line (directly, unfiltered,
        //    and even when filtered out by --genome-ids allowlist).
        let broken_meta_id = g.genome_id("meta_broken");
        let broken_meta = dir.path().join("meta_broken.jsonl");
        write_jsonl_rows(
            &broken_meta,
            &[serde_json::json!({
                "genome_id": broken_meta_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp.fnv64_k31,
                "n_kmers": fp.n_kmers,
                "sketch_k31": [],
            })],
        );
        let direct_meta_err = read_metadata_jsonl(&broken_meta).unwrap_err();
        assert_err_msg(direct_meta_err, "metadata row");

        let idx_meta_broken = dir.path().join("idx_meta_broken");
        let err_meta = build_index(&IndexConfig {
            metadata: vec![broken_meta],
            out_dir: idx_meta_broken.clone(),
            ..Default::default()
        })
        .unwrap_err();
        assert_err_msg(err_meta, "metadata row");
        assert!(!idx_meta_broken.exists());

        let keep_id = g.genome_id("meta_keep");
        let drop_broken_id = g.genome_id("meta_filtered_broken");
        let mixed_meta = dir.path().join("meta_mixed_allowlist.jsonl");
        write_jsonl_rows(
            &mixed_meta,
            &[
                serde_json::json!({
                    "genome_id": keep_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                }),
                serde_json::json!({
                    "genome_id": drop_broken_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": fp.fnv64_k31,
                    "n_kmers": fp.n_kmers,
                    "sketch_k31": [],
                }),
            ],
        );
        let allowlist_path = dir.path().join("allowlist.txt");
        std::fs::write(&allowlist_path, format!("{keep_id}\n")).unwrap();
        let idx_allow = dir.path().join("idx_allow_broken");
        let err_allow = build_index(&IndexConfig {
            metadata: vec![mixed_meta],
            genome_ids: Some(allowlist_path),
            out_dir: idx_allow.clone(),
            ..Default::default()
        })
        .unwrap_err();
        assert_err_msg(err_allow, "metadata row");
        assert!(!idx_allow.exists());

        // 3. Split duplicate-ID metadata rows (row 1 has n_kmers > 0, row 2 has sketch_k31: [])
        //    stop before create_dir_all in build_index.
        let split_id = g.genome_id("meta_split");
        let split_meta = dir.path().join("meta_split.jsonl");
        write_jsonl_rows(
            &split_meta,
            &[
                serde_json::json!({
                    "genome_id": split_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": fp.fnv64_k31,
                    "n_kmers": fp.n_kmers,
                }),
                serde_json::json!({
                    "genome_id": split_id,
                    "sketch_k31": [],
                }),
            ],
        );
        assert_eq!(read_metadata_jsonl(&split_meta).unwrap().len(), 2);
        let idx_split = dir.path().join("idx_split_broken");
        let err_split = build_index(&IndexConfig {
            metadata: vec![split_meta],
            out_dir: idx_split.clone(),
            ..Default::default()
        })
        .unwrap_err();
        assert_err_msg(err_split, "merged metadata");
        assert!(!idx_split.exists());
        assert!(!idx_split.join("records.jsonl").exists());

        // 4. Metadata sketch_k31: [] (no n_kmers) merged with counted.json n_kmers > 0
        //    stops before create_dir_all in build_index.
        let merge_cnt_id = g.genome_id("meta_cnt_merge");
        let merge_meta = dir.path().join("meta_cnt_merge.jsonl");
        write_jsonl_rows(
            &merge_meta,
            &[serde_json::json!({
                "genome_id": merge_cnt_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k31": [],
            })],
        );
        let merge_counted = dir.path().join("counted_merge_valid.json");
        write_counted(
            &merge_counted,
            &merge_cnt_id,
            fp.n_kmers,
            &fp.fnv64_k31,
            None,
        );
        assert_eq!(read_metadata_jsonl(&merge_meta).unwrap().len(), 1);
        assert!(load_counted_paths(std::slice::from_ref(&merge_counted), 31).is_ok());
        let idx_merge_cnt = dir.path().join("idx_merge_cnt_broken");
        let err_merge_cnt = build_index(&IndexConfig {
            metadata: vec![merge_meta],
            counted: vec![merge_counted],
            out_dir: idx_merge_cnt.clone(),
            ..Default::default()
        })
        .unwrap_err();
        assert_err_msg(err_merge_cnt, "merged metadata and counted.json");
        assert!(!idx_merge_cnt.exists());
        assert!(!idx_merge_cnt.join("records.jsonl").exists());

        // 5. Control: 0 k-mers with empty sketch_k31 via counted.json and metadata loads cleanly
        //    and links as ExcludedExactKset.
        let zero_cnt_ref_id = g.genome_id("zero_cnt_ref");
        let zero_counted = dir.path().join("counted_zero.json");
        write_counted(
            &zero_counted,
            &zero_cnt_ref_id,
            0,
            &fp_zero.fnv64_k31,
            Some(Vec::new()),
        );
        let zero_ref_meta = dir.path().join("zero_ref_meta.jsonl");
        write_jsonl_rows(
            &zero_ref_meta,
            &[serde_json::json!({
                "genome_id": zero_cnt_ref_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let zero_idx_dir = dir.path().join("idx_zero_cnt");
        build_index(&IndexConfig {
            metadata: vec![zero_ref_meta],
            counted: vec![zero_counted],
            sketch_size: 500,
            out_dir: zero_idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let zero_q_meta = dir.path().join("zero_q_meta.jsonl");
        write_jsonl_rows(
            &zero_q_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("zero_q"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp_zero.fnv64_k31,
                "n_kmers": 0,
                "sketch_k31": [],
            })],
        );
        let zero_res = screen(&ScreenConfig {
            references: vec![zero_idx_dir],
            query: zero_q_meta,
            sketch_size: 500,
            out_dir: dir.path().join("out_zero_cnt"),
            ..Default::default()
        })
        .unwrap();
        let zero_dec = read_decisions(&zero_res.decisions_path).unwrap();
        assert_eq!(zero_dec.len(), 1);
        assert_eq!(zero_dec[0].ref_matches.exact_kset.len(), 1);
        assert_eq!(zero_dec[0].disposition, Disposition::ExcludedExactKset);

        // 6. Boundary: n_kmers = 1 with empty sketch_k31 stops on load as both a counted.json
        //    record and a metadata row, writing no index directory (kills NB1: n > 0 -> n > 1).
        let seq_one = g.dna(31);
        let one_fna = write_fasta(&fa_dir, "syn_stop_idx_one", &[&seq_one]);
        let fp_one = kset::fingerprint_fasta(&one_fna, 31, 21, 500).unwrap();
        assert_eq!(fp_one.n_kmers, 1);
        assert_eq!(fp_one.sketch_k31.as_deref().map(<[u64]>::len), Some(1));

        let one_cnt_id = g.genome_id("one_cnt_broken");
        let one_counted = dir.path().join("counted_one_broken.json");
        write_counted(
            &one_counted,
            &one_cnt_id,
            1,
            &fp_one.fnv64_k31,
            Some(Vec::new()),
        );
        let one_cnt_direct_err = load_counted_paths(std::slice::from_ref(&one_counted), 31)
            .err()
            .expect("n_kmers = 1 with empty sketch_k31 must stop in load_counted_paths");
        assert_err_msg(one_cnt_direct_err, "counted_one_broken.json");

        let one_ref_meta = dir.path().join("one_ref_meta.jsonl");
        write_jsonl_rows(
            &one_ref_meta,
            &[serde_json::json!({
                "genome_id": one_cnt_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let idx_one_cnt = dir.path().join("idx_one_cnt_broken");
        let err_one_cnt = build_index(&IndexConfig {
            metadata: vec![one_ref_meta],
            counted: vec![one_counted],
            out_dir: idx_one_cnt.clone(),
            ..Default::default()
        })
        .unwrap_err();
        assert_err_msg(err_one_cnt, "counted_one_broken.json");
        assert!(!idx_one_cnt.exists());

        let one_meta_id = g.genome_id("one_meta_broken");
        let one_meta = dir.path().join("meta_one_broken.jsonl");
        write_jsonl_rows(
            &one_meta,
            &[serde_json::json!({
                "genome_id": one_meta_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp_one.fnv64_k31,
                "n_kmers": 1,
                "sketch_k31": [],
            })],
        );
        let one_meta_direct_err = read_metadata_jsonl(&one_meta).unwrap_err();
        assert_err_msg(one_meta_direct_err, "metadata row");

        let idx_one_meta = dir.path().join("idx_one_meta_broken");
        let err_one_meta = build_index(&IndexConfig {
            metadata: vec![one_meta],
            out_dir: idx_one_meta.clone(),
            ..Default::default()
        })
        .unwrap_err();
        assert_err_msg(err_one_meta, "metadata row");
        assert!(!idx_one_meta.exists());
    }

    #[test]
    fn empty_k31_sketch_with_nonzero_kmers_stops_on_load_in_screen() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2207);
        let seq = g.dna(20_000);

        let fa_dir = dir.path().join("fa");
        std::fs::create_dir_all(&fa_dir).unwrap();
        let seed_fna = write_fasta(&fa_dir, "syn_stop_scr_seed", &[&seq]);
        let fp = kset::fingerprint_fasta(&seed_fna, 31, 21, 500).unwrap();
        assert!(fp.n_kmers > 1500);

        let zero_fna = write_fasta(&fa_dir, "syn_stop_scr_zero", &[b"ACGTACGTAC"]);
        let fp_zero = kset::fingerprint_fasta(&zero_fna, 31, 21, 500).unwrap();
        assert_eq!(fp_zero.n_kmers, 0);
        assert_eq!(fp_zero.sketch_k31.as_deref(), Some(&[][..]));

        let assert_err_and_no_outputs =
            |err: anyhow::Error, expected_source: &str, out_dir: &Path| {
                let msg = format!("{err:#}");
                assert!(
                    msg.contains("sketch_k31") && msg.contains("n_kmers"),
                    "expected sketch_k31/n_kmers error, got: {msg}"
                );
                assert!(
                    msg.contains(expected_source),
                    "expected error mentioning {expected_source:?}, got: {msg}"
                );
                assert!(!out_dir.exists());
                assert!(!out_dir.join("decisions.jsonl").exists());
                assert!(!out_dir.join("summary.json").exists());
                assert!(!out_dir.join("components.json").exists());
            };

        // 1. Pre-built reference index records.jsonl with valid SHA-256 receipts containing an
        //    empty sketch_k31 with n_kmers > 0 stops in load_index and screen without outputs.
        let broken_idx_dir = dir.path().join("prebuilt_broken_idx");
        std::fs::create_dir_all(&broken_idx_dir).unwrap();
        let broken_rec = IndexRecord {
            genome_id: g.genome_id("prebuilt_ref"),
            species: Some("Escherichia coli".to_string()),
            species_slug: Some("escherichia_coli".to_string()),
            assembly_accessions: Vec::new(),
            biosample_accessions: vec![g.acc("SAMN")],
            sra_accessions: Vec::new(),
            bioproject_accessions: Vec::new(),
            pmids: Vec::new(),
            strain: None,
            subject_id: None,
            fnv64_k31: Some(fp.fnv64_k31.clone()),
            sha256_k31: None,
            assembly_sha256: None,
            n_kmers: Some(fp.n_kmers),
            contigs: Some(fp.contigs),
            bp: Some(fp.bp),
            sketch_k21: None,
            sketch_k31: Some(Vec::new()),
        };
        let mut rec_bytes = serde_json::to_vec(&broken_rec).unwrap();
        rec_bytes.push(b'\n');
        let records_sha256 = sha256(&rec_bytes);
        let index_sha256 =
            compute_index_receipt(INDEX_SCHEMA, "prebuilt", 31, 21, 500, &records_sha256);
        let manifest = IndexManifest {
            schema: INDEX_SCHEMA.to_string(),
            source_label: "prebuilt".to_string(),
            sealed_set_status: SEALED_SET_STATUS.to_string(),
            k_digest: 31,
            k_sketch: 21,
            sketch_size: 500,
            records_file: "records.jsonl".to_string(),
            records_bytes: rec_bytes.len() as u64,
            records_sha256,
            index_sha256,
            counts: IndexCounts {
                records: 1,
                with_biosample_accession: 1,
                with_fnv64_k31: 1,
                ..Default::default()
            },
            per_species: BTreeMap::new(),
        };
        std::fs::write(broken_idx_dir.join("records.jsonl"), &rec_bytes).unwrap();
        std::fs::write(
            broken_idx_dir.join("manifest.json"),
            serde_json::to_vec_pretty(&manifest).unwrap(),
        )
        .unwrap();

        let load_err = load_index(&broken_idx_dir).unwrap_err();
        let load_msg = format!("{load_err:#}");
        assert!(load_msg.contains("sketch_k31") && load_msg.contains("n_kmers"));
        assert!(load_msg.contains("records.jsonl:1"));

        let q_copy_id = g.genome_id("qry_copy");
        let q_fa_dir = dir.path().join("q_fa_prebuilt");
        std::fs::create_dir_all(&q_fa_dir).unwrap();
        let _ = write_fasta(&q_fa_dir, &q_copy_id, &[&seq]);
        let q_copy_meta = dir.path().join("q_copy.jsonl");
        write_jsonl_rows(
            &q_copy_meta,
            &[serde_json::json!({
                "genome_id": q_copy_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let out_prebuilt = dir.path().join("out_prebuilt_broken");
        let err_prebuilt = screen(&ScreenConfig {
            references: vec![broken_idx_dir],
            query: q_copy_meta,
            query_fasta_dir: Some(q_fa_dir),
            sketch_size: 500,
            out_dir: out_prebuilt.clone(),
            ..Default::default()
        })
        .err()
        .expect("screen must stop on broken pre-built reference index");
        assert_err_and_no_outputs(err_prebuilt, "records.jsonl:1", &out_prebuilt);

        // Build one valid reference index for the query stop-on-load cases below.
        let valid_ref_meta = dir.path().join("valid_ref.jsonl");
        write_jsonl_rows(
            &valid_ref_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("valid_ref"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp.fnv64_k31,
                "n_kmers": fp.n_kmers,
                "sketch_k31": fp.sketch_k31,
            })],
        );
        let valid_idx_dir = dir.path().join("valid_ref_idx");
        build_index(&IndexConfig {
            metadata: vec![valid_ref_meta],
            sketch_size: 500,
            out_dir: valid_idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        // 2. Single broken query stops on load with no outputs.
        let single_q = dir.path().join("q_single_broken.jsonl");
        write_jsonl_rows(
            &single_q,
            &[serde_json::json!({
                "genome_id": g.genome_id("q_single_broken"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp.fnv64_k31,
                "n_kmers": fp.n_kmers,
                "sketch_k31": [],
            })],
        );
        let out_single = dir.path().join("out_single_broken");
        let err_single = screen(&ScreenConfig {
            references: vec![valid_idx_dir.clone()],
            query: single_q,
            sketch_size: 500,
            out_dir: out_single.clone(),
            ..Default::default()
        })
        .err()
        .expect("screen must stop on single broken query");
        assert_err_and_no_outputs(err_single, "metadata row", &out_single);

        // 3. Multi-query batch with valid query + broken query sharing fnv64_k31 stops before
        //    any match and writes no outputs.
        let batch_q = dir.path().join("q_batch_broken.jsonl");
        write_jsonl_rows(
            &batch_q,
            &[
                serde_json::json!({
                    "genome_id": g.genome_id("q_batch_valid"),
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": fp.fnv64_k31,
                    "n_kmers": fp.n_kmers,
                    "sketch_k31": fp.sketch_k31,
                }),
                serde_json::json!({
                    "genome_id": g.genome_id("q_batch_broken"),
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": fp.fnv64_k31,
                    "n_kmers": fp.n_kmers,
                    "sketch_k31": [],
                }),
            ],
        );
        let out_batch = dir.path().join("out_batch_broken");
        let err_batch = screen(&ScreenConfig {
            references: vec![valid_idx_dir.clone()],
            query: batch_q,
            sketch_size: 500,
            out_dir: out_batch.clone(),
            ..Default::default()
        })
        .err()
        .expect("screen must stop on broken query inside multi-query batch");
        assert_err_and_no_outputs(err_batch, "metadata row", &out_batch);

        // 4. Split duplicate-ID query rows in a multi-query batch (row 1 has n_kmers > 0,
        //    row 2 has sketch_k31: []) stop before create_dir_all in screen.
        let split_q_id = g.genome_id("q_split_broken");
        let split_q = dir.path().join("q_split_broken.jsonl");
        write_jsonl_rows(
            &split_q,
            &[
                serde_json::json!({
                    "genome_id": g.genome_id("q_split_valid"),
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": fp.fnv64_k31,
                    "n_kmers": fp.n_kmers,
                    "sketch_k31": fp.sketch_k31,
                }),
                serde_json::json!({
                    "genome_id": split_q_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": fp.fnv64_k31,
                    "n_kmers": fp.n_kmers,
                }),
                serde_json::json!({
                    "genome_id": split_q_id,
                    "sketch_k31": [],
                }),
            ],
        );
        assert_eq!(read_metadata_jsonl(&split_q).unwrap().len(), 3);
        let out_split = dir.path().join("out_split_broken");
        let err_split = screen(&ScreenConfig {
            references: vec![valid_idx_dir],
            query: split_q,
            sketch_size: 500,
            out_dir: out_split.clone(),
            ..Default::default()
        })
        .err()
        .expect("screen must stop on split broken query rows");
        assert_err_and_no_outputs(err_split, "merged query metadata", &out_split);
        assert!(!out_split.exists());

        // 5. Control: 0 k-mers with empty sketch_k31 across two within-batch queries loads
        //    cleanly and links into one component.
        let zero_wb_q = dir.path().join("q_zero_wb.jsonl");
        write_jsonl_rows(
            &zero_wb_q,
            &[
                serde_json::json!({
                    "genome_id": g.genome_id("q_zero_a"),
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": fp_zero.fnv64_k31,
                    "n_kmers": 0,
                    "sketch_k31": [],
                }),
                serde_json::json!({
                    "genome_id": g.genome_id("q_zero_b"),
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": fp_zero.fnv64_k31,
                    "n_kmers": 0,
                    "sketch_k31": [],
                }),
            ],
        );
        let zero_wb_res = screen(&ScreenConfig {
            references: vec![],
            query: zero_wb_q,
            sketch_size: 500,
            out_dir: dir.path().join("out_zero_wb"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(zero_wb_res.components.len(), 1);
        assert_eq!(
            zero_wb_res.components[0].edge_reasons,
            vec!["exact_kset_fnv64".to_string()]
        );
        assert_eq!(zero_wb_res.summary.funnel.D4_within_batch_dup, 1);
    }

    #[test]
    fn empty_k31_sketch_with_no_n_kmers_beside_kset_digest_stops_on_load_in_build_index() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2208);
        let seq = g.dna(20_000);
        let short_seq = g.dna(10);

        let fa_dir = dir.path().join("fa");
        std::fs::create_dir_all(&fa_dir).unwrap();
        let seed_fna = write_fasta(&fa_dir, "syn_nocount_idx_seed", &[&seq]);
        let fp = kset::fingerprint_fasta(&seed_fna, 31, 21, 500).unwrap();
        assert!(fp.n_kmers > 1500);

        let zero_fna = write_fasta(&fa_dir, "syn_nocount_idx_zero", &[&short_seq]);
        let fp_zero = kset::fingerprint_fasta(&zero_fna, 31, 21, 500).unwrap();
        assert_eq!(fp_zero.n_kmers, 0);
        assert_eq!(fp_zero.sketch_k31.as_deref(), Some(&[][..]));

        let no_count_text = "has empty sketch_k31 and no n_kmers beside its k-mer digest";
        let assert_no_count_err = |err: anyhow::Error, genome_id: &str, source: &str| {
            let msg = format!("{err:#}");
            let expected = format!("{genome_id}: {source} {no_count_text}");
            assert!(msg.contains(&expected), "expected {expected:?}, got: {msg}");
        };

        // 1. A reference metadata row with a k-mer digest under each accepted key beside
        //    `sketch_k31: []` and no `n_kmers` stops in read_metadata_jsonl and in build_index,
        //    with and without a FASTA copy under --fasta-dir, and writes no index directory.
        for (key, digest) in [
            ("fnv64_k31", fp.fnv64_k31.clone()),
            ("kset_digest", fp.fnv64_k31.clone()),
            ("sha256_k31", fp.sha256_k31.clone()),
        ] {
            let ref_id = g.genome_id(&format!("nocount_{key}"));
            let mut row = serde_json::json!({
                "genome_id": ref_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k31": [],
            });
            row[key] = serde_json::json!(digest);
            let meta = dir.path().join(format!("meta_nocount_{key}.jsonl"));
            write_jsonl_rows(&meta, &[row]);
            let direct_err = read_metadata_jsonl(&meta).unwrap_err();
            assert_no_count_err(direct_err, &ref_id, "metadata row");

            let idx_dir = dir.path().join(format!("idx_nocount_{key}"));
            let err = build_index(&IndexConfig {
                metadata: vec![meta.clone()],
                out_dir: idx_dir.clone(),
                ..Default::default()
            })
            .unwrap_err();
            assert_no_count_err(err, &ref_id, "metadata row");
            assert!(!idx_dir.exists());

            let ref_fa_dir = dir.path().join(format!("ref_fa_nocount_{key}"));
            std::fs::create_dir_all(&ref_fa_dir).unwrap();
            let _ = write_fasta(&ref_fa_dir, &ref_id, &[&seq]);
            let idx_fa_dir = dir.path().join(format!("idx_fa_nocount_{key}"));
            let err_fa = build_index(&IndexConfig {
                metadata: vec![meta],
                fasta_dir: Some(ref_fa_dir),
                out_dir: idx_fa_dir.clone(),
                ..Default::default()
            })
            .unwrap_err();
            assert_no_count_err(err_fa, &ref_id, "metadata row");
            assert!(!idx_fa_dir.exists());
        }

        // 2. The same shape as a counted.json genome stops too: counted.json requires `n_kmers`,
        //    so load_counted_paths and build_index stop on the missing field.
        let cnt_id = g.genome_id("nocount_cnt");
        let mut cnt_summary = serde_json::to_value(CountSummary {
            k: 31,
            genomes: vec![species::Counted {
                genome_id: cnt_id.clone(),
                n_kmers: fp.n_kmers,
                stats: crate::fasta::SeqStats {
                    length: fp.bp,
                    contigs: fp.contigs,
                    gc: 0.5,
                    n50: fp.bp,
                    ambiguous: 0,
                },
                catalog_version: String::new(),
                kset_digest: Some(fp.fnv64_k31.clone()),
                sketch: Some(Vec::new()),
                genes: vec![],
            }],
            missing_fasta: vec![],
            failed: vec![],
            pending: vec![],
        })
        .unwrap();
        assert!(
            cnt_summary["genomes"][0]
                .as_object_mut()
                .unwrap()
                .remove("n_kmers")
                .is_some()
        );
        let cnt_path = dir.path().join("counted_nocount.json");
        std::fs::write(&cnt_path, serde_json::to_vec(&cnt_summary).unwrap()).unwrap();
        let assert_missing_count = |err: anyhow::Error| {
            let msg = format!("{err:#}");
            assert!(
                msg.contains("counted_nocount.json") && msg.contains("missing field `n_kmers`"),
                "expected a missing n_kmers parse error, got: {msg}"
            );
        };
        let cnt_direct_err = load_counted_paths(std::slice::from_ref(&cnt_path), 31)
            .err()
            .expect("counted.json without n_kmers must stop in load_counted_paths");
        assert_missing_count(cnt_direct_err);

        let cnt_meta = dir.path().join("meta_nocount_cnt.jsonl");
        write_jsonl_rows(
            &cnt_meta,
            &[serde_json::json!({
                "genome_id": cnt_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let idx_cnt = dir.path().join("idx_nocount_cnt");
        let err_cnt = build_index(&IndexConfig {
            metadata: vec![cnt_meta],
            counted: vec![cnt_path],
            out_dir: idx_cnt.clone(),
            ..Default::default()
        })
        .unwrap_err();
        assert_missing_count(err_cnt);
        assert!(!idx_cnt.exists());

        // 3. Split duplicate-ID rows that each load alone (row 1 has `sketch_k31: []` and no
        //    digest, row 2 has the digest and no sketch) merge into the same shape and stop
        //    before build_index creates out_dir, under either digest key.
        for (key, digest) in [
            ("fnv64_k31", fp.fnv64_k31.clone()),
            ("sha256_k31", fp.sha256_k31.clone()),
        ] {
            let split_id = g.genome_id(&format!("nocount_split_{key}"));
            let mut digest_row = serde_json::json!({ "genome_id": split_id });
            digest_row[key] = serde_json::json!(digest);
            let split_meta = dir.path().join(format!("meta_nocount_split_{key}.jsonl"));
            write_jsonl_rows(
                &split_meta,
                &[
                    serde_json::json!({
                        "genome_id": split_id,
                        "species": "Escherichia coli",
                        "biosample_accession": g.acc("SAMN"),
                        "sketch_k31": [],
                    }),
                    digest_row,
                ],
            );
            assert_eq!(read_metadata_jsonl(&split_meta).unwrap().len(), 2);
            let idx_split = dir.path().join(format!("idx_nocount_split_{key}"));
            let err_split = build_index(&IndexConfig {
                metadata: vec![split_meta],
                out_dir: idx_split.clone(),
                ..Default::default()
            })
            .unwrap_err();
            assert_no_count_err(err_split, &split_id, "merged metadata");
            assert!(!idx_split.exists());
        }

        // 4. Controls that load: a digest with `n_kmers: 0` and `sketch_k31: []`, a row with
        //    `sketch_k31: []` and no digest, a digest with no sketch and no `n_kmers`, and a
        //    digest with a full sketch and no `n_kmers`.
        let zero_ref_id = g.genome_id("nocount_zero_ref");
        let zero_meta = dir.path().join("meta_nocount_zero.jsonl");
        write_jsonl_rows(
            &zero_meta,
            &[serde_json::json!({
                "genome_id": zero_ref_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp_zero.fnv64_k31,
                "n_kmers": 0,
                "sketch_k31": [],
            })],
        );
        assert_eq!(read_metadata_jsonl(&zero_meta).unwrap().len(), 1);
        let zero_idx = dir.path().join("idx_nocount_zero");
        build_index(&IndexConfig {
            metadata: vec![zero_meta],
            sketch_size: 500,
            out_dir: zero_idx.clone(),
            ..Default::default()
        })
        .unwrap();
        let zero_q = dir.path().join("q_nocount_zero.jsonl");
        write_jsonl_rows(
            &zero_q,
            &[serde_json::json!({
                "genome_id": g.genome_id("nocount_zero_q"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp_zero.fnv64_k31,
                "n_kmers": 0,
                "sketch_k31": [],
            })],
        );
        let zero_res = screen(&ScreenConfig {
            references: vec![zero_idx],
            query: zero_q,
            sketch_size: 500,
            out_dir: dir.path().join("out_nocount_zero"),
            ..Default::default()
        })
        .unwrap();
        let zero_dec = read_decisions(&zero_res.decisions_path).unwrap();
        assert_eq!(zero_dec.len(), 1);
        assert_eq!(zero_dec[0].ref_matches.exact_kset.len(), 1);
        assert_eq!(zero_dec[0].disposition, Disposition::ExcludedExactKset);

        let bare_id = g.genome_id("nocount_no_digest");
        let bare_meta = dir.path().join("meta_nocount_no_digest.jsonl");
        write_jsonl_rows(
            &bare_meta,
            &[serde_json::json!({
                "genome_id": bare_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k31": [],
            })],
        );
        let bare_idx = dir.path().join("idx_nocount_no_digest");
        build_index(&IndexConfig {
            metadata: vec![bare_meta],
            out_dir: bare_idx.clone(),
            ..Default::default()
        })
        .unwrap();
        let bare_loaded = load_index(&bare_idx).unwrap();
        assert_eq!(bare_loaded.records.len(), 1);
        assert_eq!(bare_loaded.records[0].genome_id, bare_id);
        assert_eq!(bare_loaded.records[0].n_kmers, None);
        assert_eq!(bare_loaded.records[0].sketch_k31.as_deref(), Some(&[][..]));

        // The digest-only reference excludes a FASTA copy of its genome as ExcludedExactKset.
        let digest_only_meta = dir.path().join("meta_nocount_digest_only.jsonl");
        write_jsonl_rows(
            &digest_only_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("nocount_digest_only"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp.fnv64_k31,
            })],
        );
        let digest_only_idx = dir.path().join("idx_nocount_digest_only");
        build_index(&IndexConfig {
            metadata: vec![digest_only_meta],
            sketch_size: 500,
            out_dir: digest_only_idx.clone(),
            ..Default::default()
        })
        .unwrap();
        let copy_id = g.genome_id("nocount_fasta_copy");
        let q_fa_dir = dir.path().join("q_fa_nocount_copy");
        std::fs::create_dir_all(&q_fa_dir).unwrap();
        let _ = write_fasta(&q_fa_dir, &copy_id, &[&seq]);
        let copy_q = dir.path().join("q_nocount_copy.jsonl");
        write_jsonl_rows(
            &copy_q,
            &[serde_json::json!({
                "genome_id": copy_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
            })],
        );
        let copy_res = screen(&ScreenConfig {
            references: vec![digest_only_idx],
            query: copy_q.clone(),
            query_fasta_dir: Some(q_fa_dir.clone()),
            sketch_size: 500,
            out_dir: dir.path().join("out_nocount_copy"),
            ..Default::default()
        })
        .unwrap();
        let copy_dec = read_decisions(&copy_res.decisions_path).unwrap();
        assert_eq!(copy_dec.len(), 1);
        assert_eq!(copy_dec[0].ref_matches.exact_kset.len(), 1);
        assert_eq!(copy_dec[0].disposition, Disposition::ExcludedExactKset);

        // A reference with a digest under either key, a full sketch and no `n_kmers` builds,
        // keeps its 500 sketch values, and excludes the FASTA copy as ExcludedExactKset.
        for (key, digest) in [
            ("fnv64_k31", fp.fnv64_k31.clone()),
            ("sha256_k31", fp.sha256_k31.clone()),
        ] {
            let full_id = g.genome_id(&format!("nocount_full_{key}"));
            let mut full_row = serde_json::json!({
                "genome_id": full_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k31": fp.sketch_k31,
            });
            full_row[key] = serde_json::json!(digest);
            let full_meta = dir.path().join(format!("meta_nocount_full_{key}.jsonl"));
            write_jsonl_rows(&full_meta, &[full_row]);
            assert_eq!(read_metadata_jsonl(&full_meta).unwrap().len(), 1);
            let full_idx = dir.path().join(format!("idx_nocount_full_{key}"));
            build_index(&IndexConfig {
                metadata: vec![full_meta],
                sketch_size: 500,
                out_dir: full_idx.clone(),
                ..Default::default()
            })
            .unwrap();
            let full_loaded = load_index(&full_idx).unwrap();
            assert_eq!(full_loaded.records.len(), 1);
            assert_eq!(full_loaded.records[0].genome_id, full_id);
            assert!(full_loaded.records[0].n_kmers.is_none());
            assert_eq!(
                full_loaded.records[0].sketch_k31.as_ref().map(Vec::len),
                Some(500)
            );
            let full_res = screen(&ScreenConfig {
                references: vec![full_idx],
                query: copy_q.clone(),
                query_fasta_dir: Some(q_fa_dir.clone()),
                sketch_size: 500,
                out_dir: dir.path().join(format!("out_nocount_full_{key}")),
                ..Default::default()
            })
            .unwrap();
            let full_dec = read_decisions(&full_res.decisions_path).unwrap();
            assert_eq!(full_dec.len(), 1);
            assert_eq!(full_dec[0].ref_matches.exact_kset.len(), 1);
            assert_eq!(full_dec[0].disposition, Disposition::ExcludedExactKset);
        }
    }

    #[test]
    fn empty_k31_sketch_with_no_n_kmers_beside_kset_digest_stops_on_load_in_screen() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2209);
        let seq = g.dna(20_000);
        let short_seq = g.dna(10);

        let fa_dir = dir.path().join("fa");
        std::fs::create_dir_all(&fa_dir).unwrap();
        let seed_fna = write_fasta(&fa_dir, "syn_nocount_scr_seed", &[&seq]);
        let fp = kset::fingerprint_fasta(&seed_fna, 31, 21, 500).unwrap();
        assert!(fp.n_kmers > 1500);

        let zero_fna = write_fasta(&fa_dir, "syn_nocount_scr_zero", &[&short_seq]);
        let fp_zero = kset::fingerprint_fasta(&zero_fna, 31, 21, 500).unwrap();
        assert_eq!(fp_zero.n_kmers, 0);
        assert_eq!(fp_zero.sketch_k31.as_deref(), Some(&[][..]));

        let no_count_text = "has empty sketch_k31 and no n_kmers beside its k-mer digest";
        let assert_no_count_err = |err: anyhow::Error, genome_id: &str, source_tail: &str| {
            let msg = format!("{err:#}");
            let tail = format!("{source_tail} {no_count_text}");
            assert!(
                msg.contains(&format!("{genome_id}: ")) && msg.contains(&tail),
                "expected {genome_id:?} and {tail:?}, got: {msg}"
            );
        };
        let assert_no_outputs = |out_dir: &Path| {
            assert!(!out_dir.exists());
            assert!(!out_dir.join("decisions.jsonl").exists());
            assert!(!out_dir.join("summary.json").exists());
            assert!(!out_dir.join("components.json").exists());
        };

        let make_rec = |genome_id: String,
                        biosample: String,
                        fnv64_k31: Option<String>,
                        sha256_k31: Option<String>,
                        n_kmers: Option<u64>,
                        sketch_k31: Option<Vec<u64>>|
         -> IndexRecord {
            IndexRecord {
                genome_id,
                species: Some("Escherichia coli".to_string()),
                species_slug: Some("escherichia_coli".to_string()),
                assembly_accessions: Vec::new(),
                biosample_accessions: vec![biosample],
                sra_accessions: Vec::new(),
                bioproject_accessions: Vec::new(),
                pmids: Vec::new(),
                strain: None,
                subject_id: None,
                fnv64_k31,
                sha256_k31,
                assembly_sha256: None,
                n_kmers,
                contigs: None,
                bp: None,
                sketch_k21: None,
                sketch_k31,
            }
        };
        let write_prebuilt = |idx_dir: &Path, rec: &IndexRecord| {
            std::fs::create_dir_all(idx_dir).unwrap();
            let mut rec_bytes = serde_json::to_vec(rec).unwrap();
            rec_bytes.push(b'\n');
            let records_sha256 = sha256(&rec_bytes);
            let index_sha256 =
                compute_index_receipt(INDEX_SCHEMA, "prebuilt", 31, 21, 500, &records_sha256);
            let manifest = IndexManifest {
                schema: INDEX_SCHEMA.to_string(),
                source_label: "prebuilt".to_string(),
                sealed_set_status: SEALED_SET_STATUS.to_string(),
                k_digest: 31,
                k_sketch: 21,
                sketch_size: 500,
                records_file: "records.jsonl".to_string(),
                records_bytes: rec_bytes.len() as u64,
                records_sha256,
                index_sha256,
                counts: IndexCounts {
                    records: 1,
                    with_biosample_accession: 1,
                    with_fnv64_k31: usize::from(rec.fnv64_k31.is_some()),
                    with_sha256_k31: usize::from(rec.sha256_k31.is_some()),
                    with_sketch_k31: usize::from(rec.sketch_k31.is_some()),
                    ..Default::default()
                },
                per_species: BTreeMap::new(),
            };
            std::fs::write(idx_dir.join("records.jsonl"), &rec_bytes).unwrap();
            std::fs::write(
                idx_dir.join("manifest.json"),
                serde_json::to_vec_pretty(&manifest).unwrap(),
            )
            .unwrap();
        };

        // 1. A pre-built reference index whose records.jsonl holds a k-mer digest beside
        //    `sketch_k31: []` and no `n_kmers` (valid SHA-256 receipts, either digest) stops in
        //    load_index and in screen, and screen writes no outputs.
        for (tag, fnv64_k31, sha256_k31) in [
            ("fnv", Some(fp.fnv64_k31.clone()), None),
            ("sha", None, Some(fp.sha256_k31.clone())),
        ] {
            let ref_id = g.genome_id(&format!("prebuilt_nocount_{tag}"));
            let idx_dir = dir.path().join(format!("prebuilt_nocount_{tag}"));
            write_prebuilt(
                &idx_dir,
                &make_rec(
                    ref_id.clone(),
                    g.acc("SAMN"),
                    fnv64_k31,
                    sha256_k31,
                    None,
                    Some(Vec::new()),
                ),
            );
            let load_err = load_index(&idx_dir).unwrap_err();
            assert_no_count_err(load_err, &ref_id, "records.jsonl:1");

            let q_id = g.genome_id(&format!("qry_copy_{tag}"));
            let q_fa_dir = dir.path().join(format!("q_fa_prebuilt_{tag}"));
            std::fs::create_dir_all(&q_fa_dir).unwrap();
            let _ = write_fasta(&q_fa_dir, &q_id, &[&seq]);
            let q_meta = dir.path().join(format!("q_copy_{tag}.jsonl"));
            write_jsonl_rows(
                &q_meta,
                &[serde_json::json!({
                    "genome_id": q_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                })],
            );
            let out = dir.path().join(format!("out_prebuilt_nocount_{tag}"));
            let err = screen(&ScreenConfig {
                references: vec![idx_dir],
                query: q_meta,
                query_fasta_dir: Some(q_fa_dir),
                sketch_size: 500,
                out_dir: out.clone(),
                ..Default::default()
            })
            .err()
            .expect("screen must stop on a pre-built record with no n_kmers beside []");
            assert_no_count_err(err, &ref_id, "records.jsonl:1");
            assert_no_outputs(&out);
        }

        // Pre-built controls that load: a digest with `n_kmers: 0` and `sketch_k31: []`, and
        // `sketch_k31: []` with no digest and no `n_kmers`.
        let zero_pre = dir.path().join("prebuilt_nocount_zero");
        write_prebuilt(
            &zero_pre,
            &make_rec(
                g.genome_id("prebuilt_zero"),
                g.acc("SAMN"),
                Some(fp_zero.fnv64_k31.clone()),
                None,
                Some(0),
                Some(Vec::new()),
            ),
        );
        assert_eq!(load_index(&zero_pre).unwrap().records.len(), 1);
        let bare_pre = dir.path().join("prebuilt_nocount_no_digest");
        write_prebuilt(
            &bare_pre,
            &make_rec(
                g.genome_id("prebuilt_no_digest"),
                g.acc("SAMN"),
                None,
                None,
                None,
                Some(Vec::new()),
            ),
        );
        assert_eq!(load_index(&bare_pre).unwrap().records.len(), 1);

        // Build one valid reference index, with both digests, for the query cases below.
        let valid_ref_meta = dir.path().join("valid_nocount_ref.jsonl");
        write_jsonl_rows(
            &valid_ref_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("nocount_valid_ref"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp.fnv64_k31,
                "sha256_k31": fp.sha256_k31,
                "n_kmers": fp.n_kmers,
                "sketch_k31": fp.sketch_k31,
            })],
        );
        let valid_idx_dir = dir.path().join("valid_nocount_ref_idx");
        build_index(&IndexConfig {
            metadata: vec![valid_ref_meta],
            sketch_size: 500,
            out_dir: valid_idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        // 2. A single query with a k-mer digest under each accepted key beside `sketch_k31: []`
        //    and no `n_kmers` stops on load, with and without its FASTA under --query-fasta-dir.
        for (key, digest) in [
            ("fnv64_k31", fp.fnv64_k31.clone()),
            ("kset_digest", fp.fnv64_k31.clone()),
            ("sha256_k31", fp.sha256_k31.clone()),
        ] {
            let q_id = g.genome_id(&format!("q_nocount_{key}"));
            let mut row = serde_json::json!({
                "genome_id": q_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k31": [],
            });
            row[key] = serde_json::json!(digest);
            let q_meta = dir.path().join(format!("q_nocount_{key}.jsonl"));
            write_jsonl_rows(&q_meta, &[row]);

            let out = dir.path().join(format!("out_q_nocount_{key}"));
            let err = screen(&ScreenConfig {
                references: vec![valid_idx_dir.clone()],
                query: q_meta.clone(),
                sketch_size: 500,
                out_dir: out.clone(),
                ..Default::default()
            })
            .err()
            .expect("screen must stop on a query with no n_kmers beside []");
            assert_no_count_err(err, &q_id, "metadata row");
            assert_no_outputs(&out);

            let q_fa_dir = dir.path().join(format!("q_fa_nocount_{key}"));
            std::fs::create_dir_all(&q_fa_dir).unwrap();
            let _ = write_fasta(&q_fa_dir, &q_id, &[&seq]);
            let out_fa = dir.path().join(format!("out_q_fa_nocount_{key}"));
            let err_fa = screen(&ScreenConfig {
                references: vec![valid_idx_dir.clone()],
                query: q_meta,
                query_fasta_dir: Some(q_fa_dir),
                sketch_size: 500,
                out_dir: out_fa.clone(),
                ..Default::default()
            })
            .err()
            .expect("screen must stop before fingerprinting the query FASTA");
            assert_no_count_err(err_fa, &q_id, "metadata row");
            assert_no_outputs(&out_fa);
        }

        // 3. A batch of a valid query and a query with the digest beside `sketch_k31: []` and
        //    no `n_kmers` stops before any match, against the reference index and within the
        //    batch alone.
        let batch_bad_id = g.genome_id("q_nocount_batch_bad");
        let batch_q = dir.path().join("q_nocount_batch.jsonl");
        write_jsonl_rows(
            &batch_q,
            &[
                serde_json::json!({
                    "genome_id": g.genome_id("q_nocount_batch_valid"),
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": fp.fnv64_k31,
                    "n_kmers": fp.n_kmers,
                    "sketch_k31": fp.sketch_k31,
                }),
                serde_json::json!({
                    "genome_id": batch_bad_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "fnv64_k31": fp.fnv64_k31,
                    "sketch_k31": [],
                }),
            ],
        );
        for (tag, references) in [
            ("ref", vec![valid_idx_dir.clone()]),
            ("within_batch", Vec::new()),
        ] {
            let out = dir.path().join(format!("out_nocount_batch_{tag}"));
            let err = screen(&ScreenConfig {
                references,
                query: batch_q.clone(),
                sketch_size: 500,
                out_dir: out.clone(),
                ..Default::default()
            })
            .err()
            .expect("screen must stop on a batch holding a query with no n_kmers beside []");
            assert_no_count_err(err, &batch_bad_id, "metadata row");
            assert_no_outputs(&out);
        }

        // 4. Split duplicate-ID query rows that each load alone (row 2 has `sketch_k31: []` and
        //    no digest, row 3 has the digest and no sketch) stop before screen creates out_dir,
        //    under either digest key.
        for (key, digest) in [
            ("sha256_k31", fp.sha256_k31.clone()),
            ("fnv64_k31", fp.fnv64_k31.clone()),
        ] {
            let split_q_id = g.genome_id(&format!("q_nocount_split_{key}"));
            let mut digest_row = serde_json::json!({ "genome_id": split_q_id });
            digest_row[key] = serde_json::json!(digest);
            let split_q = dir.path().join(format!("q_nocount_split_{key}.jsonl"));
            write_jsonl_rows(
                &split_q,
                &[
                    serde_json::json!({
                        "genome_id": g.genome_id("q_nocount_split_valid"),
                        "species": "Escherichia coli",
                        "biosample_accession": g.acc("SAMN"),
                        "fnv64_k31": fp.fnv64_k31,
                        "n_kmers": fp.n_kmers,
                        "sketch_k31": fp.sketch_k31,
                    }),
                    serde_json::json!({
                        "genome_id": split_q_id,
                        "species": "Escherichia coli",
                        "biosample_accession": g.acc("SAMN"),
                        "sketch_k31": [],
                    }),
                    digest_row,
                ],
            );
            assert_eq!(read_metadata_jsonl(&split_q).unwrap().len(), 3);
            let out_split = dir.path().join(format!("out_nocount_split_{key}"));
            let err_split = screen(&ScreenConfig {
                references: vec![valid_idx_dir.clone()],
                query: split_q,
                sketch_size: 500,
                out_dir: out_split.clone(),
                ..Default::default()
            })
            .err()
            .expect("screen must stop on split query rows that merge into no n_kmers beside []");
            assert_no_count_err(err_split, &split_q_id, "merged query metadata");
            assert_no_outputs(&out_split);
        }

        // 5. Controls that screen: a 0-k-mer query with its digest links to a 0-k-mer
        //    reference as ExcludedExactKset, a query with `sketch_k31: []` and no digest
        //    screens, and a query with a digest under either key, a full sketch and no
        //    `n_kmers`, and a digest-only query, each link to the valid reference as
        //    ExcludedExactKset.
        let zero_ref_meta = dir.path().join("zero_nocount_ref.jsonl");
        write_jsonl_rows(
            &zero_ref_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("nocount_zero_ref"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp_zero.fnv64_k31,
                "n_kmers": 0,
                "sketch_k31": [],
            })],
        );
        let zero_idx_dir = dir.path().join("zero_nocount_ref_idx");
        build_index(&IndexConfig {
            metadata: vec![zero_ref_meta],
            sketch_size: 500,
            out_dir: zero_idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();
        let zero_q = dir.path().join("q_nocount_zero.jsonl");
        write_jsonl_rows(
            &zero_q,
            &[serde_json::json!({
                "genome_id": g.genome_id("q_nocount_zero"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp_zero.fnv64_k31,
                "n_kmers": 0,
                "sketch_k31": [],
            })],
        );
        let zero_res = screen(&ScreenConfig {
            references: vec![zero_idx_dir],
            query: zero_q,
            sketch_size: 500,
            out_dir: dir.path().join("out_nocount_zero"),
            ..Default::default()
        })
        .unwrap();
        let zero_dec = read_decisions(&zero_res.decisions_path).unwrap();
        assert_eq!(zero_dec.len(), 1);
        assert_eq!(zero_dec[0].ref_matches.exact_kset.len(), 1);
        assert_eq!(zero_dec[0].disposition, Disposition::ExcludedExactKset);

        let bare_q_id = g.genome_id("q_nocount_no_digest");
        let bare_q = dir.path().join("q_nocount_no_digest.jsonl");
        write_jsonl_rows(
            &bare_q,
            &[serde_json::json!({
                "genome_id": bare_q_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k31": [],
            })],
        );
        let bare_res = screen(&ScreenConfig {
            references: vec![valid_idx_dir.clone()],
            query: bare_q,
            sketch_size: 500,
            out_dir: dir.path().join("out_nocount_no_digest"),
            ..Default::default()
        })
        .unwrap();
        let bare_dec = read_decisions(&bare_res.decisions_path).unwrap();
        assert_eq!(bare_dec.len(), 1);
        assert_eq!(bare_dec[0].genome_id, bare_q_id);
        assert!(bare_dec[0].ref_matches.exact_kset.is_empty());

        for (key, digest) in [
            ("fnv64_k31", fp.fnv64_k31.clone()),
            ("sha256_k31", fp.sha256_k31.clone()),
        ] {
            let full_q_id = g.genome_id(&format!("q_nocount_full_{key}"));
            let mut full_row = serde_json::json!({
                "genome_id": full_q_id,
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k31": fp.sketch_k31,
            });
            full_row[key] = serde_json::json!(digest);
            let full_q = dir.path().join(format!("q_nocount_full_{key}.jsonl"));
            write_jsonl_rows(&full_q, &[full_row]);
            assert_eq!(read_metadata_jsonl(&full_q).unwrap().len(), 1);
            let full_res = screen(&ScreenConfig {
                references: vec![valid_idx_dir.clone()],
                query: full_q,
                sketch_size: 500,
                out_dir: dir.path().join(format!("out_nocount_full_{key}")),
                ..Default::default()
            })
            .unwrap();
            let full_dec = read_decisions(&full_res.decisions_path).unwrap();
            assert_eq!(full_dec.len(), 1);
            assert_eq!(full_dec[0].genome_id, full_q_id);
            assert_eq!(full_dec[0].ref_matches.exact_kset.len(), 1);
            assert_eq!(full_dec[0].disposition, Disposition::ExcludedExactKset);
        }

        let digest_only_q = dir.path().join("q_nocount_digest_only.jsonl");
        write_jsonl_rows(
            &digest_only_q,
            &[serde_json::json!({
                "genome_id": g.genome_id("q_nocount_digest_only"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "fnv64_k31": fp.fnv64_k31,
            })],
        );
        let digest_only_res = screen(&ScreenConfig {
            references: vec![valid_idx_dir],
            query: digest_only_q,
            sketch_size: 500,
            out_dir: dir.path().join("out_nocount_digest_only"),
            ..Default::default()
        })
        .unwrap();
        let digest_only_dec = read_decisions(&digest_only_res.decisions_path).unwrap();
        assert_eq!(digest_only_dec.len(), 1);
        assert_eq!(digest_only_dec[0].ref_matches.exact_kset.len(), 1);
        assert_eq!(
            digest_only_dec[0].disposition,
            Disposition::ExcludedExactKset
        );
    }

    #[test]
    fn nearest_ref_picks_smallest_distance_across_layers_and_breaks_ties_by_id() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(2203);

        // Part 1: end-to-end screen where a cutoff_band hit (~0.00024, m=10) is nearer
        // than a close_relative hit (~0.00098, m=40), even though close_ref_id < band_ref_id.
        let near_t = 0.0005;
        let close_t = 0.0020;
        let (band_dist, band_lo, band_hi) =
            mash_distance_band(990, 1000, 21, SKETCH_ERROR_BAND_Z, true);
        let (close_dist, close_lo, close_hi) =
            mash_distance_band(960, 1000, 21, SKETCH_ERROR_BAND_Z, true);
        assert!(band_lo <= near_t && band_hi > near_t);
        assert!(close_lo > near_t && close_hi <= close_t);
        assert!(band_dist < close_dist);

        let q_sk: Vec<u64> = (1..=1000).map(|x| x * 10).collect();
        let mut band_sk: Vec<u64> = q_sk[..990].to_vec();
        band_sk.extend((1..=10).map(|x| 60_000 + x));
        let mut close_sk: Vec<u64> = q_sk[..960].to_vec();
        close_sk.extend((1..=40).map(|x| 50_000 + x));

        let close_ref_id = "syn_a_close_ref";
        let band_ref_id = "syn_z_band_ref";
        assert!(close_ref_id < band_ref_id);

        let ref_meta = dir.path().join("refs.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[
                serde_json::json!({
                    "genome_id": close_ref_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": close_sk,
                }),
                serde_json::json!({
                    "genome_id": band_ref_id,
                    "species": "Escherichia coli",
                    "biosample_accession": g.acc("SAMN"),
                    "sketch_k21": band_sk,
                }),
            ],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_meta = dir.path().join("query.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[serde_json::json!({
                "genome_id": g.genome_id("qry_near"),
                "species": "Escherichia coli",
                "biosample_accession": g.acc("SAMN"),
                "sketch_k21": q_sk,
            })],
        );
        let res = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            fallback_near_dup: near_t,
            fallback_close_relative: close_t,
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .unwrap();
        let dec = read_decisions(&res.decisions_path).unwrap();
        assert_eq!(dec.len(), 1);
        assert!(dec[0].ref_matches.near_dup.is_empty());
        assert_eq!(dec[0].ref_matches.close_relative.len(), 1);
        assert_eq!(dec[0].ref_matches.close_relative[0].ref_id, close_ref_id);
        assert_eq!(dec[0].ref_matches.cutoff_band.len(), 1);
        assert_eq!(dec[0].ref_matches.cutoff_band[0].ref_id, band_ref_id);
        assert_eq!(dec[0].nearest_ref_id.as_deref(), Some(band_ref_id));
        assert_eq!(dec[0].nearest_ref_distance, Some(band_dist));

        // Part 2: exact distance ties across layers break deterministically by compare_genome_ids
        // in both directions, and all three layers participate in nearest selection.
        let make_hit = |ref_id: &str, mash_distance: f64, band: Option<&str>| RefDistanceHit {
            ref_id: ref_id.to_string(),
            source_label: "syn_ref".to_string(),
            mash_distance,
            distance_lo: mash_distance * 0.5,
            distance_hi: mash_distance * 1.5,
            cutoff_band: band.map(str::to_string),
            ref_missing_accessions: false,
        };
        let eval_nearest = |layers: RefMatchLayers| -> (Option<String>, Option<f64>) {
            let mut tallies = ScreenTallies::new(1);
            let d = tallies.build_decision(
                "syn_q_tie".to_string(),
                Some("Escherichia coli".to_string()),
                Some("escherichia_coli".to_string()),
                None,
                false,
                Disposition::ExcludedUnresolvedOverlap,
                vec!["near_dup_cutoff_error_band".to_string()],
                false,
                layers,
                None,
                ResolvedThresholds {
                    near_dup_threshold: near_t,
                    close_relative_threshold: close_t,
                    source: "default".to_string(),
                },
            );
            (d.nearest_ref_id, d.nearest_ref_distance)
        };

        // Tie direction 1: cutoff_band ("syn_ref_a") vs close_relative ("syn_ref_z").
        let tie_band_small = RefMatchLayers {
            close_relative: vec![make_hit("syn_ref_z", 0.0005, None)],
            cutoff_band: vec![make_hit("syn_ref_a", 0.0005, Some("near_dup_cutoff"))],
            ..Default::default()
        };
        assert_eq!(
            eval_nearest(tie_band_small),
            (Some("syn_ref_a".to_string()), Some(0.0005))
        );

        // Tie direction 2: close_relative ("syn_ref_a") vs cutoff_band ("syn_ref_z").
        let tie_close_small = RefMatchLayers {
            close_relative: vec![make_hit("syn_ref_a", 0.0005, None)],
            cutoff_band: vec![make_hit("syn_ref_z", 0.0005, Some("near_dup_cutoff"))],
            ..Default::default()
        };
        assert_eq!(
            eval_nearest(tie_close_small),
            (Some("syn_ref_a".to_string()), Some(0.0005))
        );

        // Same tie checks between near_dup and cutoff_band in both directions.
        let tie_near_large = RefMatchLayers {
            near_dup: vec![make_hit("syn_ref_z", 0.0005, None)],
            cutoff_band: vec![make_hit("syn_ref_a", 0.0005, Some("near_dup_cutoff"))],
            ..Default::default()
        };
        assert_eq!(
            eval_nearest(tie_near_large),
            (Some("syn_ref_a".to_string()), Some(0.0005))
        );

        let tie_near_small = RefMatchLayers {
            near_dup: vec![make_hit("syn_ref_a", 0.0005, None)],
            cutoff_band: vec![make_hit("syn_ref_z", 0.0005, Some("near_dup_cutoff"))],
            ..Default::default()
        };
        assert_eq!(
            eval_nearest(tie_near_small),
            (Some("syn_ref_a".to_string()), Some(0.0005))
        );

        // All three layers present with distinct distances: smallest distance wins regardless of layer.
        let three_layers_band_min = RefMatchLayers {
            near_dup: vec![make_hit("syn_ref_a", 0.0003, None)],
            close_relative: vec![make_hit("syn_ref_b", 0.0009, None)],
            cutoff_band: vec![make_hit("syn_ref_z", 0.0002, Some("near_dup_cutoff"))],
            ..Default::default()
        };
        assert_eq!(
            eval_nearest(three_layers_band_min),
            (Some("syn_ref_z".to_string()), Some(0.0002))
        );

        let three_layers_near_min = RefMatchLayers {
            near_dup: vec![make_hit("syn_ref_z", 0.0001, None)],
            close_relative: vec![make_hit("syn_ref_a", 0.0009, None)],
            cutoff_band: vec![make_hit("syn_ref_b", 0.0002, Some("near_dup_cutoff"))],
            ..Default::default()
        };
        assert_eq!(
            eval_nearest(three_layers_near_min),
            (Some("syn_ref_z".to_string()), Some(0.0001))
        );
    }

    #[test]
    fn nearest_ref_tie_breaking_uses_compare_genome_ids_order() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        // Build synthetic numeric-pair ids ending in 9 and 10 where compare_genome_ids
        // orders ...9 before ...10 while ASCII byte order puts ...10 before ...9.
        let taxon = "0".repeat(19);
        let id_9 = format!("{taxon}.9");
        let id_10 = format!("{taxon}.10");
        let id_lex = format!("{taxon}-syn_ref");
        assert_eq!(compare_genome_ids(&id_9, &id_10), std::cmp::Ordering::Less);
        assert_eq!(id_9.cmp(&id_10), std::cmp::Ordering::Greater);
        assert_eq!(compare_genome_ids(&id_9, &id_lex), std::cmp::Ordering::Less);
        assert_eq!(id_9.cmp(&id_lex), std::cmp::Ordering::Greater);

        let make_hit = |ref_id: &str, mash_distance: f64, band: Option<&str>| RefDistanceHit {
            ref_id: ref_id.to_string(),
            source_label: "syn_ref".to_string(),
            mash_distance,
            distance_lo: mash_distance * 0.5,
            distance_hi: mash_distance * 1.5,
            cutoff_band: band.map(str::to_string),
            ref_missing_accessions: false,
        };
        let eval_nearest = |layers: RefMatchLayers| -> (Option<String>, Option<f64>) {
            let mut tallies = ScreenTallies::new(1);
            let d = tallies.build_decision(
                "syn_q_num_tie".to_string(),
                Some("Escherichia coli".to_string()),
                Some("escherichia_coli".to_string()),
                None,
                false,
                Disposition::ExcludedUnresolvedOverlap,
                vec!["near_dup_cutoff_error_band".to_string()],
                false,
                layers,
                None,
                ResolvedThresholds {
                    near_dup_threshold: 0.0005,
                    close_relative_threshold: 0.0020,
                    source: "default".to_string(),
                },
            );
            (d.nearest_ref_id, d.nearest_ref_distance)
        };

        // Tied numeric-pair ids across close_relative and cutoff_band in both orders.
        assert_eq!(
            eval_nearest(RefMatchLayers {
                close_relative: vec![make_hit(&id_9, 0.0005, None)],
                cutoff_band: vec![make_hit(&id_10, 0.0005, Some("near_dup_cutoff"))],
                ..Default::default()
            }),
            (Some(id_9.clone()), Some(0.0005))
        );
        assert_eq!(
            eval_nearest(RefMatchLayers {
                close_relative: vec![make_hit(&id_10, 0.0005, None)],
                cutoff_band: vec![make_hit(&id_9, 0.0005, Some("near_dup_cutoff"))],
                ..Default::default()
            }),
            (Some(id_9.clone()), Some(0.0005))
        );

        // Tied numeric-pair ids across near_dup and cutoff_band in both orders.
        assert_eq!(
            eval_nearest(RefMatchLayers {
                near_dup: vec![make_hit(&id_9, 0.0005, None)],
                cutoff_band: vec![make_hit(&id_10, 0.0005, Some("near_dup_cutoff"))],
                ..Default::default()
            }),
            (Some(id_9.clone()), Some(0.0005))
        );
        assert_eq!(
            eval_nearest(RefMatchLayers {
                near_dup: vec![make_hit(&id_10, 0.0005, None)],
                cutoff_band: vec![make_hit(&id_9, 0.0005, Some("near_dup_cutoff"))],
                ..Default::default()
            }),
            (Some(id_9.clone()), Some(0.0005))
        );

        // Tied numeric-pair ids across near_dup and close_relative in both orders.
        assert_eq!(
            eval_nearest(RefMatchLayers {
                near_dup: vec![make_hit(&id_9, 0.0005, None)],
                close_relative: vec![make_hit(&id_10, 0.0005, None)],
                ..Default::default()
            }),
            (Some(id_9.clone()), Some(0.0005))
        );
        assert_eq!(
            eval_nearest(RefMatchLayers {
                near_dup: vec![make_hit(&id_10, 0.0005, None)],
                close_relative: vec![make_hit(&id_9, 0.0005, None)],
                ..Default::default()
            }),
            (Some(id_9.clone()), Some(0.0005))
        );

        // Numeric-pair id also sorts before non-numeric ids under compare_genome_ids even when
        // ASCII byte order would place id_lex first ('-' < '.').
        assert_eq!(
            eval_nearest(RefMatchLayers {
                close_relative: vec![make_hit(&id_lex, 0.0005, None)],
                cutoff_band: vec![make_hit(&id_9, 0.0005, Some("near_dup_cutoff"))],
                ..Default::default()
            }),
            (Some(id_9.clone()), Some(0.0005))
        );
        assert_eq!(
            eval_nearest(RefMatchLayers {
                close_relative: vec![make_hit(&id_9, 0.0005, None)],
                cutoff_band: vec![make_hit(&id_lex, 0.0005, Some("near_dup_cutoff"))],
                ..Default::default()
            }),
            (Some(id_9), Some(0.0005))
        );
    }

    #[test]
    fn recommended_thresholds_file_parses_and_fails_closed_on_sketch_size_mismatch() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("reference/dedup/dedup_recommended_thresholds.json");
        let policy = ThresholdPolicy::load(
            Some(&path),
            DEFAULT_NEAR_DUP_THRESHOLD,
            DEFAULT_CLOSE_RELATIVE_THRESHOLD,
        )
        .expect("load reference/dedup/dedup_recommended_thresholds.json");
        assert_eq!(policy.required_sketch_size, Some(10_000));
        assert_eq!(policy.required_k_sketch, Some(21));
        assert_eq!(
            policy
                .for_species(Some("staphylococcus_aureus"))
                .near_dup_threshold,
            5e-5
        );
        assert_eq!(
            policy
                .for_species(Some("mycobacterium_tuberculosis"))
                .near_dup_threshold,
            2e-5
        );
        // Matching (k=21, s=10000) succeeds; mismatched sketch_size or k_sketch fails closed.
        policy.validate_sketch_params(21, 10_000).unwrap();
        let err_s = policy.validate_sketch_params(21, 1_000).unwrap_err();
        assert!(err_s.to_string().contains("10000"));
        let err_k = policy.validate_sketch_params(31, 10_000).unwrap_err();
        assert!(err_k.to_string().contains("k_sketch=21"));

        // End-to-end screen() fails closed when --thresholds requires s=10000 and index/cfg uses s=1000.
        let dir = tempfile::tempdir().unwrap();
        let mut g = SynGen::new(20261217);
        let q_id = g.genome_id("q");
        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(&q_meta, &[serde_json::json!({"genome_id": q_id})]);
        let err = screen(&ScreenConfig {
            query: q_meta,
            thresholds: Some(path),
            sketch_size: 1_000,
            out_dir: dir.path().join("out"),
            ..Default::default()
        })
        .err()
        .expect("mismatched sketch_size must fail closed");
        assert!(err.to_string().contains("sketch_size=10000"));
    }

    #[test]
    fn stage2_exact_tie_break_resolves_wilson_band_with_zero_duplicate_leakage() {
        // Synthetic clonal M. tuberculosis fixture with small sketch_size (s=200) so pairs around
        // thresholds (near_dup=0.001, close_rel=0.003) fall into the ambiguous Stage-1 Wilson band.
        let dir = tempfile::tempdir().unwrap();
        let ref_fa = dir.path().join("ref_fa");
        let q_fa = dir.path().join("q_fa");
        std::fs::create_dir_all(&ref_fa).unwrap();
        std::fs::create_dir_all(&q_fa).unwrap();

        let mut g = SynGen::new(20261218);
        let ref_id = g.genome_id("ref");
        let dup_id = g.genome_id("dup");
        let clean_id = g.genome_id("clean");
        let (ref_asm, _, _) = g.asm_pair();
        let (dup_asm, _, _) = g.asm_pair();
        let (clean_asm, _, _) = g.asm_pair();

        let seq_ref = g.dna(80_000);
        // True near-duplicate: ~40 SNPs in 80kb -> exact Mash d ~ 0.0005 <= 0.001 (near_dup).
        let seq_dup = g.mutate_exact(&seq_ref, 40);
        // Distinct isolate: ~360 SNPs in 80kb -> exact Mash d ~ 0.0045 > 0.003 (clean).
        let seq_clean = g.mutate_exact(&seq_ref, 360);

        let ref_path = write_fasta(&ref_fa, &ref_id, &[&seq_ref]);
        let dup_path = write_fasta(&q_fa, &dup_id, &[&seq_dup]);
        let clean_path = write_fasta(&q_fa, &clean_id, &[&seq_clean]);

        let th = ResolvedThresholds {
            near_dup_threshold: 0.001,
            close_relative_threshold: 0.003,
            source: "species".to_string(),
        };
        // Direct Stage-2 exact tie-break verification for both k=21 and k=31.
        for &k in &[21usize, 31usize] {
            let tb_dup = resolve_wilson_band_exact(&dup_path, &ref_path, k, &th).unwrap();
            assert_eq!(tb_dup.outcome, Stage2Outcome::NearDup);
            assert!(tb_dup.exact_mash_distance <= th.near_dup_threshold);

            let tb_clean = resolve_wilson_band_exact(&clean_path, &ref_path, k, &th).unwrap();
            assert_eq!(tb_clean.outcome, Stage2Outcome::Clean);
            assert!(tb_clean.exact_mash_distance > th.close_relative_threshold);
        }

        // Build Stage-1 index at s=200 where both pairs straddle the wide Wilson error band.
        let ref_meta = dir.path().join("ref.jsonl");
        write_jsonl_rows(
            &ref_meta,
            &[serde_json::json!({
                "genome_id": ref_id,
                "species": "Mycobacterium tuberculosis",
                "assembly_accession": ref_asm,
            })],
        );
        let idx_dir = dir.path().join("idx");
        build_index(&IndexConfig {
            metadata: vec![ref_meta],
            fasta_dir: Some(ref_fa.clone()),
            sketch_size: 200,
            out_dir: idx_dir.clone(),
            ..Default::default()
        })
        .unwrap();

        let q_meta = dir.path().join("q.jsonl");
        write_jsonl_rows(
            &q_meta,
            &[
                serde_json::json!({
                    "genome_id": dup_id,
                    "species": "Mycobacterium tuberculosis",
                    "assembly_accession": dup_asm,
                }),
                serde_json::json!({
                    "genome_id": clean_id,
                    "species": "Mycobacterium tuberculosis",
                    "assembly_accession": clean_asm,
                }),
            ],
        );

        // Without Stage-2: both sit in the Wilson band -> UNRESOLVED_OVERLAP.
        let res_no_s2 = screen(&ScreenConfig {
            references: vec![idx_dir.clone()],
            query: q_meta.clone(),
            query_fasta_dir: Some(q_fa.clone()),
            fallback_near_dup: 0.001,
            fallback_close_relative: 0.003,
            sketch_size: 200,
            out_dir: dir.path().join("out_s1"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_no_s2.summary.funnel.UNRESOLVED_OVERLAP, 2);

        // With Stage-2 exact k=21 tie-break: true near-dup -> D3_mash_near_dup (0 leakage), distinct -> certified_clean!
        let res_s2 = screen(&ScreenConfig {
            references: vec![idx_dir.clone()],
            query: q_meta.clone(),
            query_fasta_dir: Some(q_fa.clone()),
            fallback_near_dup: 0.001,
            fallback_close_relative: 0.003,
            sketch_size: 200,
            stage2_exact_ref_fasta_dir: Some(ref_fa),
            stage2_exact_k: 21,
            out_dir: dir.path().join("out_s2"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_s2.summary.funnel.D3_mash_near_dup, 1);
        assert_eq!(res_s2.summary.funnel.certified_clean, 1);
        assert_eq!(res_s2.summary.funnel.UNRESOLVED_OVERLAP, 0);

        // Missing reference FASTA in Stage-2 fails closed into UNRESOLVED_OVERLAP (zero duplicate leakage).
        let empty_ref_dir = dir.path().join("empty_ref_fa");
        std::fs::create_dir_all(&empty_ref_dir).unwrap();
        let res_missing = screen(&ScreenConfig {
            references: vec![idx_dir.clone()],
            query: q_meta.clone(),
            query_fasta_dir: Some(q_fa.clone()),
            fallback_near_dup: 0.001,
            fallback_close_relative: 0.003,
            sketch_size: 200,
            stage2_exact_ref_fasta_dir: Some(empty_ref_dir),
            stage2_exact_k: 21,
            out_dir: dir.path().join("out_missing"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_missing.summary.funnel.UNRESOLVED_OVERLAP, 2);
        assert_eq!(res_missing.summary.funnel.certified_clean, 0);

        // 0-byte or all-N reference FASTA in Stage-2 must also fail closed into UNRESOLVED_OVERLAP (never false clean).
        let zero_kmer_ref_dir = dir.path().join("zero_kmer_ref_fa");
        std::fs::create_dir_all(&zero_kmer_ref_dir).unwrap();
        std::fs::write(
            zero_kmer_ref_dir.join(format!("{ref_id}.fna")),
            b">c1\nNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN\n",
        )
        .unwrap();
        assert!(
            exact_canonical_kmers(&zero_kmer_ref_dir.join(format!("{ref_id}.fna")), 21).is_err()
        );
        let res_zero = screen(&ScreenConfig {
            references: vec![idx_dir],
            query: q_meta,
            query_fasta_dir: Some(q_fa),
            fallback_near_dup: 0.001,
            fallback_close_relative: 0.003,
            sketch_size: 200,
            stage2_exact_ref_fasta_dir: Some(zero_kmer_ref_dir),
            stage2_exact_k: 21,
            out_dir: dir.path().join("out_zero_kmer"),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_zero.summary.funnel.UNRESOLVED_OVERLAP, 2);
        assert_eq!(res_zero.summary.funnel.certified_clean, 0);
    }
}
