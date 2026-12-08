"""Unified published AMR tool benchmark harness (Track A, rev-14-safe).

Not run yet: this package scores calls produced by caller-supplied runners and
does not execute published bioinformatics tools directly (executors wait for a
run plan ruled on by the lead).

Modules:
- vocab: canonical antibiotic vocabulary parsed directly from src/drugs.rs.
- protocol: two-mode adapter contract, 4-tier support registry, strict
  time-split provenance (pins_before_cutoff vs retrospective_modern_db),
  external-cohort evaluation_only guard, repository-root output guards, and
  schema validators.
- pretrained: FASTA SHA-256 deduplicated execution via caller runner, 7 tool
  output parsers requiring an explicit finished-run mark with output byte count
  and SHA-256, canonical genome_calls.jsonl, and projection onto rev14,
  grm-fold-file-v1, and external deduplicated cohorts.
- trainable: per-(dataset, split, outer_fold) execution consuming grm export
  or grm-fold-file-v1 with mandatory export selection_role, fold parity
  (scripts/c7-outside/plans.py), strict inside-fold fitting (with per-inner-fold
  screening for elasticnet), and dual readings for marked M datasets without
  refitting.
- score: unified grm-bench-result-v1 scoring core with capped exact
  Clopper-Pearson (n <= 10,000,000) and Wilson 95% CIs, worst/best bounds under
  no_call + failure, pairwise common-support (min 25 R / 25 S) + capped exact
  McNemar (m <= 100,000), side-by-side M dataset dual readings auto-resolved
  from the committed 274-dataset registry, full-denominator coverage, 4,000-draw
  SHA-256 species/lineage bootstraps, and literal-token zero-ID hygiene across
  all tested ID shapes and contexts.
- run_lambda: Lambda execution runner with pinned run-manifest.json (including
  unit payload hashes), mandatory DB/asset SHA-256 pin verification,
  offline mode enforcement, atomic DONE/FAILED sentinels, and separate
  logs/timing.tsv.
- measure_stat_caps: deterministic measurement script for exact McNemar and
  Clopper-Pearson cap errors.
- measure_bootstrap_coverage: deterministic synthetic coverage generator for
  the 7 bootstrap settings (seeds 20261203 and 20261204).
"""

__all__ = [
    "vocab",
    "protocol",
    "pretrained",
    "trainable",
    "score",
    "run_lambda",
    "measure_stat_caps",
    "measure_bootstrap_coverage",
]
