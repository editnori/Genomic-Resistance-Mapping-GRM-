"""SYNTHETIC unit tests for unified scoring core (`scripts/bench/score.py`).

All cohorts, genome IDs, lineage labels, and comparator calls built here are
purely synthetic (seeded non-database token shapes; scan leak probes assembled
at runtime from parts). Covers:
- Exact Clopper-Pearson and Wilson 95% CIs, including tested upper cap
- Exact two-sided McNemar test (integer branch up to 1,000 and O(1)-memory
  log-space branch up to tested cap 100,000)
- Worst-case / best-case bounds under no_call + failure
- Pairwise common-support (>= 25 R and >= 25 S) + full-denominator coverage
- Strict 4-tier separation and dual M-dataset readings (with zero refit)
- 4,000-draw deterministic SHA-256 species & lineage cluster bootstraps,
  20-species warning floor, and 95% (3,800/4,000) valid-draw floor
- Strict manifest-pin time-split provenance (`pins_before_cutoff`, zero
  `prospective` labels, real calendar dates, all 5 dates mandatory)
- Universal literal-token zero-ID hygiene across all 6 ID shapes
"""

from __future__ import annotations

import contextlib
import copy
import dataclasses
import decimal
import hashlib
import importlib.util
import io
import json
import math
import subprocess
import sys
import tempfile
import traceback
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

from scripts.bench import measure_stat_caps
from scripts.bench.measure_bootstrap_coverage import (
    main as coverage_main,
    measure_species_coverage_row,
)
from scripts.bench.measure_stat_caps import (
    CLOPPER_PEARSON_SAMPLE_COUNT,
    CLOPPER_PEARSON_SAMPLE_SEED,
    _dec_beta_ppf,
    _dec_lgamma_int,
    _dec_pi,
    _dec_reg_beta_and_pdf,
    build_arg_parser as stat_caps_arg_parser,
    clopper_pearson_combined_k,
    clopper_pearson_grid,
    clopper_pearson_seeded_sample,
    main as stat_caps_main,
    measure_clopper_pearson_grid,
    measure_mcnemar_exhaustive,
)
from scripts.bench.pretrained import (
    ProjectedEndpoint,
    project_onto_external_cohort,
    project_onto_fold_file,
    project_onto_rev14_dataset,
)
from scripts.bench.protocol import (
    BenchError,
    EXTERNAL_COHORT_FORMAT,
    MODE_PRETRAINED,
    MODE_TRAINABLE,
    RESULT_FORMAT,
    SELECTION_ROLE_EVAL_ONLY,
    SELECTION_ROLE_INTERNAL_CV,
    TIER_PROXY_CLASS,
    TIER_SUPPORTED_PRIMARY,
    TIER_SUPPORTED_UNGRADED,
    TIER_UNSUPPORTED,
    TIME_PROVENANCE_EXTERNAL_RETRO,
    TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
    TIME_PROVENANCE_RETRO_MODERN_DB,
    TIME_PROVENANCE_RETRO_SAME_DB,
    VALID_TIME_PROVENANCES,
    canonical_json_bytes,
    load_adapter,
    load_all_adapters,
    load_rev14_m_registry,
    validate_time_provenance,
)
from scripts.bench.score import (
    BOOTSTRAP_HI_INDEX,
    BOOTSTRAP_LO_INDEX,
    BOOTSTRAP_RESAMPLES,
    CLOPPER_PEARSON_CAP_MEASURED_K_COUNT,
    CLOPPER_PEARSON_CAP_MEASURED_MAX_ERR,
    CLOPPER_PEARSON_CAP_MEASURED_MAX_ERR_12,
    CLOPPER_PEARSON_MAX_N,
    MCNEMAR_CAP_MEASURED_MAX_ERR,
    MCNEMAR_MAX_DISCORDANT,
    MIN_SPECIES_UNWARNED,
    MIN_VALID_RESAMPLES,
    _compile_extra_id_pattern,
    _interval_from_valid,
    _percentile_95_indices,
    _full_denominator_coverage,
    _r12,
    _score_projected_endpoint,
    _strip_file_endings,
    _summarize_tier,
    bounds_under_uncalled,
    check_zero_id_hygiene,
    clopper_pearson_ci,
    find_known_id_spans,
    join_lineage_groups,
    lineage_cluster_bootstrap,
    mcnemar_exact_p,
    min_valid_draws_for,
    scan_text_zero_id,
    score_pretrained_cohort,
    score_trainable_cohort,
    sha256_seed_int,
    species_cluster_bootstrap,
    wilson_ci,
    write_result_atomic,
)
from scripts.bench.trainable import run_trainable_dataset
from scripts.bench.vocab import DRUGS_RS, REPO_ROOT, drug_slug, load_vocabulary
from tests.bench.common import (
    build_synthetic_export,
    build_synthetic_fold_file,
    runtime_accession_probes,
    runtime_dna_run,
    runtime_dot_id,
    synthetic_genome_ids,
)
from tests.bench.test_trainable import _synthetic_linear_fitter


def _stop_text(exc: BaseException) -> str:
    """A stop's type name, message and whole traceback as 1 text, to check that none of them shows an ID."""
    return "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))


def _binom_upper_tail(n: int, k: int, p: float) -> float:
    return sum(math.comb(n, i) * (p ** i) * ((1.0 - p) ** (n - i)) for i in range(k, n + 1))


def _binom_lower_tail(n: int, k: int, p: float) -> float:
    return sum(math.comb(n, i) * (p ** i) * ((1.0 - p) ** (n - i)) for i in range(0, k + 1))


def _make_endpoint(
    dataset: str,
    species_slug: str,
    drug: str,
    tier: str,
    *,
    n_r: int = 30,
    n_s: int = 30,
    tp: int = 27,
    tn: int = 28,
    no_call_r: int = 0,
    no_call_s: int = 0,
    i_r: int = 0,
    i_s: int = 0,
    failure_r: int = 0,
    failure_s: int = 0,
    learner_tp: int | None = None,
    learner_tn: int | None = None,
    learner_no_call_r: int = 0,
    learner_no_call_s: int = 0,
    id_seed: int = 301,
    split_scheme: str = "lineage",
    selection_role: str = SELECTION_ROLE_INTERNAL_CV,
    unsupported_reason: str = "-",
    reading: str = "who_assoc",
    in_m: bool | None = None,
    i_record_count: int = 0,
    n_lineages: int = 12,
    tool: str | None = "tbprofiler",
) -> ProjectedEndpoint:
    total = n_r + n_s
    gids = synthetic_genome_ids(total, seed=id_seed, prefix="syn_sc")
    truth: list[bool] = []
    lineages: list[int] = []
    calls: list[str] = []
    l_calls: list[str] = []

    fn = n_r - tp - no_call_r - i_r - failure_r
    fp = n_s - tn - no_call_s - i_s - failure_s
    assert fn >= 0 and fp >= 0

    ltp = tp - 2 if learner_tp is None else learner_tp
    ltn = tn - 1 if learner_tn is None else learner_tn

    r_calls = (
        ["R"] * tp
        + ["S"] * fn
        + ["no_call"] * no_call_r
        + ["I"] * i_r
        + ["failure"] * failure_r
    )
    s_calls = (
        ["S"] * tn
        + ["R"] * fp
        + ["no_call"] * no_call_s
        + ["I"] * i_s
        + ["failure"] * failure_s
    )
    if tier == TIER_UNSUPPORTED:
        r_calls = ["unsupported"] * n_r
        s_calls = ["unsupported"] * n_s

    for j, c in enumerate(r_calls):
        truth.append(True)
        lineages.append(j % n_lineages)
        calls.append(c)
        if j < learner_no_call_r:
            l_calls.append("no_call")
        elif j - learner_no_call_r < ltp:
            l_calls.append("R")
        else:
            l_calls.append("S")
    for j, c in enumerate(s_calls):
        truth.append(False)
        lineages.append(j % n_lineages)
        calls.append(c)
        if j < learner_no_call_s:
            l_calls.append("no_call")
        elif j - learner_no_call_s < ltn:
            l_calls.append("S")
        else:
            l_calls.append("R")

    i_ids = tuple(gids[:i_record_count]) if i_record_count > 0 else ()
    return ProjectedEndpoint(
        dataset=dataset,
        species_slug=species_slug,
        canonical_drug=drug,
        split_scheme=split_scheme,
        selection_role=selection_role,
        support_tier=tier,
        unsupported_reason=unsupported_reason,
        reading=reading,
        genome_ids=tuple(gids),
        truth=tuple(truth),
        lineages=tuple(lineages),
        calls=tuple(calls),
        fold_of=tuple(0 for _ in gids),
        comparator_calls={"scm:lineage": tuple(l_calls)},
        in_m=in_m,
        i_record_genome_ids=i_ids,
        tool=tool,
    )


def _make_trainable_run(species_slug: str, drug: str, tier: str, reason: object, **counts: int) -> dict[str, object]:
    """1 made-up xgboost run of 1 fold; every count not given is 0."""
    fold = {
        "fold": 0, "tp": 0, "fp": 0, "tn": 0, "fn": 0, "no_call_r": 0, "no_call_s": 0,
        "i_r": 0, "i_s": 0, "failure_r": 0, "failure_s": 0,
    }
    fold.update(counts)
    fold["n"] = sum(v for k, v in fold.items() if k != "fold")
    return {
        "tool": "xgboost",
        "dataset": f"{species_slug}__{drug}",
        "species_slug": species_slug,
        "canonical_drug": drug,
        "split_scheme": "lineage",
        "selection_role": SELECTION_ROLE_INTERNAL_CV,
        "support_tier": tier,
        "unsupported_reason": reason,
        "in_m": False,
        "folds": [fold],
    }


class StatisticalPrimitivesTests(unittest.TestCase):
    def test_clopper_pearson_exact_binomial_tails_and_tested_cap(self):
        """Finding 3: exact small-n tails, valid bounds at tested cap 10,000,000,
        and single-line ValueError refusal above cap."""
        self.assertEqual(clopper_pearson_ci(0, 0), (None, None))
        lo0, hi0 = clopper_pearson_ci(0, 20)
        self.assertEqual(lo0, 0.0)
        self.assertAlmostEqual(hi0, 1.0 - 0.025 ** (1.0 / 20.0), places=11)

        lo1, hi1 = clopper_pearson_ci(20, 20)
        self.assertEqual(hi1, 1.0)
        self.assertAlmostEqual(lo1, 0.025 ** (1.0 / 20.0), places=11)

        for k, n in ((1, 20), (5, 10), (18, 25), (45, 50), (80, 100)):
            lo, hi = clopper_pearson_ci(k, n)
            self.assertAlmostEqual(_binom_upper_tail(n, k, lo), 0.025, places=10)
            self.assertAlmostEqual(_binom_lower_tail(n, k, hi), 0.025, places=10)

        # Tested AT cap n = 10,000,000: no inversion, lo <= k/n <= hi
        self.assertEqual(CLOPPER_PEARSON_MAX_N, 10_000_000)
        for k in (1_000_000, 5_000_000):
            lo, hi = clopper_pearson_ci(k, CLOPPER_PEARSON_MAX_N)
            est = k / CLOPPER_PEARSON_MAX_N
            self.assertIsNotNone(lo)
            self.assertIsNotNone(hi)
            self.assertLess(lo, est)
            self.assertLess(est, hi)
        # Check exact half-width near 0.5 at n=10^7: z*0.5/sqrt(10^7) ~ 0.0003099
        lo_mid, hi_mid = clopper_pearson_ci(5_000_000, CLOPPER_PEARSON_MAX_N)
        self.assertAlmostEqual(lo_mid, 0.499690052599, places=7)
        self.assertAlmostEqual(hi_mid, 0.500309947401, places=7)

        # Above cap -> single-line ValueError
        with self.assertRaises(ValueError) as cm:
            clopper_pearson_ci(5_000_000, CLOPPER_PEARSON_MAX_N + 1)
        self.assertNotIn("\n", str(cm.exception))
        self.assertIn("exceeds tested cap", str(cm.exception))

    def test_wilson_ci_boundaries_and_values(self):
        spec = importlib.util.spec_from_file_location("c9_score_ref", REPO_ROOT / "scripts" / "c9-pick" / "score.py")
        c9 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(c9)

        self.assertEqual(wilson_ci(0, 0), (None, None))
        for k, n in ((0, 50), (1, 20), (25, 50), (80, 100), (950, 1000), (50, 50)):
            lo, hi = wilson_ci(k, n)
            ref_lo, ref_hi = c9.wilson(k, n)
            self.assertAlmostEqual(lo, ref_lo, places=11)
            self.assertAlmostEqual(hi, ref_hi, places=11)
        self.assertEqual(wilson_ci(0, 50)[0], 0.0)
        self.assertEqual(wilson_ci(50, 50)[1], 1.0)

    def test_mcnemar_exact_integer_branch_cap_and_kills_s04(self):
        """Finding 3 + kills planted fault S04 (exact integer branch up to m=1,000,
        O(1)-memory log-space branch up to tested cap 100,000, single-line refusal above)."""
        self.assertEqual(mcnemar_exact_p(0, 0), 1.0)
        self.assertEqual(mcnemar_exact_p(5, 5), 1.0)
        self.assertAlmostEqual(mcnemar_exact_p(10, 0), 2 / 1024, places=12)
        self.assertAlmostEqual(mcnemar_exact_p(0, 10), 2 / 1024, places=12)

        # Kills S04: m=14 (b=5, c=9) MUST take exact math.comb branch (0.423950195312),
        # whereas log-space branch rounds to 0.423950195313!
        self.assertEqual(mcnemar_exact_p(5, 9), 0.423950195312)

        # Log-space branch above 1,000 and AT tested cap m = 100,000
        self.assertEqual(MCNEMAR_MAX_DISCORDANT, 100_000)
        self.assertAlmostEqual(mcnemar_exact_p(600, 600), 1.0, places=9)
        p_large_diff = mcnemar_exact_p(650, 550)
        self.assertTrue(0.0 < p_large_diff < 0.01)

        self.assertEqual(mcnemar_exact_p(50_000, 50_000), 1.0)
        p_cap = mcnemar_exact_p(49_999, 50_001)
        self.assertAlmostEqual(p_cap, 0.997476873893, places=9)

        # Above cap -> single-line ValueError
        with self.assertRaises(ValueError) as cm:
            mcnemar_exact_p(50_001, 50_000)
        self.assertNotIn("\n", str(cm.exception))
        self.assertIn("exceeds tested cap", str(cm.exception))

    def test_finding4_stat_caps_measurement_script_and_mcnemar_49980(self):
        """Ruling 163 Finding 4 + Ruling 165 Finding 5 + kills P11 (F10), P12 (F12), P13 (F13), P14 (F09):
        - pins exact grid size (95), seeded sample size (1,000), and combined size (1,095),
        - reruns the 95-point grid at n=10,000,000 and compares full 12-digit max error (including hi bound),
        - verifies the worst k (4,472,495, lo bound) from the 1,095 measured k values to 12 digits,
        - verifies full 12-digit precision at n=1,000 and <1e-35 Newton convergence (kills F09),
        - pins measure_stat_caps.py CLI default arguments (m=100,000, cp_n=10,000,000, sample_count=1,000)."""
        self.assertEqual(MCNEMAR_CAP_MEASURED_MAX_ERR, 2.441e-10)
        self.assertEqual(CLOPPER_PEARSON_CAP_MEASURED_K_COUNT, 1095)
        self.assertEqual(CLOPPER_PEARSON_CAP_MEASURED_MAX_ERR, 2.875e-12)
        self.assertEqual(CLOPPER_PEARSON_CAP_MEASURED_MAX_ERR_12, "2.874604306434e-12")
        p_worst = mcnemar_exact_p(49_980, 50_020)
        self.assertEqual(p_worst, 0.901846793436)
        self.assertAlmostEqual(p_worst, 0.901846793191879731, delta=2.5e-10)

        mc_small = measure_mcnemar_exhaustive(m=1200)
        self.assertEqual(mc_small["m"], 1200)
        self.assertEqual(mc_small["k_values_checked"], 601)
        self.assertLess(mc_small["max_abs_error"], 1.0e-11)

        # Kills P11 (F10): pin exact 95-point grid and >= 1,000 seeded sample size
        grid_ks, sample_ks, combined_ks = clopper_pearson_combined_k(CLOPPER_PEARSON_MAX_N)
        self.assertEqual(len(grid_ks), 95)
        self.assertEqual(CLOPPER_PEARSON_SAMPLE_COUNT, 1000)
        self.assertGreaterEqual(len(sample_ks), 1000)
        self.assertEqual(len(sample_ks), 1000)
        self.assertEqual(len(combined_ks), 1095)
        self.assertTrue(set(grid_ks).isdisjoint(sample_ks))
        self.assertEqual(
            sample_ks,
            clopper_pearson_seeded_sample(
                CLOPPER_PEARSON_MAX_N,
                sample_count=CLOPPER_PEARSON_SAMPLE_COUNT,
                seed=CLOPPER_PEARSON_SAMPLE_SEED,
                exclude=set(grid_ks),
            ),
        )
        # Representative 2% quantile points from step in range(1, 50)
        self.assertIn(200_000, grid_ks)
        self.assertIn(4_800_000, grid_ks)
        self.assertIn(9_800_000, grid_ks)
        self.assertIn(4_472_495, sample_ks)

        # Kills P12 (F12) & P14 (F09): rerun 95-point grid at n=10,000,000 and verify full 12-digit hi-bound max
        cp_grid_res = measure_clopper_pearson_grid(CLOPPER_PEARSON_MAX_N, grid=grid_ks)
        self.assertEqual(cp_grid_res["n"], CLOPPER_PEARSON_MAX_N)
        self.assertEqual(cp_grid_res["k_values_checked"], 95)
        self.assertEqual(cp_grid_res["bound_inversions"], 0)
        self.assertEqual(cp_grid_res["worst_k"], 1_000_000)
        self.assertEqual(cp_grid_res["worst_end"], "hi")
        self.assertEqual(cp_grid_res["max_abs_error_str"], "1.841303958593e-12")
        self.assertEqual(cp_grid_res["max_abs_error_4sig"], "1.841e-12")

        # Verify worst point from the 1,095 measured k values (k=4,472,495, lo bound) to 12 digits
        cp_worst_res = measure_clopper_pearson_grid(CLOPPER_PEARSON_MAX_N, grid=[4_472_495])
        self.assertEqual(cp_worst_res["worst_k"], 4_472_495)
        self.assertEqual(cp_worst_res["worst_end"], "lo")
        self.assertEqual(cp_worst_res["max_abs_error_str"], CLOPPER_PEARSON_CAP_MEASURED_MAX_ERR_12)
        self.assertEqual(cp_worst_res["max_abs_error_4sig"], "2.875e-12")

        # Kills P14 (F09): full 12-digit check at n=1,000 AND direct _dec_beta_ppf residual < 1e-35
        cp_small = measure_clopper_pearson_grid(n=1000, grid=[0, 1, 500, 999, 1000])
        self.assertEqual(cp_small["n"], 1000)
        self.assertEqual(cp_small["k_values_checked"], 5)
        self.assertEqual(cp_small["bound_inversions"], 0)
        self.assertEqual(cp_small["worst_k"], 1)
        self.assertEqual(cp_small["worst_end"], "lo")
        self.assertEqual(cp_small["max_abs_error_str"], "4.912940431337e-13")

        with decimal.localcontext() as ctx:
            ctx.prec = 60
            half_ln_2pi = (2 * _dec_pi(60)).ln() / 2
            target = decimal.Decimal("0.025")
            got_lo, _ = clopper_pearson_ci(500, 1000)
            root = _dec_beta_ppf(target, 500, 501, float(got_lo) + 1e-11, half_ln_2pi)
            log_norm = (
                _dec_lgamma_int(1001, half_ln_2pi)
                - _dec_lgamma_int(500, half_ln_2pi)
                - _dec_lgamma_int(501, half_ln_2pi)
            )
            cdf_at_root, _ = _dec_reg_beta_and_pdf(root, 500, 501, log_norm)
            self.assertLess(abs(cdf_at_root - target), decimal.Decimal("1e-35"))

        # Kills P13 (F13): verify measure_stat_caps.py CLI default arguments (m=100,000, cp_n=10,000,000, sample_count=1,000)
        parsed_defaults = stat_caps_arg_parser().parse_args([])
        self.assertEqual(parsed_defaults.mcnemar_m, MCNEMAR_MAX_DISCORDANT)
        self.assertEqual(parsed_defaults.cp_n, CLOPPER_PEARSON_MAX_N)
        self.assertEqual(parsed_defaults.cp_sample_count, CLOPPER_PEARSON_SAMPLE_COUNT)
        self.assertEqual(parsed_defaults.cp_seed, CLOPPER_PEARSON_SAMPLE_SEED)

        seen_mc_args: list[int] = []
        seen_cp_args: list[tuple[int, int, int]] = []

        def fake_mc(m: int):
            seen_mc_args.append(m)
            return {"m": m}

        def fake_cp(n: int, *, sample_count: int, seed: int):
            seen_cp_args.append((n, sample_count, seed))
            return {"n": n, "sample_count": sample_count, "seed": seed}

        buf = io.StringIO()
        with (
            mock.patch.object(measure_stat_caps, "measure_mcnemar_exhaustive", side_effect=fake_mc),
            mock.patch.object(measure_stat_caps, "measure_clopper_pearson_grid", side_effect=fake_cp),
            contextlib.redirect_stdout(buf),
        ):
            rc = stat_caps_main([])
        self.assertEqual(rc, 0)
        self.assertEqual(seen_mc_args, [100_000])
        self.assertEqual(seen_cp_args, [(10_000_000, 1000, 20261204)])
        self.assertEqual(json.loads(buf.getvalue())["mcnemar"]["m"], 100_000)

    def test_worst_and_best_bounds_under_no_call_and_failure(self):
        b = bounds_under_uncalled(tp=36, fp=2, tn=38, fn=4, uncalled_r=10, uncalled_s=10)
        self.assertAlmostEqual(b["sensitivity_worst"], 36 / 50, places=12)
        self.assertAlmostEqual(b["sensitivity_best"], 46 / 50, places=12)
        self.assertAlmostEqual(b["specificity_worst"], 38 / 50, places=12)
        self.assertAlmostEqual(b["specificity_best"], 48 / 50, places=12)
        self.assertAlmostEqual(b["vme_best"], 4 / 50, places=12)
        self.assertAlmostEqual(b["vme_worst"], 14 / 50, places=12)
        self.assertAlmostEqual(b["me_best"], 2 / 50, places=12)
        self.assertAlmostEqual(b["me_worst"], 12 / 50, places=12)
        self.assertLessEqual(b["sensitivity_worst"], 36 / 40)
        self.assertLessEqual(36 / 40, b["sensitivity_best"])
        self.assertLessEqual(b["vme_best"], 4 / 40)
        self.assertLessEqual(4 / 40, b["vme_worst"])


class TierSeparationBootstrapAndProvenanceTests(unittest.TestCase):
    def test_min_class_25_tier_separation_s10_s12_s16_s21_s26_and_m_dual_readings(self):
        """Tests tier separation, full-denominator coverage, M-dataset dual readings (Finding 7),
        and kills planted faults S10, S12, S16, S21, S26."""
        adapter = load_adapter("tbprofiler")
        eps = [
            # Eligible primary (28 R called, 28 S called; marked M with 6 I-record genomes)
            _make_endpoint(
                "mycobacterium_tuberculosis__isoniazid",
                "mycobacterium_tuberculosis",
                "isoniazid",
                TIER_SUPPORTED_PRIMARY,
                n_r=30,
                n_s=30,
                tp=26,
                tn=27,
                no_call_r=2,
                failure_s=2,
                id_seed=401,
                in_m=True,
                i_record_count=6,
            ),
            # Eligible primary (exact 25 R / 25 S boundary, tied with learner -> kills S16!)
            _make_endpoint(
                "mycobacterium_tuberculosis__rifampin",
                "mycobacterium_tuberculosis",
                "rifampin",
                TIER_SUPPORTED_PRIMARY,
                n_r=25,
                n_s=25,
                tp=23,
                tn=24,
                learner_tp=23,
                learner_tn=24,
                id_seed=402,
                in_m=False,
            ),
            # Below min_class on R (24 R called, 25 S called -> ineligible)
            _make_endpoint(
                "mycobacterium_tuberculosis__linezolid",
                "mycobacterium_tuberculosis",
                "linezolid",
                TIER_SUPPORTED_PRIMARY,
                n_r=26,
                n_s=25,
                tp=20,
                tn=24,
                no_call_r=2,
                id_seed=403,
            ),
            # Below min_class on S (25 R called, 24 S called -> ineligible; kills S10!)
            _make_endpoint(
                "mycobacterium_tuberculosis__ethambutol",
                "mycobacterium_tuberculosis",
                "ethambutol",
                TIER_SUPPORTED_PRIMARY,
                n_r=25,
                n_s=26,
                tp=23,
                tn=22,
                no_call_s=2,
                id_seed=404,
            ),
            # Eligible overall (30 R, 30 S), but learner leaves 6 S as no_call ->
            # pairwise has 30 R and only 24 S -> pairwise ineligible (kills S12)
            # AND learner no_call on 4 R excluded rather than counted as S (kills S26!)
            _make_endpoint(
                "mycobacterium_tuberculosis__kanamycin",
                "mycobacterium_tuberculosis",
                "kanamycin",
                TIER_SUPPORTED_PRIMARY,
                n_r=30,
                n_s=30,
                tp=28,
                tn=29,
                learner_tp=26,
                learner_tn=24,
                learner_no_call_r=4,
                learner_no_call_s=6,
                id_seed=405,
            ),
            # Supported ungraded (never pooled into summary_primary)
            _make_endpoint(
                "mycobacterium_tuberculosis__cycloserine",
                "mycobacterium_tuberculosis",
                "cycloserine",
                TIER_SUPPORTED_UNGRADED,
                n_r=30,
                n_s=30,
                tp=0,
                tn=30,
                id_seed=406,
            ),
            # Proxy class (never pooled into summary_primary)
            _make_endpoint(
                "mycobacterium_tuberculosis__ciprofloxacin",
                "mycobacterium_tuberculosis",
                "ciprofloxacin",
                TIER_PROXY_CLASS,
                n_r=30,
                n_s=30,
                tp=27,
                tn=25,
                id_seed=407,
            ),
            # Unsupported (counted in full-denominator coverage only)
            _make_endpoint(
                "mycobacterium_tuberculosis__amoxicillin",
                "mycobacterium_tuberculosis",
                "amoxicillin",
                TIER_UNSUPPORTED,
                n_r=30,
                n_s=30,
                tp=0,
                tn=0,
                id_seed=408,
                unsupported_reason="drug_not_in_tbdb",
            ),
        ]

        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        known_ids = {g for ep in eps for g in ep.genome_ids}
        doc1 = score_pretrained_cohort(adapter, eps, split_scheme="lineage", time_provenance=prov, known_genome_ids=known_ids)
        doc2 = score_pretrained_cohort(adapter, list(reversed(eps)), split_scheme="lineage", time_provenance=prov, known_genome_ids=known_ids)

        # Byte-for-byte determinism regardless of input list order
        self.assertEqual(canonical_json_bytes(doc1), canonical_json_bytes(doc2))
        self.assertEqual(doc1["format"], RESULT_FORMAT)
        self.assertEqual(doc1["bootstrap_resamples"], BOOTSTRAP_RESAMPLES)
        self.assertEqual(doc1["bootstrap_cluster_unit"], "lineage")

        ep_by_id = {e["dataset"]: e for e in doc1["endpoints"]}

        # Kills S10: ethambutol (25 R called, 24 S called) MUST be ineligible
        self.assertFalse(ep_by_id["mycobacterium_tuberculosis__ethambutol"]["eligible_common_support"])
        self.assertEqual(ep_by_id["mycobacterium_tuberculosis__ethambutol"]["ineligible_reason"], "below_min_class_25")
        self.assertFalse(ep_by_id["mycobacterium_tuberculosis__linezolid"]["eligible_common_support"])

        # Kills S12 & S26: kanamycin overall eligible (30 R, 30 S), but pairwise has 26 R and 24 S
        # (learner no_call excluded rather than turned into S!)
        kan_pw = ep_by_id["mycobacterium_tuberculosis__kanamycin"]["pairwise_common_support"]["scm:lineage"]
        self.assertFalse(kan_pw["eligible_common_support"])
        self.assertEqual(kan_pw["common_called_r"], 26)
        self.assertEqual(kan_pw["common_called_s"], 24)
        self.assertEqual(kan_pw["learner_metrics"]["tp"], 26)
        self.assertEqual(kan_pw["learner_metrics"]["fn"], 0)

        # Kills S16: rifampin tie (d == 0.0) counted in equal=1, NOT tool_ahead!
        pw_sum = doc1["summary_primary"]["pairwise_common_support"]["scm:lineage"]
        self.assertEqual(pw_sum["equal"], 1)
        self.assertEqual(pw_sum["tool_ahead"], 1)
        self.assertEqual(pw_sum["learner_ahead"], 0)

        # Finding 7: marked M dataset (isoniazid) has 2 readings; unmarked (rifampin) has 1 reading!
        inh_ep = ep_by_id["mycobacterium_tuberculosis__isoniazid"]
        rif_ep = ep_by_id["mycobacterium_tuberculosis__rifampin"]
        self.assertTrue(inh_ep["in_m"])
        self.assertEqual(sorted(inh_ep["m_readings"].keys()), ["all_scored", "without_i_records"])
        self.assertEqual(inh_ep["m_readings"]["without_i_records"]["dropped_n"], 6)
        self.assertEqual(inh_ep["m_readings"]["without_i_records"]["counts"]["total_n"], 54)
        self.assertFalse(rif_ep["in_m"])
        self.assertEqual(list(rif_ep["m_readings"].keys()), ["all_scored"])

        # Tier isolation
        self.assertEqual(doc1["summary_primary"]["eligible_endpoints"], 3)
        self.assertGreater(doc1["summary_primary"]["metrics"]["balanced_accuracy"]["median"], 0.90)
        self.assertEqual(doc1["summary_ungraded"]["eligible_endpoints"], 1)
        self.assertAlmostEqual(doc1["summary_ungraded"]["metrics"]["balanced_accuracy"]["median"], 0.50, places=6)
        self.assertEqual(doc1["summary_proxy_class"]["eligible_endpoints"], 1)

        # Kills S21: mixing internal_cv and evaluation_only endpoints in one cohort refused
        mixed = [
            _make_endpoint(
                "mycobacterium_tuberculosis__rifampin",
                "mycobacterium_tuberculosis",
                "rifampin",
                TIER_SUPPORTED_PRIMARY,
                selection_role=SELECTION_ROLE_INTERNAL_CV,
                id_seed=420,
            ),
            _make_endpoint(
                "mycobacterium_tuberculosis__isoniazid",
                "mycobacterium_tuberculosis",
                "isoniazid",
                TIER_SUPPORTED_PRIMARY,
                selection_role=SELECTION_ROLE_EVAL_ONLY,
                id_seed=421,
            ),
        ]
        with self.assertRaisesRegex(BenchError, "cannot mix selection_roles"):
            score_pretrained_cohort(adapter, mixed, split_scheme="lineage", time_provenance=prov)

    def test_species_bootstrap_warning_floor_20_and_exact_95_percent_kills_s13(self):
        """Finding 20 + kills planted fault S13 (95% indices 100/3899 vs 90%)."""
        self.assertEqual(MIN_SPECIES_UNWARNED, 20)
        self.assertEqual(BOOTSTRAP_LO_INDEX, 100)
        self.assertEqual(BOOTSTRAP_HI_INDEX, 3899)

        # Warning MUST be True below 20 species (6, 8, 10, 15, 19) and False at 20 species
        for n_sp in (4, 6, 8, 10, 15, 19):
            vals = {f"sp_{i:02d}": [0.70 + 0.01 * i] for i in range(n_sp)}
            res = species_cluster_bootstrap(vals, f"bench|warn|{n_sp}")
            self.assertTrue(res["coarse_cluster_warning"], f"expected warning at {n_sp} species")

        vals_20 = {f"sp_{i:02d}": [0.60 + 0.015 * i, 0.62 + 0.015 * i] for i in range(20)}
        seed_key = "bench|amrfinderplus|lineage|ba"
        b1 = species_cluster_bootstrap(vals_20, seed_key)
        b2 = species_cluster_bootstrap(vals_20, seed_key)
        self.assertEqual(b1, b2)
        self.assertFalse(b1["coarse_cluster_warning"])
        self.assertEqual(b1["resamples"], 4000)

        # Kills S13: independently draw the exact 4,000 species resamples and verify 95% (100/3899)
        sp_keys = sorted(vals_20)
        arrays = [np.asarray(vals_20[k], dtype=np.float64) for k in sp_keys]
        rng = np.random.default_rng(sha256_seed_int(seed_key))
        meds = np.empty(4000, dtype=np.float64)
        for idx in range(4000):
            drawn = rng.integers(0, len(sp_keys), size=len(sp_keys))
            meds[idx] = float(np.median(np.concatenate([arrays[int(i)] for i in drawn])))
        meds.sort()
        self.assertEqual(b1["median_ci_lo"], _r12(float(meds[100])))
        self.assertEqual(b1["median_ci_hi"], _r12(float(meds[3899])))
        # Confirm 95% bounds strictly differ from 90% bounds (200/3799)
        self.assertLess(b1["median_ci_lo"], _r12(float(meds[200])))
        self.assertGreater(b1["median_ci_hi"], _r12(float(meds[3799])))

    def test_lineage_bootstrap_valid_draw_floor_cluster_rules_kills_s11_s14_s15_s25(self):
        """Finding 21 + kills planted faults S11, S14, S15, S25."""
        # Kills S15: join_lineage_groups numbers roots by SMALLEST genome_id (not largest)
        ep_order = ProjectedEndpoint(
            dataset="sp__drug",
            species_slug="sp",
            canonical_drug="drug",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="tool_default",
            genome_ids=("syn_a", "syn_z", "syn_m"),
            truth=(True, True, False),
            lineages=(0, 0, 1),
            calls=("R", "R", "S"),
            fold_of=(0, 0, 0),
        )
        grp_map, n_grp = join_lineage_groups([ep_order])
        self.assertEqual(n_grp, 2)
        self.assertEqual(grp_map["syn_a"], grp_map["syn_z"])
        self.assertEqual(grp_map["syn_a"], 0)  # root syn_a < root syn_m!
        self.assertEqual(grp_map["syn_m"], 1)

        # Kills S25: lineage=None forms distinct singleton clusters (NOT merged into one cluster)
        ep_none = ProjectedEndpoint(
            dataset="sp__drug_none",
            species_slug="sp",
            canonical_drug="drug",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="tool_default",
            genome_ids=("syn_n1", "syn_n2", "syn_n3"),
            truth=(True, False, True),
            lineages=(None, None, None),
            calls=("R", "S", "R"),
            fold_of=(0, 0, 0),
        )
        grp_none, n_none = join_lineage_groups([ep_none])
        self.assertEqual(n_none, 3)
        self.assertEqual(len(set(grp_none.values())), 3)

        # Kills S14: valid-draw floor = 95% (3,800 of 4,000)
        self.assertEqual(MIN_VALID_RESAMPLES, 3800)
        lo_40, hi_40, nv_40 = _interval_from_valid([0.8] * 40 + [None] * 3960, total_draws=4000)
        self.assertEqual((lo_40, hi_40, nv_40), (None, None, 40))
        lo_3799, hi_3799, nv_3799 = _interval_from_valid([0.8] * 3799 + [None] * 201, total_draws=4000)
        self.assertEqual((lo_3799, hi_3799, nv_3799), (None, None, 3799))
        lo_3800, hi_3800, nv_3800 = _interval_from_valid([0.8] * 3800 + [None] * 200, total_draws=4000)
        self.assertEqual((lo_3800, hi_3800, nv_3800), (0.8, 0.8, 3800))

        # End-to-end lineage bootstrap with sparse R cluster (~63% valid < 95% floor -> None CI!)
        gids_sparse = synthetic_genome_ids(40, seed=505, prefix="syn_sp")
        ep_sparse = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__rifampin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="rifampin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=tuple(gids_sparse),
            truth=tuple(i == 0 for i in range(40)),
            lineages=tuple(range(40)),
            calls=tuple("R" if i == 0 else "S" for i in range(40)),
            fold_of=tuple(0 for _ in range(40)),
        )
        lb_sparse = lineage_cluster_bootstrap([ep_sparse], "bench|sparse|test")
        ba_ci = lb_sparse["per_endpoint"][ep_sparse.dataset]["balanced_accuracy"]
        self.assertEqual(ba_ci["total_draws"], 4000)
        self.assertEqual(ba_ci["min_valid_draws"], 3800)
        self.assertLess(ba_ci["valid_draw_count"], 3800)
        self.assertIsNone(ba_ci["ci_lo"])
        self.assertIsNone(ba_ci["ci_hi"])

        # Kills S11: learner 'no_call' MUST be excluded in lineage_cluster_bootstrap pairs (NOT 'S'!)
        # Give 25 R where both call R + 25 R where tool calls R and learner is 'no_call', and 30 S both S.
        # If learner 'no_call' were treated as 'S', learner sens=0.5 so tool-learner BA diff = +0.25.
        # Properly excluded, both have sens=1.0 & spec=1.0 so diff = 0.0 on every valid draw!
        ep_s11 = _make_endpoint(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            TIER_SUPPORTED_PRIMARY,
            n_r=50,
            n_s=30,
            tp=50,
            tn=30,
            learner_tp=25,
            learner_tn=30,
            learner_no_call_r=25,
            id_seed=509,
            n_lineages=10,
        )
        lb_s11 = lineage_cluster_bootstrap([ep_s11], "bench|s11|test")
        diff_ci = lb_s11["per_endpoint"][ep_s11.dataset]["comparator_diffs"]["scm:lineage"]
        self.assertGreaterEqual(diff_ci["valid_draw_count"], 3800)
        self.assertEqual(diff_ci["ba_diff_ci_lo"], 0.0)
        self.assertEqual(diff_ci["ba_diff_ci_hi"], 0.0)

    def test_ruling165_p6_lineage_bootstrap_two_endpoints_sparse_class_preserves_valid_draws(self):
        """Kills P6 (F47 score.py:726): with two endpoints where one has a sparse class
        (~37% NaN draws) and the other is valid on every draw (4,000/4,000), the across-endpoint
        median keeps all 4,000 draws where at least one endpoint is valid instead of dropping
        every draw where the sparse endpoint is NaN."""
        gids = tuple(synthetic_genome_ids(80, seed=515, prefix="syn_p6"))
        # 40 lineage clusters, 2 genomes per cluster:
        # - ep_dense has 1 R and 1 S in EVERY cluster -> 4,000/4,000 valid draws.
        # - ep_sparse has 1 R in cluster 0 ONLY and 79 S -> ~2,530 valid draws (< 3,800).
        lineages = tuple(i // 2 for i in range(80))
        ep_dense = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__rifampin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="rifampin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids,
            truth=tuple(i % 2 == 0 for i in range(80)),
            lineages=lineages,
            calls=tuple("R" if i % 2 == 0 else "S" for i in range(80)),
            fold_of=tuple(0 for _ in range(80)),
            in_m=False,
        )
        ep_sparse = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__kanamycin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="kanamycin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids,
            truth=tuple(i == 0 for i in range(80)),
            lineages=lineages,
            calls=tuple("R" if i == 0 else "S" for i in range(80)),
            fold_of=tuple(0 for _ in range(80)),
            in_m=False,
        )
        lb = lineage_cluster_bootstrap([ep_dense, ep_sparse], "bench|p6|two_endpoints")
        dense_ba = lb["per_endpoint"][ep_dense.dataset]["balanced_accuracy"]
        sparse_ba = lb["per_endpoint"][ep_sparse.dataset]["balanced_accuracy"]
        med_ba = lb["median_metrics"]["balanced_accuracy"]
        self.assertEqual(dense_ba["valid_draw_count"], 4000)
        self.assertLess(sparse_ba["valid_draw_count"], 3800)
        self.assertIsNone(sparse_ba["ci_lo"])
        # Kills F47: ~np.all(np.isnan(mat), axis=0) keeps all 4,000 draws!
        self.assertEqual(med_ba["valid_draw_count"], 4000)
        self.assertIsNotNone(med_ba["median_ci_lo"])
        self.assertIsNotNone(med_ba["median_ci_hi"])

    def test_time_split_provenance_strict_manifest_pins_kills_p12_p13_p14_p15_s20(self):
        """Finding 6 + kills planted faults P12, P13, P14, P15, S20."""
        # 1. Valid pins_before_cutoff passes when ALL 5 dates <= cutoff on both modes
        for mode in ("pretrained", "trainable"):
            ok = validate_time_provenance(
                split_scheme="time",
                declared_label=TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
                fold_cutoff_date="2023-01-01",
                software_release_date="2022-06-01",
                database_release_date="2022-12-15",
                weights_release_date="2022-12-15",
                training_labels_max_date="2022-12-31",
                mode=mode,
                is_bvbrc_insertion_time_split=True,
            )
            self.assertEqual(ok["label"], TIME_PROVENANCE_PINS_BEFORE_CUTOFF)

        # 2. Any label containing 'prospective' is ALWAYS refused (Finding 6)
        banned_hist_label = "historical_" + "prospective"
        for bad_label in (banned_hist_label, "prospective", "time_prospective"):
            with self.assertRaisesRegex(BenchError, "must never contain 'prospective'"):
                validate_time_provenance(
                    split_scheme="time",
                    declared_label=bad_label,
                    fold_cutoff_date="2023-01-01",
                    software_release_date="2022-06-01",
                    database_release_date="2022-12-15",
                    weights_release_date="2022-12-15",
                    training_labels_max_date="2022-12-31",
                    mode="pretrained",
                )

        # 3. Invalid calendar dates (2019-99-99, 2023-02-29) ALWAYS refused on both modes
        for mode in ("pretrained", "trainable"):
            for bad_date in ("2019-99-99", "2023-02-29", "2022/01/01"):
                with self.assertRaisesRegex(BenchError, "real calendar date|YYYY-MM-DD"):
                    validate_time_provenance(
                        split_scheme="time",
                        declared_label=TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
                        fold_cutoff_date="2023-01-01",
                        software_release_date=bad_date,
                        database_release_date="2022-12-15",
                        weights_release_date="2022-12-15",
                        training_labels_max_date="2022-12-31",
                        mode=mode,
                    )

        # 4. ALL 10 missing date combinations (5 dates x 2 modes) refused! (kills P13 & P14)
        base_kwargs = {
            "split_scheme": "time",
            "declared_label": TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
            "fold_cutoff_date": "2023-01-01",
            "software_release_date": "2022-06-01",
            "database_release_date": "2022-12-15",
            "weights_release_date": "2022-12-15",
            "training_labels_max_date": "2022-12-31",
        }
        date_fields = (
            "fold_cutoff_date",
            "software_release_date",
            "database_release_date",
            "weights_release_date",
            "training_labels_max_date",
        )
        for mode in ("pretrained", "trainable"):
            for field in date_fields:
                kw = dict(base_kwargs, mode=mode)
                kw[field] = None
                with self.assertRaises(BenchError, msg=f"missing {field} in {mode} must stop"):
                    validate_time_provenance(**kw)

        # 5. ALL 8 post-cutoff dates (4 release/label dates x 2 modes) refused! (kills P15)
        for mode in ("pretrained", "trainable"):
            for field in date_fields[1:]:
                kw = dict(base_kwargs, mode=mode)
                kw[field] = "2024-05-01"
                with self.assertRaises(BenchError, msg=f"post-cutoff {field} in {mode} must stop"):
                    validate_time_provenance(**kw)

        # 6. Kills P12: undated DB on BV-BRC time split counts as modern -> retro_same_db refused!
        with self.assertRaisesRegex(BenchError, "retrospective_modern_db"):
            validate_time_provenance(
                split_scheme="time",
                declared_label=TIME_PROVENANCE_RETRO_SAME_DB,
                fold_cutoff_date="2023-01-01",
                software_release_date="2022-06-01",
                database_release_date=None,
                mode="pretrained",
                is_bvbrc_insertion_time_split=True,
            )

        # 7. Properly labeled retrospective_modern_db passes
        retro = validate_time_provenance(
            split_scheme="time",
            declared_label=TIME_PROVENANCE_RETRO_MODERN_DB,
            fold_cutoff_date="2023-01-01",
            software_release_date="2026-08-07",
            database_release_date="2026-08-07",
            mode="pretrained",
            is_bvbrc_insertion_time_split=True,
        )
        self.assertEqual(retro["label"], TIME_PROVENANCE_RETRO_MODERN_DB)

        # 8. Caller overrides of manifest release dates are refused in score_pretrained_cohort
        adapter = load_adapter("tbprofiler")
        ep = _make_endpoint("mycobacterium_tuberculosis__rifampin", "mycobacterium_tuberculosis", "rifampin", TIER_SUPPORTED_PRIMARY, id_seed=601, split_scheme="time")
        for override_key in ("software_release_date", "database_release_date", "weights_release_date"):
            with self.assertRaisesRegex(BenchError, "adapter manifest pins"):
                score_pretrained_cohort(
                    adapter,
                    [ep],
                    split_scheme="time",
                    time_provenance={
                        "label": TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
                        "fold_cutoff_date": "2023-01-01",
                        "training_labels_max_date": "2022-12-31",
                        override_key: "2022-01-01",
                    },
                    known_genome_ids=set(ep.genome_ids),
                )

        # 9. Kills S20: score_pretrained_cohort MUST read software_pin.release_date from manifest
        # (a manifest with all pins <= cutoff passes; bumping software_pin.release_date past cutoff fails!)
        man_ok = copy.deepcopy(adapter.manifest)
        man_ok["software_pin"]["release_date"] = "2022-06-01"
        man_ok["database_pin"]["release_date"] = "2022-06-01"
        man_ok["weights_pin"] = {"release_date": "2022-06-01"}
        adapter_ok = dataclasses.replace(adapter, manifest=man_ok)
        doc_ok = score_pretrained_cohort(
            adapter_ok,
            [ep],
            split_scheme="time",
            time_provenance={
                "label": TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
                "fold_cutoff_date": "2023-01-01",
                "training_labels_max_date": "2022-12-31",
            },
            known_genome_ids=set(ep.genome_ids),
        )
        self.assertEqual(doc_ok["time_provenance"]["software_release_date"], "2022-06-01")

        man_post_sw = copy.deepcopy(man_ok)
        man_post_sw["software_pin"]["release_date"] = "2025-01-01"
        adapter_post_sw = dataclasses.replace(adapter, manifest=man_post_sw)
        with self.assertRaisesRegex(BenchError, "software_release_date"):
            score_pretrained_cohort(
                adapter_post_sw,
                [ep],
                split_scheme="time",
                time_provenance={
                    "label": TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
                    "fold_cutoff_date": "2023-01-01",
                    "training_labels_max_date": "2022-12-31",
                },
                known_genome_ids=set(ep.genome_ids),
            )

    def test_zero_id_hygiene_scan_catches_all_6_id_shapes_sequences_accessions_and_timing(self):
        """Finding 10 (Ruling 161) + Ruling 163 Findings 3 & 5 + kills N30, N31, N32, N33, N34, N35:
        matches all 6 ID shapes across all 7 delimited contexts (42 cases including
        between-dots `run.<ID>.json` and numeric-ending `<ID>.1`), plus runtime-assembled
        DNA run and seeded past-range accession probes."""
        adapter = load_adapter("tbprofiler")
        ep = _make_endpoint("mycobacterium_tuberculosis__rifampin", "mycobacterium_tuberculosis", "rifampin", TIER_SUPPORTED_PRIMARY, id_seed=701)
        dot_id = runtime_dot_id(seed=701)
        shape_ids = {
            "syn-iso-alpha-01",       # 1. letters + hyphens
            "syn_iso_beta_02",        # 2. letters + underscores
            "987654321",              # 3. pure numeric
            dot_id,                   # 4. 10-digit dot-separated numeric (seeded at runtime)
            "SynIsoGamma99",          # 5. plain alphanumeric
            "syn:iso/delta#07",       # 6. special-character ID
        }
        known_ids = set(ep.genome_ids) | shape_ids
        doc = score_pretrained_cohort(
            adapter,
            [ep],
            split_scheme="lineage",
            time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
            known_genome_ids=known_ids,
        )

        with tempfile.TemporaryDirectory() as tmp:
            out_path = Path(tmp) / "result.json"
            digest = write_result_atomic(out_path, doc, known_genome_ids=known_ids)
            self.assertEqual(len(digest), 64)
            self.assertEqual(check_zero_id_hygiene(out_path, known_genome_ids=known_ids)["genome_id_hits"], 0)

        # 1. Every one of the 6 known-ID shapes across all 7 contexts (42 cases!) MUST trigger refusal
        contexts = (
            ("standalone", lambda s: f"saw {s} here"),
            ("trailing_dot", lambda s: f"saw {s}."),
            ("file_ext", lambda s: f"file {s}.json"),
            ("numeric_ending", lambda s: f"file {s}.1"),
            ("between_dots", lambda s: f"file run.{s}.json"),
            ("hyphenated", lambda s: f"tag pre-{s}-post"),
            ("underscored", lambda s: f"tag pre_{s}_post"),
        )
        for sid in sorted(shape_ids):
            for ctx_name, fmt in contexts:
                with self.subTest(shape=sid, context=ctx_name):
                    sample_text = fmt(sid)
                    spans = find_known_id_spans(sample_text, known_ids)
                    self.assertGreaterEqual(len(spans), 1)
                    self.assertTrue(any(sample_text[a:b] == sid for a, b in spans))
                    with self.assertRaisesRegex(BenchError, "genome id hit"):
                        scan_text_zero_id(sample_text, known_genome_ids=known_ids, label="ctx")
                    leaked_id = copy.deepcopy(doc)
                    leaked_id["genotype_to_drug_rule"] += " " + sample_text
                    with self.assertRaisesRegex(BenchError, "genome id hit"):
                        check_zero_id_hygiene(leaked_id, known_genome_ids=known_ids)

        # A species file's IDs are matched like the caller's, between dots and inside an underscored token. The file
        # is made up here, in a temp dir, and no caller lists its IDs.
        by_context = dict(contexts)
        species_ids = {"between_dots": dot_id, "underscored": "syn_iso_beta_02"}
        with tempfile.TemporaryDirectory() as tmp:
            species_file = Path(tmp) / "species.json"
            genomes = {"genomes": [{"id": s} for s in species_ids.values()]}
            species_file.write_text(json.dumps(genomes), encoding="utf-8")
            for ctx_name, sid in species_ids.items():
                sample_text = by_context[ctx_name](sid)
                leaked_id = copy.deepcopy(doc)
                leaked_id["genotype_to_drug_rule"] += " " + sample_text
                with self.subTest(species_file=ctx_name, place="text"):
                    with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                        scan_text_zero_id(sample_text, species_json_paths=[species_file], label="ctx")
                    self.assertNotIn(sid, _stop_text(stop.exception))
                with self.subTest(species_file=ctx_name, place="result"):
                    with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                        check_zero_id_hygiene(leaked_id, species_json_paths=[species_file])
                    self.assertNotIn(sid, _stop_text(stop.exception))

            # The format stop keeps out a species file's ID as the scan does, from either of 2 files, in a result dict
            # and in a written file. The second file also lists number IDs and an ID's tab spelling, a backslash and a
            # t, which the repr of a format with a real tab shows. The stop keeps out the caller's ID beside the
            # species files too. A clean format still prints, though it holds the digits of the number ID 0, which the
            # scan never matches.
            # The scan counts 1 ID from each file. Each species file is opened once per call: by the stop when the
            # format is wrong, and by the scan when it is right.
            sp_id = synthetic_genome_ids(1, seed=917, prefix="syn_sp")[0]
            sp_tab_id, sp_tab_value = sp_id.replace("_", "\\t", 1), sp_id.replace("_", "\t", 1)
            caller_id = synthetic_genome_ids(1, seed=918, prefix="syn_cl")[0]
            second_file = Path(tmp) / "species-2.json"
            second_rows = [{"id": 7}, {"id": 0}, {"id": sp_id}, {"id": sp_tab_id}]
            second_file.write_text(json.dumps({"genomes": second_rows}), encoding="utf-8")
            files = [species_file, second_file]
            hidden_ids = (sp_id, sp_tab_id, species_ids["underscored"], caller_id)
            both_ids = copy.deepcopy(doc)
            both_ids["genotype_to_drug_rule"] += f" {species_ids['underscored']} {sp_id}"
            redacted_format = "result format redacted != 'grm-bench-result-v1'"
            result_file = Path(tmp) / "result.json"
            species_id_rows = (
                ("format holds an ID of file 2", dict(doc, format=f"synth-format-{sp_id}"), redacted_format),
                ("format holds an ID of file 1", dict(doc, format=f"synth-format-{species_ids['underscored']}"),
                 redacted_format),
                ("format respells an ID of file 2", dict(doc, format=f"synth-format-{sp_tab_value}"),
                 redacted_format),
            )
            for label, given_doc, text in (
                *species_id_rows,
                ("format holds a caller's ID", dict(doc, format=f"synth-format-{caller_id}"), redacted_format),
                ("clean format", dict(doc, format="synth-format-v0"),
                 "result format 'synth-format-v0' != 'grm-bench-result-v1'"),
                ("an ID of each file", both_ids, "zero-ID scan violation: 2 genome id hit(s) in result"),
                ("clean result", doc, None),
            ):
                result_file.write_bytes(canonical_json_bytes(given_doc))
                for place, given in (("result dict", given_doc), ("written file", result_file)):
                    count_opens = mock.patch("builtins.open", wraps=open)
                    with self.subTest(species_file=label, place=place), count_opens as opened:
                        if text is None:
                            hits = check_zero_id_hygiene(given, known_genome_ids={caller_id},
                                                         species_json_paths=files)["genome_id_hits"]
                            self.assertEqual(hits, 0)
                        else:
                            with self.assertRaises(BenchError) as stop:
                                check_zero_id_hygiene(given, known_genome_ids={caller_id}, species_json_paths=files)
                            self.assertEqual(str(stop.exception), text)
                            for sid in hidden_ids:
                                self.assertNotIn(sid, _stop_text(stop.exception))
                        opened_paths = [c.args[0] for c in opened.call_args_list]
                        self.assertEqual([opened_paths.count(str(f)) for f in files], [1, 1])

            # The format stop keeps out a species file's ID when the caller lists no IDs of its own, too.
            for label, given_doc, text in species_id_rows:
                result_file.write_bytes(canonical_json_bytes(given_doc))
                for place, given in (("result dict", given_doc), ("written file", result_file)):
                    with self.subTest(species_file=label, place=place, caller_ids="none"):
                        with self.assertRaises(BenchError) as stop:
                            check_zero_id_hygiene(given, species_json_paths=files)
                        self.assertEqual(str(stop.exception), text)
                        for sid in hidden_ids:
                            self.assertNotIn(sid, _stop_text(stop.exception))

            # A species file that cannot be read stops with the scorer's own stop on both paths, the format stop's and
            # the scan's: the file's place, the error's type and its reason. Neither the stop nor its traceback
            # shows any part of the file's path, and no file after the broken one is opened. The stop chains no read
            # error: its cause and its context are both empty.
            missing_file = Path(tmp) / "species-missing.json"
            empty_file = Path(tmp) / "species-empty.json"
            empty_file.write_text("", encoding="utf-8")
            list_id_file = Path(tmp) / "species-list-id.json"
            list_id_file.write_text(json.dumps({"genomes": [{"id": [sp_id]}]}), encoding="utf-8")
            no_id_file = Path(tmp) / "species-no-id.json"
            no_id_file.write_text(json.dumps({"genomes": [{"name": "synth-genome"}]}), encoding="utf-8")
            folder_file = Path(tmp) / "species-folder.json"
            folder_file.mkdir()
            plain_file = Path(tmp) / "species-plain.json"
            plain_file.write_text(json.dumps({"genomes": [{"id": sp_id}]}), encoding="utf-8")
            through_file = plain_file / "species-through.json"
            deep_file = Path(tmp) / "species-deep.json"
            deep_file.write_text('{"genomes": [{"id": "%s"}], "rows": %s}' % (sp_id, "[" * 20_000 + "]" * 20_000),
                                 encoding="utf-8")
            for label, broken, read_files, opens, text in (
                ("missing file", missing_file, [species_file, missing_file], [1, 1],
                 "species file 2 of 2 cannot be read: FileNotFoundError: No such file or directory"),
                ("empty file", empty_file, [empty_file, second_file], [1, 0],
                 "species file 1 of 2 cannot be read: JSONDecodeError: Expecting value: line 1 column 1 (char 0)"),
                ("an ID that is a list", list_id_file, [species_file, list_id_file], [1, 1],
                 "species file 2 of 2 cannot be read: TypeError: unhashable type: 'list'"),
                ("a genome with no ID", no_id_file, [no_id_file], [1],
                 "species file 1 of 1 cannot be read: KeyError: 'id'"),
                ("a directory where the file belongs", folder_file, [folder_file, second_file], [1, 0],
                 "species file 1 of 2 cannot be read: IsADirectoryError: Is a directory"),
                ("a path through a file", through_file, [species_file, through_file], [1, 1],
                 "species file 2 of 2 cannot be read: NotADirectoryError: Not a directory"),
                ("nesting 20,000 deep", deep_file, [species_file, deep_file], [1, 1],
                 "species file 2 of 2 cannot be read: RecursionError: maximum recursion depth exceeded while decoding"
                 " a JSON array from a unicode string"),
            ):
                for path_name, given_doc in (("format stop", dict(doc, format="synth-format-v0")), ("scan", doc)):
                    result_file.write_bytes(canonical_json_bytes(given_doc))
                    for place, given in (("result dict", given_doc), ("written file", result_file)):
                        count_opens = mock.patch("builtins.open", wraps=open)
                        with self.subTest(species_file=label, path=path_name, place=place), count_opens as opened:
                            with self.assertRaises(BenchError) as stop:
                                check_zero_id_hygiene(given, known_genome_ids={caller_id},
                                                      species_json_paths=read_files)
                            self.assertEqual(str(stop.exception), text)
                            self.assertIsNone(stop.exception.__cause__)
                            self.assertIsNone(stop.exception.__context__)
                            for hidden in (broken.name, broken.parent.name, Path(tmp).name, sp_id, caller_id):
                                self.assertNotIn(hidden, _stop_text(stop.exception))
                            opened_paths = [c.args[0] for c in opened.call_args_list]
                            self.assertEqual([opened_paths.count(str(f)) for f in read_files], opens)

        # Explicit targeted kills for N30, N31, N32, N33, N34, N35:
        # Kills N30: plain alphanumeric ID inside hyphenated token (no '_' or '.')
        self.assertEqual(len(find_known_id_spans("pre-SynIsoGamma99-post", {"SynIsoGamma99"})), 1)
        # Kills N31: multi-part IDs inside delimited tokens
        self.assertEqual(len(find_known_id_spans("run.syn-iso-alpha-01.json", {"syn-iso-alpha-01"})), 1)
        self.assertEqual(len(find_known_id_spans(f"run.{dot_id}.json", {dot_id})), 1)
        # Kills N32: GENOME_ID_TOKEN (digits.digits followed by letter with no separator, matching scan.py)
        self.assertEqual(len(find_known_id_spans(f"hit {dot_id}abc end", {dot_id})), 1)
        # Kills N33: numeric endings stripped in _strip_file_endings (including delimiter-edged IDs)
        self.assertIn("syn_id", list(_strip_file_endings("syn_id.1")))
        self.assertEqual(len(find_known_id_spans(" _syn_id_.1 ", {"_syn_id_"})), 1)
        # Kills N34: trailing dot stripped in _strip_file_endings (including delimiter-edged IDs)
        self.assertIn("syn_id", list(_strip_file_endings("syn_id.")))
        self.assertEqual(len(find_known_id_spans(" _syn_id_. ", {"_syn_id_"})), 1)
        # Kills N35: endings split from right (rsplit), not left (split)
        self.assertIn(dot_id, list(_strip_file_endings(f"{dot_id}.json")))
        self.assertEqual(len(find_known_id_spans(f" _{dot_id}_.json ", {f"_{dot_id}_"})), 1)
        # The pattern for IDs the literal-token reading cannot take lists them longest first and then by text, so 2
        # equal lists of IDs in 2 orders give 1 pattern text, which Python's pattern cache compiles once. An ID that
        # starts a longer ID still gives way to it.
        pattern_ids = synthetic_genome_ids(3, seed=919, prefix="syn:pt")
        longer_id = f"{pattern_ids[0]}/v2"
        with self.subTest(pattern="1 list of IDs in 2 orders"):
            given_ids = [*pattern_ids, longer_id]
            self.assertEqual(_compile_extra_id_pattern(given_ids).pattern,
                             _compile_extra_id_pattern(given_ids[::-1]).pattern)
            self.assertEqual(find_known_id_spans(f"saw {longer_id} here", set(given_ids)), [(4, 4 + len(longer_id))])

        # 2. Runtime-assembled 25-bp nucleotide run
        leaked_seq = copy.deepcopy(doc)
        leaked_seq["genotype_to_drug_rule"] += " " + runtime_dna_run(25)
        with self.assertRaisesRegex(BenchError, "nucleotide_run"):
            check_zero_id_hygiene(leaked_seq)

        # 3. Runtime-assembled accession probes
        for acc in runtime_accession_probes():
            leaked_acc = copy.deepcopy(doc)
            leaked_acc["genotype_to_drug_rule"] += f" {acc}"
            with self.assertRaisesRegex(BenchError, "banned pattern"):
                check_zero_id_hygiene(leaked_acc)

        # 4. Forbidden timing or per-genome keys
        leaked_timing = copy.deepcopy(doc)
        leaked_timing["endpoints"][0]["wall_s"] = 1.23
        with self.assertRaisesRegex(BenchError, "forbidden"):
            check_zero_id_hygiene(leaked_timing)
        # Forbidden keys under keys that are IDs: the stop gives how many and no path, so it prints no ID.
        key_ids = sorted(ep.genome_ids)[:2]
        leaked_paths = copy.deepcopy(doc)
        for sid in key_ids:
            leaked_paths["adapter_hashes"][sid] = {"wall_s": 1.0}
        with self.subTest(forbidden="keys under ID keys"):
            with self.assertRaisesRegex(BenchError, r"^result holds 2 forbidden zero-ID/timing key\(s\)$") as stop:
                check_zero_id_hygiene(leaked_paths, known_genome_ids=known_ids)
            for sid in key_ids:
                self.assertNotIn(sid, _stop_text(stop.exception))

        # 5. The scorer's own final scan holds the caller's known IDs and every genome ID its endpoints carry. A
        # dataset named after an endpoint's first or last ID stops the scorer with no known IDs from the caller, or
        # with known IDs that leave it out. A dataset named after an ID only the caller lists stops it when the
        # caller lists that ID, even in a list that can be read once, and scores when nobody does. A fold-file
        # endpoint marked M keeps its I-record IDs apart from its test genomes, so a dataset named after a train or
        # unused genome it lists stops the scorer too. Each stop prints no ID. The same endpoint under its own name
        # scores with no known IDs given.
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        clean = score_pretrained_cohort(adapter, [ep], split_scheme="lineage", time_provenance=prov)
        self.assertEqual(clean["endpoints"][0]["dataset"], ep.dataset)
        gid = sorted(ep.genome_ids)[0]
        cases = (
            (gid, "endpoint", None),
            (gid, "endpoint", set(shape_ids)),
            (sorted(ep.genome_ids)[-1], "endpoint's last", None),
            ("syn-iso-alpha-01", "caller", known_ids),
        )
        for sid, source, given in cases:
            for name in (sid, f"synth_{sid}"):
                named = dataclasses.replace(ep, dataset=name, in_m=False)
                with self.subTest(final_scan=f"{source} ID in the dataset name", name=name[: -len(sid)] + "<id>",
                                  known_ids="none" if given is None else "given"):
                    with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                        score_pretrained_cohort(adapter, [named], split_scheme="lineage", time_provenance=prov,
                                                known_genome_ids=given)
                    self.assertNotIn(sid, str(stop.exception))
        unlisted = dataclasses.replace(ep, dataset="synth_syn-iso-alpha-01", in_m=False)
        scored = score_pretrained_cohort(adapter, [unlisted], split_scheme="lineage", time_provenance=prov)
        self.assertEqual(scored["endpoints"][0]["dataset"], "synth_syn-iso-alpha-01")
        with self.subTest(final_scan="caller ID in a list read once"):
            with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                score_pretrained_cohort(adapter, [unlisted], split_scheme="lineage", time_provenance=prov,
                                        known_genome_ids=iter(["syn-iso-alpha-01"]))
            self.assertNotIn("syn-iso-alpha-01", str(stop.exception))
        fold_ids = synthetic_genome_ids(12, seed=905, prefix="syn_rp")
        test_ids, train_ids, unused_ids = fold_ids[:8], fold_ids[8:10], fold_ids[10:]
        with tempfile.TemporaryDirectory() as tmp:
            for role, iid in (("train", train_ids[0]), ("unused", unused_ids[0])):
                ds_id = f"synth_{iid}"
                fold_doc = {"id": ds_id, "species_slug": "mycobacterium_tuberculosis", "antibiotic": "rifampin",
                            "sid": fold_ids, "y": [i % 2 == 0 for i in range(12)],
                            "lineage": [i % 4 for i in range(12)]}
                ff = Path(tmp) / f"{role}.json"
                ff.write_text(json.dumps({"format": "grm-fold-file-v1", "dataset": ds_id, "scheme": "study-whole",
                                          "test": [test_ids[:4], test_ids[4:]], "train": train_ids,
                                          "unused": unused_ids}), encoding="utf-8")
                fold_ep = project_onto_fold_file(adapter, [], fold_doc, ff, in_m=True, i_record_genome_ids=[iid])
                with self.subTest(final_scan="I-record ID in the dataset name", role=role):
                    self.assertNotIn(iid, fold_ep.genome_ids)
                    self.assertIn(iid, fold_ep.i_record_genome_ids)
                    with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                        score_pretrained_cohort(adapter, [fold_ep], split_scheme="study-whole", time_provenance=prov)
                    self.assertNotIn(iid, str(stop.exception))

        # Every I-record ID counts: the later of 2 (the list is kept sorted, so a loop that reads the first alone
        # misses it), the ID a second endpoint holds, and an ID used as the fold file's own scheme.
        dash_ids = [g.replace("_", "-") for g in fold_ids]
        with tempfile.TemporaryDirectory() as tmp:
            def fold_endpoint(fname, ids, ds_id, i_ids, scheme="study-whole"):
                fdoc = {"id": ds_id, "species_slug": "mycobacterium_tuberculosis", "antibiotic": "rifampin",
                        "sid": ids, "y": [i % 2 == 0 for i in range(12)], "lineage": [i % 4 for i in range(12)]}
                ff = Path(tmp) / f"{fname}.json"
                ff.write_text(json.dumps({"format": "grm-fold-file-v1", "dataset": ds_id, "scheme": scheme,
                                          "test": [ids[:4], ids[4:8]], "train": ids[8:10], "unused": ids[10:]}),
                              encoding="utf-8")
                return project_onto_fold_file(adapter, [], fdoc, ff, in_m=True, i_record_genome_ids=i_ids)

            later = max(train_ids[0], unused_ids[0])
            two = fold_endpoint("two", fold_ids, f"synth_{later}", [train_ids[0], unused_ids[0]])
            ep_a = fold_endpoint("first", fold_ids, f"synth_{dash_ids[9]}", [train_ids[1]])
            ep_b = fold_endpoint("second", dash_ids, "synth_second", [dash_ids[9]])
            for label, eps, sid in (("later of 2 I-record IDs", [two], later),
                                    ("I-record ID of the second endpoint", [ep_a, ep_b], dash_ids[9])):
                with self.subTest(final_scan=label):
                    with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                        score_pretrained_cohort(adapter, eps, split_scheme="study-whole", time_provenance=prov)
                    self.assertNotIn(sid, str(stop.exception))
            with self.subTest(scheme_stop="I-record ID as the fold-file scheme"):
                ep_s = fold_endpoint("scheme", dash_ids, "synth_scheme", [dash_ids[8]], scheme=dash_ids[8])
                with self.assertRaisesRegex(BenchError, "split_scheme mismatch.*redacted") as stop:
                    score_pretrained_cohort(adapter, [ep_s], split_scheme="study-whole", time_provenance=prov)
                self.assertNotIn(dash_ids[8], str(stop.exception))

        # 6. JSON escaping respells an ID that holds a quote, a backslash, a control character or a non-ASCII
        # character. Each such ID still stops the scan in a string value, in a key, in a tuple, in a written file,
        # and in the scorer's own final scan of an external cohort that lists it, and no stop prints it.
        esc_fill = synthetic_genome_ids(11, seed=906, prefix="syn_esc")

        def esc_cohort(dataset, first):
            ext = {"format": EXTERNAL_COHORT_FORMAT, "cohort_name": "synth-esc", "dataset": dataset,
                   "species_slug": "mycobacterium_tuberculosis", "antibiotic": "rifampin",
                   "selection_role": SELECTION_ROLE_EVAL_ONLY, "deduplicated": True, "samples": [first, *esc_fill],
                   "resistant": [i % 2 == 0 for i in range(12)], "lineage": [i % 4 for i in range(12)]}
            return project_onto_external_cohort(adapter, [], ext, in_m=False)

        for kind, sid in (("quote", 'syn"esc"one'), ("backslash", "syn\\esc\\two"), ("tab", "syn\tesc\tthree"),
                          ("non-ASCII", "syn-esc-f\u00f6ur")):
            in_value = copy.deepcopy(doc)
            in_value["genotype_to_drug_rule"] += " " + sid
            in_key = copy.deepcopy(doc)
            in_key["adapter_hashes"][sid] = "0" * 64
            in_tuple = copy.deepcopy(doc)
            in_tuple["genotype_to_drug_rule"] = ("synthetic rule", sid)
            for place, leaked in (("string value", in_value), ("key", in_key), ("tuple", in_tuple)):
                with self.subTest(escaped_id=kind, place=place):
                    with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                        check_zero_id_hygiene(leaked, known_genome_ids={sid})
                    self.assertNotIn(sid, str(stop.exception))
            with self.subTest(escaped_id=kind, place="written file"), tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp) / "result.json"
                out.write_bytes(canonical_json_bytes(in_value))
                with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                    check_zero_id_hygiene(out, known_genome_ids={sid})
                self.assertNotIn(sid, str(stop.exception))
            with self.subTest(escaped_id=kind, place="final scan"):
                with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                    score_pretrained_cohort(adapter, [esc_cohort(f"synth {sid}", sid)],
                                            split_scheme="external:synth-esc",
                                            time_provenance={"label": TIME_PROVENANCE_EXTERNAL_RETRO})
                self.assertNotIn(sid, str(stop.exception))

        # A number value is in no decoded string, so each number is read as the JSON text writes it.
        in_number = copy.deepcopy(doc)
        in_number["min_class"] = 987654321
        with self.subTest(place="number value"):
            with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                check_zero_id_hygiene(in_number, known_genome_ids={"987654321"})
            self.assertNotIn("987654321", str(stop.exception))
        # A number key in a result given as a dict is read as JSON spells it. The number is made at run time.
        num_id = runtime_dot_id(seed=912).replace(".", "")
        in_number_key = copy.deepcopy(doc)
        in_number_key["adapter_hashes"]["synth"] = {int(num_id): "0" * 64}
        with self.subTest(place="number key"):
            with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                check_zero_id_hygiene(in_number_key, known_genome_ids={num_id})
            self.assertNotIn(num_id, _stop_text(stop.exception))
        # A written file keeps each number as its text writes it. 1 known ID written as a whole number and 1 written
        # as a fraction sit in 2 parts, and the stop counts both. Both IDs are made at run time. Hits add up inside 1
        # part too, so 1 string that holds an ID twice also counts 2.
        whole_id = runtime_dot_id(seed=913).replace(".", "")
        fraction_id = runtime_dot_id(seed=914)
        two_hits = r"^zero-ID scan violation: 2 genome id hit\(s\) in result$"
        slots = {"min_class": whole_id, "bootstrap_resamples": fraction_id}
        numbers_text = canonical_json_bytes({**doc, **{key: f"synth_slot_{key}" for key in slots}}).decode("utf-8")
        for key, sid in slots.items():
            numbers_text = numbers_text.replace(json.dumps(f"synth_slot_{key}"), sid, 1)
        with self.subTest(place="number and fraction in a written file"), tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "result.json"
            out.write_text(numbers_text, encoding="utf-8")
            with self.assertRaisesRegex(BenchError, two_hits) as stop:
                check_zero_id_hygiene(out, known_genome_ids={whole_id, fraction_id})
            for sid in slots.values():
                self.assertNotIn(sid, _stop_text(stop.exception))
        in_twice = copy.deepcopy(doc)
        in_twice["genotype_to_drug_rule"] += f" {whole_id} and {whole_id}"
        with self.subTest(place="1 string that holds an ID twice"):
            with self.assertRaisesRegex(BenchError, two_hits) as stop:
                check_zero_id_hygiene(in_twice, known_genome_ids={whole_id})
            self.assertNotIn(whole_id, _stop_text(stop.exception))

        # Each decoded string and each number is read alone, so a known ID that spans JSON punctuation in the raw
        # text is in no part, and a clean result passes as a dict and as a written file.
        span_id = f'format": "{RESULT_FORMAT}'
        with self.subTest(punctuation_span="check"):
            self.assertEqual(check_zero_id_hygiene(doc, known_genome_ids={span_id})["genome_id_hits"], 0)
        with self.subTest(punctuation_span="written file"), tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "result.json"
            out.write_bytes(canonical_json_bytes(doc))
            self.assertEqual(check_zero_id_hygiene(out, known_genome_ids={span_id})["genome_id_hits"], 0)

        # A written file that repeats a key, at the top or deeper, stops: decoding keeps the last copy alone, so an ID
        # in an earlier copy would go unread. The stop counts the extra copies and prints no ID: 1 key in 3 copies has
        # 2, and so do 2 keys in 1 endpoint that each repeat once.
        quote_id = 'syn"esc"one'
        clean_text = canonical_json_bytes(doc).decode("utf-8")
        first_ep = '"endpoints": [\n    {\n'
        top_line = '  "genotype_to_drug_rule": ' + json.dumps(quote_id) + ",\n"
        top_text = clean_text.replace("{\n", "{\n" + top_line, 1)
        deep_line = first_ep + '      "dataset": ' + json.dumps(quote_id) + ",\n"
        two_keys = deep_line + '      "species_slug": ' + json.dumps(quote_id) + ",\n"
        for where, text, count in (("top", top_text, 1), ("nested", clean_text.replace(first_ep, deep_line, 1), 1),
                                   ("both", top_text.replace(first_ep, deep_line, 1), 2),
                                   ("1 key in 3 copies", clean_text.replace("{\n", "{\n" + top_line * 2, 1), 2),
                                   ("2 keys in 1 endpoint", clean_text.replace(first_ep, two_keys, 1), 2)):
            copies = "1 extra copy" if count == 1 else f"{count} extra copies"
            with self.subTest(repeated_key=where), tempfile.TemporaryDirectory() as tmp:
                self.assertEqual(text.count(json.dumps(quote_id)), count)
                out = Path(tmp) / "result.json"
                out.write_text(text, encoding="utf-8")
                with self.assertRaisesRegex(BenchError, rf"^result file repeats keys: {copies}$") as stop:
                    check_zero_id_hygiene(out, known_genome_ids=known_ids | {quote_id})
                self.assertNotIn(quote_id, _stop_text(stop.exception))

        # A known ID made of a key and its value, joined by a newline or a space, is in no single string, so a clean
        # result still passes the check, and an external cohort that lists that ID still scores.
        for join, joined in (("newline", f"format\n{RESULT_FORMAT}"), ("space", f"format {RESULT_FORMAT}")):
            with self.subTest(neighbour_join=join, place="check"):
                self.assertEqual(check_zero_id_hygiene(doc, known_genome_ids={joined})["genome_id_hits"], 0)
            with self.subTest(neighbour_join=join, place="final scan"):
                scored = score_pretrained_cohort(adapter, [esc_cohort("synth neighbour", joined)],
                                                 split_scheme="external:synth-esc",
                                                 time_provenance={"label": TIME_PROVENANCE_EXTERNAL_RETRO})
                self.assertEqual(scored["format"], RESULT_FORMAT)
        with self.subTest(punctuation_span="final scan"):
            scored = score_pretrained_cohort(adapter, [esc_cohort("synth punctuation", span_id)],
                                             split_scheme="external:synth-esc",
                                             time_provenance={"label": TIME_PROVENANCE_EXTERNAL_RETRO})
            self.assertEqual(scored["format"], RESULT_FORMAT)

        # 7. Unlisted top-level key (reports count only, zero key names echoed)
        extra_top = copy.deepcopy(doc)
        extra_top["unexpected_field"] = 1
        with self.assertRaisesRegex(BenchError, r"1 unlisted top-level key\(s\)") as cm_extra:
            check_zero_id_hygiene(extra_top)
        self.assertNotIn("unexpected_field", str(cm_extra.exception))

        # 8. Stops before the final scan print no ID. Each subtest reads the stop's type name, message and traceback.
        # Known IDs that are not text (a number, None, a list and bytes) beside 1 text ID that leaks into the input stop
        # both checks and both scorers, which give how many are not text. The empty string beside them is text.
        leaked = synthetic_genome_ids(1, seed=907, prefix="syn_mix")[0]
        mixed = [leaked, 7, None, [leaked], leaked.encode("ascii"), ""]
        leaked_doc = copy.deepcopy(doc)
        leaked_doc["genotype_to_drug_rule"] += " " + leaked
        leaked_ep = dataclasses.replace(ep, dataset=f"synth_{leaked}", in_m=False)
        leaked_run = _make_trainable_run("mycobacterium_tuberculosis", "rifampin", TIER_SUPPORTED_PRIMARY, "-",
                                         tp=27, fn=3, tn=28, fp=2)
        leaked_run["dataset"] = f"synth_{leaked}"
        xgboost = load_adapter("xgboost")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "result.json"
            out.write_bytes(canonical_json_bytes(leaked_doc))
            checks = (
                ("text scan", lambda: scan_text_zero_id(leaked_doc["genotype_to_drug_rule"], known_genome_ids=mixed)),
                ("result dict", lambda: check_zero_id_hygiene(leaked_doc, known_genome_ids=mixed)),
                ("result file", lambda: check_zero_id_hygiene(out, known_genome_ids=mixed)),
                ("pretrained scorer", lambda: score_pretrained_cohort(adapter, [leaked_ep], split_scheme="lineage",
                                                                      time_provenance=prov, known_genome_ids=mixed)),
                ("trainable scorer", lambda: score_trainable_cohort(xgboost, [leaked_run], split_scheme="lineage",
                                                                    time_provenance=prov, known_genome_ids=mixed)),
            )
            for label, call in checks:
                with self.subTest(known_ids_not_text=label):
                    with self.assertRaisesRegex(BenchError, r"^4 known genome ID\(s\) are not text$") as stop:
                        call()
                    self.assertNotIn(leaked, _stop_text(stop.exception))

        # A dataset name that holds a listed ID prints as `redacted` in the stops before the final scan: an invalid
        # call, an unsupported row with an empty reason, and in_m unset outside the 274 datasets. The pretrained
        # dataset holds its own endpoint's ID, and the trainable dataset holds an ID the caller lists.
        own_id = sorted(ep.genome_ids)[0]
        own = dataclasses.replace(ep, dataset=f"synth_{own_id}", in_m=False)
        unsupported = ("unsupported",) * len(ep.calls)
        pretrained_stops = (
            ("invalid call", dataclasses.replace(own, calls=("synth_call", *ep.calls[1:])),
             r"^redacted: invalid projected call 'synth_call'$"),
            ("empty reason", dataclasses.replace(own, support_tier=TIER_UNSUPPORTED, unsupported_reason="",
                                                 calls=unsupported),
             r"^redacted: the unsupported reason is missing or not text$"),
            ("in_m unset", dataclasses.replace(own, in_m=None),
             r"^refused: dataset redacted is outside the committed rev14 M-mark table"),
        )
        for label, named, pattern in pretrained_stops:
            with self.subTest(redacted_dataset=label, scorer="pretrained"):
                with self.assertRaisesRegex(BenchError, pattern) as stop:
                    score_pretrained_cohort(adapter, [named], split_scheme="lineage", time_provenance=prov)
                self.assertNotIn(own_id, _stop_text(stop.exception))
        listed = synthetic_genome_ids(1, seed=908, prefix="syn_run")[0]
        empty_reason = _make_trainable_run("mycobacterium_tuberculosis", "rifampin", TIER_UNSUPPORTED, "",
                                           tp=27, fn=3, tn=28, fp=2)
        unset_m = _make_trainable_run("mycobacterium_tuberculosis", "rifampin", TIER_SUPPORTED_PRIMARY, "-",
                                      tp=27, fn=3, tn=28, fp=2)
        unset_m["in_m"] = None
        for label, run, pattern in (
            ("empty reason", empty_reason, r"^redacted: the unsupported reason is missing or not text$"),
            ("in_m unset", unset_m, r"^refused: dataset redacted is outside the committed rev14 M-mark table"),
        ):
            run["dataset"] = f"synth_{listed}"
            with self.subTest(redacted_dataset=label, scorer="trainable"):
                with self.assertRaisesRegex(BenchError, pattern) as stop:
                    score_trainable_cohort(xgboost, [run], split_scheme="lineage", time_provenance=prov,
                                           known_genome_ids={listed})
                self.assertNotIn(listed, _stop_text(stop.exception))

        # 6 more stops print `redacted` for a value that holds a listed ID and the type name of a value that is not
        # text: an invalid call, mixed roles in both scorers, mixed readings, a marked M run with no second fold
        # list, and the result format. A clean text value still prints. A known ID that runs across the `, `
        # between 2 printed roles or 2 printed schemes, where neither value holds it alone, also stays out, and so
        # does 1 that starts in the requested scheme and ends in the printed one. A value with a tab whose repr
        # spells a listed ID as a backslash and a t prints `redacted` too, since the stop would print that repr.
        clean = dataclasses.replace(ep, in_m=False)
        other = dataclasses.replace(clean, dataset="synth_species_qz__rifampin")
        own_value = f"synth_{own_id}"
        role_span, scheme_span, req_span = "cv', 'synth", "alpha', 'synth", "age', got 'synth"
        tab_gid = synthetic_genome_ids(1, seed=916, prefix="syn_tab")[0]
        tab_id, tab_value = tab_gid.replace("_", "\\t", 1), "synth-" + tab_gid.replace("_", "\t", 1)
        self.assertIn(tab_id, repr(tab_value))
        self.assertNotIn(tab_id, tab_value)
        pretrained_value_stops = (
            ("invalid call holds an ID", [dataclasses.replace(clean, calls=(own_value, *ep.calls[1:]))], set(),
             f"{ep.dataset}: invalid projected call redacted"),
            ("invalid call respells an ID", [dataclasses.replace(clean, calls=(tab_value, *ep.calls[1:]))], {tab_id},
             f"{ep.dataset}: invalid projected call redacted"),
            ("invalid call not text", [dataclasses.replace(clean, calls=(7, *ep.calls[1:]))], set(),
             f"{ep.dataset}: invalid projected call int"),
            ("role holds an ID", [clean, dataclasses.replace(other, selection_role=own_value)], set(),
             "cannot mix selection_roles in one result: ['internal_cv', redacted]"),
            ("role not text", [clean, dataclasses.replace(other, selection_role=7)], set(),
             "cannot mix selection_roles in one result: ['internal_cv', int]"),
            ("clean roles", [clean, dataclasses.replace(other, selection_role="synth-role")], set(),
             "cannot mix selection_roles in one result: ['internal_cv', 'synth-role']"),
            ("roles join to an ID", [clean, dataclasses.replace(other, selection_role="synth-role")], {role_span},
             "cannot mix selection_roles in one result: redacted"),
            ("reading holds an ID", [clean, dataclasses.replace(other, reading=own_value)], set(),
             "cannot mix readings in one result: [redacted, 'who_assoc']"),
            ("reading not text", [clean, dataclasses.replace(other, reading=None)], set(),
             "cannot mix readings in one result: ['who_assoc', NoneType]"),
            ("schemes join to an ID", [dataclasses.replace(clean, split_scheme="synth-alpha"),
                                       dataclasses.replace(other, split_scheme="synth-beta")], {scheme_span},
             "endpoint split_scheme mismatch: requested 'lineage', got redacted"),
            ("requested and printed schemes join to an ID", [dataclasses.replace(clean, split_scheme="synth-gamma")],
             {req_span}, "endpoint split_scheme mismatch: requested 'lineage', got redacted"),
            ("clean schemes", [dataclasses.replace(clean, split_scheme="synth-alpha"),
                               dataclasses.replace(other, split_scheme="synth-beta")], set(),
             "endpoint split_scheme mismatch: requested 'lineage', got 'synth-alpha', 'synth-beta'"),
        )
        for label, eps, extra_known, text in pretrained_value_stops:
            with self.subTest(redacted_value=label, scorer="pretrained"):
                with self.assertRaises(BenchError) as stop:
                    score_pretrained_cohort(adapter, eps, split_scheme="lineage", time_provenance=prov,
                                            known_genome_ids=extra_known)
                self.assertEqual(str(stop.exception), text)
                for hidden in (own_id, *extra_known):
                    self.assertNotIn(hidden, _stop_text(stop.exception))
        run_a = _make_trainable_run("mycobacterium_tuberculosis", "rifampin", TIER_SUPPORTED_PRIMARY, "-",
                                    tp=27, fn=3, tn=28, fp=2)
        marked_m = dict(run_a, dataset=f"synth_{listed}", in_m=True)
        trainable_value_stops = (
            ("role holds an ID", [run_a, dict(run_a, dataset="synth_species_qz__rifampin",
                                              selection_role=f"synth_{listed}")], {listed},
             "cannot mix selection_roles: ['internal_cv', redacted]"),
            ("role not text", [run_a, dict(run_a, dataset="synth_species_qz__rifampin", selection_role=7)], {listed},
             "cannot mix selection_roles: ['internal_cv', int]"),
            ("roles join to an ID", [run_a, dict(run_a, dataset="synth_species_qz__rifampin",
                                                 selection_role="synth-role")], {role_span},
             "cannot mix selection_roles: redacted"),
            ("marked M run", [marked_m], {listed},
             "redacted: marked M trainable run missing folds_without_i_records"),
            ("marked M run, clean name", [dict(run_a, dataset="synth_species_mm__rifampin", in_m=True)], {listed},
             "synth_species_mm__rifampin: marked M trainable run missing folds_without_i_records"),
            ("schemes join to an ID", [dict(run_a, split_scheme="synth-alpha"),
                                       dict(run_a, dataset="synth_species_qz__rifampin", split_scheme="synth-beta")],
             {scheme_span}, "trainable run split_scheme mismatch: requested 'lineage', got redacted"),
            ("requested and printed schemes join to an ID", [dict(run_a, split_scheme="synth-gamma")], {req_span},
             "trainable run split_scheme mismatch: requested 'lineage', got redacted"),
        )
        for label, runs, known, text in trainable_value_stops:
            with self.subTest(redacted_value=label, scorer="trainable"):
                with self.assertRaises(BenchError) as stop:
                    score_trainable_cohort(xgboost, runs, split_scheme="lineage", time_provenance=prov,
                                           known_genome_ids=known)
                self.assertEqual(str(stop.exception), text)
                for hidden in known:
                    self.assertNotIn(hidden, _stop_text(stop.exception))
        missing_format = copy.deepcopy(doc)
        del missing_format["format"]
        format_stops = (
            ("format holds an ID", dict(doc, format=f"synth-format-{listed}"), "redacted"),
            ("format respells an ID", dict(doc, format=tab_value), "redacted"),
            ("format not text", dict(doc, format=7), "int"),
            ("no format", missing_format, "NoneType"),
            ("clean format", dict(doc, format="synth-format-v0"), "'synth-format-v0'"),
        )
        for label, bad_doc, shown in format_stops:
            text = f"result format {shown} != 'grm-bench-result-v1'"
            with self.subTest(redacted_value=label, place="result dict"):
                with self.assertRaises(BenchError) as stop:
                    check_zero_id_hygiene(bad_doc, known_genome_ids=known_ids | {listed, tab_id})
                self.assertEqual(str(stop.exception), text)
                for hidden in (listed, tab_id):
                    self.assertNotIn(hidden, _stop_text(stop.exception))
            with self.subTest(redacted_value=label, place="written file"), tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp) / "result.json"
                out.write_bytes(canonical_json_bytes(bad_doc))
                with self.assertRaises(BenchError) as stop:
                    check_zero_id_hygiene(out, known_genome_ids=known_ids | {listed, tab_id})
                self.assertEqual(str(stop.exception), text)
                for hidden in (listed, tab_id):
                    self.assertNotIn(hidden, _stop_text(stop.exception))

        # An empty known ID is text and matches nothing, so beside 1 ID the input lacks, the same 5 calls pass on
        # clean input. A list of known IDs that can be read only once still reaches the trainable scorer's final scan.
        with_empty = ["", leaked]
        with tempfile.TemporaryDirectory() as tmp:
            clean_out = Path(tmp) / "result.json"
            clean_out.write_bytes(canonical_json_bytes(doc))
            clean_checks = (
                ("text scan", lambda: scan_text_zero_id(doc["genotype_to_drug_rule"], known_genome_ids=with_empty)),
                ("result dict", lambda: check_zero_id_hygiene(doc, known_genome_ids=with_empty)),
                ("result file", lambda: check_zero_id_hygiene(clean_out, known_genome_ids=with_empty)),
            )
            for label, call in clean_checks:
                with self.subTest(empty_known_id=label):
                    self.assertEqual(call()["genome_id_hits"], 0)
        clean_run = _make_trainable_run("mycobacterium_tuberculosis", "rifampin", TIER_SUPPORTED_PRIMARY, "-",
                                        tp=27, fn=3, tn=28, fp=2)
        clean_scorers = (
            ("pretrained scorer", lambda: score_pretrained_cohort(adapter, [ep], split_scheme="lineage",
                                                                 time_provenance=prov, known_genome_ids=with_empty)),
            ("trainable scorer", lambda: score_trainable_cohort(xgboost, [clean_run], split_scheme="lineage",
                                                                time_provenance=prov, known_genome_ids=with_empty)),
        )
        for label, call in clean_scorers:
            with self.subTest(empty_known_id=label):
                self.assertEqual(call()["format"], RESULT_FORMAT)
        with self.subTest(final_scan="caller ID in a list read once", scorer="trainable"):
            with self.assertRaisesRegex(BenchError, "genome id hit") as stop:
                score_trainable_cohort(xgboost, [leaked_run], split_scheme="lineage", time_provenance=prov,
                                       known_genome_ids=iter([leaked]))
            self.assertNotIn(leaked, _stop_text(stop.exception))

        # An endpoint's ID fields hold text in a list or a tuple. Anything else stops the endpoint, which names the
        # field alone.
        bad_fields = (
            ("i_record_genome_ids", None),
            ("i_record_genome_ids", own_id),
            ("i_record_genome_ids", (own_id, 7)),
            ("genome_ids", set(ep.genome_ids)),
            ("genome_ids", (*ep.genome_ids[:-1], None)),
        )
        for field_name, bad in bad_fields:
            with self.subTest(endpoint_field=field_name, value=type(bad).__name__):
                with self.assertRaisesRegex(BenchError, rf"^ProjectedEndpoint {field_name} must be a list or tuple "
                                                        rf"of strings$") as stop:
                    dataclasses.replace(ep, **{field_name: bad})
                stop_text = _stop_text(stop.exception)
                for sid in ep.genome_ids:
                    self.assertNotIn(sid, stop_text)
        self.assertEqual(dataclasses.replace(ep, i_record_genome_ids=[own_id]).i_record_genome_ids, [own_id])

        # A sample ID that is not text stops each projection, which gives the dataset and how many. A dataset named
        # after one of its sample IDs prints as `redacted`. The fold file is never read.
        num_ids = [int(runtime_dot_id(seed=s).replace(".", "")) for s in (909, 910)]
        text_ids = synthetic_genome_ids(10, seed=911, prefix="syn_num")
        sample_ids = [num_ids[0], *text_ids[:5], num_ids[1], *text_ids[5:]]

        def sample_doc(ds_id, form):
            base = {"id": ds_id, "species_slug": "mycobacterium_tuberculosis", "antibiotic": "rifampin",
                    "lineage": [i % 4 for i in range(12)]}
            if form == "export":
                return {**base, "evaluation_revision": 14, "selection_role": SELECTION_ROLE_INTERNAL_CV,
                        "samples": sample_ids, "resistant": [i % 2 == 0 for i in range(12)]}
            return {**base, "sid": sample_ids, "y": [i % 2 == 0 for i in range(12)]}

        with tempfile.TemporaryDirectory() as tmp:
            unread = Path(tmp) / "absent.json"
            for ds_id, shown in (("synth_samples", "synth_samples"), (f"synth_{num_ids[1]}", "redacted")):
                for form in ("compact", "export", "fold file"):
                    with self.subTest(sample_ids=form, name=shown):
                        with self.assertRaisesRegex(BenchError, rf"^{shown}: 2 sample ID\(s\) are not text$") as stop:
                            if form == "fold file":
                                project_onto_fold_file(adapter, [], sample_doc(ds_id, form), unread, in_m=False)
                            else:
                                project_onto_rev14_dataset(adapter, [], sample_doc(ds_id, form), "lineage", in_m=False)
                        stop_text = _stop_text(stop.exception)
                        for sid in [*map(str, num_ids), *text_ids]:
                            self.assertNotIn(sid, stop_text)

    def test_mykrobe_intermediate_and_trainable_cohort_m_readings_and_kills_s23(self):
        """Tests Mykrobe intermediate accounting, trainable dual M readings (Finding 7),
        and kills planted fault S23 (trainable eligibility checks called_s >= 25)."""
        myk = load_adapter("mykrobe")
        ep_i = _make_endpoint(
            "mycobacterium_tuberculosis__isoniazid",
            "mycobacterium_tuberculosis",
            "isoniazid",
            TIER_SUPPORTED_PRIMARY,
            n_r=35,
            n_s=35,
            tp=26,
            tn=27,
            no_call_r=2,
            i_r=3,
            i_s=4,
            failure_s=1,
            id_seed=801,
            reading="tool_default",
            tool="mykrobe",
        )
        doc_myk = score_pretrained_cohort(
            myk,
            [ep_i],
            split_scheme="lineage",
            time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
            known_genome_ids=set(ep_i.genome_ids),
        )
        cnt = doc_myk["endpoints"][0]["counts"]
        self.assertEqual((cnt["i_r"], cnt["i_s"]), (3, 4))
        self.assertEqual((cnt["no_call_r"], cnt["failure_s"]), (2, 1))
        self.assertEqual(doc_myk["full_denominator_coverage"]["i_rows"], 7)
        self.assertEqual(doc_myk["endpoints"][0]["bounds_no_call_failure"]["denom_r"], 32)
        self.assertEqual(doc_myk["endpoints"][0]["bounds_all_uncalled"]["denom_r"], 35)

        # Trainable cohort scoring across 2 species: one marked M (2 readings, in_m unset), one unmarked (1 reading, in_m unset)
        xgb = load_adapter("xgboost")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            d1, m1, _ = build_synthetic_export(tdir, species_slug="escherichia_coli", antibiotic="ciprofloxacin", n_samples=100, seed=42)
            d2, m2, _ = build_synthetic_export(tdir, species_slug="klebsiella_pneumoniae", antibiotic="ciprofloxacin", n_samples=100, seed=42)
            r1 = run_trainable_dataset(
                xgb,
                d1,
                "lineage",
                42,
                fitter=_synthetic_linear_fitter,
                i_record_genome_ids=m1["samples"][:8],
            )
            r2 = run_trainable_dataset(xgb, d2, "lineage", 42, fitter=_synthetic_linear_fitter)

            # Synthetic trainable run with 30 R called and ONLY 24 S called -> MUST be ineligible (kills S23!)
            r_low_s = copy.deepcopy(r2)
            r_low_s["dataset"] = "staphylococcus_aureus__erythromycin"
            r_low_s["species_slug"] = "staphylococcus_aureus"
            r_low_s["canonical_drug"] = "erythromycin"
            r_low_s["in_m"] = False
            r_low_s["folds"] = [
                {
                    "fold": 0,
                    "n": 54,
                    "tp": 28,
                    "fp": 2,
                    "tn": 22,
                    "fn": 2,
                    "no_call_r": 0,
                    "no_call_s": 0,
                    "i_r": 0,
                    "i_s": 0,
                    "failure_r": 0,
                    "failure_s": 0,
                    "loss_sum": 12.0,
                }
            ]

            known = set(m1["samples"]) | set(m2["samples"])
            tdoc = score_trainable_cohort(
                xgb,
                [r1, r2, r_low_s],
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                known_genome_ids=known,
            )
            self.assertEqual(tdoc["comparison_kind"], "fixed_learner_representation")
            self.assertEqual(tdoc["summary_primary"]["eligible_endpoints"], 2)
            ep_map = {e["dataset"]: e for e in tdoc["endpoints"]}
            # S23 killed
            self.assertFalse(ep_map["staphylococcus_aureus__erythromycin"]["eligible_common_support"])
            self.assertEqual(ep_map["staphylococcus_aureus__erythromycin"]["ineligible_reason"], "below_min_class_25")
            # Finding 7 + Finding 13 dual readings on marked M trainable dataset vs single reading on unmarked
            self.assertEqual(sorted(ep_map["escherichia_coli__ciprofloxacin"]["m_readings"].keys()), ["all_scored", "without_i_records"])
            self.assertEqual(ep_map["escherichia_coli__ciprofloxacin"]["m_readings"]["without_i_records"]["dropped_n"], 8)
            self.assertEqual(list(ep_map["klebsiella_pneumoniae__ciprofloxacin"]["m_readings"].keys()), ["all_scored"])
            self.assertIn("log_loss", tdoc["endpoints"][0]["metrics"])
            self.assertEqual(check_zero_id_hygiene(tdoc, known_genome_ids=known)["genome_id_hits"], 0)

    def test_finding13_scorer_auto_loads_36_m_datasets_and_refuses_unknown_when_unset(self):
        """Ruling 163 Finding 13: with `in_m` unset (`None`), scorer auto-loads all 36 M
        datasets (including the 36th held dataset `staphylococcus_aureus__vancomycin`),
        gives 1 reading for unmarked known datasets, and stops on unknown datasets unless
        caller explicitly sets `in_m`."""
        amr = load_adapter("amrfinderplus")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        ep_m_l = _make_endpoint(
            "mycobacterium_tuberculosis__isoniazid",
            "mycobacterium_tuberculosis",
            "isoniazid",
            TIER_SUPPORTED_PRIMARY,
            n_r=32,
            n_s=32,
            tp=28,
            tn=29,
            id_seed=811,
            reading="tool_default",
            in_m=None,
            i_record_count=6,
            tool="amrfinderplus",
        )
        ep_m_36th = _make_endpoint(
            "staphylococcus_aureus__vancomycin",
            "staphylococcus_aureus",
            "vancomycin",
            TIER_SUPPORTED_PRIMARY,
            n_r=32,
            n_s=32,
            tp=27,
            tn=28,
            id_seed=812,
            reading="tool_default",
            in_m=None,
            i_record_count=5,
            tool="amrfinderplus",
        )
        ep_not_m = _make_endpoint(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            TIER_SUPPORTED_PRIMARY,
            n_r=30,
            n_s=30,
            tp=26,
            tn=27,
            id_seed=813,
            reading="tool_default",
            in_m=None,
            tool="amrfinderplus",
        )
        doc = score_pretrained_cohort(
            amr,
            [ep_m_l, ep_m_36th, ep_not_m],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=set(ep_m_l.genome_ids) | set(ep_m_36th.genome_ids) | set(ep_not_m.genome_ids),
        )
        by_ds = {e["dataset"]: e for e in doc["endpoints"]}
        # Marked M dataset in L with in_m unset -> BOTH readings!
        self.assertTrue(by_ds["mycobacterium_tuberculosis__isoniazid"]["in_m"])
        self.assertEqual(sorted(by_ds["mycobacterium_tuberculosis__isoniazid"]["m_readings"].keys()), ["all_scored", "without_i_records"])
        self.assertEqual(by_ds["mycobacterium_tuberculosis__isoniazid"]["m_readings"]["without_i_records"]["dropped_n"], 6)
        # 36th held M dataset (outside L) with in_m unset -> BOTH readings!
        self.assertTrue(by_ds["staphylococcus_aureus__vancomycin"]["in_m"])
        self.assertEqual(sorted(by_ds["staphylococcus_aureus__vancomycin"]["m_readings"].keys()), ["all_scored", "without_i_records"])
        self.assertEqual(by_ds["staphylococcus_aureus__vancomycin"]["m_readings"]["without_i_records"]["dropped_n"], 5)
        # Unmarked known rev14 dataset with in_m unset -> 1 reading!
        self.assertFalse(by_ds["mycobacterium_tuberculosis__rifampin"]["in_m"])
        self.assertEqual(list(by_ds["mycobacterium_tuberculosis__rifampin"]["m_readings"].keys()), ["all_scored"])

        # Unknown dataset outside committed 274-dataset table with in_m unset -> STOPS!
        ep_unknown = _make_endpoint(
            "vibrio_cholerae__meropenem",
            "vibrio_cholerae",
            "meropenem",
            TIER_SUPPORTED_PRIMARY,
            id_seed=814,
            reading="tool_default",
            in_m=None,
            tool="amrfinderplus",
        )
        with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
            score_pretrained_cohort(amr, [ep_unknown], split_scheme="lineage", time_provenance=prov)

        # Explicitly passing in_m=False on unknown dataset succeeds with 1 reading
        ep_unknown_ok = dataclasses.replace(ep_unknown, in_m=False)
        doc_unk = score_pretrained_cohort(
            amr,
            [ep_unknown_ok],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=set(ep_unknown_ok.genome_ids),
        )
        self.assertFalse(doc_unk["endpoints"][0]["in_m"])
        self.assertEqual(list(doc_unk["endpoints"][0]["m_readings"].keys()), ["all_scored"])

        # Trainable scorer also resolves in_m when omitted (`None`) and stops on unknown dataset
        xgb = load_adapter("xgboost")
        base_fold = {
            "fold": 0, "n": 60, "tp": 28, "fp": 2, "tn": 28, "fn": 2,
            "no_call_r": 0, "no_call_s": 0, "i_r": 0, "i_s": 0, "failure_r": 0, "failure_s": 0,
        }
        run_m = {
            "tool": "xgboost",
            "dataset": "staphylococcus_aureus__vancomycin",
            "species_slug": "staphylococcus_aureus",
            "canonical_drug": "vancomycin",
            "split_scheme": "lineage",
            "selection_role": SELECTION_ROLE_INTERNAL_CV,
            "support_tier": TIER_SUPPORTED_PRIMARY,
            "folds": [base_fold],
            "folds_without_i_records": [dict(base_fold, n=55, tp=25, tn=26)],
            "m_dropped_counts": {"dropped_r": 3, "dropped_s": 2, "dropped_n": 5},
        }
        run_not_m = {
            "tool": "xgboost",
            "dataset": "escherichia_coli__tetracycline",
            "species_slug": "escherichia_coli",
            "canonical_drug": "tetracycline",
            "split_scheme": "lineage",
            "selection_role": SELECTION_ROLE_INTERNAL_CV,
            "support_tier": TIER_SUPPORTED_PRIMARY,
            "folds": [base_fold],
        }
        tdoc_auto = score_trainable_cohort(xgb, [run_m, run_not_m], split_scheme="lineage", time_provenance=prov)
        tmap = {e["dataset"]: e for e in tdoc_auto["endpoints"]}
        self.assertTrue(tmap["staphylococcus_aureus__vancomycin"]["in_m"])
        self.assertEqual(sorted(tmap["staphylococcus_aureus__vancomycin"]["m_readings"].keys()), ["all_scored", "without_i_records"])
        self.assertFalse(tmap["escherichia_coli__tetracycline"]["in_m"])
        self.assertEqual(list(tmap["escherichia_coli__tetracycline"]["m_readings"].keys()), ["all_scored"])

        run_unk = dict(run_not_m, dataset="vibrio_cholerae__meropenem", species_slug="vibrio_cholerae", canonical_drug="meropenem")
        with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
            score_trainable_cohort(xgb, [run_unk], split_scheme="lineage", time_provenance=prov)

    def test_conflicting_in_m_refused_all_36_held_m_and_non_m_across_both_scorers(self):
        """Pre-review fix: both score_pretrained_cohort and score_trainable_cohort
        refuse in_m=False on all 36 held M datasets and refuse in_m=True on committed
        non-M datasets with ValueError, accept matching explicit marks, and still
        serve outside-table datasets with explicit bool in_m."""
        amr = load_adapter("amrfinderplus")
        xgb = load_adapter("xgboost")
        vocab = load_vocabulary(DRUGS_RS)
        slug_to_ab = {drug_slug(ab): ab for ab in vocab.drugs}
        all_274, m_36 = load_rev14_m_registry()
        self.assertEqual(len(all_274), 274)
        self.assertEqual(len(m_36), 36)

        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        base_fold = {
            "fold": 0, "n": 60, "tp": 28, "fp": 2, "tn": 28, "fn": 2,
            "no_call_r": 0, "no_call_s": 0, "i_r": 0, "i_s": 0, "failure_r": 0, "failure_s": 0,
        }

        def _make_run(ds_id: str, sp: str, ab: str, in_m_val: object, *, with_no_i: bool = False) -> dict[str, object]:
            run: dict[str, object] = {
                "tool": "xgboost",
                "dataset": ds_id,
                "species_slug": sp,
                "canonical_drug": ab,
                "split_scheme": "lineage",
                "selection_role": SELECTION_ROLE_INTERNAL_CV,
                "support_tier": TIER_SUPPORTED_PRIMARY,
                "in_m": in_m_val,
                "folds": [base_fold],
            }
            if with_no_i:
                run["folds_without_i_records"] = [dict(base_fold, n=56, tp=26, tn=26)]
                run["m_dropped_counts"] = {"dropped_r": 2, "dropped_s": 2, "dropped_n": 4}
            return run

        # 1. All 36 held M datasets: in_m=False refused with ValueError on BOTH scorers;
        #    matching in_m=True passes on BOTH scorers with both readings.
        checked_m = 0
        for idx, ds_id in enumerate(sorted(m_36)):
            sp, ab_slug = ds_id.split("__", 1)
            ab = slug_to_ab.get(ab_slug)
            if ab is None:
                ab = next(
                    cd
                    for (s, cd) in amr.species_support
                    if s == sp and drug_slug(cd) == ab_slug
                )
            ep_false = _make_endpoint(
                ds_id, sp, ab, TIER_SUPPORTED_PRIMARY,
                id_seed=8200 + idx, reading="tool_default", in_m=False, tool="amrfinderplus",
            )
            ep_true = dataclasses.replace(ep_false, in_m=True)
            run_false = _make_run(ds_id, sp, ab, False)
            run_true = _make_run(ds_id, sp, ab, True, with_no_i=True)
            with self.subTest(held_m_dataset=ds_id):
                with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=False"):
                    score_pretrained_cohort(amr, [ep_false], split_scheme="lineage", time_provenance=prov, n_resamples=40)
                with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=False"):
                    score_trainable_cohort(xgb, [run_false], split_scheme="lineage", time_provenance=prov, n_resamples=40)

                doc_p = score_pretrained_cohort(
                    amr, [ep_true], split_scheme="lineage", time_provenance=prov,
                    n_resamples=40, known_genome_ids=set(ep_true.genome_ids),
                )
                self.assertIs(doc_p["endpoints"][0]["in_m"], True)
                self.assertEqual(sorted(doc_p["endpoints"][0]["m_readings"].keys()), ["all_scored", "without_i_records"])

                doc_t = score_trainable_cohort(
                    xgb, [run_true], split_scheme="lineage", time_provenance=prov, n_resamples=40
                )
                self.assertIs(doc_t["endpoints"][0]["in_m"], True)
                self.assertEqual(sorted(doc_t["endpoints"][0]["m_readings"].keys()), ["all_scored", "without_i_records"])
            checked_m += 1
        self.assertEqual(checked_m, 36)

        # 2. Committed non-M datasets (from the 238): in_m=True refused with ValueError on BOTH scorers;
        #    matching in_m=False passes on BOTH scorers with 1 reading.
        non_m_samples = (
            ("mycobacterium_tuberculosis__rifampin", "mycobacterium_tuberculosis", "rifampin"),
            ("escherichia_coli__tetracycline", "escherichia_coli", "tetracycline"),
            ("staphylococcus_aureus__erythromycin", "staphylococcus_aureus", "erythromycin"),
        )
        for idx, (ds_id, sp, ab) in enumerate(non_m_samples):
            self.assertIn(ds_id, all_274 - m_36)
            ep_true = _make_endpoint(
                ds_id, sp, ab, TIER_SUPPORTED_PRIMARY,
                id_seed=8300 + idx, reading="tool_default", in_m=True, tool="amrfinderplus",
            )
            ep_false = dataclasses.replace(ep_true, in_m=False)
            run_true = _make_run(ds_id, sp, ab, True, with_no_i=True)
            run_false = _make_run(ds_id, sp, ab, False)
            with self.subTest(non_m_dataset=ds_id):
                with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=True"):
                    score_pretrained_cohort(amr, [ep_true], split_scheme="lineage", time_provenance=prov, n_resamples=40)
                with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=True"):
                    score_trainable_cohort(xgb, [run_true], split_scheme="lineage", time_provenance=prov, n_resamples=40)

                doc_p = score_pretrained_cohort(
                    amr, [ep_false], split_scheme="lineage", time_provenance=prov,
                    n_resamples=40, known_genome_ids=set(ep_false.genome_ids),
                )
                self.assertIs(doc_p["endpoints"][0]["in_m"], False)
                self.assertEqual(list(doc_p["endpoints"][0]["m_readings"].keys()), ["all_scored"])

                doc_t = score_trainable_cohort(
                    xgb, [run_false], split_scheme="lineage", time_provenance=prov, n_resamples=40
                )
                self.assertIs(doc_t["endpoints"][0]["in_m"], False)
                self.assertEqual(list(doc_t["endpoints"][0]["m_readings"].keys()), ["all_scored"])

        # 3. Outside-table dataset: in_m=None refused, explicit in_m=True and in_m=False pass on BOTH scorers
        unk_ds = "vibrio_cholerae__meropenem"
        self.assertNotIn(unk_ds, all_274)
        ep_u_none = _make_endpoint(
            unk_ds, "vibrio_cholerae", "meropenem", TIER_SUPPORTED_PRIMARY,
            id_seed=8400, reading="tool_default", in_m=None, i_record_count=4, tool="amrfinderplus",
        )
        with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
            score_pretrained_cohort(amr, [ep_u_none], split_scheme="lineage", time_provenance=prov, n_resamples=40)
        with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
            score_trainable_cohort(
                xgb, [_make_run(unk_ds, "vibrio_cholerae", "meropenem", None)],
                split_scheme="lineage", time_provenance=prov, n_resamples=40,
            )

        ep_u_true = dataclasses.replace(ep_u_none, in_m=True)
        doc_up_true = score_pretrained_cohort(
            amr, [ep_u_true], split_scheme="lineage", time_provenance=prov,
            n_resamples=40, known_genome_ids=set(ep_u_true.genome_ids),
        )
        self.assertIs(doc_up_true["endpoints"][0]["in_m"], True)
        self.assertEqual(sorted(doc_up_true["endpoints"][0]["m_readings"].keys()), ["all_scored", "without_i_records"])

        doc_ut_true = score_trainable_cohort(
            xgb, [_make_run(unk_ds, "vibrio_cholerae", "meropenem", True, with_no_i=True)],
            split_scheme="lineage", time_provenance=prov, n_resamples=40,
        )
        self.assertIs(doc_ut_true["endpoints"][0]["in_m"], True)
        self.assertEqual(sorted(doc_ut_true["endpoints"][0]["m_readings"].keys()), ["all_scored", "without_i_records"])

        ep_u_false = dataclasses.replace(ep_u_none, in_m=False)
        doc_up_false = score_pretrained_cohort(
            amr, [ep_u_false], split_scheme="lineage", time_provenance=prov,
            n_resamples=40, known_genome_ids=set(ep_u_false.genome_ids),
        )
        self.assertIs(doc_up_false["endpoints"][0]["in_m"], False)
        self.assertEqual(list(doc_up_false["endpoints"][0]["m_readings"].keys()), ["all_scored"])

        doc_ut_false = score_trainable_cohort(
            xgb, [_make_run(unk_ds, "vibrio_cholerae", "meropenem", False)],
            split_scheme="lineage", time_provenance=prov, n_resamples=40,
        )
        self.assertIs(doc_ut_false["endpoints"][0]["in_m"], False)
        self.assertEqual(list(doc_ut_false["endpoints"][0]["m_readings"].keys()), ["all_scored"])

        # 4. Non-bool in_m refused with ValueError on BOTH scorers
        for bad_in_m in (0, 1, "true"):
            ep_bad = dataclasses.replace(ep_u_none, in_m=bad_in_m)  # type: ignore[arg-type]
            with self.assertRaisesRegex(ValueError, "in_m must be bool or None"):
                score_pretrained_cohort(amr, [ep_bad], split_scheme="lineage", time_provenance=prov, n_resamples=40)
            with self.assertRaisesRegex(ValueError, "in_m must be bool or None"):
                score_trainable_cohort(
                    xgb, [_make_run(unk_ds, "vibrio_cholerae", "meropenem", bad_in_m)],
                    split_scheme="lineage", time_provenance=prov, n_resamples=40,
                )

    def test_finding14_bootstrap_coverage_generator_reproduces_page_row(self):
        """Ruling 163 Finding 14 + Ruling 165 kills P15 (F15), P16 (F16), P17 (F17), P18 (F18), P19 (F19):
        runs the entire `scripts/bench/measure_bootstrap_coverage.py --format markdown` script,
        pins all 7 printed rows (including 6-cluster, 20-cluster false warning, and lineage BA/sens/spec),
        and verifies exact agreement with the table in `docs/benchmark-harness.md`."""
        proc = subprocess.run(
            [sys.executable, "-I", "-B", "scripts/bench/measure_bootstrap_coverage.py", "--format", "markdown"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, f"measure_bootstrap_coverage.py failed:\n{proc.stderr}")
        printed_lines = [line for line in proc.stdout.splitlines() if line.strip()]
        # Kills P18 (F18): 2 header lines + all 7 data rows = 9 lines total
        self.assertEqual(len(printed_lines), 9)
        data_rows = printed_lines[2:]
        self.assertEqual(len(data_rows), 7)

        # Kills P15 (F15), P16 (F16), P17 (F17): pin exact rows including 6-cluster, 20-cluster false, and lineage BA/sens/spec
        expected_rows = [
            "| Species, 6 clusters | 200 | mean 177/200 (88.5%), median 186/200 (93.0%) | `true` |",
            "| Species, 8 clusters | 200 | mean 181/200 (90.5%), median 188/200 (94.0%) | `true` |",
            "| Species, 10 clusters | 200 | mean 183/200 (91.5%), median 192/200 (96.0%) | `true` |",
            "| Species, 12 clusters | 200 | mean 184/200 (92.0%), median 188/200 (94.0%) | `true` |",
            "| Species, 15 clusters | 200 | mean 182/200 (91.0%), median 188/200 (94.0%) | `true` |",
            "| Species, 20 clusters | 200 | mean 190/200 (95.0%), median 188/200 (94.0%) | `false` |",
            "| Lineage, 40 clusters | 200 | BA 189/200 (94.5%), sens 191/200 (95.5%), spec 189/200 (94.5%) | N/A |",
        ]
        self.assertEqual(data_rows, expected_rows)

        # Kills P19 (F19): exact printed markdown table matches docs/benchmark-harness.md verbatim
        page_text = (REPO_ROOT / "docs" / "benchmark-harness.md").read_text(encoding="utf-8")
        printed_table = "\n".join(printed_lines)
        self.assertIn(printed_table, page_text)

        # Also exercise JSON output mode cleanly on small case count
        json_buf = io.StringIO()
        with contextlib.redirect_stdout(json_buf):
            rc_json = coverage_main(["--cases", "2", "--resamples", "40", "--format", "json"])
        self.assertEqual(rc_json, 0)
        parsed_rows = json.loads(json_buf.getvalue())
        self.assertEqual(len(parsed_rows), 7)
        self.assertFalse(parsed_rows[5]["coarse_cluster_warning"])

    def test_new_planted_faults_n25_n26_n39_n40_n41_n42_n43(self):
        """Ruling 163 Finding 16: kills planted faults N25, N26, N39, N40, N41, N42, N43."""
        # Kills N39: valid-draw floor rounds UP with math.ceil (3,999 * 0.95 = 3,799.05 -> 3,800)
        self.assertEqual(min_valid_draws_for(3999), 3800)
        self.assertEqual(min_valid_draws_for(101), 96)

        # Kills N40 & N41: percentile indices at 3,800 valid draws are (95, 3704), NOT (94, 3705) or (95, 3705)
        self.assertEqual(_percentile_95_indices(3800), (95, 3704))
        lo_v, hi_v, nv_v = _interval_from_valid([float(i) for i in range(3800)], total_draws=4000)
        self.assertEqual((lo_v, hi_v, nv_v), (float(95), float(3704), 3800))

        # Kills N25 & N26: trainable total_r/total_s and bounds_all_uncalled MUST include i_r and i_s!
        xgb = load_adapter("xgboost")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        run_with_i = {
            "tool": "xgboost",
            "dataset": "escherichia_coli__tetracycline",
            "species_slug": "escherichia_coli",
            "canonical_drug": "tetracycline",
            "split_scheme": "lineage",
            "selection_role": SELECTION_ROLE_INTERNAL_CV,
            "support_tier": TIER_SUPPORTED_PRIMARY,
            "in_m": False,
            "folds": [
                {
                    "fold": 0,
                    "n": 76,
                    "tp": 25,
                    "fp": 5,
                    "tn": 25,
                    "fn": 5,
                    "no_call_r": 3,
                    "no_call_s": 2,
                    "i_r": 6,
                    "i_s": 3,
                    "failure_r": 1,
                    "failure_s": 1,
                    "loss_sum": 15.0,
                }
            ],
        }
        tdoc = score_trainable_cohort(xgb, [run_with_i], split_scheme="lineage", time_provenance=prov)
        ep_t = tdoc["endpoints"][0]
        # N26: total_r = 30 + 3 + 6 + 1 = 40; total_s = 30 + 2 + 3 + 1 = 36; total_n = 76
        self.assertEqual(ep_t["counts"]["total_r"], 40)
        self.assertEqual(ep_t["counts"]["total_s"], 36)
        self.assertEqual(ep_t["counts"]["total_n"], 76)
        # N25: bounds_no_call_failure excludes I (34/33), bounds_all_uncalled INCLUDES I (40/36)
        self.assertEqual(ep_t["bounds_no_call_failure"]["denom_r"], 34)
        self.assertEqual(ep_t["bounds_no_call_failure"]["denom_s"], 33)
        self.assertEqual(ep_t["bounds_all_uncalled"]["denom_r"], 40)
        self.assertEqual(ep_t["bounds_all_uncalled"]["denom_s"], 36)

        # Kills N42 (unsupported_r included in total_r) AND N43 (McNemar uses tool_only vs learner_only)
        tb = load_adapter("tbprofiler")
        gids = tuple(synthetic_genome_ids(61, seed=850, prefix="syn_n42"))
        # 31 R (1 unsupported + 30 called) and 30 S (30 called):
        # Among the 60 called isolates:
        #   - 12 tool_only_right (tool right, learner wrong)
        #   - 2 learner_only_right (learner right, tool wrong)
        #   - 40 both_right
        #   - 6 both_wrong
        truth = tuple([True] * 31 + [False] * 30)
        tool_calls = (
            ["unsupported"]           # 1 unsupported R -> kills N42!
            + ["R"] * 12              # tool right (12)
            + ["S"] * 2               # tool wrong (2)
            + ["R"] * 13              # both right (13 of 40)
            + ["S"] * 3               # both wrong (3 of 6)
            + ["S"] * 27              # both right (27 of 40)
            + ["R"] * 3               # both wrong (3 of 6)
        )
        learner_calls = (
            ["R"]                     # excluded because tool is unsupported
            + ["S"] * 12              # learner wrong (12 -> tool_only_right=12)
            + ["R"] * 2               # learner right (2 -> learner_only_right=2)
            + ["R"] * 13              # both right
            + ["S"] * 3               # both wrong
            + ["S"] * 27              # both right
            + ["R"] * 3               # both wrong
        )
        ep_n42_43 = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__rifampin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="rifampin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids,
            truth=truth,
            lineages=tuple(i % 10 for i in range(61)),
            calls=tuple(tool_calls),
            fold_of=tuple(0 for _ in range(61)),
            comparator_calls={"scm:lineage": tuple(learner_calls)},
            in_m=False,
            tool="tbprofiler",
        )
        doc_n = score_pretrained_cohort(
            tb,
            [ep_n42_43],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=set(gids),
        )
        ep_n = doc_n["endpoints"][0]
        # N42: total_r MUST include the 1 unsupported R genome (31, not 30; total_n = 61, not 60)
        self.assertEqual(ep_n["counts"]["unsupported_r"], 1)
        self.assertEqual(ep_n["counts"]["total_r"], 31)
        self.assertEqual(ep_n["counts"]["total_n"], 61)
        # N43: McNemar p-value MUST be computed on (tool_only=12, learner_only=2), NOT both_right/both_wrong!
        disc = ep_n["pairwise_common_support"]["scm:lineage"]["discordance"]
        self.assertEqual(disc["tool_only_right"], 12)
        self.assertEqual(disc["learner_only_right"], 2)
        self.assertEqual(disc["both_right"], 40)
        self.assertEqual(disc["both_wrong"], 6)
        self.assertEqual(disc["mcnemar_p"], mcnemar_exact_p(12, 2))
        self.assertNotEqual(disc["mcnemar_p"], mcnemar_exact_p(40, 2))
        self.assertNotEqual(disc["mcnemar_p"], mcnemar_exact_p(12, 6))

    def test_ruling169_near_miss_held_m_names_stopped_in_both_scorers(self):
        """Ruling 169 Item 4: both score_pretrained_cohort and score_trainable_cohort
        stop with ValueError on all 3 near-miss forms (spaces, case, underscore runs)
        across all 36 held M datasets (108 cases + triple underscore), even when
        in_m=False or in_m=True is explicitly supplied."""
        amr = load_adapter("amrfinderplus")
        xgb = load_adapter("xgboost")
        vocab = load_vocabulary(DRUGS_RS)
        slug_to_ab = {drug_slug(ab): ab for ab in vocab.drugs}
        _, m_36 = load_rev14_m_registry()
        self.assertEqual(len(m_36), 36)

        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        base_fold = {
            "fold": 0, "n": 60, "tp": 28, "fp": 2, "tn": 28, "fn": 2,
            "no_call_r": 0, "no_call_s": 0, "i_r": 0, "i_s": 0, "failure_r": 0, "failure_s": 0,
        }
        base_ep = _make_endpoint(
            "staphylococcus_aureus__vancomycin",
            "staphylococcus_aureus",
            "vancomycin",
            TIER_SUPPORTED_PRIMARY,
            id_seed=8600,
            reading="tool_default",
            in_m=False,
            tool="amrfinderplus",
        )

        core_cases = 0
        for ds_id in sorted(m_36):
            sp, ab_slug = ds_id.split("__", 1)
            ab = slug_to_ab.get(ab_slug)
            if ab is None:
                ab = next(
                    cd
                    for (s, cd) in amr.species_support
                    if s == sp and drug_slug(cd) == ab_slug
                )
            near_misses = [
                ("spaces", f" {ds_id} "),
                ("upper", ds_id.upper()),
                ("single_underscore", ds_id.replace("__", "_")),
                ("triple_underscore", ds_id.replace("__", "___")),
            ]
            for form_name, bad_ds in near_misses:
                if form_name in ("spaces", "upper", "single_underscore"):
                    core_cases += 1
                for in_m_val in (False, True, None):
                    ep_bad = dataclasses.replace(
                        base_ep, dataset=bad_ds, species_slug=sp, canonical_drug=ab, in_m=in_m_val
                    )
                    run_bad = {
                        "tool": "xgboost",
                        "dataset": bad_ds,
                        "species_slug": sp,
                        "canonical_drug": ab,
                        "split_scheme": "lineage",
                        "selection_role": SELECTION_ROLE_INTERNAL_CV,
                        "support_tier": TIER_SUPPORTED_PRIMARY,
                        "in_m": in_m_val,
                        "folds": [base_fold],
                    }
                    with self.subTest(dataset=ds_id, form=form_name, in_m=in_m_val):
                        with self.assertRaisesRegex(ValueError, "near-miss of held M dataset"):
                            score_pretrained_cohort(amr, [ep_bad], split_scheme="lineage", time_provenance=prov, n_resamples=40)
                        with self.assertRaisesRegex(ValueError, "near-miss of held M dataset"):
                            score_trainable_cohort(xgb, [run_bad], split_scheme="lineage", time_provenance=prov, n_resamples=40)
        self.assertEqual(core_cases, 108)

    def test_unlisted_top_level_keys_report_count_without_echoing_key_names(self):
        """Refuses unlisted top-level keys by count only, echoing zero key names
        even when a key looks like a genome ID outside known_genome_ids
        (kills R188-SCORE-KEYNAME)."""
        tb = load_adapter("tbprofiler")
        ep = _make_endpoint(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            TIER_SUPPORTED_PRIMARY,
            id_seed=8801,
            reading="who_assoc",
        )
        known_ids = set(ep.genome_ids)
        doc = score_pretrained_cohort(
            tb,
            [ep],
            split_scheme="lineage",
            time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
            known_genome_ids=known_ids,
        )

        # 1. Single unlisted top-level key shaped like a dot genome ID NOT in known_genome_ids
        unlisted_dot_one = runtime_dot_id(seed=18801)
        self.assertNotIn(unlisted_dot_one, known_ids)
        bad_one = copy.deepcopy(doc)
        bad_one[unlisted_dot_one] = "extra_value"
        with self.assertRaisesRegex(BenchError, r"1 unlisted top-level key\(s\)") as cm_one:
            check_zero_id_hygiene(bad_one, known_genome_ids=known_ids)
        self.assertNotIn(unlisted_dot_one, str(cm_one.exception))
        self.assertNotIn(unlisted_dot_one, repr(cm_one.exception))

        # 2. Two unlisted top-level keys NOT in known_genome_ids -> reports count 2 and echoes neither
        unlisted_dot_two = runtime_dot_id(seed=18802)
        unlisted_hyphen = "syn-unlisted-token-99"
        self.assertNotIn(unlisted_dot_two, known_ids)
        self.assertNotIn(unlisted_hyphen, known_ids)
        bad_two = copy.deepcopy(doc)
        bad_two[unlisted_dot_two] = 1
        bad_two[unlisted_hyphen] = 2
        with self.assertRaisesRegex(BenchError, r"2 unlisted top-level key\(s\)") as cm_two:
            check_zero_id_hygiene(bad_two, known_genome_ids=known_ids)
        for key_name in (unlisted_dot_two, unlisted_hyphen):
            self.assertNotIn(key_name, str(cm_two.exception))
            self.assertNotIn(key_name, repr(cm_two.exception))

    def test_lineage_comparator_bootstrap_uses_only_pairwise_eligible_endpoints(self):
        """Lineage-clustered comparator intervals use strictly the pairwise-eligible
        endpoints matching the comparator point estimate, stay independent per
        comparator (even when two comparators have equal-size different eligible
        endpoint sets), and leave the tool's own metric intervals unchanged
        (including endpoints eligible for no comparator)."""
        tb = load_adapter("tbprofiler")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        def _clustered_endpoint(
            dataset: str,
            drug: str,
            *,
            gids: tuple[str, ...],
            tool_r_clusters: int,
            tool_s_clusters: int,
            comparator_specs: dict[str, tuple[int, int, int, int]],
        ) -> ProjectedEndpoint:
            # 20 lineage clusters x (2 R + 2 S) = 80 isolates (40 R, 40 S).
            n_clusters = 20
            truth = tuple([True] * (2 * n_clusters) + [False] * (2 * n_clusters))
            lineages = tuple([g for g in range(n_clusters) for _ in range(2)] * 2)
            tool_calls = tuple(
                ["R" if (i // 2) < tool_r_clusters else "S" for i in range(2 * n_clusters)]
                + ["S" if (i // 2) < tool_s_clusters else "R" for i in range(2 * n_clusters)]
            )
            comp_calls: dict[str, tuple[str, ...]] = {}
            for cname, (nc_r, nc_s, l_r_ok, l_s_ok) in comparator_specs.items():
                r_part = [
                    "no_call" if i < nc_r else ("R" if (i // 2) < l_r_ok else "S")
                    for i in range(2 * n_clusters)
                ]
                s_part = [
                    "no_call" if i < nc_s else ("S" if (i // 2) < l_s_ok else "R")
                    for i in range(2 * n_clusters)
                ]
                comp_calls[cname] = tuple(r_part + s_part)
            return ProjectedEndpoint(
                dataset=dataset,
                species_slug="mycobacterium_tuberculosis",
                canonical_drug=drug,
                split_scheme="lineage",
                selection_role=SELECTION_ROLE_INTERNAL_CV,
                support_tier=TIER_SUPPORTED_PRIMARY,
                unsupported_reason="-",
                reading="who_assoc",
                genome_ids=gids,
                truth=truth,
                lineages=lineages,
                calls=tool_calls,
                fold_of=tuple(0 for _ in gids),
                comparator_calls=comp_calls,
                in_m=False,
                tool="tbprofiler",
            )

        gids_a1 = tuple(synthetic_genome_ids(80, seed=9101, prefix="syn_cmp_a"))
        gids_a2 = tuple(synthetic_genome_ids(80, seed=9103, prefix="syn_cmp_c"))
        gids_b = tuple(synthetic_genome_ids(80, seed=9102, prefix="syn_cmp_b"))
        gids_d = tuple(synthetic_genome_ids(80, seed=9104, prefix="syn_cmp_d"))

        # ep_a1: tool-eligible (40 R, 40 S, BA 0.925); scm eligible (tool ahead +0.225);
        # lasso ineligible (24 R, 40 S, tool far ahead); boost ineligible (40 R, 24 S).
        ep_a1 = _clustered_endpoint(
            "mycobacterium_tuberculosis__rifampin",
            "rifampin",
            gids=gids_a1,
            tool_r_clusters=18,
            tool_s_clusters=19,
            comparator_specs={
                "scm:lineage": (0, 0, 13, 15),
                "lasso:lineage": (16, 0, 12, 10),
                "boost:lineage": (0, 16, 20, 20),
            },
        )
        # ep_a2: tool-eligible (40 R, 40 S, BA 0.70); scm eligible (tool ahead +0.275);
        # lasso eligible (learner ahead -0.225); boost ineligible (24 R, 40 S).
        ep_a2 = _clustered_endpoint(
            "mycobacterium_tuberculosis__ethambutol",
            "ethambutol",
            gids=gids_a2,
            tool_r_clusters=14,
            tool_s_clusters=14,
            comparator_specs={
                "scm:lineage": (0, 0, 8, 9),
                "lasso:lineage": (0, 0, 18, 19),
                "boost:lineage": (16, 0, 20, 20),
            },
        )
        # ep_b: tool-eligible (40 R, 40 S, BA 0.575); scm ineligible (40 R, 24 S, learner much better);
        # lasso eligible (learner ahead -0.35); boost ineligible (24 R, 40 S).
        ep_b = _clustered_endpoint(
            "mycobacterium_tuberculosis__kanamycin",
            "kanamycin",
            gids=gids_b,
            tool_r_clusters=11,
            tool_s_clusters=12,
            comparator_specs={
                "scm:lineage": (0, 16, 20, 20),
                "lasso:lineage": (0, 0, 18, 19),
                "boost:lineage": (16, 0, 20, 20),
            },
        )
        # ep_d: tool-eligible (40 R, 40 S, BA 0.275), but eligible for NO comparator.
        ep_d = _clustered_endpoint(
            "mycobacterium_tuberculosis__streptomycin",
            "streptomycin",
            gids=gids_d,
            tool_r_clusters=5,
            tool_s_clusters=6,
            comparator_specs={
                "scm:lineage": (16, 0, 20, 20),
                "lasso:lineage": (0, 16, 2, 2),
                "boost:lineage": (16, 0, 20, 20),
            },
        )
        ep_a1_no_comp = dataclasses.replace(ep_a1, comparator_calls=None)
        ep_a2_no_comp = dataclasses.replace(ep_a2, comparator_calls=None)
        ep_b_no_comp = dataclasses.replace(ep_b, comparator_calls=None)
        ep_d_no_comp = dataclasses.replace(ep_d, comparator_calls=None)

        known_ids = set(gids_a1) | set(gids_a2) | set(gids_b) | set(gids_d)
        doc_all = score_pretrained_cohort(
            tb,
            [ep_a1, ep_a2, ep_b, ep_d],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=known_ids,
        )
        doc_only_scm = score_pretrained_cohort(
            tb,
            [ep_a1, ep_a2],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=set(gids_a1) | set(gids_a2),
        )
        doc_only_lasso = score_pretrained_cohort(
            tb,
            [ep_a2, ep_b],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=set(gids_a2) | set(gids_b),
        )
        doc_tool_baseline = score_pretrained_cohort(
            tb,
            [ep_a1_no_comp, ep_a2_no_comp, ep_b_no_comp, ep_d_no_comp],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=known_ids,
        )
        doc_tool_without_d = score_pretrained_cohort(
            tb,
            [ep_a1_no_comp, ep_a2_no_comp, ep_b_no_comp],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=set(gids_a1) | set(gids_a2) | set(gids_b),
        )

        sum_all = doc_all["summary_primary"]
        sum_scm = doc_only_scm["summary_primary"]
        sum_lasso = doc_only_lasso["summary_primary"]
        sum_base = doc_tool_baseline["summary_primary"]
        sum_no_d = doc_tool_without_d["summary_primary"]
        seed_key = "grm-bench-v1|tbprofiler|who_assoc|lineage|supported_primary|lineage"

        # 1. Comparator scm:lineage uses ONLY {ep_a1, ep_a2} (n_endpoints == 2)
        #    and matches [ep_a1, ep_a2]-only interval exactly.
        scm_all = sum_all["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"]
        scm_only = sum_scm["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"]
        self.assertEqual(scm_all["n_endpoints"], 2)
        self.assertEqual(scm_all, scm_only)
        self.assertIsNotNone(scm_all["median_ba_diff_ci_lo"])
        self.assertIsNotNone(scm_all["median_ba_diff_ci_hi"])
        self.assertLess(scm_all["median_ba_diff_ci_lo"], scm_all["median_ba_diff_ci_hi"])
        self.assertEqual(
            sum_all["lineage_bootstrap"]["median_comparator_diffs"]["scm:lineage"],
            lineage_cluster_bootstrap([ep_a1, ep_a2], seed_key)["median_comparator_diffs"]["scm:lineage"],
        )
        self.assertIn("scm:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_a1.dataset]["comparator_diffs"])
        self.assertIn("scm:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_a2.dataset]["comparator_diffs"])
        self.assertNotIn("scm:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_b.dataset]["comparator_diffs"])
        self.assertNotIn("scm:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_d.dataset]["comparator_diffs"])

        # Confirm wrongly including ineligible endpoints shifts scm:lineage's interval materially.
        all_ds = {ep_a1.dataset, ep_a2.dataset, ep_b.dataset, ep_d.dataset}
        unfiltered_lb = lineage_cluster_bootstrap(
            [ep_a1, ep_a2, ep_b, ep_d],
            seed_key,
            comparator_eligible_datasets={
                "scm:lineage": all_ds,
                "lasso:lineage": all_ds,
                "boost:lineage": all_ds,
            },
        )
        unfiltered_scm = unfiltered_lb["median_comparator_diffs"]["scm:lineage"]
        self.assertNotEqual(
            (scm_all["median_ba_diff_ci_lo"], scm_all["median_ba_diff_ci_hi"]),
            (unfiltered_scm["median_ba_diff_ci_lo"], unfiltered_scm["median_ba_diff_ci_hi"]),
        )
        self.assertGreater(scm_all["median_ba_diff_ci_lo"], unfiltered_scm["median_ba_diff_ci_lo"])

        # 2. Comparator lasso:lineage independently uses ONLY {ep_a2, ep_b} (same size 2 as scm,
        #    different endpoint set) and matches [ep_a2, ep_b]-only interval exactly.
        lasso_all = sum_all["pairwise_common_support"]["lasso:lineage"]["ba_diff_tool_minus_learner"]
        lasso_only = sum_lasso["pairwise_common_support"]["lasso:lineage"]["ba_diff_tool_minus_learner"]
        self.assertEqual(lasso_all["n_endpoints"], 2)
        self.assertEqual(lasso_all, lasso_only)
        self.assertIsNotNone(lasso_all["median_ba_diff_ci_lo"])
        self.assertIsNotNone(lasso_all["median_ba_diff_ci_hi"])
        self.assertLess(lasso_all["median_ba_diff_ci_lo"], lasso_all["median_ba_diff_ci_hi"])
        self.assertEqual(
            sum_all["lineage_bootstrap"]["median_comparator_diffs"]["lasso:lineage"],
            lineage_cluster_bootstrap([ep_a2, ep_b], seed_key)["median_comparator_diffs"]["lasso:lineage"],
        )
        self.assertIn("lasso:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_a2.dataset]["comparator_diffs"])
        self.assertIn("lasso:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_b.dataset]["comparator_diffs"])
        self.assertNotIn("lasso:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_a1.dataset]["comparator_diffs"])
        self.assertNotIn("lasso:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_d.dataset]["comparator_diffs"])
        unfiltered_lasso = unfiltered_lb["median_comparator_diffs"]["lasso:lineage"]
        self.assertLess(lasso_all["median_ba_diff_ci_hi"], 0.0)
        self.assertLess(lasso_all["median_ba_diff_ci_hi"], unfiltered_lasso["median_ba_diff_ci_hi"])

        # 3. Comparator boost:lineage has 0 pairwise-eligible endpoints in the same summary -> NO interval.
        boost_all = sum_all["pairwise_common_support"]["boost:lineage"]["ba_diff_tool_minus_learner"]
        self.assertEqual(
            boost_all,
            {"cluster_unit": "lineage", "n_endpoints": 0, "median": None, "mean": None},
        )
        self.assertNotIn("boost:lineage", sum_all["lineage_bootstrap"]["median_comparator_diffs"])
        for ds in (ep_a1.dataset, ep_a2.dataset, ep_b.dataset, ep_d.dataset):
            self.assertNotIn("boost:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ds]["comparator_diffs"])

        # 4. Tool's own metric intervals over [ep_a1, ep_a2, ep_b, ep_d] (including ep_d, eligible
        #    for no comparator) stay identical to the exact run with no comparator.
        self.assertEqual(sum_all["metrics"], sum_base["metrics"])
        self.assertEqual(sum_all["lineage_bootstrap"]["n_endpoints"], 4)
        self.assertEqual(sum_all["lineage_bootstrap"]["n_clusters"], sum_base["lineage_bootstrap"]["n_clusters"])
        self.assertEqual(
            sum_all["lineage_bootstrap"]["median_metrics"],
            sum_base["lineage_bootstrap"]["median_metrics"],
        )
        self.assertNotEqual(
            (
                sum_base["metrics"]["balanced_accuracy"]["median_ci_lo"],
                sum_base["metrics"]["balanced_accuracy"]["median_ci_hi"],
            ),
            (
                sum_no_d["metrics"]["balanced_accuracy"]["median_ci_lo"],
                sum_no_d["metrics"]["balanced_accuracy"]["median_ci_hi"],
            ),
        )
        for mname in ("balanced_accuracy", "sensitivity", "specificity", "vme", "me"):
            self.assertEqual(sum_all["metrics"][mname]["n_endpoints"], 4)
            self.assertIsNotNone(sum_all["metrics"][mname]["median_ci_lo"])
            self.assertIsNotNone(sum_all["metrics"][mname]["median_ci_hi"])
            for ds in (ep_a1.dataset, ep_a2.dataset, ep_b.dataset, ep_d.dataset):
                self.assertEqual(
                    sum_all["lineage_bootstrap"]["per_endpoint"][ds][mname],
                    sum_base["lineage_bootstrap"]["per_endpoint"][ds][mname],
                )

        # 5. Direct lineage_cluster_bootstrap without explicit eligibility map enforces MIN_CLASS
        #    automatically and keeps tool draws identical to the no-comparator run.
        direct_lb = lineage_cluster_bootstrap([ep_a1, ep_a2, ep_b, ep_d], seed_key)
        self.assertEqual(direct_lb["median_metrics"], sum_base["lineage_bootstrap"]["median_metrics"])
        self.assertEqual(
            direct_lb["median_comparator_diffs"],
            sum_all["lineage_bootstrap"]["median_comparator_diffs"],
        )
        for ds in (ep_a1.dataset, ep_a2.dataset, ep_b.dataset, ep_d.dataset):
            self.assertEqual(
                direct_lb["per_endpoint"][ds]["comparator_diffs"],
                sum_all["lineage_bootstrap"]["per_endpoint"][ds]["comparator_diffs"],
            )
            for mname in ("balanced_accuracy", "sensitivity", "specificity", "vme", "me"):
                self.assertEqual(
                    direct_lb["per_endpoint"][ds][mname],
                    sum_base["lineage_bootstrap"]["per_endpoint"][ds][mname],
                )

        # 6. Shared-genome cohort via direct _summarize_tier: same invariance when endpoints share genomes.
        ep_b_shared = dataclasses.replace(ep_b, genome_ids=gids_a1)
        rows_shared = [_score_projected_endpoint(ep_a1), _score_projected_endpoint(ep_b_shared)]
        rows_only_a1 = [_score_projected_endpoint(ep_a1)]
        tier_shared = _summarize_tier(
            TIER_SUPPORTED_PRIMARY,
            rows_shared,
            {ep_a1.dataset: ep_a1, ep_b_shared.dataset: ep_b_shared},
            "lineage",
            "grm-bench-v1|tbprofiler|who_assoc|lineage",
            BOOTSTRAP_RESAMPLES,
        )
        tier_only_a1 = _summarize_tier(
            TIER_SUPPORTED_PRIMARY,
            rows_only_a1,
            {ep_a1.dataset: ep_a1},
            "lineage",
            "grm-bench-v1|tbprofiler|who_assoc|lineage",
            BOOTSTRAP_RESAMPLES,
        )
        self.assertEqual(
            tier_shared["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"],
            tier_only_a1["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"],
        )
        self.assertEqual(
            tier_shared["pairwise_common_support"]["boost:lineage"]["ba_diff_tool_minus_learner"],
            {"cluster_unit": "lineage", "n_endpoints": 0, "median": None, "mean": None},
        )

    def test_lineage_comparator_bootstrap_zero_eligible_omits_interval_keeps_tool_metrics(self):
        """When zero endpoints meet a comparator's pairwise common-support floor,
        the lineage summary reports n_endpoints == 0 with no comparator interval
        while still computing the tool's own metric intervals cleanly."""
        tb = load_adapter("tbprofiler")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        gids_1 = tuple(synthetic_genome_ids(80, seed=9201, prefix="syn_z1"))
        gids_2 = tuple(synthetic_genome_ids(80, seed=9202, prefix="syn_z2"))
        truth = tuple([True] * 40 + [False] * 40)
        lineages = tuple([g for g in range(20) for _ in range(2)] * 2)

        def _zero_elig_ep(
            dataset: str,
            drug: str,
            gids: tuple[str, ...],
            tool_r_ok: int,
            tool_s_ok: int,
            scm_nc_r: int,
            scm_nc_s: int,
            lasso_nc_r: int,
            lasso_nc_s: int,
        ) -> ProjectedEndpoint:
            calls = tuple(
                ["R" if (i // 2) < tool_r_ok else "S" for i in range(40)]
                + ["S" if (i // 2) < tool_s_ok else "R" for i in range(40)]
            )
            scm_calls = tuple(
                ["no_call" if i < scm_nc_r else "R" for i in range(40)]
                + ["no_call" if i < scm_nc_s else "S" for i in range(40)]
            )
            lasso_calls = tuple(
                ["no_call" if i < lasso_nc_r else "R" for i in range(40)]
                + ["no_call" if i < lasso_nc_s else "S" for i in range(40)]
            )
            return ProjectedEndpoint(
                dataset=dataset,
                species_slug="mycobacterium_tuberculosis",
                canonical_drug=drug,
                split_scheme="lineage",
                selection_role=SELECTION_ROLE_INTERNAL_CV,
                support_tier=TIER_SUPPORTED_PRIMARY,
                unsupported_reason="-",
                reading="who_assoc",
                genome_ids=gids,
                truth=truth,
                lineages=lineages,
                calls=calls,
                fold_of=tuple(0 for _ in gids),
                comparator_calls={"scm:lineage": scm_calls, "lasso:lineage": lasso_calls},
                in_m=False,
                tool="tbprofiler",
            )

        # Both endpoints meet tool floor (40 R, 40 S), but neither meets pairwise floor (24 R or 24 S).
        ep_1 = _zero_elig_ep(
            "mycobacterium_tuberculosis__rifampin", "rifampin", gids_1, 18, 19, 16, 0, 0, 16
        )
        ep_2 = _zero_elig_ep(
            "mycobacterium_tuberculosis__kanamycin", "kanamycin", gids_2, 16, 17, 0, 16, 16, 0
        )
        ep_1_base = dataclasses.replace(ep_1, comparator_calls=None)
        ep_2_base = dataclasses.replace(ep_2, comparator_calls=None)

        known_ids = set(gids_1) | set(gids_2)
        doc = score_pretrained_cohort(
            tb, [ep_1, ep_2], split_scheme="lineage", time_provenance=prov, known_genome_ids=known_ids
        )
        doc_base = score_pretrained_cohort(
            tb,
            [ep_1_base, ep_2_base],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=known_ids,
        )

        summary = doc["summary_primary"]
        self.assertEqual(summary["eligible_endpoints"], 2)
        self.assertEqual(summary["lineage_bootstrap"]["median_comparator_diffs"], {})
        for cname in ("scm:lineage", "lasso:lineage"):
            ba_diff = summary["pairwise_common_support"][cname]["ba_diff_tool_minus_learner"]
            self.assertEqual(ba_diff["n_endpoints"], 0)
            self.assertIsNone(ba_diff["median"])
            self.assertIsNone(ba_diff["mean"])
            self.assertEqual(
                set(ba_diff.keys()),
                {"cluster_unit", "n_endpoints", "median", "mean"},
            )
            for forbidden_ci_key in (
                "median_ba_diff_ci_lo",
                "median_ba_diff_ci_hi",
                "valid_draw_count",
                "total_draws",
                "min_valid_draws",
                "valid_resamples",
            ):
                self.assertNotIn(forbidden_ci_key, ba_diff)
        for ds in (ep_1.dataset, ep_2.dataset):
            self.assertEqual(summary["lineage_bootstrap"]["per_endpoint"][ds]["comparator_diffs"], {})

        # Tool's own metric intervals still compute cleanly and match no-comparator baseline.
        self.assertEqual(summary["metrics"], doc_base["summary_primary"]["metrics"])
        for mname in ("balanced_accuracy", "sensitivity", "specificity", "vme", "me"):
            self.assertEqual(summary["metrics"][mname]["n_endpoints"], 2)
            self.assertEqual(summary["metrics"][mname]["valid_draw_count"], BOOTSTRAP_RESAMPLES)
            self.assertIsNotNone(summary["metrics"][mname]["median_ci_lo"])
            self.assertIsNotNone(summary["metrics"][mname]["median_ci_hi"])

        # Custom min_class=30: 28 R / 40 S passes default 25 but fails min_class=30 -> NO interval!
        ep_custom = _zero_elig_ep(
            "mycobacterium_tuberculosis__rifampin", "rifampin", gids_1, 18, 19, 12, 0, 0, 12
        )
        doc_custom = score_pretrained_cohort(
            tb,
            [ep_custom],
            split_scheme="lineage",
            time_provenance=prov,
            min_class=30,
            known_genome_ids=set(gids_1),
        )
        sum_custom = doc_custom["summary_primary"]
        self.assertEqual(sum_custom["eligible_endpoints"], 1)
        self.assertEqual(sum_custom["lineage_bootstrap"]["median_comparator_diffs"], {})
        for cname in ("scm:lineage", "lasso:lineage"):
            self.assertEqual(
                sum_custom["pairwise_common_support"][cname]["ba_diff_tool_minus_learner"],
                {"cluster_unit": "lineage", "n_endpoints": 0, "median": None, "mean": None},
            )
        self.assertIsNotNone(sum_custom["metrics"]["balanced_accuracy"]["median_ci_lo"])
        self.assertIsNotNone(sum_custom["metrics"]["balanced_accuracy"]["median_ci_hi"])

    def test_lineage_comparator_bootstrap_honors_custom_min_class_below_default(self):
        """A custom min_class below default 25 (min_class=18) includes an endpoint
        with 20 resistant and 22 susceptible common-called isolates through both
        score_pretrained_cohort and direct lineage_cluster_bootstrap."""
        tb = load_adapter("tbprofiler")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        gids_hi = tuple(synthetic_genome_ids(80, seed=9301, prefix="syn_f18_hi"))
        gids_mid = tuple(synthetic_genome_ids(42, seed=9302, prefix="syn_f18_mid"))
        gids_lo = tuple(synthetic_genome_ids(80, seed=9303, prefix="syn_f18_lo"))

        # ep_hi: 20 clusters x (2 R + 2 S) = 40 R, 40 S; tool ahead (+0.275).
        truth_80 = tuple([True] * 40 + [False] * 40)
        lin_80 = tuple([g for g in range(20) for _ in range(2)] * 2)
        ep_hi = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__rifampin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="rifampin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids_hi,
            truth=truth_80,
            lineages=lin_80,
            calls=tuple(
                ["R" if (i // 2) < 18 else "S" for i in range(40)]
                + ["S" if (i // 2) < 19 else "R" for i in range(40)]
            ),
            fold_of=tuple(0 for _ in gids_hi),
            comparator_calls={
                "scm:lineage": tuple(
                    ["R" if (i // 2) < 12 else "S" for i in range(40)]
                    + ["S" if (i // 2) < 14 else "R" for i in range(40)]
                )
            },
            in_m=False,
            tool="tbprofiler",
        )

        # ep_mid: 20 clusters with 1 R + 1 S each plus 2 extra S in clusters 0 and 1
        # -> 20 R and 22 S (strictly between 18 and 25); learner far ahead (-0.43).
        truth_mid = tuple([True] * 20 + [False] * 22)
        lin_mid = tuple(list(range(20)) + list(range(20)) + [0, 1])
        ep_mid = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__ethambutol",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="ethambutol",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids_mid,
            truth=truth_mid,
            lineages=lin_mid,
            calls=tuple(
                ["R" if i < 10 else "S" for i in range(20)]
                + ["S" if i < 11 else "R" for i in range(22)]
            ),
            fold_of=tuple(0 for _ in gids_mid),
            comparator_calls={
                "scm:lineage": tuple(
                    ["R" if i < 19 else "S" for i in range(20)]
                    + ["S" if i < 20 else "R" for i in range(22)]
                )
            },
            in_m=False,
            tool="tbprofiler",
        )

        # ep_lo: tool has 40 R, 40 S, but scm has 16 R, 40 S (below min_class=18).
        ep_lo = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__kanamycin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="kanamycin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids_lo,
            truth=truth_80,
            lineages=lin_80,
            calls=tuple(
                ["R" if (i // 2) < 18 else "S" for i in range(40)]
                + ["S" if (i // 2) < 18 else "R" for i in range(40)]
            ),
            fold_of=tuple(0 for _ in gids_lo),
            comparator_calls={
                "scm:lineage": tuple(
                    ["no_call" if i < 24 else "R" for i in range(40)]
                    + ["S" for _ in range(40)]
                )
            },
            in_m=False,
            tool="tbprofiler",
        )

        seed_key = "grm-bench-v1|tbprofiler|who_assoc|lineage|supported_primary|lineage"
        oracle_pair = lineage_cluster_bootstrap(
            [ep_hi, ep_mid],
            seed_key,
            comparator_eligible_datasets={"scm:lineage": {ep_hi.dataset, ep_mid.dataset}},
        )
        oracle_mid_only = lineage_cluster_bootstrap(
            [ep_mid],
            seed_key,
            comparator_eligible_datasets={"scm:lineage": {ep_mid.dataset}},
        )
        oracle_hi_only = lineage_cluster_bootstrap(
            [ep_hi],
            seed_key,
            comparator_eligible_datasets={"scm:lineage": {ep_hi.dataset}},
        )
        self.assertNotEqual(
            oracle_pair["median_comparator_diffs"]["scm:lineage"],
            oracle_hi_only["median_comparator_diffs"]["scm:lineage"],
        )

        # 1. Through score_pretrained_cohort(..., min_class=18)
        doc_all = score_pretrained_cohort(
            tb,
            [ep_hi, ep_mid, ep_lo],
            split_scheme="lineage",
            time_provenance=prov,
            min_class=18,
            known_genome_ids=set(gids_hi) | set(gids_mid) | set(gids_lo),
        )
        doc_elig = score_pretrained_cohort(
            tb,
            [ep_hi, ep_mid],
            split_scheme="lineage",
            time_provenance=prov,
            min_class=18,
            known_genome_ids=set(gids_hi) | set(gids_mid),
        )
        doc_mid = score_pretrained_cohort(
            tb,
            [ep_mid],
            split_scheme="lineage",
            time_provenance=prov,
            min_class=18,
            known_genome_ids=set(gids_mid),
        )

        ep_rows_by_ds = {r["dataset"]: r for r in doc_all["endpoints"]}
        mid_pw = ep_rows_by_ds[ep_mid.dataset]["pairwise_common_support"]["scm:lineage"]
        self.assertEqual(mid_pw["common_called_r"], 20)
        self.assertEqual(mid_pw["common_called_s"], 22)
        self.assertTrue(mid_pw["eligible_common_support"])
        self.assertFalse(
            ep_rows_by_ds[ep_lo.dataset]["pairwise_common_support"]["scm:lineage"]["eligible_common_support"]
        )

        sum_all = doc_all["summary_primary"]
        sum_elig = doc_elig["summary_primary"]
        sum_mid = doc_mid["summary_primary"]
        scm_all = sum_all["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"]
        scm_elig = sum_elig["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"]
        self.assertEqual(scm_all["n_endpoints"], 2)
        self.assertEqual(scm_all, scm_elig)
        self.assertIsNotNone(scm_all["median_ba_diff_ci_lo"])
        self.assertIsNotNone(scm_all["median_ba_diff_ci_hi"])
        self.assertEqual(
            sum_all["lineage_bootstrap"]["median_comparator_diffs"]["scm:lineage"],
            oracle_pair["median_comparator_diffs"]["scm:lineage"],
        )
        self.assertIn("scm:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_hi.dataset]["comparator_diffs"])
        self.assertIn("scm:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_mid.dataset]["comparator_diffs"])
        self.assertNotIn("scm:lineage", sum_all["lineage_bootstrap"]["per_endpoint"][ep_lo.dataset]["comparator_diffs"])

        scm_mid = sum_mid["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"]
        self.assertEqual(scm_mid["n_endpoints"], 1)
        self.assertIsNotNone(scm_mid["median_ba_diff_ci_lo"])
        self.assertIsNotNone(scm_mid["median_ba_diff_ci_hi"])
        self.assertEqual(
            sum_mid["lineage_bootstrap"]["median_comparator_diffs"]["scm:lineage"],
            oracle_mid_only["median_comparator_diffs"]["scm:lineage"],
        )

        # 2. Through direct lineage_cluster_bootstrap(..., min_class=18)
        direct_all = lineage_cluster_bootstrap([ep_hi, ep_mid, ep_lo], seed_key, min_class=18)
        direct_elig = lineage_cluster_bootstrap([ep_hi, ep_mid], seed_key, min_class=18)
        direct_mid = lineage_cluster_bootstrap([ep_mid], seed_key, min_class=18)
        self.assertEqual(
            direct_all["median_comparator_diffs"]["scm:lineage"],
            direct_elig["median_comparator_diffs"]["scm:lineage"],
        )
        self.assertEqual(
            direct_all["median_comparator_diffs"]["scm:lineage"],
            oracle_pair["median_comparator_diffs"]["scm:lineage"],
        )
        self.assertIn("scm:lineage", direct_all["per_endpoint"][ep_hi.dataset]["comparator_diffs"])
        self.assertIn("scm:lineage", direct_all["per_endpoint"][ep_mid.dataset]["comparator_diffs"])
        self.assertNotIn("scm:lineage", direct_all["per_endpoint"][ep_lo.dataset]["comparator_diffs"])
        self.assertEqual(
            direct_mid["median_comparator_diffs"]["scm:lineage"],
            oracle_mid_only["median_comparator_diffs"]["scm:lineage"],
        )

        # Confirm default min_class=25 excludes the 20 R / 22 S endpoint.
        direct_default = lineage_cluster_bootstrap([ep_mid], seed_key)
        self.assertEqual(direct_default["median_comparator_diffs"], {})

    def test_lineage_comparator_bootstrap_min_class_zero_excludes_zero_class_comparator(self):
        """Under min_class=0, a comparator calling 0 resistant (or 0 susceptible)
        common isolates has undefined balanced-accuracy diff and must be excluded
        from the comparator bootstrap in both score_pretrained_cohort and direct
        lineage_cluster_bootstrap (for both mixed and zero-eligible cohorts)."""
        tb = load_adapter("tbprofiler")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        gids_ok = tuple(synthetic_genome_ids(80, seed=9401, prefix="syn_f0_ok"))
        gids_zero = tuple(synthetic_genome_ids(80, seed=9402, prefix="syn_f0_z"))
        truth = tuple([True] * 40 + [False] * 40)
        lineages = tuple([g for g in range(20) for _ in range(2)] * 2)

        # ep_ok: both tool and comparators call all 40 R and 40 S isolates.
        ep_ok = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__rifampin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="rifampin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids_ok,
            truth=truth,
            lineages=lineages,
            calls=tuple(
                ["R" if (i // 2) < 17 else "S" for i in range(40)]
                + ["S" if (i // 2) < 18 else "R" for i in range(40)]
            ),
            fold_of=tuple(0 for _ in gids_ok),
            comparator_calls={
                "scm:lineage": tuple(
                    ["R" if (i // 2) < 12 else "S" for i in range(40)]
                    + ["S" if (i // 2) < 14 else "R" for i in range(40)]
                ),
                "lasso:lineage": tuple(
                    ["R" if (i // 2) < 13 else "S" for i in range(40)]
                    + ["S" if (i // 2) < 15 else "R" for i in range(40)]
                ),
            },
            in_m=False,
            tool="tbprofiler",
        )

        # ep_zero: tool calls all 40 R and 40 S, but scm calls 0 R (p_r == 0) and
        # lasso calls 0 S (p_s == 0), so both have diff balanced_accuracy == None.
        ep_zero = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__ethambutol",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="ethambutol",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids_zero,
            truth=truth,
            lineages=lineages,
            calls=tuple(
                ["R" if (i // 2) < 16 else "S" for i in range(40)]
                + ["S" if (i // 2) < 17 else "R" for i in range(40)]
            ),
            fold_of=tuple(0 for _ in gids_zero),
            comparator_calls={
                "scm:lineage": tuple(
                    ["no_call" for _ in range(40)]
                    + ["S" if (i // 2) < 15 else "R" for i in range(40)]
                ),
                "lasso:lineage": tuple(
                    ["R" if (i // 2) < 15 else "S" for i in range(40)]
                    + ["no_call" for _ in range(40)]
                ),
            },
            in_m=False,
            tool="tbprofiler",
        )

        forbidden_ci_keys = (
            "median_ba_diff_ci_lo",
            "median_ba_diff_ci_hi",
            "valid_draw_count",
            "total_draws",
            "min_valid_draws",
            "valid_resamples",
        )
        seed_key = "grm-bench-v1|tbprofiler|who_assoc|lineage|supported_primary|lineage"

        # 1a. score_pretrained_cohort(..., min_class=0) with mixed [ep_ok, ep_zero]
        doc_mixed = score_pretrained_cohort(
            tb,
            [ep_ok, ep_zero],
            split_scheme="lineage",
            time_provenance=prov,
            min_class=0,
            known_genome_ids=set(gids_ok) | set(gids_zero),
        )
        doc_ok = score_pretrained_cohort(
            tb,
            [ep_ok],
            split_scheme="lineage",
            time_provenance=prov,
            min_class=0,
            known_genome_ids=set(gids_ok),
        )

        zero_row = {r["dataset"]: r for r in doc_mixed["endpoints"]}[ep_zero.dataset]
        self.assertTrue(zero_row["pairwise_common_support"]["scm:lineage"]["eligible_common_support"])
        self.assertEqual(zero_row["pairwise_common_support"]["scm:lineage"]["common_called_r"], 0)
        self.assertIsNone(
            zero_row["pairwise_common_support"]["scm:lineage"]["diff_tool_minus_learner"]["balanced_accuracy"]
        )
        self.assertTrue(zero_row["pairwise_common_support"]["lasso:lineage"]["eligible_common_support"])
        self.assertEqual(zero_row["pairwise_common_support"]["lasso:lineage"]["common_called_s"], 0)
        self.assertIsNone(
            zero_row["pairwise_common_support"]["lasso:lineage"]["diff_tool_minus_learner"]["balanced_accuracy"]
        )

        sum_mixed = doc_mixed["summary_primary"]
        sum_ok = doc_ok["summary_primary"]
        for cname in ("scm:lineage", "lasso:lineage"):
            self.assertEqual(
                sum_mixed["pairwise_common_support"][cname]["ba_diff_tool_minus_learner"],
                sum_ok["pairwise_common_support"][cname]["ba_diff_tool_minus_learner"],
            )
            self.assertEqual(
                sum_mixed["lineage_bootstrap"]["median_comparator_diffs"][cname],
                sum_ok["lineage_bootstrap"]["median_comparator_diffs"][cname],
            )
            self.assertIn(cname, sum_mixed["lineage_bootstrap"]["per_endpoint"][ep_ok.dataset]["comparator_diffs"])
            self.assertNotIn(cname, sum_mixed["lineage_bootstrap"]["per_endpoint"][ep_zero.dataset]["comparator_diffs"])

        # 1b. score_pretrained_cohort(..., min_class=0) with ONLY [ep_zero] -> no interval keys
        doc_zero = score_pretrained_cohort(
            tb,
            [ep_zero],
            split_scheme="lineage",
            time_provenance=prov,
            min_class=0,
            known_genome_ids=set(gids_zero),
        )
        sum_zero = doc_zero["summary_primary"]
        self.assertIsNotNone(sum_zero["metrics"]["balanced_accuracy"]["median_ci_lo"])
        self.assertIsNotNone(sum_zero["metrics"]["balanced_accuracy"]["median_ci_hi"])
        self.assertEqual(sum_zero["lineage_bootstrap"]["median_comparator_diffs"], {})
        self.assertEqual(sum_zero["lineage_bootstrap"]["per_endpoint"][ep_zero.dataset]["comparator_diffs"], {})
        for cname in ("scm:lineage", "lasso:lineage"):
            ba_diff = sum_zero["pairwise_common_support"][cname]["ba_diff_tool_minus_learner"]
            self.assertEqual(
                ba_diff,
                {"cluster_unit": "lineage", "n_endpoints": 0, "median": None, "mean": None},
            )
            for key_name in forbidden_ci_keys:
                self.assertNotIn(key_name, ba_diff)

        # 2a. Direct lineage_cluster_bootstrap(..., min_class=0) with mixed [ep_ok, ep_zero]
        lb_mixed = lineage_cluster_bootstrap([ep_ok, ep_zero], seed_key, min_class=0)
        lb_ok = lineage_cluster_bootstrap([ep_ok], seed_key, min_class=0)
        for cname in ("scm:lineage", "lasso:lineage"):
            self.assertEqual(
                lb_mixed["median_comparator_diffs"][cname],
                lb_ok["median_comparator_diffs"][cname],
            )
            self.assertIn(cname, lb_mixed["per_endpoint"][ep_ok.dataset]["comparator_diffs"])
            self.assertNotIn(cname, lb_mixed["per_endpoint"][ep_zero.dataset]["comparator_diffs"])

        # 2b. Direct lineage_cluster_bootstrap(..., min_class=0) with ONLY [ep_zero]
        lb_zero = lineage_cluster_bootstrap([ep_zero], seed_key, min_class=0)
        self.assertIsNotNone(lb_zero["median_metrics"]["balanced_accuracy"]["median_ci_lo"])
        self.assertIsNotNone(lb_zero["median_metrics"]["balanced_accuracy"]["median_ci_hi"])
        self.assertEqual(lb_zero["median_comparator_diffs"], {})
        self.assertEqual(lb_zero["per_endpoint"][ep_zero.dataset]["comparator_diffs"], {})

    def test_lineage_comparator_bootstrap_one_lineage_group_omits_comparator_interval(self):
        """When the tool's own endpoints span >= 2 lineage groups (tool intervals
        present) while a comparator's pairwise-eligible endpoint(s) form only 1
        lineage group, that comparator keeps its point estimate with NO interval
        keys emitted in either score_pretrained_cohort or direct bootstrap."""
        tb = load_adapter("tbprofiler")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        gids_multi = tuple(synthetic_genome_ids(80, seed=9501, prefix="syn_1g_m"))
        gids_one = tuple(synthetic_genome_ids(80, seed=9502, prefix="syn_1g_o"))
        truth = tuple([True] * 40 + [False] * 40)
        lin_multi = tuple([g for g in range(20) for _ in range(2)] * 2)
        lin_one = tuple(0 for _ in range(80))

        # ep_multi: 20 lineage groups; tool eligible; scm ineligible (24 R, 40 S);
        # lasso eligible (40 R, 40 S).
        ep_multi = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__rifampin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="rifampin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids_multi,
            truth=truth,
            lineages=lin_multi,
            calls=tuple(
                ["R" if (i // 2) < 18 else "S" for i in range(40)]
                + ["S" if (i // 2) < 19 else "R" for i in range(40)]
            ),
            fold_of=tuple(0 for _ in gids_multi),
            comparator_calls={
                "scm:lineage": tuple(
                    ["no_call" if i < 16 else "R" for i in range(40)]
                    + ["S" for _ in range(40)]
                ),
                "lasso:lineage": tuple(
                    ["R" if (i // 2) < 13 else "S" for i in range(40)]
                    + ["S" if (i // 2) < 14 else "R" for i in range(40)]
                ),
            },
            in_m=False,
            tool="tbprofiler",
        )

        # ep_one: ALL 80 isolates in ONE lineage group; tool eligible; scm eligible
        # (n_endpoints == 1, single lineage group); lasso eligible (21 groups total).
        ep_one = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__ethambutol",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="ethambutol",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids_one,
            truth=truth,
            lineages=lin_one,
            calls=tuple(
                ["R" if i < 32 else "S" for i in range(40)]
                + ["S" if i < 34 else "R" for i in range(40)]
            ),
            fold_of=tuple(0 for _ in gids_one),
            comparator_calls={
                "scm:lineage": tuple(
                    ["R" if i < 24 else "S" for i in range(40)]
                    + ["S" if i < 28 else "R" for i in range(40)]
                ),
                "lasso:lineage": tuple(
                    ["R" if i < 26 else "S" for i in range(40)]
                    + ["S" if i < 30 else "R" for i in range(40)]
                ),
            },
            in_m=False,
            tool="tbprofiler",
        )
        ep_multi_base = dataclasses.replace(ep_multi, comparator_calls=None)
        ep_one_base = dataclasses.replace(ep_one, comparator_calls=None)

        # Confirm group counts: tool cohort has 21 groups, scm's eligible subset has 1.
        self.assertEqual(join_lineage_groups([ep_multi, ep_one])[1], 21)
        self.assertEqual(join_lineage_groups([ep_one])[1], 1)

        known_ids = set(gids_multi) | set(gids_one)
        doc = score_pretrained_cohort(
            tb,
            [ep_multi, ep_one],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=known_ids,
        )
        doc_base = score_pretrained_cohort(
            tb,
            [ep_multi_base, ep_one_base],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=known_ids,
        )

        forbidden_ci_keys = (
            "median_ba_diff_ci_lo",
            "median_ba_diff_ci_hi",
            "valid_draw_count",
            "total_draws",
            "min_valid_draws",
            "valid_resamples",
            "ci_lo",
            "ci_hi",
            "ba_diff_ci_lo",
            "ba_diff_ci_hi",
        )

        # 1. Through score_pretrained_cohort
        summary = doc["summary_primary"]
        self.assertEqual(summary["metrics"], doc_base["summary_primary"]["metrics"])
        for mname in ("balanced_accuracy", "sensitivity", "specificity", "vme", "me"):
            self.assertIsNotNone(summary["metrics"][mname]["median_ci_lo"])
            self.assertIsNotNone(summary["metrics"][mname]["median_ci_hi"])

        scm_ba = summary["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"]
        self.assertEqual(scm_ba["n_endpoints"], 1)
        self.assertIsNotNone(scm_ba["median"])
        self.assertEqual(scm_ba["median"], scm_ba["mean"])
        self.assertEqual(set(scm_ba.keys()), {"cluster_unit", "n_endpoints", "median", "mean"})
        for key_name in forbidden_ci_keys:
            self.assertNotIn(key_name, scm_ba)
        self.assertNotIn("scm:lineage", summary["lineage_bootstrap"]["median_comparator_diffs"])
        for ds in (ep_multi.dataset, ep_one.dataset):
            self.assertNotIn("scm:lineage", summary["lineage_bootstrap"]["per_endpoint"][ds]["comparator_diffs"])

        # Multi-group comparator in the same summary still receives its interval.
        lasso_ba = summary["pairwise_common_support"]["lasso:lineage"]["ba_diff_tool_minus_learner"]
        self.assertEqual(lasso_ba["n_endpoints"], 2)
        self.assertIsNotNone(lasso_ba["median_ba_diff_ci_lo"])
        self.assertIsNotNone(lasso_ba["median_ba_diff_ci_hi"])

        # 2. Through direct _summarize_tier
        rows = [_score_projected_endpoint(ep_multi), _score_projected_endpoint(ep_one)]
        tier = _summarize_tier(
            TIER_SUPPORTED_PRIMARY,
            rows,
            {ep_multi.dataset: ep_multi, ep_one.dataset: ep_one},
            "lineage",
            "grm-bench-v1|tbprofiler|who_assoc|lineage",
            BOOTSTRAP_RESAMPLES,
        )
        tier_scm = tier["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"]
        self.assertEqual(tier_scm["n_endpoints"], 1)
        self.assertEqual(set(tier_scm.keys()), {"cluster_unit", "n_endpoints", "median", "mean"})
        for key_name in forbidden_ci_keys:
            self.assertNotIn(key_name, tier_scm)
        self.assertNotIn("scm:lineage", tier["lineage_bootstrap"]["median_comparator_diffs"])

        # 3. Through direct lineage_cluster_bootstrap (both default and explicit eligibility map)
        seed_key = "grm-bench-v1|tbprofiler|who_assoc|lineage|supported_primary|lineage"
        for lb in (
            lineage_cluster_bootstrap([ep_multi, ep_one], seed_key),
            lineage_cluster_bootstrap(
                [ep_multi, ep_one],
                seed_key,
                comparator_eligible_datasets={
                    "scm:lineage": {ep_one.dataset},
                    "lasso:lineage": {ep_multi.dataset, ep_one.dataset},
                },
            ),
        ):
            self.assertEqual(lb["n_clusters"], 21)
            self.assertIsNotNone(lb["median_metrics"]["balanced_accuracy"]["median_ci_lo"])
            self.assertIsNotNone(lb["median_metrics"]["balanced_accuracy"]["median_ci_hi"])
            self.assertNotIn("scm:lineage", lb["median_comparator_diffs"])
            for ds in (ep_multi.dataset, ep_one.dataset):
                self.assertNotIn("scm:lineage", lb["per_endpoint"][ds]["comparator_diffs"])
            self.assertIn("lasso:lineage", lb["median_comparator_diffs"])
            self.assertIsNotNone(lb["median_comparator_diffs"]["lasso:lineage"]["median_ba_diff_ci_lo"])
            self.assertIsNotNone(lb["median_comparator_diffs"]["lasso:lineage"]["median_ba_diff_ci_hi"])

    def test_lineage_comparator_and_tool_bootstrap_emit_intervals_at_two_lineage_groups(self):
        """At the exact 2-lineage-group lower boundary, both a comparator whose
        pairwise-eligible subset spans 2 lineage groups inside a larger cohort
        and a tool whose own eligible cohort spans 2 lineage groups emit finite
        bootstrap intervals through score_pretrained_cohort, _summarize_tier, and
        direct lineage_cluster_bootstrap."""
        tb = load_adapter("tbprofiler")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        gids_multi = tuple(synthetic_genome_ids(80, seed=9601, prefix="syn_2g_m"))
        gids_two = tuple(synthetic_genome_ids(80, seed=9602, prefix="syn_2g_t"))
        truth = tuple([True] * 40 + [False] * 40)
        lin_multi = tuple([g for g in range(20) for _ in range(2)] * 2)
        lin_two = tuple([0] * 20 + [1] * 20 + [0] * 20 + [1] * 20)

        # ep_multi: 20 lineage groups; tool eligible (40 R, 40 S); scm ineligible
        # (24 R, 40 S); lasso eligible (40 R, 40 S).
        ep_multi = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__rifampin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="rifampin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids_multi,
            truth=truth,
            lineages=lin_multi,
            calls=tuple(
                ["R" if (i // 2) < 18 else "S" for i in range(40)]
                + ["S" if (i // 2) < 19 else "R" for i in range(40)]
            ),
            fold_of=tuple(0 for _ in gids_multi),
            comparator_calls={
                "scm:lineage": tuple(
                    ["no_call" if i < 16 else "R" for i in range(40)]
                    + ["S" for _ in range(40)]
                ),
                "lasso:lineage": tuple(
                    ["R" if (i // 2) < 13 else "S" for i in range(40)]
                    + ["S" if (i // 2) < 14 else "R" for i in range(40)]
                ),
            },
            in_m=False,
            tool="tbprofiler",
        )

        # ep_two: exactly 2 lineage groups, each carrying 20 R and 20 S with
        # distinct group-level accuracy and comparator differences:
        # group 0 -> tool sens=0.95, spec=0.95, ba=0.95, vme=0.05, me=0.05;
        #            scm ba=0.55 (diff +0.40); lasso ba=0.65 (diff +0.30).
        # group 1 -> tool sens=0.70, spec=0.80, ba=0.75, vme=0.30, me=0.20;
        #            scm ba=0.70 (diff +0.05); lasso ba=0.70 (diff +0.05).
        ep_two = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__ethambutol",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="ethambutol",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids_two,
            truth=truth,
            lineages=lin_two,
            calls=tuple(
                ["R" if i < 19 else "S" for i in range(20)]
                + ["R" if i < 14 else "S" for i in range(20)]
                + ["S" if i < 19 else "R" for i in range(20)]
                + ["S" if i < 16 else "R" for i in range(20)]
            ),
            fold_of=tuple(0 for _ in gids_two),
            comparator_calls={
                "scm:lineage": tuple(
                    ["R" if i < 10 else "S" for i in range(20)]
                    + ["R" if i < 13 else "S" for i in range(20)]
                    + ["S" if i < 12 else "R" for i in range(20)]
                    + ["S" if i < 15 else "R" for i in range(20)]
                ),
                "lasso:lineage": tuple(
                    ["R" if i < 12 else "S" for i in range(20)]
                    + ["R" if i < 14 else "S" for i in range(20)]
                    + ["S" if i < 14 else "R" for i in range(20)]
                    + ["S" if i < 14 else "R" for i in range(20)]
                ),
            },
            in_m=False,
            tool="tbprofiler",
        )
        ep_multi_base = dataclasses.replace(ep_multi, comparator_calls=None)
        ep_two_base = dataclasses.replace(ep_two, comparator_calls=None)

        # Confirm exact group counts: 22 for the combined cohort, 2 for ep_two alone.
        self.assertEqual(join_lineage_groups([ep_multi, ep_two])[1], 22)
        self.assertEqual(join_lineage_groups([ep_two])[1], 2)

        seed_key = "grm-bench-v1|tbprofiler|who_assoc|lineage|supported_primary|lineage"
        tool_ci_keys = (
            "median_ci_lo",
            "median_ci_hi",
            "valid_draw_count",
            "total_draws",
            "min_valid_draws",
            "valid_resamples",
        )
        ep_metric_ci_keys = (
            "ci_lo",
            "ci_hi",
            "valid_draw_count",
            "total_draws",
            "min_valid_draws",
            "valid_resamples",
        )
        comp_median_ci_keys = (
            "median_ba_diff_ci_lo",
            "median_ba_diff_ci_hi",
            "valid_draw_count",
            "total_draws",
            "min_valid_draws",
            "valid_resamples",
        )
        comp_ep_ci_keys = (
            "ba_diff_ci_lo",
            "ba_diff_ci_hi",
            "valid_draw_count",
            "total_draws",
            "min_valid_draws",
            "valid_resamples",
        )
        expected_tool_bounds = {
            "sensitivity": (0.7, 0.95),
            "specificity": (0.8, 0.95),
            "balanced_accuracy": (0.75, 0.95),
            "vme": (0.05, 0.3),
            "me": (0.05, 0.2),
        }
        expected_comp_bounds = {
            "scm:lineage": (0.05, 0.4),
            "lasso:lineage": (0.05, 0.3),
        }

        doc_two = score_pretrained_cohort(
            tb,
            [ep_two],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=set(gids_two),
        )
        doc_two_base = score_pretrained_cohort(
            tb,
            [ep_two_base],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=set(gids_two),
        )
        lb_two_default = lineage_cluster_bootstrap([ep_two], seed_key)
        lb_two_explicit = lineage_cluster_bootstrap(
            [ep_two],
            seed_key,
            comparator_eligible_datasets={
                "scm:lineage": {ep_two.dataset},
                "lasso:lineage": {ep_two.dataset},
            },
        )

        # Case 1: tool cohort spans 22 (>= 3) lineage groups while scm:lineage is
        # pairwise-eligible only on ep_two (exactly 2 lineage groups).
        with self.subTest(case="comparator_two_lineage_groups"):
            known_ids = set(gids_multi) | set(gids_two)
            doc = score_pretrained_cohort(
                tb,
                [ep_multi, ep_two],
                split_scheme="lineage",
                time_provenance=prov,
                known_genome_ids=known_ids,
            )
            doc_base = score_pretrained_cohort(
                tb,
                [ep_multi_base, ep_two_base],
                split_scheme="lineage",
                time_provenance=prov,
                known_genome_ids=known_ids,
            )

            # 1a. Through score_pretrained_cohort
            summary = doc["summary_primary"]
            self.assertEqual(summary["lineage_bootstrap"]["n_clusters"], 22)
            self.assertEqual(summary["metrics"], doc_base["summary_primary"]["metrics"])

            scm_ba = summary["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"]
            self.assertEqual(scm_ba["n_endpoints"], 1)
            for key_name in comp_median_ci_keys:
                self.assertIn(key_name, scm_ba)
            self.assertIsNotNone(scm_ba["median_ba_diff_ci_lo"])
            self.assertIsNotNone(scm_ba["median_ba_diff_ci_hi"])
            self.assertTrue(math.isfinite(scm_ba["median_ba_diff_ci_lo"]))
            self.assertTrue(math.isfinite(scm_ba["median_ba_diff_ci_hi"]))
            self.assertEqual(
                (scm_ba["median_ba_diff_ci_lo"], scm_ba["median_ba_diff_ci_hi"]),
                expected_comp_bounds["scm:lineage"],
            )
            self.assertEqual(scm_ba["valid_draw_count"], BOOTSTRAP_RESAMPLES)
            self.assertEqual(scm_ba["total_draws"], BOOTSTRAP_RESAMPLES)
            self.assertEqual(scm_ba["min_valid_draws"], MIN_VALID_RESAMPLES)
            self.assertEqual(scm_ba["valid_resamples"], BOOTSTRAP_RESAMPLES)
            self.assertEqual(
                scm_ba,
                doc_two["summary_primary"]["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"],
            )

            self.assertIn("scm:lineage", summary["lineage_bootstrap"]["median_comparator_diffs"])
            scm_med = summary["lineage_bootstrap"]["median_comparator_diffs"]["scm:lineage"]
            for key_name in comp_median_ci_keys:
                self.assertIn(key_name, scm_med)
            self.assertEqual(scm_med, lb_two_default["median_comparator_diffs"]["scm:lineage"])

            self.assertIn(
                "scm:lineage",
                summary["lineage_bootstrap"]["per_endpoint"][ep_two.dataset]["comparator_diffs"],
            )
            scm_ep = summary["lineage_bootstrap"]["per_endpoint"][ep_two.dataset]["comparator_diffs"]["scm:lineage"]
            for key_name in comp_ep_ci_keys:
                self.assertIn(key_name, scm_ep)
            self.assertIsNotNone(scm_ep["ba_diff_ci_lo"])
            self.assertIsNotNone(scm_ep["ba_diff_ci_hi"])
            self.assertTrue(math.isfinite(scm_ep["ba_diff_ci_lo"]))
            self.assertTrue(math.isfinite(scm_ep["ba_diff_ci_hi"]))
            self.assertEqual(
                (scm_ep["ba_diff_ci_lo"], scm_ep["ba_diff_ci_hi"]),
                expected_comp_bounds["scm:lineage"],
            )
            self.assertEqual(scm_ep["valid_draw_count"], BOOTSTRAP_RESAMPLES)
            self.assertEqual(
                scm_ep,
                lb_two_default["per_endpoint"][ep_two.dataset]["comparator_diffs"]["scm:lineage"],
            )
            self.assertNotIn(
                "scm:lineage",
                summary["lineage_bootstrap"]["per_endpoint"][ep_multi.dataset]["comparator_diffs"],
            )

            lasso_ba = summary["pairwise_common_support"]["lasso:lineage"]["ba_diff_tool_minus_learner"]
            self.assertEqual(lasso_ba["n_endpoints"], 2)
            self.assertIsNotNone(lasso_ba["median_ba_diff_ci_lo"])
            self.assertIsNotNone(lasso_ba["median_ba_diff_ci_hi"])

            # 1b. Through direct _summarize_tier
            rows = [_score_projected_endpoint(ep_multi), _score_projected_endpoint(ep_two)]
            tier = _summarize_tier(
                TIER_SUPPORTED_PRIMARY,
                rows,
                {ep_multi.dataset: ep_multi, ep_two.dataset: ep_two},
                "lineage",
                "grm-bench-v1|tbprofiler|who_assoc|lineage",
                BOOTSTRAP_RESAMPLES,
            )
            self.assertEqual(
                tier["pairwise_common_support"]["scm:lineage"]["ba_diff_tool_minus_learner"],
                scm_ba,
            )
            self.assertEqual(
                tier["lineage_bootstrap"]["median_comparator_diffs"]["scm:lineage"],
                lb_two_default["median_comparator_diffs"]["scm:lineage"],
            )
            self.assertEqual(
                tier["lineage_bootstrap"]["per_endpoint"][ep_two.dataset]["comparator_diffs"]["scm:lineage"],
                lb_two_default["per_endpoint"][ep_two.dataset]["comparator_diffs"]["scm:lineage"],
            )

            # 1c. Through direct lineage_cluster_bootstrap (default and explicit eligibility map)
            for lb in (
                lineage_cluster_bootstrap([ep_multi, ep_two], seed_key),
                lineage_cluster_bootstrap(
                    [ep_multi, ep_two],
                    seed_key,
                    comparator_eligible_datasets={
                        "scm:lineage": {ep_two.dataset},
                        "lasso:lineage": {ep_multi.dataset, ep_two.dataset},
                    },
                ),
            ):
                self.assertEqual(lb["n_clusters"], 22)
                self.assertIn("scm:lineage", lb["median_comparator_diffs"])
                for key_name in comp_median_ci_keys:
                    self.assertIn(key_name, lb["median_comparator_diffs"]["scm:lineage"])
                self.assertEqual(
                    lb["median_comparator_diffs"]["scm:lineage"],
                    lb_two_default["median_comparator_diffs"]["scm:lineage"],
                )
                self.assertIn("scm:lineage", lb["per_endpoint"][ep_two.dataset]["comparator_diffs"])
                for key_name in comp_ep_ci_keys:
                    self.assertIn(key_name, lb["per_endpoint"][ep_two.dataset]["comparator_diffs"]["scm:lineage"])
                self.assertEqual(
                    lb["per_endpoint"][ep_two.dataset]["comparator_diffs"]["scm:lineage"],
                    lb_two_default["per_endpoint"][ep_two.dataset]["comparator_diffs"]["scm:lineage"],
                )
                self.assertNotIn("scm:lineage", lb["per_endpoint"][ep_multi.dataset]["comparator_diffs"])

        # Case 2: tool cohort itself spans exactly 2 lineage groups, with
        # comparators eligible on those same 2 lineage groups.
        with self.subTest(case="tool_two_lineage_groups"):
            sum_two = doc_two["summary_primary"]
            self.assertEqual(sum_two["lineage_bootstrap"]["n_clusters"], 2)
            self.assertEqual(sum_two["metrics"], doc_two_base["summary_primary"]["metrics"])

            # 2a. Through score_pretrained_cohort: all 5 tool metrics and both comparators
            for mname, (exp_lo, exp_hi) in expected_tool_bounds.items():
                m_summary = sum_two["metrics"][mname]
                self.assertIn(mname, sum_two["lineage_bootstrap"]["median_metrics"])
                m_boot = sum_two["lineage_bootstrap"]["median_metrics"][mname]
                for target_dict in (m_summary, m_boot):
                    for key_name in tool_ci_keys:
                        self.assertIn(key_name, target_dict)
                    self.assertIsNotNone(target_dict["median_ci_lo"])
                    self.assertIsNotNone(target_dict["median_ci_hi"])
                    self.assertTrue(math.isfinite(target_dict["median_ci_lo"]))
                    self.assertTrue(math.isfinite(target_dict["median_ci_hi"]))
                    self.assertEqual((target_dict["median_ci_lo"], target_dict["median_ci_hi"]), (exp_lo, exp_hi))
                    self.assertEqual(target_dict["valid_draw_count"], BOOTSTRAP_RESAMPLES)
                    self.assertEqual(target_dict["total_draws"], BOOTSTRAP_RESAMPLES)
                    self.assertEqual(target_dict["min_valid_draws"], MIN_VALID_RESAMPLES)
                    self.assertEqual(target_dict["valid_resamples"], BOOTSTRAP_RESAMPLES)

                ep_m = sum_two["lineage_bootstrap"]["per_endpoint"][ep_two.dataset][mname]
                for key_name in ep_metric_ci_keys:
                    self.assertIn(key_name, ep_m)
                self.assertIsNotNone(ep_m["ci_lo"])
                self.assertIsNotNone(ep_m["ci_hi"])
                self.assertTrue(math.isfinite(ep_m["ci_lo"]))
                self.assertTrue(math.isfinite(ep_m["ci_hi"]))
                self.assertEqual((ep_m["ci_lo"], ep_m["ci_hi"]), (exp_lo, exp_hi))
                self.assertEqual(ep_m["valid_draw_count"], BOOTSTRAP_RESAMPLES)

            for cname, (exp_lo, exp_hi) in expected_comp_bounds.items():
                pw_ba = sum_two["pairwise_common_support"][cname]["ba_diff_tool_minus_learner"]
                self.assertIn(cname, sum_two["lineage_bootstrap"]["median_comparator_diffs"])
                med_c = sum_two["lineage_bootstrap"]["median_comparator_diffs"][cname]
                for target_dict in (pw_ba, med_c):
                    for key_name in comp_median_ci_keys:
                        self.assertIn(key_name, target_dict)
                    self.assertIsNotNone(target_dict["median_ba_diff_ci_lo"])
                    self.assertIsNotNone(target_dict["median_ba_diff_ci_hi"])
                    self.assertTrue(math.isfinite(target_dict["median_ba_diff_ci_lo"]))
                    self.assertTrue(math.isfinite(target_dict["median_ba_diff_ci_hi"]))
                    self.assertEqual(
                        (target_dict["median_ba_diff_ci_lo"], target_dict["median_ba_diff_ci_hi"]),
                        (exp_lo, exp_hi),
                    )
                    self.assertEqual(target_dict["valid_draw_count"], BOOTSTRAP_RESAMPLES)
                    self.assertEqual(target_dict["total_draws"], BOOTSTRAP_RESAMPLES)
                    self.assertEqual(target_dict["min_valid_draws"], MIN_VALID_RESAMPLES)
                    self.assertEqual(target_dict["valid_resamples"], BOOTSTRAP_RESAMPLES)
                self.assertEqual(med_c, lb_two_default["median_comparator_diffs"][cname])

                ep_c = sum_two["lineage_bootstrap"]["per_endpoint"][ep_two.dataset]["comparator_diffs"][cname]
                for key_name in comp_ep_ci_keys:
                    self.assertIn(key_name, ep_c)
                self.assertEqual((ep_c["ba_diff_ci_lo"], ep_c["ba_diff_ci_hi"]), (exp_lo, exp_hi))
                self.assertEqual(ep_c["valid_draw_count"], BOOTSTRAP_RESAMPLES)
                self.assertEqual(
                    ep_c,
                    lb_two_default["per_endpoint"][ep_two.dataset]["comparator_diffs"][cname],
                )

            # 2b. Through direct lineage_cluster_bootstrap (default and explicit eligibility map)
            for lb in (lb_two_default, lb_two_explicit):
                self.assertEqual(lb["n_clusters"], 2)
                for mname, (exp_lo, exp_hi) in expected_tool_bounds.items():
                    self.assertIn(mname, lb["median_metrics"])
                    m_boot = lb["median_metrics"][mname]
                    for key_name in tool_ci_keys:
                        self.assertIn(key_name, m_boot)
                    self.assertEqual((m_boot["median_ci_lo"], m_boot["median_ci_hi"]), (exp_lo, exp_hi))
                    self.assertEqual(m_boot["valid_draw_count"], BOOTSTRAP_RESAMPLES)
                    self.assertEqual(m_boot, sum_two["lineage_bootstrap"]["median_metrics"][mname])

                    ep_m = lb["per_endpoint"][ep_two.dataset][mname]
                    for key_name in ep_metric_ci_keys:
                        self.assertIn(key_name, ep_m)
                    self.assertEqual((ep_m["ci_lo"], ep_m["ci_hi"]), (exp_lo, exp_hi))
                for cname, (exp_lo, exp_hi) in expected_comp_bounds.items():
                    self.assertIn(cname, lb["median_comparator_diffs"])
                    med_c = lb["median_comparator_diffs"][cname]
                    for key_name in comp_median_ci_keys:
                        self.assertIn(key_name, med_c)
                    self.assertEqual(
                        (med_c["median_ba_diff_ci_lo"], med_c["median_ba_diff_ci_hi"]),
                        (exp_lo, exp_hi),
                    )
                    self.assertEqual(med_c["valid_draw_count"], BOOTSTRAP_RESAMPLES)
                    self.assertEqual(med_c, sum_two["lineage_bootstrap"]["median_comparator_diffs"][cname])

                    ep_c = lb["per_endpoint"][ep_two.dataset]["comparator_diffs"][cname]
                    for key_name in comp_ep_ci_keys:
                        self.assertIn(key_name, ep_c)
                    self.assertEqual((ep_c["ba_diff_ci_lo"], ep_c["ba_diff_ci_hi"]), (exp_lo, exp_hi))

    def test_lineage_tool_bootstrap_omits_intervals_at_one_lineage_group(self):
        """At 1 lineage group, the 2 summary paths (score_pretrained_cohort and
        _summarize_tier) keep point estimates, and all 3 paths (those 2 plus
        direct lineage_cluster_bootstrap) omit all tool and comparator interval
        keys."""
        tb = load_adapter("tbprofiler")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        gids_one = tuple(synthetic_genome_ids(80, seed=9701, prefix="syn_1g_tool"))
        truth = tuple([True] * 40 + [False] * 40)
        lin_one = tuple(0 for _ in range(80))

        ep_one = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__rifampin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="rifampin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids_one,
            truth=truth,
            lineages=lin_one,
            calls=tuple(
                ["R" if i < 34 else "S" for i in range(40)]
                + ["S" if i < 36 else "R" for i in range(40)]
            ),
            fold_of=tuple(0 for _ in gids_one),
            comparator_calls={
                "scm:lineage": tuple(
                    ["R" if i < 28 else "S" for i in range(40)]
                    + ["S" if i < 30 else "R" for i in range(40)]
                ),
                "lasso:lineage": tuple(
                    ["R" if i < 30 else "S" for i in range(40)]
                    + ["S" if i < 32 else "R" for i in range(40)]
                ),
            },
            in_m=False,
            tool="tbprofiler",
        )

        self.assertEqual(join_lineage_groups([ep_one])[1], 1)

        forbidden_tool_keys = (
            "median_ci_lo",
            "median_ci_hi",
            "valid_draw_count",
            "total_draws",
            "min_valid_draws",
            "valid_resamples",
            "ci_lo",
            "ci_hi",
        )
        forbidden_comp_keys = (
            "median_ba_diff_ci_lo",
            "median_ba_diff_ci_hi",
            "valid_draw_count",
            "total_draws",
            "min_valid_draws",
            "valid_resamples",
            "ba_diff_ci_lo",
            "ba_diff_ci_hi",
        )

        # 1. Through score_pretrained_cohort
        doc = score_pretrained_cohort(
            tb,
            [ep_one],
            split_scheme="lineage",
            time_provenance=prov,
            known_genome_ids=set(gids_one),
        )
        summary = doc["summary_primary"]
        lb_doc = summary["lineage_bootstrap"]
        self.assertEqual(lb_doc["cluster_unit"], "lineage")
        self.assertEqual(lb_doc["n_clusters"], 1)
        self.assertEqual(lb_doc["n_endpoints"], 1)
        self.assertEqual(lb_doc["per_endpoint"], {})
        self.assertEqual(lb_doc["median_metrics"], {})
        self.assertEqual(lb_doc["median_comparator_diffs"], {})

        for mname in ("balanced_accuracy", "sensitivity", "specificity", "vme", "me"):
            msum = summary["metrics"][mname]
            self.assertEqual(msum["cluster_unit"], "lineage")
            self.assertEqual(msum["n_endpoints"], 1)
            self.assertIsNotNone(msum["median"])
            self.assertEqual(msum["median"], msum["mean"])
            self.assertEqual(set(msum.keys()), {"cluster_unit", "n_endpoints", "median", "mean"})
            for key_name in forbidden_tool_keys:
                self.assertNotIn(key_name, msum)

        for cname in ("scm:lineage", "lasso:lineage"):
            pw_ba = summary["pairwise_common_support"][cname]["ba_diff_tool_minus_learner"]
            self.assertEqual(pw_ba["cluster_unit"], "lineage")
            self.assertEqual(pw_ba["n_endpoints"], 1)
            self.assertIsNotNone(pw_ba["median"])
            self.assertEqual(pw_ba["median"], pw_ba["mean"])
            self.assertEqual(set(pw_ba.keys()), {"cluster_unit", "n_endpoints", "median", "mean"})
            for key_name in forbidden_comp_keys:
                self.assertNotIn(key_name, pw_ba)

        self.assertEqual(len(doc["endpoints"]), 1)
        ep_row = doc["endpoints"][0]
        self.assertTrue(ep_row["eligible_common_support"])
        for key_name in forbidden_tool_keys + forbidden_comp_keys:
            self.assertNotIn(key_name, ep_row)
            self.assertNotIn(key_name, ep_row["metrics"])
        for cname in ("scm:lineage", "lasso:lineage"):
            self.assertTrue(ep_row["pairwise_common_support"][cname]["eligible_common_support"])
            for key_name in forbidden_comp_keys:
                self.assertNotIn(key_name, ep_row["pairwise_common_support"][cname])

        # 2. Through direct _summarize_tier
        tier = _summarize_tier(
            TIER_SUPPORTED_PRIMARY,
            [_score_projected_endpoint(ep_one)],
            {ep_one.dataset: ep_one},
            "lineage",
            "grm-bench-v1|tbprofiler|who_assoc|lineage",
            BOOTSTRAP_RESAMPLES,
        )
        self.assertEqual(tier, summary)

        # 3. Through direct lineage_cluster_bootstrap (default and explicit eligibility map)
        seed_key = "grm-bench-v1|tbprofiler|who_assoc|lineage|supported_primary|lineage"
        for lb in (
            lineage_cluster_bootstrap([ep_one], seed_key),
            lineage_cluster_bootstrap(
                [ep_one],
                seed_key,
                comparator_eligible_datasets={
                    "scm:lineage": {ep_one.dataset},
                    "lasso:lineage": {ep_one.dataset},
                },
            ),
        ):
            self.assertEqual(lb["cluster_unit"], "lineage")
            self.assertEqual(lb["n_clusters"], 1)
            self.assertEqual(lb["n_endpoints"], 1)
            self.assertEqual(lb["per_endpoint"], {})
            self.assertEqual(lb["median_metrics"], {})
            self.assertEqual(lb["median_comparator_diffs"], {})

    def test_species_cluster_bootstrap_two_species_emits_ends_and_one_species_is_null(self):
        """At 2 species, species_cluster_bootstrap emits each species' own
        median and mean as its 95% interval ends (with
        coarse_cluster_warning=True), and returns None interval ends at 1 species."""
        low_vals = [0.70, 0.72]
        high_vals = [0.90, 0.92]
        # Each species holds 2 values, so drawing 1 species twice (~1 in 4 draws
        # each, well above the 2.5% tail cut) yields that species' own median
        # and mean as the low and high ends.
        low_sorted = sorted(low_vals)
        high_sorted = sorted(high_vals)
        expected_lo_med = round((low_sorted[0] + low_sorted[1]) / 2.0, 12)
        expected_lo_mean = round(sum(low_vals) / len(low_vals), 12)
        expected_hi_med = round((high_sorted[0] + high_sorted[1]) / 2.0, 12)
        expected_hi_mean = round(sum(high_vals) / len(high_vals), 12)
        self.assertEqual(expected_lo_med, 0.71)
        self.assertEqual(expected_lo_mean, 0.71)
        self.assertEqual(expected_hi_med, 0.91)
        self.assertEqual(expected_hi_mean, 0.91)

        two = species_cluster_bootstrap(
            {
                "escherichia_coli": low_vals,
                "klebsiella_pneumoniae": high_vals,
            },
            seed_key="syn|two_sp",
            n_resamples=400,
        )
        self.assertEqual(two["cluster_unit"], "species")
        self.assertEqual(two["n_clusters"], 2)
        self.assertEqual(two["n_endpoints"], 4)
        self.assertEqual(two["resamples"], 400)
        self.assertTrue(two["coarse_cluster_warning"])
        self.assertEqual(two["median"], 0.81)
        self.assertEqual(two["mean"], 0.81)
        self.assertEqual(two["median_ci_lo"], expected_lo_med)
        self.assertEqual(two["median_ci_hi"], expected_hi_med)
        self.assertEqual(two["mean_ci_lo"], expected_lo_mean)
        self.assertEqual(two["mean_ci_hi"], expected_hi_mean)

        one = species_cluster_bootstrap(
            {"escherichia_coli": [0.70, 0.90]},
            seed_key="syn|one_sp",
            n_resamples=400,
        )
        self.assertEqual(one["cluster_unit"], "species")
        self.assertEqual(one["n_clusters"], 1)
        self.assertEqual(one["n_endpoints"], 2)
        self.assertEqual(one["resamples"], 400)
        self.assertTrue(one["coarse_cluster_warning"])
        self.assertEqual(one["median"], 0.8)
        self.assertEqual(one["mean"], 0.8)
        self.assertIsNone(one["median_ci_lo"])
        self.assertIsNone(one["median_ci_hi"])
        self.assertIsNone(one["mean_ci_lo"])
        self.assertIsNone(one["mean_ci_hi"])

    def test_lineage_per_endpoint_comparator_interval_matches_independent_draws(self):
        """With 12 distinct lineage groups on an eligible endpoint, the per-endpoint
        comparator BA-difference 95% interval matches an independent 4,000-draw
        resampling loop at the exact 100/3899 cutoffs with strictly separated
        adjacent draws."""
        tb = load_adapter("tbprofiler")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        # 12 lineage groups with distinct (n_r, n_s) and distinct tool/comparator counts;
        # total R = 67 (>= 25), total S = 61 (>= 25), and every group has >= 3 R and >= 3 S
        # so every resample is valid (nv == 4000) with distinct values at the 95% cutoffs.
        group_specs = (
            (3, 5, 3, 4, 1, 4),
            (4, 3, 2, 2, 4, 3),
            (5, 7, 5, 6, 3, 5),
            (6, 4, 4, 3, 5, 4),
            (7, 5, 6, 4, 3, 3),
            (3, 8, 2, 7, 3, 5),
            (5, 4, 5, 3, 2, 4),
            (8, 3, 6, 2, 7, 2),
            (4, 7, 3, 7, 2, 4),
            (7, 6, 7, 5, 4, 6),
            (6, 5, 4, 4, 6, 3),
            (9, 4, 8, 3, 5, 4),
        )
        total_n = sum(nr + ns for nr, ns, _, _, _, _ in group_specs)
        gids = tuple(synthetic_genome_ids(total_n, seed=9703, prefix="syn_12g"))

        truth_list: list[bool] = []
        lin_list: list[int] = []
        tool_calls: list[str] = []
        comp_calls: list[str] = []
        for g_label, (nr, ns, t_tp, t_tn, c_tp, c_tn) in enumerate(group_specs):
            for i in range(nr):
                truth_list.append(True)
                lin_list.append(g_label)
                tool_calls.append("R" if i < t_tp else "S")
                comp_calls.append("R" if i < c_tp else "S")
            for i in range(ns):
                truth_list.append(False)
                lin_list.append(g_label)
                tool_calls.append("S" if i < t_tn else "R")
                comp_calls.append("S" if i < c_tn else "R")

        ep = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__rifampin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="rifampin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids,
            truth=tuple(truth_list),
            lineages=tuple(lin_list),
            calls=tuple(tool_calls),
            fold_of=tuple(0 for _ in gids),
            comparator_calls={"scm:lineage": tuple(comp_calls)},
            in_m=False,
            tool="tbprofiler",
        )

        n_groups = len(group_specs)
        self.assertEqual(n_groups, 12)
        self.assertEqual(join_lineage_groups([ep])[1], 12)

        # Independent oracle: group by lineage label, order groups by smallest
        # genome_id, derive the SHA-256 seed directly, draw 4,000 resamples,
        # and compute exact per-draw t_ba - l_ba without score.py helpers.
        by_lin: dict[tuple[str, str], list[int]] = {}
        for idx, lin in enumerate(ep.lineages):
            by_lin.setdefault((ep.species_slug, str(lin)), []).append(idx)
        ordered_groups = sorted(
            by_lin.values(),
            key=lambda idxs: min(ep.genome_ids[i] for i in idxs),
        )
        self.assertEqual(len(ordered_groups), 12)

        group_counts: list[tuple[int, int, int, int, int, int]] = []
        for idxs in ordered_groups:
            t_tp = t_fn = t_tn = t_fp = 0
            c_tp = c_tn = 0
            for i in idxs:
                tc = ep.calls[i]
                lc = ep.comparator_calls["scm:lineage"][i]
                if tc not in ("R", "S") or lc not in ("R", "S"):
                    continue
                if ep.truth[i]:
                    if tc == "R":
                        t_tp += 1
                    else:
                        t_fn += 1
                    if lc == "R":
                        c_tp += 1
                else:
                    if tc == "S":
                        t_tn += 1
                    else:
                        t_fp += 1
                    if lc == "S":
                        c_tn += 1
            group_counts.append((t_tp, t_fn, t_tn, t_fp, c_tp, c_tn))

        n_resamples = 4000
        seed_key = "grm-bench-v1|tbprofiler|who_assoc|lineage|supported_primary|lineage"
        seed = int.from_bytes(hashlib.sha256(seed_key.encode("utf-8")).digest()[:8], "little")
        draws = np.random.default_rng(seed).integers(0, n_groups, size=(n_resamples, n_groups))

        draw_diffs: list[float] = []
        for row in draws.tolist():
            t_tp = t_fn = t_tn = t_fp = c_tp = c_tn = 0
            for g in row:
                gt_tp, gt_fn, gt_tn, gt_fp, gc_tp, gc_tn = group_counts[g]
                t_tp += gt_tp
                t_fn += gt_fn
                t_tn += gt_tn
                t_fp += gt_fp
                c_tp += gc_tp
                c_tn += gc_tn
            p_pos = t_tp + t_fn
            p_neg = t_tn + t_fp
            if p_pos > 0 and p_neg > 0:
                t_ba = 0.5 * (t_tp / p_pos + t_tn / p_neg)
                c_ba = 0.5 * (c_tp / p_pos + c_tn / p_neg)
                draw_diffs.append(t_ba - c_ba)

        sorted_diffs = sorted(draw_diffs)
        nv = len(sorted_diffs)
        self.assertEqual(nv, n_resamples)

        lo_idx = 100
        hi_idx = 3899
        lo_80_idx = round(0.10 * (nv - 1))
        hi_80_idx = nv - 1 - lo_80_idx

        # Confirm strict separation at 1-draw-in neighbors and 80% cutoffs (raw and 12-decimal).
        self.assertLess(sorted_diffs[lo_idx], sorted_diffs[lo_idx + 1])
        self.assertLess(sorted_diffs[hi_idx - 1], sorted_diffs[hi_idx])
        expected_lo = round(sorted_diffs[lo_idx], 12)
        expected_hi = round(sorted_diffs[hi_idx], 12)
        if expected_lo == 0.0:
            expected_lo = 0.0
        if expected_hi == 0.0:
            expected_hi = 0.0
        self.assertLess(expected_lo, round(sorted_diffs[lo_idx + 1], 12))
        self.assertLess(round(sorted_diffs[hi_idx - 1], 12), expected_hi)
        self.assertLess(expected_lo, round(sorted_diffs[lo_80_idx], 12))
        self.assertLess(round(sorted_diffs[hi_80_idx], 12), expected_hi)

        # 1. Direct lineage_cluster_bootstrap
        lb = lineage_cluster_bootstrap([ep], seed_key=seed_key, n_resamples=n_resamples)
        self.assertEqual(lb["n_clusters"], 12)
        ep_ci = lb["per_endpoint"][ep.dataset]["comparator_diffs"]["scm:lineage"]
        self.assertEqual(ep_ci["ba_diff_ci_lo"], expected_lo)
        self.assertEqual(ep_ci["ba_diff_ci_hi"], expected_hi)
        self.assertEqual(ep_ci["valid_draw_count"], nv)
        self.assertEqual(ep_ci["total_draws"], n_resamples)
        self.assertEqual(ep_ci["min_valid_draws"], 3800)
        self.assertEqual(ep_ci["valid_resamples"], nv)
        self.assertLess(ep_ci["ba_diff_ci_lo"], ep_ci["ba_diff_ci_hi"])

        # 2. End-to-end score_pretrained_cohort with matching tier seed key
        doc = score_pretrained_cohort(
            tb,
            [ep],
            split_scheme="lineage",
            time_provenance=prov,
            n_resamples=n_resamples,
            known_genome_ids=set(gids),
        )
        doc_ep_ci = doc["summary_primary"]["lineage_bootstrap"]["per_endpoint"][ep.dataset][
            "comparator_diffs"
        ]["scm:lineage"]
        self.assertEqual(doc_ep_ci, ep_ci)

    def test_bvbrc_insertion_time_split_requires_cutoff_before_label_checks(self):
        """With is_bvbrc_insertion_time_split=True, validate_time_provenance
        and both cohort scorers stop without a valid fold_cutoff_date for every
        label and both modes, before any label check; with a valid cutoff,
        label rules, undated weights, and flag-off splits hold."""
        valid_labels = (
            TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
            TIME_PROVENANCE_RETRO_MODERN_DB,
            TIME_PROVENANCE_RETRO_SAME_DB,
            TIME_PROVENANCE_EXTERNAL_RETRO,
        )
        self.assertEqual(set(valid_labels), set(VALID_TIME_PROVENANCES))
        all_labels = (*valid_labels, "prospective", "unknown_label")

        bad_cutoffs = (
            (None, r"BV-BRC insertion-date time split.*fold_cutoff_date"),
            ("", r"fold_cutoff_date must be YYYY-MM-DD"),
            ("2023-02-29", r"fold_cutoff_date is not a real calendar date"),
        )
        for mode in ("pretrained", "trainable"):
            for label in all_labels:
                for bad_cutoff, pattern in bad_cutoffs:
                    with self.subTest(mode=mode, label=label, cutoff=bad_cutoff):
                        with self.assertRaisesRegex(BenchError, pattern):
                            validate_time_provenance(
                                split_scheme="time",
                                declared_label=label,
                                fold_cutoff_date=bad_cutoff,
                                software_release_date=None,
                                database_release_date=None,
                                mode=mode,
                                is_bvbrc_insertion_time_split=True,
                            )

        # Flag vs split_scheme independence (kills BG05, BG05B):
        # - split_scheme="time" with flag off and no cutoff returns cleanly;
        # - split_scheme="lineage" with flag on and no cutoff stops.
        for mode in ("pretrained", "trainable"):
            with self.subTest(case="flag_off_time_no_cutoff", mode=mode):
                ok_time = validate_time_provenance(
                    split_scheme="time",
                    declared_label=TIME_PROVENANCE_RETRO_SAME_DB,
                    fold_cutoff_date=None,
                    software_release_date=None,
                    database_release_date=None,
                    mode=mode,
                    is_bvbrc_insertion_time_split=False,
                )
                self.assertEqual(ok_time["label"], TIME_PROVENANCE_RETRO_SAME_DB)
                self.assertIsNone(ok_time["fold_cutoff_date"])
                self.assertFalse(ok_time["is_bvbrc_insertion_time_split"])

            with self.subTest(case="flag_on_non_time_no_cutoff", mode=mode):
                with self.assertRaisesRegex(
                    BenchError, r"BV-BRC insertion-date time split.*fold_cutoff_date"
                ):
                    validate_time_provenance(
                        split_scheme="lineage",
                        declared_label=TIME_PROVENANCE_RETRO_SAME_DB,
                        fold_cutoff_date=None,
                        software_release_date=None,
                        database_release_date=None,
                        mode=mode,
                        is_bvbrc_insertion_time_split=True,
                    )

        # With a valid cutoff, unknown and prospective labels each raise their
        # own refusal message with the flag both on and off (kills BG13, BG14).
        for flag in (True, False):
            for mode in ("pretrained", "trainable"):
                with self.subTest(case="unknown_valid_cutoff", flag=flag, mode=mode):
                    with self.assertRaisesRegex(BenchError, r"invalid time_provenance label"):
                        validate_time_provenance(
                            split_scheme="time",
                            declared_label="unknown_label",
                            fold_cutoff_date="2023-01-01",
                            software_release_date="2022-06-01",
                            database_release_date="2022-12-15",
                            mode=mode,
                            is_bvbrc_insertion_time_split=flag,
                        )
                with self.subTest(case="prospective_valid_cutoff", flag=flag, mode=mode):
                    with self.assertRaisesRegex(BenchError, r"must never contain 'prospective'"):
                        validate_time_provenance(
                            split_scheme="time",
                            declared_label="prospective",
                            fold_cutoff_date="2023-01-01",
                            software_release_date="2022-06-01",
                            database_release_date="2022-12-15",
                            mode=mode,
                            is_bvbrc_insertion_time_split=flag,
                        )

        # Undated weights do not count as modern when software/database pins
        # precede the cutoff (kills BG06).
        ok_undated_wt = validate_time_provenance(
            split_scheme="time",
            declared_label=TIME_PROVENANCE_RETRO_SAME_DB,
            fold_cutoff_date="2023-01-01",
            software_release_date="2022-06-01",
            database_release_date="2022-12-15",
            weights_release_date=None,
            mode="pretrained",
            is_bvbrc_insertion_time_split=True,
        )
        self.assertEqual(ok_undated_wt["label"], TIME_PROVENANCE_RETRO_SAME_DB)
        self.assertIsNone(ok_undated_wt["weights_release_date"])

        # Both cohort scorers forward is_bvbrc_insertion_time_split and stop
        # without a cutoff (kills BG07A, BG07B).
        prov_no_cutoff = {
            "label": TIME_PROVENANCE_RETRO_SAME_DB,
            "is_bvbrc_insertion_time_split": True,
        }
        ep = _make_endpoint(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            TIER_SUPPORTED_PRIMARY,
            id_seed=9711,
            split_scheme="time",
            reading="who_assoc",
            in_m=False,
        )
        with self.assertRaisesRegex(
            BenchError, r"BV-BRC insertion-date time split.*fold_cutoff_date"
        ):
            score_pretrained_cohort(
                load_adapter("tbprofiler"),
                [ep],
                split_scheme="time",
                time_provenance=prov_no_cutoff,
                n_resamples=40,
                known_genome_ids=set(ep.genome_ids),
            )

        trainable_run = {
            "tool": "xgboost",
            "dataset": "mycobacterium_tuberculosis__rifampin",
            "species_slug": "mycobacterium_tuberculosis",
            "canonical_drug": "rifampin",
            "split_scheme": "time",
            "selection_role": SELECTION_ROLE_INTERNAL_CV,
            "support_tier": TIER_SUPPORTED_PRIMARY,
            "in_m": False,
            "folds": [
                {
                    "fold": 0, "n": 60, "tp": 28, "fp": 2, "tn": 28, "fn": 2,
                    "no_call_r": 0, "no_call_s": 0, "i_r": 0, "i_s": 0,
                    "failure_r": 0, "failure_s": 0,
                }
            ],
        }
        with self.assertRaisesRegex(
            BenchError, r"BV-BRC insertion-date time split.*fold_cutoff_date"
        ):
            score_trainable_cohort(
                load_adapter("xgboost"),
                [trainable_run],
                split_scheme="time",
                time_provenance=prov_no_cutoff,
                n_resamples=40,
            )

    def test_pretrained_cohort_split_scheme_validation(self):
        """score_pretrained_cohort checks every endpoint's split_scheme first,
        refusing 1 mismatched input or a 2-scheme mix (naming both schemes and
        no ID), while scoring matching random, lineage, fold-file, and
        external:<name> cohorts."""
        tb = load_adapter("tbprofiler")
        amr = load_adapter("amrfinderplus")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        # 1. Matching cohorts score cleanly across random, lineage, fold-file,
        #    and external:<name> schemes.
        matching_cases = (
            ("random", SELECTION_ROLE_INTERNAL_CV, prov),
            ("lineage", SELECTION_ROLE_INTERNAL_CV, prov),
            ("study-whole", SELECTION_ROLE_INTERNAL_CV, prov),
            ("external:synth_ext_mtb", SELECTION_ROLE_EVAL_ONLY, {"label": TIME_PROVENANCE_EXTERNAL_RETRO}),
        )
        for idx, (scheme, role, case_prov) in enumerate(matching_cases):
            with self.subTest(matching_scheme=scheme):
                ep_a = _make_endpoint(
                    "escherichia_coli__ciprofloxacin",
                    "escherichia_coli",
                    "ciprofloxacin",
                    TIER_SUPPORTED_PRIMARY,
                    id_seed=9801 + idx * 10,
                    split_scheme=scheme,
                    selection_role=role,
                    reading="tool_default",
                    in_m=True,
                    i_record_count=4,
                    tool="amrfinderplus",
                )
                ep_b = _make_endpoint(
                    "mycobacterium_tuberculosis__rifampin",
                    "mycobacterium_tuberculosis",
                    "rifampin",
                    TIER_SUPPORTED_PRIMARY,
                    id_seed=9802 + idx * 10,
                    split_scheme=scheme,
                    selection_role=role,
                    reading="tool_default",
                    in_m=False,
                    tool="amrfinderplus",
                )
                doc = score_pretrained_cohort(
                    amr,
                    [ep_a, ep_b],
                    split_scheme=scheme,
                    time_provenance=case_prov,
                    n_resamples=40,
                    known_genome_ids=set(ep_a.genome_ids) | set(ep_b.genome_ids),
                )
                self.assertEqual(doc["split_scheme"], scheme)
                self.assertEqual(doc["time_provenance"]["split_scheme"], scheme)
                self.assertEqual(len(doc["endpoints"]), 2)

        # End-to-end projection outputs from project_onto_fold_file and
        # project_onto_external_cohort score under their recorded schemes and
        # refuse another scheme.
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            _, meta_rif, _ = build_synthetic_export(
                tdir,
                species_slug="mycobacterium_tuberculosis",
                antibiotic="rifampin",
                n_samples=60,
                seed=9851,
            )
            recs = [
                {
                    "genome_id": gid,
                    "species_slug": "mycobacterium_tuberculosis",
                    "reading": "who_assoc",
                    "tool_drug": "rifampicin",
                    "call": "R" if y else "S",
                }
                for gid, y in zip(meta_rif["samples"], meta_rif["resistant"])
            ]
            ff_path = build_synthetic_fold_file(
                tdir / "study.json", meta_rif, scheme="study-whole", n_test_folds=2, n_unused=4
            )
            ep_ff = project_onto_fold_file(tb, recs, meta_rif, ff_path, in_m=False)
            self.assertEqual(ep_ff.split_scheme, "study-whole")
            doc_ff = score_pretrained_cohort(
                tb,
                [ep_ff],
                split_scheme="study-whole",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=set(ep_ff.genome_ids),
            )
            self.assertEqual(doc_ff["split_scheme"], "study-whole")
            with self.assertRaises(BenchError) as cm_ff_bad:
                score_pretrained_cohort(
                    tb,
                    [ep_ff],
                    split_scheme="lineage",
                    time_provenance=prov,
                    n_resamples=40,
                    known_genome_ids=set(ep_ff.genome_ids),
                )
            self.assertIn("lineage", str(cm_ff_bad.exception))
            self.assertIn("study-whole", str(cm_ff_bad.exception))
            self.assertNotIn(ep_ff.dataset, str(cm_ff_bad.exception))

            ext_doc = {
                "format": EXTERNAL_COHORT_FORMAT,
                "cohort_name": "synth_ext_mtb",
                "dataset": "mycobacterium_tuberculosis__rifampin",
                "species_slug": "mycobacterium_tuberculosis",
                "antibiotic": "rifampin",
                "selection_role": SELECTION_ROLE_EVAL_ONLY,
                "deduplicated": True,
                "samples": meta_rif["samples"],
                "resistant": meta_rif["resistant"],
                "lineage": meta_rif["lineage"],
            }
            ep_ext = project_onto_external_cohort(tb, recs, ext_doc, in_m=False)
            self.assertEqual(ep_ext.split_scheme, "external:synth_ext_mtb")
            doc_ext = score_pretrained_cohort(
                tb,
                [ep_ext],
                split_scheme="external:synth_ext_mtb",
                time_provenance={"label": TIME_PROVENANCE_EXTERNAL_RETRO},
                n_resamples=40,
                known_genome_ids=set(ep_ext.genome_ids),
            )
            self.assertEqual(doc_ext["split_scheme"], "external:synth_ext_mtb")
            with self.assertRaises(BenchError) as cm_ext_bad:
                score_pretrained_cohort(
                    tb,
                    [ep_ext],
                    split_scheme="random",
                    time_provenance={"label": TIME_PROVENANCE_EXTERNAL_RETRO},
                    n_resamples=40,
                    known_genome_ids=set(ep_ext.genome_ids),
                )
            self.assertIn("random", str(cm_ext_bad.exception))
            self.assertIn("external:synth_ext_mtb", str(cm_ext_bad.exception))
            self.assertNotIn(ep_ext.dataset, str(cm_ext_bad.exception))

            for bad_cname in (" synth_ext_mtb", "synth_ext_mtb ", "\nsynth_ext_mtb", "synth_ext_mtb\u00a0"):
                with self.subTest(bad_cohort_name=bad_cname):
                    with self.assertRaisesRegex(BenchError, "leading or trailing whitespace"):
                        project_onto_external_cohort(
                            tb, recs, dict(ext_doc, cohort_name=bad_cname), in_m=False
                        )

        # 2. Single mismatched endpoint stops, naming both schemes and no ID
        #    (kills SS1).
        ep_random = _make_endpoint(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            TIER_SUPPORTED_PRIMARY,
            id_seed=9861,
            split_scheme="random",
            reading="who_assoc",
            in_m=False,
        )
        with self.assertRaises(BenchError) as cm_single:
            score_pretrained_cohort(
                tb,
                [ep_random],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=set(ep_random.genome_ids),
            )
        msg_single = str(cm_single.exception)
        self.assertIn("lineage", msg_single)
        self.assertIn("random", msg_single)
        self.assertNotIn(ep_random.dataset, msg_single)
        for gid in ep_random.genome_ids:
            self.assertNotIn(gid, msg_single)

        # 3. 2-scheme mix stops in both input orders (first endpoint matches
        #    both positionally and alphabetically by dataset -> kills SS1, SS3).
        ep_match = _make_endpoint(
            "escherichia_coli__ciprofloxacin",
            "escherichia_coli",
            "ciprofloxacin",
            TIER_SUPPORTED_PRIMARY,
            id_seed=9862,
            split_scheme="lineage",
            reading="tool_default",
            in_m=True,
            i_record_count=4,
            tool="amrfinderplus",
        )
        ep_mismatch = _make_endpoint(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            TIER_SUPPORTED_PRIMARY,
            id_seed=9863,
            split_scheme="random",
            reading="tool_default",
            in_m=False,
            tool="amrfinderplus",
        )
        self.assertLess(ep_match.dataset, ep_mismatch.dataset)
        all_mix_ids = set(ep_match.genome_ids) | set(ep_mismatch.genome_ids)
        for order_name, pair in (
            ("match_first", [ep_match, ep_mismatch]),
            ("mismatch_first", [ep_mismatch, ep_match]),
        ):
            with self.subTest(order=order_name):
                with self.assertRaises(BenchError) as cm_mix:
                    score_pretrained_cohort(
                        amr,
                        pair,
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=all_mix_ids,
                    )
                msg_mix = str(cm_mix.exception)
                self.assertIn("lineage", msg_mix)
                self.assertIn("random", msg_mix)
                self.assertNotIn(ep_match.dataset, msg_mix)
                self.assertNotIn(ep_mismatch.dataset, msg_mix)
                for gid in all_mix_ids:
                    self.assertNotIn(gid, msg_mix)

        # 3b. 3-scheme cohort (2 wrong schemes) reports BOTH wrong schemes and
        #     no ID in either input order (kills Z25).
        ep_study = _make_endpoint(
            "staphylococcus_aureus__erythromycin",
            "staphylococcus_aureus",
            "erythromycin",
            TIER_SUPPORTED_PRIMARY,
            id_seed=9864,
            split_scheme="study-whole",
            reading="tool_default",
            in_m=False,
            tool="amrfinderplus",
        )
        all_three_ids = all_mix_ids | set(ep_study.genome_ids)
        for order_name, trio in (
            ("forward", [ep_match, ep_mismatch, ep_study]),
            ("reversed", [ep_study, ep_mismatch, ep_match]),
        ):
            with self.subTest(three_scheme_order=order_name):
                with self.assertRaises(BenchError) as cm_trio:
                    score_pretrained_cohort(
                        amr,
                        trio,
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=all_three_ids,
                    )
                msg_trio = str(cm_trio.exception)
                self.assertIn("'lineage'", msg_trio)
                self.assertIn("'random'", msg_trio)
                self.assertIn("'study-whole'", msg_trio)
                for ds_id in (ep_match.dataset, ep_mismatch.dataset, ep_study.dataset):
                    self.assertNotIn(ds_id, msg_trio)
                for gid in all_three_ids:
                    self.assertNotIn(gid, msg_trio)

        # 3c. Near-miss input schemes against "lineage" all stop (kills Z29, Z30).
        for near_miss in ("lineage ", " lineage", "lineage\t", "Lineage"):
            ep_near = dataclasses.replace(ep_match, split_scheme=near_miss)
            with self.subTest(near_miss_scheme=near_miss):
                with self.assertRaisesRegex(BenchError, "endpoint split_scheme mismatch") as cm_near:
                    score_pretrained_cohort(
                        amr,
                        [ep_near],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=set(ep_near.genome_ids),
                    )
                msg_near = str(cm_near.exception)
                self.assertIn("'lineage'", msg_near)
                self.assertIn(repr(near_miss), msg_near)
                self.assertNotIn(ep_near.dataset, msg_near)

        # 4. Missing/blank/non-string endpoint scheme or invalid requested scheme
        #    stops, asserting the formatted value (or fixed word) in the stop
        #    (kills Z28) and withholding any scheme holding a listed ID.
        for bad_ep_scheme, expected_tok in (
            (None, "missing"),
            ("", "''"),
            ("   ", "'   '"),
            (123, "invalid"),
        ):
            ep_bad_s = dataclasses.replace(ep_match, split_scheme=bad_ep_scheme)  # type: ignore[arg-type]
            with self.subTest(bad_ep_scheme=bad_ep_scheme):
                with self.assertRaisesRegex(BenchError, "split_scheme mismatch") as cm_bad_ep:
                    score_pretrained_cohort(
                        amr, [ep_bad_s], split_scheme="lineage", time_provenance=prov, n_resamples=40
                    )
                msg_bad_ep = str(cm_bad_ep.exception)
                self.assertIn(expected_tok, msg_bad_ep)
                if not isinstance(bad_ep_scheme, str) and bad_ep_scheme is not None:
                    self.assertNotIn(str(bad_ep_scheme), msg_bad_ep)

        for bad_req, expected_tok in (
            (None, "missing"),
            ("", "''"),
            ("   ", "'   '"),
            (" lineage ", "' lineage '"),
            (123, "invalid"),
        ):
            ep_same = dataclasses.replace(ep_match, split_scheme=bad_req)  # type: ignore[arg-type]
            with self.subTest(bad_req=bad_req):
                with self.assertRaisesRegex(BenchError, "split_scheme must be a non-empty string") as cm_bad_req:
                    score_pretrained_cohort(
                        amr, [ep_same], split_scheme=bad_req, time_provenance=prov, n_resamples=40  # type: ignore[arg-type]
                    )
                msg_bad_req = str(cm_bad_req.exception)
                self.assertIn(expected_tok, msg_bad_req)
                if not isinstance(bad_req, str) and bad_req is not None:
                    self.assertNotIn(str(bad_req), msg_bad_req)

        # Listed ID in input scheme or requested scheme is withheld behind a fixed word
        # while the clean side ('lineage') stays printed (covers multi-endpoint IDs,
        # string subclasses, escape redaction, quote-end IDs, raw-tab IDs, and independent side redaction).
        secret_id = synthetic_genome_ids(1, seed=9869, prefix="syn_sec")[0]
        ep_gid = ep_match.genome_ids[0]
        ctrl_tail = synthetic_genome_ids(1, seed=9870, prefix="ctrl")[0]
        ctrl_id = f"x05_{ctrl_tail}"
        ctrl_scheme = f"\x05_{ctrl_tail}"
        quote_tail = synthetic_genome_ids(1, seed=9873, prefix="qt")[0]
        quote_id = f"{quote_tail}'"
        tab_head = synthetic_genome_ids(1, seed=9874, prefix="tb")[0]
        tab_id = f"{tab_head}\tseg"

        class _BadReprScheme(str):
            def __repr__(self) -> str:
                raise RuntimeError(f"repr_leak:{str.__str__(self)}")

        class _SpoofReprScheme(str):
            def __repr__(self) -> str:
                return "'spoofed_scheme'"

        class _BadContainsScheme(str):
            def __contains__(self, item: object) -> bool:
                raise RuntimeError(f"contains_leak:{str.__str__(self)}")

        class _FalseContainsScheme(str):
            def __contains__(self, item: object) -> bool:
                return False

        for label, ep_scheme_val, req_scheme_val, known_arg, expected_word, hidden_id, expect_lineage in (
            ("input_known_id", f"external:{secret_id}", "lineage", {secret_id}, "redacted", secret_id, True),
            ("input_glued_id", f"scheme{secret_id}", "lineage", {secret_id}, "redacted", secret_id, True),
            ("input_non_str_id", [secret_id], "lineage", {secret_id}, "invalid", secret_id, True),
            ("input_ep_gid_no_known", f"external:{ep_gid}", "lineage", None, "redacted", ep_gid, True),
            ("input_ctrl_escape_id", ctrl_scheme, "lineage", {ctrl_id}, "redacted", ctrl_id, True),
            ("input_quote_end_id", quote_tail, "lineage", {quote_id}, "redacted", quote_id, True),
            ("input_raw_tab_id", f"external:{tab_id}", "lineage", {tab_id}, "redacted", tab_id, True),
            ("input_bad_repr_sub", _BadReprScheme(f"external:{secret_id}"), "lineage", {secret_id}, "redacted", secret_id, True),
            ("input_spoof_repr_ctrl", _SpoofReprScheme(ctrl_scheme), "lineage", {ctrl_id}, "redacted", ctrl_id, True),
            ("input_bad_contains_sub", _BadContainsScheme(f"external:{secret_id}"), "lineage", {secret_id}, "redacted", secret_id, True),
            ("input_false_contains_sub", _FalseContainsScheme(f"external:{secret_id}"), "lineage", {secret_id}, "redacted", secret_id, True),
            ("req_mismatch_known_id", "lineage", f"external:{secret_id}", {secret_id}, "redacted", secret_id, True),
            ("req_invalid_space_id", "lineage", f" {secret_id} ", {secret_id}, "redacted", secret_id, False),
            ("req_non_str_id", "lineage", [secret_id], {secret_id}, "invalid", secret_id, False),
            ("req_ep_gid_no_known", "lineage", f"external:{ep_gid}", None, "redacted", ep_gid, True),
            ("req_ctrl_escape_id", "lineage", ctrl_scheme, {ctrl_id}, "redacted", ctrl_id, True),
            ("req_ctrl_space_id", "lineage", f" {ctrl_scheme} ", {ctrl_id}, "redacted", ctrl_id, False),
            ("req_quote_end_id", "lineage", quote_tail, {quote_id}, "redacted", quote_id, True),
            ("req_raw_tab_id", "lineage", f"external:{tab_id}", {tab_id}, "redacted", tab_id, True),
            ("req_bad_repr_sub", "lineage", _BadReprScheme(f"external:{secret_id}"), {secret_id}, "redacted", secret_id, True),
            ("req_spoof_repr_ctrl", "lineage", _SpoofReprScheme(ctrl_scheme), {ctrl_id}, "redacted", ctrl_id, True),
            ("req_bad_contains_sub", "lineage", _BadContainsScheme(f"external:{secret_id}"), {secret_id}, "redacted", secret_id, True),
            ("req_false_contains_sub", "lineage", _FalseContainsScheme(f"external:{secret_id}"), {secret_id}, "redacted", secret_id, True),
        ):
            ep_id_case = dataclasses.replace(ep_match, split_scheme=ep_scheme_val)  # type: ignore[arg-type]
            with self.subTest(redacted_case=label):
                with self.assertRaises(BenchError) as cm_red:
                    score_pretrained_cohort(
                        amr,
                        [ep_id_case],
                        split_scheme=req_scheme_val,  # type: ignore[arg-type]
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_arg,
                    )
                msg_red = str(cm_red.exception)
                self.assertIn(expected_word, msg_red)
                if expect_lineage:
                    self.assertIn("'lineage'", msg_red)
                self.assertNotIn(hidden_id, msg_red)
                self.assertNotIn(ep_match.dataset, msg_red)

        # Clean string subclasses holding no listed ID print their plain repr,
        # never calling subclass __repr__ (kills E10).
        class _LeakReprCleanScheme(str):
            def __repr__(self) -> str:
                return f"'{secret_id}'"

        class _RaiseReprCleanScheme(str):
            def __repr__(self) -> str:
                raise RuntimeError("clean_repr_boom")

        for sub_name, sub_val in (
            ("leak_repr_input", _LeakReprCleanScheme("random")),
            ("raise_repr_input", _RaiseReprCleanScheme("random")),
        ):
            ep_sub_clean = dataclasses.replace(ep_match, split_scheme=sub_val)
            with self.subTest(clean_subclass_case=sub_name):
                with self.assertRaisesRegex(BenchError, "endpoint split_scheme mismatch") as cm_sub:
                    score_pretrained_cohort(
                        amr,
                        [ep_sub_clean],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids={secret_id},
                    )
                msg_sub = str(cm_sub.exception)
                self.assertIn("'lineage'", msg_sub)
                self.assertIn("'random'", msg_sub)
                self.assertNotIn(secret_id, msg_sub)
                self.assertNotIn("redacted", msg_sub)

        for sub_name, sub_req in (
            ("leak_repr_req", _LeakReprCleanScheme("random")),
            ("raise_repr_req", _RaiseReprCleanScheme("random")),
        ):
            with self.subTest(clean_subclass_case=sub_name):
                with self.assertRaisesRegex(BenchError, "endpoint split_scheme mismatch") as cm_sub:
                    score_pretrained_cohort(
                        amr,
                        [ep_match],
                        split_scheme=sub_req,
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids={secret_id},
                    )
                msg_sub = str(cm_sub.exception)
                self.assertIn("'lineage'", msg_sub)
                self.assertIn("'random'", msg_sub)
                self.assertNotIn(secret_id, msg_sub)
                self.assertNotIn("redacted", msg_sub)

        # Clean non-ASCII scheme prints its repr rather than ascii() (kills E7).
        non_ascii_scheme = "cohort_\u00e9"
        ep_non_ascii = dataclasses.replace(ep_match, split_scheme=non_ascii_scheme)
        with self.assertRaisesRegex(BenchError, "endpoint split_scheme mismatch") as cm_na:
            score_pretrained_cohort(
                amr,
                [ep_non_ascii],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=set(ep_non_ascii.genome_ids),
            )
        msg_na = str(cm_na.exception)
        self.assertIn("'lineage'", msg_na)
        self.assertIn(repr(non_ascii_scheme), msg_na)
        self.assertNotIn(ep_non_ascii.dataset, msg_na)

        # 2 endpoints with known_genome_ids=None: first endpoint's scheme holds
        # second endpoint's ID (kills N07), and mirror where second endpoint's
        # scheme holds first endpoint's ID (kills N07b).
        second_gid = ep_mismatch.genome_ids[0]
        self.assertNotIn(second_gid, ep_match.genome_ids)
        ep_first_holds_second = dataclasses.replace(ep_match, split_scheme=f"external:{second_gid}")
        ep_second_clean = dataclasses.replace(ep_mismatch, split_scheme="lineage")
        with self.assertRaisesRegex(BenchError, "endpoint split_scheme mismatch") as cm_n07:
            score_pretrained_cohort(
                amr,
                [ep_first_holds_second, ep_second_clean],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=None,
            )
        msg_n07 = str(cm_n07.exception)
        self.assertIn("'lineage'", msg_n07)
        self.assertIn("redacted", msg_n07)
        self.assertNotIn(second_gid, msg_n07)
        self.assertNotIn(ep_match.dataset, msg_n07)
        self.assertNotIn(ep_mismatch.dataset, msg_n07)

        first_gid = ep_match.genome_ids[0]
        self.assertNotIn(first_gid, ep_mismatch.genome_ids)
        ep_first_clean = dataclasses.replace(ep_match, split_scheme="lineage")
        ep_second_holds_first = dataclasses.replace(ep_mismatch, split_scheme=f"external:{first_gid}")
        with self.assertRaisesRegex(BenchError, "endpoint split_scheme mismatch") as cm_n07b:
            score_pretrained_cohort(
                amr,
                [ep_first_clean, ep_second_holds_first],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=None,
            )
        msg_n07b = str(cm_n07b.exception)
        self.assertIn("'lineage'", msg_n07b)
        self.assertIn("redacted", msg_n07b)
        self.assertNotIn(first_gid, msg_n07b)
        self.assertNotIn(ep_match.dataset, msg_n07b)
        self.assertNotIn(ep_mismatch.dataset, msg_n07b)

        # 5. Split-scheme check runs FIRST, before duplicate dataset, mixed
        #    selection_role, mixed reading, time_provenance, and in_m checks.
        ep_role_reading_inm = dataclasses.replace(
            ep_mismatch,
            dataset=ep_match.dataset,
            selection_role=SELECTION_ROLE_EVAL_ONLY,
            reading="strict_high_conf",
            in_m=False,
        )
        bad_provs = (
            {"label": "prospective"},
            {"label": TIME_PROVENANCE_RETRO_SAME_DB, "is_bvbrc_insertion_time_split": True},
            {
                "label": TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
                "fold_cutoff_date": "2023-01-01",
                "training_labels_max_date": "2022-12-31",
                "software_release_date": "2022-01-01",
            },
        )
        for bad_prov in bad_provs:
            with self.subTest(first_check_prov=bad_prov["label"]):
                with self.assertRaisesRegex(BenchError, "endpoint split_scheme mismatch") as cm_first:
                    score_pretrained_cohort(
                        amr,
                        [ep_match, ep_role_reading_inm],
                        split_scheme="lineage",
                        time_provenance=bad_prov,
                        n_resamples=40,
                    )
                self.assertIn("lineage", str(cm_first.exception))
                self.assertIn("random", str(cm_first.exception))
                self.assertNotIn(ep_match.dataset, str(cm_first.exception))

    def test_trainable_cohort_split_scheme_validation(self):
        """score_trainable_cohort checks every run's split_scheme first,
        refusing 1 mismatched run, a missing run scheme, or a 2-scheme mix
        (naming both schemes and no ID), while scoring matching random,
        lineage, fold-file, and external:<name> cohorts."""
        xgb = load_adapter("xgboost")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        base_fold = {
            "fold": 0, "n": 60, "tp": 28, "fp": 2, "tn": 28, "fn": 2,
            "no_call_r": 0, "no_call_s": 0, "i_r": 0, "i_s": 0,
            "failure_r": 0, "failure_s": 0,
        }

        def _make_tr_run(
            dataset: str,
            species_slug: str,
            drug: str,
            scheme: object,
            *,
            role: str = SELECTION_ROLE_INTERNAL_CV,
            in_m: bool = False,
            include_scheme: bool = True,
        ) -> dict[str, object]:
            run: dict[str, object] = {
                "tool": "xgboost",
                "dataset": dataset,
                "species_slug": species_slug,
                "canonical_drug": drug,
                "selection_role": role,
                "support_tier": TIER_SUPPORTED_PRIMARY,
                "in_m": in_m,
                "folds": [base_fold],
            }
            if include_scheme:
                run["split_scheme"] = scheme
            if in_m:
                run["folds_without_i_records"] = [dict(base_fold, n=56, tp=26, tn=26)]
                run["m_dropped_counts"] = {"dropped_r": 2, "dropped_s": 2, "dropped_n": 4}
            return run

        # 1. Matching cohorts score cleanly across random, lineage, fold-file
        #    schemes (study-whole and time), and external:<name>.
        matching_cases = (
            ("random", SELECTION_ROLE_INTERNAL_CV, prov),
            ("lineage", SELECTION_ROLE_INTERNAL_CV, prov),
            ("study-whole", SELECTION_ROLE_INTERNAL_CV, prov),
            ("time", SELECTION_ROLE_INTERNAL_CV, prov),
            ("external:synth_ext_mtb", SELECTION_ROLE_EVAL_ONLY, {"label": TIME_PROVENANCE_EXTERNAL_RETRO}),
        )
        for scheme, role, case_prov in matching_cases:
            with self.subTest(matching_scheme=scheme):
                r_a = _make_tr_run(
                    "escherichia_coli__ciprofloxacin",
                    "escherichia_coli",
                    "ciprofloxacin",
                    scheme,
                    role=role,
                    in_m=True,
                )
                r_b = _make_tr_run(
                    "mycobacterium_tuberculosis__rifampin",
                    "mycobacterium_tuberculosis",
                    "rifampin",
                    scheme,
                    role=role,
                    in_m=False,
                )
                doc = score_trainable_cohort(
                    xgb,
                    [r_a, r_b],
                    split_scheme=scheme,
                    time_provenance=case_prov,
                    n_resamples=40,
                )
                self.assertEqual(doc["split_scheme"], scheme)
                self.assertEqual(doc["time_provenance"]["split_scheme"], scheme)
                self.assertEqual(len(doc["endpoints"]), 2)

        # 2. Single mismatched run stops, naming both schemes and no ID
        #    (kills SS2).
        r_random = _make_tr_run(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            "random",
        )
        known_ids = set(synthetic_genome_ids(10, seed=9871, prefix="syn_tr"))
        with self.assertRaises(BenchError) as cm_single:
            score_trainable_cohort(
                xgb,
                [r_random],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids,
            )
        msg_single = str(cm_single.exception)
        self.assertIn("lineage", msg_single)
        self.assertIn("random", msg_single)
        self.assertNotIn(r_random["dataset"], msg_single)
        for gid in known_ids:
            self.assertNotIn(gid, msg_single)

        # 3. 2-scheme mix stops in both input orders (matching run first both
        #    positionally and alphabetically -> kills SS2, SS3).
        r_match = _make_tr_run(
            "escherichia_coli__ciprofloxacin",
            "escherichia_coli",
            "ciprofloxacin",
            "lineage",
            in_m=True,
        )
        r_mismatch = _make_tr_run(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            "random",
            in_m=False,
        )
        self.assertLess(str(r_match["dataset"]), str(r_mismatch["dataset"]))
        for order_name, pair in (
            ("match_first", [r_match, r_mismatch]),
            ("mismatch_first", [r_mismatch, r_match]),
        ):
            with self.subTest(order=order_name):
                with self.assertRaises(BenchError) as cm_mix:
                    score_trainable_cohort(
                        xgb,
                        pair,
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                msg_mix = str(cm_mix.exception)
                self.assertIn("lineage", msg_mix)
                self.assertIn("random", msg_mix)
                self.assertNotIn(str(r_match["dataset"]), msg_mix)
                self.assertNotIn(str(r_mismatch["dataset"]), msg_mix)
                for gid in known_ids:
                    self.assertNotIn(gid, msg_mix)

        # 3b. 3-scheme cohort (2 wrong schemes) reports BOTH wrong schemes and
        #     no ID in either input order (kills Z26).
        r_study = _make_tr_run(
            "staphylococcus_aureus__erythromycin",
            "staphylococcus_aureus",
            "erythromycin",
            "study-whole",
            in_m=False,
        )
        for order_name, trio in (
            ("forward", [r_match, r_mismatch, r_study]),
            ("reversed", [r_study, r_mismatch, r_match]),
        ):
            with self.subTest(three_scheme_order=order_name):
                with self.assertRaises(BenchError) as cm_trio:
                    score_trainable_cohort(
                        xgb,
                        trio,
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                msg_trio = str(cm_trio.exception)
                self.assertIn("'lineage'", msg_trio)
                self.assertIn("'random'", msg_trio)
                self.assertIn("'study-whole'", msg_trio)
                for ds_id in (str(r_match["dataset"]), str(r_mismatch["dataset"]), str(r_study["dataset"])):
                    self.assertNotIn(ds_id, msg_trio)
                for gid in known_ids:
                    self.assertNotIn(gid, msg_trio)

        # 3c. Near-miss input schemes against "lineage" all stop (kills Z31, Z32).
        for near_miss in ("lineage ", " lineage", "lineage\t", "Lineage"):
            r_near = _make_tr_run(
                "mycobacterium_tuberculosis__rifampin",
                "mycobacterium_tuberculosis",
                "rifampin",
                near_miss,
            )
            with self.subTest(near_miss_scheme=near_miss):
                with self.assertRaisesRegex(BenchError, "trainable run split_scheme mismatch") as cm_near:
                    score_trainable_cohort(
                        xgb,
                        [r_near],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                msg_near = str(cm_near.exception)
                self.assertIn("'lineage'", msg_near)
                self.assertIn(repr(near_miss), msg_near)
                self.assertNotIn(str(r_near["dataset"]), msg_near)

        # 4. Missing, None, blank, or non-string run split_scheme stops alone
        #    and as the second run in a cohort (kills SS2, SS3, SS4).
        r_absent = _make_tr_run(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            None,
            include_scheme=False,
        )
        r_none = _make_tr_run(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            None,
            include_scheme=True,
        )
        for case_name, bad_runs in (
            ("absent_single", [r_absent]),
            ("absent_second", [r_match, r_absent]),
            ("none_single", [r_none]),
            ("none_second", [r_match, r_none]),
        ):
            with self.subTest(missing_case=case_name):
                with self.assertRaises(BenchError) as cm_miss:
                    score_trainable_cohort(
                        xgb,
                        bad_runs,
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                msg_miss = str(cm_miss.exception)
                self.assertIn("lineage", msg_miss)
                self.assertIn("missing", msg_miss)
                self.assertNotIn(str(r_match["dataset"]), msg_miss)
                self.assertNotIn(str(r_absent["dataset"]), msg_miss)
                for gid in known_ids:
                    self.assertNotIn(gid, msg_miss)

        for bad_val, expected_tok in (("", "''"), ("   ", "'   '"), (123, "invalid")):
            r_bad_val = _make_tr_run(
                "mycobacterium_tuberculosis__rifampin",
                "mycobacterium_tuberculosis",
                "rifampin",
                bad_val,
            )
            with self.subTest(bad_run_scheme=bad_val):
                with self.assertRaisesRegex(BenchError, "split_scheme mismatch") as cm_bad_val:
                    score_trainable_cohort(
                        xgb, [r_bad_val], split_scheme="lineage", time_provenance=prov, n_resamples=40
                    )
                msg_bad_val = str(cm_bad_val.exception)
                self.assertIn(expected_tok, msg_bad_val)
                if not isinstance(bad_val, str):
                    self.assertNotIn(str(bad_val), msg_bad_val)

        for bad_req, expected_tok in (
            (None, "missing"),
            ("", "''"),
            ("   ", "'   '"),
            (" lineage ", "' lineage '"),
            (123, "invalid"),
        ):
            r_same = _make_tr_run(
                "mycobacterium_tuberculosis__rifampin",
                "mycobacterium_tuberculosis",
                "rifampin",
                bad_req,
            )
            with self.subTest(bad_req=bad_req):
                with self.assertRaisesRegex(BenchError, "split_scheme must be a non-empty string") as cm_bad_req:
                    score_trainable_cohort(
                        xgb, [r_same], split_scheme=bad_req, time_provenance=prov, n_resamples=40  # type: ignore[arg-type]
                    )
                msg_bad_req = str(cm_bad_req.exception)
                self.assertIn(expected_tok, msg_bad_req)
                if not isinstance(bad_req, str) and bad_req is not None:
                    self.assertNotIn(str(bad_req), msg_bad_req)

        # Listed ID in input run scheme or requested scheme is withheld behind a fixed word
        # while the clean side ('lineage') stays printed (covers string subclasses,
        # escape redaction, quote-end IDs, raw-tab IDs, and independent side redaction).
        tr_secret_id = sorted(known_ids)[0]
        tr_ctrl_tail = synthetic_genome_ids(1, seed=9872, prefix="tctrl")[0]
        tr_ctrl_id = f"x05_{tr_ctrl_tail}"
        tr_ctrl_scheme = f"\x05_{tr_ctrl_tail}"
        tr_quote_tail = synthetic_genome_ids(1, seed=9875, prefix="tqt")[0]
        tr_quote_id = f"{tr_quote_tail}'"
        tr_tab_head = synthetic_genome_ids(1, seed=9876, prefix="ttb")[0]
        tr_tab_id = f"{tr_tab_head}\tseg"

        class _TrBadReprScheme(str):
            def __repr__(self) -> str:
                raise RuntimeError(f"repr_leak:{str.__str__(self)}")

        class _TrSpoofReprScheme(str):
            def __repr__(self) -> str:
                return "'spoofed_scheme'"

        class _TrBadContainsScheme(str):
            def __contains__(self, item: object) -> bool:
                raise RuntimeError(f"contains_leak:{str.__str__(self)}")

        class _TrFalseContainsScheme(str):
            def __contains__(self, item: object) -> bool:
                return False

        for label, run_scheme_val, req_scheme_val, ids_arg, expected_word, hidden_id, expect_lineage in (
            ("input_known_id", f"external:{tr_secret_id}", "lineage", known_ids, "redacted", tr_secret_id, True),
            ("input_glued_id", f"scheme{tr_secret_id}", "lineage", known_ids, "redacted", tr_secret_id, True),
            ("input_non_str_id", [tr_secret_id], "lineage", known_ids, "invalid", tr_secret_id, True),
            ("input_ctrl_escape_id", tr_ctrl_scheme, "lineage", {tr_ctrl_id}, "redacted", tr_ctrl_id, True),
            ("input_quote_end_id", tr_quote_tail, "lineage", {tr_quote_id}, "redacted", tr_quote_id, True),
            ("input_raw_tab_id", f"external:{tr_tab_id}", "lineage", {tr_tab_id}, "redacted", tr_tab_id, True),
            ("input_bad_repr_sub", _TrBadReprScheme(f"external:{tr_secret_id}"), "lineage", known_ids, "redacted", tr_secret_id, True),
            ("input_spoof_repr_ctrl", _TrSpoofReprScheme(tr_ctrl_scheme), "lineage", {tr_ctrl_id}, "redacted", tr_ctrl_id, True),
            ("input_bad_contains_sub", _TrBadContainsScheme(f"external:{tr_secret_id}"), "lineage", known_ids, "redacted", tr_secret_id, True),
            ("input_false_contains_sub", _TrFalseContainsScheme(f"external:{tr_secret_id}"), "lineage", known_ids, "redacted", tr_secret_id, True),
            ("req_mismatch_known_id", "lineage", f"external:{tr_secret_id}", known_ids, "redacted", tr_secret_id, True),
            ("req_invalid_space_id", "lineage", f" {tr_secret_id} ", known_ids, "redacted", tr_secret_id, False),
            ("req_non_str_id", "lineage", [tr_secret_id], known_ids, "invalid", tr_secret_id, False),
            ("req_ctrl_escape_id", "lineage", tr_ctrl_scheme, {tr_ctrl_id}, "redacted", tr_ctrl_id, True),
            ("req_ctrl_space_id", "lineage", f" {tr_ctrl_scheme} ", {tr_ctrl_id}, "redacted", tr_ctrl_id, False),
            ("req_quote_end_id", "lineage", tr_quote_tail, {tr_quote_id}, "redacted", tr_quote_id, True),
            ("req_raw_tab_id", "lineage", f"external:{tr_tab_id}", {tr_tab_id}, "redacted", tr_tab_id, True),
            ("req_bad_repr_sub", "lineage", _TrBadReprScheme(f"external:{tr_secret_id}"), known_ids, "redacted", tr_secret_id, True),
            ("req_spoof_repr_ctrl", "lineage", _TrSpoofReprScheme(tr_ctrl_scheme), {tr_ctrl_id}, "redacted", tr_ctrl_id, True),
            ("req_bad_contains_sub", "lineage", _TrBadContainsScheme(f"external:{tr_secret_id}"), known_ids, "redacted", tr_secret_id, True),
            ("req_false_contains_sub", "lineage", _TrFalseContainsScheme(f"external:{tr_secret_id}"), known_ids, "redacted", tr_secret_id, True),
        ):
            r_id_case = _make_tr_run(
                "mycobacterium_tuberculosis__rifampin",
                "mycobacterium_tuberculosis",
                "rifampin",
                run_scheme_val,
            )
            with self.subTest(redacted_case=label):
                with self.assertRaises(BenchError) as cm_red:
                    score_trainable_cohort(
                        xgb,
                        [r_id_case],
                        split_scheme=req_scheme_val,  # type: ignore[arg-type]
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=ids_arg,
                    )
                msg_red = str(cm_red.exception)
                self.assertIn(expected_word, msg_red)
                if expect_lineage:
                    self.assertIn("'lineage'", msg_red)
                self.assertNotIn(hidden_id, msg_red)
                self.assertNotIn(str(r_id_case["dataset"]), msg_red)

        # Clean string subclasses holding no listed ID print their plain repr,
        # never calling subclass __repr__ (kills E10).
        class _TrLeakReprCleanScheme(str):
            def __repr__(self) -> str:
                return f"'{tr_secret_id}'"

        class _TrRaiseReprCleanScheme(str):
            def __repr__(self) -> str:
                raise RuntimeError("clean_repr_boom")

        for sub_name, sub_val in (
            ("leak_repr_input", _TrLeakReprCleanScheme("random")),
            ("raise_repr_input", _TrRaiseReprCleanScheme("random")),
        ):
            r_sub_clean = _make_tr_run(
                "mycobacterium_tuberculosis__rifampin",
                "mycobacterium_tuberculosis",
                "rifampin",
                sub_val,
            )
            with self.subTest(clean_subclass_case=sub_name):
                with self.assertRaisesRegex(BenchError, "trainable run split_scheme mismatch") as cm_sub:
                    score_trainable_cohort(
                        xgb,
                        [r_sub_clean],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                msg_sub = str(cm_sub.exception)
                self.assertIn("'lineage'", msg_sub)
                self.assertIn("'random'", msg_sub)
                self.assertNotIn(tr_secret_id, msg_sub)
                self.assertNotIn("redacted", msg_sub)

        for sub_name, sub_req in (
            ("leak_repr_req", _TrLeakReprCleanScheme("random")),
            ("raise_repr_req", _TrRaiseReprCleanScheme("random")),
        ):
            with self.subTest(clean_subclass_case=sub_name):
                with self.assertRaisesRegex(BenchError, "trainable run split_scheme mismatch") as cm_sub:
                    score_trainable_cohort(
                        xgb,
                        [r_match],
                        split_scheme=sub_req,
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                msg_sub = str(cm_sub.exception)
                self.assertIn("'lineage'", msg_sub)
                self.assertIn("'random'", msg_sub)
                self.assertNotIn(tr_secret_id, msg_sub)
                self.assertNotIn("redacted", msg_sub)

        # Clean non-ASCII scheme prints its repr rather than ascii() (kills E7).
        tr_non_ascii_scheme = "cohort_\u00e9"
        r_non_ascii = _make_tr_run(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            tr_non_ascii_scheme,
        )
        with self.assertRaisesRegex(BenchError, "trainable run split_scheme mismatch") as cm_na:
            score_trainable_cohort(
                xgb,
                [r_non_ascii],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids,
            )
        msg_na = str(cm_na.exception)
        self.assertIn("'lineage'", msg_na)
        self.assertIn(repr(tr_non_ascii_scheme), msg_na)
        self.assertNotIn(str(r_non_ascii["dataset"]), msg_na)

        # MappingProxyType run with matching scheme stops with missing (kills D3, D3b, D3c),
        # while a dict subclass run with matching scheme scores (kills D4).
        mapping_proxy_type = type(dict.__dict__)
        r_proxy = mapping_proxy_type(r_match)
        with self.assertRaisesRegex(BenchError, "trainable run split_scheme mismatch") as cm_proxy:
            score_trainable_cohort(
                xgb,
                [r_proxy],  # type: ignore[list-item]
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids,
            )
        msg_proxy = str(cm_proxy.exception)
        self.assertIn("'lineage'", msg_proxy)
        self.assertIn("missing", msg_proxy)
        self.assertNotIn(str(r_match["dataset"]), msg_proxy)

        class _DictRunSubclass(dict):
            pass

        r_dict_sub = _DictRunSubclass(r_match)
        doc_sub = score_trainable_cohort(
            xgb,
            [r_dict_sub],
            split_scheme="lineage",
            time_provenance=prov,
            n_resamples=40,
            known_genome_ids=known_ids,
        )
        self.assertEqual(doc_sub["split_scheme"], "lineage")
        self.assertEqual(len(doc_sub["endpoints"]), 1)

        # A dict subclass whose scheme reads give "lineage" first and None after is read once, as stored, so the
        # check never crashes: a stored "random" stops naming it, and a stored "lineage" scores.
        class _FlipSchemeRun(dict):
            def __getitem__(self, key):
                if key != "split_scheme":
                    return dict.__getitem__(self, key)
                self.scheme_reads = getattr(self, "scheme_reads", 0) + 1
                return "lineage" if self.scheme_reads == 1 else None

        with self.subTest(flip_scheme_run="stored random"):
            with self.assertRaises(BenchError) as cm_flip:
                score_trainable_cohort(
                    xgb,
                    [_FlipSchemeRun(r_match, split_scheme="random")],
                    split_scheme="lineage",
                    time_provenance=prov,
                    n_resamples=40,
                    known_genome_ids=known_ids,
                )
            self.assertEqual(
                str(cm_flip.exception), "trainable run split_scheme mismatch: requested 'lineage', got 'random'"
            )
        with self.subTest(flip_scheme_run="stored lineage"):
            doc_flip = score_trainable_cohort(
                xgb,
                [_FlipSchemeRun(r_match)],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids,
            )
            self.assertEqual(canonical_json_bytes(doc_flip), canonical_json_bytes(doc_sub))

        # A trainable run that is a list stops with BenchError (kills N13).
        for list_case_name, bad_list_runs in (
            ("empty_list_single", [[]]),
            ("key_list_single", [["split_scheme"]]),
            ("empty_list_second", [r_match, []]),
        ):
            with self.subTest(list_run_case=list_case_name):
                with self.assertRaisesRegex(BenchError, "trainable run split_scheme mismatch") as cm_list:
                    score_trainable_cohort(
                        xgb,
                        bad_list_runs,  # type: ignore[arg-type]
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                msg_list = str(cm_list.exception)
                self.assertIn("'lineage'", msg_list)
                self.assertIn("missing", msg_list)
                self.assertNotIn(str(r_match["dataset"]), msg_list)
                for gid in known_ids:
                    self.assertNotIn(gid, msg_list)

        # 5. Split-scheme check runs FIRST, before duplicate dataset, mixed
        #    selection_role, time_provenance, and in_m checks.
        r_conflict_mismatch = _make_tr_run(
            str(r_match["dataset"]),
            "escherichia_coli",
            "ciprofloxacin",
            "random",
            role=SELECTION_ROLE_EVAL_ONLY,
            in_m=False,
        )
        r_conflict_missing = _make_tr_run(
            str(r_match["dataset"]),
            "escherichia_coli",
            "ciprofloxacin",
            None,
            role=SELECTION_ROLE_EVAL_ONLY,
            in_m=False,
            include_scheme=False,
        )
        bad_provs = (
            {"label": "prospective"},
            {"label": TIME_PROVENANCE_RETRO_SAME_DB, "is_bvbrc_insertion_time_split": True},
            {
                "label": TIME_PROVENANCE_PINS_BEFORE_CUTOFF,
                "fold_cutoff_date": "2023-01-01",
                "training_labels_max_date": "2022-12-31",
                "software_release_date": "2022-01-01",
            },
        )
        for bad_run_kind, bad_r, expected_tok in (
            ("mismatch", r_conflict_mismatch, "random"),
            ("missing", r_conflict_missing, "missing"),
        ):
            for bad_prov in bad_provs:
                with self.subTest(first_check=bad_run_kind, prov=bad_prov["label"]):
                    with self.assertRaisesRegex(
                        BenchError, "trainable run split_scheme mismatch"
                    ) as cm_first:
                        score_trainable_cohort(
                            xgb,
                            [r_match, bad_r],
                            split_scheme="lineage",
                            time_provenance=bad_prov,
                            n_resamples=40,
                        )
                    self.assertIn("lineage", str(cm_first.exception))
                    self.assertIn(expected_tok, str(cm_first.exception))
                    self.assertNotIn(str(r_match["dataset"]), str(cm_first.exception))

    def test_cohort_scorers_enforce_adapter_mode_and_trainable_run_tool(self):
        """Both cohort scorers enforce adapter.mode (printing adapter tool and mode),
        and score_trainable_cohort checks every run's 'tool' right after split_scheme,
        printing only the failing run count and adapter.tool (never a run's tool value)."""
        tb = load_adapter("tbprofiler")
        xgb = load_adapter("xgboost")
        enet = load_adapter("elasticnet")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        base_fold = {
            "fold": 0, "n": 60, "tp": 28, "fp": 2, "tn": 28, "fn": 2,
            "no_call_r": 0, "no_call_s": 0, "i_r": 0, "i_s": 0,
            "failure_r": 0, "failure_s": 0,
        }

        def _make_tool_run(
            dataset: str,
            species_slug: str,
            drug: str,
            *,
            tool: object = "xgboost",
            include_tool: bool = True,
            scheme: str = "lineage",
            role: str = SELECTION_ROLE_INTERNAL_CV,
            in_m: bool = False,
        ) -> dict[str, object]:
            run: dict[str, object] = {
                "dataset": dataset,
                "species_slug": species_slug,
                "canonical_drug": drug,
                "split_scheme": scheme,
                "selection_role": role,
                "support_tier": TIER_SUPPORTED_PRIMARY,
                "in_m": in_m,
                "folds": [base_fold],
            }
            if include_tool:
                run["tool"] = tool
            if in_m:
                run["folds_without_i_records"] = [dict(base_fold, n=56, tp=26, tn=26)]
                run["m_dropped_counts"] = {"dropped_r": 2, "dropped_s": 2, "dropped_n": 4}
            return run

        ep = _make_endpoint(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            TIER_SUPPORTED_PRIMARY,
            id_seed=9881,
            split_scheme="lineage",
            reading="who_assoc",
            in_m=False,
        )
        r_xgb_a = _make_tool_run(
            "escherichia_coli__ciprofloxacin",
            "escherichia_coli",
            "ciprofloxacin",
            tool="xgboost",
            in_m=True,
        )
        r_xgb_b = _make_tool_run(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            tool="xgboost",
            in_m=False,
        )
        self.assertLess(str(r_xgb_a["dataset"]), str(r_xgb_b["dataset"]))
        known_ids = set(synthetic_genome_ids(8, seed=9882, prefix="syn_tl"))

        # 1. Pretrained scorer refuses every registry trainable adapter and a hybrid adapter,
        #    asserting the exact stop text (kills T7, K29, K31), and runs mode before scheme (kills K33).
        all_adapters = load_all_adapters(include_no_executor=True)
        registry_trainable = [a for a in all_adapters.values() if a.mode == MODE_TRAINABLE]
        registry_pretrained = [a for a in all_adapters.values() if a.mode == MODE_PRETRAINED]
        self.assertGreaterEqual(len(registry_trainable), 4)
        self.assertGreaterEqual(len(registry_pretrained), 7)

        tb_hybrid = dataclasses.replace(tb, manifest={**tb.manifest, "mode": "hybrid"})
        for bad_pre_adapter in (*registry_trainable, tb_hybrid):
            with self.subTest(wrong_pretrained_adapter=bad_pre_adapter.tool, mode=bad_pre_adapter.mode):
                with self.assertRaises(BenchError) as cm_pre_mode:
                    score_pretrained_cohort(
                        bad_pre_adapter,
                        [ep],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=set(ep.genome_ids),
                    )
                self.assertEqual(
                    str(cm_pre_mode.exception),
                    f"{bad_pre_adapter.tool}: expected 'pretrained' adapter, got mode {bad_pre_adapter.mode!r}",
                )

        with self.assertRaises(BenchError) as cm_pre_mode_order:
            score_pretrained_cohort(
                xgb,
                [ep],
                split_scheme="random",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=set(ep.genome_ids),
            )
        self.assertEqual(
            str(cm_pre_mode_order.exception),
            "xgboost: expected 'pretrained' adapter, got mode 'trainable'",
        )

        # 2. Trainable scorer refuses every registry pretrained adapter and a hybrid adapter,
        #    asserting the exact stop text (kills T6, K30, K32), and runs mode before scheme (kills K34).
        xgb_hybrid = dataclasses.replace(xgb, manifest={**xgb.manifest, "mode": "hybrid"})
        for bad_tr_adapter in (*registry_pretrained, xgb_hybrid):
            with self.subTest(wrong_trainable_adapter=bad_tr_adapter.tool, mode=bad_tr_adapter.mode):
                with self.assertRaises(BenchError) as cm_tr_mode:
                    score_trainable_cohort(
                        bad_tr_adapter,
                        [r_xgb_a],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                self.assertEqual(
                    str(cm_tr_mode.exception),
                    f"{bad_tr_adapter.tool}: expected 'trainable' adapter, got mode {bad_tr_adapter.mode!r}",
                )

        with self.assertRaises(BenchError) as cm_tr_mode_order:
            score_trainable_cohort(
                tb,
                [r_xgb_a],
                split_scheme="random",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids,
            )
        self.assertEqual(
            str(cm_tr_mode_order.exception),
            "tbprofiler: expected 'trainable' adapter, got mode 'pretrained'",
        )

        # 3. Matching tool runs score cleanly across both xgboost and elasticnet.
        doc_xgb = score_trainable_cohort(
            xgb, [r_xgb_a, r_xgb_b], split_scheme="lineage", time_provenance=prov, n_resamples=40
        )
        self.assertEqual(doc_xgb["tool"], "xgboost")
        self.assertEqual(len(doc_xgb["endpoints"]), 2)

        r_enet_a = _make_tool_run(
            "escherichia_coli__ciprofloxacin",
            "escherichia_coli",
            "ciprofloxacin",
            tool="elasticnet",
            in_m=True,
        )
        r_enet_b = _make_tool_run(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            tool="elasticnet",
            in_m=False,
        )
        doc_enet = score_trainable_cohort(
            enet, [r_enet_a, r_enet_b], split_scheme="lineage", time_provenance=prov, n_resamples=40
        )
        self.assertEqual(doc_enet["tool"], "elasticnet")
        self.assertEqual(len(doc_enet["endpoints"]), 2)

        # 4. Elastic net run under xgboost adapter stops with exact text (kills T1, T5, K17, K19).
        with self.assertRaises(BenchError) as cm_enet:
            score_trainable_cohort(
                xgb,
                [r_enet_b],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids,
            )
        self.assertEqual(
            str(cm_enet.exception),
            "trainable run tool mismatch: 1 run(s) do not match adapter tool 'xgboost'",
        )

        # 5. Missing tool key, non-string tool values (including bytes and integer),
        #    and lying dict subclasses each stop with the tool stop (kills T1, T3, T5, K07, K35).
        r_no_tool = _make_tool_run(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            include_tool=False,
        )
        for case_name, bad_runs in (
            ("no_tool_single", [r_no_tool]),
            ("no_tool_second", [r_xgb_a, r_no_tool]),
        ):
            with self.subTest(missing_tool=case_name):
                with self.assertRaises(BenchError) as cm_nt:
                    score_trainable_cohort(
                        xgb, bad_runs, split_scheme="lineage", time_provenance=prov, n_resamples=40
                    )
                self.assertEqual(
                    str(cm_nt.exception),
                    "trainable run tool mismatch: 1 run(s) do not match adapter tool 'xgboost'",
                )

        for bad_tool_val in (42, b"xgboost", None, True, ["xgboost"]):
            r_bad_type = _make_tool_run(
                "mycobacterium_tuberculosis__rifampin",
                "mycobacterium_tuberculosis",
                "rifampin",
                tool=bad_tool_val,
            )
            with self.subTest(non_str_tool=bad_tool_val):
                with self.assertRaises(BenchError) as cm_bt:
                    score_trainable_cohort(
                        xgb, [r_bad_type], split_scheme="lineage", time_provenance=prov, n_resamples=40
                    )
                self.assertEqual(
                    str(cm_bt.exception),
                    "trainable run tool mismatch: 1 run(s) do not match adapter tool 'xgboost'",
                )

        class _SecondReadIntToolDict(dict):
            def __init__(self, *args: object, **kwargs: object) -> None:
                super().__init__(*args, **kwargs)
                self._tool_reads = 0

            def __getitem__(self, key: object) -> object:
                if key == "tool":
                    self._tool_reads += 1
                    if self._tool_reads == 1:
                        return "xgboost"
                    return 42
                return super().__getitem__(key)

            def get(self, key: object, default: object = None) -> object:
                if key == "tool":
                    return self[key]
                return super().get(key, default)

        class _FakeContainsToolDict(dict):
            def __contains__(self, key: object) -> bool:
                if key == "tool":
                    return True
                return super().__contains__(key)

        r_int_tool_base = _make_tool_run(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            tool=42,
        )
        for dict_label, lying_dict_run in (
            ("second_read_int", _SecondReadIntToolDict(r_int_tool_base)),
            ("fake_contains_no_key", _FakeContainsToolDict(r_no_tool)),
        ):
            with self.subTest(lying_tool_dict=dict_label):
                with self.assertRaises(BenchError) as cm_ld:
                    score_trainable_cohort(
                        xgb,
                        [lying_dict_run],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                    )
                self.assertEqual(
                    str(cm_ld.exception),
                    "trainable run tool mismatch: 1 run(s) do not match adapter tool 'xgboost'",
                )

        # 6. 2 runs where only the second has a wrong tool (and 3 runs where 2 fail)
        #    stop with the exact failing count and no run tool leaked (kills T2, T5).
        with self.assertRaisesRegex(BenchError, "trainable run tool mismatch") as cm_second:
            score_trainable_cohort(
                xgb,
                [r_xgb_a, r_enet_b],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids,
            )
        msg_second = str(cm_second.exception)
        self.assertIn("1 run(s)", msg_second)
        self.assertIn("'xgboost'", msg_second)
        self.assertNotIn("elasticnet", msg_second)

        r_bad_third = _make_tool_run(
            "staphylococcus_aureus__erythromycin",
            "staphylococcus_aureus",
            "erythromycin",
            include_tool=False,
        )
        with self.assertRaisesRegex(BenchError, "trainable run tool mismatch") as cm_two_bad:
            score_trainable_cohort(
                xgb,
                [r_xgb_a, r_enet_b, r_bad_third],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids,
            )
        msg_two_bad = str(cm_two_bad.exception)
        self.assertIn("2 run(s)", msg_two_bad)
        self.assertIn("'xgboost'", msg_two_bad)
        self.assertNotIn("elasticnet", msg_two_bad)

        # 7. Near-miss tool strings (whitespace or case) and a lying str subclass
        #    each stop without echoing the run tool (kills T4, T5, K09).
        class _LyingToolStr(str):
            def __ne__(self, other: object) -> bool:
                return False

            def __eq__(self, other: object) -> bool:
                return True

            def __str__(self) -> str:
                return "xgboost"

        for bad_near_tool in (
            "",
            "xgboost ",
            " xgboost",
            "xgboost\t",
            "xgboost\u00a0",
            "XGBoost",
            "Xgboost",
            _LyingToolStr("elasticnet"),
        ):
            r_near_tool = _make_tool_run(
                "mycobacterium_tuberculosis__rifampin",
                "mycobacterium_tuberculosis",
                "rifampin",
                tool=bad_near_tool,
            )
            with self.subTest(near_tool=bad_near_tool):
                with self.assertRaisesRegex(BenchError, "trainable run tool mismatch") as cm_near_t:
                    score_trainable_cohort(
                        xgb, [r_near_tool], split_scheme="lineage", time_provenance=prov, n_resamples=40
                    )
                msg_near_t = str(cm_near_t.exception)
                self.assertIn("1 run(s)", msg_near_t)
                self.assertIn("'xgboost'", msg_near_t)
                if str.__str__(bad_near_tool):
                    self.assertNotIn(str.__str__(bad_near_tool), msg_near_t)
                else:
                    self.assertNotIn("''", msg_near_t)

        # 8. Listed genome ID as run tool stops with zero listed ID in message (kills T5).
        secret_id = sorted(known_ids)[0]
        for id_label, id_tool in (
            ("bare_id", secret_id),
            ("prefixed_id", f"tool:{secret_id}"),
        ):
            r_id_tool = _make_tool_run(
                "mycobacterium_tuberculosis__rifampin",
                "mycobacterium_tuberculosis",
                "rifampin",
                tool=id_tool,
            )
            with self.subTest(id_tool_case=id_label):
                with self.assertRaisesRegex(BenchError, "trainable run tool mismatch") as cm_id_t:
                    score_trainable_cohort(
                        xgb,
                        [r_id_tool],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                msg_id_t = str(cm_id_t.exception)
                self.assertIn("1 run(s)", msg_id_t)
                self.assertIn("'xgboost'", msg_id_t)
                self.assertNotIn(secret_id, msg_id_t)

        # 9. Order: scheme check runs before tool check, and tool check runs before
        #    duplicate-dataset, mixed-role, provenance, and in_m checks.
        r_wrong_scheme_and_tool = _make_tool_run(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            tool="elasticnet",
            scheme="random",
        )
        with self.assertRaisesRegex(BenchError, "trainable run split_scheme mismatch"):
            score_trainable_cohort(
                xgb,
                [r_wrong_scheme_and_tool],
                split_scheme="lineage",
                time_provenance={"label": "prospective"},
                n_resamples=40,
            )

        r_dup_role_inm_wrong_tool = _make_tool_run(
            str(r_xgb_a["dataset"]),
            "escherichia_coli",
            "ciprofloxacin",
            tool="elasticnet",
            scheme="lineage",
            role=SELECTION_ROLE_EVAL_ONLY,
            in_m=False,
        )
        with self.assertRaisesRegex(BenchError, "trainable run tool mismatch") as cm_order:
            score_trainable_cohort(
                xgb,
                [r_xgb_a, r_dup_role_inm_wrong_tool],
                split_scheme="lineage",
                time_provenance={"label": "prospective"},
                n_resamples=40,
            )
        self.assertIn("1 run(s)", str(cm_order.exception))
        self.assertIn("'xgboost'", str(cm_order.exception))
        self.assertNotIn("elasticnet", str(cm_order.exception))

    def test_pretrained_cohort_enforces_endpoint_tool(self):
        """All 3 pretrained projections record adapter.tool on ProjectedEndpoint, and
        score_pretrained_cohort requires every endpoint's tool to satisfy
        type(e.tool) is str and e.tool == adapter.tool right after split_scheme,
        printing only the failing endpoint count and adapter.tool
        (kills E1, E2, E3, E4, E5, E6, E7a, E7b, E7c)."""
        tb = load_adapter("tbprofiler")
        myk = load_adapter("mykrobe")
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}

        # 1. All 3 projections record adapter.tool and score under that adapter
        #    (kills E7a, E7b, E7c).
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            _, meta_rif, _ = build_synthetic_export(
                tdir,
                species_slug="mycobacterium_tuberculosis",
                antibiotic="rifampin",
                n_samples=60,
                seed=9891,
            )
            recs = [
                {
                    "genome_id": gid,
                    "species_slug": "mycobacterium_tuberculosis",
                    "reading": "tool_default",
                    "tool_drug": "rifampicin",
                    "call": "R" if y else "S",
                }
                for gid, y in zip(meta_rif["samples"], meta_rif["resistant"])
            ]
            ff_path = build_synthetic_fold_file(
                tdir / "study.json", meta_rif, scheme="study-whole", n_test_folds=2, n_unused=4
            )
            ext_doc = {
                "format": EXTERNAL_COHORT_FORMAT,
                "cohort_name": "synth_ext_tool",
                "dataset": "mycobacterium_tuberculosis__rifampin",
                "species_slug": "mycobacterium_tuberculosis",
                "antibiotic": "rifampin",
                "selection_role": SELECTION_ROLE_EVAL_ONLY,
                "deduplicated": True,
                "samples": meta_rif["samples"],
                "resistant": meta_rif["resistant"],
                "lineage": meta_rif["lineage"],
            }

            ep_rev14 = project_onto_rev14_dataset(
                tb, recs, meta_rif, "lineage", reading="tool_default", in_m=False
            )
            self.assertIs(type(ep_rev14.tool), str)
            self.assertEqual(ep_rev14.tool, "tbprofiler")
            doc_rev14 = score_pretrained_cohort(
                tb,
                [ep_rev14],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=set(ep_rev14.genome_ids),
            )
            self.assertEqual(doc_rev14["tool"], "tbprofiler")
            self.assertEqual(len(doc_rev14["endpoints"]), 1)

            ep_ff = project_onto_fold_file(
                tb, recs, meta_rif, ff_path, reading="tool_default", in_m=False
            )
            self.assertIs(type(ep_ff.tool), str)
            self.assertEqual(ep_ff.tool, "tbprofiler")
            doc_ff = score_pretrained_cohort(
                tb,
                [ep_ff],
                split_scheme="study-whole",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=set(ep_ff.genome_ids),
            )
            self.assertEqual(doc_ff["tool"], "tbprofiler")
            self.assertEqual(len(doc_ff["endpoints"]), 1)

            ep_ext = project_onto_external_cohort(
                tb, recs, ext_doc, reading="tool_default", in_m=False
            )
            self.assertIs(type(ep_ext.tool), str)
            self.assertEqual(ep_ext.tool, "tbprofiler")
            doc_ext = score_pretrained_cohort(
                tb,
                [ep_ext],
                split_scheme="external:synth_ext_tool",
                time_provenance={"label": TIME_PROVENANCE_EXTERNAL_RETRO},
                n_resamples=40,
                known_genome_ids=set(ep_ext.genome_ids),
            )
            self.assertEqual(doc_ext["tool"], "tbprofiler")
            self.assertEqual(len(doc_ext["endpoints"]), 1)

            # 2. Projected tbprofiler endpoint on shared reading tool_default
            #    scored under mykrobe adapter stops with exact text (kills E1, E5).
            with self.assertRaises(BenchError) as cm_proj_cross:
                score_pretrained_cohort(
                    myk,
                    [ep_rev14],
                    split_scheme="lineage",
                    time_provenance=prov,
                    n_resamples=40,
                    known_genome_ids=set(ep_rev14.genome_ids),
                )
            self.assertEqual(
                str(cm_proj_cross.exception),
                "pretrained endpoint tool mismatch: 1 endpoint(s) do not match adapter tool 'mykrobe'",
            )

        ep_myk_a = _make_endpoint(
            "mycobacterium_tuberculosis__ethambutol",
            "mycobacterium_tuberculosis",
            "ethambutol",
            TIER_SUPPORTED_PRIMARY,
            id_seed=9892,
            split_scheme="lineage",
            reading="tool_default",
            in_m=False,
            tool="mykrobe",
        )
        ep_tb_b = _make_endpoint(
            "mycobacterium_tuberculosis__rifampin",
            "mycobacterium_tuberculosis",
            "rifampin",
            TIER_SUPPORTED_PRIMARY,
            id_seed=9893,
            split_scheme="lineage",
            reading="tool_default",
            in_m=False,
            tool="tbprofiler",
        )
        self.assertLess(ep_myk_a.dataset, ep_tb_b.dataset)
        known_ids = set(ep_myk_a.genome_ids) | set(ep_tb_b.genome_ids)

        # Matching mykrobe endpoint still scores cleanly.
        doc_myk_ok = score_pretrained_cohort(
            myk,
            [ep_myk_a],
            split_scheme="lineage",
            time_provenance=prov,
            n_resamples=40,
            known_genome_ids=set(ep_myk_a.genome_ids),
        )
        self.assertEqual(doc_myk_ok["tool"], "mykrobe")
        self.assertEqual(len(doc_myk_ok["endpoints"]), 1)

        # 3. Hand-built tbprofiler endpoints on tool_default under mykrobe adapter
        #    stop with exact text (kills E1, E5).
        ep_tb_a = dataclasses.replace(ep_myk_a, tool="tbprofiler")
        with self.assertRaises(BenchError) as cm_tb_pair:
            score_pretrained_cohort(
                myk,
                [ep_tb_a, ep_tb_b],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids,
            )
        self.assertEqual(
            str(cm_tb_pair.exception),
            "pretrained endpoint tool mismatch: 2 endpoint(s) do not match adapter tool 'mykrobe'",
        )

        # 4. Endpoint with no tool (None), non-string tools (integer, bytes, bool, list,
        #    raising __eq__), lying str subclass, and case/whitespace near-misses each
        #    stop with exact text (kills E1, E3, E4, E5, E6).
        class _LyingEndpointToolStr(str):
            def __eq__(self, other: object) -> bool:
                return True

            def __ne__(self, other: object) -> bool:
                return False

            def __str__(self) -> str:
                return "mykrobe"

        class _ExactEndpointToolSubStr(str):
            pass

        class _RaisingEqEndpointTool:
            def __eq__(self, other: object) -> bool:
                raise RuntimeError("endpoint_tool_eq_boom")

        for label, bad_tool in (
            ("no_tool", None),
            ("int_tool", 42),
            ("bytes_tool", b"mykrobe"),
            ("bool_tool", True),
            ("list_tool", ["mykrobe"]),
            ("raising_eq_tool", _RaisingEqEndpointTool()),
            ("lying_str_sub", _LyingEndpointToolStr("tbprofiler")),
            ("exact_str_sub", _ExactEndpointToolSubStr("mykrobe")),
            ("empty_str", ""),
            ("trailing_space", "mykrobe "),
            ("leading_space", " mykrobe"),
            ("trailing_tab", "mykrobe\t"),
            ("nbsp_space", "mykrobe\u00a0"),
            ("title_case", "Mykrobe"),
            ("upper_case", "MYKROBE"),
        ):
            ep_bad = dataclasses.replace(ep_myk_a, tool=bad_tool)  # type: ignore[arg-type]
            with self.subTest(bad_endpoint_tool=label):
                with self.assertRaises(BenchError) as cm_bad:
                    score_pretrained_cohort(
                        myk,
                        [ep_bad],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                self.assertEqual(
                    str(cm_bad.exception),
                    "pretrained endpoint tool mismatch: 1 endpoint(s) do not match adapter tool 'mykrobe'",
                )

        # 5. 2 endpoints where only the second is wrong (and 3 where 2 fail) stop with
        #    exact count and no endpoint tool printed (kills E2, E3, E5).
        with self.assertRaises(BenchError) as cm_second:
            score_pretrained_cohort(
                myk,
                [ep_myk_a, ep_tb_b],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids,
            )
        self.assertEqual(
            str(cm_second.exception),
            "pretrained endpoint tool mismatch: 1 endpoint(s) do not match adapter tool 'mykrobe'",
        )

        ep_no_tool_c = _make_endpoint(
            "mycobacterium_tuberculosis__pyrazinamide",
            "mycobacterium_tuberculosis",
            "pyrazinamide",
            TIER_SUPPORTED_PRIMARY,
            id_seed=9894,
            split_scheme="lineage",
            reading="tool_default",
            in_m=False,
            tool=None,
        )
        with self.assertRaises(BenchError) as cm_two_bad:
            score_pretrained_cohort(
                myk,
                [ep_myk_a, ep_tb_b, ep_no_tool_c],
                split_scheme="lineage",
                time_provenance=prov,
                n_resamples=40,
                known_genome_ids=known_ids | set(ep_no_tool_c.genome_ids),
            )
        self.assertEqual(
            str(cm_two_bad.exception),
            "pretrained endpoint tool mismatch: 2 endpoint(s) do not match adapter tool 'mykrobe'",
        )

        # 6. Listed genome ID as endpoint tool stops with zero listed ID in message (kills E5).
        secret_id = ep_myk_a.genome_ids[0]
        for id_label, id_tool in (
            ("bare_id", secret_id),
            ("prefixed_id", f"tool:{secret_id}"),
        ):
            ep_id_tool = dataclasses.replace(ep_myk_a, tool=id_tool)
            with self.subTest(id_endpoint_tool=id_label):
                with self.assertRaises(BenchError) as cm_id:
                    score_pretrained_cohort(
                        myk,
                        [ep_id_tool],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                msg_id = str(cm_id.exception)
                self.assertEqual(
                    msg_id,
                    "pretrained endpoint tool mismatch: 1 endpoint(s) do not match adapter tool 'mykrobe'",
                )
                self.assertNotIn(secret_id, msg_id)

        # 7. Order: scheme check runs before endpoint tool check, and endpoint tool check
        #    runs before duplicate-dataset, mixed-role, mixed-reading, provenance, and in_m checks.
        ep_wrong_scheme_and_tool = dataclasses.replace(ep_tb_b, split_scheme="random")
        with self.assertRaisesRegex(BenchError, "endpoint split_scheme mismatch"):
            score_pretrained_cohort(
                myk,
                [ep_wrong_scheme_and_tool],
                split_scheme="lineage",
                time_provenance={"label": "prospective"},
                n_resamples=40,
                known_genome_ids=known_ids,
            )

        ep_dup_conflict_wrong_tool = dataclasses.replace(
            ep_myk_a,
            selection_role=SELECTION_ROLE_EVAL_ONLY,
            reading="who_assoc",
            tool="tbprofiler",
        )
        with self.assertRaises(BenchError) as cm_order_pre:
            score_pretrained_cohort(
                myk,
                [ep_myk_a, ep_dup_conflict_wrong_tool],
                split_scheme="lineage",
                time_provenance={"label": "prospective"},
                n_resamples=40,
                known_genome_ids=known_ids,
            )
        self.assertEqual(
            str(cm_order_pre.exception),
            "pretrained endpoint tool mismatch: 1 endpoint(s) do not match adapter tool 'mykrobe'",
        )

        # 8. An endpoint object with no tool attribute, and one whose tool read raises, stop.
        class _NoToolEndpoint:
            def __init__(self, **kw: object) -> None:
                self.__dict__.update(kw)

        class _RaisingToolReadEndpoint(ProjectedEndpoint):
            def __getattribute__(self, name: str) -> object:
                if name == "tool":
                    raise RuntimeError("endpoint_tool_read_boom")
                return super().__getattribute__(name)

        no_tool_fields = {
            f.name: getattr(ep_myk_a, f.name) for f in dataclasses.fields(ep_myk_a) if f.name != "tool"
        }
        for shape_label, shaped_ep in (
            ("no_tool_attribute", _NoToolEndpoint(**no_tool_fields)),
            ("raising_tool_read", _RaisingToolReadEndpoint(**no_tool_fields, tool="tbprofiler")),
        ):
            with self.subTest(endpoint_shape=shape_label):
                with self.assertRaises(BenchError) as cm_shape:
                    score_pretrained_cohort(
                        myk,
                        [shaped_ep],  # type: ignore[list-item]
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                self.assertEqual(
                    str(cm_shape.exception),
                    "pretrained endpoint tool mismatch: 1 endpoint(s) do not match adapter tool 'mykrobe'",
                )

        # 9. An endpoint built with no tool holds None and stops under every pretrained adapter,
        #    and a matching tool built at run time still scores.
        unset_tool_ep = ProjectedEndpoint(
            **{f.name: getattr(ep_myk_a, f.name) for f in dataclasses.fields(ep_myk_a) if f.name != "tool"}
        )
        self.assertIsNone(unset_tool_ep.tool)
        for pre_tool in (
            "amrfinderplus",
            "resfinder_pointfinder",
            "card_rgi",
            "staramr",
            "kleborate",
            "tbprofiler",
            "mykrobe",
        ):
            with self.subTest(unset_tool_adapter=pre_tool):
                with self.assertRaises(BenchError) as cm_unset:
                    score_pretrained_cohort(
                        load_adapter(pre_tool),
                        [unset_tool_ep],
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids=known_ids,
                    )
                self.assertEqual(
                    str(cm_unset.exception),
                    f"pretrained endpoint tool mismatch: 1 endpoint(s) do not match adapter tool {pre_tool!r}",
                )
        runtime_tool = "".join(["myk", "robe"])
        self.assertIsNot(runtime_tool, myk.tool)
        doc_runtime = score_pretrained_cohort(
            myk,
            [dataclasses.replace(ep_myk_a, tool=runtime_tool)],
            split_scheme="lineage",
            time_provenance=prov,
            n_resamples=40,
            known_genome_ids=set(ep_myk_a.genome_ids),
        )
        self.assertEqual(doc_runtime, doc_myk_ok)

    def test_full_denominator_coverage_counts_every_support_tier(self):
        """Both cohort scorers count each support tier from their endpoint rows,
        keep each unsupported reason, and take the primary call rate from primary
        rows alone: 1 trainable run outside the support registry with 50 binary
        calls, a trainable cohort of all 4 tiers, and a pretrained cohort of all 4.
        The count itself takes every unsupported reason the registry holds, and
        stops with the field name on a row that lacks one it reads."""
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        xgb = load_adapter("xgboost")
        with tempfile.TemporaryDirectory() as tmp:
            ds_dir, meta, _ = build_synthetic_export(
                Path(tmp), species_slug="synth_species_qv", antibiotic="tetracycline", n_samples=50, seed=4103
            )
            hosted = run_trainable_dataset(xgb, ds_dir, "lineage", 4103, fitter=_synthetic_linear_fitter, in_m=False)
        known = set(meta["samples"])
        self.assertEqual(hosted["support_tier"], TIER_UNSUPPORTED)
        self.assertEqual(hosted["unsupported_reason"], "not_in_precommitted_support_registry")

        doc_hosted = score_trainable_cohort(
            xgb, [hosted], split_scheme="lineage", time_provenance=prov, n_resamples=40, known_genome_ids=known
        )
        with self.subTest(cohort="hosted"):
            self.assertEqual(
                doc_hosted["full_denominator_coverage"],
                {
                    "total_datasets": 1,
                    "supported_primary_datasets": 0,
                    "eligible_primary_datasets": 0,
                    "supported_ungraded_datasets": 0,
                    "proxy_class_datasets": 0,
                    "unsupported_datasets": 1,
                    "unsupported_reasons": {"not_in_precommitted_support_registry": 1},
                    "total_genome_drug_rows": 50,
                    "called_rows": 50,
                    "no_call_rows": 0,
                    "i_rows": 0,
                    "failure_rows": 0,
                    "unsupported_rows": 0,
                    "full_cohort_call_rate": 1.0,
                    "supported_primary_call_rate": None,
                },
            )

        def _run(species_slug: str, tier: str, reason: str, **counts: int) -> dict[str, object]:
            fold = {
                "fold": 0, "tp": 0, "fp": 0, "tn": 0, "fn": 0, "no_call_r": 0, "no_call_s": 0,
                "i_r": 0, "i_s": 0, "failure_r": 0, "failure_s": 0,
            }
            fold.update(counts)
            fold["n"] = sum(v for k, v in fold.items() if k != "fold")
            return {
                "tool": "xgboost",
                "dataset": f"{species_slug}__tetracycline",
                "species_slug": species_slug,
                "canonical_drug": "tetracycline",
                "split_scheme": "lineage",
                "selection_role": SELECTION_ROLE_INTERNAL_CV,
                "support_tier": tier,
                "unsupported_reason": reason,
                "in_m": False,
                "folds": [fold],
            }

        # Called of total rows: primary 60 of 64, ungraded 60 of 70, proxy 60 of 68,
        # unsupported 50 of 50 (hosted run) and 50 of 60.
        mixed = [
            hosted,
            _run("synth_species_qa", TIER_SUPPORTED_PRIMARY, "-", tp=28, fn=2, tn=27, fp=3, no_call_r=2, no_call_s=1, failure_r=1),
            _run("synth_species_qb", TIER_SUPPORTED_UNGRADED, "-", tp=26, fn=4, tn=25, fp=5, no_call_r=5, no_call_s=5),
            _run("synth_species_qc", TIER_PROXY_CLASS, "-", tp=25, fn=5, tn=26, fp=4, i_r=1, i_s=2, failure_r=3, failure_s=2),
            _run("synth_species_qd", TIER_UNSUPPORTED, "synth_registry_reason", tp=20, fn=10, tn=15, fp=5, no_call_r=4, no_call_s=6),
        ]
        doc_mixed = score_trainable_cohort(
            xgb, mixed, split_scheme="lineage", time_provenance=prov, n_resamples=40, known_genome_ids=known
        )
        with self.subTest(cohort="mixed"):
            self.assertEqual(
                doc_mixed["full_denominator_coverage"],
                {
                    "total_datasets": 5,
                    "supported_primary_datasets": 1,
                    "eligible_primary_datasets": 1,
                    "supported_ungraded_datasets": 1,
                    "proxy_class_datasets": 1,
                    "unsupported_datasets": 2,
                    "unsupported_reasons": {"not_in_precommitted_support_registry": 1, "synth_registry_reason": 1},
                    "total_genome_drug_rows": 312,
                    "called_rows": 280,
                    "no_call_rows": 23,
                    "i_rows": 3,
                    "failure_rows": 6,
                    "unsupported_rows": 0,
                    "full_cohort_call_rate": _r12(280 / 312),
                    "supported_primary_call_rate": 0.9375,
                },
            )
        for key, tier in (
            ("summary_primary", TIER_SUPPORTED_PRIMARY),
            ("summary_ungraded", TIER_SUPPORTED_UNGRADED),
            ("summary_proxy_class", TIER_PROXY_CLASS),
        ):
            with self.subTest(summary=key):
                self.assertEqual(doc_mixed[key]["support_tier"], tier)
                self.assertEqual((doc_mixed[key]["total_endpoints"], doc_mixed[key]["eligible_endpoints"]), (1, 1))

        # Pretrained, called of total rows: primary 58 of 60, ungraded 56 of 60,
        # proxy 56 of 60, unsupported 0 of 40 (every call "unsupported").
        tbp = load_adapter("tbprofiler")
        eps = [
            _make_endpoint("synth_species_pa__tetracycline", "synth_species_pa", "tetracycline", TIER_SUPPORTED_PRIMARY,
                           tp=27, tn=28, no_call_r=1, failure_s=1, id_seed=4111, in_m=False),
            _make_endpoint("synth_species_pb__tetracycline", "synth_species_pb", "tetracycline", TIER_SUPPORTED_UNGRADED,
                           tp=26, tn=26, no_call_r=2, no_call_s=2, id_seed=4112, in_m=False),
            _make_endpoint("synth_species_pc__tetracycline", "synth_species_pc", "tetracycline", TIER_PROXY_CLASS,
                           tp=25, tn=25, i_r=3, i_s=1, id_seed=4113, in_m=False),
            _make_endpoint("synth_species_pd__tetracycline", "synth_species_pd", "tetracycline", TIER_UNSUPPORTED,
                           n_r=20, n_s=20, tp=0, tn=0, id_seed=4114, in_m=False, unsupported_reason="synth_registry_reason"),
        ]
        doc_pre = score_pretrained_cohort(
            tbp,
            eps,
            split_scheme="lineage",
            time_provenance=prov,
            n_resamples=40,
            known_genome_ids={g for ep in eps for g in ep.genome_ids},
        )
        with self.subTest(cohort="pretrained"):
            self.assertEqual(
                doc_pre["full_denominator_coverage"],
                {
                    "total_datasets": 4,
                    "supported_primary_datasets": 1,
                    "eligible_primary_datasets": 1,
                    "supported_ungraded_datasets": 1,
                    "proxy_class_datasets": 1,
                    "unsupported_datasets": 1,
                    "unsupported_reasons": {"synth_registry_reason": 1},
                    "total_genome_drug_rows": 220,
                    "called_rows": 170,
                    "no_call_rows": 5,
                    "i_rows": 4,
                    "failure_rows": 1,
                    "unsupported_rows": 40,
                    "full_cohort_call_rate": _r12(170 / 220),
                    "supported_primary_call_rate": _r12(58 / 60),
                },
            )

        # Every unsupported reason the registry holds, and the reason for a pair outside it, scores and counts once
        # per row. A row with no tier or no reason, or a row the reason check stops on with no dataset, stops with
        # the field name; a primary row with no dataset still counts, as before.
        zero_counts = dict.fromkeys(
            ("total_n", "called_n", "no_call_r", "no_call_s", "i_r", "i_s", "failure_r", "failure_s",
             "unsupported_r", "unsupported_s"),
            0,
        )

        def coverage_row(i: int, tier: str, reason: object) -> dict[str, object]:
            return {"dataset": f"synth_species_r{i}__tetracycline", "support_tier": tier, "unsupported_reason": reason,
                    "eligible_common_support": False, "counts": dict(zero_counts)}

        held = [tbp.support_for("synth_species_rz", "tetracycline").unsupported_reason]
        for spec in load_all_adapters(include_no_executor=True).values():
            held += [e.unsupported_reason for e in spec.species_support.values() if e.support_tier == TIER_UNSUPPORTED]
        held_counts: dict[str, int] = {}
        for reason in held:
            held_counts[reason] = held_counts.get(reason, 0) + 1
        with self.subTest(rows="every registry reason"):
            self.assertGreater(len(held_counts), 1)
            cov = _full_denominator_coverage([coverage_row(i, TIER_UNSUPPORTED, r) for i, r in enumerate(held)])
            self.assertEqual(cov["unsupported_datasets"], len(held))
            self.assertEqual(cov["unsupported_reasons"], held_counts)
        for field in ("support_tier", "unsupported_reason", "dataset"):
            no_field = coverage_row(1, TIER_UNSUPPORTED, "-")
            del no_field[field]
            with self.subTest(rows=f"no {field}"):
                with self.assertRaises(BenchError) as stop:
                    _full_denominator_coverage([coverage_row(0, TIER_SUPPORTED_PRIMARY, "-"), no_field])
                self.assertEqual(str(stop.exception), f"an endpoint row has no {field}")
        with self.subTest(rows="primary row with no dataset"):
            primary_only = coverage_row(0, TIER_SUPPORTED_PRIMARY, "-")
            del primary_only["dataset"]
            self.assertEqual(_full_denominator_coverage([primary_only])["supported_primary_datasets"], 1)

    def test_trainable_unsupported_endpoint_reads_its_support_reason(self):
        """An unsupported trainable run reads `unsupported:<its reason>` in both readings,
        as a pretrained one does, even with 25 or more calls in each class. An unavailable
        run keeps `unavailable:<reason>`, and a primary run under 25 calls in a class keeps
        `below_min_class_25`. An ungraded or proxy run reads as a primary run does, and keeps the
        reason `-` on its row with or without the key."""
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        xgb = load_adapter("xgboost")
        with tempfile.TemporaryDirectory() as tmp:
            ds_dir, meta, _ = build_synthetic_export(
                Path(tmp), species_slug="synth_species_qv", antibiotic="tetracycline", n_samples=50, seed=4103
            )
            hosted = run_trainable_dataset(xgb, ds_dir, "lineage", 4103, fitter=_synthetic_linear_fitter, in_m=False)
        known = set(meta["samples"])
        self.assertEqual(hosted["support_tier"], TIER_UNSUPPORTED)

        def _fold(**counts: int) -> dict[str, int]:
            fold = {
                "fold": 0, "tp": 0, "fp": 0, "tn": 0, "fn": 0, "no_call_r": 0, "no_call_s": 0,
                "i_r": 0, "i_s": 0, "failure_r": 0, "failure_s": 0,
            }
            fold.update(counts)
            fold["n"] = sum(v for k, v in fold.items() if k != "fold")
            return fold

        def _run(species_slug: str, tier: str, reason: str, folds: list[dict[str, int]]) -> dict[str, object]:
            return {
                "tool": "xgboost",
                "dataset": f"{species_slug}__tetracycline",
                "species_slug": species_slug,
                "canonical_drug": "tetracycline",
                "split_scheme": "lineage",
                "selection_role": SELECTION_ROLE_INTERNAL_CV,
                "support_tier": tier,
                "unsupported_reason": reason,
                "in_m": False,
                "folds": folds,
            }

        # 30 resistant and 30 susceptible calls; 29 and 29 once 1 I record of each class drops.
        steady = _run("synth_species_qd", TIER_UNSUPPORTED, "synth_registry_reason", [_fold(tp=28, fn=2, tn=27, fp=3)])
        marked = {
            **steady,
            "in_m": True,
            "folds_without_i_records": [_fold(tp=27, fn=2, tn=26, fp=3)],
            "m_dropped_counts": {"dropped_r": 1, "dropped_s": 1, "dropped_n": 2},
        }
        # An unsupported run whose drawn split the export marks unavailable: no folds in either reading.
        unavailable = {
            **_run("synth_species_qe", TIER_UNSUPPORTED, "not_in_precommitted_support_registry", []),
            "unavailable_reason": "synth_unavailable_reason",
            "in_m": True,
            "folds_without_i_records": [],
            "m_dropped_counts": {"dropped_r": 0, "dropped_s": 0, "dropped_n": 0},
        }
        # 24 resistant and 30 susceptible calls.
        thin = _run("synth_species_qf", TIER_SUPPORTED_PRIMARY, "-", [_fold(tp=20, fn=4, tn=28, fp=2)])

        def _endpoints(runs: list[dict[str, object]]) -> dict[str, dict[str, object]]:
            doc = score_trainable_cohort(
                xgb, runs, split_scheme="lineage", time_provenance=prov, n_resamples=40, known_genome_ids=known
            )
            return {ep["species_slug"]: ep for ep in doc["endpoints"]}

        mixed = _endpoints([steady, unavailable, thin])
        marked_ep = _endpoints([marked])["synth_species_qd"]
        cases = (
            ("hosted", _endpoints([hosted])["synth_species_qv"], "unsupported:not_in_precommitted_support_registry"),
            ("steady", mixed["synth_species_qd"], "unsupported:synth_registry_reason"),
            ("marked", marked_ep, "unsupported:synth_registry_reason"),
            ("unavailable", mixed["synth_species_qe"], "unavailable:synth_unavailable_reason"),
            ("thin", mixed["synth_species_qf"], "below_min_class_25"),
        )
        for name, ep, label in cases:
            with self.subTest(run=name):
                self.assertIs(ep["eligible_common_support"], False)
                self.assertEqual(ep["ineligible_reason"], label)
                readings = ["all_scored", "without_i_records"] if name in ("marked", "unavailable") else ["all_scored"]
                self.assertEqual(sorted(ep["m_readings"]), readings)
                for reading in readings:
                    self.assertIs(ep["m_readings"][reading]["eligible_common_support"], False)
                    self.assertEqual(ep["m_readings"][reading]["ineligible_reason"], label)
        steady_counts = mixed["synth_species_qd"]["counts"]
        self.assertEqual((steady_counts["called_r"], steady_counts["called_s"]), (30, 30))
        marked_second = marked_ep["m_readings"]["without_i_records"]["counts"]
        self.assertEqual((marked_second["called_r"], marked_second["called_s"]), (29, 29))

        # Ungraded and proxy runs: 24 resistant and 25 susceptible calls (below), or 25 and 25 (at).
        # The ungraded run at 25 and the proxy run below carry no unsupported_reason key.
        def _no_reason_key(run: dict[str, object]) -> dict[str, object]:
            return {k: v for k, v in run.items() if k != "unsupported_reason"}

        below, at = [_fold(tp=20, fn=4, tn=23, fp=2)], [_fold(tp=21, fn=4, tn=23, fp=2)]
        floor = _endpoints([
            _run("synth_species_qg", TIER_SUPPORTED_UNGRADED, "-", below),
            _no_reason_key(_run("synth_species_qh", TIER_SUPPORTED_UNGRADED, "-", at)),
            _no_reason_key(_run("synth_species_qi", TIER_PROXY_CLASS, "-", below)),
            _run("synth_species_qj", TIER_PROXY_CLASS, "-", at),
        ])
        for name, slug, label in (
            ("ungraded below", "synth_species_qg", "below_min_class_25"),
            ("ungraded at", "synth_species_qh", None),
            ("proxy below", "synth_species_qi", "below_min_class_25"),
            ("proxy at", "synth_species_qj", None),
        ):
            with self.subTest(run=name):
                ep = floor[slug]
                self.assertIs(ep["eligible_common_support"], label is None)
                self.assertEqual(ep["ineligible_reason"], label)
                self.assertIs(ep["m_readings"]["all_scored"]["eligible_common_support"], label is None)
                self.assertEqual(ep["m_readings"]["all_scored"]["ineligible_reason"], label)
                self.assertEqual(ep["unsupported_reason"], "-")

    def test_tier_counts_and_summaries_take_unequal_tiers_with_an_ineligible_run(self):
        """Both cohort scorers count 4 primary, 3 ungraded, 2 proxy and 1 unsupported run, 1
        ineligible in each tier, and each tier summary takes its own tier's runs: its total,
        eligible count, species count and median sensitivity."""
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        # Each run has 30 resistant and 30 susceptible genomes, with tn 28 and fp 2. A number is
        # tp, with fn 30 - tp; None is the tier's ineligible run: tp 24, fn 0 and 6 resistant
        # no calls, under the 25-call floor.
        layout = (
            ("synth_species_qa", "tetracycline", TIER_SUPPORTED_PRIMARY, 27),
            ("synth_species_qa", "ampicillin", TIER_SUPPORTED_PRIMARY, 24),
            ("synth_species_qb", "tetracycline", TIER_SUPPORTED_PRIMARY, 21),
            ("synth_species_qc", "tetracycline", TIER_SUPPORTED_PRIMARY, None),
            ("synth_species_qd", "tetracycline", TIER_SUPPORTED_UNGRADED, 18),
            ("synth_species_qe", "tetracycline", TIER_SUPPORTED_UNGRADED, 15),
            ("synth_species_qf", "tetracycline", TIER_SUPPORTED_UNGRADED, None),
            ("synth_species_qg", "tetracycline", TIER_PROXY_CLASS, 12),
            ("synth_species_qh", "tetracycline", TIER_PROXY_CLASS, None),
            ("synth_species_qi", "tetracycline", TIER_UNSUPPORTED, 27),
        )

        def _counts(tp: int | None) -> dict[str, int]:
            return {"tp": 24, "fn": 0, "no_call_r": 6} if tp is None else {"tp": tp, "fn": 30 - tp}

        runs = [
            _make_trainable_run(sp, drug, tier, "synth_registry_reason" if tier == TIER_UNSUPPORTED else "-",
                                tn=28, fp=2, **_counts(tp))
            for sp, drug, tier, tp in layout
        ]
        eps = [
            _make_endpoint(f"{sp}__{drug}", sp, drug, tier, tn=28, id_seed=4201 + i, in_m=False,
                           unsupported_reason="synth_registry_reason" if tier == TIER_UNSUPPORTED else "-",
                           **{k: v for k, v in _counts(tp).items() if k != "fn"})
            for i, (sp, drug, tier, tp) in enumerate(layout)
        ]
        doc_trainable = score_trainable_cohort(
            load_adapter("xgboost"), runs, split_scheme="lineage", time_provenance=prov, n_resamples=40
        )
        doc_pre = score_pretrained_cohort(
            load_adapter("tbprofiler"),
            eps,
            split_scheme="lineage",
            time_provenance=prov,
            n_resamples=40,
            known_genome_ids={g for ep in eps for g in ep.genome_ids},
        )

        # Expected values worked by hand from the layout. Rows: 10 runs of 60 = 600. Called: 600 less
        # 3 ineligible runs' 6 no calls = 582, or 522 for pretrained, whose unsupported endpoint calls
        # none of its 60. Primary called: 60 + 60 + 60 + 54 = 234 of 240. Sensitivity medians: primary
        # 27, 24 and 21 of 30 give 0.8; ungraded 18 and 15 give 0.55; proxy 12 gives 0.4.
        tiers = {
            "total_datasets": 10,
            "supported_primary_datasets": 4,
            "eligible_primary_datasets": 3,
            "supported_ungraded_datasets": 3,
            "proxy_class_datasets": 2,
            "unsupported_datasets": 1,
            "unsupported_reasons": {"synth_registry_reason": 1},
            "total_genome_drug_rows": 600,
            "no_call_rows": 18,
            "i_rows": 0,
            "failure_rows": 0,
            "supported_primary_call_rate": _r12(234 / 240),
        }
        summaries = {
            "summary_primary": (TIER_SUPPORTED_PRIMARY, 4, 3, 2, 0.8),
            "summary_ungraded": (TIER_SUPPORTED_UNGRADED, 3, 2, 2, 0.55),
            "summary_proxy_class": (TIER_PROXY_CLASS, 2, 1, 1, 0.4),
        }
        for scorer, doc, called, unsupported_rows in (
            ("trainable", doc_trainable, 582, 0),
            ("pretrained", doc_pre, 522, 60),
        ):
            with self.subTest(scorer=scorer, part="coverage"):
                self.assertEqual(
                    doc["full_denominator_coverage"],
                    {
                        **tiers,
                        "called_rows": called,
                        "unsupported_rows": unsupported_rows,
                        "full_cohort_call_rate": _r12(called / 600),
                    },
                )
            for key, expected in summaries.items():
                with self.subTest(scorer=scorer, part=key):
                    s = doc[key]
                    self.assertEqual(
                        (s["support_tier"], s["total_endpoints"], s["eligible_endpoints"], s["species_count"],
                         s["metrics"]["sensitivity"]["median"]),
                        expected,
                    )

    def test_unsupported_run_with_no_text_reason_stops_both_scorers(self):
        """Both cohort scorers stop with a BenchError naming the dataset, never the reason, when an
        unsupported run's reason is a list, None, the number 7, bytes, a tuple, a dict, the float 7.5,
        True, a frozenset, a set, a bytearray, the complex number 7j, empty or "-", or a trainable run
        has no reason key. Each bad reason sits in the middle, between a primary run with "-" and an
        unsupported run with text. The reason "-" also sits first, last and alone; on the first and
        last runs at once, where the stop names the first; in the middle after a primary run
        holding None, which the stop does not check; in the middle on a run whose tier equals the
        unsupported tier but is a new string, as a file read gives it; on the 4th of 7 runs; and on
        the 5th of 9 runs, with 4 good runs on each side. A blank reason, a padded dash, a tab and a
        line break, and a dash between line breaks stop too, as the registry refuses each once the
        white space at its ends is dropped. Both scorers sort runs by dataset, so the runs keep their
        letter order from qa. Last, 8 unsupported runs after a primary run do not stop. Their
        reasons are "x", a dash inside longer text, a space inside, a leading dash, a trailing dash,
        a capital, a digit and a non-ASCII letter. Nor do 4 more: a text subclass, a reason with
        spaces at its ends, "y" and "xy". Both scorers score them and count each reason once, as
        written. A text subclass whose own strip() disagrees with str.strip is read by str.strip: a
        blank one whose strip gives text stops, and a good one whose strip gives nothing scores."""
        prov = {"label": TIME_PROVENANCE_RETRO_SAME_DB}
        xgb, tbp = load_adapter("xgboost"), load_adapter("tbprofiler")
        bad = object()
        no_key = object()
        places = {
            "middle": (
                "synth_species_qb__tetracycline: the unsupported reason is missing or not text",
                (
                    ("synth_species_qa", TIER_SUPPORTED_PRIMARY, "-", 4221),
                    ("synth_species_qb", TIER_UNSUPPORTED, bad, 4222),
                    ("synth_species_qc", TIER_UNSUPPORTED, "synth_registry_reason", 4223),
                ),
            ),
            "first": (
                "synth_species_qa__tetracycline: the unsupported reason is missing or not text",
                (
                    ("synth_species_qa", TIER_UNSUPPORTED, bad, 4221),
                    ("synth_species_qb", TIER_SUPPORTED_PRIMARY, "-", 4222),
                    ("synth_species_qc", TIER_UNSUPPORTED, "synth_registry_reason", 4223),
                ),
            ),
            "last": (
                "synth_species_qc__tetracycline: the unsupported reason is missing or not text",
                (
                    ("synth_species_qa", TIER_SUPPORTED_PRIMARY, "-", 4221),
                    ("synth_species_qb", TIER_UNSUPPORTED, "synth_registry_reason", 4222),
                    ("synth_species_qc", TIER_UNSUPPORTED, bad, 4223),
                ),
            ),
            "alone": (
                "synth_species_qa__tetracycline: the unsupported reason is missing or not text",
                (("synth_species_qa", TIER_UNSUPPORTED, bad, 4221),),
            ),
            "first and last": (
                "synth_species_qa__tetracycline: the unsupported reason is missing or not text",
                (
                    ("synth_species_qa", TIER_UNSUPPORTED, bad, 4221),
                    ("synth_species_qb", TIER_SUPPORTED_PRIMARY, "-", 4222),
                    ("synth_species_qc", TIER_UNSUPPORTED, bad, 4223),
                ),
            ),
            "middle, primary none": (
                "synth_species_qb__tetracycline: the unsupported reason is missing or not text",
                (
                    ("synth_species_qa", TIER_SUPPORTED_PRIMARY, None, 4221),
                    ("synth_species_qb", TIER_UNSUPPORTED, bad, 4222),
                    ("synth_species_qc", TIER_UNSUPPORTED, "synth_registry_reason", 4223),
                ),
            ),
            "middle, tier read as text": (
                "synth_species_qb__tetracycline: the unsupported reason is missing or not text",
                (
                    ("synth_species_qa", TIER_SUPPORTED_PRIMARY, "-", 4221),
                    ("synth_species_qb", json.loads(json.dumps(TIER_UNSUPPORTED)), bad, 4222),
                    ("synth_species_qc", TIER_UNSUPPORTED, "synth_registry_reason", 4223),
                ),
            ),
            "4th of 7": (
                "synth_species_qd__tetracycline: the unsupported reason is missing or not text",
                (
                    ("synth_species_qa", TIER_SUPPORTED_PRIMARY, "-", 4221),
                    ("synth_species_qb", TIER_UNSUPPORTED, "synth_registry_reason", 4222),
                    ("synth_species_qc", TIER_SUPPORTED_PRIMARY, "-", 4223),
                    ("synth_species_qd", TIER_UNSUPPORTED, bad, 4224),
                    ("synth_species_qe", TIER_UNSUPPORTED, "synth_registry_reason", 4225),
                    ("synth_species_qf", TIER_SUPPORTED_PRIMARY, "-", 4226),
                    ("synth_species_qg", TIER_UNSUPPORTED, "synth_registry_reason", 4227),
                ),
            ),
            "5th of 9": (
                "synth_species_qe__tetracycline: the unsupported reason is missing or not text",
                (
                    ("synth_species_qa", TIER_UNSUPPORTED, "y", 4221),
                    ("synth_species_qb", TIER_SUPPORTED_PRIMARY, "-", 4222),
                    ("synth_species_qc", TIER_UNSUPPORTED, "z", 4223),
                    ("synth_species_qd", TIER_UNSUPPORTED, "synth_registry_reason", 4224),
                    ("synth_species_qe", TIER_UNSUPPORTED, bad, 4225),
                    ("synth_species_qf", TIER_UNSUPPORTED, "synth_registry_reason", 4226),
                    ("synth_species_qg", TIER_SUPPORTED_PRIMARY, "-", 4227),
                    ("synth_species_qh", TIER_UNSUPPORTED, "synth_registry_reason", 4228),
                    ("synth_species_qi", TIER_UNSUPPORTED, "synth_registry_reason", 4229),
                ),
            ),
        }
        # Each long place keeps its size and its bad run's place, so a check of only the first or last 3 or 4 rows
        # misses the bad run in at least 1 of them. The 9-run place's first 2 unsupported runs hold 1-character
        # reasons, so a check that refuses those stops on the wrong run.
        for place, size, bad_index in (("4th of 7", 7, 3), ("5th of 9", 9, 4)):
            layout = places[place][1]
            self.assertEqual(len(layout), size)
            self.assertEqual([i for i, row in enumerate(layout) if row[2] is bad], [bad_index])

        # A text subclass can answer its own strip() apart from str.strip, the registry's rule the scorers read: a
        # blank reason whose own strip gives text stops, and a good reason whose own strip gives nothing scores.
        class _StripSaysGood(str):
            def strip(self, chars=None):
                return "synth-registry-reason"

        class _StripSaysBlank(str):
            def strip(self, chars=None):
                return ""

        cases = (
            ("middle", "list", ["synth_registry_reason"]),
            ("middle", "none", None),
            ("middle", "number", 7),
            ("middle", "empty", ""),
            ("middle", "dash", "-"),
            ("middle", "no key", no_key),
            ("middle", "bytes", b"synth_registry_reason"),
            ("middle", "tuple", ("synth_registry_reason",)),
            ("middle", "dict", {"synth_registry_reason": 1}),
            ("middle", "float", 7.5),
            ("middle", "true", True),
            ("first", "dash", "-"),
            ("last", "dash", "-"),
            ("alone", "dash", "-"),
            ("middle", "frozenset", frozenset({"synth_registry_reason"})),
            ("middle", "set", {"synth_registry_reason"}),
            ("middle", "bytearray", bytearray(b"synth_registry_reason")),
            ("middle", "complex", 7j),
            ("first and last", "dash", "-"),
            ("middle, primary none", "dash", "-"),
            ("middle, tier read as text", "dash", "-"),
            ("4th of 7", "dash", "-"),
            ("middle", "blank", " "),
            ("middle", "padded dash", " - "),
            ("middle", "tab and line break", "\t\n"),
            ("middle", "dash between line breaks", "\n-\n"),
            ("5th of 9", "dash", "-"),
            ("5th of 9", "blank", " "),
            ("middle", "blank, its own strip gives text", _StripSaysGood(" ")),
        )
        for place, name, reason in cases:
            stop_text, layout = places[place]
            rows = [(sp, tier, reason if r is bad else r, seed) for sp, tier, r, seed in layout]
            runs = [
                _make_trainable_run(sp, "tetracycline", tier, r, tp=27, fn=3, tn=28, fp=2)
                for sp, tier, r, _ in rows
            ]
            for run in runs:
                if run["unsupported_reason"] is no_key:
                    del run["unsupported_reason"]
            with self.subTest(scorer="trainable", place=place, reason=name):
                if place == "middle, tier read as text":
                    self.assertEqual(runs[1]["support_tier"], TIER_UNSUPPORTED)
                    self.assertIsNot(runs[1]["support_tier"], TIER_UNSUPPORTED)
                with self.assertRaises(BenchError) as cm:
                    score_trainable_cohort(xgb, runs, split_scheme="lineage", time_provenance=prov, n_resamples=40)
                self.assertEqual(str(cm.exception), stop_text)
            if reason is no_key:
                continue
            eps = [
                _make_endpoint(f"{sp}__tetracycline", sp, "tetracycline", tier, id_seed=seed, in_m=False,
                               unsupported_reason=r)
                for sp, tier, r, seed in rows
            ]
            with self.subTest(scorer="pretrained", place=place, reason=name):
                if place == "middle, tier read as text":
                    self.assertEqual(eps[1].support_tier, TIER_UNSUPPORTED)
                    self.assertIsNot(eps[1].support_tier, TIER_UNSUPPORTED)
                with self.assertRaises(BenchError) as cm:
                    score_pretrained_cohort(
                        tbp,
                        eps,
                        split_scheme="lineage",
                        time_provenance=prov,
                        n_resamples=40,
                        known_genome_ids={g for ep in eps for g in ep.genome_ids},
                    )
                self.assertEqual(str(cm.exception), stop_text)

        good = (
            ("synth_species_qa", TIER_SUPPORTED_PRIMARY, "-", 4221),
            ("synth_species_qb", TIER_UNSUPPORTED, "x", 4222),
            ("synth_species_qc", TIER_UNSUPPORTED, "synth-registry-reason", 4223),
            ("synth_species_qd", TIER_UNSUPPORTED, "synth reason", 4224),
            ("synth_species_qe", TIER_UNSUPPORTED, "-synth", 4225),
            ("synth_species_qf", TIER_UNSUPPORTED, "synth-", 4226),
            ("synth_species_qg", TIER_UNSUPPORTED, "Synth", 4227),
            ("synth_species_qh", TIER_UNSUPPORTED, "synth7", 4228),
            ("synth_species_qi", TIER_UNSUPPORTED, "synth\u00e9", 4229),
        )
        counts = {
            "x": 1,
            "synth-registry-reason": 1,
            "synth reason": 1,
            "-synth": 1,
            "synth-": 1,
            "Synth": 1,
            "synth7": 1,
            "synth\u00e9": 1,
        }
        self.assertIn(1, {len(r) for _, tier, r, _ in good if tier == TIER_UNSUPPORTED})

        # The registry keeps a reason once white space at its ends is dropped, so these 4 also score, each counted
        # as written: a text subclass, a reason with spaces at its ends, a second 1-character reason, and a
        # 2-letter one.
        class _ReasonText(str):
            pass

        more_good = (
            ("synth_species_qa", TIER_SUPPORTED_PRIMARY, "-", 4221),
            ("synth_species_qb", TIER_UNSUPPORTED, _ReasonText("synth-subclass-reason"), 4222),
            ("synth_species_qc", TIER_UNSUPPORTED, " synth padded ", 4223),
            ("synth_species_qd", TIER_UNSUPPORTED, "y", 4224),
            ("synth_species_qe", TIER_UNSUPPORTED, "xy", 4225),
        )
        more_counts = {"synth-subclass-reason": 1, " synth padded ": 1, "y": 1, "xy": 1}
        strip_blank = (
            ("synth_species_qa", TIER_SUPPORTED_PRIMARY, "-", 4221),
            ("synth_species_qb", TIER_UNSUPPORTED, _StripSaysBlank("synth-strip-reason"), 4222),
        )
        for label, layout, want, n_unsupported in (
            ("8 good reasons", good, counts, 8), ("4 more good reasons", more_good, more_counts, 4),
            ("good, its own strip gives nothing", strip_blank, {"synth-strip-reason": 1}, 1),
        ):
            runs = [
                _make_trainable_run(sp, "tetracycline", tier, r, tp=27, fn=3, tn=28, fp=2)
                for sp, tier, r, _ in layout
            ]
            eps = [
                _make_endpoint(f"{sp}__tetracycline", sp, "tetracycline", tier, id_seed=seed, in_m=False,
                               unsupported_reason=r)
                for sp, tier, r, seed in layout
            ]
            with self.subTest(scorer="trainable", place="middle and last", reason=label):
                cov = score_trainable_cohort(
                    xgb, runs, split_scheme="lineage", time_provenance=prov, n_resamples=40
                )["full_denominator_coverage"]
                self.assertEqual(cov["unsupported_datasets"], n_unsupported)
                self.assertEqual(cov["unsupported_reasons"], want)
            with self.subTest(scorer="pretrained", place="middle and last", reason=label):
                cov = score_pretrained_cohort(
                    tbp,
                    eps,
                    split_scheme="lineage",
                    time_provenance=prov,
                    n_resamples=40,
                    known_genome_ids={g for ep in eps for g in ep.genome_ids},
                )["full_denominator_coverage"]
                self.assertEqual(cov["unsupported_datasets"], n_unsupported)
                self.assertEqual(cov["unsupported_reasons"], want)


if __name__ == "__main__":
    unittest.main()
