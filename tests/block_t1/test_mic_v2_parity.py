"""Area 4B-v2 Track 2 MIC boundary parity, breakpoint, and median-invariance tests.

Verifies exact 1-to-1 parity between `scripts/block-t1/curate_t1.py`,
`scripts/block-t1/aggregate_t1.py`, and Rust `src/curate.rs` / `src/mic_forensics.rs` /
`src/learn/gbt.rs` conventions across `<`, `<=`, `=`, `>=`, `>`, continuous clinical
breakpoint boundary `mu > r_above + 0.5`, and monotone median `2 ** mu` mg/L inversion.
"""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
BLOCK_T1_DIR = REPO_ROOT / "scripts" / "block-t1"
if str(BLOCK_T1_DIR) not in sys.path:
    sys.path.insert(0, str(BLOCK_T1_DIR))

import aggregate_t1 as agg  # noqa: E402
import curate_t1 as cur  # noqa: E402


def _rust_parse_mic_reference(value_mg_l: float, sign: str) -> tuple[int, str]:
    """Exact mirror of `src/curate.rs::parse_mic` (lines 207-228) and `src/mic_forensics.rs`."""
    step = int(round(math.log2(value_mg_l)))
    if sign in ("<=", "=<", "≤"):
        return (step, "left")
    if sign == "<":
        return (step - 1, "left")
    if sign == ">":
        return (step, "right")
    if sign in (">=", "=>", "≥"):
        return (step - 1, "right")
    return (step, "exact")


def _rust_aft_interval_nll_reference(f: float, v: float, censor: str, sigma: float) -> float:
    """Exact mirror of `src/learn/gbt.rs::aft_interval_nll` (lines 279-294)."""
    def softplus(u: float) -> float:
        return (u + math.log1p(math.exp(-u))) if u > 0.0 else math.log1p(math.exp(u))

    inv = 1.0 / sigma
    if censor == "left":
        return softplus(-((v + 0.5 - f) * inv))
    if censor == "right":
        return softplus((v + 0.5 - f) * inv)
    a = (v - 0.5 - f) * inv
    b = (v + 0.5 - f) * inv
    nll = softplus(a) + softplus(-b) - math.log(-math.expm1(-inv))
    return max(0.0, nll)


class TestMicV2BoundaryParity(unittest.TestCase):
    def test_bug1_curate_parse_mic_exact_parity_all_five_inequalities(self) -> None:
        """Exact 1-to-1 parity across `<`, `<=`, `=`, `>=`, `>` (inline and split sign)."""
        steps_and_vals = [
            (-4, "0.0625"),
            (-2, "0.25"),
            (-1, "0.5"),
            (0, "1"),
            (1, "2"),
            (2, "4"),
            (4, "16"),
            (6, "64"),
        ]
        for step, val_s in steps_and_vals:
            val_f = float(val_s)
            for sign in ("<", "<=", "=<", "≤", "", "=", "==", ">=", "=>", "≥", ">"):
                expected = _rust_parse_mic_reference(val_f, sign)
                # Split sign (`measurement_sign` + `measurement_value`)
                row_split = {
                    "measurement_unit": "mg/L",
                    "measurement_sign": sign,
                    "measurement_value": val_s,
                }
                self.assertEqual(
                    cur.parse_mic_record(row_split),
                    expected,
                    f"split parity failed for sign={sign!r}, val={val_s}",
                )
                # Inline sign (`measurement_value = f"{sign}{val_s}"`)
                row_inline = {
                    "measurement_unit": "ug/mL",
                    "measurement_value": f"{sign}{val_s}",
                }
                self.assertEqual(
                    cur.parse_mic_record(row_inline),
                    expected,
                    f"inline parity failed for sign={sign!r}, val={val_s}",
                )

        # Explicit Bug #1 regression assertions at 4 mg/L (step = 2):
        # `< 4` means integer step <= 1 -> AtMost(1); `>= 4` means integer step >= 2 -> Above(1).
        self.assertEqual(cur.parse_mic_record({"measurement_unit": "mg/L", "measurement_value": "<4"}), (1, "left"))
        self.assertEqual(cur.parse_mic_record({"measurement_unit": "mg/L", "measurement_value": "<=4"}), (2, "left"))
        self.assertEqual(cur.parse_mic_record({"measurement_unit": "mg/L", "measurement_value": "=4"}), (2, "exact"))
        self.assertEqual(cur.parse_mic_record({"measurement_unit": "mg/L", "measurement_value": ">=4"}), (1, "right"))
        self.assertEqual(cur.parse_mic_record({"measurement_unit": "mg/L", "measurement_value": ">4"}), (2, "right"))

        # Combination drugs (e.g., TMP/SMX `>=8/152`, `<2/38`) parse the first component.
        self.assertEqual(cur.parse_mic_record({"measurement_unit": "mg/L", "measurement_value": "<2/38"}), (0, "left"))
        self.assertEqual(cur.parse_mic_record({"measurement_unit": "mg/L", "measurement_value": ">=8/152"}), (2, "right"))

    def test_bug2_above_scoring_matches_rust_y_ge_v_plus_1_convention(self) -> None:
        """`Censor::Above(v)` must be scored strictly as `Y >= v + 1` (tail `(v + 0.5, +inf)`)."""
        v = 4  # `> 16 mg/L` (or `>= 32 mg/L` after curate_t1 step - 1): true integer step >= 5.
        for pred, exp_ea_all, exp_hinge in [
            (5.5, 1.0, 0.0),
            (5.0, 1.0, 0.0),   # exact lower feasible boundary v + 1
            (4.5, 1.0, 0.5),
            (4.0, 1.0, 1.0),   # within +-1 dilution of v + 1 == 5 -> EA_all = 1, hinge = 1.0
            (3.9, 0.0, 1.1),   # outside +-1 dilution of v + 1 == 5 (old bug falsely gave EA_all = 1!)
            (3.0, 0.0, 2.0),
        ]:
            rows = [{"fold": 0, "log2": v, "censor": "Above", "resistant": True, "pred": pred}]
            ms = agg.score_mic_predictions(rows, "pred", sigma=1.0)
            self.assertEqual(ms["ea_all"], exp_ea_all, f"ea_all mismatch for Above({v}) at pred={pred}")
            self.assertAlmostEqual(ms["hinge_mae"], exp_hinge, places=12, msg=f"hinge mismatch at pred={pred}")
            self.assertAlmostEqual(
                ms["interval_nll"],
                _rust_aft_interval_nll_reference(pred, float(v), "right", 1.0),
                places=12,
            )
            self.assertAlmostEqual(ms["nll_censored"], ms["interval_nll"], places=12)

        # Tail center check: at mu = v + 0.5, P(Y* > v + 0.5) = 0.5 -> NLL == ln(2) for every sigma > 0.
        for sigma in (0.25, 0.5, 0.8315, 1.0, 1.5, 3.0):
            self.assertAlmostEqual(agg.aft_interval_nll(v + 0.5, float(v), "above", sigma), math.log(2.0), places=12)
            self.assertAlmostEqual(agg.aft_interval_nll(v + 0.5, float(v), "atmost", sigma), math.log(2.0), places=12)
            # Mirror symmetry across v + 0.5 between Above(v) and AtMost(v).
            for delta in (-5.0, -1.25, 0.0, 0.75, 4.0):
                self.assertAlmostEqual(
                    agg.aft_interval_nll(v + 0.5 + delta, float(v), "above", sigma),
                    agg.aft_interval_nll(v + 0.5 - delta, float(v), "atmost", sigma),
                    places=12,
                )

        # End-to-end curate_t1 -> aggregate_t1 round-trip for `>= 32 mg/L` (true step >= 5):
        parsed_ge32 = cur.parse_mic_record({"measurement_unit": "mg/L", "measurement_value": ">=32"})
        self.assertEqual(parsed_ge32, (4, "right"))
        log2_v, cens = parsed_ge32
        ms_exact_hit = agg.score_mic_predictions(
            [{"fold": 0, "log2": log2_v, "censor": cens, "resistant": True, "pred": 5.0}],
            "pred",
            sigma=1.0,
        )
        self.assertEqual(ms_exact_hit["ea_all"], 1.0)
        self.assertAlmostEqual(ms_exact_hit["hinge_mae"], 0.0, places=12)

        ms_miss = agg.score_mic_predictions(
            [{"fold": 0, "log2": log2_v, "censor": cens, "resistant": True, "pred": 3.5}],
            "pred",
            sigma=1.0,
        )
        self.assertEqual(ms_miss["ea_all"], 0.0)
        self.assertAlmostEqual(ms_miss["hinge_mae"], 1.5, places=12)

    def test_aft_interval_nll_parity_with_rust_across_modes_and_extreme_tails(self) -> None:
        """Exact parity between Python `aft_interval_nll` and Rust `gbt::aft_interval_nll`."""
        for sigma in (0.25, 0.75, 1.0, 2.0):
            for v in (-4.0, 0.0, 3.0):
                for mu in (-100.0, -6.0, v - 0.5, v, v + 0.5, v + 1.0, 100.0):
                    for py_c, ref_c in [("exact", "exact"), ("left", "left"), ("atmost", "left"), ("right", "right"), ("above", "right")]:
                        val = agg.aft_interval_nll(mu, v, py_c, sigma)
                        ref = _rust_aft_interval_nll_reference(mu, v, ref_c, sigma)
                        self.assertTrue(math.isfinite(val))
                        self.assertGreaterEqual(val, 0.0)
                        self.assertAlmostEqual(val, ref, places=12)

    def test_continuous_clinical_breakpoint_boundary_is_r_above_plus_half(self) -> None:
        """Clinical calls must use `mu > r_above + 0.5` (never `mu > r_above`)."""
        for r_above in (-3, -1, 0, 2, 4):
            # Strictly susceptible side including [r_above, r_above + 0.5]
            for mu_s in (r_above - 1.0, float(r_above), r_above + 0.25, r_above + 0.499999, r_above + 0.5):
                self.assertFalse(
                    agg.clinical_resistant_from_log2_mic(mu_s, r_above),
                    f"mu={mu_s} must be S at r_above={r_above} (boundary {r_above + 0.5})",
                )
            # Strictly resistant side (> r_above + 0.5)
            for mu_r in (r_above + 0.500001, r_above + 0.75, r_above + 1.0, r_above + 3.0):
                self.assertTrue(
                    agg.clinical_resistant_from_log2_mic(mu_r, r_above),
                    f"mu={mu_r} must be R at r_above={r_above} (boundary {r_above + 0.5})",
                )

        # Verify `score_mic_predictions` uses `r_above + 0.5` via a cohort sitting in (r_above, r_above + 0.5].
        rows = [
            {"fold": 0, "log2": 2, "censor": "Exact", "resistant": False, "pred": 2.25},
            {"fold": 0, "log2": 2, "censor": "Exact", "resistant": False, "pred": 2.50},
            {"fold": 0, "log2": 3, "censor": "Exact", "resistant": True, "pred": 2.51},
            {"fold": 0, "log2": 3, "censor": "Exact", "resistant": True, "pred": 3.10},
        ]
        ms = agg.score_mic_predictions(rows, "pred", sigma=1.0, breakpoint_step=2)
        self.assertEqual(ms["ca"], 1.0)
        self.assertEqual(ms["vme"], 0.0)
        self.assertEqual(ms["me"], 0.0)

    def test_monotone_median_invariance_2_pow_mu_zero_jensen_bias(self) -> None:
        """`2 ** mu` is strictly monotone and median-invariant in mg/L with zero Jensen bias."""
        self.assertAlmostEqual(agg.log2_mic_to_median_mg_per_l(0.0), 1.0, places=12)
        self.assertAlmostEqual(agg.log2_mic_to_median_mg_per_l(-2.0), 0.25, places=12)
        self.assertAlmostEqual(agg.log2_mic_to_median_mg_per_l(3.0), 8.0, places=12)
        self.assertAlmostEqual(agg.log2_mic_to_median_mg_per_l(0.5), math.sqrt(2.0), places=12)

        # Strict monotonicity across log2 MIC range.
        grid = np.linspace(-10.0, 10.0, 101)
        mgs = [agg.log2_mic_to_median_mg_per_l(float(x)) for x in grid]
        self.assertTrue(all(b > a > 0.0 for a, b in zip(mgs, mgs[1:])))

        # Zero Jensen bias under symmetric Logistic(mu, sigma) noise: median(2^{Y*}) == 2^{mu},
        # whereas E[2^{Y*}] is positively biased by Jensen's inequality.
        rng = np.random.default_rng(20261219)
        mu_true = 1.5
        expected_median = agg.log2_mic_to_median_mg_per_l(mu_true)
        u = rng.uniform(1e-6, 1.0 - 1e-6, size=200_000)
        eps = np.log(u / (1.0 - u))
        for sigma in (0.4, 0.8):
            y_mg = np.power(2.0, mu_true + sigma * eps)
            emp_med = float(np.median(y_mg))
            emp_mean = float(np.mean(y_mg))
            self.assertAlmostEqual(emp_med, expected_median, delta=0.03)
            self.assertGreater(emp_mean, expected_median * 1.10)

        # Quantile-invariant predictive interval preserves geometric symmetry around 2 ** mu.
        lo, hi = agg.log2_mic_quantile_interval_mg_per_l(mu_true, 0.8, level=0.80)
        self.assertLess(lo, expected_median)
        self.assertGreater(hi, expected_median)
        self.assertAlmostEqual(math.sqrt(lo * hi), expected_median, places=12)

        with self.assertRaises(ValueError):
            agg.log2_mic_to_median_mg_per_l(float("nan"))
        with self.assertRaises(ValueError):
            agg.log2_mic_to_median_mg_per_l(float("inf"))


if __name__ == "__main__":
    unittest.main()
