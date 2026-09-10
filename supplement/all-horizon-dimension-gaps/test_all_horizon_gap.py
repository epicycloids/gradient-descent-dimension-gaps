"""Regression tests for the all-horizon dimension-gap calculations."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path
from unittest.mock import patch


CHECKER = Path(__file__).with_name("verify_all_horizon_gap.py")
SPEC = importlib.util.spec_from_file_location("all_horizon_gap_checker", CHECKER)
if SPEC is None or SPEC.loader is None:  # pragma: no cover - import machinery guard
    raise RuntimeError(f"could not load {CHECKER}")
CHECKER_MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CHECKER_MODULE)


class AllHorizonGapTests(unittest.TestCase):
    def test_exact_symbolic_report(self) -> None:
        report = CHECKER_MODULE.verify()
        symbolic = report["symbolic_reductions"]
        self.assertEqual(report["status"], "verified")
        self.assertEqual(symbolic["center_performance_gap"], "93245589/3762500000")
        self.assertEqual(
            symbolic["continuity_envelope_error_cap"],
            "93245589/30100000000",
        )
        self.assertEqual(symbolic["scalar_envelope"], "191892227/4300000000")
        self.assertEqual(symbolic["witness_envelope"], "1902719123/30100000000")
        self.assertEqual(symbolic["envelope_separation"], "279736767/15050000000")
        self.assertEqual(symbolic["power_majorant_cap"], "10/9")
        self.assertEqual(symbolic["tail_interval_in_radius_units"], "[1/4,3/4]")
        self.assertEqual(
            symbolic["summable_positive_tail_budget"],
            "93245589/33412505000",
        )
        self.assertEqual(
            symbolic["summable_positive_tail_separation"],
            "279736767/15050000000",
        )

    def test_arbitrary_large_horizon_uses_the_same_reduction(self) -> None:
        horizon = 10**12 + 39
        report = CHECKER_MODULE.verify_horizon(horizon)
        self.assertEqual(report["horizon"], horizon)
        self.assertEqual(
            F(report["rho_M"]) * horizon,
            CHECKER_MODULE.PERFORMANCE_GAP / 20,
        )
        self.assertLess(F(report["geometric_power_majorant"]), F(10, 9))
        self.assertGreater(F(report["positive_tail_lower_endpoint"]), 0)
        self.assertLess(
            F(report["positive_tail_upper_endpoint"]),
            F(report["rho_M"]),
        )

    def test_invalid_horizons_are_rejected(self) -> None:
        for horizon in (2, 0, -1, 3.0, True):
            with self.subTest(horizon=horizon):
                with self.assertRaises(CHECKER_MODULE.VerificationError):
                    CHECKER_MODULE.verify_horizon(horizon)

    def test_center_value_tamper_is_rejected(self) -> None:
        with patch.object(
            CHECKER_MODULE,
            "COMMON_WITNESS_CENTER_VALUE",
            CHECKER_MODULE.COMMON_WITNESS_CENTER_VALUE + F(1, 1000),
        ):
            with self.assertRaises(CHECKER_MODULE.VerificationError):
                CHECKER_MODULE.verify()

    def test_update_factor_tamper_is_rejected(self) -> None:
        with patch.object(CHECKER_MODULE, "EXCEPTIONAL_UPDATE_FACTOR", F(3, 2)):
            with self.assertRaises(CHECKER_MODULE.VerificationError):
                CHECKER_MODULE.verify()

    def test_tail_budget_tamper_is_rejected(self) -> None:
        with patch.object(
            CHECKER_MODULE,
            "TAIL_MASS_BUDGET",
            CHECKER_MODULE.TAIL_MASS_BUDGET + F(1, 10**9),
        ):
            with self.assertRaises(CHECKER_MODULE.VerificationError):
                CHECKER_MODULE.verify()

    def test_power_majorant_tamper_is_rejected(self) -> None:
        with patch.object(
            CHECKER_MODULE,
            "geometric_power_majorant",
            return_value=F(1),
        ):
            with self.assertRaises(CHECKER_MODULE.VerificationError):
                CHECKER_MODULE.verify()

    def test_optimized_execution_is_rejected(self) -> None:
        completed = subprocess.run(
            [sys.executable, "-O", str(CHECKER)],
            check=False,
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn("optimized Python execution is not supported", completed.stderr)


if __name__ == "__main__":
    unittest.main()
