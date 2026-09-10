"""Regression tests for the three-step interpolation and perturbation checks."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path
from unittest.mock import patch


CHECKER = Path(__file__).with_name("verify_robust_potential_gap.py")
SPEC = importlib.util.spec_from_file_location("robust_potential_checker", CHECKER)
if SPEC is None or SPEC.loader is None:  # pragma: no cover - import machinery guard
    raise RuntimeError(f"could not load {CHECKER}")
CHECKER_MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CHECKER_MODULE)


class RobustPotentialGapTests(unittest.TestCase):
    def test_exact_report(self) -> None:
        report = CHECKER_MODULE.verify()
        self.assertEqual(report["status"], "verified")
        self.assertEqual(report["pointwise_cube_radius"], "1/59")
        self.assertEqual(report["common_witness_cube_radius"], "3/196")
        self.assertEqual(report["pointwise_directed_vertex_slacks"], 160)
        self.assertEqual(report["simple_directed_cycles"], 84)
        self.assertEqual(report["simple_terminal_paths"], 16)
        self.assertEqual(report["fixed_geometry_exact_radius"], "1/59")
        self.assertEqual(
            report["direct_terminal_edge_center_margin"],
            "32741/14750000",
        )
        self.assertEqual(
            report["direct_terminal_edge_sensitivity_l1"],
            "32741/250000",
        )
        self.assertEqual(
            report["pointwise_scalar_upper"],
            "15507969961/242347220000",
        )
        self.assertEqual(
            report["pointwise_gap"],
            "7625162177/75733506250000",
        )
        self.assertEqual(report["common_witness_gap"], "87399/20000000000")
        self.assertEqual(
            report["center_locations"]["3"],
            ["-649/50000", "-30473/50000"],
        )
        self.assertEqual(report["exceptional_update_factor"], "149/100")

    def test_terminal_value_tamper_is_rejected(self) -> None:
        tampered = dict(CHECKER_MODULE.ROBUST_VALUES)
        tampered["3"] += F(1, 100)
        with patch.object(CHECKER_MODULE, "ROBUST_VALUES", tampered):
            with self.assertRaises(CHECKER_MODULE.VerificationError):
                CHECKER_MODULE.verify()

    def test_radius_tamper_is_rejected(self) -> None:
        with patch.object(CHECKER_MODULE, "POINTWISE_RADIUS", F(1, 58)):
            with self.assertRaises(CHECKER_MODULE.VerificationError):
                CHECKER_MODULE.verify()

    def test_center_location_table_tamper_is_rejected(self) -> None:
        tampered = dict(CHECKER_MODULE.CENTER_LOCATIONS)
        tampered["3"] = (
            tampered["3"][0],
            tampered["3"][1] + F(1, 10**9),
        )
        with patch.object(CHECKER_MODULE, "CENTER_LOCATIONS", tampered):
            with self.assertRaises(CHECKER_MODULE.VerificationError):
                CHECKER_MODULE.verify()

    def test_common_witness_regime_checks_each_boundary(self) -> None:
        CHECKER_MODULE.verify_common_witness_regime(
            CHECKER_MODULE.CENTER,
            CHECKER_MODULE.COMMON_WITNESS_RADIUS,
        )
        radius = CHECKER_MODULE.COMMON_WITNESS_RADIUS
        invalid_cases = {
            "first_step": ((radius / 2, F(249, 100), F(123, 100)), radius),
            "second_step": ((F(9, 5), 2 + radius / 2, F(123, 100)), radius),
            "third_step": ((F(9, 5), F(249, 100), 2 - radius / 2), radius),
            "scalar_radius": ((F(1), F(3), F(1)), F(39, 50)),
        }
        for name, (center, invalid_radius) in invalid_cases.items():
            with self.subTest(name=name):
                with self.assertRaises(CHECKER_MODULE.VerificationError):
                    CHECKER_MODULE.verify_common_witness_regime(
                        center,
                        invalid_radius,
                    )

    def test_path_and_cycle_enumerations_are_complete(self) -> None:
        self.assertEqual(len(CHECKER_MODULE.simple_terminal_paths()), 16)
        self.assertEqual(len(CHECKER_MODULE.simple_directed_cycles()), 84)

    def test_duplicate_enumerations_are_rejected(self) -> None:
        original_paths = CHECKER_MODULE.simple_terminal_paths()
        original_cycles = CHECKER_MODULE.simple_directed_cycles()
        original_vertices = CHECKER_MODULE.cube_vertices(
            CHECKER_MODULE.POINTWISE_RADIUS
        )
        corruptions = (
            patch.object(
                CHECKER_MODULE,
                "simple_terminal_paths",
                return_value=(original_paths[0],) * 16,
            ),
            patch.object(
                CHECKER_MODULE,
                "simple_directed_cycles",
                return_value=(original_cycles[0],) * 84,
            ),
            patch.object(
                CHECKER_MODULE,
                "cube_vertices",
                return_value=(original_vertices[0],) * 8,
            ),
        )
        for corruption in corruptions:
            with self.subTest(corruption=type(corruption).__name__):
                with corruption:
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
