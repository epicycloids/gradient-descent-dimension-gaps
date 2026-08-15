"""Lightweight exact tests for path_cover.py."""

import json
import itertools
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

import path_cover as pc
import verify_path_certificate as pvc


class PathCoverTests(unittest.TestCase):
    def test_path_family_and_feasibility_family(self):
        self.assertEqual(len(pc.PATHS), 16)
        self.assertEqual(len(set(pc.PATHS)), 16)
        self.assertEqual(len(pc.FEASIBILITY_POLYS), 10)

    def test_positions_use_the_fixed_schedule(self):
        point = (
            Fraction(1, 10),
            Fraction(1, 20),
            Fraction(-1, 30),
            Fraction(1, 40),
        )
        xs = [x.const + sum(a * z for a, z in zip(x.linear, point)) for x in pc.X]
        self.assertEqual(xs[0], 1)
        self.assertEqual(xs[1], xs[0] - pc.H[0] * point[0])
        self.assertEqual(xs[2], xs[1] - pc.H[1] * point[1])
        self.assertEqual(xs[3], xs[2] - pc.H[2] * point[2])

    def test_edge_weight_matches_direct_formula(self):
        point = (
            Fraction(1, 10),
            Fraction(1, 20),
            Fraction(-1, 30),
            Fraction(1, 40),
        )
        xs = [x.const + sum(a * z for a, z in zip(x.linear, point)) for x in pc.X]
        for i, j in itertools.permutations(pc.NODES, 2):
            xi = Fraction(0) if i == "s" else xs[i]
            xj = Fraction(0) if j == "s" else xs[j]
            gi = Fraction(0) if i == "s" else point[i]
            gj = Fraction(0) if j == "s" else point[j]
            expected = gj * (xj - xi) - (gi - gj) ** 2 / 2
            self.assertEqual(pc.edge_weight(i, j).value(point), expected)

    def test_centered_bounds_contain_grid_points(self):
        box = (
            (Fraction(0), Fraction(1, 5)),
            (Fraction(-1, 10), Fraction(1, 10)),
            (Fraction(-1, 5), Fraction(1, 5)),
            (Fraction(0), Fraction(1, 4)),
        )
        for polynomial in pc.PATH_POLYS + pc.FEASIBILITY_POLYS:
            lower, upper = polynomial.centered_bounds(box)
            for point in itertools.product(*[(lo, hi) for lo, hi in box]):
                value = polynomial.value(point)
                self.assertLessEqual(lower, value)
                self.assertLessEqual(value, upper)

    def test_huber_point_has_exact_shortest_path_value(self):
        t = Fraction(25, 301)
        point = (t, t, t, t)
        values = [polynomial.value(point) for polynomial in pc.PATH_POLYS]
        self.assertEqual(min(values), Fraction(25, 602))
        self.assertLess(min(values), pc.TARGET)
        self.assertTrue(
            all(polynomial.value(point) >= 0 for polynomial in pc.FEASIBILITY_POLYS)
        )

    def test_diagnostic_limit_fails_closed(self):
        report = pc.verify(max_boxes=1)
        self.assertFalse(report["root_box_cover_certified"])
        self.assertGreater(report["frontier_boxes"], 0)
        self.assertFalse(pc.complete_root_box_cover(0, 10**9))
        self.assertTrue(pc.complete_root_box_cover(0, None))

    def test_transcript_verifier_accepts_exact_path_leaf(self):
        t = Fraction(25, 301)
        point_box = tuple((t, t) for _ in range(pc.NVAR))
        values = [polynomial.value((t, t, t, t)) for polynomial in pc.PATH_POLYS]
        witness = min(range(len(values)), key=values.__getitem__)
        report = pvc.verify_box_tokens([f"p{witness}"], root=point_box)
        self.assertTrue(report["box_cover_certified"])
        self.assertNotIn("root_box_cover_certified", report)

    def test_transcript_verifier_rejects_incomplete_tree(self):
        with self.assertRaises(pvc.CertificateError):
            pvc.verify_tokens(["s0"])

    def test_transcript_verifier_rejects_extra_token(self):
        t = Fraction(25, 301)
        point_box = tuple((t, t) for _ in range(pc.NVAR))
        values = [polynomial.value((t, t, t, t)) for polynomial in pc.PATH_POLYS]
        witness = min(range(len(values)), key=values.__getitem__)
        with self.assertRaises(pvc.CertificateError):
            pvc.verify_box_tokens(
                [f"p{witness}", f"p{witness}"], root=point_box
            )

    def test_direct_token_verifier_rejects_bad_grammar_and_indices(self):
        for token in ("x0", "s4", "i10", "p16", "p01"):
            with self.subTest(token=token), self.assertRaises(pvc.CertificateError):
                pvc.verify_tokens([token])

    def test_transcript_verifier_rejects_false_leaf_witness(self):
        bad_path = next(
            index
            for index, polynomial in enumerate(pc.PATH_POLYS)
            if polynomial.centered_bounds(pc.ROOT)[1] > pc.TARGET
        )
        with self.assertRaises(pvc.CertificateError):
            pvc.verify_tokens([f"p{bad_path}"])

    def test_certificate_loader_requires_exact_model_source(self):
        report = {
            "root_box_cover_certified": True,
            "source_sha256": "0" * 64,
        }
        payload = pc.certificate_payload([], report)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "certificate.json"
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaises(pvc.CertificateError):
                pvc.load_certificate(path)

    def test_certificate_loader_rejects_duplicate_keys(self):
        raw = b'{"schema_version": "a", "schema_version": "b"}'
        with self.assertRaises(pvc.CertificateError):
            pvc.load_certificate_bytes(raw)

    def test_fixed_verifier_constants_match_imported_model(self):
        pvc.validate_imported_model()
        self.assertEqual(pvc.EXPECTED_H, pc.H)
        self.assertEqual(pvc.EXPECTED_TARGET, pc.TARGET)
        self.assertEqual(pvc.EXPECTED_ROOT, pc.ROOT)

    def test_asymmetric_root_endpoints(self):
        x1_candidates = (Fraction(-4, 5), Fraction(0), Fraction(1))
        x2_candidates = tuple(
            x1 * (1 - pc.H[1] * t)
            for x1 in x1_candidates
            for t in (Fraction(0), Fraction(1))
        )
        self.assertEqual(min(x2_candidates), pc.ROOT[2][0])
        self.assertEqual(max(x2_candidates), pc.ROOT[2][1])

        x3_candidates = tuple(
            x2 * (1 - pc.H[2] * t)
            for x2 in pc.ROOT[2]
            for t in (Fraction(0), Fraction(1))
        )
        self.assertGreaterEqual(min(x3_candidates), pc.ROOT[3][0])
        self.assertLessEqual(max(x3_candidates), pc.ROOT[3][1])

    def test_clean_provenance_contract(self):
        source = "a" * 64
        clean = {"commit": "b" * 40, "dirty": False}
        self.assertTrue(pc.clean_provenance(source, source, clean, clean.copy()))
        self.assertFalse(pc.clean_provenance(source, "c" * 64, clean, clean))
        self.assertFalse(
            pc.clean_provenance(
                source,
                source,
                {"commit": "b" * 40, "dirty": True},
                {"commit": "b" * 40, "dirty": True},
            )
        )
        self.assertFalse(
            pc.clean_provenance(
                source,
                source,
                {"commit": None, "dirty": None},
                {"commit": None, "dirty": None},
            )
        )

    def test_output_paths_are_preflighted(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "same.json"
            with self.assertRaises(ValueError):
                pc.validate_output_paths(path, path)
            path.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                pc.validate_output_paths(path)


if __name__ == "__main__":
    unittest.main()
