"""Fail-closed verifier for a compact N=3 W_1 path-cover transcript."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from fractions import Fraction
from pathlib import Path

import path_cover as pc


EXPECTED_KEYS = {
    "schema_version",
    "schedule",
    "target",
    "root",
    "model_source_sha256",
    "tokens",
}
TOKEN_RE = re.compile(r"[ips](?:0|[1-9][0-9]*)")
SOURCE_HASH_RE = re.compile(r"[0-9a-f]{64}")
EXPECTED_H = (Fraction(9, 5), Fraction(249, 100), Fraction(123, 100))
EXPECTED_TARGET = Fraction(21, 500)
EXPECTED_ROOT = (
    (Fraction(0), Fraction(1)),
    (Fraction(-4, 5), Fraction(1)),
    (Fraction(-149, 100), Fraction(149, 125)),
    (Fraction(-149, 100), Fraction(149, 125)),
)


class CertificateError(ValueError):
    pass


def reject_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise CertificateError(f"duplicate JSON key: {key}")
        out[key] = value
    return out


def validate_imported_model() -> None:
    if pc.H != EXPECTED_H:
        raise CertificateError("imported model schedule does not match the theorem")
    if pc.TARGET != EXPECTED_TARGET:
        raise CertificateError("imported model target does not match the theorem")
    if pc.ROOT != EXPECTED_ROOT:
        raise CertificateError("imported model root does not match the theorem")
    if pc.NVAR != 4 or len(pc.PATH_POLYS) != 16:
        raise CertificateError("imported model has an unexpected path structure")
    if len(pc.FEASIBILITY_POLYS) != 10:
        raise CertificateError("imported model has an unexpected feasibility structure")


def load_certificate_bytes(raw: bytes) -> dict:
    try:
        encoded = raw.decode("utf-8")
        payload = json.loads(encoded, object_pairs_hook=reject_duplicate_keys)
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise CertificateError(f"invalid certificate JSON: {exc}") from exc
    if not isinstance(payload, dict):
        raise CertificateError("certificate root must be an object")
    if set(payload) != EXPECTED_KEYS:
        missing = sorted(EXPECTED_KEYS - set(payload))
        unknown = sorted(set(payload) - EXPECTED_KEYS)
        raise CertificateError(f"schema mismatch; missing={missing}, unknown={unknown}")
    if payload["schema_version"] != "gd.n3-w1-path-cover-certificate.v2":
        raise CertificateError("unsupported schema version")
    if payload["schedule"] != [pc.fraction_json(value) for value in EXPECTED_H]:
        raise CertificateError("schedule mismatch")
    if payload["target"] != pc.fraction_json(EXPECTED_TARGET):
        raise CertificateError("target mismatch")
    expected_root = [
        [pc.fraction_json(lo), pc.fraction_json(hi)]
        for lo, hi in EXPECTED_ROOT
    ]
    if payload["root"] != expected_root:
        raise CertificateError("root box mismatch")
    if not isinstance(payload["model_source_sha256"], str):
        raise CertificateError("model source hash must be a string")
    if not SOURCE_HASH_RE.fullmatch(payload["model_source_sha256"]):
        raise CertificateError("malformed model source hash")
    if payload["model_source_sha256"] != pc.source_hash():
        raise CertificateError("model source hash mismatch")
    if not isinstance(payload["tokens"], list) or not all(
        isinstance(token, str) and TOKEN_RE.fullmatch(token)
        for token in payload["tokens"]
    ):
        raise CertificateError("malformed transcript token")
    validate_imported_model()
    return payload


def load_certificate(path: Path) -> dict:
    return load_certificate_bytes(path.read_bytes())


def verify_box_tokens(tokens, root) -> dict[str, object]:
    stack = [(root, 0)]
    infeasible = 0
    path_leaves = 0
    splits = 0
    max_depth = 0

    for position, token in enumerate(tokens):
        if not isinstance(token, str) or not TOKEN_RE.fullmatch(token):
            raise CertificateError(f"malformed token at position {position}")
        if not stack:
            raise CertificateError(f"extra token at position {position}")
        box, depth = stack.pop()
        max_depth = max(max_depth, depth)
        kind = token[0]
        index = int(token[1:])
        if kind == "i":
            if index >= len(pc.FEASIBILITY_POLYS):
                raise CertificateError(f"invalid infeasibility witness at {position}")
            _, upper = pc.FEASIBILITY_POLYS[index].centered_bounds(box)
            if not upper < 0:
                raise CertificateError(f"failed infeasibility witness at {position}")
            infeasible += 1
        elif kind == "p":
            if index >= len(pc.PATH_POLYS):
                raise CertificateError(f"invalid path witness at {position}")
            _, upper = pc.PATH_POLYS[index].centered_bounds(box)
            if not upper <= pc.TARGET:
                raise CertificateError(f"failed path witness at {position}")
            path_leaves += 1
        elif kind == "s":
            if index >= pc.NVAR:
                raise CertificateError(f"invalid split index at {position}")
            left, right = pc.split_box_at(box, index)
            stack.append((right, depth + 1))
            stack.append((left, depth + 1))
            splits += 1
        else:
            raise CertificateError(f"unknown token kind at position {position}")

    if stack:
        raise CertificateError(f"incomplete transcript; {len(stack)} boxes remain")
    return {
        "box_cover_certified": True,
        "tokens": len(tokens),
        "split_nodes": splits,
        "infeasible_leaves": infeasible,
        "path_leaves": path_leaves,
        "max_depth": max_depth,
    }


def verify_tokens(tokens) -> dict[str, object]:
    """Verify a transcript for the fixed theorem and its complete root box."""

    validate_imported_model()
    report = verify_box_tokens(tokens, EXPECTED_ROOT)
    report["root_box_cover_certified"] = report.pop("box_cover_certified")
    return report


def source_hash() -> str:
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--report", type=Path)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    verifier_source_at_start = source_hash()
    model_source_at_start = pc.source_hash()
    certificate_bytes = args.certificate.read_bytes()
    payload = load_certificate_bytes(certificate_bytes)
    if payload["model_source_sha256"] != model_source_at_start:
        raise CertificateError("model source changed while loading certificate")
    report = verify_tokens(payload["tokens"])
    model_source_at_end = pc.source_hash()
    verifier_source_at_end = source_hash()
    if model_source_at_end != model_source_at_start:
        raise CertificateError("model source changed during transcript replay")
    if verifier_source_at_end != verifier_source_at_start:
        raise CertificateError("verifier source changed during transcript replay")
    report.update(
        {
            "schema_version": "gd.n3-w1-path-cover-verification.v1",
            "statement": (
                "complete root-box cover for schedule "
                "(9/5,249/100,123/100) at target 21/500"
            ),
            "certificate_sha256": hashlib.sha256(certificate_bytes).hexdigest(),
            "verifier_source_sha256": verifier_source_at_start,
            "verifier_source_sha256_at_end": verifier_source_at_end,
            "model_source_sha256": model_source_at_start,
            "model_source_sha256_at_end": model_source_at_end,
            "provenance_stable": True,
        }
    )
    if args.report is not None:
        pc.write_json_exclusive(args.report, report)
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
