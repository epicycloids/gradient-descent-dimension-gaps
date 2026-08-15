"""Exact path-cover model and generator for the fixed N=3 scalar upper bound.

The model eliminates the function values from the scalar interpolation
inequalities, fixes x0=1 by reflection and homogeneity, and covers the
remaining four gradient variables with exact rational boxes.

Exit status zero is reserved for a complete cover of the initial box.
Diagnostic limits always produce a nonzero exit.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import subprocess
import sys
import time
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path


NVAR = 4
H = (Fraction(9, 5), Fraction(249, 100), Fraction(123, 100))
TARGET = Fraction(21, 500)
NODES = (0, 1, 2, 3, "s")
ROOT = (
    (Fraction(0), Fraction(1)),
    (Fraction(-4, 5), Fraction(1)),
    (Fraction(-149, 100), Fraction(149, 125)),
    (Fraction(-149, 100), Fraction(149, 125)),
)
ROOT_RADII = tuple((hi - lo) / 2 for lo, hi in ROOT)


@dataclass(frozen=True)
class Affine:
    const: Fraction
    linear: tuple[Fraction, ...]

    def __sub__(self, other: "Affine") -> "Affine":
        return Affine(
            self.const - other.const,
            tuple(a - b for a, b in zip(self.linear, other.linear)),
        )


@dataclass(frozen=True)
class Quadratic:
    """Polynomial c + l*z + sum_{i<=j} q[i,j] z_i z_j."""

    const: Fraction
    linear: tuple[Fraction, ...]
    quad: tuple[tuple[int, int, Fraction], ...]

    def __add__(self, other: "Quadratic") -> "Quadratic":
        q = {(i, j): c for i, j, c in self.quad}
        for i, j, c in other.quad:
            q[(i, j)] = q.get((i, j), Fraction(0)) + c
            if q[(i, j)] == 0:
                del q[(i, j)]
        return Quadratic(
            self.const + other.const,
            tuple(a + b for a, b in zip(self.linear, other.linear)),
            tuple((i, j, q[i, j]) for i, j in sorted(q)),
        )

    def scale(self, factor: Fraction) -> "Quadratic":
        factor = Fraction(factor)
        return Quadratic(
            factor * self.const,
            tuple(factor * a for a in self.linear),
            tuple((i, j, factor * c) for i, j, c in self.quad),
        )

    def value(self, point: tuple[Fraction, ...]) -> Fraction:
        out = self.const
        out += sum(a * z for a, z in zip(self.linear, point))
        out += sum(c * point[i] * point[j] for i, j, c in self.quad)
        return out

    def centered_bounds(
        self, box: tuple[tuple[Fraction, Fraction], ...]
    ) -> tuple[Fraction, Fraction]:
        """A rigorous centered-form enclosure on a rational box."""

        mid = tuple((lo + hi) / 2 for lo, hi in box)
        rad = tuple((hi - lo) / 2 for lo, hi in box)
        return self.centered_bounds_at(mid, rad)

    def centered_bounds_at(
        self,
        mid: tuple[Fraction, ...],
        rad: tuple[Fraction, ...],
    ) -> tuple[Fraction, Fraction]:
        """A centered-form enclosure with precomputed midpoint and radii."""

        grad = list(self.linear)
        remainder = Fraction(0)
        for i, j, c in self.quad:
            if i == j:
                grad[i] += 2 * c * mid[i]
                remainder += abs(c) * rad[i] * rad[i]
            else:
                grad[i] += c * mid[j]
                grad[j] += c * mid[i]
                remainder += abs(c) * rad[i] * rad[j]
        deviation = remainder + sum(abs(g) * r for g, r in zip(grad, rad))
        center = self.value(mid)
        return center - deviation, center + deviation


def affine_const(value: Fraction) -> Affine:
    return Affine(Fraction(value), (Fraction(0),) * NVAR)


def affine_var(index: int) -> Affine:
    linear = [Fraction(0)] * NVAR
    linear[index] = Fraction(1)
    return Affine(Fraction(0), tuple(linear))


def multiply(a: Affine, b: Affine) -> Quadratic:
    linear = tuple(a.const * y + b.const * x for x, y in zip(a.linear, b.linear))
    q: dict[tuple[int, int], Fraction] = {}
    for i in range(NVAR):
        for j in range(i, NVAR):
            coefficient = a.linear[i] * b.linear[j]
            if i != j:
                coefficient += a.linear[j] * b.linear[i]
            if coefficient:
                q[(i, j)] = coefficient
    return Quadratic(
        a.const * b.const,
        linear,
        tuple((i, j, q[i, j]) for i, j in sorted(q)),
    )


G = tuple(affine_var(i) for i in range(NVAR))
ZERO = affine_const(Fraction(0))


def _positions() -> tuple[Affine, ...]:
    positions = [affine_const(Fraction(1))]
    for i in range(3):
        previous = positions[-1]
        positions.append(
            Affine(
                previous.const,
                tuple(
                    coefficient - (H[i] if k == i else 0)
                    for k, coefficient in enumerate(previous.linear)
                ),
            )
        )
    return tuple(positions)


X = _positions()


def node_x(node: int | str) -> Affine:
    return ZERO if node == "s" else X[node]


def node_g(node: int | str) -> Affine:
    return ZERO if node == "s" else G[node]


def edge_weight(source: int | str, target: int | str) -> Quadratic:
    """Upper difference weight f_target - f_source."""

    gi = node_g(source)
    gj = node_g(target)
    dx = node_x(target) - node_x(source)
    dg = gi - gj
    return multiply(gj, dx) + multiply(dg, dg).scale(Fraction(-1, 2))


def gradient_feasibility(i: int | str, j: int | str) -> Quadratic:
    """Necessary scalar interpolation inequality

    (g_i-g_j)(x_i-x_j) - (g_i-g_j)^2 >= 0.
    """

    dg = node_g(i) - node_g(j)
    dx = node_x(i) - node_x(j)
    return multiply(dg, dx) + multiply(dg, dg).scale(Fraction(-1))


def _paths() -> tuple[tuple[int | str, ...], ...]:
    paths: list[tuple[int | str, ...]] = [("s", 3)]
    inner = (0, 1, 2)
    for length in range(1, len(inner) + 1):
        for middle in itertools.permutations(inner, length):
            paths.append(("s", *middle, 3))
    return tuple(paths)


PATHS = _paths()
PATH_POLYS = tuple(
    sum(
        (edge_weight(a, b) for a, b in zip(path[:-1], path[1:])),
        Quadratic(Fraction(0), (Fraction(0),) * NVAR, ()),
    )
    for path in PATHS
)
FEASIBILITY_POLYS = tuple(
    gradient_feasibility(i, j)
    for i, j in itertools.combinations(NODES, 2)
)


def classify(
    box: tuple[tuple[Fraction, Fraction], ...]
) -> tuple[str, int | None, Fraction]:
    """Classify a box by an infeasibility witness or a path upper bound."""

    mid = tuple((lo + hi) / 2 for lo, hi in box)
    rad = tuple((hi - lo) / 2 for lo, hi in box)
    for index, polynomial in enumerate(FEASIBILITY_POLYS):
        _, upper = polynomial.centered_bounds_at(mid, rad)
        if upper < 0:
            return "infeasible", index, upper
    best_index = None
    best_upper = None
    for index, polynomial in enumerate(PATH_POLYS):
        _, upper = polynomial.centered_bounds_at(mid, rad)
        if upper <= TARGET:
            return "path", index, upper
        if best_upper is None or upper < best_upper:
            best_index = index
            best_upper = upper
    if best_upper is None:
        raise RuntimeError("path family is empty")
    return "split", best_index, best_upper


def split_box(
    box: tuple[tuple[Fraction, Fraction], ...]
) -> tuple[
    tuple[tuple[Fraction, Fraction], ...],
    tuple[tuple[Fraction, Fraction], ...],
]:
    return split_box_at(box, choose_split_index(box))


def choose_split_index(
    box: tuple[tuple[Fraction, Fraction], ...]
) -> int:
    normalized = [
        ((hi - lo) / ROOT_RADII[index], -index)
        for index, (lo, hi) in enumerate(box)
    ]
    _, negative_index = max(normalized)
    return -negative_index


def split_box_at(
    box: tuple[tuple[Fraction, Fraction], ...], index: int
) -> tuple[
    tuple[tuple[Fraction, Fraction], ...],
    tuple[tuple[Fraction, Fraction], ...],
]:
    if index < 0 or index >= NVAR:
        raise ValueError(f"invalid split index: {index}")
    lo, hi = box[index]
    if not lo < hi:
        raise ValueError("cannot split a degenerate interval")
    mid = (lo + hi) / 2
    left = list(box)
    right = list(box)
    left[index] = (lo, mid)
    right[index] = (mid, hi)
    return tuple(left), tuple(right)


def fraction_json(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def source_hash() -> str:
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def git_state() -> dict[str, object]:
    root = Path(__file__).resolve().parents[2]

    def run(*args: str) -> str:
        result = subprocess.run(
            ["git", *args],
            cwd=root,
            check=True,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        return result.stdout.strip()

    try:
        return {
            "commit": run("rev-parse", "HEAD"),
            "dirty": bool(run("status", "--porcelain")),
        }
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None, "dirty": None}


def write_report(path: Path, report: dict[str, object]) -> None:
    if path.exists():
        raise FileExistsError(f"refusing to overwrite report: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, sort_keys=True)
        handle.write("\n")


def complete_root_box_cover(frontier_count: int, max_boxes: int | None) -> bool:
    """Whether an invocation may certify a complete root-box cover."""

    return frontier_count == 0 and max_boxes is None


def clean_provenance(
    source_at_start: str,
    source_at_end: str,
    git_at_start: dict[str, object],
    git_at_end: dict[str, object],
) -> bool:
    """Whether a run used one unchanged source from one clean Git commit."""

    return (
        source_at_start == source_at_end
        and isinstance(git_at_start.get("commit"), str)
        and git_at_start.get("dirty") is False
        and git_at_end == git_at_start
    )


def verify(
    max_boxes: int | None = None, transcript: list[str] | None = None
) -> dict[str, object]:
    source_at_start = source_hash()
    git_at_start = git_state()
    queue: list[
        tuple[tuple[tuple[Fraction, Fraction], ...], int]
    ] = [(ROOT, 0)]
    processed = 0
    infeasible = 0
    path_certified = 0
    max_depth = 0
    path_counts = [0] * len(PATHS)
    started = time.monotonic()

    while queue:
        if max_boxes is not None and processed >= max_boxes:
            break
        box, depth = queue.pop()
        processed += 1
        max_depth = max(max_depth, depth)
        kind, witness, _ = classify(box)
        if kind == "infeasible":
            if witness is None:
                raise RuntimeError("missing infeasibility witness")
            infeasible += 1
            if transcript is not None:
                transcript.append(f"i{witness}")
        elif kind == "path":
            path_certified += 1
            if witness is None:
                raise RuntimeError("missing path witness")
            path_counts[witness] += 1
            if transcript is not None:
                transcript.append(f"p{witness}")
        else:
            split_index = choose_split_index(box)
            left, right = split_box_at(box, split_index)
            if transcript is not None:
                transcript.append(f"s{split_index}")
            queue.append((right, depth + 1))
            queue.append((left, depth + 1))

    source_at_end = source_hash()
    git_at_end = git_state()
    provenance_stable = clean_provenance(
        source_at_start, source_at_end, git_at_start, git_at_end
    )
    # Supplying a processing cap is a diagnostic request even when the current
    # implementation happens to empty its queue before reaching that cap.
    complete = (
        complete_root_box_cover(len(queue), max_boxes) and provenance_stable
    )
    return {
        "schema_version": "gd.n3-w1-path-cover.v1",
        "root_box_cover_certified": complete,
        "statement": (
            "complete root-box cover for schedule "
            "(9/5,249/100,123/100) at target 21/500"
        ),
        "schedule": [fraction_json(value) for value in H],
        "target": fraction_json(TARGET),
        "processed_boxes": processed,
        "infeasible_leaves": infeasible,
        "path_certified_leaves": path_certified,
        "frontier_boxes": len(queue),
        "max_depth": max_depth,
        "path_counts": path_counts,
        "path_count": len(PATHS),
        "feasibility_polynomial_count": len(FEASIBILITY_POLYS),
        "diagnostic_max_boxes": max_boxes,
        "transcript_tokens": len(transcript) if transcript is not None else None,
        "elapsed_seconds": time.monotonic() - started,
        "python": sys.version,
        "source_sha256": source_at_start,
        "source_sha256_at_end": source_at_end,
        "git": git_at_start,
        "git_at_end": git_at_end,
        "provenance_stable": provenance_stable,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--max-boxes",
        type=int,
        help="diagnostic processing cap; any use prevents a complete-cover result",
    )
    parser.add_argument("--report", type=Path)
    parser.add_argument(
        "--certificate",
        type=Path,
        help="write a compact checked-tree transcript after a complete run",
    )
    return parser.parse_args()


def certificate_payload(transcript: list[str], report: dict[str, object]) -> dict[str, object]:
    if not report["root_box_cover_certified"]:
        raise ValueError("cannot write a certificate for an incomplete run")
    return {
        "schema_version": "gd.n3-w1-path-cover-certificate.v2",
        "schedule": [fraction_json(value) for value in H],
        "target": fraction_json(TARGET),
        "root": [
            [fraction_json(lo), fraction_json(hi)]
            for lo, hi in ROOT
        ],
        "model_source_sha256": report["source_sha256"],
        "tokens": transcript,
    }


def write_json_exclusive(path: Path, payload: dict[str, object]) -> None:
    if path.exists():
        raise FileExistsError(f"refusing to overwrite: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def validate_output_paths(*paths: Path | None) -> None:
    """Fail before a long run if an output cannot be written unambiguously."""

    requested = [path for path in paths if path is not None]
    resolved = [path.resolve() for path in requested]
    if len(set(resolved)) != len(resolved):
        raise ValueError("certificate and report paths must be distinct")
    for path in requested:
        if path.exists():
            raise FileExistsError(f"refusing to overwrite: {path}")


def main() -> int:
    args = parse_args()
    if args.max_boxes is not None and args.max_boxes <= 0:
        raise ValueError("--max-boxes must be positive")
    validate_output_paths(args.certificate, args.report)
    transcript: list[str] | None = [] if args.certificate is not None else None
    report = verify(max_boxes=args.max_boxes, transcript=transcript)
    if args.certificate is not None:
        if transcript is None:
            raise RuntimeError("transcript collection was not initialized")
        payload = certificate_payload(transcript, report)
        write_json_exclusive(args.certificate, payload)
        report["certificate_sha256"] = hashlib.sha256(
            args.certificate.read_bytes()
        ).hexdigest()
        report["certificate_tokens"] = len(transcript)
    if args.report is not None:
        write_report(args.report, report)
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["root_box_cover_certified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
