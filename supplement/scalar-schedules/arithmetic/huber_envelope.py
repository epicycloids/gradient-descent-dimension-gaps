"""Exact scale envelope for scalar Huber functions, not all convex functions.

For rational schedules, propagate the piecewise affine normalized trajectory
and maximize its terminal Huber value divided by the initial scale squared.
The positive/negative threshold ratio is fixed and can be asymmetric.
The number of monotonicity pieces can grow rapidly; max_pieces is a deliberate
local-compute limit, not an approximation. No solver is used.
"""

from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True)
class Piece:
    lo: F
    hi: F | None
    a: F
    b: F


def split(piece, negative_ratio=F(1)):
    """Split where the current normalized iterate crosses either Huber kink."""
    cuts = [piece.lo]
    if piece.a:
        for value in (-negative_ratio, F(1)):
            z = (value - piece.b) / piece.a
            if z > piece.lo and (piece.hi is None or z < piece.hi):
                cuts.append(z)
    cuts = sorted(set(cuts)) + [piece.hi]
    for lo, hi in zip(cuts, cuts[1:]):
        probe = lo + 1 if hi is None else (lo + hi) / 2
        y = piece.a * probe + piece.b
        regime = 1 if y > 1 else -1 if y < -negative_ratio else 0
        yield Piece(lo, hi, piece.a, piece.b), regime


def trajectory_map(schedule, max_pieces=20000, negative_ratio=F(1)):
    negative_ratio = F(negative_ratio)
    if negative_ratio <= 0:
        raise ValueError("The threshold ratio must be positive")
    pieces = [Piece(F(0), None, F(1), F(0))]
    peak = 1
    for step in map(F, schedule):
        updated = []
        for piece in pieces:
            for part, regime in split(piece, negative_ratio):
                a, b = part.a, part.b
                if regime:
                    b -= step * (1 if regime > 0 else -negative_ratio)
                else:
                    a *= 1 - step
                    b *= 1 - step
                if updated and updated[-1].a == a and updated[-1].b == b:
                    previous = updated.pop()
                    updated.append(Piece(previous.lo, part.hi, a, b))
                else:
                    updated.append(Piece(part.lo, part.hi, a, b))
                if len(updated) > max_pieces:
                    raise RuntimeError("Exact piece count exceeds local-compute limit")
        pieces = updated
        peak = max(peak, len(pieces))
    return pieces, peak


def huber(value, threshold=F(1), negative_ratio=F(1)):
    value, threshold, negative_ratio = map(F, (value, threshold, negative_ratio))
    if threshold <= 0 or negative_ratio <= 0:
        raise ValueError("Huber thresholds must be positive")
    magnitude = abs(value)
    clipped = min(magnitude, threshold if value >= 0 else threshold * negative_ratio)
    return clipped * magnitude - clipped * clipped / 2


def direct_value(schedule, threshold, initial=F(1), negative_ratio=F(1)):
    x = F(initial)
    threshold = F(threshold)
    negative_ratio = F(negative_ratio)
    for step in map(F, schedule):
        x -= step * max(-threshold * negative_ratio, min(x, threshold))
    return huber(x, threshold, negative_ratio), x


def envelope(schedule, max_pieces=20000, negative_ratio=F(1)):
    """Return exact maximum and a realizing threshold at initial point one."""
    schedule = tuple(map(F, schedule))
    negative_ratio = F(negative_ratio)
    pieces, peak = trajectory_map(schedule, max_pieces, negative_ratio)
    best, best_z = F(-1), None
    final_pieces = 0
    for piece in pieces:
        for part, regime in split(piece, negative_ratio):
            final_pieces += 1
            candidates = [part.lo]
            if part.hi is not None:
                candidates.append(part.hi)
            if regime:
                slope = F(1) if regime > 0 else -negative_ratio
                c, d = slope * part.a, slope * part.b - slope * slope / 2
                if c:
                    z = -2 * d / c
                    if z > part.lo and (part.hi is None or z < part.hi):
                        candidates.append(z)
            for z in candidates:
                if not z:
                    if part.b:
                        raise AssertionError("A GD trajectory must fix zero")
                    value = part.a * part.a / 2
                else:
                    value = huber(part.a * z + part.b, negative_ratio=negative_ratio) / (z * z)
                if value > best:
                    best, best_z = value, z
    if best_z:
        threshold = 1 / best_z
    else:
        x, radius = F(1), F(1)
        for step in schedule:
            x *= 1 - step
            radius = max(radius, abs(x))
        threshold = radius * max(F(1), 1 / negative_ratio) + 1
    actual, endpoint = direct_value(schedule, threshold, negative_ratio=negative_ratio)
    if actual != best:
        raise AssertionError("The reported maximizing threshold does not realize the bound")
    return dict(value=best, threshold=threshold, negative_ratio=negative_ratio, endpoint=endpoint,
                trajectory_pieces=len(pieces), peak_pieces=peak,
                final_objective_pieces=final_pieces)
