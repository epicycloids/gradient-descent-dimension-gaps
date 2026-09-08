#!/usr/bin/env python3
"""Integer certificate for constructive, dimension-uniform GD upper bounds.

This certifies selected F/S composition trees, not minimax optimality or even
optimality within the tree grammar. Grimmer--Shu--Wang's composition theorems
supply the analytic inequalities; all finite comparisons here are exact.
"""

from __future__ import annotations

import argparse
import json
from math import isqrt
from pathlib import Path


BITS = 80
Q = 1 << BITS
MAX_LEAVES = 511


def lower_join(kind: str, a: int, b: int) -> int:
    """Floor Q times the inverse-rate join, given inverse-rate lower bounds."""
    if kind == "S":
        return (a + b + isqrt(a * a + 6 * a * b + b * b)) // 2
    if kind == "F":
        return (4 * a + b + isqrt(b * b + 8 * a * b)) // 2
    raise ValueError(kind)


def trees(max_leaves: int = MAX_LEAVES) -> dict:
    """Each chosen tree has true inverse rate at least stored integer / Q."""
    inverse = {kind: [0, Q] for kind in ("S", "F")}
    splits = {kind: [0, 0] for kind in ("S", "F")}
    for n in range(2, max_leaves + 1):
        for kind in ("S", "F"):
            best, split = max(
                (lower_join(kind, inverse["S"][m], inverse[kind][n - m]), m)
                for m in range(1, n)
            )
            inverse[kind].append(best)
            splits[kind].append(split)
    return {"denominator": Q, "inverse_lower": inverse, "splits": splits}


def check_tree_enclosures(data: dict) -> int:
    """Replay only selected trees, with direct squared-radical inequalities."""
    inv, splits = data["inverse_lower"], data["splits"]
    count = 0
    for kind in ("S", "F"):
        if inv[kind][1] != Q:
            raise AssertionError("wrong empty-tree rate")
        for n in range(2, len(inv[kind])):
            m = splits[kind][n]
            if not 1 <= m < n:
                raise AssertionError("invalid split")
            a, b, c = inv["S"][m], inv[kind][n - m], inv[kind][n]
            if kind == "S":
                base, radicand = a + b, a * a + 6 * a * b + b * b
            else:
                base, radicand = 4 * a + b, b * b + 8 * a * b
            # 2c <= base + sqrt(radicand) certifies c/Q as a lower bound.
            remainder = 2 * c - base
            if remainder > 0 and remainder * remainder > radicand:
                raise AssertionError("optimistic inverse-rate enclosure")
            count += 1
    return count


def check_exponent_upper() -> None:
    """Prove log_2(1+sqrt(2)) < 159/125 by a Pell-integer comparison."""
    a, b = 1, 0
    for _ in range(125):
        a, b = a + 2 * b, a + b
    difference = (1 << 159) - a
    if not difference > 0 or not difference * difference > 2 * b * b:
        raise AssertionError("exponent comparison failed")


def check_power_bound(x: int, n: int, numerator: int, denominator: int) -> None:
    """Check Q/(2x) * n^(159/125) <= numerator/denominator."""
    if (Q * denominator) ** 125 * n ** 159 > (2 * numerator * x) ** 125:
        raise AssertionError(f"constant bound failed at {n}")


def verify(data: dict) -> dict:
    enclosure_count = check_tree_enclosures(data)
    check_exponent_upper()
    f = data["inverse_lower"]["F"]
    checks = []
    for first, last, numerator, denominator in (
        (64, 127, 219, 1000),
        (256, 511, 107, 500),
    ):
        for m in range(first, last + 1):
            check_power_bound(f[m], m + 1, numerator, denominator)
        checks.append({
            "seed_leaf_range": [first, last],
            "minimum_horizon": first - 1,
            "constant_numerator": numerator,
            "constant_denominator": denominator,
        })
    # These finite cases, followed by the first seed-doubling bound above,
    # establish C = (1+sqrt(2))/8 for every N>=1. For N=1 use exact 1/8;
    # for N>=2 the displayed 3/10 is strictly smaller than (1+sqrt(2))/8.
    for n in range(3, 64):
        check_power_bound(f[n], n, 3, 10)
    if f[2] != 4 * Q:
        raise AssertionError("one-step F rate should be exactly 1/4")
    corrupted = {
        "inverse_lower": {k: list(v) for k, v in data["inverse_lower"].items()},
        "splits": data["splits"],
    }
    corrupted["inverse_lower"]["F"][2] = 5 * Q
    try:
        check_tree_enclosures(corrupted)
    except AssertionError:
        corruption_rejected = True
    else:
        raise AssertionError("checker accepted an invalid inverse rate")
    return {
        "arithmetic": "exact integers; no floating-point decisions",
        "selected_tree_enclosures": enclosure_count,
        "rational_exponent_upper": "159/125",
        "uniform_all_N_ge_1_constant": "(1+sqrt(2))/8",
        "asymptotic_constant_checks": checks,
        "finite_small_horizon_checks": 61,
        "corrupted_enclosure_rejected": corruption_rejected,
        "scope": "existing-tree upper certificates, not minimax optimality",
    }


def schedule_description(data: dict, horizon: int) -> dict:
    """Compact exact construction; tree formula and doubling are in the note."""
    if horizon < 0:
        raise ValueError("horizon must be nonnegative")
    n, doublings = horizon + 1, 0
    while n > MAX_LEAVES:
        n //= 2
        doublings += 1
    used_horizon = (1 << doublings) * n - 1
    return {
        "seed_kind": "F",
        "seed_leaves": n,
        "leaf_doublings": doublings,
        "append_unit_steps": horizon - used_horizon,
        "certified_seed_terminal_gap_numerator": Q,
        "certified_seed_terminal_gap_denominator": 2 * data["inverse_lower"]["F"][n],
        "certified_rate_multiplier": f"(1+sqrt(2))^(-{doublings})",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--horizon", type=int, help="describe an existing certified schedule")
    args = parser.parse_args()
    data = trees()
    report = verify(data)
    if args.horizon is not None:
        report["requested_schedule"] = schedule_description(data, args.horizon)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps({"verification": report, "trees": data}, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
