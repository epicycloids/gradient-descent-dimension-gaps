"""Exact checks of the full scalar order-polytope/KKT oracle."""

import argparse
import importlib.util
import json
import random
import sys
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path

from scalar_order_oracle import (
    STAR, ScalarWitness, affine_value, exact_scalar_potential, exact_scalar_worst_case,
    model, recover_witness,
)


def load_legacy():
    source = Path(__file__).resolve().parents[2] / "verification/n3_w1_upper/path_cover.py"
    spec = importlib.util.spec_from_file_location("legacy_scalar_path_cover", source)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def verify():
    rng = random.Random(2026090718)
    legacy = load_legacy()
    schedule = (F(9, 5), F(249, 100), F(123, 100))
    path_checks = feasibility_checks = witness_checks = interpolation_checks = 0
    weighted_potential_checks = 0
    for order in permutations(range(STAR, 4)):
        if order.index(STAR) > order.index(0):
            continue
        current = model(schedule, order)
        first, last = order.index(STAR), order.index(3)
        indices = range(first, last + 1) if first < last else range(first, last - 1, -1)
        chain = ["s" if order[i] == STAR else order[i] for i in indices]
        old = legacy.Quadratic(F(0), (F(0),) * 4, ())
        for i, j in zip(chain[:-1], chain[1:]):
            old += legacy.edge_weight(i, j)
        for _ in range(5):
            point = tuple(F(rng.randrange(-8, 9), 7) for _ in range(4))
            if current.value(point) != old.value(point):
                raise AssertionError("Order objective differs from retained independent path model")
            path_checks += 1
    for _ in range(300):
        point = tuple(F(rng.randrange(-8, 9), 7) for _ in range(4))
        positions = {STAR: F(0), **{i: F(1) - sum(schedule[j] * point[j] for j in range(i))
                                  for i in range(4)}}
        order = tuple(sorted(positions, key=lambda i: (positions[i], i)))
        current = model(schedule, order)
        old_feasible = all(q.value(point) >= 0 for q in legacy.FEASIBILITY_POLYS)
        if current.feasible(point) != old_feasible:
            raise AssertionError("Linear order feasibility differs from all-pairs scalar feasibility")
        feasibility_checks += 1
    for _ in range(80):
        # Independent bounded-slope piecewise-quadratic objectives with many kinks.
        xgrid = [F(i, 2) for i in range(-4, 5)]
        curvatures = [F(rng.randrange(2)) for _ in range(8)]
        gradient = [F(0)] * 9
        for i in range(4, 8):
            gradient[i + 1] = gradient[i] + curvatures[i] / 2
        for i in range(3, -1, -1):
            gradient[i] = gradient[i + 1] - curvatures[i] / 2
        original = ScalarWitness(tuple(zip(xgrid, gradient)))
        h = tuple(F(rng.randrange(-3, 9), 3) for _ in range(rng.randrange(6)))
        x, positions, point = F(1), {STAR: F(0)}, []
        for i in range(len(h) + 1):
            positions[i] = x
            point.append(original.gradient(x))
            if i < len(h):
                x -= h[i] * point[-1]
        order = tuple(sorted(positions, key=lambda i: (positions[i], i)))
        current = model(h, order)
        if not current.feasible(point):
            raise AssertionError("An actual scalar trajectory fails the linear order constraints")
        recovered = recover_witness(current, point)
        if recovered.value(x) < original.value(x):
            raise AssertionError("Recovered integral envelope is below a feasible original function")
        nodes = [(positions[i], F(0) if i == STAR else point[i]) for i in order]
        values = [recovered.value(a) for a, _ in nodes]
        for i, (xi, gi) in enumerate(nodes):
            for j, (xj, gj) in enumerate(nodes):
                if values[i] - values[j] - gj * (xi - xj) - (gi - gj)**2 / 2 < 0:
                    raise AssertionError("Recovered function violates smooth-convex interpolation")
                interpolation_checks += 1
        witness_checks += 1
        weights = {i: F(rng.randrange(-3, 4), 2) for i in range(len(h) + 1)}
        terms = ((F(2, 3), ("x", 0), ("g", len(h))),
                 (F(-1, 4), ("g", 0), ("x", len(h))))
        potential = model(h, order, function_weights=weights, quadratic_terms=terms)
        original_value = sum(weight * original.value(positions[i])
                             for i, weight in weights.items())
        original_value += F(2, 3) * point[-1] - F(1, 4) * point[0] * x
        if potential.value(point) < original_value:
            raise AssertionError("Weighted integral envelope is below a feasible function")
        recover_witness(potential, point)
        weighted_potential_checks += 1
    calibrations = [([], F(1, 2)), ([F(3, 2)], F(1, 8)),
                    ([1, 1], F(1, 10)), ([F(-1, 4), F(3, 2)], F(25, 128))]
    for h, expected in calibrations:
        if exact_scalar_worst_case(h)["value"] != expected:
            raise AssertionError("An exact analytic calibration failed")
    negative_weight = exact_scalar_potential(
        [], function_weights={0: -1},
        quadratic_terms=((1, ("g", 0), ("x", 0)),
                         (F(-1, 2), ("g", 0), ("g", 0))))
    if negative_weight["value"] != F(1, 4):
        raise AssertionError("Negative function-weight calibration failed")
    one_step_potential = exact_scalar_potential(
        [F(3, 2)], function_weights={1: 3},
        quadratic_terms=((1, ("x", 1), ("x", 1)),
                         (F(15, 4), ("g", 1), ("g", 1))))
    if one_step_potential["value"] != F(25, 16):
        raise AssertionError("Endpoint S-potential calibration failed")
    quadratic_only = exact_scalar_potential(
        [F(3, 2)], function_weights={},
        quadratic_terms=(term for term in ((1, ("x", 1), ("x", 1)),
                                           (3, ("x", 1), ("g", 1)),
                                           (F(9, 4), ("g", 1), ("g", 1)))))
    if quadratic_only["value"] != F(25, 16):
        raise AssertionError("Purely quadratic endpoint-potential calibration failed")
    seed = exact_scalar_worst_case(schedule)
    if seed["value"] != F(25, 602):
        raise AssertionError("Seed exact scalar value changed")
    try:
        exact_scalar_worst_case([1, 1, 1, 1])
    except RuntimeError:
        cap_enforced = True
    else:
        raise AssertionError("The local enumeration cap was not enforced")
    return dict(
        arithmetic="exact rational",
        legacy_path_polynomial_comparisons=path_checks,
        all_pairs_feasibility_comparisons=feasibility_checks,
        full_function_witness_recoveries=witness_checks,
        recovered_interpolation_inequalities=interpolation_checks,
        signed_weight_potential_recoveries=weighted_potential_checks,
        potential_analytic_calibrations=3,
        analytic_calibrations=len(calibrations),
        seed_schedule=list(map(str, schedule)), seed_exact_value=str(seed["value"]),
        seed_systems=seed["systems"],
        seed_feasible_stationary_points=seed["feasible_stationary_points"],
        seed_order=list(seed["order"]), seed_gradients=list(map(str, seed["gradients"])),
        seed_witness_knots=[[str(a), str(g)] for a, g in seed["witness"].knots],
        local_system_cap_enforced=cap_enforced,
        scope="Full scalar fixed-schedule value, not outer minimax optimality",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = verify()
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
