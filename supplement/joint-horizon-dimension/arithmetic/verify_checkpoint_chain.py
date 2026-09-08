"""Exact finite checks for the checkpoint family and weighted gap algebra.

These do not certify an asymptotic minimax equality. The weighted cost
inequalities and the joint bound additionally require the analytic proof.
Run: python research/compute/verify_checkpoint_chain.py
"""

import copy
from fractions import Fraction as F
from itertools import combinations
import json
import math
import random

from checkpoint_chain import (
    brute_bound, capped_bound, exact_instance, verify_instance,
)


def subsets(n):
    return [frozenset(t) for k in range(n + 1) for t in combinations(range(n), k)]


def weighted_cost(gaps, steps, selected, terminal):
    gap, amplitude = gaps[0], F(1)
    for i, step in enumerate(steps):
        if i in selected:
            amplitude *= step / (2 * (2 + gap))
            gap = gaps[i + 1]
        else:
            gap += step + gaps[i + 1]
    return (terminal + gap) / amplitude


def main():
    rng = random.Random(20260907)
    schedules = [(), (F(0),), (F(1),), (F(8),),
                 (F(9, 5), F(249, 100), F(123, 100)),
                 (F(3), F(3), F(3)), (F(4), F(2), F(1))]
    schedules += [tuple(F(rng.randrange(0, 33), 4) for _ in range(n))
                  for n in range(1, 7) for _ in range(3)]
    instances = interpolation_checks = dp_checks = 0
    for h in schedules:
        positive = [i for i, v in enumerate(h) if v > 0]
        for m in range(len(positive) + 1):
            for selected in combinations(positive, m):
                report = verify_instance(exact_instance(h, selected))
                instances += 1
                interpolation_checks += report["interpolation_checks"]
        previous = F(0)
        for d in range(1, len(h) + 3):
            value, selected = capped_bound(h, d)
            assert value == brute_bound(h, d)[0]
            assert value >= previous and len(selected) + 1 <= d
            previous = value
            dp_checks += 1
    try:
        capped_bound([F(-1)], 2)
    except ValueError:
        pass
    else:
        raise AssertionError("Negative steps must be rejected.")
    corrupted = copy.deepcopy(exact_instance((F(3), F(3)), (0, 1)))
    corrupted["f"][-1] += F(1, 100)
    try:
        verify_instance(corrupted)
    except AssertionError:
        pass
    else:
        raise AssertionError("The verifier accepted an altered objective.")

    weighted_checks = recursion_checks = numerical_bound_checks = 0
    exponent = math.log2(1 + math.sqrt(3))
    nu = 1 / exponent
    for n in range(1, 5):
        for _ in range(5):
            gaps = [F(rng.randrange(0, 20), 3) for _ in range(n + 1)]
            steps = [F(rng.randrange(1, 40), 3) for _ in range(n)]
            terminal = F(rng.randrange(6, 20), 3)
            sets = subsets(n)
            costs = {t: weighted_cost(gaps, steps, t, terminal) for t in sets}
            for a in sets:
                for b in sets:
                    left, right = costs[a] * costs[b], costs[a & b] * costs[a | b]
                    assert left >= right
                    if a and b and not a & b:
                        assert left > right
                    weighted_checks += 1
            candidates = [terminal + sum(gaps) + sum(steps)]
            for t in range(n):
                left = min(weighted_cost(gaps[:t+1], steps[:t], s, F(2))
                           for s in subsets(t))
                right = min(weighted_cost(gaps[t+1:], steps[t+1:], s, terminal)
                            for s in subsets(n-t-1))
                candidates.append(2 * left * right / steps[t])
            assert min(candidates) == min(costs.values())
            recursion_checks += 1
            # Diagnostic only: this floating-point check is not a proof.
            leaf_mass = sum(float(2 + gap)**nu for gap in gaps[:-1])
            leaf_mass += float(terminal + gaps[-1])**nu
            assert float(min(costs.values())) <= leaf_mass**exponent * (1 + 1e-12)
            numerical_bound_checks += 1

    samples = []
    for h in schedules[4:7]:
        for d in range(1, 5):
            value, selected = capped_bound(h, d)
            samples.append(dict(schedule=list(map(str, h)), dimension=d,
                                lower_bound=str(value), decimal=float(value),
                                selected_zero_based=list(selected)))
    print(json.dumps(dict(
        status="passed", arithmetic="exact fractions except labeled diagnostics",
        schedules=len(schedules), instances=instances,
        interpolation_inequalities=interpolation_checks, dp_vs_enumeration=dp_checks,
        weighted_log_submodularity_checks=weighted_checks,
        weighted_cost_recursion_checks=recursion_checks,
        weighted_bound_float_diagnostics=numerical_bound_checks,
        corrupted_objective_rejected=True,
        exponent=exponent, dimension_power=2-exponent, samples=samples,
    ), indent=2))


if __name__ == "__main__":
    main()
