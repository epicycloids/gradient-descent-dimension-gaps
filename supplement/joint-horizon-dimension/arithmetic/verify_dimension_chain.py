"""Small exact checks, independent enumeration, and a failed planar folding.

These verify the finite construction and the path algorithm, not the uniform
Ye--Liu sequence inequality or the analytic joint lower-bound theorem.
Run from the repository root: python research/compute/verify_dimension_chain.py
"""

import copy
from fractions import Fraction as F
from itertools import combinations
import json
import random

from dimension_chain import (
    brute_bound, capped_bound, exact_instance, verify_instance,
    running_maximum_schedule, signed_instance,
)


def main():
    rng = random.Random(20260907)
    schedules = [(), (F(0),), (F(1),), (F(3),),
                 (F(9, 5), F(249, 100), F(123, 100)),
                 (F(3), F(3), F(3)), (F(4), F(2), F(1))]
    schedules += [tuple(F(rng.randrange(0, 21), 4) for _ in range(n))
                  for n in range(1, 8) for _ in range(4)]
    instances = projections = interpolations = dp_checks = 0
    for h in schedules:
        long_steps = [i for i, v in enumerate(h) if v > 1]
        for m in range(len(long_steps) + 1):
            for selected in combinations(long_steps, m):
                report = verify_instance(exact_instance(h, selected))
                instances += 1
                projections += report["projection_checks"]
                interpolations += report["interpolation_checks"]
        previous = F(0)
        for d in range(1, len(h) + 3):
            value, selected = capped_bound(h, d)
            assert value == brute_bound(h, d)[0]
            assert len(selected) + 1 <= d
            assert value >= previous
            previous = value
            dp_checks += 1
    signed_schedules = [(F(-3),), (F(-3), F(8), F(-2)),
                        (F(5), F(-4), F(7), F(-1))]
    signed_schedules += [tuple(F(rng.randrange(-12, 25), 3) for _ in range(n))
                         for n in range(1, 8) for _ in range(3)]
    signed_instances = 0
    for h in signed_schedules:
        base, _ = running_maximum_schedule(h)
        assert all(0 <= b <= max(v, 0) for b, v in zip(base, h))
        long_steps = [i for i, v in enumerate(base) if v > 1]
        for m in range(len(long_steps) + 1):
            for selected in combinations(long_steps, m):
                report = verify_instance(signed_instance(h, selected))
                signed_instances += 1
                projections += report["projection_checks"]
                interpolations += report["interpolation_checks"]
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

    # Fold four anchors with amplitudes 1,1/2,1/4,1/8 into alternating
    # coordinate axes. This does NOT preserve the hard function.
    anchors = [[F(1), F(0)], [F(0), F(1, 2)],
               [F(1, 4), F(0)], [F(0), F(1, 8)]]
    gradients = [[(a - b) / 3 for a, b in zip(anchors[i], anchors[i + 1])]
                 for i in range(3)] + [anchors[-1]]
    z = [a - b for a, b in zip(anchors[2], gradients[2])]
    violation = sum(a * (b - c) for a, b, c in zip(z, gradients[0], gradients[2]))
    assert violation == F(7, 192) > 0

    samples = []
    for h in schedules[4:7]:
        for d in range(1, 5):
            value, selected = capped_bound(h, d)
            samples.append({"schedule": list(map(str, h)), "dimension": d,
                            "lower_bound": str(value), "decimal": float(value),
                            "selected_zero_based": list(selected)})
    print(json.dumps({
        "status": "passed", "arithmetic": "exact fractions",
        "schedules": len(schedules), "instances": instances,
        "signed_schedules": len(signed_schedules),
        "signed_instances": signed_instances,
        "projection_inequalities": projections,
        "interpolation_inequalities": interpolations,
        "dp_vs_enumeration": dp_checks,
        "corrupted_objective_rejected": True,
        "planar_folding_projection_violation": str(violation),
        "samples": samples,
    }, indent=2))


if __name__ == "__main__":
    main()
