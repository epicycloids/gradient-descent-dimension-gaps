"""Exact arithmetic checks for the three-positive lower bound and N=4 signs."""

import json
from fractions import Fraction as F

from huber_envelope import direct_value


def main():
    if not __debug__:
        raise RuntimeError("Exact checks require Python assertions.")
    assert F(1, 14) < F(27, 100)**2
    assert F(1, 14) < F(3, 11)**2
    a = F(39, 20)
    polynomial_at_cutoff = 13888*a*a - 30050*a + 6135
    assert polynomial_at_cutoff > 0
    assert 27776*a - 30050 > 0
    assert (6761 + 4258*a)/1984 < F(38, 5)
    assert F(6135, 4258) > F(36, 25)
    assert 1 + F(3, 14)*F(38, 5) == F(92, 35)
    assert F(13, 2)-F(39, 20)-F(92, 35)-1 == F(129, 140)
    assert F(27, 100)/(F(11, 25)*F(129, 140)) == F(315, 473) < F(2, 3)
    assert F(13, 3) < F(25, 12)**2
    assert 1 + F(27, 100)*F(59, 20)*F(25, 12) == F(851, 320)
    assert F(39, 20)+F(851, 320)+F(5, 3) == F(1205, 192) < F(13, 2)
    # rho>12/5 is the only nontrivial radical comparison in the strict
    # four-step F-tree upper bound.
    assert F(2) > F(7, 5)**2

    schedules = [(2,), (0, 2, 0), (F(3, 2), F(5, 2), F(7, 3)),
                 (1, 8, 2), (8, 1, 1), (1, 1, 8),
                 (0, F(7, 6), 0, F(23, 7), 1, 2)]
    witnesses = 0
    for schedule in schedules:
        h = tuple(map(F, schedule))
        for t, step in enumerate(h):
            if step <= 1:
                continue
            before, after = sum(h[:t], F(0)), sum(h[t+1:], F(0))
            delta = 1/(1+before)
            epsilon = delta*(step-1)/(1+2*after)
            expected = (step-1)**2/(2*(1+before)**2*(1+2*after))
            actual, endpoint = direct_value(h, delta, negative_ratio=epsilon/delta)
            assert actual == expected
            assert endpoint == -delta*(step-1) + epsilon*after <= -epsilon
            x = F(1)
            for j, hj in enumerate(h):
                if j <= t:
                    assert x >= delta
                    gradient = delta
                else:
                    assert x <= -epsilon
                    gradient = -epsilon
                if j == t:
                    assert x == delta
                x -= hj*gradient
            assert x == endpoint
            witnesses += 1
    print(json.dumps(dict(
        arithmetic="exact rational",
        polynomial_at_a_39_over_20=str(polynomial_at_cutoff),
        all_rational_proof_comparisons=True,
        explicit_wait_leap_huber_witnesses=witnesses,
        three_positive_schedule_lower="strictly greater than 1/28",
        four_step_positive_upper="strictly less than 1/32 by typed F/S composition",
        scope="Symbolic global proof plus finite implementation checks; no numerical minimax search."
    ), indent=2))


if __name__ == "__main__":
    main()
