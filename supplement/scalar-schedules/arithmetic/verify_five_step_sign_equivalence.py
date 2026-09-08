"""Small exact box certificate that every four-step scalar schedule has W>1/41.

The proof uses only Huber, four wait-leap witnesses, two scalar quadratics,
and an exact polynomial interpolation bound on total step mass. All box
updates round outwards on a fixed rational grid. It does not enumerate
scalar trajectory orders or optimize a performance-estimation problem.
"""

import argparse
from fractions import Fraction as F
from math import isqrt, prod
import json


GRID = 10**6
R = F(221, 1000)
Z = F(603, 1000)
S_MIN = F(39, 4)
S_MAX = F(19)


def ceil_div(a, b):
    return -(-a // b)


def ceil_sqrt_ratio(a, b):
    assert a >= 0 and b > 0
    out = isqrt(a // b)
    return out if out * out * b == a else out + 1


def initial_bounds():
    # W<=1/41 gives ||P||<=sqrt(2/41)<R and the two product bounds.
    assert R * R > F(2, 41)
    assert Z * Z > F(5**9, 82 * 4**8)

    # Rational-node odd interpolation yields S<=t+A||P||<19.
    nodes = (F(1), F(15, 16), F(3, 4), F(1, 2), F(1, 6))
    linear = [prod(-x*x / (y*y-x*x) for x in nodes if x != y) / y
              for y in nodes]
    sigmas = [sum(1/(x*x) for x in nodes if x != y) for y in nodes]
    t = min(sigmas)
    coefficient = sum((s-t)*abs(a) for s, a in zip(sigmas, linear))
    assert t == F(1781, 225)
    assert coefficient == F(26660981, 543375)
    assert t + R * coefficient < S_MAX
    # Check the coefficient functional directly on the odd monomial basis.
    for degree in (1, 3, 5, 7, 9):
        target = F(-1 if degree == 3 else 0) - t * F(degree == 1)
        assert sum((s-t)*a*x**degree for s, a, x in zip(sigmas, linear, nodes)) == target

    # With S<19, the leap bounds force a<5/2, d<9/2, b<6, c<8.
    # Every check compares a squared excess to its largest possible RHS.
    assert (F(5, 2)-1)**2 > F(2, 41) * (1+2*S_MAX)
    assert (F(9, 2)-1)**2 > F(2, 41) * (1+S_MAX-F(9, 2))**2
    assert (F(6)-1)**2 > F(2, 41) * (1+F(5, 2))**2 * (1+2*S_MAX)
    assert (F(8)-1)**2 > F(2, 41) * (1+F(5, 2)+6)**2 * (1+2*F(9, 2))
    return ([0]*4, [int(x*GRID) for x in (F(5, 2), F(6), F(8), F(9, 2))]), {
        "interpolation_t": str(t), "interpolation_coefficient": str(coefficient),
        "interpolation_total_mass_upper": str(t+R*coefficient),
    }


def propagate(lo, hi, rounds=12):
    """Necessary interval consequences only; every rounding is outward."""
    lo, hi = list(lo), list(hi)
    smin, smax = int(S_MIN*GRID), int(S_MAX*GRID)
    for _ in range(rounds):
        previous = lo + hi
        for i in range(4):
            lo[i] = max(lo[i], smin-sum(hi[j] for j in range(4) if j != i))
            hi[i] = min(hi[i], smax-sum(lo[j] for j in range(4) if j != i))
            if lo[i] > hi[i]:
                return None, "mass or propagated interval contradiction"
            prefix = min(sum(hi[:i]), smax-lo[i]-sum(lo[i+1:]))
            tail = min(sum(hi[i+1:]), smax-lo[i]-sum(lo[:i]))
            if prefix < 0 or tail < 0:
                return None, "negative mass bound"
            # h_i <= 1 + R(1+prefix)*sqrt(1+2*tail).
            root_numerator = R.numerator**2 * (GRID+prefix)**2 * (GRID+2*tail)
            root_denominator = R.denominator**2 * GRID
            hi[i] = min(hi[i], GRID+ceil_sqrt_ratio(root_numerator, root_denominator))
            if lo[i] > hi[i]:
                return None, "wait-leap interval contradiction"
        for root, threshold in ((F(1), R), (F(5, 4), Z)):
            center = int(root*GRID)
            distances = [max(0, a-center, center-b) for a, b in zip(lo, hi)]
            if threshold.denominator*prod(distances) > threshold.numerator*GRID**4:
                return None, "quadratic product contradiction at center "+str(root)
            for i in range(4):
                others = prod(distances[:i]+distances[i+1:])
                if others:
                    radius = ceil_div(threshold.numerator*GRID**4,
                                      threshold.denominator*others)
                    lo[i] = max(lo[i], center-radius)
                    hi[i] = min(hi[i], center+radius)
                    if lo[i] > hi[i]:
                        return None, "quadratic interval contradiction at center "+str(root)
        if previous == lo+hi:
            break
    return (lo, hi), None


def certify(max_boxes=1000):
    initial, constants = initial_bounds()
    pending = [(initial[0], initial[1], "r")]
    trace = []
    while pending:
        if len(trace) >= max_boxes:
            raise RuntimeError("Box cap reached; no completed lower certificate")
        lo, hi, name = pending.pop()
        reduced, reason = propagate(lo, hi)
        if reduced is None:
            trace.append(dict(node=name, lower=lo, upper=hi, rejected=reason))
            continue
        lo, hi = reduced
        axis = max(range(4), key=lambda j: hi[j]-lo[j])
        if hi[axis]-lo[axis] <= 1:
            raise RuntimeError("Unresolved grid box; no completed lower certificate")
        middle = (lo[axis]+hi[axis])//2
        trace.append(dict(node=name, lower=lo, upper=hi, split_axis=axis, split_at=middle))
        left_hi, right_lo = hi.copy(), lo.copy()
        left_hi[axis] = middle
        right_lo[axis] = middle
        pending.extend(((right_lo, hi.copy(), name+"1"), (lo.copy(), left_hi, name+"0")))
    # Verify that the trace is a complete binary tree, with only rejected leaves.
    names = {node["node"] for node in trace}
    assert len(names) == len(trace)
    for node in trace:
        if "split_axis" in node:
            assert node["node"]+"0" in names and node["node"]+"1" in names
        else:
            assert node["rejected"]
    # Five-step positive S-to-F composition has inverse rate >103/5>41/2.
    # rho^2=3+2sqrt(2)>29/5 and sqrt(1+2rho^2)>7/2.
    assert F(7, 5)**2 < 2
    assert 1+2*F(29, 5) > F(7, 2)**2
    assert 2*F(29, 5)+2+2*F(7, 2) == F(103, 5) > F(41, 2)
    assert F(5, 206) < F(1, 41)
    return dict(
        arithmetic="exact integer and rational; every interval update rounds outwards",
        scope="Four-step scalar lower >1/41, hence minimax sign equality through horizon five in every dimension",
        grid_denominator=GRID,
        scalar_lower="1/41",
        positive_five_step_upper="strictly less than 5/206",
        **constants,
        boxes=len(trace), rejected_leaves=sum("rejected" in x for x in trace),
        maximum_depth=max(len(x["node"])-1 for x in trace),
        trace=trace,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Exact certificate requires Python assertions")
    report = certify()
    output = json.dumps(report, indent=2)+"\n"
    if args.output:
        with open(args.output, "w") as handle:
            handle.write(output)
    compact = {key: value for key, value in report.items() if key != "trace"}
    print(json.dumps(compact, indent=2))


if __name__ == "__main__":
    main()
