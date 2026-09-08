"""Dimension-capped Ma--Chen hard instances (arXiv:2608.10418v1, Thm. 4.1).

The result is a LOWER bound on a fixed-schedule worst case, never an upper
bound and never the minimax value. The base construction is nonnegative;
signed_instance implements Ye--Liu's running-maximum lifting (2609.02855v2).
No optimizer or commercial solver is used. Inputs are converted to Fraction;
floating-point inputs denote their exact stored binary values.
"""

from fractions import Fraction
from itertools import combinations


def _validate(h):
    if any(v < 0 for v in h):
        raise ValueError("The construction requires nonnegative steps.")


def block_data(h, selected):
    """Use zero-based transition indices; return U, H, squared amplitudes."""
    h = tuple(Fraction(v) for v in h)
    _validate(h)
    selected = tuple(selected)
    if tuple(sorted(set(selected))) != selected:
        raise ValueError("Transition indices must be distinct and increasing.")
    if any(t < 0 or t >= len(h) or h[t] <= 1 for t in selected):
        raise ValueError("Every selected step must exceed one.")
    one = h[0] * 0 + 1 if h else Fraction(1)
    U, H = [], []
    previous = -1
    for t in selected:
        u = one + sum(h[previous + 1 : t])
        U.append(u)
        H.append(u + h[t] - one)
        previous = t
    H.append(one + 2 * sum(h[previous + 1 :]))
    chi = [(h[t] - one) * H[i + 1] / (U[i] * (H[i] + H[i + 1]))
           for i, t in enumerate(selected)]
    amplitudes = [one]
    for v in chi:
        amplitudes.append(amplitudes[-1] * v)
    return U, H, chi, amplitudes


def chain_value(h, selected):
    """Terminal gap of this instance, in normalization L=R=1."""
    _, H, _, amplitudes = block_data(h, selected)
    return amplitudes[-1] / (2 * H[-1])


def capped_bound(h, dimension):
    """Exact path DP: best instance using at most dimension-1 transitions.

    O(min(d,N) r^3) arithmetic operations and O(r^2) states per layer,
    where r is the number of long steps. Each state retains two successive
    selected indices because the next local factor depends on both blocks.
    """
    h = tuple(Fraction(v) for v in h)
    _validate(h)
    if dimension < 1:
        raise ValueError("Dimension must be positive.")
    long_steps = [i for i, v in enumerate(h) if v > 1]
    one = h[0] * 0 + 1 if h else Fraction(1)
    cumulative = [one * 0]
    for v in h:
        cumulative.append(cumulative[-1] + v)
    best = (one / (2 * (one + 2 * cumulative[-1])), ())
    # State value is lambda_{m-1}^2, before finalizing the latest transition.
    states = {(-1, t): (one, (t,)) for t in long_steps}
    for count in range(1, min(dimension - 1, len(long_steps)) + 1):
        next_states = {}
        for (previous, current), (amplitude, path) in states.items():
            u = one + cumulative[current] - cumulative[previous + 1]
            block = u + h[current] - one
            tail = one + 2 * (cumulative[-1] - cumulative[current + 1])
            terminal = amplitude * (h[current] - one) / (2 * u * (block + tail))
            if terminal > best[0]:
                best = (terminal, path)
            if count == dimension - 1:
                continue
            for following in long_steps:
                if following <= current:
                    continue
                next_block = cumulative[following + 1] - cumulative[current + 1]
                value = amplitude * (h[current] - one) * next_block / (u * (block + next_block))
                key = (current, following)
                if key not in next_states or value > next_states[key][0]:
                    next_states[key] = (value, path + (following,))
        states = next_states
    return best


def brute_bound(h, dimension):
    """Independent exponential enumeration, for small verification cases only."""
    h = tuple(Fraction(v) for v in h)
    long_steps = [i for i, v in enumerate(h) if v > 1]
    return max((chain_value(h, selected), selected)
               for m in range(min(dimension - 1, len(long_steps)) + 1)
               for selected in combinations(long_steps, m))


def exact_instance(h, selected):
    """Rational coordinates in a diagonal metric avoid square-root arithmetic.

    The metric diag(lambda_i^2) is positive definite, hence isometric to
    Euclidean R^(m+1). This is an exact dimension certificate.
    """
    h = tuple(Fraction(v) for v in h)
    selected = tuple(selected)
    _, H, _, amplitudes = block_data(h, selected)
    m = len(selected)
    zero = Fraction(0)
    gradients = []
    for i in range(m + 1):
        g = [zero] * (m + 1)
        g[i] = 1 / H[i]
        if i < m:
            g[i + 1] = -1 / H[i]
        gradients.append(g)

    def dot(a, b):
        return sum(w * x * y for w, x, y in zip(amplitudes, a, b))

    x = [Fraction(1)] + [zero] * m
    points, values, sampled_gradients = [], [], []
    block = 0
    for t in range(len(h) + 1):
        g = gradients[block]
        points.append(x[:])
        sampled_gradients.append(g)
        values.append(dot(g, x) - dot(g, g) / 2)
        if t < len(h):
            x = [xi - h[t] * gi for xi, gi in zip(x, g)]
            if block < m and t == selected[block]:
                block += 1
    return {
        "h": h, "selected": selected, "dimension": m + 1,
        "metric": amplitudes, "vertices": gradients,
        "x": points, "g": sampled_gradients, "f": values,
    }


def running_maximum_schedule(h):
    """Nonnegative record increments and final cumulative-step deficit."""
    total = maximum = Fraction(0)
    increments = []
    for step in h:
        total += Fraction(step)
        new_maximum = max(maximum, total)
        increments.append(new_maximum - maximum)
        maximum = new_maximum
    return tuple(increments), maximum - total


def signed_instance(h, selected):
    """Use the same convex body for the signed and running-maximum schedules."""
    h = tuple(Fraction(v) for v in h)
    base, _ = running_maximum_schedule(h)
    instance = exact_instance(base, selected)
    instance["base_schedule"] = base
    instance["h"] = h
    weights, gradients = instance["metric"], instance["vertices"]

    def dot(a, b):
        return sum(w * ai * bi for w, ai, bi in zip(weights, a, b))

    x = instance["x"][0][:]
    points, values, sampled_gradients = [], [], []
    block = 0
    for t in range(len(h) + 1):
        g = gradients[block]
        points.append(x[:])
        sampled_gradients.append(g)
        values.append(dot(g, x) - dot(g, g) / 2)
        if t < len(h):
            x = [xi - h[t] * gi for xi, gi in zip(x, g)]
            if block < len(selected) and t == selected[block]:
                block += 1
    instance.update(x=points, g=sampled_gradients, f=values)
    return instance


def verify_instance(instance):
    """Check GD, every projection inequality, and all-pairs interpolation."""
    if not __debug__:
        raise RuntimeError("Exact checks require Python assertions to be enabled.")
    h, x, g, f = (instance[k] for k in ("h", "x", "g", "f"))
    weights = instance["metric"]
    assert all(w > 0 for w in weights)
    assert len(weights) == instance["dimension"]
    zero = [Fraction(0)] * len(weights)

    def dot(a, b):
        return sum(w * ai * bi for w, ai, bi in zip(weights, a, b))

    def sub(a, b):
        return [ai - bi for ai, bi in zip(a, b)]

    assert dot(x[0], x[0]) == 1
    for t, step in enumerate(h):
        assert x[t + 1] == [a - step * b for a, b in zip(x[t], g[t])]
    projection_checks = 0
    for point, gradient, value in zip(x, g, f):
        z = sub(point, gradient)
        assert value == dot(gradient, point) - dot(gradient, gradient) / 2
        for vertex in [zero] + instance["vertices"]:
            assert dot(z, sub(vertex, gradient)) <= 0
            projection_checks += 1
    points, gradients, values = x + [zero], g + [zero], f + [Fraction(0)]
    slacks = []
    for i in range(len(points)):
        for j in range(len(points)):
            difference = sub(gradients[i], gradients[j])
            slack = (values[i] - values[j]
                     - dot(gradients[j], sub(points[i], points[j]))
                     - dot(difference, difference) / 2)
            assert slack >= 0
            slacks.append(slack)
    if "base_schedule" in instance:
        base, deficit = running_maximum_schedule(h)
        assert base == instance["base_schedule"]
        baseline = chain_value(base, instance["selected"])
        assert f[-1] == baseline + deficit * dot(g[-1], g[-1])
        assert f[-1] >= baseline
    else:
        assert f[-1] == chain_value(h, instance["selected"])
    return {"projection_checks": projection_checks,
            "interpolation_checks": len(slacks), "terminal": str(f[-1])}
