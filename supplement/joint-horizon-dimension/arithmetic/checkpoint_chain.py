"""Jung--Cho--Yun checkpoint lower bounds, arXiv:2609.04032v2, Lemma 2.3.

All schedules here are nonnegative. These are explicit adversaries and lower
bounds, not certificates of worst-case or schedule optimality. Standard-library
Fraction arithmetic keeps small rational examples exact.
"""

from fractions import Fraction as F
from itertools import combinations


def block_data(h, selected):
    h = tuple(F(v) for v in h)
    selected = tuple(selected)
    if any(v < 0 for v in h):
        raise ValueError("Checkpoint construction requires nonnegative steps.")
    if tuple(sorted(set(selected))) != selected:
        raise ValueError("Checkpoint indices must be distinct and increasing.")
    if any(t < 0 or t >= len(h) or h[t] <= 0 for t in selected):
        raise ValueError("Selected steps must be positive.")
    gaps = []
    previous = -1
    for t in selected:
        gaps.append(sum(h[previous + 1:t], F(0)))
        previous = t
    gaps.append(sum(h[previous + 1:], F(0)))
    return h, gaps, [h[t] for t in selected]


def checkpoint_value(h, selected):
    """Certified terminal lower bound, which need not equal the actual gap."""
    _, gaps, checkpoints = block_data(h, selected)
    amplitude = F(1)
    for gap, step in zip(gaps, checkpoints):
        amplitude *= step / (2 * (2 + gap))
    return amplitude**2 / (4 * (1 + gaps[-1]))


def capped_bound(h, dimension):
    """O(min(d,N) N^2) path DP; return best bound and selected indices."""
    h, _, _ = block_data(h, ())
    if dimension < 1:
        raise ValueError("Dimension must be positive.")
    cumulative = [F(0)]
    for v in h:
        cumulative.append(cumulative[-1] + v)
    best = (F(1) / (4 * (1 + cumulative[-1])), ())
    states = {-1: (F(1), ())}
    for _ in range(min(dimension - 1, len(h))):
        next_states = {}
        for previous, (amplitude, path) in states.items():
            for t in range(previous + 1, len(h)):
                if h[t] == 0:
                    continue
                gap = cumulative[t] - cumulative[previous + 1]
                updated = amplitude * h[t] / (2 * (2 + gap))
                if t not in next_states or updated > next_states[t][0]:
                    next_states[t] = (updated, path + (t,))
        for t, (amplitude, path) in next_states.items():
            tail = cumulative[-1] - cumulative[t + 1]
            value = amplitude**2 / (4 * (1 + tail))
            if value > best[0]:
                best = (value, path)
        states = next_states
    return best


def brute_bound(h, dimension):
    positive = [i for i, v in enumerate(h) if v > 0]
    return max((checkpoint_value(h, selected), selected)
               for m in range(min(dimension - 1, len(positive)) + 1)
               for selected in combinations(positive, m))


def parameters(h, selected):
    _, gaps, checkpoints = block_data(h, selected)
    shifts, thresholds = [F(0)], []
    amplitude = F(1)
    for gap, step in zip(gaps, checkpoints):
        threshold = 2 * amplitude / (2 + gap)
        thresholds.append(threshold)
        shifts.append(gap * threshold / 4)
        amplitude = step * threshold / 4
    thresholds.append(amplitude / (1 + gaps[-1]))
    return shifts, thresholds


def evaluate(x, shifts, thresholds):
    """Evaluate the actual convex 1-smooth sum of one-sided Huber functions."""
    gradient = [F(0)] * len(x)
    value = F(0)
    for i, (shift, threshold) in enumerate(zip(shifts, thresholds)):
        margin = x[i] - shift
        if i + 1 < len(x):
            margin -= x[i + 1]
        derivative = min(max(F(0), margin), threshold)
        weight = F(1, 4) if i + 1 < len(x) else F(1, 2)
        value += weight * (derivative * margin - derivative**2 / 2)
        gradient[i] += weight * derivative
        if i + 1 < len(x):
            gradient[i + 1] -= weight * derivative
    return value, gradient


def exact_instance(h, selected):
    h, _, _ = block_data(h, selected)
    shifts, thresholds = parameters(h, selected)
    d = len(selected) + 1
    x = [F(1)] + [F(0)] * (d - 1)
    points, values, gradients = [], [], []
    for t in range(len(h) + 1):
        value, gradient = evaluate(x, shifts, thresholds)
        points.append(x[:])
        values.append(value)
        gradients.append(gradient)
        if t < len(h):
            x = [xi - h[t] * gi for xi, gi in zip(x, gradient)]
    return dict(h=h, selected=tuple(selected), dimension=d,
                shifts=shifts, thresholds=thresholds,
                x=points, g=gradients, f=values)


def verify_instance(instance):
    if not __debug__:
        raise RuntimeError("Exact checks require Python assertions to be enabled.")
    h, x, g, f = (instance[k] for k in ("h", "x", "g", "f"))
    shifts, thresholds = instance["shifts"], instance["thresholds"]
    d = instance["dimension"]
    assert len(shifts) == len(thresholds) == d == len(instance["selected"]) + 1
    assert all(c >= 0 for c in shifts) and all(v > 0 for v in thresholds)
    zero = [F(0)] * d
    assert evaluate(zero, shifts, thresholds) == (F(0), zero)
    assert sum(v*v for v in x[0]) == 1
    for t in range(len(h) + 1):
        assert evaluate(x[t], shifts, thresholds) == (f[t], g[t])
        if t < len(h):
            assert x[t + 1] == [a - h[t]*b for a, b in zip(x[t], g[t])]
    bound = checkpoint_value(h, instance["selected"])
    assert f[-1] >= bound
    points, gradients, values = x + [zero], g + [zero], f + [F(0)]
    checks = 0
    for i in range(len(points)):
        for j in range(len(points)):
            slack = values[i] - values[j]
            slack -= sum(a*(b-c) for a, b, c in zip(gradients[j], points[i], points[j]))
            slack -= sum((a-b)**2 for a, b in zip(gradients[i], gradients[j])) / 2
            assert slack >= 0
            checks += 1
    return dict(interpolation_checks=checks, lower_bound=str(bound), terminal=str(f[-1]))
