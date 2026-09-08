"""Exact full scalar GD oracle through ordered interpolation polytopes.

The adjacent-integral lemma is from the retained N=3 path-reduction audit.
This module generalizes its model to arbitrary rational fixed schedules and
adds exact face-stationarity enumeration. Complexity is factorial/exponential;
the explicit KKT-system cap must not be mistaken for a completed maximum.
"""

from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, factorial


STAR = -1


def affine_value(a, point):
    return a[0] + sum(x * y for x, y in zip(a[1:], point))


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def product(a, b):
    return tuple(tuple((a[i] * b[j] + a[j] * b[i]) / 2
                       for j in range(len(a))) for i in range(len(a)))


def add_matrix(a, b, scale=F(1)):
    return tuple(tuple(x + scale * y for x, y in zip(ar, br))
                 for ar, br in zip(a, b))


def quadratic_value(matrix, point):
    z = (F(1), *map(F, point))
    return sum(z[i] * matrix[i][j] * z[j]
               for i in range(len(z)) for j in range(len(z)))


@dataclass(frozen=True)
class OrderModel:
    schedule: tuple
    order: tuple
    positions: dict
    gradients: dict
    constraints: tuple
    objective: tuple
    function_weights: tuple
    quadratic_terms: tuple
    interval_weights: tuple

    def feasible(self, point):
        return (len(point) == len(self.schedule) + 1
                and all(affine_value(a, point) >= 0 for a in self.constraints))

    def value(self, point):
        return quadratic_value(self.objective, point)


def model(schedule, order, *, function_weights=None, quadratic_terms=()):
    """Exact order model for weighted function values plus quadratic terms.

    function_weights maps query labels to coefficients of f_i-f_star; None
    selects the terminal objective. Each quadratic term is
    (coefficient, ("x" or "g", query_label), ("x" or "g", query_label)).
    Positions and gradients are measured relative to the starred minimizer.
    """
    h = tuple(map(F, schedule))
    nvar, size = len(h) + 1, len(h) + 2
    order = tuple(order)
    if sorted(order) != list(range(STAR, len(h) + 1)):
        raise ValueError("Order must contain STAR=-1 and every query node exactly once")
    if order.index(STAR) > order.index(0):
        raise ValueError("Normalization requires x_star=0 < x_0=1")
    zero = (F(0),) * size
    positions = {STAR: zero}
    gradients = {STAR: zero}
    for i in range(nvar):
        positions[i] = (F(1), *( -h[j] if j < i else F(0) for j in range(nvar)))
        gradients[i] = (F(0), *(F(j == i) for j in range(nvar)))
    weights = {len(h): F(1)} if function_weights is None else {
        i: F(value) for i, value in function_weights.items()}
    if not weights.keys() <= positions.keys():
        raise ValueError("Function weights must refer to existing query labels")
    terms = tuple((F(coefficient), tuple(left), tuple(right))
                  for coefficient, left, right in quadratic_terms)
    coordinates = {"x": positions, "g": gradients}
    if any(len(key) != 2 or key[0] not in coordinates or key[1] not in positions
           for _, left, right in terms for key in (left, right)):
        raise ValueError("Quadratic coordinates must be ('x' or 'g', query_label)")
    constraints = []
    for left, right in zip(order[:-1], order[1:]):
        dx = subtract(positions[right], positions[left])
        dg = subtract(gradients[right], gradients[left])
        constraints.extend((dg, subtract(dx, dg)))
    objective = tuple(zero for _ in range(size))
    ranks = {node: rank for rank, node in enumerate(order)}
    star_rank = ranks[STAR]
    interval_weights = []
    for rank, (left, right) in enumerate(zip(order[:-1], order[1:])):
        weight = sum((value * (F(star_rank <= rank < ranks[node])
                               - F(ranks[node] <= rank < star_rank))
                      for node, value in weights.items()), F(0))
        interval_weights.append(weight)
        dx = subtract(positions[right], positions[left])
        dg = subtract(gradients[right], gradients[left])
        target = right if weight >= 0 else left
        objective = add_matrix(objective, product(gradients[target], dx), weight)
        objective = add_matrix(objective, product(dg, dg),
                               -abs(weight) / 2)
    for coefficient, left, right in terms:
        a, b = coordinates[left[0]][left[1]], coordinates[right[0]][right[1]]
        objective = add_matrix(objective, product(a, b), coefficient)
    return OrderModel(h, order, positions, gradients, tuple(constraints), objective,
                      tuple(weights.items()), terms, tuple(interval_weights))


@dataclass(frozen=True)
class ScalarWitness:
    """Piecewise affine gradient through knots, with constant exterior tails."""
    knots: tuple

    def gradient(self, x):
        x = F(x)
        i = bisect_right([a for a, _ in self.knots], x) - 1
        if i < 0:
            return self.knots[0][1]
        if i >= len(self.knots) - 1:
            return self.knots[-1][1]
        a, u = self.knots[i]
        b, v = self.knots[i + 1]
        return u + (v - u) * (x - a) / (b - a)

    def value(self, x):
        x = F(x)
        lo, hi = min(F(0), x), max(F(0), x)
        cuts = [lo, *(a for a, _ in self.knots if lo < a < hi), hi]
        integral = sum((b - a) * (self.gradient(a) + self.gradient(b)) / 2
                       for a, b in zip(cuts[:-1], cuts[1:]))
        return integral if x >= 0 else -integral


def recover_witness(order_model, point):
    point = tuple(map(F, point))
    if not order_model.feasible(point):
        raise ValueError("The proposed gradient point is infeasible")
    ordered = [(node, affine_value(order_model.positions[node], point),
                affine_value(order_model.gradients[node], point))
               for node in order_model.order]
    knots = []

    def append(x, g):
        if knots and knots[-1][0] == x:
            if knots[-1][1] != g:
                raise AssertionError("Tied locations have unequal gradients")
        else:
            knots.append((x, g))

    append(ordered[0][1], ordered[0][2])
    for rank, (left, right) in enumerate(zip(ordered[:-1], ordered[1:])):
        _, a, u = left
        _, b, v = right
        delta = v - u
        # Negative integral weights select the minimum integral on this interval.
        late = order_model.interval_weights[rank] < 0
        if late:
            append(b - delta, u)
        else:
            append(a + delta, v)
        append(b, v)
    witness = ScalarWitness(tuple(knots))
    if witness.gradient(0) != 0:
        raise AssertionError("Recovered function lacks the normalized minimizer")
    x = F(1)
    for i, h in enumerate(order_model.schedule):
        if witness.gradient(x) != point[i]:
            raise AssertionError("Recovered gradient does not reproduce a GD query")
        x -= h * witness.gradient(x)
    if witness.gradient(x) != point[-1]:
        raise AssertionError("Recovered terminal gradient differs")
    realized = sum(weight * witness.value(affine_value(order_model.positions[i], point))
                   for i, weight in order_model.function_weights)
    coordinates = {"x": order_model.positions, "g": order_model.gradients}
    realized += sum(coefficient * affine_value(coordinates[left[0]][left[1]], point)
                    * affine_value(coordinates[right[0]][right[1]], point)
                    for coefficient, left, right in order_model.quadratic_terms)
    if realized != order_model.value(point):
        raise AssertionError("Recovered function does not attain the quadratic objective")
    return witness


def solve_linear(matrix, rhs):
    """Exact unique solution, or None for a singular square system."""
    n = len(rhs)
    a = [list(map(F, row)) + [F(v)] for row, v in zip(matrix, rhs)]
    for col in range(n):
        pivot = next((row for row in range(col, n) if a[row][col]), None)
        if pivot is None:
            return None
        a[col], a[pivot] = a[pivot], a[col]
        value = a[col][col]
        a[col] = [x / value for x in a[col]]
        for row in range(n):
            if row == col or not a[row][col]:
                continue
            value = a[row][col]
            a[row] = [x - value * y for x, y in zip(a[row], a[col])]
    return tuple(row[-1] for row in a)


def face_stationary_point(order_model, active):
    n = len(order_model.schedule) + 1
    constraints, q = order_model.constraints, order_model.objective
    matrix = [[2 * q[i + 1][j + 1] for j in range(n)]
              + [constraints[k][i + 1] for k in active] for i in range(n)]
    matrix += [[*constraints[k][1:], *([F(0)] * len(active))] for k in active]
    rhs = [-2 * q[i + 1][0] for i in range(n)] + [-constraints[k][0] for k in active]
    solution = solve_linear(matrix, rhs)
    if solution is None or not order_model.feasible(solution[:n]):
        return None
    return solution[:n]


def system_count(horizon):
    n = horizon + 1
    return factorial(horizon + 2) // 2 * sum(comb(2 * n, k) for k in range(n + 1))


def exact_scalar_worst_case(schedule, max_systems=10000):
    """Completed exact full scalar maximum, or fail before any partial result."""
    result = exact_scalar_potential(schedule, max_systems=max_systems)
    result["scope"] = "Full scalar fixed-schedule worst case; no outer schedule optimization"
    return result


def exact_scalar_potential(schedule, *, function_weights=None, quadratic_terms=(),
                           max_systems=10000):
    """Exact weighted-function/quadratic maximum with x_star=0 and x_0=1.

    Uses the same inputs as model and returns a full realizing function.
    The finite count cap is checked before any enumeration begins.
    """
    schedule = tuple(map(F, schedule))
    quadratic_terms = tuple((F(coefficient), tuple(left), tuple(right))
                            for coefficient, left, right in quadratic_terms)
    n, planned = len(schedule) + 1, system_count(len(schedule))
    if planned > max_systems:
        raise RuntimeError(f"Exact scalar enumeration needs {planned} systems; cap is {max_systems}")
    best, best_model, best_point, count, feasible = None, None, None, 0, 0
    for order in permutations(range(STAR, len(schedule) + 1)):
        if order.index(STAR) > order.index(0):
            continue
        current = model(schedule, order, function_weights=function_weights,
                        quadratic_terms=quadratic_terms)
        for size in range(n + 1):
            for active in combinations(range(len(current.constraints)), size):
                count += 1
                point = face_stationary_point(current, active)
                if point is None:
                    continue
                feasible += 1
                value = current.value(point)
                if best is None or value > best:
                    best, best_model, best_point = value, current, point
    if best is None or count != planned:
        raise AssertionError("Incomplete exact order/face enumeration")
    witness = recover_witness(best_model, best_point)
    return dict(value=best, gradients=best_point, order=best_model.order,
                witness=witness, systems=count, feasible_stationary_points=feasible,
                scope="Full scalar potential maximum at normalized x_0=1; no outer optimization")
