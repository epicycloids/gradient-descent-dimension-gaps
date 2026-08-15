"""Exact checks for robust three-step rank-two potential constructions."""

from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from itertools import combinations, permutations, product


class VerificationError(RuntimeError):
    """Raised when an exact theorem check fails."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise VerificationError(message)


LABELS = ("*", "0", "1", "2", "3")
CENTER = (F(9, 5), F(249, 100), F(123, 100))
X0 = (F(-995, 1000), F(95, 1000))
CENTER_LOCATIONS = {
    "*": (F(0), F(0)),
    "0": (F(-199, 200), F(19, 200)),
    "1": (F(1981, 2500), F(-77, 1250)),
    "2": (F(-15409, 50000), F(-2558, 3125)),
    "3": (F(-649, 50000), F(-30473, 50000)),
}
GRADIENTS = {
    "*": (F(0), F(0)),
    "0": (F(-993, 1000), F(87, 1000)),
    "1": (F(442, 1000), F(304, 1000)),
    "2": (F(-240, 1000), F(-170, 1000)),
    "3": (F(-50, 1000), F(-122, 1000)),
}

ROBUST_VALUES = {
    "*": F(0),
    "0": F(499491, 1000000),
    "1": F(13321727, 73750000),
    "2": F(220981977, 1475000000),
    "3": F(47267401, 737500000),
}

CENTER_SHORTEST_VALUES = {
    "*": F(0),
    "0": F(499491, 1000000),
    "1": F(469061, 2500000),
    "2": F(3837603, 25000000),
    "3": F(828889, 12500000),
}

POINTWISE_RADIUS = F(1, 59)
COMMON_WITNESS_RADIUS = F(3, 196)
SCALAR_CENTER_GRADIENT_SQUARED_BOUND = F(21, 250)

GRADIENT_NORM_CAPS = {
    "0": F(99681, 100000),
    "1": F(26823, 50000),
    "2": F(29411, 100000),
    "3": F(33, 250),
}

GRADIENT_NORM_SQUARED_MARGINS = {
    "0": F(121761, 10000000000),
    "1": F(23329, 2500000000),
    "2": F(6921, 10000000000),
    "3": F(1, 25000),
}


def add(left: tuple[F, F], right: tuple[F, F]) -> tuple[F, F]:
    return left[0] + right[0], left[1] + right[1]


def scale(factor: F, vector: tuple[F, F]) -> tuple[F, F]:
    return factor * vector[0], factor * vector[1]


def subtract(left: tuple[F, F], right: tuple[F, F]) -> tuple[F, F]:
    return add(left, scale(F(-1), right))


def dot(left: tuple[F, F], right: tuple[F, F]) -> F:
    return left[0] * right[0] + left[1] * right[1]


def iterates(schedule: tuple[F, F, F]) -> dict[str, tuple[F, F]]:
    locations = {"*": (F(0), F(0)), "0": X0}
    for index, step in enumerate(schedule):
        locations[str(index + 1)] = subtract(
            locations[str(index)],
            scale(step, GRADIENTS[str(index)]),
        )
    return locations


def edge_weight(
    first: str,
    second: str,
    locations: dict[str, tuple[F, F]],
) -> F:
    displacement = subtract(locations[second], locations[first])
    gradient_difference = subtract(GRADIENTS[first], GRADIENTS[second])
    return (
        dot(GRADIENTS[second], displacement)
        - dot(gradient_difference, gradient_difference) / 2
    )


def interpolation_slack(
    first: str,
    second: str,
    locations: dict[str, tuple[F, F]],
    values: dict[str, F],
) -> F:
    return edge_weight(first, second, locations) - (
        values[second] - values[first]
    )


def cube_vertices(radius: F) -> tuple[tuple[F, F, F], ...]:
    return tuple(
        product(*((center - radius, center + radius) for center in CENTER))
    )


def simple_terminal_paths() -> tuple[tuple[str, ...], ...]:
    paths: list[tuple[str, ...]] = [("*", "3")]
    intermediate = ("0", "1", "2")
    for length in range(1, len(intermediate) + 1):
        for middle in permutations(intermediate, length):
            paths.append(("*", *middle, "3"))
    return tuple(paths)


def simple_directed_cycles() -> tuple[tuple[str, ...], ...]:
    order = {label: index for index, label in enumerate(LABELS)}
    cycles: list[tuple[str, ...]] = []
    for length in range(2, len(LABELS) + 1):
        for nodes in combinations(LABELS, length):
            first = min(nodes, key=order.__getitem__)
            remaining = tuple(node for node in nodes if node != first)
            for tail in permutations(remaining):
                cycles.append((first, *tail))
    return tuple(cycles)


def path_cost(
    path: tuple[str, ...],
    locations: dict[str, tuple[F, F]],
) -> F:
    return sum(
        (edge_weight(first, second, locations) for first, second in zip(path, path[1:])),
        F(0),
    )


def cycle_cost(
    cycle: tuple[str, ...],
    locations: dict[str, tuple[F, F]],
) -> F:
    closed = (*cycle, cycle[0])
    return path_cost(closed, locations)


def fraction_text(value: F) -> str:
    return f"{value.numerator}/{value.denominator}"


def scalar_delta_bound(radius: F) -> F:
    return F(199, 50) * radius + radius * radius


def update_factor(step: F) -> F:
    """Exact Lipschitz factor for one smooth-convex gradient update."""

    return max(F(1), abs(F(1) - step))


def verify_common_witness_regime(
    center: tuple[F, F, F],
    radius: F,
) -> None:
    """Check every step and scalar-transfer regime used by the common witness."""

    require(
        0 < center[0] - radius and center[0] + radius < 2,
        "the first common-witness step leaves the unit-factor regime",
    )
    require(
        center[1] - radius > 2,
        "the second common-witness step leaves the exceptional regime",
    )
    require(
        0 < center[2] - radius and center[2] + radius < 2,
        "the third common-witness step leaves the unit-factor regime",
    )
    require(
        radius < F(77, 100),
        "the scalar transfer requires radius below 77/100",
    )


def common_witness_delta_bound(radius: F) -> F:
    """Bound the fixed interpolant's trajectory using its center gradients."""

    return radius * (
        (update_factor(CENTER[1]) + radius) * GRADIENT_NORM_CAPS["0"]
        + GRADIENT_NORM_CAPS["1"]
        + GRADIENT_NORM_CAPS["2"]
    )


def conjugate_branch(
    node: str,
    argument: tuple[F, F],
    locations: dict[str, tuple[F, F]],
    values: dict[str, F],
) -> F:
    """Value of the node's quadratic branch in the explicit interpolant."""

    gradient_displacement = subtract(argument, GRADIENTS[node])
    return (
        dot(locations[node], argument)
        - values[node]
        + dot(gradient_displacement, gradient_displacement) / 2
    )


def verify() -> dict[str, object]:
    require(sys.flags.optimize == 0, "optimized Python execution is not supported")

    pointwise_vertices = cube_vertices(POINTWISE_RADIUS)
    expected_pointwise_vertices = {
        tuple(
            CENTER[index] + sign * POINTWISE_RADIUS
            for index, sign in enumerate(signs)
        )
        for signs in product((F(-1), F(1)), repeat=3)
    }
    require(
        len(pointwise_vertices) == 8
        and set(pointwise_vertices) == expected_pointwise_vertices,
        "pointwise cube-vertex enumeration is incomplete",
    )
    slack_records: list[tuple[tuple[F, F, F], str, str, F]] = []
    for schedule in pointwise_vertices:
        locations = iterates(schedule)
        for first in LABELS:
            require(
                interpolation_slack(first, first, locations, ROBUST_VALUES) == 0,
                f"diagonal slack changed at {schedule}, node {first}",
            )
            for second in LABELS:
                if first == second:
                    continue
                slack = interpolation_slack(
                    first, second, locations, ROBUST_VALUES
                )
                require(
                    slack >= 0,
                    f"negative robust slack at {schedule}, pair {first},{second}",
                )
                slack_records.append((schedule, first, second, slack))

    require(len(slack_records) == 160, "unexpected robust slack count")
    minimum_slack = min(record[3] for record in slack_records)
    require(minimum_slack == 0, "unexpected robust minimum slack")
    zero_pairs = {
        (first, second)
        for _, first, second, slack in slack_records
        if slack == 0
    }
    require(
        zero_pairs == {("*", "0"), ("*", "1"), ("*", "3"), ("3", "2")},
        "unexpected robust active-edge set",
    )

    robust_edge_minima: dict[tuple[str, str], F] = {}
    for first in LABELS:
        for second in LABELS:
            if first == second:
                continue
            robust_edge_minima[(first, second)] = min(
                edge_weight(first, second, iterates(schedule))
                for schedule in pointwise_vertices
            )
            require(
                ROBUST_VALUES[second] - ROBUST_VALUES[first]
                <= robust_edge_minima[(first, second)],
                f"robust potential violates edge {first}->{second}",
            )
    positive_robust_edge_slacks = [
        robust_edge_minima[(first, second)]
        - (ROBUST_VALUES[second] - ROBUST_VALUES[first])
        for first in LABELS
        for second in LABELS
        if first != second
        and robust_edge_minima[(first, second)]
        > ROBUST_VALUES[second] - ROBUST_VALUES[first]
    ]
    require(
        min(positive_robust_edge_slacks) == F(567, 500000),
        "positive robust edge-slack floor changed",
    )

    cycles = simple_directed_cycles()
    require(len(cycles) == 84, "unexpected simple-cycle count")
    label_order = {label: index for index, label in enumerate(LABELS)}
    require(
        len(set(cycles)) == 84
        and all(
            2 <= len(cycle) <= len(LABELS)
            and len(set(cycle)) == len(cycle)
            and set(cycle) <= set(LABELS)
            and cycle[0] == min(cycle, key=label_order.__getitem__)
            for cycle in cycles
        ),
        "simple-cycle enumeration is incomplete or noncanonical",
    )
    cycle_records = [
        (
            cycle,
            min(
                cycle_cost(cycle, iterates(schedule))
                for schedule in pointwise_vertices
            ),
        )
        for cycle in cycles
    ]
    minimum_cycle = min(cycle_records, key=lambda record: record[1])
    require(
        minimum_cycle[1] == F(1341, 500000),
        "robust cycle margin changed",
    )
    require(minimum_cycle[1] > 0, "negative cycle enters the pointwise cube")

    paths = simple_terminal_paths()
    require(len(paths) == 16, "unexpected terminal-path count")
    require(
        len(set(paths)) == 16
        and all(
            path[0] == "*"
            and path[-1] == "3"
            and len(set(path[1:-1])) == len(path[1:-1])
            and set(path[1:-1]) <= {"0", "1", "2"}
            for path in paths
        ),
        "terminal-path enumeration is incomplete or malformed",
    )
    path_records = [
        (
            path,
            min(
                path_cost(path, iterates(schedule))
                for schedule in pointwise_vertices
            ),
        )
        for path in paths
    ]
    minimum_path = min(path_records, key=lambda record: record[1])
    pointwise_terminal = ROBUST_VALUES["3"]
    require(
        minimum_path == (("*", "3"), pointwise_terminal),
        "robust terminal path bound changed",
    )

    direct_center_weight = edge_weight("*", "3", iterates(CENTER))
    direct_center_margin = direct_center_weight - pointwise_terminal
    direct_sensitivity = []
    for coordinate in range(3):
        shifted_schedule = list(CENTER)
        shifted_schedule[coordinate] += 1
        direct_sensitivity.append(
            edge_weight("*", "3", iterates(tuple(shifted_schedule)))
            - direct_center_weight
        )
    direct_sensitivity = tuple(direct_sensitivity)
    require(
        direct_center_weight == CENTER_SHORTEST_VALUES["3"],
        "direct terminal edge no longer gives the center shortest value",
    )
    require(
        direct_center_margin == F(32741, 14750000),
        "direct terminal-edge center margin changed",
    )
    require(
        direct_sensitivity
        == (F(-9759, 250000), F(14797, 250000), F(-1637, 50000)),
        "direct terminal-edge schedule sensitivity changed",
    )
    direct_sensitivity_l1 = sum(map(abs, direct_sensitivity), F(0))
    require(
        direct_sensitivity_l1 == F(32741, 250000),
        "direct terminal-edge sensitivity norm changed",
    )
    exact_geometry_radius = direct_center_margin / direct_sensitivity_l1
    require(
        exact_geometry_radius == POINTWISE_RADIUS,
        "the exact fixed-geometry radius changed",
    )
    minimizing_schedule = tuple(
        center - POINTWISE_RADIUS
        if coefficient > 0
        else center + POINTWISE_RADIUS
        for center, coefficient in zip(CENTER, direct_sensitivity)
    )
    require(
        minimizing_schedule
        == (
            CENTER[0] + POINTWISE_RADIUS,
            CENTER[1] - POINTWISE_RADIUS,
            CENTER[2] + POINTWISE_RADIUS,
        ),
        "the minimizing direct-edge cube vertex changed",
    )
    require(
        edge_weight("*", "3", iterates(minimizing_schedule))
        == pointwise_terminal,
        "the direct edge is not tight at the claimed radius",
    )
    require(
        direct_center_weight
        - F(1, 58) * direct_sensitivity_l1
        < pointwise_terminal,
        "the direct edge does not reject the larger diagnostic radius",
    )

    initial_norm_squared = dot(X0, X0)
    require(
        initial_norm_squared == F(19981, 20000),
        "initial-radius calculation changed",
    )
    require(initial_norm_squared < 1, "initial point violates the radius bound")
    rank_minor = (
        GRADIENTS["0"][0] * GRADIENTS["1"][1]
        - GRADIENTS["0"][1] * GRADIENTS["1"][0]
    )
    require(
        rank_minor == F(-170163, 500000),
        "rank-two minor changed",
    )
    require(rank_minor != 0, "the robust atom no longer spans two dimensions")

    pointwise_delta = scalar_delta_bound(POINTWISE_RADIUS)
    require(
        pointwise_delta == F(11791, 174050),
        "pointwise scalar-transfer bound changed",
    )
    pointwise_comparator = (
        2 * pointwise_terminal
        - SCALAR_CENTER_GRADIENT_SQUARED_BOUND
        - pointwise_delta * pointwise_delta
    ) / (2 * pointwise_delta)
    require(
        pointwise_comparator == F(2998547822479, 10261117750000),
        "pointwise radical comparator changed",
    )
    pointwise_radical_margin = (
        pointwise_comparator * pointwise_comparator
        - SCALAR_CENTER_GRADIENT_SQUARED_BOUND
    )
    require(
        pointwise_radical_margin
        == F(
            146883895426887247705441,
            105290537479365062500000000,
        ),
        "pointwise radical margin changed",
    )
    require(pointwise_radical_margin > 0, "pointwise scalar gap is not strict")
    pointwise_sqrt_cap = F(29, 100)
    require(
        pointwise_sqrt_cap * pointwise_sqrt_cap
        - SCALAR_CENTER_GRADIENT_SQUARED_BOUND
        == F(1, 10000),
        "pointwise scalar square-root margin changed",
    )
    pointwise_scalar_upper = (
        pointwise_sqrt_cap + pointwise_delta
    ) ** 2 / 2
    require(
        pointwise_scalar_upper == F(15507969961, 242347220000),
        "pointwise scalar upper envelope changed",
    )
    pointwise_gap = pointwise_terminal - pointwise_scalar_upper
    require(
        pointwise_gap == F(7625162177, 75733506250000),
        "pointwise displayed gap changed",
    )
    require(pointwise_gap > 0, "pointwise displayed gap is not strict")

    center_locations = iterates(CENTER)
    require(
        center_locations == CENTER_LOCATIONS,
        "the displayed center locations do not match the gradient updates",
    )
    center_slacks = [
        interpolation_slack(
            first,
            second,
            center_locations,
            CENTER_SHORTEST_VALUES,
        )
        for first in LABELS
        for second in LABELS
        if first != second
    ]
    require(min(center_slacks) == 0, "center shortest potential is not tight")
    require(all(slack >= 0 for slack in center_slacks), "center data do not interpolate")

    center_zero_pairs = {
        (first, second)
        for first in LABELS
        for second in LABELS
        if first != second
        and interpolation_slack(
            first,
            second,
            center_locations,
            CENTER_SHORTEST_VALUES,
        )
        == 0
    }
    require(
        center_zero_pairs == {("*", "0"), ("*", "1"), ("*", "3"), ("3", "2")},
        "unexpected center active-edge set",
    )

    # At p=g_i, branch i dominates branch j by exactly S_{ji}.  This is the
    # supporting-plane identity behind the explicit conjugate interpolant.
    for first in LABELS:
        for second in LABELS:
            branch_difference = conjugate_branch(
                first,
                GRADIENTS[first],
                center_locations,
                CENTER_SHORTEST_VALUES,
            ) - conjugate_branch(
                second,
                GRADIENTS[first],
                center_locations,
                CENTER_SHORTEST_VALUES,
            )
            require(
                branch_difference
                == interpolation_slack(
                    second,
                    first,
                    center_locations,
                    CENTER_SHORTEST_VALUES,
                ),
                f"conjugate branch identity changed at {first},{second}",
            )

    for node, cap in GRADIENT_NORM_CAPS.items():
        norm_squared = dot(GRADIENTS[node], GRADIENTS[node])
        require(
            cap * cap - norm_squared
            == GRADIENT_NORM_SQUARED_MARGINS[node],
            f"gradient-norm squared margin changed at node {node}",
        )

    require(
        update_factor(CENTER[1]) == F(149, 100),
        "the exceptional center update factor changed",
    )
    verify_common_witness_regime(CENTER, COMMON_WITNESS_RADIUS)

    common_delta = common_witness_delta_bound(COMMON_WITNESS_RADIUS)
    require(
        common_delta == F(856669767, 24010000000),
        "common-witness trajectory bound changed",
    )
    common_delta_cap = F(223, 6250)
    require(
        common_delta_cap - common_delta == F(7033, 24010000000),
        "common-witness trajectory margin changed",
    )
    terminal_gradient_norm_squared = dot(GRADIENTS["3"], GRADIENTS["3"])
    require(
        terminal_gradient_norm_squared == F(2173, 125000),
        "terminal-gradient norm changed",
    )
    terminal_gradient_cap = GRADIENT_NORM_CAPS["3"]
    require(
        terminal_gradient_cap * terminal_gradient_cap
        - terminal_gradient_norm_squared
        == F(1, 25000),
        "terminal-gradient norm margin changed",
    )
    scalar_sqrt_cap = F(28983, 100000)
    require(
        scalar_sqrt_cap * scalar_sqrt_cap
        - SCALAR_CENTER_GRADIENT_SQUARED_BOUND
        == F(14289, 10000000000),
        "scalar square-root margin changed",
    )

    common_scalar_delta = scalar_delta_bound(COMMON_WITNESS_RADIUS)
    require(
        common_scalar_delta == F(58731, 960400),
        "common-witness scalar trajectory bound changed",
    )
    common_scalar_delta_cap = F(1529, 25000)
    require(
        common_scalar_delta_cap - common_scalar_delta == F(883, 120050000),
        "common-witness scalar trajectory margin changed",
    )

    common_terminal = CENTER_SHORTEST_VALUES["3"]
    common_lower_bound = (
        common_terminal - terminal_gradient_cap * common_delta_cap
    )
    require(
        common_lower_bound == F(770017, 12500000),
        "common-witness lower bound changed",
    )
    common_scalar_upper = (
        scalar_sqrt_cap + common_scalar_delta_cap
    ) ** 2 / 2
    require(
        common_scalar_upper == F(1231939801, 20000000000),
        "common-witness scalar upper bound changed",
    )
    common_gap = common_lower_bound - common_scalar_upper
    require(
        common_gap == F(87399, 20000000000),
        "common-witness gap changed",
    )
    require(common_gap > 0, "common-witness gap is not strict")

    return {
        "schema_version": "gd.n3-robust-potential-gap.v1",
        "status": "verified",
        "pointwise_cube_radius": fraction_text(POINTWISE_RADIUS),
        "pointwise_terminal_value": fraction_text(pointwise_terminal),
        "pointwise_directed_vertex_slacks": len(slack_records),
        "pointwise_active_edge_pairs": [
            f"{first}->{second}" for first, second in sorted(zero_pairs)
        ],
        "positive_robust_edge_slack_floor": fraction_text(
            min(positive_robust_edge_slacks)
        ),
        "simple_directed_cycles": len(cycles),
        "minimum_cycle_margin": fraction_text(minimum_cycle[1]),
        "simple_terminal_paths": len(paths),
        "minimum_terminal_path": "->".join(minimum_path[0]),
        "fixed_geometry_exact_radius": fraction_text(exact_geometry_radius),
        "direct_terminal_edge_center_margin": fraction_text(
            direct_center_margin
        ),
        "direct_terminal_edge_sensitivity_l1": fraction_text(
            direct_sensitivity_l1
        ),
        "pointwise_scalar_delta": fraction_text(pointwise_delta),
        "pointwise_radical_margin": fraction_text(pointwise_radical_margin),
        "pointwise_scalar_upper": fraction_text(pointwise_scalar_upper),
        "pointwise_gap": fraction_text(pointwise_gap),
        "initial_norm_squared": fraction_text(initial_norm_squared),
        "rank_two_minor": fraction_text(rank_minor),
        "center_locations": {
            node: [fraction_text(coordinate) for coordinate in location]
            for node, location in center_locations.items()
        },
        "exceptional_update_factor": fraction_text(update_factor(CENTER[1])),
        "common_witness_cube_radius": fraction_text(COMMON_WITNESS_RADIUS),
        "common_witness_center_value": fraction_text(common_terminal),
        "common_witness_trajectory_delta_bound": fraction_text(common_delta),
        "common_witness_trajectory_delta_cap": fraction_text(common_delta_cap),
        "common_witness_scalar_delta": fraction_text(common_scalar_delta),
        "common_witness_scalar_delta_cap": fraction_text(
            common_scalar_delta_cap
        ),
        "common_witness_lower_bound": fraction_text(common_lower_bound),
        "common_witness_scalar_upper": fraction_text(common_scalar_upper),
        "common_witness_gap": fraction_text(common_gap),
    }


def main() -> int:
    print(json.dumps(verify(), indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
