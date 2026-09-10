"""Exact arithmetic checks for the all-horizon positive-step gap extension."""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction as F


class VerificationError(RuntimeError):
    """Raised when an exact theorem check fails."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise VerificationError(message)


BASE_SCHEDULE = (F(9, 5), F(249, 100), F(123, 100))
SCALAR_CENTER_UPPER = F(25, 602)
COMMON_WITNESS_CENTER_VALUE = F(828889, 12500000)
PERFORMANCE_GAP = F(93245589, 3762500000)
EXCEPTIONAL_UPDATE_FACTOR = F(149, 100)
RHO_DENOMINATOR_FACTOR = 20
MINIMUM_HORIZON = 3
TAIL_MASS_BUDGET = PERFORMANCE_GAP / (4 * EXCEPTIONAL_UPDATE_FACTOR**2)


def fraction_text(value: F) -> str:
    return f"{value.numerator}/{value.denominator}"


def require_horizon(horizon: int) -> None:
    require(type(horizon) is int, "the horizon must be an integer")
    require(
        horizon >= MINIMUM_HORIZON,
        f"the theorem requires horizon at least {MINIMUM_HORIZON}",
    )


def perturbation_radius(horizon: int) -> F:
    require_horizon(horizon)
    return PERFORMANCE_GAP / (RHO_DENOMINATOR_FACTOR * horizon)


def geometric_power_majorant(exponent: int, radius: F) -> F:
    """Return the rational majorant for ``(1 + radius) ** exponent``.

    For nonnegative ``radius`` with ``exponent * radius < 1``, the binomial
    estimate ``binom(exponent, k) <= exponent**k`` gives

        (1 + radius)**exponent
        <= sum_{k >= 0} (exponent * radius)**k
        = 1 / (1 - exponent * radius).

    The checker verifies the hypotheses exactly and uses only the rational
    expression on the right; it never constructs a horizon-sized power.
    """

    require(type(exponent) is int, "the power exponent must be an integer")
    require(exponent >= 0, "the power exponent must be nonnegative")
    require(radius >= 0, "the perturbation radius must be nonnegative")
    exponent_mass = exponent * radius
    require(exponent_mass < 1, "the geometric majorant requires exponent*radius < 1")
    return 1 / (1 - exponent_mass)


def verify_symbolic_reductions() -> dict[str, str]:
    """Check the horizon-independent rational identities and inequalities."""

    require(
        PERFORMANCE_GAP
        == COMMON_WITNESS_CENTER_VALUE - SCALAR_CENTER_UPPER,
        "the center performance gap changed",
    )
    require(PERFORMANCE_GAP > 0, "the center performance gap is not positive")

    maximum_radius = PERFORMANCE_GAP / (
        RHO_DENOMINATOR_FACTOR * MINIMUM_HORIZON
    )
    require(
        PERFORMANCE_GAP < F(3, 5),
        "the reduction proving rho_M < 1/100 no longer applies",
    )
    require(maximum_radius < F(1, 100), "rho_M is not uniformly below 1/100")
    require(
        EXCEPTIONAL_UPDATE_FACTOR + F(1, 100) == F(3, 2),
        "the q + rho_M < 3/2 reduction changed",
    )

    require(PERFORMANCE_GAP < 1, "the exponent-mass reduction requires G < 1")
    require(F(10, 9) < 2, "the rational power majorant is not below 2")

    envelope_error_cap = (
        PERFORMANCE_GAP
        / RHO_DENOMINATOR_FACTOR
        * F(3, 2) ** 2
        * F(10, 9)
    )
    require(
        envelope_error_cap == PERFORMANCE_GAP / 8,
        "the continuity-envelope error cap changed",
    )

    scalar_envelope = SCALAR_CENTER_UPPER + envelope_error_cap
    witness_envelope = COMMON_WITNESS_CENTER_VALUE - envelope_error_cap
    require(
        scalar_envelope == F(191892227, 4300000000),
        "the displayed scalar perturbation bound changed",
    )
    require(
        witness_envelope == F(1902719123, 30100000000),
        "the displayed planar perturbation bound changed",
    )
    envelope_separation = witness_envelope - scalar_envelope
    require(
        envelope_separation == F(3, 4) * PERFORMANCE_GAP,
        "the exact envelope separation changed",
    )
    require(envelope_separation > 0, "the two continuity envelopes do not separate")

    require(
        TAIL_MASS_BUDGET == F(93245589, 33412505000),
        "the summable positive-tail budget changed",
    )
    require(TAIL_MASS_BUDGET < 2, "a permitted tail step need not be below two")
    tail_witness_lower = COMMON_WITNESS_CENTER_VALUE - PERFORMANCE_GAP / 4
    tail_separation = tail_witness_lower - SCALAR_CENTER_UPPER
    require(
        tail_separation == F(3, 4) * PERFORMANCE_GAP,
        "the positive-tail separation changed",
    )
    require(tail_separation > 0, "the positive-tail envelopes do not separate")

    first_coordinate_fraction = F(1, 4)
    tail_lower_fraction = F(1, 4)
    tail_center_fraction = F(1, 2)
    tail_upper_fraction = F(3, 4)
    require(
        tail_center_fraction - first_coordinate_fraction == tail_lower_fraction,
        "the positive tail lower endpoint changed",
    )
    require(
        tail_center_fraction + first_coordinate_fraction == tail_upper_fraction,
        "the positive tail upper endpoint changed",
    )
    require(0 < tail_lower_fraction < tail_upper_fraction < 1, "tail containment failed")
    require(first_coordinate_fraction < 1, "first-coordinate containment failed")
    require(
        min(BASE_SCHEDULE) - maximum_radius / 4 > 0,
        "the shifted cube no longer has positive first three steps",
    )

    return {
        "center_performance_gap": fraction_text(PERFORMANCE_GAP),
        "maximum_perturbation_radius": fraction_text(maximum_radius),
        "continuity_envelope_error_cap": fraction_text(envelope_error_cap),
        "scalar_envelope": fraction_text(scalar_envelope),
        "witness_envelope": fraction_text(witness_envelope),
        "envelope_separation": fraction_text(envelope_separation),
        "power_majorant_cap": "10/9",
        "tail_interval_in_radius_units": "[1/4,3/4]",
        "summable_positive_tail_budget": fraction_text(TAIL_MASS_BUDGET),
        "summable_positive_tail_separation": fraction_text(tail_separation),
    }


def verify_horizon(horizon: int) -> dict[str, int | str]:
    """Check the rational bounds at a supplied integer horizon."""

    require_horizon(horizon)
    radius = perturbation_radius(horizon)
    exponent = 2 * horizon - 3
    exponent_mass = exponent * radius

    maximum_radius = PERFORMANCE_GAP / (
        RHO_DENOMINATOR_FACTOR * MINIMUM_HORIZON
    )
    require(radius <= maximum_radius < F(1, 100), "the radius reduction failed")
    require(
        horizon * radius == PERFORMANCE_GAP / RHO_DENOMINATOR_FACTOR,
        "M*rho_M is not the claimed horizon-independent value",
    )
    require(exponent < 2 * horizon, "the exponent comparison failed")
    require(
        exponent_mass < PERFORMANCE_GAP / 10 < F(1, 10),
        "the exponent mass is not below 1/10",
    )

    power_majorant = geometric_power_majorant(exponent, radius)
    require(
        power_majorant == 1 / (1 - exponent_mass),
        "the geometric power majorant formula changed",
    )
    require(
        power_majorant >= 1,
        "the geometric power majorant cannot bound a nonnegative power",
    )
    require(
        power_majorant < F(10, 9) < 2,
        "the rational geometric power majorant is not below 2",
    )
    require(
        EXCEPTIONAL_UPDATE_FACTOR + radius < F(3, 2),
        "q + rho_M is not below 3/2",
    )

    envelope_error_cap = (
        horizon * radius * F(3, 2) ** 2 * F(10, 9)
    )
    require(
        envelope_error_cap == PERFORMANCE_GAP / 8,
        "the instantiated error envelope changed",
    )

    shifted_tail_center = radius / 2
    shifted_cube_radius = radius / 4
    tail_lower = shifted_tail_center - shifted_cube_radius
    tail_upper = shifted_tail_center + shifted_cube_radius
    require(tail_lower == radius / 4 > 0, "the tail lower endpoint is not positive")
    require(tail_upper == 3 * radius / 4 < radius, "the tail leaves the padded cube")
    require(shifted_cube_radius < radius, "the first coordinates leave the padded cube")
    require(
        min(BASE_SCHEDULE) - shifted_cube_radius > 0,
        "a first-three step can become nonpositive",
    )

    return {
        "horizon": horizon,
        "rho_M": fraction_text(radius),
        "power_exponent": exponent,
        "exponent_mass": fraction_text(exponent_mass),
        "geometric_power_majorant": fraction_text(power_majorant),
        "continuity_envelope_error_cap": fraction_text(envelope_error_cap),
        "shifted_cube_radius": fraction_text(shifted_cube_radius),
        "positive_tail_lower_endpoint": fraction_text(tail_lower),
        "positive_tail_upper_endpoint": fraction_text(tail_upper),
    }


def verify(horizon: int = MINIMUM_HORIZON) -> dict[str, object]:
    if not __debug__:
        raise VerificationError("optimized Python execution is not supported")

    symbolic = verify_symbolic_reductions()
    instantiated = verify_horizon(horizon)
    return {
        "status": "verified",
        "scope": "all-horizon positive-step dimension gap arithmetic",
        "symbolic_reductions": symbolic,
        "instantiated_horizon": instantiated,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "horizon",
        nargs="?",
        type=int,
        default=MINIMUM_HORIZON,
        help="one arbitrary theorem horizon to instantiate (default: 3)",
    )
    args = parser.parse_args(argv)
    try:
        report = verify(args.horizon)
    except VerificationError as error:
        print(f"VERIFICATION FAILED: {error}", file=sys.stderr)
        return 1
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
