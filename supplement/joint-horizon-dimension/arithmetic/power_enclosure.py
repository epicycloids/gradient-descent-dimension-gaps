"""Exact dyadic upper enclosures for x**log2(1+sqrt(2)).

Only integer arithmetic is used. Logarithms use the positive atanh series;
the exponential uses its positive Taylor series and a geometric tail.
Chord interpolation is an upper bound because the exponent lies in (1, 2).
"""
from math import isqrt

BITS = 128
Q = 1 << BITS
TERMS = 80


def ceil_div(a, b):
    assert a >= 0 and b > 0
    return (a + b - 1) // b


def log_ratio_bounds(num, den):
    """Return integers lo, hi with lo/Q <= log(num/den) <= hi/Q."""
    assert den > 0 and den <= num <= 3 * den
    lo = Q * (num - den) // (num + den)
    hi = ceil_div(Q * (num - den), num + den)
    t2lo = lo * lo // Q
    t2hi = ceil_div(hi * hi, Q)
    assert t2hi < Q
    plo, phi = lo, hi
    slo = shi = 0
    for j in range(TERMS):
        odd = 2 * j + 1
        slo += plo // odd
        shi += ceil_div(phi, odd)
        plo = plo * t2lo // Q
        phi = ceil_div(phi * t2hi, Q)
    tail = ceil_div(2 * phi * Q, (2 * TERMS + 1) * (Q - t2hi))
    return 2 * slo, 2 * shi + tail


def silver_constants():
    sqlo = isqrt(2 * Q * Q)
    assert sqlo * sqlo <= 2 * Q * Q < (sqlo + 1) ** 2
    rlo, rhi = Q + sqlo, Q + sqlo + 1
    lrlo = log_ratio_bounds(rlo, Q)[0]
    lrhi = log_ratio_bounds(rhi, Q)[1]
    l2lo, l2hi = log_ratio_bounds(2, 1)
    slo = lrlo * Q // l2hi
    shi = ceil_div(lrhi * Q, l2lo)
    assert Q < slo <= shi < 2 * Q
    return dict(rho_lower=rlo, rho_upper=rhi, exponent_lower=slo,
                exponent_upper=shi, log_two_lower=l2lo, log_two_upper=l2hi)


def exp_upper(z):
    """An integer upper bound on Q*exp(z/Q), for 0 <= z/Q <= 1."""
    assert 0 <= z <= Q
    total = term = Q
    for k in range(1, TERMS + 1):
        term = ceil_div(term * z, Q * k)
        total += term
    next_term = ceil_div(term * z, Q * (TERMS + 1))
    tail = ceil_div(next_term * (TERMS + 2) * Q,
                    (TERMS + 2) * Q - z)
    return total + tail


def unit_knots(parts=4096):
    """Upper bounds on Q*(1+j/parts)**s, j=0,...,parts."""
    constants = silver_constants()
    out = []
    for j in range(parts + 1):
        loghi = log_ratio_bounds(parts + j, parts)[1]
        zhi = ceil_div(loghi * constants['exponent_upper'], Q)
        out.append(exp_upper(zhi))
    return out


def scaled_knots(k, unit):
    """Upper bounds at 2**k times the unit-grid locations."""
    assert k >= 0
    rhohi = silver_constants()['rho_upper']
    scale = Q
    for _ in range(k):
        scale = ceil_div(scale * rhohi, Q)
    return [ceil_div(scale * v, Q) for v in unit]


def certify_seed_ranges(inv_f, inverse_denominator, exponents,
                        parts=4096, constant_denominator=10**9):
    """Bound (n+1)**s/(2*z_n) on each requested dyadic seed interval.

    The supplied integers satisfy z_n >= inv_f[n]/inverse_denominator.
    Each returned rational constant is checked at every seed using the
    upper chords of x**s and integer comparisons.
    """
    unit = unit_knots(parts)
    rows = []
    for k in exponents:
        first = 1 << k
        last = 2 * first - 1
        assert last < len(inv_f) and first % parts == 0
        step = first // parts
        knots = scaled_knots(k, unit)
        largest = worst = 0
        for n in range(first, last + 1):
            j, r = divmod(n + 1 - first, step)
            if r == 0:
                chord_numerator = step * knots[j]
            else:
                chord_numerator = (step-r)*knots[j] + r*knots[j+1]
            num = constant_denominator * inverse_denominator * chord_numerator
            den = 2 * inv_f[n] * step * Q
            candidate = ceil_div(num, den)
            if candidate > largest:
                largest, worst = candidate, n
        # A separate pass verifies the selected rational constant at every seed.
        for n in range(first, last + 1):
            j, r = divmod(n + 1 - first, step)
            v = step*knots[j] if r == 0 else (step-r)*knots[j]+r*knots[j+1]
            assert constant_denominator*inverse_denominator*v <= 2*largest*inv_f[n]*step*Q
        rows.append(dict(first=first, last=last, minimum_horizon=first-1,
                         constant_numerator=largest,
                         constant_denominator=constant_denominator,
                         first_maximizing_seed=worst, comparisons=last-first+1))
    return dict(arithmetic='exact integers with outward dyadic rounding',
                bits=BITS, series_terms=TERMS, grid_parts=parts,
                constants={k:str(v) for k,v in silver_constants().items()},
                seed_ranges=rows)
