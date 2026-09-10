"""Rational certificate for the elliptic constant in the accompanying paper.

The complete elliptic integrals use the modulus q. Power series with
explicit geometric tails enclose K(q), E(q), and the scalar equation
from the accompanying paper. All numerical comparisons use Fraction.
"""

from fractions import Fraction as Q


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def atan_partial(x, terms):
    return sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1)
               for j in range(terms))


PI_LO = 16 * atan_partial(Q(1, 5), 32) - 4 * atan_partial(Q(1, 239), 33)
PI_HI = 16 * atan_partial(Q(1, 5), 33) - 4 * atan_partial(Q(1, 239), 32)


def elliptic_bounds(q, terms=60):
    """Enclose K, E, v=2E-K, U=K/v, and H=U-1+2q^2-v^2."""
    t = q * q
    check(0 < t < 1, "The squared modulus must lie in (0, 1).")
    coefficient = power = Q(1)
    ksum = esum = Q(1)
    for j in range(1, terms + 1):
        coefficient *= Q(2 * j - 1, 2 * j) ** 2
        power *= t
        ksum += coefficient * power
        esum -= coefficient * power / (2 * j - 1)
    # Each coefficient is at most one. All omitted terms have known sign.
    ktail = t ** (terms + 1) / (1 - t)
    etail = ktail / (2 * terms + 1)
    check(esum - etail > 0, "The lower series bound for E must be positive.")
    kl, kh = PI_LO * ksum / 2, PI_HI * (ksum + ktail) / 2
    el, eh = PI_LO * (esum - etail) / 2, PI_HI * esum / 2
    vl, vh = 2 * el - kh, 2 * eh - kl
    check(0 < vl < vh, "The interval for v must be positive and ordered.")
    ul, uh = kl / vh, kh / vl
    hl = ul - 1 + 2 * t - vh ** 2
    hh = uh - 1 + 2 * t - vl ** 2
    return (kl, kh), (el, eh), (vl, vh), (ul, uh), (hl, hh)


def main():
    check(0 < PI_LO < PI_HI, "The interval for pi must be positive and ordered.")
    q_lo = Q(58413072912712, 10 ** 14)
    q_hi = Q(58413072912713, 10 ** 14)
    low, high = elliptic_bounds(q_lo), elliptic_bounds(q_hi)
    check(low[4][1] < 0 < high[4][0],
          "The endpoint intervals do not certify opposite signs of H.")
    u_lo, u_hi = low[3][0], high[3][1]
    c_lo, c_hi = u_lo ** 2 / 8, u_hi ** 2 / 8
    check(Q(304194775980, 10 ** 12) < c_lo,
          "The displayed lower bound for C was not certified.")
    check(c_hi < Q(304194775981, 10 ** 12),
          "The displayed upper bound for C was not certified.")
    print("PASS: 0.58413072912712 < q_* < 0.58413072912713")
    print("PASS: 0.304194775980 < C < 0.304194775981")


if __name__ == "__main__":
    main()
