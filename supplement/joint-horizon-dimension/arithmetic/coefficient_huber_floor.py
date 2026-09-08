"""Exact finite quadratic/Huber lower certificate from positive sample nodes.

Any distinct nodes in (0,1] are valid. Near-Chebyshev nodes are convenient,
but correctness never relies on floating-point trigonometric accuracy.
The analytic all-horizon result is in the companion coefficient-bound note.
"""

from fractions import Fraction as F
from math import cos, pi


def coefficient_certificate(nodes):
    nodes = tuple(map(F, nodes))
    if len(nodes) < 2 or len(set(nodes)) != len(nodes):
        raise ValueError("Use at least two distinct nodes")
    if any(x <= 0 or x > 1 for x in nodes):
        raise ValueError("Nodes must lie in (0,1]")
    linear, cubic_ratio = [], []
    for j, x in enumerate(nodes):
        a, t = 1 / x, F(0)
        for k, y in enumerate(nodes):
            if k != j:
                a *= -y*y / (x*x-y*y)
                t += 1 / (y*y)
        linear.append(a)
        cubic_ratio.append(t)
    t_min = min(cubic_ratio)
    norm = sum(abs(a)*(t-t_min) for a, t in zip(linear, cubic_ratio))
    return dict(nodes=nodes, linear=tuple(linear), cubic_ratio=tuple(cubic_ratio),
                t=t_min, A=norm)


def rational_floor(certificate, bits=70):
    """Rational lower and upper brackets for r and the certified gap floor."""
    if not isinstance(bits, int) or bits < 1 or bits > 256:
        raise ValueError("Use 1 through 256 bisections")
    t, a = certificate['t'], certificate['A']
    low, high = F(0), F(1)
    for _ in range(bits):
        mid = (low+high)/2
        if 2*a*mid**3+(2*t+1)*mid**2 <= 1:
            low = mid
        else:
            high = mid
    return dict(r_lower=low, r_upper=high, gap_lower=low*low/2)


def suggested_nodes(horizon, denominator=10**8):
    """Choose rational samples; no proof decision uses a floating cosine."""
    if not 1 <= horizon <= 16:
        raise ValueError("Local coefficient experiments are capped at horizon 16")
    k = 2*horizon+1
    return tuple(F(round(denominator*cos(j*pi/k)), denominator)
                 for j in range(horizon+1))
