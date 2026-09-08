"""Independent Arb upper certificate for Ye--Liu's strict sequence integral.

Convex tangents minorize the two weight functions on each panel; convexity
of Gamma then bounds its integral by an endpoint trapezoid. At each endpoint
a concave-objective tangent gives a rigorous upper bound on the optimized
Gamma value. Floating point is used only to choose that tangent's location.
The resulting upper bound remains valid at every positive chosen location.
"""

import argparse
import json
import math
from time import monotonic

from flint import arb, ctx


def approximate_optimizer(w, z, lam):
    """Diagnostic point only; its accuracy is not a certificate premise."""
    def values(tau):
        x = 2*tau/(1+math.sqrt(1+4*tau/w))
        y = 2*tau/(1+math.sqrt(1+4*tau/z))
        return x, y

    def residual(tau):
        x, y = values(tau)
        return 1/(2*tau)+1/(w+z+x+y)-lam

    lo, hi = 1/(2*lam), 1/lam
    while residual(hi) > 0:
        hi *= 2
    for _ in range(55):
        middle = (lo+hi)/2
        if residual(middle) > 0:
            lo = middle
        else:
            hi = middle
    return values((lo+hi)/2)


def gamma_upper(w, z, lam):
    """Arb enclosure of a valid upper bound for Gamma_lam(w,z)."""
    assert w > 0 and z > 0 and lam > 0
    xf, yf = approximate_optimizer(float(w.mid()), float(z.mid()), float(lam.mid()))
    # The decimal strings select exact positive rational tangent points;
    # Arb encloses their representation and every following operation.
    x, y = arb(repr(xf)), arb(repr(yf))
    assert x > 0 and y > 0
    sigma = w+z+x+y
    value = ((x*y).log()+2*sigma.log()-(w*z).log()
             -(w+x).log()-(z+y).log())/2-lam*(x+y)
    gx = 1/(2*x)+1/sigma-1/(2*(w+x))-lam
    gy = 1/(2*y)+1/sigma-1/(2*(z+y))-lam
    # Concavity: Gamma <= value + gx(x*-x)+gy(y*-y).
    # At any maximizer lambda*x*<3/2 and lambda*y*<3/2,
    # directly from the two first-order conditions. The looser 2/lambda
    # coordinate bound avoids importing the sharper optimizer-sum lemma.
    return value-gx*x-gy*y+(2/lam)*(abs(gx)+abs(gy))


def certify(alpha_text="0.6342", lambda_text="0.4506", panels=512, bits=128):
    if not 2 <= panels <= 4096:
        raise ValueError("Panel count outside the bounded local certificate range")
    if bits < 96:
        raise ValueError("Use at least 96 bits for this interval certificate")
    ctx.prec = bits
    alpha, lam = arb(alpha_text), arb(lambda_text)
    assert alpha > 0 and lam > 0
    power = 1+alpha
    width = arb(1)/(2*panels)

    def weight(t):
        return alpha*t**(-power)

    # First panel touches t=0. Coordinatewise decrease gives a finite
    # rectangle upper bound using the minimum of each weight on the panel.
    integral = width*gamma_upper(weight(width), alpha, lam)
    for index in range(1, panels):
        middle = (arb(index)+arb(1)/2)*width
        w, z = weight(middle), weight(1-middle)
        dw = power*width/(2*middle)
        dz = power*width/(2*(1-middle))
        # Convexity of W_alpha makes these tangent lines lower bounds.
        # Both endpoint coordinates are positive; Gamma is decreasing
        # in each argument and convex on this affine segment.
        wl, wr = w*(1+dw), w*(1-dw)
        zl, zr = z*(1-dz), z*(1+dz)
        assert wl > 0 and wr > 0 and zl > 0 and zr > 0
        integral += width*(gamma_upper(wl, zl, lam)+gamma_upper(wr, zr, lam))/2
    upper = 2*lam+2*integral
    return upper


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--alpha", default="0.6342")
    parser.add_argument("--lambda", dest="lambda_text", default="0.4506")
    parser.add_argument("--panels", type=int, default=512)
    parser.add_argument("--bits", type=int, default=128)
    parser.add_argument("--output")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Interval certificate requires assertions")
    start = monotonic()
    upper = certify(args.alpha, args.lambda_text, args.panels, args.bits)
    report = dict(
        arithmetic="Arb real balls with directed outward rounding",
        alpha=args.alpha, lambda_parameter=args.lambda_text,
        precision_bits=args.bits, panels=args.panels,
        rigorous_integral_upper_ball=str(upper),
        strictly_negative=bool(upper < 0),
        certifies_J_below_minus_one_over_20000=bool(upper < -arb(1)/20000),
        elapsed_seconds=monotonic()-start,
        method="convex weight tangents, Gamma convex trapezoids, concave optimizer tangent upper bounds",
        floating_point_role="selects positive tangent points only; no accuracy assumption is used",
        scope="Independent upper certificate for J, not a replay of the authors' unavailable code",
    )
    output = json.dumps(report, indent=2)+"\n"
    if args.output:
        with open(args.output, "w") as handle:
            handle.write(output)
    print(output, end="")
    if not upper < 0:
        raise SystemExit("Upper enclosure is not negative; no strict-slack certificate")


if __name__ == "__main__":
    main()
