"""Interval bounds for the signed kernel integrals, using python-flint Arb.

The midpoint error is enclosed by the second derivative on each whole
panel.  The interval [0,1/2048] is bounded analytically.  The parameter
A used by the certificates is below two, so the logarithmic factor is
nonpositive throughout the integration domain.
"""
from flint import arb


def pieces(c, exponent, A):
    z = c*c
    ell = exponent*(A.log()+2*c.log()+(1+z).log()-(1+3*z).log())
    ellprime = exponent*(2/c+2*c/(1+z)-6*c/(1+3*z))
    ellsecond = exponent*(-2/z+2*(1-z)/(1+z)**2
                          -6*(1-3*z)/(1+3*z)**2)
    f = 2*c*ell.exp()/(1+z)**2
    d = 1/c+ellprime-4*c/(1+z)
    dprime = -1/z+ellsecond-4*(1-z)/(1+z)**2
    fsecond = f*(d*d+dprime)
    gsecond = f*((d*d+dprime)*ell+2*d*ellprime+ellsecond)
    return f, f*ell, fsecond, gsecond


def integrals(alpha, A, panels=2048):
    """Enclose the paper's I and L_1 for alpha > 0 and 0 < A < 2."""
    assert alpha > 0 and A > 0 and A < 2
    exponent = 1/(1+alpha)
    delta = arb(1)/2048
    width = (1-delta)/panels
    value_f, value_g, error_f, error_g = [arb(0) for _ in range(4)]
    for j in range(panels):
        lo, hi = delta+j*width, delta+(j+1)*width
        f, g, _, _ = pieces((lo+hi)/2, exponent, A)
        _, _, fsecond, gsecond = pieces(lo.union(hi), exponent, A)
        value_f += width*f
        value_g += width*g
        error_f += width**3*abs(fsecond)/24
        error_g += width**3*abs(gsecond)/24
    tail_f = (exponent*A.log()).exp()*delta**(2*exponent+2)/(exponent+1)
    tail_g = tail_f*exponent*(-A.log()-2*delta.log()
                               +(1+3*delta*delta).log()+1/(exponent+1))
    I = value_f+arb(0).union(tail_f)+arb(0, error_f.upper())
    L = value_g+(-tail_g).union(arb(0))+arb(0, error_g.upper())
    return I, L
