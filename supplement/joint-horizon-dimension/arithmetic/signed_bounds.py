#!/usr/bin/env python3
"""Finite arithmetic certificates for the signed horizon--dimension bounds.

Run with python-flint installed. Growth and low-range comparisons use
exact fractions; logarithms and integrals use 256-bit Arb intervals.
The checks cover the deletion inequalities, the bracket for the critical
exponent, its derivative, and the weighted sublogarithmic bound.
"""
from fractions import Fraction as Q
from math import isqrt
import json
from flint import arb, ctx
from signed_moments import integrals


def aa(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def polynomial(coefficients, x):
    return sum(a*x**j for j, a in enumerate(coefficients))


def growth_certificates():
    """Verify the global growth line and both chord endpoint bounds."""
    # Global growth line, based at A=2/5.
    assert Q(529, 300) < Q(289, 144)
    m = Q(23, 25)
    coeff = [Q(12, 25), Q(28, 25), -Q(2711, 3600), -Q(24, 5), Q(4)]
    first = [j*coeff[j] for j in range(1, 5)]
    second = [j*first[j] for j in range(1, 4)]
    curvature = Q(7009, 1800)
    assert polynomial(second, Q(3, 4)) == curvature
    assert 96*Q(3, 4)-Q(144, 5) > 0
    margin = polynomial(coeff, m)-polynomial(first, m)**2/(2*curvature)
    assert margin == Q(120427647, 136894531250) > 0
    assert Q(17, 12)-Q(7, 6)*Q(2, 5) == Q(19, 20)

    def endpoint(A, bound, m0, lower_curvature, lower_margin):
        coeff = [3*A*A, 6*A-8*A*A,
                 4*A*A-16*A+3+bound*bound, 8*A-8, Q(4)]
        first = [j*coeff[j] for j in range(1, 5)]
        second = [j*first[j] for j in range(1, 4)]
        assert 96*Q(1, 2)+48*(A-1) > 0
        assert polynomial(second, Q(1, 2)) > lower_curvature
        margin = polynomial(coeff, m0)-polynomial(first, m0)**2/(2*lower_curvature)
        assert margin > lower_margin
        return margin

    R = Q(69809, 100000)
    high_margin = endpoint(1+R, 2/R, Q(821, 1000), Q(19), Q(1, 100000))
    old_bg = (2/R-Q(17, 12))/(R+Q(3, 5))
    old_ag = Q(17, 12)-Q(2, 5)*old_bg
    local_margin = endpoint(Q(11, 10), Q(109423, 50000),
                            Q(849, 1000), Q(4), Q(1, 100000))
    bg = (2/R-Q(109423, 50000))/(1+R-Q(11, 10))
    ag = Q(109423, 50000)-Q(11, 10)*bg
    assert ag+bg*(1+R) == 2/R and 0 < bg < Q(109423, 50000)
    return R, old_ag, old_bg, ag, bg, dict(
        global_margin=str(margin), high_endpoint_margin=str(high_margin),
        local_endpoint_margin=str(local_margin))


def low_range_certificate(R, old_bg):
    """Check the auxiliary deletion loss on the 128 rational cells."""
    c, k = old_bg*R/2, Q(7, 4)
    maximum_delta = 1-Q(41, 100)/R

    def quotient(d):
        return sum((d**j/(j+2) for j in range(12)), Q(0))+d**12/(14*(1-d))

    def upper_sqrt(x):
        scale = 2**40
        value = Q(isqrt(x.numerator*scale**2//x.denominator)+1, scale)
        assert value**2 > x
        return value

    maximum_u = upper_sqrt(Q(14, 3)*k*quotient(maximum_delta))
    assert c*maximum_delta*(R+maximum_u) < 1-c
    assert 1+Q(41, 100)-maximum_delta*maximum_u > Q(2, 5)
    for j in range(128):
        lo, hi = maximum_delta*j/128, maximum_delta*(j+1)/128
        q = quotient(hi)
        u = upper_sqrt(Q(14, 3)*k*q)
        lower = 1-u+sum((c**ell*lo**(ell-1)*(R+u)**ell/ell
                         for ell in range(1, 13)), Q(0))-(k-1)*hi*q
        assert lower > Q(1, 1000)


def critical_certificate(Rf, agf, bgf):
    """Enclose the critical deletion margin, exponent, and prefactors."""
    R, ag, bg = aa(Rf), aa(agf), aa(bgf)
    c = bg*R/2
    af, bf = Q(95703, 50000), Q(103, 80)
    a, b = aa(af), aa(bf)
    rs, r0 = aa(Q(11, 20)), aa(Q(6207, 10000))
    old_a = arb(4).log()-arb(7)/2*R.log()+arb(3)/2*aa(Q(61, 100)).log()
    old_b = arb(7)/(4*R)-arb(3)/(4*aa(Q(61, 100)))
    assert b > old_b and a-old_a-2*rs*(b-old_b) > aa(Q(1, 20000))
    loss = lambda r: (2/r).log()-1-a/2+b*r
    assert b*R < 1 and loss(rs) > 0 and loss(r0) > 0 and loss(R) < 0
    assert (1-b*rs)**2/2-loss(rs) > aa(Q(1, 2000))
    assert 1+rs-(arb(14)/3*loss(rs)).sqrt() > aa(Q(11, 10))
    v0 = (arb(14)/3*loss(r0)).sqrt()
    H0 = ag+bg*(1+r0-v0)
    vp0 = arb(7)/3*(b-1/r0)/v0
    value = (2/(r0*H0)).log()-v0-loss(r0)
    derivative = -b-bg/H0+(bg/H0-1)*vp0
    directed_margin = value-derivative**2/(2*c*c)
    assert directed_margin > aa(Q(1, 10000))

    gamma = lambda u: arb(16).log()-2*u.log()-2
    difference = lambda u: a-b*u-gamma(u)
    lo, hi = Q(3, 2), Q(2)
    assert difference(aa(lo)) > 0 and difference(aa(hi)) < 0
    for _ in range(64):
        mid = (lo+hi)/2
        val = difference(aa(mid))
        if val > 0:
            lo = mid
        else:
            assert val < 0
            hi = mid
    assert 2*R < aa(lo) < aa(hi) < 2 and b*aa(lo) > 2
    assert difference(2*R) > 0
    U, A = aa(lo).union(aa(hi)), aa(af/(1+bf))
    assert A > aa(Q(5, 6)) and A < U
    z, beta = A/U, b*U
    eta = gamma(A)-A
    eta_floor = gamma(aa(Q(5, 6)))-a+b*aa(Q(5, 6))
    assert 0 < eta_floor < arb(10).log()-2
    assert Q(41, 50)**2*8 > 4

    def correction(alpha):
        p = 1+alpha
        T = (z.log()/p).exp()
        Tp = -T*z.log()/p**2
        B = beta*(T-z)/alpha+(beta+2*p)*(T-1)-2*z.log()
        Bp = beta*(Tp/alpha-(T-z)/alpha**2)+2*(T-1)+(beta+2*p)*Tp
        return B, Bp

    alof, ahif = Q(5570593, 10000000), Q(1114119, 2000000)
    rows = []
    for alphaf, positive in [(alof, True), (ahif, False)]:
        alpha = aa(alphaf)
        I, _ = integrals(alpha, A)
        B, _ = correction(alpha)
        J = A/alpha+gamma(A)-2*(1+alpha)+2*(1+alpha)*I-B
        assert J > aa(Q(523, 1000000000)) if positive else J < -aa(Q(211, 1000000000))
        rows.append(dict(alpha=str(alphaf), J=str(J)))
    alpha = aa(alof).union(aa(ahif))
    I, L = integrals(alpha, A)
    _, Bp = correction(alpha)
    slope = A/alpha**2+2-2*I+2*L+Bp
    assert aa(Q(401664, 100000)) < slope < aa(Q(401666, 100000))
    assert (3+alpha)/slope < aa(Q(8, 9))
    assert 4*alpha*(1+alpha+eta).exp() < 20
    assert aa(Q(1, 10000000)) < 1+alpha+alpha.log()
    prefactor = (-eta).exp()/4*((1+alpha)/(2*arb(1).exp()*alpha))**(1+alpha)
    assert prefactor > aa(Q(1, 16))
    return dict(directed_margin=str(directed_margin), upper_join=[str(lo), str(hi)],
                A=str(af/(1+bf)), endpoint_charge=str(eta),
                uniform_charge=str(eta_floor), critical_rows=rows,
                slope=str(slope), prefactor=str(prefactor), exponent=str(1+ahif))


def weighted_certificate():
    """Verify the weighted deletion bound and its integral inequality."""
    beta, tau = aa(Q(5271, 5000)), aa(Q(30069, 40000))
    C, ag, bg = aa(Q(362, 75)), aa(Q(19, 20)), aa(Q(7, 6))
    R, split, r0 = aa(Q(9, 10)), aa(Q(41, 50)), aa(Q(1751, 2000))
    e = lambda r: beta*(r-1)-r.log()
    v = lambda r: (C*e(r)).sqrt()
    H = lambda r: ag+bg*(1+r-v(r))
    deficit = lambda r: tau/2+(2/(r*H(r))).log()-v(r)-e(r)
    assert beta*R < 1 and e(R) < 0 and e(split) > 0 and e(r0) > 0
    assert 1+aa(Q(1, 2))-v(aa(Q(1, 2))) > aa(Q(2, 5))
    assert H(aa(Q(1, 2))) > bg
    assert (1-beta*split)**2/2-e(split) > 0
    for j in range(2048):
        lo = aa(Q(1, 2)+Q(8, 25)*j/2048)
        hi = aa(Q(1, 2)+Q(8, 25)*(j+1)/2048)
        assert deficit(lo.union(hi)) > 0
    vp = C*(beta-1/r0)/(2*v(r0))
    derivative = -beta-bg/H(r0)+(bg/H(r0)-1)*vp
    margin = deficit(r0)-derivative**2/(2*aa(Q(49, 361)))
    assert margin > aa(Q(1, 10000))
    alpha, mu = aa(Q(19, 25)), aa(Q(287783, 200000))
    p, A = 1+alpha, alpha*mu
    assert 1 < A < 2
    I, _ = integrals(alpha, A)
    z, T, K = A/2, ((A/2).log()/p).exp(), 2*beta
    correction = K*(T-z)/alpha+(K+2*p)*(T-1)-2*z.log()
    J = mu+(16/(A*A)).log()-2-2*p*(1-I)-correction
    assert J < -tau
    eta = 2*e(A/2)
    assert eta > 0 and 4*alpha*(p+eta-tau).exp() < 20
    assert tau < p+eta+alpha.log() and A*(p*arb(2).log()).exp() > 2
    gain = (1-Q(19, 25))*Q(30069, 40000)/(3+Q(19, 25))
    assert gain == Q(90207, 1880000)
    return dict(tail_margin=str(margin), J=str(J), endpoint_charge=str(eta), gain=str(gain))


if __name__ == '__main__':
    ctx.prec = 256
    R, old_ag, old_bg, ag, bg, growth = growth_certificates()
    low_range_certificate(R, old_bg)
    result = dict(status='passed', precision_bits=256, growth=growth,
                  critical=critical_certificate(R, ag, bg), weighted=weighted_certificate())
    print(json.dumps(result, indent=2))
