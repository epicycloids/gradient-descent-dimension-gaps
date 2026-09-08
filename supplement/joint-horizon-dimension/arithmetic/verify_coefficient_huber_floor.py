"""Check finite rational coefficient identities and lower-root certificates."""

from fractions import Fraction as F
import argparse
import json
import random

from coefficient_huber_floor import coefficient_certificate, rational_floor, suggested_nodes


def verify():
    rng = random.Random(20260907)
    checks, examples = 0, []
    for n in range(1, 9):
        cert = coefficient_certificate(suggested_nodes(n))
        floor = rational_floor(cert)
        for _ in range(10):
            h = tuple(F(rng.randrange(0, 81), 10) for _ in range(n))
            values = []
            for x in cert['nodes']:
                p = x
                for step in h:
                    p *= 1-step*x*x
                values.append(p)
            assert sum(a*p for a,p in zip(cert['linear'],values)) == 1
            s = sum(h)
            assert sum(a*t*p for a,t,p in zip(cert['linear'],cert['cubic_ratio'],values)) == s
            m = max(map(abs,values))
            assert s <= cert['t']+cert['A']*m
            envelope = max(m*m/2, 1/(2*(1+2*s)))
            assert envelope >= floor['gap_lower']
            checks += 1
        low,high=floor['r_lower'],floor['r_upper']
        def polynomial(r):
            return 2*cert['A']*r**3+(2*cert['t']+1)*r*r
        assert polynomial(low) <= 1 < polynomial(high)
        examples.append(dict(horizon=n, gap_lower=str(floor['gap_lower']),
                             decimal=float(floor['gap_lower']),
                             root_bracket_width=str(high-low)))
    exact_one = coefficient_certificate((F(1),F(1,2)))
    assert exact_one['t'] == exact_one['A'] == 1
    assert 2*F(1,2)**3+3*F(1,2)**2 == 1
    return dict(arithmetic='exact rational', coefficient_and_envelope_checks=checks,
                exact_one_step_floor='1/8', examples=examples,
                scope='Finite sample certificates; asymptotic trigonometric formula uses the analytic proof')


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output')
    args=parser.parse_args()
    report=verify()
    serialized=json.dumps(report,indent=2)+'\n'
    if args.output:
        with open(args.output,'w') as stream:
            stream.write(serialized)
    print(serialized,end='')
