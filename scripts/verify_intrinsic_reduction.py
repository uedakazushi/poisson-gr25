#!/usr/bin/env python3
"""A regular fourfold Poisson tensor acquires a pole under projection to P4.

The calculation uses the full ambient Gaussian tensor, proves tangency and
Jacobi over Q, and independently checks the birational inverse and the pole.
It does not assert a failure of extension to Gr(2,5).
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json

import sympy as S
import polyvectors as P
import verify_linear_section_restriction as R

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'intrinsic_reduction.json'


def verify():
    ambient = P.gaussian(R.LINEAR_FORMS+[P.plucker[i] for i in (0, 1, 4)])
    assert not R.tangency_column(ambient, 2)
    assert not any(P.linearized(ambient, ambient))
    free = (0, 1, 4, 5)
    coefficients = [R.substitute(P.entry(ambient, i, j), 2)
                    for i, j in combinations(free, 2)]
    assert coefficients == [{}, {}, {}, {}, {}, {P.Z: 1}]

    a, b, u, v = S.symbols('a b u v')
    r, s, q, w = S.symbols('r s q w')
    forward = (v/u, a+b*b-a*b*v/u, a*v/u-b,
               a*v*v/u-b*v-u)
    backward = ((s-q*q)/(1-r*q), (r*s-q)/(1-r*q),
                w/(r*q-1), r*w/(r*q-1))
    for expression, variable in zip(forward, (r, s, q, w)):
        assert S.cancel(expression.subs(dict(zip((a,b,u,v), backward)),
                                       simultaneous=True)-variable) == 0
    for expression, variable in zip(backward, (a, b, u, v)):
        assert S.cancel(expression.subs(dict(zip((r,s,q,w), forward)),
                                       simultaneous=True)-variable) == 0
    bracket = S.diff(forward[3],u)*S.diff(forward[0],v) \
              - S.diff(forward[3],v)*S.diff(forward[0],u)
    transformed = S.factor(bracket.subs(dict(zip((a,b,u,v),backward)),
                                       simultaneous=True))
    assert S.cancel(transformed-(r*q-1)**2/w) == 0
    numerator, denominator = S.fraction(transformed)
    assert S.degree(denominator,w) == 1
    assert S.Poly(numerator,r,s,q,w).gcd(S.Poly(w,r,s,q,w)).total_degree() == 0
    assert S.diff(u,u)*S.diff(v/u,v)-S.diff(u,v)*S.diff(v/u,u) == 1/u
    return {
        'version': '2026-12-06 / v0.14',
        'field': 'Q', 'linear_sections': ['p03+p14','p13+p24'],
        'Gaussian_sections': ['p03+p14','p13+p24','p01','p02','p12'],
        'ambient_Jacobi_zero': True, 'ambient_tangent': True,
        'fourfold_coordinates': ['a=x0','b=x1','u=x4','v=x5'],
        'dependent_coordinates': ['x3=u','x2=a*v-b*u'],
        'bivector': 'd/du wedge d/dv',
        'projection_coordinates': ['r=v/u','s=a+b^2-a*b*v/u',
                                   'q=a*v/u-b','w=a*v^2/u-b*v-u'],
        'inverse': [str(e) for e in backward],
        'projection_bracket_w_r': str(transformed),
        'pole_divisor': 'w=0', 'generic_pole_order': 1,
        'blowup_chart': ['u=tau','v=tau*r'],
        'blowup_bivector': '(1/tau) d/dtau wedge d/dr',
        'conclusion': 'Regular Poisson classification on P4 does not directly '
                      'classify Y4 by this birational projection.'
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = verify()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('Verified: full Gaussian Jacobi and tangency, birational inverse, '
          'and a genuine first-order pole on P4.')
