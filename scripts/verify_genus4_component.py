#!/usr/bin/env python3
"""A new 26-dimensional Poisson component parametrized by a genus-four curve.

The polynomial family below is Poisson over the integral, absolutely
irreducible model Z[t,w]/((w-2)(w-4)^2+4*t^5*(w-6)).  The Jacobi identity
is checked in this quotient with exact rational arithmetic.  A point over
F_65521 is used ONLY to certify that specified minors do not vanish on
the characteristic-zero family.  It is not asserted to be a complex point.

Only the Python standard library and the existing repository scripts are
needed.  The geometric component and genus arguments are in the manuscript.
"""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import json

import polyvectors as P
import verify_heisenberg_families as H
from verify_components import PRIME, minor_certificate

CERTIFICATE = Path(__file__).resolve().parents[1] / 'certificates' / 'genus4_component.json'


def add(a, b, scale=1):
    out = a.copy()
    for m, c in b.items():
        out[m] = out.get(m, 0) + scale*c
        if not out[m]:
            del out[m]
    return out


def multiply(a, b):
    out = {}
    for (i,j), c in a.items():
        for (k,l), d in b.items():
            m = i+k, j+l
            out[m] = out.get(m, 0) + c*d
    return {m:c for m,c in out.items() if c}


def derivative(a, variable):
    out = {}
    for m,c in a.items():
        if m[variable]:
            n = list(m)
            n[variable] -= 1
            out[tuple(n)] = c*m[variable]
    return out


def value(a, t, w):
    return sum(c*t**i*w**j for (i,j),c in a.items())


def curve_equation():
    # Monic in w, so this integral model is free over Z[t].
    return {(0,3):1, (0,2):-10, (0,1):32, (0,0):-32,
            (5,1):4, (5,0):-24}


def remainder(a):
    """Normal form modulo w^3-10w^2+(32+4t^5)w-32-24t^5."""
    out = a.copy()
    lower = {(0,2):10, (0,1):-32, (5,1):-4,
             (0,0):32, (5,0):24}
    while any(j >= 3 for i,j in out):
        i,j = max((m for m in out if m[1] >= 3), key=lambda m:(m[1],m[0]))
        c = out.pop((i,j))
        for (k,l),d in lower.items():
            m = i+k, j-3+l
            out[m] = out.get(m, 0) + c*d
            if not out[m]:
                del out[m]
    return out


def coefficients():
    """Coordinates in (c1,c2,b10,b11,b12,...,b24), without denominators."""
    return [
        {(7,0):4, (2,2):5, (2,1):-20, (2,0):-8},
        {(7,0):28, (2,2):5, (2,1):-40, (2,0):64},
        {(5,0):40, (0,2):-10, (0,1):60, (0,0):-80},
        {(7,0):4, (2,2):-5, (2,1):20, (2,0):-8},
        {(4,0):-40},
        {(6,0):-80, (1,2):-10, (1,1):60, (1,0):-80},
        {(3,0):80, (3,1):-20},
        {(4,1):20},
        {(3,0):120, (3,1):-20},
        {(7,0):-12, (2,2):-5, (2,1):40, (2,0):-56},
        {(6,0):40, (1,2):10, (1,1):-60, (1,0):80},
        {(5,0):40},
    ]


def encode_polynomial(a):
    return [[i,j,str(c)] for (i,j),c in sorted(a.items())]


def combine(cs, basis, prime):
    q = [{} for _ in P.pairs]
    for c,b in zip(cs,basis):
        q = P.badd(q,b,c)
    return [{m:a % prime for m,a in v.items() if a % prime} for v in q]


def compute_certificate():
    labels, _, basis, _ = H.invariant_basis()
    pairs, equations = H.jacobi_quadrics(basis)
    assert len(equations) == 23
    C = coefficients()
    phases = [0,0]+[d*(r-d) % 5 for d in (1,2) for r in range(5)]
    # Q.Pi(t,w)=zeta^4 Pi(zeta^3*t,w), coefficient by coefficient.
    for phase,coefficient in zip(phases,C):
        assert all((4+3*i-phase) % 5 == 0 for i,j in coefficient)
    for equation in equations:
        out = {}
        for k,c in equation.items():
            i,j = pairs[k]
            out = add(out,multiply(C[i],C[j]),Fraction(c))
        assert not remainder(out), 'Jacobi remainder is nonzero.'

    p = PRIME
    t,w = 1,305
    f = curve_equation()
    assert value(f,t,w) % p == 0
    ft = value(derivative(f,0),t,w) % p
    fw = value(derivative(f,1),t,w) % p
    assert fw != 0
    cv = [value(c,t,w) % p for c in C]
    dv = [(fw*value(derivative(c,0),t,w)-ft*value(derivative(c,1),t,w)) % p for c in C]
    q = combine(cv,basis,p)
    dq = combine(dv,basis,p)
    assert all(a % p == 0 for v in P.linearized(q,q) for a in v.values())
    orbit = [P.lie_derivative(v,q) for v in P.vectors]
    oc = minor_certificate([P.sparse_column(v) for v in orbit])
    fc = minor_certificate([P.sparse_column(v) for v in orbit+[q,dq]])
    jc = minor_certificate([P.sparse_column(P.linearized(q,b)) for b in P.B])
    assert (oc['rank_mod_prime'],fc['rank_mod_prime'],jc['rank_mod_prime']) == (24,26,226)
    for v in orbit+[q,dq]:
        assert all(a % p == 0 for u in P.linearized(q,v) for a in u.values())

    rq = H.reflection(q)
    point = [1,2,3,5,7,11]
    pf = P.evaluate(P.bivector_pfaffian(q),point) % p
    rpf = P.evaluate(P.bivector_pfaffian(rq),point) % p
    assert pf and rpf
    projections_nonzero = []
    for sign in (1,-1):
        projection = P.badd(q,rq,sign)
        projections_nonzero.append(any(a % p for v in projection for a in v.values()))
    assert all(projections_nonzero)
    reflected_nonzero = [(i,list(m),a % p) for i,v in enumerate(P.linearized(rq,rq))
                         for m,a in sorted(v.items()) if a % p]
    assert reflected_nonzero
    # The fixed-locus tangent has dimension two at the same test point.
    columns = [{} for _ in C]
    for row,equation in enumerate(equations):
        for k,c in equation.items():
            i,j = pairs[k]
            c = Fraction(c)
            cmod = c.numerator*pow(c.denominator,-1,p) % p
            columns[i][row] = (columns[i].get(row,0)+cmod*cv[j]) % p
            columns[j][row] = (columns[j].get(row,0)+cmod*cv[i]) % p
    fixed = minor_certificate(columns)
    assert fixed['rank_mod_prime'] == 10
    return {
        'schema_version':1,
        'prime':p,
        'variables':['t','w'],
        'curve_equation_terms':encode_polynomial(f),
        'heisenberg_basis_labels':labels,
        'family_coefficient_terms':[encode_polynomial(c) for c in C],
        'exact_jacobi_remainders_over_Q_t_w_mod_f':23,
        'shear_identity':'Q.Pi(t,w)=zeta^4 Pi(zeta^3*t,w)',
        'shear_identity_verified_all_coefficients':True,
        'test_point_mod_prime':{'t':t,'w':w,'f_t':ft,'f_w':fw},
        'test_point_role':'Nonzero minors on the integral model; not a claimed complex point.',
        'orbit':oc,
        'family':fc,
        'jacobi':jc,
        'fixed_jacobi':fixed,
        'chart_point':point,
        'pfaffian_mod_prime':pf,
        'reflected_pfaffian_mod_prime':rpf,
        'cauchy_projections_nonzero':projections_nonzero,
        'reflected_jacobi_nonzero_example':reflected_nonzero[0],
        'component_dimension':26,
        'parameter_curve_geometric_genus':4,
        'full_poisson_classification_claimed':False,
    }


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--write-certificate',action='store_true')
    args = parser.parse_args()
    result = json.loads(json.dumps(compute_certificate()))
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
        print('wrote',CERTIFICATE)
    else:
        assert result == json.loads(CERTIFICATE.read_text())
        print('genus-four component certificate verified')
    print('exact Jacobi over Q[t,w]/(f); orbit 24; family 26; Jacobi 226; rank 6')
