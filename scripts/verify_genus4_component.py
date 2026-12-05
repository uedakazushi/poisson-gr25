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
from itertools import combinations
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


def tate_two_torsion_check():
    """Tate 2-torsion and the coefficients of its cyclic 5-isogeny quotient."""
    one={(0,0):1};u={(5,0):1};u2=multiply(u,u)
    a={(0,2):1,(0,1):-8,(0,0):16}   # (w-4)^2
    b={(0,2):1,(0,1):-12,(0,0):36}  # (w-6)^2
    a2=multiply(a,a);b2=multiply(b,b)
    # x=-a/b in 4x^3+(u^2+6u+1)x^2+2(u^2+u)x+u^2.
    term=add({},multiply(a2,a),-4)
    term=add(term,multiply(add(add(u2,u,6),one),multiply(a2,b)))
    term=add(term,multiply(add(u2,u),multiply(a,b2)),-2)
    term=add(term,multiply(u2,multiply(b2,b)))
    assert not remainder(term)
    # Inverse rational map:
    # w=[6u(x+1)^2+26x^2+6x]/[u(x+1)^2+5x^2+x].
    ba=add(b,a,-1);square=multiply(ba,ba);ab=multiply(a,b)
    den=add(add(multiply(u,square),a2,5),ab,-1)
    num=add(add({},multiply(u,square),6),a2,26)
    num=add(num,ab,-6)
    relation=add(multiply({(0,1):1},den),num,-1)
    factor={(0,2):4,(0,1):-40,(0,0):100}
    assert relation==multiply(factor,curve_equation())
    assert remainder(den)
    # Short Weierstrass coordinates for the Tate curve, then Velu's formula
    # for the kernel {+/-P,+/-2P}, P=(0,0), 2P=(-u,u^2).
    scale=lambda q,c:{m:Fraction(c)*v for m,v in q.items()}
    b2=add(add(one,u,6),u2)
    b4=add(u,u2)
    c4=add(multiply(b2,b2),b4,-24)
    c6=add(scale(multiply(multiply(b2,b2),b2),-1),multiply(b2,b4),36)
    c6=add(c6,u2,-216)
    A=scale(c4,Fraction(-1,48));B=scale(c6,Fraction(-1,864))
    x1=scale(b2,Fraction(1,12));x2=add(x1,u,-1)
    t_sum={};w_sum={}
    for x in (x1,x2):
        x2_poly=multiply(x,x)
        t_sum=add(t_sum,add(scale(x2_poly,3),A),2)
        w_term=add(scale(multiply(x2_poly,x),5),multiply(A,x),3)
        w_term=add(w_term,B,2)
        w_sum=add(w_sum,w_term,2)
    quotient_c4=scale(add(A,t_sum,-5),-48)
    quotient_c6=scale(add(B,w_sum,-7),-864)
    assert quotient_c4=={(20,0):1,(15,0):-228,(10,0):494,(5,0):228,(0,0):1}
    assert quotient_c6=={(30,0):-1,(25,0):-522,(20,0):10005,
                          (10,0):10005,(5,0):522,(0,0):-1}
    return {
        'u':'t^5',
        'curve':'y^2+(1+u)*x*y+u*y=x^3+u*x^2',
        'two_torsion_cubic':'4*x^3+(u^2+6*u+1)*x^2+2*(u^2+u)*x+u^2',
        'x':'-(w-4)^2/(w-6)^2',
        'inverse_w':'(6*u*(x+1)^2+26*x^2+6*x)/(u*(x+1)^2+5*x^2+x)',
        'cubic_remainder_zero':True,
        'inverse_identity_verified':True,
        'gaussian_elliptic_curve_identification_claimed':False,
        'velu_quotient_kernel':'<(0,0)> of order 5',
        'velu_quotient_c4_terms':encode_polynomial(quotient_c4),
        'velu_quotient_c6_terms':encode_polynomial(quotient_c6),
        'velu_quotient_equals_bianchi_short_weierstrass_coefficients':True,
    }


def gaussian_two_torsion_check(basis):
    """Exact coordinates for the Gaussian elliptic curve and its 2-torsion.

    The external geometric input identifying inversion is Kaneko--Kuwata,
    arXiv:2510.27395v2, Lemma 3.3 and Theorem 4.1.  Every displayed
    substitution and the Cauchy projection identity are checked here.
    """
    # For this calculation the six polynomial variables are (t,d0,...,d4).
    t6 = P.variable(0)
    ds = [P.variable(i+1) for i in range(5)]
    ps = {}
    for i in range(5):
        for j,v in (((i+1) % 5,P.mul(t6,ds[(i+2) % 5])),
                    ((i+2) % 5,ds[i])):
            scale = -1 if j == (i+1) % 5 else 1
            if i > j:
                scale = -scale
            pair = tuple(sorted((i,j)))
            v = {m:scale*c for m,c in v.items()}
            assert pair not in ps or ps[pair] == v
            ps[pair] = v
    quadrics = []
    for i in range(5):
        q = P.mul(t6,P.mul(ds[i],ds[i]))
        q = P.add(q,P.mul(P.mul(t6,t6),P.mul(ds[(i-1) % 5],ds[(i+1) % 5])))
        q = P.add(q,P.mul(ds[(i-2) % 5],ds[(i+2) % 5]),-1)
        quadrics.append(q)
    plucker_relations = []
    for a,b,c,d in combinations(range(5),4):
        relation = P.add(P.mul(ps[a,b],ps[c,d]),P.mul(ps[a,c],ps[b,d]),-1)
        relation = P.add(relation,P.mul(ps[a,d],ps[b,c]))
        matches = [(i,sign) for i,q in enumerate(quadrics) for sign in (1,-1)
                   if relation == {m:sign*v for m,v in q.items()}]
        assert len(matches) == 1
        plucker_relations.append({'indices':[a,b,c,d],
                                 'quadric_index':matches[0][0],
                                 'sign':matches[0][1]})
    # x_i=d_(2i) changes the quadrics to t*x_i^2+t^2*x_(i+2)*x_(i-2)
    # -x_(i+1)*x_(i-1), i.e. t times the Bianchi equation.
    xs = [ds[2*i % 5] for i in range(5)]
    for i in range(5):
        q = P.mul(t6,P.mul(xs[i],xs[i]))
        q = P.add(q,P.mul(P.mul(t6,t6),P.mul(xs[(i+2) % 5],xs[(i-2) % 5])))
        q = P.add(q,P.mul(xs[(i+1) % 5],xs[(i-1) % 5]),-1)
        assert q == quadrics[2*i % 5]

    one = {(0,0):Fraction(1)}
    t = {(1,0):Fraction(1)}
    t2 = multiply(t,t)
    t3 = multiply(t2,t)
    t5 = multiply(t2,t3)
    xi = {(0,0):Fraction(2),(0,1):Fraction(-1,2)}
    xi2 = multiply(xi,xi)
    cubic = add(add(multiply(xi2,xi),xi2,-1),multiply(t5,xi))
    cubic = add(cubic,t5)
    assert cubic == {m:Fraction(-c,8) for m,c in curve_equation().items()}
    # Cleared coordinates of the nonzero 2-torsion point from Thm.4.1.
    point = [multiply(t3,add(xi,one)),multiply(t,xi),xi2,xi2,multiply(t,xi)]
    for i in range(5):
        q = multiply(t,multiply(point[i],point[i]))
        q = add(q,multiply(t2,multiply(point[(i+2) % 5],point[(i-2) % 5])))
        q = add(q,multiply(point[(i+1) % 5],point[(i-1) % 5]),-1)
        assert not remainder(q)
    assert point[1] == point[4] and point[2] == point[3]

    # pr_+(Pi_B)=40*t^2*pr_+(Gamma(1,t)); factors of 1/2 cancel.
    family = {}
    for coefficient,q in zip(coefficients(),basis):
        qp = P.badd(q,H.reflection(q))
        for m,c in coefficient.items():
            family[m] = P.badd(family.get(m,[{} for _ in P.pairs]),qp,c)
    for i,q in enumerate(H.gaussian_curve()):
        m = i+2,0
        family[m] = P.badd(family.get(m,[{} for _ in P.pairs]),
                          P.badd(q,H.reflection(q)),-40)
    assert all(not any(q) for q in family.values())
    return {
        'source':'Kaneko--Kuwata, arXiv:2510.27395v2, Eq.(1.1),(4.4), Theorem 4.1',
        'plucker_elimination':plucker_relations,
        'bianchi_coordinates':'x_i=d_(2i mod 5), phi=t',
        'xi':'(4-w)/2',
        'bring_equation_is_minus_eight_times_bianchi_cubic':True,
        'two_torsion_point':'[t^3*(xi+1):t*xi:xi^2:xi^2:t*xi]',
        'five_bianchi_equation_remainders_zero':True,
        'cauchy_plus_identity':'pr_+(Pi_B)=40*t^2*pr_+(Gamma(1,t))',
        'cauchy_plus_identity_verified_all_coefficients':True,
        'poisson_G_orbit_classification_claimed':False,
    }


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
        'auxiliary_tate_two_torsion':tate_two_torsion_check(),
        'gaussian_two_torsion_geometry':gaussian_two_torsion_check(basis),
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
