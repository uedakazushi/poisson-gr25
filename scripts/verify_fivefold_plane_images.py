#!/usr/bin/env python3
"""Evaluation and generic fibers for the regular plane graphs (6,1) and (17,3)."""

from argparse import ArgumentParser
import json

import sympy as S

from verify_fivefold_b_constants import CAP, chart, pfaffians
from verify_fivefold_nonvertical_e5 import P, Q, at, bracket, evaluate, orbit, rank, symtensor
from verify_fivefold_plane_regular import X, graphs, section
from verify_fivefold_projective_lines import W
from verify_fivefold_shear_eight import coefficients, constant_points, forms, normalize

DEST = Q.CERTIFICATE.with_name("fivefold_plane_images.json")
a, b, c, d, e = chart
t = X[61]
delta = a*c-b*b


def check(expr):
    assert S.cancel(expr) == 0


def compute_row(n, row):
    # The three independent torus weights absorb every common scalar.
    weights = S.Matrix([W[i] for i in row])
    assert weights.rank() == weights.row_join(S.ones(len(row), 1)).rank() == 3
    p = symtensor(row)
    assert all(not S.expand(v) for v in bracket(p, p).values())
    m = S.zeros(5)
    for (i, j), poly in zip(P.pairs, p):
        if j < 5:
            m[i, j] = S.factor(sum(v*S.prod(x**k for x, k in zip(chart, mon))
                                   for mon, v in poly.items()))
            m[j, i] = -m[i, j]
    A, B, C = coefficients(m)[:3]
    roots = (S.Matrix([[b**2, -a*b, a**2]])*forms(m)).applyfunc(S.factor)
    assert not roots[0]
    if n == 17:
        check(b*roots[1]-delta*C)
        check(a*roots[2]+delta*A)
    pf = pfaffians(m)
    L = 2*a**2*e-2*a*b*d+3*b*delta
    T = (16*t-5)*a**2-10*b*delta
    k = 4*delta*L/5 if n == 6 else 4*t*delta*T/25
    check(pf[3]-b*k)
    check(pf[4]+a*k)
    check(B**2-4*A*C-(16*a**2*delta**2/25 if n == 6 else delta**4))
    q = normalize(m)
    A, B, C, D, E, F, G, H, I, J = coefficients(q)
    assert A == C == E == F == H == 0
    if n == 6:
        assert roots == S.zeros(1, 3)
        assert not D
        check(B+4*a*delta/5)
        check(G+b*L/a)
        check(J+(4*a**3+9*delta*L-12*b*delta**2)/(4*a**2))
        check(I-b**3*(16*b*L+4*a*d*delta-3*b**2*delta)/(5*a**2*delta))
    else:
        check(B-delta**2)
        check(D+delta**3/b**3)
        check(G-4*b*t*T/(25*delta))
        # Rewrite in independent coordinates a,b,delta,d,e before cancelling.
        u = S.Symbol("delta")
        R = S.factor((G/D).subs(c, (u+b**2)/a))
        V = S.factor(((D*I-B*J)/D**2).subs(c, (u+b**2)/a))
        Z = S.factor((I/D).subs(c, (u+b**2)/a))-(16*t-5)*V/(12*t)
        s, v = (16*t-5)*a**2/(b*u), u/b**2
        check(R+4*t*(s-10)/(25*b*v**3))
        check(Z-4*t*(4*s**2-30*s-75-75*v)/(375*a*v**4))
        check(V.diff(e)-12*a*t*b**6/(5*u**4))
    sample = {i: z.subs(t, 2) for i, z in row.items()}
    return dict(
        row={str(i): str(v) for i, v in row.items()},
        chart=list(map(str, coefficients(m))), roots=list(map(str, roots)),
        p3_p4=[str(S.factor(z)) for z in pf[3:]], normal=list(map(str, coefficients(q))),
        minor_at_t2=rank(evaluate(orbit(at(sample))), 8 if n == 6 else 9),
    )


def inverse():
    w, R, Z, s, v, rho, nu, m = S.symbols("w R Z s v rho nu m")
    h = -25*(16*t-5)*R*w**2/(4*t)
    s0 = 10*h/(h-1)
    check(s0/(s0-10)-h)
    v0 = (4*s**2-30*s-75+15*Z*w*(s-10)**2/R)/75
    b0 = -4*t*(s-10)/(25*R*v**3*rho**2)
    a0 = w*b0*(s-10)/(v*rho)
    check(((16*t-5)*a0**2/(v*b0**3)-s).subs(s, s0))
    check(-4*t*(s-10)/(25*b0*v**3)-rho**2*R)
    check((4*t*(4*s**2-30*s-75-75*v)/(375*a0*v**4)-rho**3*Z).subs(v, v0))
    B, D, G, I, J = S.symbols("B D G I J")
    q = CAP.matrix([0, B, 0, D, 0, 0, G, 0, I, J])
    l = CAP.linear(S.diag(1, rho), nu)
    q1 = CAP.matrix([0, rho**2*B, 0, nu*D, 0, 0, nu*rho**2*G, 0,
                     nu*rho**3*I, nu**2*rho*J])
    assert (m*l*q*l.T-m*q1).applyfunc(S.expand) == S.zeros(5)
    return dict(h=str(h), s=str(s0), v=str(v0), a=str(a0), b=str(b0))


def compute():
    rows = {n: compute_row(n, section(p)) for (n, k), p, _ in graphs()
            if (n, k) in [(6, 1), (17, 3)]}
    assert set(rows) == {6, 17}
    return dict(rows=rows, constants=constant_points(), inverse=inverse())


def main():
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(compute(), sort_keys=True, indent=2)+"\n"
    if args.write:
        DEST.write_text(data)
    else:
        assert DEST.read_text() == data
    print("Plane images (6,1) and (17,3), normal forms and rational recovery")


if __name__ == "__main__":
    main()
