#!/usr/bin/env python3
"""The eight-dimensional capture locus as evaluation image of the shear family (7,7)."""

from argparse import ArgumentParser
import json

import sympy as S

from verify_fivefold_b_constants import CAP, chart, cubic, pfaffians
from verify_fivefold_nonvertical_e5 import (
    A, P, Q, at, bracket, evaluate, orbit, rank, symtensor,
)
from verify_fivefold_projective_lines import W

DEST = Q.CERTIFICATE.with_name("fivefold_shear_eight.json")
t = S.Symbol("t")
a, b, c, d, e = chart


def point(x):
    return {3: -S.Rational(2, 3), 16: 2-x, 24: 1, 25: 1, 28: 1,
            29: S.Rational(3, 4), 57: x}


def action():
    row = point(t)
    f = S.eye(5)
    f[1, 1], f[4, 4], f[1, 4], f[4, 1] = 0, 0, 1, -1
    assert A.pullback(5, f, row) == point(2-t)
    s = S.Symbol("s")
    u = S.eye(5)
    u[2, 3] = s
    changed = A.pullback(5, u, row)
    assert changed[3] == -S.Rational(2, 3)
    assert changed[25] == 1+s and changed[30] == -2*s/3
    assert W[3] == W[57] == (2, 0, 0) and W[25] == W[30] == (1, 0, -1)
    assert {W[i] for i in row} == {(2, 0, 0), (1, 0, -1), (0, 0, -2)}
    r, w = S.symbols("r w")
    v = w+3*r/2
    base = row | {25: v, 28: v, 29: 3*v**2/4}
    q = A.pullback(5, u.subs(s, -3*r/2), base)
    target = row | {17: -3*r*(2-t)/2, 25: w, 28: w, 29: (2*w+r)*(6*w-9*r)/16,
                    30: r, 61: -3*r*t/2}
    assert set(q) == set(target)
    assert all(not S.expand(q[i]-c) for i, c in target.items())
    return {str(i): str(c) for i, c in changed.items()}


def coefficients(m):
    return [m[i, j] for i, j in [(0, 1), (0, 2), (1, 2), (0, 3), (0, 4),
                                 (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]]


def matrix():
    p = symtensor(point(t))
    assert all(not S.expand(v) for v in bracket(p, p).values())
    m = S.zeros(5)
    for (i, j), poly in zip(P.pairs, p):
        if j < 5:
            m[i, j] = S.factor(sum(v*S.prod(x**n for x, n in zip(chart, mon))
                                   for mon, v in poly.items()))
            m[j, i] = -m[i, j]
    return m


def forms(m):
    A0, B, C, D, E, F, G, H, I, _ = coefficients(m)
    return S.Matrix([[A0, -F, D], [B, -H-G, E+F], [C, -I, G]])


def constant_points():
    star = forms(CAP.normal(0, 0, 0, 0, 1))
    zero = forms(CAP.normal(0, 1, 1, 0, 0))
    assert star == S.Matrix([[0, 0, 0], [1, 0, 0], [0, 0, 0]])
    assert zero.det() != 0
    return dict(star_rank=int(star.rank()), Q000_det=str(zero.det()))


def normalize(m):
    p = pfaffians(m)
    u = S.cancel(p[4]/p[3])
    L = CAP.linear(S.Matrix([[1, u], [0, 1]]), 1)
    q = (L*m*L.T).applyfunc(S.factor)
    assert not q[0, 1]
    v = S.cancel(-q[1, 2]/q[0, 2])
    L = CAP.linear(S.Matrix([[1, 0], [v, 1]]), 1)
    q = (L*q*L.T).applyfunc(S.factor)
    L = CAP.shear(q[2, 3]/q[0, 2], -q[0, 4]/q[0, 2])
    return (L*q*L.T).applyfunc(S.factor)


def identities():
    m = matrix()
    forms_at_root = S.Matrix([[b**2, -a*b, a**2]])*forms(m)
    assert forms_at_root.applyfunc(S.expand) == S.zeros(1, 3)
    A0, B, C = coefficients(m)[:3]
    p = pfaffians(m)
    delta = a*c-b**2
    h = 2*a*e-2*b*d-3*b
    k = b*(3*t-5)**2*(h+3*b)/2+24*delta*(t-1)*d
    assert S.expand(B**2-4*A0*C-4*a**2*(t-1)**2*delta**2) == 0
    assert not S.expand(p[3]-2*a*b*(t-1)*delta*h/3)
    assert not S.expand(p[4]+2*a**2*(t-1)*delta*h/3)
    assert not S.expand(A0*p[3]**2+B*p[3]*p[4]+C*p[4]**2)
    assert not S.expand(cubic(p))
    q = normalize(m)
    normalized = [0, -2*a*(t-1)*delta, 0, 0, 0, 0, -b*h/3, 0,
                  -b**3*k/(18*a*(t-1)*delta), -h/2]
    assert all(not S.cancel(v-z) for v, z in zip(coefficients(q), normalized))
    B1, G1, I1, J1 = [normalized[i] for i in [1, 6, 8, 9]]
    assert not S.cancel(B1*I1*J1/G1**3-3*k/(2*h**2))
    return dict(
        chart=list(map(str, coefficients(m))), p3_p4=list(map(str, map(S.factor, p[3:]))),
        normalized=list(map(str, normalized)), K=str(k),
    )


def inverse():
    # Solve the four normalized equations with one invariant.
    h, B0, G0, I0, J0 = S.symbols("h B0 G0 I0 J0")
    delta = a*c-b**2
    k = 2*h**2*B0*I0*J0/(3*G0**3)
    d0 = (k-b*(3*t-5)**2*(h+3*b)/2)/(24*delta*(t-1))
    e0 = (h+2*b*d0+3*b)/(2*a)
    assert not S.cancel(2*a*e0-2*b*d0-3*b-h)
    assert not S.cancel(b*(3*t-5)**2*(h+3*b)/2+24*delta*(t-1)*d0-k)
    B1, G1 = -2*a*(t-1)*delta, -b*h/3
    I1, J1 = -b**3*k/(18*a*(t-1)*delta), -h/2
    rho = I1*G0/(G1*I0)
    mult = B1/(rho**2*B0)
    nu = G1/(mult*rho**2*G0)
    q0 = CAP.matrix([0, B0, 0, 0, 0, 0, G0, 0, I0, J0])
    l = CAP.linear(S.diag(1, rho), nu)
    target = CAP.matrix([0, B1, 0, 0, 0, 0, G1, 0, I1, J1])
    assert (mult*l*q0*l.T-target).applyfunc(S.cancel) == S.zeros(5)
    return {key: str(S.factor(v)) for key, v in
            zip(["d", "e", "rho", "mu_prime", "nu"], [d0, e0, rho, mult, nu])}


def compute():
    return dict(
        shear=action(), eval_at_t_137=rank(evaluate(orbit(at(point(137)))), 8),
        constants=constant_points(), identities=identities(), recovery=inverse(),
    )


def main():
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(compute(), sort_keys=True, indent=2)+"\n"
    if args.write:
        DEST.write_text(data)
    else:
        assert DEST.read_text() == data
    print("Shear (7,7): common root, rank eight, generic evaluation and formal branches")


if __name__ == "__main__":
    main()
