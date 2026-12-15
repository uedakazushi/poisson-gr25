#!/usr/bin/env python3
"""Transverse equations, full ranks and orbit comparisons at six double-family jumps."""

from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json

import flint
import sympy as S

from verify_fivefold_mixed_double import M9, M17, R9, R17
from verify_fivefold_mixed_smooth import FORMS, e, specialize
from verify_fivefold_nonvertical_e5 import (
    A, E, P, Q, at, bracket, col, evaluate, orbit, rank, t,
)
from verify_fivefold_projective_lines import W

DEST = Q.CERTIFICATE.with_name("fivefold_jump_double.json")
Z = S.Integer(1)
F = S.Rational
J = e(0, 3)+e(1, 4)-e(3, 0)-e(4, 1)
X9 = e(2, 4)-e(4, 1)
X17 = e(4, 0)+e(3, 1)

# The two indices Z6 and J2 refer to known components.
EXTRA = {
    "Z6": {26: Z},
    "J10": {21: Z, 11: Z},
    "J11": {31: Z, 5: F(1, 2), 26: F(1, 8)},
    "J12": {32: Z},
    "J2": {121: Z, 116: -F(5, 7), 118: F(1, 7)},
}
# name, row, slope, evaluation rank, transverse character, X, Y data
CASES = (
    ("Z6", 9, "2/7", 8, 1, X9, ("5/2", "-1/2", "3/2")),
    ("J10", 9, "2/5", 9, 1, X9, ("3/2", "-1/2", "3/2")),
    ("J11", 17, "-11/3", 10, -6, X17, ("-2/3", "-1/3", "0")),
    ("J12", 17, "-13/9", 10, -8, X17, ("-3/4", "-1/4", "1/4")),
    ("J2", 17, "1", 9, 2, X17-F(3, 7)*e(0, 3), ("1/2", "-3/2", "-7/2")),
)
NIL = [
    {76: Z, 18: -Z, 38: F(3, 2), 12: F(3, 2)},
    {107: Z, 69: -Z, 89: -5*Z, 53: -F(3, 4), 51: -F(3, 4),
     94: -3*Z, 101: -F(3, 4)},
]


def coeffs(row):
    return {str(i): str(c) for i, c in row.items()}


def row(j, r):
    return (M9 if j == 9 else M17)(Z, F(r), Z)


def local(j, r, additions):
    m, k = (M9, R9) if j == 9 else (M17, R17)
    p = at(row(j, r))
    normal = [at(m(Z, t, Z), F(r), derivative=True), at(k(Z, F(r), Z))]
    normal.extend(at(w) for w in additions)
    assert not bracket(p, p)
    assert all(not bracket(p, a) for a in normal)
    g = orbit(p)
    d = [bracket(p, a) for a in E]
    ns = len(normal)
    assert ns in (3, 4)
    if ns == 3:
        assert not bracket(normal[2], normal[2])
    pairs = [
        (a, b) for a, b in combinations_with_replacement(range(ns), 2)
        if (a, b) not in [(0, 0), (0, 1)] and not (ns == 3 and a == b == 2)
    ]
    assert len(pairs) == (3 if ns == 3 else 8)
    obstruction = [bracket(normal[a], normal[b]) for a, b in pairs]
    return dict(
        row=j, r=r, extra=list(map(coeffs, additions)), pairs=pairs,
        G=rank(g, 13), tangent=rank(g+list(map(col, normal)), 13+ns),
        Jacobi=rank(d, 113-ns), augmented=rank(d+obstruction, 113-ns+len(pairs)),
    )


def evaluation(name, q):
    chart = flint.fmpq_mpoly_ctx.get(tuple("abcde")).gens()
    m = {(i, j): sum(v*S.prod(x**n for x, n in zip(chart, mon))
                     for mon, v in poly.items())
         for (i, j), poly in zip(P.pairs, q) if j < 5}
    p = []
    for k in range(5):
        a, b, c, d = [i for i in range(5) if i != k]
        p.append((-1)**k * (m[a, b]*m[c, d]-m[a, c]*m[b, d]+m[a, d]*m[b, c]))
    assert any(p)
    assert (not p[3] and not p[4]) == (name == "Z6")
    psi = p[0]*p[4]**2-p[1]*p[3]*p[4]+p[2]*p[3]**2
    if name == "J10":
        a, b, c, d, e0 = chart
        delta = a*c-b*b
        assert p[3] == -2*c*c*delta**2 and p[4] == 2*b*c*delta**2
        assert not (m[0, 1]*p[3]**2+m[0, 2]*p[3]*p[4]+m[1, 2]*p[4]**2)
        assert psi == -8*b*c**3*delta**6
    if name == "J2":
        assert not psi
    return [str(p[i]) for i in [3, 4]]


def torus(name, j, rep):
    a, b, rho = S.symbols("a b rho")
    d = S.diag(a, b, rho, 1/a, 1/b)
    image = A.pullback(5, d, rep)
    assert set(image) == set(rep)
    lam = b**2 if j == 9 else a*b
    sub = {rho: b**(-3) if j == 9 else b**2/a}
    char = {"Z6": a*b**5, "J10": a*b**3, "J11": a**2/b**4,
            "J12": a**2/b**6, "J2": 1/(a**3*b)}[name]
    other = 1/(b*rho) if j == 9 else b**3/rho
    assert set(S.cancel(image[i]/rep[i]) for i in rep if i not in EXTRA[name]) == {lam, other}
    for i, c in rep.items():
        assert S.cancel(image[i].subs(sub)-lam*c*(char if i in EXTRA[name] else 1)) == 0
    return str(char)


def stabilizer(rep, x, diag):
    a, b, c = map(F, diag)
    y = S.diag(a, b, c, -a, -b)
    z = S.SparseMatrix(126, 1, {(i, 0): v for i, v in rep.items()})
    assert y*x-x*y == x and x**5 == S.zeros(5)
    for gen, scale in [(x, 0), (y, 1)]:
        assert gen.T*J+J*gen == S.zeros(5)
        assert A.lie_action(5, gen)*z == -scale*z
    # All off-diagonal directions preserving the radical and centralizing Y.
    repeats = [[i, j] for i in range(5) for j in range(5)
               if i != j and j != 2 and y[i, i] == y[j, j]]
    return dict(
        X=[[i, j, str(c)] for (i, j), c in sorted(x.todok().items())],
        Y=diag, off_diagonal=repeats,
        power_ranks=[int((x**k).rank()) for k in range(1, 4)],
    )


def check_orbit(name, j, r, ev, exponent, x, diag):
    m = row(j, r)
    w = EXTRA[name]
    assert not (set(m) & set(w))
    char = S.Matrix([1, 0, 0] if j == 9 else [-1, 1, 3])
    assert all(char.dot(W[i]) == 0 for i in m)
    assert all(char.dot(W[i]) == exponent for i in w)
    rep = m | w
    assert all(rep.values())
    q = at(rep)
    assert not bracket(q, q)
    g = orbit(q)
    stab = stabilizer(rep, x, diag)
    assert stab["off_diagonal"] == {"J10": [[2, 0]], "J12": [[2, 4]]}.get(name, [])
    if j == 9:
        assert stab["power_ranks"] == [2, 1, 0]
    else:
        assert stab["power_ranks"] == ([3, 2, 1] if name == "J2" else [2, 0, 0])
    return dict(
        local=local(j, r, [w]), G=rank(g, 14), H=rank(g+[col(q)], 14),
        Jacobi=rank([bracket(q, a) for a in E], 112),
        evaluation=rank(evaluate(g), ev), vertical_pfaffians=evaluation(name, q),
        transverse_character=torus(name, j, rep),
        exponent=exponent, weights=[list(z) for z in sorted({W[i] for i in rep})],
        stabilizer=stab,
    )


def comparisons():
    # J2 from the rank-two curve M8 is the same orbit as the last transverse axis.
    r = F(-3, 7)
    p2 = specialize(FORMS[8, 0], r, Z) | {2: Z}
    q2 = row(17, 1) | EXTRA["J2"]
    g = S.Matrix([[0, 1, 0, 0, 0], [0, 0, 0, 1, 0], [0, 0, 1, 0, 0],
                  [0, 0, 0, 0, 1], [-1, 0, 0, 0, 0]])
    a = S.sqrt(-2)
    b = 7*a/6
    d = S.diag(a, b, b**3, 1/a, 1/b)
    assert (g*d).T*J*(g*d) == J
    assert A.pullback(5, g*d, p2) == q2
    # J7 and J12 have the same infinitesimal stabilizer but different supports.
    p7 = specialize(FORMS[17, 6], r, Z) | {30: Z, 17: -Z, 25: -F(1, 2), 32: -F(7, 16)}
    q12 = row(17, "-13/9") | EXTRA["J12"]
    diag = ("-3/4", "-1/4", "1/4")
    assert stabilizer(p7, X17, diag) == stabilizer(q12, X17, diag)
    assert e(2, 4)*X17-X17*e(2, 4) == e(2, 0)
    assert set(p7) ^ set(q12) == {17, 25, 30} and all(p7.values())
    q10 = row(9, "2/5") | EXTRA["J10"]
    z = S.Symbol("z")
    sheared = A.pullback(5, S.eye(5)+z*e(2, 0), q10)
    assert 32 not in q10 and sheared[32] == -2*z/5
    return dict(
        J2=coeffs(p2), J7=coeffs(p7), support_difference=[17, 25, 30],
        J10_shear_32=str(sheared[32]),
    )


def compute():
    result = {case[0]: check_orbit(*case) for case in CASES}
    result["embedded"] = local(17, "-1/3", NIL)
    result["comparisons"] = comparisons()
    return result


def main():
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(compute(), sort_keys=True, indent=2)+"\n"
    if args.write:
        DEST.write_text(data)
    else:
        assert DEST.read_text() == data
    print("Double-family jumps: five two-branch rings, one embedded locus, three new components")


if __name__ == "__main__":
    main()
