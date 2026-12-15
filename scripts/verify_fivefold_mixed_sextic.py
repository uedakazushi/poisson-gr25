#!/usr/bin/env python3
"""Geometric generic evaluation fibre of D(17,5) over the sextic."""

from argparse import ArgumentParser
import json
import sympy as S

from verify_fivefold_b_constants import CAP, DEST as BASE, E, P, V, chart

DEST = BASE.with_name("fivefold_mixed_sextic.json")
a, b, c, d, e = chart
z, u, v, s, p = S.symbols("z u v s p")


def matrix():
    row = {10: -2*v/3, 13: u+4*v/3, 15: u+4*v/3, 23: u, 36: z, 41: u, 56: v}
    M = S.zeros(5)
    for (i, j), poly in zip(P.pairs, V.combine(row, E)):
        if j < 5:
            M[i, j] = S.factor(sum(
                S.sympify(coef) * S.prod(x**n for x, n in zip(chart, mon[:5]))
                for mon, coef in poly.items()
            ))
            M[j, i] = -M[i, j]
    return M


def verify():
    r = a*c - b**2
    at = {u: p*(5+3*s**2/(a*c))/8, v: 3*p*(1-s**2/(a*c))/8}
    assert S.cancel((u+v).subs(at) - p) == 0
    assert S.cancel((a*c*(u-5*v/3)).subs(at) - p*s**2) == 0
    g = S.Matrix([[-(a*c+s*b), a*(b+s)], [-(a*c-s*b), a*(b-s)]])
    assert S.expand(g.det() - 2*a*s*r) == 0
    X, Y = g[0, :]
    assert S.cancel(-a*(b*X+c*Y)/(a*X+b*Y) - s) == 0
    L = CAP.linear(g, 1)
    M = matrix().subs(at).applyfunc(S.factor)
    R = (L*M*L.T).applyfunc(S.factor)
    B = -8*a**2*p*s**3*r**3
    F = -s**3*z*r**3
    assert not R[0, 1] and not R[1, 2] and R[0, 2] == B
    T = CAP.shear(R[2, 3]/B, -R[0, 4]/B)
    N = (T*R*T.T).applyfunc(S.factor)
    D, I, J = N[0, 3], N[2, 4], N[3, 4]
    assert N == CAP.matrix([0, B, 0, D, 0, F, -F, 0, I, J])
    assert S.cancel((D+F)*(I-F) + F**2 - B*J) == 0
    assert all(S.Poly(x, d, e).total_degree() == 1 for x in [D, I])
    det = 4*a**2*p**2*s**3*(s**2-3*a*c)*r**5/c
    assert S.cancel(S.Matrix([D, I]).jacobian([d, e]).det() - det) == 0
    return {k: str(x) for k, x in zip(["B", "D", "F", "I", "J", "det"],
                                       [B, D, F, I, J, det])}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    doc = verify()
    if args.write:
        DEST.write_text(json.dumps(doc, indent=2) + "\n")
    else:
        assert json.loads(DEST.read_text()) == doc
    print("PASS: generic evaluation fibre of D(17,5).")
