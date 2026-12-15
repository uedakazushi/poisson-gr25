#!/usr/bin/env python3
"""Y5. The B ruling, its torus closure, and the completed E5 plane.

Use the full Lie action and homogeneous polynomials in p,q. Distinct
root blocks have disjoint Euler supports. The paper recovers the full
groups by conjugacy of maximal tori. The smoothness test uses a
polynomial intrinsic Jacobi minor.
"""
from argparse import ArgumentParser
from itertools import combinations
import json
import sympy as S

from verify_fivefold_nonvertical_e5 import (
    A, CERTIFICATE as E5_CERT, E, at, bracket, curve, pfaffian,
    plane, rank, symtensor, t, u, v,
)

CERTIFICATE = E5_CERT.with_name("fivefold_b_orbits.json")
p, q = S.symbols("p q")
a, b, r = S.symbols("a b r", nonzero=True)
D = S.diag(a, b, r, 1/a, 1/b)


def unit(i, j):
    return S.eye(5)[:, i] * S.eye(5)[j, :]


ROOTS = [
    unit(0, 3), unit(0, 4) + unit(1, 3), unit(1, 4), unit(2, 0),
    unit(2, 1), unit(2, 3), unit(2, 4), unit(3, 0), unit(1, 0) - unit(3, 4),
    unit(3, 1) + unit(4, 0), unit(4, 1), unit(0, 1) - unit(4, 3),
]
LEFT = {14: p+4*q, 27: -p-4*q, 42: 3*p+52*q, 47: 2*p+8*q, 91: -2*p-28*q}
RIGHT = {55: p+24*q, 88: -2*p-28*q, 99: 2*p+28*q, 104: 4*p+36*q, 86: -20*q, 119: 20*q}
END1, END2 = {32: S.Integer(1)}, {109: S.Integer(1)}
MIXED = LEFT | RIGHT
WEIGHTS = [(LEFT, b/r), (RIGHT, 1/(a*b)), (END1, a/(b*r**2)), (END2, 1/(b**3*r))]


def column(row):
    return S.SparseMatrix(126, 1, {(i, 0): c for i, c in row.items()})


def normalized_gcd(values):
    nonzero = [f for f in values if f != 0]
    if not nonzero:
        return 0
    return S.Poly(S.gcd_list(nonzero), p, q, domain=S.QQ).monic().as_expr()


def root_test(row, label, actions):
    # Under the subtorus r = a*b^2, two pairs of root characters coalesce.
    cols = [m*column(row) for m in actions]
    groups = [[i] for i in range(12)]
    if label == "mixed":
        groups = [[1, 4], [2, 3]] + [[i] for i in (0, 5, 6, 7, 8, 9, 10, 11)]
    used = set(row)
    for group in groups:
        support = set().union(*[{j for j, k in cols[i].todok()} for i in group])
        assert not (used & support)
        used |= support
    factors = {}
    for i, z in enumerate(cols):
        f = normalized_gcd(z.todok().values())
        if f != 1:
            factors[i] = f
    L, R, I, J, K = p+16*q, p-16*q, p+S.Rational(32, 3)*q, p+4*q, p+24*q
    expected = {
        "left": {0: L, 3: R, 4: 0, 5: I, 6: J, 7: L, 9: I, 10: R, 11: K},
        "right": {0: L, 1: 0, 2: R, 5: I, 6: J},
        "mixed": {0: L, 5: I, 6: J},
        "E32": dict.fromkeys(range(1, 10), 0),
        "E109": dict.fromkeys(range(9), 0),
        "E32+E109": dict.fromkeys(range(1, 9), 0),
    }
    assert factors == expected[label], (label, factors)
    if label == "mixed":
        assert not (cols[1]+cols[4]).applyfunc(S.expand).todok()
        z = cols[2].row_join(cols[3])
        indices = sorted({j for j, k in z.todok()})
        minors = [S.expand(z[[i, j], :].det()) for i, j in combinations(indices, 2)]
        assert normalized_gcd(minors) == R
        assert not (cols[2]+cols[3]).subs(p, 16*q).applyfunc(S.expand).todok()
    return {str(i): str(c) for i, c in factors.items()}


def reflections():
    swap = S.eye(5)[:, [1, 0, 2, 4, 3]]
    flip = S.eye(5)
    flip[0, 0] = flip[3, 3] = 0
    flip[0, 3], flip[3, 0] = 1, -1
    report = {}
    for label, row, matrix, value in (
        ("left", LEFT, flip, -16), ("right", RIGHT, swap, -24)
    ):
        pull = A.pullback(5, matrix, row)
        assert set(pull) == set(row)
        lines = S.Matrix([[c.coeff(x) for x in (p, q)] for c in row.values()])
        assert lines.rank() == 2
        image = S.Matrix([pull[i] for i in row])
        equations = [S.factor((f.T*image)[0]) for f in lines.T.nullspace()]
        assert normalized_gcd(equations) == p-value*q
        assert all(S.expand((pull[i]-row[i]).subs(p, value*q)) == 0 for i in row)
        report[label] = list(map(str, equations))
    assert A.pullback(5, flip*swap*flip, END1) == END1
    assert A.pullback(5, flip, END2) == END2
    return report


def ruling():
    B, _ = curve()
    expression = (14*q*column(LEFT)+(p+14*q)*column(RIGHT)).subs({p: t, q: 1})
    assert not (expression - 4*(t+14)*column(B)).applyfunc(S.cancel).todok()
    for row, weight in WEIGHTS:
        pull = A.pullback(5, D, row)
        assert set(pull) == set(row)
        assert all(S.cancel(c*weight-pull[i]) == 0 for i, c in row.items())
    actions = [A.lie_action(5, x) for x in ROOTS]
    result = {
        tag: root_test(row, tag, actions)
        for tag, row in [
            ("left", LEFT), ("right", RIGHT), ("mixed", MIXED),
            ("E32", END1), ("E109", END2), ("E32+E109", END1 | END2),
        ]
    }
    return dict(roots=result, reflections=reflections())

def jacobi_minor():
    # At v = 0 choose a minor on Q(1,v) and check it over Q[v].
    x = at(plane(1, 0))
    base = [bracket(x, e) for e in E]
    term = [bracket(E[109], e) for e in E]
    sample = rank(base, 111)
    rows = []
    for line in sample["rows"]:
        i, *m = map(int, line.split())
        rows.append((i, tuple(m)))
    block = {}
    for j, k in enumerate(sample["cols"]):
        for i, pos in enumerate(rows):
            if pos in base[k] or pos in term[k]:
                block[i, j] = S.Rational(str(base[k].get(pos, 0))) + v*S.Rational(
                    str(term[k].get(pos, 0))
                )
    poly = S.SparseMatrix(111, 111, block).det()
    assert S.expand(poly - S.Rational(sample["det"])*(1-v/2)) == 0
    samples = {}
    for U, V in ((1, 2), (0, 1)):
        q0 = at(plane(U, V))
        samples[f"{U},{V}"] = rank([bracket(q0, e) for e in E], 111)
    return dict(base=sample, polynomial=str(S.factor(poly)), exceptions=samples)


def full_tangent():
    z = column(plane(u, v))
    W = S.Matrix.hstack(*(M*z for M in A.lie_actions(5)))
    cols = [j for j in range(15) if j != 4] + [15]
    common = [14, 17, 19, 20, 26, 29, 32, 34, 36, 39, 48, 51, 55, 109]
    rows = [sorted(common+[103]), sorted(common+[113])]
    minors = [S.factor(W.row_join(z.diff(x))[indices, cols].det())
              for indices, x in zip(rows, (v, u))]
    assert minors == [-22302720*u**2, -446054400*v]
    biv = symtensor(plane(u, v))
    assert pfaffian(biv, 0, 1, 2, 4)[(1, 0, 0, 0, 0, 0)] == -20*v
    assert pfaffian(biv, 0, 1, 3, 4)[(2, 0, 0, 0, 0, 0)] == 20*u
    return dict(rows=rows, cols=cols, minors=list(map(str, minors)))


def compute():
    return dict(ruling=ruling(), jacobi=jacobi_minor(), tangent=full_tangent())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2)+"\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: B quadric, stabilizers, smooth E5 plane away from zero and line at infinity")
