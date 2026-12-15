#!/usr/bin/env python3
"""Two transverse rings and four open H-orbits over the points B(±16)."""

from argparse import ArgumentParser
from itertools import combinations
import json

from flint import fmpq_mpoly_ctx
import sympy as S

from verify_fivefold_b_local import B, R, quadratics, span
from verify_fivefold_b_orbits import A, ROOTS, column
from verify_fivefold_nonvertical_e5 import (
    E,
    F,
    Q,
    V,
    at,
    bracket,
    col,
    evaluate,
    orbit,
    pfaffian,
    ranks,
    t,
)
from verify_fivefold_torus_exhaustion import W

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_b_sixteen.json")
RING = fmpq_mpoly_ctx.get(("b", "d"))
b, d = RING.gens()
z = S.symbols("z")
NEGATIVE = [
    {116: 1, 85: 1, 39: F(-7, 2), 46: F(-21, 2)},
    {118: 1, 39: F(7, 2), 46: F(7, 2)},
    {124: 1, 113: 7},
]
POSITIVE = [
    {89: 1, 17: F(-7, 15)},
    {100: 1, 69: -1, 17: F(7, 10), 30: F(-7, 30), 28: F(-7, 15), 61: F(7, 30)},
    {110: 1, 64: F(7, 15), 26: F(-49, 225), 97: F(7, 15)},
]
# (t0, c/b, second order coefficient at b^2, coefficient at bd)
BRANCHES = {
    7: (-16, F(-1, 2), {115: F(-3, 8)}, {}),
    8: (-16, F(3), {115: F(-5, 4)}, {}),
    9: (16, F(0), {}, {}),
    10: (16, F(1), {31: F(-7, 120), 70: F(-3, 20), 5: F(-7, 200)}, {67: F(-7, 150)}),
}


def weight(i, a):
    """Characters after normalizing B and ordering the two torus factors."""
    l, m, n = W[i]
    w = (l + n + 1, m + 2 * n + 1)
    return w if a < 0 else w[::-1]


def add_term(row, v, scalar, a, w):
    for i, c in v.items():
        assert weight(i, a) == w
        row[i] = row.get(i, 0) + scalar * c


def family(i):
    a, slope, k, l = BRANCHES[i]
    v, w, h = NEGATIVE if a < 0 else POSITIVE
    base = {j: F(str(S.sympify(c).subs(t, a))) for j, c in B.items()}
    row = {}
    add_term(row, base, RING.constant(1), a, (0, 0))
    add_term(row, v, b, a, (-1, 1))
    add_term(row, w, b * slope, a, (-1, 1))
    add_term(row, h, d, a, (-2, 0))
    add_term(row, k, b**2, a, (-2, 2))
    add_term(row, l, b * d, a, (-3, 1))
    return row


def value(row, x=1, y=1):
    return {i: c for i, f in row.items() if (c := f(x, y))}


def encoded(row):
    return {str(i): str(v) for i, v in sorted(row.items())}


def tangent(a):
    assert all(weight(i, a) == (1, 1) for i in R)
    proof = quadratics(a)
    assert proof["extra"] == [encoded(v) for v in (NEGATIVE if a < 0 else POSITIVE)]
    assert proof["frame"]["rank"] == 17
    return proof


def theta(i, x):
    r = ROOTS
    if i < 9:
        return r[0], r[4] - r[1] / 7
    return 15 * r[2] / 7 + r[3], 15 * r[1] / 7 + r[4] - (
        3 * x * r[2] / 14 if i == 10 else S.zeros(5)
    )


def vector(row):
    return column({i: S.Rational(str(c)) for i, c in row.items()})


def stabilizers(i, row, x, actions):
    """Lie generators, upper block test, and the degree -2 comparison."""
    p0 = value(row, x, 0)
    p1 = value(row, x, 1)
    top, other = map(vector, (p0, p1))
    X, Y = theta(i, x)
    assert X * Y == Y * X
    for N in (X, Y):
        action = A.lie_action(5, N)
        assert action * top == action * other == S.zeros(126, 1)
    root = ROOTS[11 if i < 9 else 8]
    moved = A.pullback(
        5, S.eye(5) + z * root, {k: S.Rational(str(v)) for k, v in p0.items()}
    )
    if i < 9:
        assert moved[121] == 14 * z
    else:
        assert moved[25] == -35 * z / 3
    M = S.Matrix.hstack(*[L * top for L in actions], other - top)
    assert M[:, :5].rank() == 3 and M.rank() == 4
    piv = M.rref()[1]
    rows = M[:, piv].T.rref()[1]
    det = M[rows, piv].det()
    assert det
    return dict(
        lie=[[[str(q) for q in line] for line in C.tolist()] for C in (X, Y)],
        upper=str(moved[121 if i < 9 else 25]),
        grade_minus_two=dict(columns=piv, rows=rows, det=str(det)),
    )


def sample(row, x, y):
    coeff = value(row, x, y)
    p = V.combine(coeff, E)
    G = orbit(p)
    H = G + [col(p)]
    check = dict(
        G=ranks(G),
        H=ranks(H),
        Jacobi=ranks([bracket(p, e) for e in E]),
        evaluation=ranks(evaluate(G)),
    )
    expected = {
        (1, 1): [13, 14, 112, 10],
        (1, 0): [13, 13, 112, 9],
        (0, 1): [13, 13, 110, 7],
    }
    assert [item["rank"] for item in check.values()] == expected[x, y]
    assert all(not pfaffian(p, *a) for a in combinations(range(5), 4)) == (x == 0)
    assert all(not pfaffian(p, 0, 1, 2, j) for j in (3, 4)) == (x == 0)
    return dict(euler=encoded(coeff), **check)


def compute():
    report = {}
    actions = [A.lie_action(5, X) for X in ROOTS[:5]]
    for i, (a, _, k, l) in BRANCHES.items():
        row = family(i)
        p = V.combine(row, E)
        assert not bracket(p, p)
        q = at(B, a)
        D = span([bracket(q, f) for f in E])
        assert len(D) == 109 and set(k) | set(l) <= set(D.selected)
        data = dict(
            family=encoded(row),
            open=sample(row, 1, 1),
            b_axis=sample(row, 1, 0),
            groups=stabilizers(i, row, 1, actions),
        )
        if i in (7, 9):
            data.update(
                d_axis=sample(row, 0, 1),
                axis_groups=stabilizers(i, row, 0, actions),
                tangent=tangent(a),
            )
        report[str(i)] = data
    return report


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print("PASS: B(±16), four open H-orbits and the two transverse models.")
