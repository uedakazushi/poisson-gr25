#!/usr/bin/env python3
"""The E5 plane, its rank-two boundary curve and the five obstructions.

All calculations in the 126 intrinsic directions are exact. The paper
uses the identities and minors to identify the full completed ring.
"""
from argparse import ArgumentParser
from itertools import combinations
import json
import sympy as S

import verify_intrinsic_orbit_action as A
from verify_fivefold_omega8_samples import E, F, P, Q, V, lie, pfaffian, raw
from verify_fivefold_omega8_open import ranks

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_nonvertical_e5.json")
ZERO = {14: 1, 27: -1, 42: 13, 47: 2, 55: 6, 86: -5, 88: -7, 91: -7, 99: 7, 104: 9, 119: 5}
col = P.sparse_column
u, v, t = S.symbols("u v t")


def plane(U, V1):
    return ZERO | {32: U, 109: V1}


def curve():
    f = 1 + 5*t/(2*(14 + t))
    point = {14: f, 27: -f, 42: 14-f, 47: 2*f, 55: 6+t/4, 86: -5, 88: -7-t/2,
             91: -7, 99: 7+t/2, 104: 9+t, 119: 5}
    j = S.Rational(8, 5) + t/(2*(14 + t))
    kernel = {93: 1, 62: -1, 21: j, 77: -(52+3*t)/10, 19: 1,
              52: (-8+3*t)/20, 45: -(52+3*t)/20, 90: -(448+74*t+3*t**2)/140,
              11: -j, 82: -(32+3*t)/10}
    return point, kernel


def at(row, value=0, derivative=False):
    def coeff(c):
        y = S.sympify(c)
        if derivative:
            y = y.diff(t)
        return F(str(y.subs(t, value)))
    return V.combine({i: b for i, c in row.items() if (b := coeff(c))}, E)


def bracket(x, y):
    return col(P.linearized(x, y))


def orbit(x):
    return [col(P.lie_derivative(l, x)) for l in lie]


def evaluate(columns):
    point = (1, 2, 3, 4, 5)
    result = []
    for row in columns:
        y = {}
        for (i, m), c in row.items():
            for a, n in zip(point, m):
                c *= a**n
            pos = i, ()
            y[pos] = y.get(pos, 0) + c
        result.append({i: c for i, c in y.items() if c})
    return result


def rank(columns, expected):
    report = ranks(columns)
    assert report["rank"] == expected
    return report


def symtensor(row):
    return V.combine({i: S.cancel(c) for i, c in row.items()}, E)


def linear_action():
    q = plane(u, v)
    z = S.SparseMatrix(126, 1, {(i, 0): c for i, c in q.items()})
    X = S.zeros(5)
    X[0, 4] = X[1, 3] = X[2, 1] = 1
    Y = S.diag(1, 0, 1, -1, 0)
    assert Y*X-X*Y == X and X**3 == S.zeros(5) and X**2 != S.zeros(5)
    assert A.lie_action(5, X)*z == S.zeros(126, 1)
    assert A.lie_action(5, Y)*z == -z
    W = S.Matrix.hstack(*(M*z for M in A.lie_actions(5)))
    cols = [j for j in range(15) if j != 4]
    common = [14, 17, 19, 20, 26, 29, 34, 36, 39, 48, 51, 55]
    rows = [sorted(common+[32, 103]), sorted(common+[109, 113])]
    minors = [S.factor(W[r, cols].det()) for r in rows]
    assert minors == [-22302720*u**2, -446054400*v]
    a, b, d = S.symbols("a b d")
    D = S.diag(a, b, a*b**2, 1/a, 1/b)
    N = S.eye(5)
    N[2, 0] = N[1, 4] = d
    assert D*X == a*b*X*D and N*X == X*N
    pull = A.pullback(5, D*N, q)
    target = plane(u/b**4, v/b**4) | {26: -4*d, 64: 4*d, 97: 4*d, 110: 4*d}
    assert set(pull) == set(target)
    assert all(S.cancel(a*b*c-target[i]) == 0 for i, c in pull.items())
    return dict(rows=rows, cols=cols, minors=list(map(str, minors)))


def identify():
    g = S.Matrix([
        ["-5/18", "-25/36", 0, "5/72", "-25/72"],
        ["1/3", "-5/6", 0, "-7/24", "-1/3"],
        ["-613/360", "-883/3888", "-2521/486", "134801/622080", "205/576"],
        ["-6/5", "-3/5", 0, "-6/5", "-57/50"],
        [1, "-1/2", 0, "7/8", "-7/10"],
    ])
    w = S.zeros(5)
    w[0, 3] = w[1, 4] = 1
    w = w-w.T
    assert g.T*w*g == w and g.det() == -S.Rational(2521, 486)
    z = {i: S.Rational(str(c)) for i, c in raw("E5").items()}
    pull = A.pullback(5, g, z)
    scale = S.Rational(324, 625)
    point = -S.Rational(200, 27)/g.det()**2
    assert pull == {i: scale*c for i, c in plane(point, 0).items() if c}
    return dict(frame=[[str(x) for x in row] for row in g.tolist()],
                scale=str(scale), parameter=str(point))


def compute():
    B, R = curve()
    assert not any(S.cancel(c) for c in bracket(symtensor(plane(u, v)), symtensor(plane(u, v))).values())
    b, r = symtensor(B), symtensor(R)
    assert not any(S.cancel(c) for c in bracket(b, b).values())
    assert not any(S.cancel(c) for c in bracket(b, r).values())
    for I in combinations(range(5), 4):
        assert not any(S.cancel(c) for c in pfaffian(b, *I).values())
    x = at(B)
    assert x == at(ZERO)
    y = at(B, derivative=True)
    s = at(R)
    J = [bracket(x, e) for e in E]
    assert not bracket(x, y) and not bracket(x, s)
    obs = [bracket(e, n) for e in [E[32], E[109]] for n in [s, y]] + [bracket(s, s)]
    O = orbit(x)
    M = O + [col(x)]
    base = dict(G=rank(O, 13), H=rank(M, 13),
                tangent=rank(M+[col(e) for e in (E[32], E[109], s, y)], 17),
                J=rank(J, 109), obstructed=rank(J+obs, 114), evaluation=rank(evaluate(O), 7))
    q = at(plane(1, 1))
    G = orbit(q)
    general = dict(G=rank(G, 14), H=rank(G+[col(q)], 14),
                   family=rank(G+[col(E[109])], 15),
                   J=rank([bracket(q, e) for e in E], 111),
                   evaluation=rank(evaluate(G), 10))
    return dict(base=base, general=general, action=linear_action(), E5=identify())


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
    print("PASS: E5 plane, rank-two curve, full obstructions and stabilizer data")
