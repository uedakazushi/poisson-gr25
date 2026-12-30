#!/usr/bin/env python3
"""Exclusions in the classification of 2-dimensional Lie actions on Y5."""

from itertools import combinations
import sympy as S
from verify_fivefold_fixed_001_secant import chart, idx, field, wedge, bivector, Euler, E
from verify_fivefold_plane_pivots import bracket2, raw
from verify_fivefold_quintic_local import F, L, span


def unit(i, j):
    M = S.zeros(5)
    M[i, j] = 1
    return M


def diag(a, b, c):
    return S.diag(a, b, c, -a, -b)


P4 = unit(0, 1)-unit(4, 3)+unit(1, 4)
P22 = unit(0, 4)+unit(1, 3)
P211 = unit(0, 3)
X, Y = unit(2, 0), unit(2, 1)
N = dict(A=P4+X, B=P211+unit(1, 4)+X, C=P211+Y, D=P4,
         E=P22, F=P22+Y, G=P211+X)
H = dict(A=lambda t: diag(3, 1, 5), B=lambda t: diag(1, 1, 3),
         C=lambda t: diag(1, t, t+2), D=lambda t: diag(3, 1, t),
         E=lambda t: diag(t, 2-t, 11), F=lambda t: diag(t, 2-t, 4-t),
         G=lambda t: diag(1, t, 3))


def vector(M):
    A, B, C, D, R = chart
    block = [0, 1, 3, 4]
    v = field(M.extract(block, block))
    v[3] -= A*M[2, 0]+B*M[2, 1]+D*M[2, 2]+M[2, 3]
    v[4] -= B*M[2, 0]+C*M[2, 1]+R*M[2, 2]+M[2, 4]
    return v


def q_euler(i, t=39):
    M = H[i](t)
    assert M*N[i]-N[i]*M == 2*N[i]
    W = wedge(vector(M), vector(N[i]))
    v = S.Matrix([W[p] for p in idx]).expand()
    source = span([Euler.sparse_column(e) for e in E])
    rem, sol = source.solve(Euler.sparse_column(bivector(v)))
    assert not rem
    return sol


def plus(terms):
    result = {}
    for c, col in terms:
        L.accumulate(result, col, F(c))
    return result


def unit_col(j):
    return {j: F(1)}


def rank4(q):
    values = [0]*10
    for j, c in q.items():
        parts = [f for f, (_, b) in zip(E[j], Euler.pairs) if b < 5]
        for i, part in enumerate(parts):
            for powers, v in part.items():
                values[i] += c*v*S.prod(a**b for a, b in zip((1, 3, 5, 7, 11), powers))
    M = S.zeros(5)
    for pos, v in zip(idx, values):
        M[pos] = S.Rational(str(v))
    assert (M-M.T).rank() == 4


def test_curve(curve, sample=True):
    for d in range(2*len(curve)-1):
        assert not plus((1, bracket2(v, curve[d-i])) for i, v in enumerate(curve)
                        if 0 <= d-i < len(curve))
    if sample:
        rank4(plus((1, c) for c in curve))


def principal():
    q = q_euler("A")
    directions = [bracket2(q, unit_col(j)) for j in range(126)]
    J = span(directions)
    v = {j: F(n, 2) for j, n in zip(
        (114, 90, 19, 37, 52, 11, 82, 5, 31, 70, 45),
        (2, 2, -3, 3, -3, 3, 2, -3, -1, 2, 2))}
    assert (len(J), len(span(raw(q)+[v]))) == (111, 15)
    curve = [q, v]
    for d in range(2, 8):
        target = plus((F(-1, 2), bracket2(curve[i], curve[d-i])) for i in range(1, d))
        rem, sol = J.solve(target)
        assert not rem
        curve.append(sol)
    test_curve(curve)
    print("A: degree 7")


def other():
    test_curve([q_euler("B"), {81: F(1), 65: F(1)}])
    print("B: degree 1")
    # All coefficients of the three terms are polynomials of degree <=4 in t.
    for t in range(4, 13):
        d = t*t-1
        v = {82: (-4*t+6)*(t+1), 52: -2*t*(t+1), 62: (t-3)*(t+1),
             19: (3-t)*(t+1), 22: 2*(t+1), 77: 2*(t-3)*(t-1), 45: -d, 93: d}
        c = F(3*t-5, 2)*(t+1)
        w = {16: 3*c*(t+1), 24: c*(t+1), 57: -c*(t-3)}
        test_curve([q_euler("C", t), {i: F(a) for i, a in v.items()}, w], t == 5)
    print("C: degree 2")
    M = S.Matrix.hstack(*map(vector, (H["E"](5), N["E"], diag(1, -1, 0), diag(0, 0, 1))))
    assert M.xreplace(dict(zip(chart, (1, 3, 5, 7, 11)))).rank() == 4
    print("E: two commuting directions")
    assert [len(span(raw(q_euler(i)))) for i in "ABCDFG"] == [14, 14, 13, 13, 13, 13]


if __name__ == "__main__":
    principal()
    other()
