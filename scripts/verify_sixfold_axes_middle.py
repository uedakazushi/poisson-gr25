#!/usr/bin/env python3
"""Two-sided obstructions for axes 3 and 4 on Gr(2,5)."""
from argparse import ArgumentParser
from itertools import product, combinations_with_replacement as pairs
from math import lcm
from pathlib import Path
import json

from flint import fmpz_mat
import sympy as S

from polyvectors import badd, linearized, sparse_column
from verify_sixfold_torus_multiroot import act, base, lin, null, rank, terms, w

HERE = Path(__file__).resolve().parent
DEST = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "sixfold_axes_middle.json"

P3 = [w(i, 0, 1, 0) for i in range(2, 5)]
Q3 = [w(0, i, 0, 1) for i in range(2, 5)]
P4 = [w(i, j, 4, k) for i, j, k in product((0, 1), (2, 3), (2, 3))]
Q4 = [w(j, i, k, 4) for i, j, k in product((0, 1), (2, 3), (2, 3))]
A, D = (1, 0, 0, 0), (0, 0, 0, 1)
H, J = (0, 1, 1, 0), (0, 1, -1, 0)
B, E, Z = (1, 1, -1, 0), (0, 0, 1, 0), (0, 0, 0, 0)
t = S.Symbol("t")
EXC = [S.Integer(i) for i in (-2, -1, 0, 1, 2)] + [S.Rational(-1, 2)]
FIXED = [A + Z, J + Z, B + Z, A + J, H + J, B + H, A + D, A + E]
MOVING = [(0, 1, t, 0) + Z, A + (0, 1, t, 0), B + (0, t, -t, 1)]


def kernel(basis, p):
    return null(basis, [sparse_column(linearized(y, p)) for y in basis])


def brackets(basis):
    return [linearized(u, v) for u, v in pairs(basis, 2)]


def check_space(P, V, Q, dim):
    assert rank(P + V + Q) == dim == len(P + V + Q)
    assert not any(map(sparse_column, brackets(P) + brackets(Q)))


def axis_three():
    check_space(P3, base(True), Q3, 60)
    out = []
    for q in Q3[:2]:
        k = kernel(kernel(base(True), P3[0]), q)
        y = brackets(k)
        r, s = rank(y), rank(y + [linearized(P3[0], q)])
        assert s == r + 1
        out.append([len(k), r, s])
    return out


def integer(v):
    d = lcm(*(int(S.Rational(x).q) for x in v))
    return tuple(int(d * x) for x in v)


def nonnegative(basis, grade, strict=False):
    # A product of diagonal operators annihilates precisely the allowed weights.
    for p in basis:
        for j in range(int(strict), 2 * (max(grade) - min(grade)) + 1):
            p = badd(lin([act(i, i, p) for i in range(5)], grade), p, -j)
        assert not sparse_column(p)


def fixed_case(v):
    p = lin(P4, v)
    k = kernel(base(False), p)
    y = brackets(k)
    tests = [linearized(p, q) for q in Q4]
    mat, pivots = S.Matrix(terms(y + tests)).rref()
    r = sum(i < len(y) for i in pivots)
    L = [integer(x) for x in mat[r:len(pivots), len(y):].nullspace()]
    assert r + 8 == len(pivots) + len(L)
    row = dict(positive=v, kernel=len(k), bracket_rank=r, negative=L)
    if not L:
        return row
    if v == J + Z:
        assert S.Matrix(L + [Z + x for x in (A, H, D)]).rank() == len(L) == 3
        row["subcases"] = []
        for x in [A, H]:
            q = lin(Q4, Z + x)
            kk = kernel(k, q)
            g = (2, 0, 0, 0, -1)
            nonnegative(kk, g)
            nonnegative([p, q], g, True)
            row["subcases"].append(dict(negative=Z + x, grade=g, kernel=len(kk)))
    else:
        g = ((2, 0, -2, 0, -5) if v == A + Z else
             (-1, 0, -1, 0, 0) if v == A + E else (2, 0, 0, 0, -1))
        nonnegative(k, g)
        nonnegative([p] + [lin(Q4, x) for x in L], g, True)
        row["grade"] = g
    return row


def kernel_vectors(M):
    red, pivots = M.to_DM().to_field().rref()
    R = red.to_Matrix()
    out = []
    for j in range(M.cols):
        if j in pivots:
            continue
        d = S.lcm([S.cancel(x).as_numer_denom()[1] for x in R[:, j]])
        col = {j: d}
        for i, k in enumerate(pivots):
            if R[i, j]:
                col[k] = S.cancel(-d * R[i, j])
        assert all(S.expand(x) == 0 for x in M * S.SparseMatrix(
            M.cols, 1, {(i, 0): x for i, x in col.items()}))
        out.append(col)
    return out


def polynomial_bracket(basis, u, v):
    result = {}
    for i, a in u.items():
        for j, b in v.items():
            for k, c in sparse_column(linearized(basis[i], basis[j])).items():
                result[k] = result.get(k, 0) + a * b * c
    return {k: S.expand(y) for k, y in result.items() if y}


def stack(columns):
    keys = sorted(set().union(*map(set, columns)))
    index = {k: i for i, k in enumerate(keys)}
    return S.SparseMatrix(len(keys), len(columns),
                          {(index[k], j): x for j, c in enumerate(columns) for k, x in c.items()})


def det(M):
    # The forward differences of an integral polynomial give its exact expansion.
    values = {ij: [int(c) for c in S.Poly(x, t, domain="ZZ").all_coeffs()]
              for ij, x in M.todok().items()}
    degree = sum(max(len(a) - 1 for (i, k), a in values.items() if k == j)
                 for j in range(M.cols))
    samples = []
    for z in range(degree + 1):
        T = fmpz_mat(M.rows, M.cols)
        for ij, a in values.items():
            y = 0
            for c in a:
                y = y * z + c
            T[ij] = y
        samples.append(int(T.det()))
    basis, result = S.Integer(1), 0
    for j in range(degree + 1):
        result += samples[0] * basis
        basis = S.expand(basis * (t - j) / (j + 1))
        samples = [b - a for a, b in zip(samples, samples[1:])]
    return S.Poly(result, t, domain="QQ")


def witness(M, r):
    out, g = [], S.Poly(0, t, domain="QQ")
    for N in [M, M[::-1, ::-1]]:
        m = N.subs(t, 3)
        i, j = m.T.rref()[1], m.rref()[1]
        assert len(i) == len(j) == r
        d = det(N.extract(i, j))
        assert d.eval(3) != 0
        out.append(str(S.factor(d.as_expr())))
        g = S.gcd(g, d)
    return out, g


def moving_case(v):
    b = base(False)
    u = {j: x for j, x in enumerate(v) if x != 0}
    M = stack([polynomial_bracket(P4 + b, u, {i + 8: 1}) for i in range(44)])
    X = kernel_vectors(M)
    D = S.prod(next(iter(col.values())) for col in X)
    minors, g = witness(M, 44 - len(X))
    C = [polynomial_bracket(b, x, y) for x, y in pairs(X, 2)]
    F = [polynomial_bracket(P4 + Q4, u, {i + 8: 1}) for i in range(8)]
    r = stack(C).to_DM().rank() if C else 0
    augmented, h = witness(stack(C + F), r + 8)
    bad = S.Poly(D * g.as_expr() * h.as_expr(), t, domain="QQ").sqf_part()
    print(v, len(X), r, S.factor(bad.as_expr()), flush=True)
    assert S.rem(S.prod(t - a for a in EXC), bad.as_expr(), t) == 0
    return dict(positive=list(map(str, v)), kernel=len(X), bracket_rank=r,
                free_minor=str(S.factor(D)), operator_minors=minors,
                enlarged_minors=augmented, exceptions=str(S.factor(bad.as_expr())))


def compute():
    check_space(P4, base(False), Q4, 60)
    curves = [moving_case(v) for v in MOVING]
    vectors = list(FIXED)
    for v in MOVING:
        for a in EXC:
            c = integer([S.sympify(x).subs(t, a) for x in v])
            if c not in vectors:
                vectors.append(c)
    return dict(axis_three=axis_three(), curves=curves, fixed=[fixed_case(v) for v in vectors])


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    text = json.dumps(compute(), indent=2, sort_keys=True) + "\n"
    if opts.write:
        DEST.write_text(text)
    assert DEST.read_text() == text
    print("Verified axes 3 and 4.")
