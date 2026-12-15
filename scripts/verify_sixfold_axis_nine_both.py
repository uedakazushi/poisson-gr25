#!/usr/bin/env python3
"""Gr(2,5) with weights (-1,1,0,0,0): opposite nonzero central weights."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement as cwr, product
from math import lcm
import json
from pathlib import Path
import subprocess
from flint import fmpq_mat
import sympy as S
from polyvectors import badd, linearized, sparse_column
from verify_sixfold_torus_multiroot import act, base, equations, lin, null, terms, w
from verify_sixfold_torus_221 import polynomials

HERE = Path(__file__).resolve().parent
DEST = (
    (HERE.parent / "certificates") if HERE.name == "scripts" else HERE
) / "sixfold_axis_nine_both.json"
E = range(2, 5)
M = [w(i, 0, j, 1) for i, j in product(E, E)]
N = [w(0, i, 1, j) for i, j in product(E, E)]
Q = base(True)
I = S.eye(3)
F = S.diag(0, 0, 1)
D = S.diag(1, 0, 0)
J = S.Matrix([[0, 1, 0], [-1, 0, 0], [0, 0, 0]])
R = S.Matrix([[0, 0, 0], [0, 0, 1], [0, -1, 0]])
J1 = S.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
t = S.symbols("t")


def off(r, d):
    return S.Matrix([[0, 1, 0], [r, 0, 0], [0, 0, d]])


def kernel(p, a=Q):
    return null(a, [sparse_column(linearized(y, p)) for y in a])


def restriction(p, a):
    # Obstruction on M modulo [K,K].
    L = [linearized(x, y) for x, y in cwr(a, 2)]
    Y = [linearized(p, y) for y in M]
    H, r = fmpq_mat(terms(L + Y)).rref()
    off = len(L)
    h = [
        [S.Rational(str(H[i, j])) for j in range(off, off + len(M))]
        for i in range(r)
        if not any(H[i, k] for k in range(off))
    ]
    return S.Matrix(h) if h else S.zeros(0, len(M))


def stab(n, k):
    u, v = lin(M, n), lin(N, n)

    def ob(y):
        if n == I:
            return [badd(act(j, k, y), act(k, j, y), -1) for j, k in combinations(E, 2)]
        return [act(3, 4, y), act(4, 3, y), badd(act(3, 3, y), act(4, 4, y), -1)]

    p = badd(u, v)
    K = kernel(u, k)
    assert len(K) == 7 and all(not sparse_column(a) for a in ob(p))
    z, eq = equations(K + [p])
    assert len(eq) == 5
    mat = S.Matrix(terms([q for s in K for q in ob(s)]))
    rows = mat.T.rref()[1]
    X = S.Matrix(
        len(rows),
        3,
        lambda j, k: sum(z[h] * mat[rows[j], 3 * h + k] for h in range(len(K))),
    )
    assert X.shape == (6, 3)
    prog = f"ring r=0,({polynomials(z[:-1])}),dp;option(redSB);ideal J={polynomials([x.subs(z[-1],1)for x in eq])};ideal g=std(J);"
    prog += f'matrix A[{X.rows}][3]={polynomials(list(X))};ideal M=minor(A,3,g);"DATA";size(M);dim(g);"DONE";quit;'
    out = subprocess.run(
        ["Singular", "-q"], input=prog, text=True, capture_output=True, check=True
    )
    log = out.stdout + out.stderr
    assert "DONE" in log and not any(
        x in log for x in ("?", "error", "halt", "FAIL")
    ), log
    assert log.split("DATA")[1].split("DONE")[0].split() == ["0", "3"]
    return dict(
        jacobi=[str(S.factor(x.subs(z[-1], 1))) for x in eq],
        maximal_minors=20,
        nonzero_remainders=0,
    )


def weight_test(k, i, sign):
    # All weight components with the wrong sign must vanish. The only possible degrees are -2,...,2.
    for y in k:
        for l in range(3):
            y = badd(act(i, i, y), y, -sign * l)
        assert not sparse_column(y)


def constants():
    cases = [
        I,
        J1 + F + R,
        J1 + R,
        S.diag(1, 1, 0) + R,
        D,
        D + R,
        D + J,
        off(1, 0),
        off(-1, 0),
        off(0, 0),
        off(0, 1),
    ]
    out = []
    for idx, n in enumerate(cases):
        p = lin(N, n)
        k = kernel(p)
        Y = restriction(p, k)
        ns = Y.nullspace()
        assert len(k) == [7, 5, 7, 6, 25, 11, 14, 11, 25, 16, 5][idx]
        assert len(ns) == [1, 0, 0, 0, 6, 1, 2, 1, 1, 5, 0][idx]
        r = dict(
            matrix=list(map(int, n)), kernel=len(k), M=[list(map(str, x)) for x in ns]
        )
        if idx in (0, 5):
            assert not any(Y * S.Matrix(list(n)))
            r.update(stab(n, k))
        elif idx == 4:
            weight_test(k, 2, -1)
            assert all(not x[0] for x in ns)
        elif idx in (6, 9):
            weight_test(k, 4, 1)
            assert all(not x[j] for x in ns for j in (0, 1, 3, 4))
        elif idx in (7, 8):
            assert list(ns[0]) == list(F)
        else:
            assert not ns
        print("Checked representative", idx + 1, flush=True)
        out.append(r)
    return out


def L1(d):
    u = lin(N, off(0, d))
    v = N[3]
    R, r = fmpq_mat(terms([linearized(k, p) for p in (u, v) for k in Q])).rref()
    return S.Matrix(
        r, 54, lambda i, j: S.Rational(str(R[i, j])) + t * S.Rational(str(R[i, j + 54]))
    )


def nextM(K, d):
    def decompose(R):
        return [
            lin(Q, [S.expand(z).coeff(t, k) for z in R])
            for k in range(1 + max(S.degree(z, t) for z in R))
        ]

    coeff = [decompose(x) for x in K.tolist()]
    cols = []
    for x, y in cwr(coeff, 2):
        cols.append([])
        for i, p in enumerate(x):
            for j, q in enumerate(y):
                cols[-1].append((i + j, linearized(p, q)))
    for m in M:
        cols.append([(0, linearized(m, lin(N, off(0, d)))), (1, linearized(m, N[3]))])
    R, r = fmpq_mat(terms([y for col in cols for i, y in col])).rref()
    can = S.zeros(r, len(cols))
    k = 0
    for j, col in enumerate(cols):
        for i, y in col:
            for l in range(r):
                if R[l, k]:
                    can[l, j] += S.Rational(str(R[l, k])) * t**i
            k += 1
    return can


def small(A):
    m, n = A.shape
    C = A.subs(t, 0)
    D = A.diff(t)
    h = 4
    U = S.zeros(m * (h + 1), n * h)
    for j in range(h):
        U[m * j : m * (j + 1), n * j : n * (j + 1)] = C
        U[m * (j + 1) : m * (j + 2), n * j : n * (j + 1)] = D
    L = U.nullspace()
    L = [
        S.Matrix([sum(v[j * n + k] * t**j for j in range(h)) for k in range(n)])
        * lcm(*(z.q for z in v))
        for v in L
    ]
    H = S.Matrix.hstack(*L)
    K = H[:, list(H.subs(t, 3).rref()[1])].T
    assert (A * K.T).applyfunc(S.expand).is_zero_matrix
    return K


def rank2(B):
    # Restriction of scalars from Q[t]/(t^2+t+1).
    C = S.Matrix.vstack(
        *[
            S.Matrix.hstack(
                *[
                    (B * t**k).applyfunc(
                        lambda q: S.rem(q, t**2 + t + 1, t).coeff(t, y)
                    )
                    for k in (0, 1)
                ]
            )
            for y in (0, 1)
        ]
    )
    assert C.rank() % 2 == 0
    return C.rank() // 2


def minor(L, r):
    U = L.subs(t, 3)
    rr, cc = U.T.rref()[1], U.rref()[1]
    assert len(rr) == len(cc) == r
    D = S.factor(L.extract(rr, cc).det(method="domain-ge"))
    return D, dict(rows=rr, cols=cc, determinant=str(D))


def pencil(d):
    A = L1(d)
    K = small(A)
    C = nextM(K, d)
    H = C[:, :-9]
    B = C if d else C[:, :-1]
    expected = [49, 5, 8, 17] if d else [43, 11, 9, 17]
    assert K.rows == expected[1]
    assert max(S.degree(z, t) for z in K) == 2
    assert H.to_DM().to_field().rank() == expected[2]
    if not d:
        augmented = H.row_join(C[:, -1])
        assert augmented.to_DM().to_field().rank() == expected[2]
    data = []
    special = set()
    for L, r in zip([A, K, H, B], expected):
        D0, record = minor(L, r)
        data.append(record)
        for v, _ in S.factor_list(D0, t)[1]:
            if S.degree(v, t) == 1:
                a = S.solve(v, t)[0]
                if a not in [0, -1, 1]:
                    special.add(a)
            else:
                assert v == t * t + t + 1 and d == 1
                special.add("omega")
    residues = {}
    for z in sorted(special, key=str):
        if z == "omega":
            y = [rank2(H), rank2(B)]
            assert y == expected[2:]
        else:
            y = [L.subs(t, z).rank() for L in [A, K, H, B]]
            assert y[:2] == expected[:2] and y[3] - y[2] == 8 + d
            if not d:
                assert augmented.subs(t, z).rank() == y[2]
        residues[str(z)] = y
    print("Checked pencil", d, expected, residues, flush=True)
    return dict(d=d, ranks=expected, minors=data, exceptions=residues)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    opts = ap.parse_args()
    assert __debug__
    out = dict(representatives=constants(), pencils=[pencil(d) for d in (0, 1)])
    text = json.dumps(out, indent=2, sort_keys=True) + "\n"
    if opts.write:
        DEST.write_text(text)
    assert DEST.read_text() == text
    print("Verified opposite nonzero weights on axis nine.")
