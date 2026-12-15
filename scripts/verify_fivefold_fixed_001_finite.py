#!/usr/bin/env python3
"""Exact fiber length and nilpotent stabilizers for plane 20."""

from itertools import combinations_with_replacement
import numpy as np
import sympy as S
from flint import fmpz_mat
from verify_sixfold_cut_sp import (
    G,
    H1,
    H2,
    W,
    bracket,
    colrows,
    coord,
    flat,
    pairs,
    roots,
    sp,
    sq,
    trip,
)

H = colrows(True)
K, pivots = (
    S.polys.matrices.DomainMatrix.from_list_sympy(len(H), 235, [l[:235] for l in H])
    .to_dense()
    .rref()
)
assert len(pivots) == 164
J = K.to_Matrix()[:164, :]
P = S.Matrix.hstack(*[S.Matrix(coord(bracket(sp[i], sp[j]))) for i, j in pairs])
G2 = S.Matrix([[G[i, k] * G[j, l] - G[i, l] * G[j, k] for i, j in pairs] for k, l in pairs])
Pi = G2.inv() * P.T * S.Matrix(G)
Pi = Pi * (P * Pi).inv()
br = np.array([[coord(bracket(a, b)) for b in sp] for a in sp])
mb = np.array(
    [
        [
            S.Matrix.hstack(*[S.Matrix(flat(w)) for w in W]).gauss_jordan_solve(
                S.Matrix(flat(bracket(x, b)))
            )[0]
            for b in W
        ]
        for x in sp
    ]
).reshape(10, 5, 5)


def poly(r, B):
    X = np.array(r, object).flatten()
    r = np.zeros((10, 10), object)
    for i, (a, b) in enumerate(pairs):
        r[a, b] = X[i]
        r[b, a] = -X[i]
    Z = np.array([B[a] * B[b] * (1 if a == b else 2) for a, b in sq], object)
    M = flat(r @ (mb.transpose(0, 2, 1) @ np.array(B, object)))
    Y = np.array([br[:, :, k] for k in range(10)])
    Y = r @ Y @ r.T
    T = np.array([Y[k, i, j] + Y[i, j, k] + Y[j, k, i] for i, j, k in trip])
    return list(T * 8) + list(M * 4) + list(Z)


h, k = H1, H2
a, b, c, d = roots


def ad(T):
    g = S.Matrix.hstack(*[S.Matrix(coord(bracket(T, x))) for x in sp])
    ww = S.Matrix.hstack(*[S.Matrix(flat(w)) for w in W])
    m = ww.gauss_jordan_solve(S.Matrix.hstack(*[S.Matrix(flat(bracket(T, w))) for w in W]))[0]
    G = S.zeros(45)
    for i, (j, k) in enumerate(pairs):
        for a in range(10):
            if a != j:
                G[pairs.index(tuple(sorted([j, a]))), i] += g[a, k] * (1 if j < a else -1)
            if a != k:
                G[pairs.index(tuple(sorted([a, k]))), i] += g[a, j] * (1 if a < k else -1)
    return S.diag(G, m), g


def basis(e, H):
    G, g = ad(e)
    t, v = ad(H)
    A = sorted(G.nullspace(), key=lambda z: int(next((t[i, i] for i, u in enumerate(z) if u))))
    return S.Matrix.hstack(*A)


def pol(A):
    V = S.symbols("x1:" + str(A.cols + 1))
    v = A * S.Matrix(V)
    r = v[:45, :]
    B = v[45:, :]
    xi = -P * r / 6
    X = r
    rr = np.zeros((10, 10), object)
    for i, (a, b) in enumerate(pairs):
        rr[a, b] = X[i]
        rr[b, a] = -X[i]
    mat = xi.T * S.Matrix(np.array(br).reshape(10, 100))
    m = np.array(mat).reshape(10, 10).T
    L = m @ rr + rr @ m.T
    N = [L[i, j] * 8 for i, j in pairs]
    O = list((np.array(xi.T) @ mb.reshape(10, 25)).reshape(5, 5).T @ np.array(B).reshape(5) * 4)
    f = (J * S.Matrix(poly(r, list(B)) + N + O)).expand()
    return V, [q for q in f if q]


def macaulay(V, F, d):
    mons = list(combinations_with_replacement(range(len(V)), d))
    cols = {m: i for i, m in enumerate(mons)}
    rows = []
    for f in F:
        terms = S.Poly(f, *V).clear_denoms(convert=True)[1].terms()
        for m in combinations_with_replacement(range(len(V)), d - 2):
            row = [0] * len(cols)
            for exp, co in terms:
                key = tuple(sorted(m + tuple(i for i, n in enumerate(exp) for _ in range(n))))
                row[cols[key]] = int(co)
            rows.append(row)
    return len(cols) - fmpz_mat(rows).rank()


def check():
    V, F = pol(S.diag(Pi, S.eye(5)))
    print("fiber", len(F))
    dims = [macaulay(V, F, d) for d in (2, 3)]
    print("degrees 2,3", dims)
    assert dims == [21, 0]

    A = basis(a + b, 3 * h + k)
    assert A.cols == 8 and A[45:, :] == S.eye(8)[3:4, :].col_join(S.zeros(4, 8))
    V, F = pol(A)
    I = S.groebner(F, *V, domain=S.QQ, order="grevlex")
    assert I.reduce(V[3] ** 3)[1] == 0

    A = basis(d, h)[:, :7]
    assert ad(h)[0] * A == S.zeros(50, 7)
    V, F = pol(A)
    B = A[45:, :] * S.Matrix(V)
    assert list(B) == [0, 0, 0, 0, V[-1]]
    X = P * A[:45, :] * S.Matrix(V)
    X2 = (X.T * S.Matrix(G) * X)[0]
    I = S.groebner(F, *V, domain=S.QQ, order="grevlex")
    assert I.reduce(V[-1] ** 3)[1] == I.reduce((X2**2).expand())[1] == 0

    I = S.groebner(F + list(X), *V, domain=S.QQ, order="grevlex")
    assert all(I.reduce(x * x)[1] == 0 for x in V)

    e = b + d
    A = basis(e, h + k)
    assert A.cols == 18
    assert ad(h + k)[0] * A == A * S.diag(*([0] * 5 + [2] * 10 + [4] * 3))
    V, F = pol(A[:, :5])
    B = A[45:, :5] * S.Matrix(V)
    i, j, l, u, w = V
    assert list(B) == [0, u, u, 0, w]
    X = P * A[:45, :5] * S.Matrix(V)
    assert list(X) == [0, 0, 0, -3 * (i + l), 0, 3 * (i + l), 0, 0, 0, 0]
    I = S.groebner(F, *V, domain=S.QQ, order="grevlex")
    for q in [(i + l) ** 2 - 4 * (u**2 + w**2), (i + l) * (i - l - u)]:
        assert I.reduce(q.expand())[1] == 0
    assert I.reduce(((u**2 + w**2) * (j - 2 * w)) ** 2)[1] == 0

    I = S.groebner(F + list(B), *V, domain=S.QQ, order="grevlex")
    assert all(I.reduce(x * x)[1] == 0 for x in V)

    for sign in [1, -1]:
        R = A[:, :5] * S.Matrix([sign, 2, sign, 0, 1])
        R2 = A[:, :5] * S.Matrix([-sign, 2, -sign, 0, 1])
        U = A[:, 5] + A[:, 13] - A[:, 10]
        E = ad(e)[0]
        T = S.zeros(50, 1)
        for p in [(0, 7), (0, 9), (4, 7), (4, 9)]:
            T[pairs.index(p)] = 1
        assert E * T == U
        assert ad(h + k)[0] * T == S.zeros(50, 1)
        V, F = pol(S.Matrix.hstack(R, T, R2))
        assert all(q.subs({V[0]: 1, V[2]: V[1] ** 2 / 16}).expand() == 0 for q in F)
        V, F = pol(S.Matrix.hstack(R, A[:, 5:]))
        M = S.Matrix(F).jacobian(V[1:]).xreplace(dict(zip(V, [1] + [0] * 13)))
        print("ranks", M[:, :10].rank(), M[:, 10:].rank())
        assert M[:, :10].rank() == 7 and M[:, 10:].rank() == 3
        L = S.Matrix.hstack(ad(c)[0] * R, ad(d)[0] * R, U)
        assert L.rank() == 3 and A[:, 5:15].row_join(L).rank() == 10
        assert not pol(R + U)[1]
        assert S.Matrix.hstack(*[ad(x)[0] * (R + U) for x in sp]).rank() == 9
    print("verified")


if __name__ == "__main__":
    check()
