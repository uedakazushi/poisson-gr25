#!/usr/bin/env python3
"""Sp4 tensor criterion on all fixed bivectors and standard modified solutions."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import json
import numpy as np
import sympy as S
from flint import fmpz_mpoly_ctx, fmpz_mat

DEST = Path(__file__).resolve().parents[1] / "certificates/sixfold_cut_sp.json"

Ω = np.array([[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]], object)


def E(i, j):
    z = np.zeros((4, 4), object)
    z[i, j] = 1
    return z


Q = np.array([E(i, j) + int(i != j) * E(j, i) for i, j in combinations_with_replacement(range(4), 2)])
sp = Q @ Ω
W = np.array(
    [(E(i, j) - E(j, i)) @ Ω for i, j in combinations(range(4), 2) if (i + j) % 2] + [np.diag([1, -1, 1, -1])]
)


def mul(A, B):
    return A[:, :, None] * B[:, None, :] - A[:, None, :] * B[:, :, None]


def tri(A, B):
    t = list(combinations(range(6), 3))
    return np.stack(
        [
            A[:, i, None] * B[None, :, j, k]
            + A[:, j, None] * B[None, :, k, i]
            + A[:, k, None] * B[None, :, i, j]
            for i, j, k in t
        ],
        axis=2,
    ).reshape(len(A) * len(B), 20)


def spot(q, w):
    P = np.eye(4, dtype=object)[1:]
    P[:, 0] = -q[1:]
    h = q @ Ω @ w
    bb = np.zeros((10, 6, 6), object)
    bb[:, :3, 3:] = P @ Q @ P.T
    bb[:, 3:, :3] = -bb[:, :3, 3:].transpose((0, 2, 1))
    e = np.r_[np.zeros(3, object), w[1:]]
    X = -np.concatenate([sp @ q, sp @ w], axis=1).reshape(10, 2, 4) @ P.T
    X = X.reshape(10, 6)
    ww = np.c_[W @ q @ P.T, W @ w @ P.T]
    return h, bb, X, e, ww


def gen(q, w):
    h, K, X, e, ww = spot(q, w)
    a = np.r_[w[1:], np.zeros(3, int)]
    c = np.c_[np.zeros((5, 3), int), ww[:, :3]]
    z = np.c_[-ww[:, :3], ww[:, 3:]]
    Y = 2 * mul(a[None, :], c) + mul(e[None, :], z)
    f = np.empty(1, object)
    f[0] = h
    return np.concatenate([Y, K * f], axis=0)


def allrows(q, w):
    """Columns of J in the order U,M,Z,N,O,T,R,H (last block named V)."""
    _, _, X, e, _ = spot(q, w)
    A = gen(q, w)
    D = []
    for i in range(6):
        D.append(
            np.fromiter((a.derivative(i) if hasattr(a, "derivative") else 0 for a in A.flat), object).reshape(
                A.shape
            )
        )
    idx = list(combinations(range(6), 3))
    C = sum(
        A[:, i, j][:, None, :] * d[:, k, l][None, :, :]
        for j, d in enumerate(D)
        for i, k, l in [np.array(idx).T, np.array(idx).T[[1, 2, 0]], np.array(idx).T[[2, 0, 1]]]
    )
    C = C + C.transpose(1, 0, 2)
    B = mul(
        np.array([X[i] for i, j in combinations(range(10), 2)]),
        np.array([X[j] for i, j in combinations(range(10), 2)]),
    )
    U = tri(X, B).reshape(10, 45, 20)
    U = np.stack([U[i, k] for i in range(10) for k, (j, l) in enumerate(combinations(range(10), 2)) if i < j])
    M = tri(X, A[:5])
    Z = np.stack([C[i, j] for i, j in combinations_with_replacement(range(5), 2)])
    N = tri(e[None, :], B)
    O = tri(e[None, :], A[:5])
    T = tri(X, A[5:])
    R = tri(e[None, :], A[5:])
    V = C[5:, :5, :].reshape(50, 20)
    return np.vstack([U, M, Z, N, O, T, R, V])


names = dict(U=120, M=50, Z=15, N=45, O=5, T=100, R=10, V=50)
starts = {}
k = 0
for a, j in names.items():
    starts[a] = list(range(k, k + j))
    k += j
pairs = list(combinations(range(10), 2))
trip = list(combinations(range(10), 3))
sq = list(combinations_with_replacement(range(5), 2))


def bracket(X, Y):
    return X @ Y - Y @ X


def coord(X):
    return np.array([(-X @ Ω)[i, j] for i, j in combinations_with_replacement(range(4), 2)])


G = np.array([[np.trace(x @ y) for x in sp] for y in sp])
I2 = np.array(2 * S.Matrix(G).inv(), object)
assert all(isinstance(S.sympify(c), S.Integer) for c in I2.flat)
m5 = np.vstack([bracket(x, b).reshape(-1) for x in sp for b in W])
u0 = np.array([np.trace(sp[i] @ bracket(sp[j], sp[k])) for i, j, k in trip])


def tr(x):
    return np.trace(x)


def flat(x):
    return np.array(x).reshape(-1)


def spread():
    rows = []
    for i, j, k, l in combinations_with_replacement(range(4), 4):
        rows.append(
            [
                int(sorted(x + y) == [i, j, k, l])
                for x in combinations_with_replacement(range(4), 2)
                for y in combinations_with_replacement(range(4), 2)
            ]
        )
    return np.vstack(rows)


def proj():
    """Transpose of P. The two W blocks are doubled to avoid denominators."""
    L = np.zeros((395, 98), object)
    u, m, z, n, o, t, g, v = [starts[i] for i in "UMZNOTRV"]
    L[u, 0] = u0
    L[z, 0] = [-32 * tr(W[i] @ W[j]) for i, j in sq]
    L[t, 0] = [2 * tr(x @ y) for x in sp for y in sp]
    L[m, 1:17] = 12 * m5
    L[t, 1:17] = [flat(x @ y + y @ x) * 2 - tr(x @ y) * flat(np.eye(4, dtype=object)) for x in sp for y in sp]
    L[v, 1:17] = 24 * m5
    L[o, 17:33] = 24 * W.reshape(5, 16)
    L[t, 17:33] = L[t, 1:17]
    L[v, 17:33] = -24 * m5
    L[n, 33:78] = 2 * np.eye(45, dtype=object)
    L[t, 33:78] = [
        [int((i, j) == w) - int((j, i) == w) for w in pairs] for i, j in product(range(10), repeat=2)
    ]
    L[t, 78:88] = [coord(bracket(x, y)) for x in sp for y in sp]
    L[g, 88:98] = np.eye(10, dtype=object)
    w5 = [flat(I2 @ np.array([[np.trace(x @ y @ b) for y in sp] for x in sp]) @ I2) for b in W]
    M = np.vstack([flat(I2), *w5, spread(), L[t, 33:78].T])
    from sympy import Matrix

    L2 = np.zeros((395, 14), object)
    L2[t, :] = np.array(Matrix.hstack(*Matrix(M).nullspace()) * 10080, object)
    assert all(S.sympify(x).is_Integer for x in L2.flat)
    return np.hstack([L, L2])


def colrows(restrict):
    ctx = fmpz_mpoly_ctx.get(["q1", "q2", "q3", "w1", "w2", "w3"])
    q1, q2, q3, w1, w2, w3 = ctx.gens()

    q = np.array([1, q1, q2, q3], object)
    w = np.array([0, w1, w2, w3], object)
    m = allrows(q, w)
    rows = {}
    for (j, i), g in np.ndenumerate(m):
        if not g:
            continue
        if restrict and hasattr(g, "to_dict"):
            g = g.compose(q1, q2, q3, w1, q3 * w1 - q1 * w3, w3)
        for a, b in (g if hasattr(g, "to_dict") else ctx.constant(g)).to_dict().items():
            rows.setdefault((i, a), {})[j] = int(b)
    return [[row.get(i, 0) for i in range(395)] for row in rows.values()]


def rank(rows):
    return fmpz_mat(rows).rank()


def cart(u, v):
    return np.diag([u, v, -u, -v])


H1 = cart(1, 0)
H2 = cart(0, 1)
roots = [E(0, 1) - E(3, 2), E(1, 3), E(0, 3) + E(1, 2), E(0, 2)]
xp = [(x, x.T, 2 // int(np.trace(x @ x.T))) for x in roots]


def normal(q, w):
    h = q @ Ω @ w
    P = np.eye(4, dtype=object)[1:]
    P[:, 0] = -q[1:]
    a = np.r_[w[1:], np.zeros(3, int)]
    e = np.r_[np.zeros(3, int), w[1:]]

    def vf(X):
        return -np.r_[P @ X @ q, P @ X @ w]

    def wedge(x, y):
        return np.outer(x, y) - np.outer(y, x)

    def k(A):
        T = P @ (-A @ Ω) @ P.T
        return np.block([[np.zeros((3, 3), object), T], [-T, np.zeros((3, 3), object)]]) * scalar(h)

    B = sum(c * wedge(vf(x), vf(y)) for x, y, c in xp)
    data = [B, wedge(vf(H1), vf(H2)), wedge(e, vf(H1)), wedge(e, vf(H2)), k(H1), k(H2)]
    for V in P.T:
        data.append(
            -scalar(h) * (wedge(a, np.r_[np.zeros(3, int), V]) + wedge(np.r_[V, np.zeros(3, int)], e))
        )
    data.append(scalar(h) * wedge(a, e))
    return np.stack(data)


def scalar(x):
    a = np.empty(1, object)
    a[0] = x
    return a


def standard():
    ctx = fmpz_mpoly_ctx.get("x y z l m n t u v a b s".split())
    x, y, z, l, m, n, t, u, v, a, b, s = ctx.gens()
    q = np.fromiter([1, x, y, z], object)
    w = np.fromiter([0, l, m, n], object)
    h = m + x * n - z * l
    B = normal(q, w)
    B = np.fromiter(
        (ctx.constant(int(c)) if not hasattr(c, "derivative") else c for c in B.flat), object
    ).reshape(B.shape)
    M = sum(X * scalar(c) for X, c in zip(B, [1, t, u, v, a, b]))
    jac = {}
    for I, J, K in combinations(range(6), 3):
        f = sum(
            M[i, d] * M[j, k].derivative(d) for d in range(6) for i, j, k in [(I, J, K), (J, K, I), (K, I, J)]
        )
        for powers, c in f.to_dict().items():
            jac.setdefault((I, J, K) + powers[:6], {})[powers[6:]] = int(c)
    T, U, V, A, B0 = S.symbols("t u v a b")
    P = set()
    for row in jac.values():
        P.add(
            sum(
                c * S.prod(r**j for r, j in zip((T, U, V, A, B0), key))
                for key, c in row.items()
                if key[-1] == 0
            )
        )
    eq = list(S.groebner(P, A, B0, T, U, V, domain=S.QQ))
    assert eq == [A + 1, B0**2 + 4 * B0 + 3]

    def pf(Y):
        if len(Y) == 0:
            return 1
        return sum(
            (-1) ** (j - 1) * Y[0, j] * pf(Y[np.ix_(*([list(i for i in range(1, len(Y)) if i != j)] * 2))])
            for j in range(1, len(Y))
        )

    def minors(Y):
        return [
            Y[i, j] * Y[k, d] - Y[i, k] * Y[j, d] + Y[i, d] * Y[j, k]
            for i, j, k, d in combinations(range(6), 4)
        ]

    def lift(b0, S0=0):
        return sum(X * scalar(c) for X, c in zip(B, [1, t, u, v, -1, b0, 0, 0, 0, 0, S0]))

    def subst(f, u0, v0, t0=None):
        return f.compose(
            x,
            y,
            z,
            l,
            m,
            n,
            t if t0 is None else ctx.constant(t0),
            ctx.constant(u0),
            ctx.constant(v0),
            a,
            b,
            s,
        )

    def deriv(Y):
        return np.fromiter((p.derivative(i) for i in range(6) for p in Y.flat), object).reshape(6, 6, 6)

    def linear(Y, Z):
        R, D = deriv(Y), deriv(Z)
        for I, J, K in combinations(range(6), 3):
            yield sum(
                Y[i, r] * D[r, j, k] + Z[i, r] * R[r, j, k]
                for i, j, k in [(I, J, K), (J, K, I), (K, I, J)]
                for r in range(6)
            )

    records = []
    for b0 in (-1, -3):
        Y = lift(b0)
        spaces = []
        for Z in B[6:]:
            rows = {}
            for j, f in enumerate(linear(Y, Z)):
                for powers, c in f.to_dict().items():
                    row = rows.setdefault((j,) + powers[:6], [0] * 4)
                    tail = powers[6:]
                    assert sum(tail) <= 1 and not any(tail[3:])
                    row[tail.index(1) if sum(tail) else 3] = int(c)
            R, d = S.Matrix(list(rows.values())).rref()
            spaces.append(R[: len(d), :])
        assert all(list(M[-1, :]) == [0, 0, 0, 1] for M in spaces[:4])
        assert spaces[4] == S.Matrix([[0, 1, 0, S.Rational(1, 2)], [0, 0, 1, -S.Rational(b0, 2)]])
        records.append([str(R) for R in spaces])
        F = pf(lift(b0, s))
        expected = 0 if b0 == -1 else 8 * h * (-l * n * y + m**2 + m * n * x) * (-2 * u * y + s * m * h)
        assert F == expected
        exceptional = [subst(f, 0, -1, 0) for f in minors(Y)]
        assert any(exceptional) == (b0 == -3)
        if b0 == -3:
            index = list(combinations(range(6), 4)).index((0, 2, 3, 4))
            assert exceptional[index] == -4 * h * (m * x - l * y)
    eq5 = set()
    for f in minors(lift(-1)):
        ff = f.compose(x, y, z, l, z * l - x * n, n, t, u, v, a, b, s)
        rows = {}
        for power, c in ff.to_dict().items():
            rows[power[:6]] = rows.get(power[:6], 0) + int(c) * S.prod(
                o**d for o, d in zip([T, U, V], power[6:9])
            )
        eq5.update(rows.values())
    assert list(S.groebner(eq5, T, U, V, domain=S.QQ)) == [T, U, V + 1]
    return dict(ideal=list(map(str, eq)), positive=records)


def compute():
    H = colrows(False)
    H5 = colrows(True)
    P = [[int(c) for c in row] for row in proj().T]
    ranks = [rank(m) for m in (H, H5, P, H5 + P, H + H5 + P)]
    assert ranks == [254, 164, 90, 254, 254]
    return dict(columns=names, ranks=ranks, modified=standard())


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    txt = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if args.write:
        DEST.write_text(txt)
    assert DEST.read_text() == txt
    print("OK: 254 = 164 + 90, two standard extensions and all positive weights")
