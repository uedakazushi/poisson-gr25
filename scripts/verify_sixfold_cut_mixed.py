#!/usr/bin/env python3
"""Exact checks for positive weights and the semisimple mixed family on plane 20."""
from itertools import combinations, combinations_with_replacement

import numpy as np
import sympy as S
from flint import fmpz_mat, fmpz_mpoly_ctx
from verify_sixfold_cut_sp import Ω, pairs, roots, H1, H2, coord, spot, gen, normal, scalar


def wedge(u, v):
    return np.outer(u, v) - np.outer(v, u)


def chart(names=()):
    ctx = fmpz_mpoly_ctx.get(["x", "y", "z", "l", "m", "n", *names])
    x, y, z, l, m, n = ctx.gens()[:6]
    q = np.array([1, x, y, z], object)
    w = np.array([0, l, m, n], object)
    _, _, X, e, _ = spot(q, w)
    # Columns correspond to r, B/2, xi, A, v, s.
    D = gen(q, w)
    B = np.stack(
        [wedge(X[i], X[j]) for i, j in pairs] + list(D[:5])
        + [wedge(e, v) for v in X] + list(D[5:]) + list(normal(q, w)[6:])
    )
    return ctx, np.fromiter(
        (f if hasattr(f, "derivative") else ctx.constant(int(f)) for f in B.flat), object
    ).reshape(B.shape)


def combine(M, B):
    return (np.asarray(M, int).astype(object) @ B.reshape(75, -1)).reshape(-1, 6, 6)


def coefficients(B, pairs_, restricted=False):
    """Columns are Schouten brackets, rows are the exact chart coefficients."""
    X = np.fromiter((f.derivative(i) for f in B.flat for i in range(6)), object).reshape(-1, 6, 6, 6)
    if restricted:
        x, y, z, l, m, n = B.flat[0].context().gens()
    R = {}
    for c, (a, b) in enumerate(pairs_):
        for I in combinations(range(6), 3):
            f = sum(
                B[u, i, j] * X[v, k, h, j]
                for i, k, h in (I, I[1:] + I[:1], I[2:] + I[:2])
                for j in range(6) for u, v in ((a, b), (b, a))
            )
            if restricted:
                f = f.compose(x, y, z, l, z * l - x * n, n)
            for p, w in f.to_dict().items():
                R.setdefault((I, p), {})[c] = int(w)
    return [[r.get(i, 0) for i in range(len(pairs_))] for r in R.values()]


def positive(B):
    K = coefficients(B, [(i, 74) for i in range(70)])
    assert fmpz_mat(K).rank() == 10
    for row in K:
        assert not any(row[:50]) and all(row[i] == -2 * row[i + 10] for i in range(50, 60))
    L = coefficients(B, [(i, 70) for i in range(70)])
    # Integer nullspace by fraction-free elimination. Check both projections directly.
    N, d = fmpz_mat(L).nullspace()
    assert d == 24
    U = [[int(N[i, j]) for i in range(70)] + [0] * 5 for j in range(d)]
    assert fmpz_mat(U).rank() == d
    assert (fmpz_mat(L)*fmpz_mat([u[:70]for u in U]).transpose()).is_zero()
    assert all(not any(v[47:50]) for v in U)
    for v in U:
        assert v[45]*4 + v[61] == v[46]*4 + v[63] == 0
        assert not v[62] and not any(v[64:70])
    print("Positive weights OK", 10, 70 - d)
    # Nilpotent example (constant and linear terms in c).
    M = np.zeros((2, 75), object)
    for key, n in [((1, 2), -1), ((1, 6), 1), ((3, 4), 2), ((0, 5), -2)]:
        M[0, pairs.index(key)] = n
    M[0, [45, 51, 61]] = [-1, 2, 4]
    M[1, [pairs.index((0, 2)), pairs.index((0, 6)), 50]] = [-4, 4, 4]
    assert not coefficients(combine(M, B), [(0, 0), (0, 1), (1, 1)])
    assert (fmpz_mat(L) * fmpz_mat(M[:, :70].tolist()).transpose()).is_zero()
    print("Nilpotent example OK")


def mixed():
    def pair(x, y):
        return [coord(x)[i] * coord(y)[j] - coord(y)[i] * coord(x)[j] for i, j in pairs]

    _, b, _, d = roots
    M = np.zeros((9, 75), object)
    M[0, :45] = [4 * (a + c) for a, c in zip(pair(b, b.T), pair(d, d.T))]
    M[0, 49] = 1
    M[1, :45] = [2 * a for a in pair(H1, H2)]
    M[2, :45] = [4 * a for a in pair(d.T, b)]
    M[3, :45] = [4 * a for a in pair(b.T, d)]
    M[4, 50:60] = 2 * coord(H1)
    M[5, 50:60] = 2 * coord(H2)
    M[6, 60:70] = 4 * coord(H1)
    M[7, 60:70] = 4 * coord(H2)
    M[8, 74] = 4
    return M


def family(B):
    Y = combine(mixed(), B)
    ij = list(combinations_with_replacement(range(8), 2))
    o, t, p, q, u, v, a, b = V = S.symbols("o t p q u v a b")
    base = [p * (o + t), q * (o - t), p * q, p * (u - v), q * (u - v)]
    extra = [a * (a + 2*o), b * (b + 2*o), a * b, a * p, a * q, b * p, b * q]
    for restricted, expected in [(True, base), (False, base + extra)]:
        H = coefficients(Y, ij, restricted)
        L = [[S.Poly(f, *V).coeff_monomial(V[i] * V[j]) * (2 if i == j else 1)
              for i, j in ij] for f in expected]
        R = [[int(x) for x in r] for r in L]
        assert fmpz_mat(H).rank() == fmpz_mat(R).rank() == fmpz_mat(H + R).rank() == len(R)
    print("Mixed family OK", len(base), len(base + extra))


def pf(Y):
    if not len(Y):
        return 1
    return sum(
        (-1) ** (j - 1) * Y[0, j] * pf(Y[np.ix_(*([list(i for i in range(1, len(Y)) if i != j)] * 2))])
        for j in range(1, len(Y))
    )


def ranks():
    tail = "t p q u v s".split()
    ctx, B = chart(tail)
    M = combine(mixed(), B)
    x, y, z, l, m, n, t, p, q, u, v, s = ctx.gens()
    h = m + x * n - z * l

    def equiv(t, p, q, u, v, a, b, s):
        return sum(X * scalar(c) for X, c in zip(M, [1, t, p, q, u, v, a, b, s]))

    for a, b, expected in [
        (0, 0, 0),
        (-2, 0, -(v - 1) * x * (h - m) * h * (z * h - y * n)),
        (0, -2, (u - 1) * m * y * h * (z * l - m)),
    ]:
        Y = equiv(t, 0, 0, u, v, a, b, 0)
        assert pf(Y) == 256 * expected
        YY = equiv(t, 0, 0, a, b, a, b, s)
        assert bool(pf(YY)) == bool(a or b)
        if b == -2:
            D = m - z * l
            assert pf(YY) == 256 * m * h * (y * D + s * h * (l * n * y + m * D))
        if a or b:
            # The monomials of different s-degrees have distinct radical weights.
            assert pf(equiv(t, 0, 0, a, b, a, b, 0))
    for t0, p0, q0 in [(-1, p, 0), (1, 0, q)]:
        assert not pf(equiv(t0, p0, q0, u, u, 0, 0, 0))
        assert not pf(equiv(t0, p0, q0, 0, 0, 0, 0, s))

    # Rank <= 2 on the fivefold and on the sixfold for zero normal correction.
    V = S.symbols("t p q u v s")
    T, P, Q, U, W, D = V
    for args, expected in [
        ((t, 0, 0, u, v, 0, 0, 0), [T - 1, U - 1, W - 1]),
        ((t, 0, 0, u, v, -2, 0, 0), [1]),
        ((t, 0, 0, u, v, 0, -2, 0), [1]),
        ((-1, p, 0, u, u, 0, 0, 0), [1]),
        ((1, 0, q, u, u, 0, 0, 0), [U - 1]),
    ]:
        Y = equiv(*args)
        for restricted in ((False, True) if args[5:7] == (0, 0) else (False,)):
            eq = set()
            for i, j, k, d in combinations(range(6), 4):
                f = Y[i, j] * Y[k, d] - Y[i, k] * Y[j, d] + Y[i, d] * Y[j, k]
                if restricted:
                    f = f.compose(x, y, z, l, z * l - x * n, n, t, p, q, u, v, s)
                rows = {}
                for power, coeff in f.to_dict().items():
                    rows[power[:6]] = rows.get(power[:6], 0) + int(coeff) * S.prod(
                        o ** h for o, h in zip(V, power[6:])
                    )
                eq.update(rows.values())
            assert list(S.groebner(eq, *V, domain=S.QQ)) == expected
    print("Ranks OK")


if __name__ == "__main__":
    ctx, B = chart()
    positive(B)
    family(B)
    ranks()
