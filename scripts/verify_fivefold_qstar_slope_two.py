#!/usr/bin/env python3
"""Rule out all other 18-dimensional components on the two slope-two lines.

Polynomial row reduction is over F_31[t]. The point certificates use the
full 126 variables. The slope restrictions are regenerated over Q.
"""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from argparse import ArgumentParser
from hashlib import sha256
import json
import verify_fivefold_qstar_extremes as E
from verify_fivefold_qstar_extremes import Q, mm, matrix, arr, sym, action

CERTIFICATE = E.CERTIFICATE.with_name("fivefold_qstar_slope_two.json")


def v(i, t):
    if t == 31:
        a, b, c = 0, 1 - i, i
    else:
        a, b, c = 1, (t if i == 0 else 2), i * t
    x = np.zeros(126, np.float32)
    x[[125, 103, 32, 69, 89, 100, 66]] = [
        1,
        -1,
        a + b + c,
        a,
        b,
        c,
        -(a + b + c) * (a + 2 * b + c),
    ]
    return x % 31


def restrictions(model):
    x = model["ctx"].gens()
    for ids in [(6, 10, 14), (8, 19, 20)]:

        def restrict(f):
            return model["ctx"].from_dict(
                {
                    e: u
                    for e, u in f.to_dict().items()
                    if all(not v or i in ids for i, v in enumerate(e))
                }
            )

        coeff = {i: g for i, f in model["coefficients"].items() if (g := restrict(f))}
        eq = [g for l in model["equations"].values() for f in l if (g := restrict(f))]
        if 6 in ids:
            a, b, c = [x[i] for i in ids]
            assert coeff == {
                32: a + b + c,
                69: a,
                89: b,
                100: c,
                66: -(a + b + c) * (a + 2 * b + c),
            }
            assert eq == [c * (b - 2 * a)]
        else:
            c, a, b = [x[i] for i in ids]
            assert coeff == {
                48: a - b - c,
                85: c,
                116: a,
                118: b,
                111: -(a - b - c) * (a - 2 * b - c),
            }
            assert eq == [c * (b + 2 * a)]
    zz = (1 + sym.I) / sym.sqrt(2)
    B = sym.Matrix([[0, 1], [1, 0]])
    W = sym.diag(zz * B, -zz, B / zz)
    for i, j, z in [
        (103, 103, 1),
        (125, 125, 1),
        (48, 32, sym.I),
        (85, 100, -sym.I),
        (116, 69, sym.I),
        (118, 89, -sym.I),
        (111, 66, -1),
    ]:
        assert action.pullback(5, W, {i: 1}) == {j: z}


import flint, random, numpy as np
from itertools import combinations_with_replacement as cmb

p = 31


def poly(*a):
    return flint.nmod_poly([int(x) % p for x in a], p)


one = poly(1)
zero = poly(0)


def add(a, A, b, B):
    c = {j: v * a for j, v in A.items()} if a else {}
    if b:
        for j, v in B.items():
            w = c.get(j, zero) + v * b
            if w:
                c[j] = w
            else:
                c.pop(j, None)
    return c


def trans(A, m):
    C = [{} for _ in range(m)]
    for i, a in enumerate(A):
        for j, v in a.items():
            C[j][i] = v
    return C


def herm(A, keep=True, pivots=None):
    """Unimodular row operations, with optional copies of echelon rows."""
    A = [(r, {i: one} if keep else {}) for i, r in enumerate(A)]
    h = one
    while True:
        opts = (
            (v.degree(), len(r) + len(w), i, j)
            for i, (r, w) in enumerate(A)
            for j, v in r.items()
        )
        pivot = min(opts, default=None)
        if pivot is None:
            break
        i, j = pivot[2:]
        R, U = A.pop(i)
        a = R[j]
        for k, (S, V) in enumerate(A):
            if j not in S:
                continue
            b = S[j]
            q, r = divmod(b, a)
            if r:
                d, x, y = a.xgcd(b)
                l = -b // d
                m = a // d
                R0, U0 = add(x, R, y, S), add(x, U, y, V)
                S0, V0 = add(l, R, m, S), add(l, U, m, V)
                assert not S0.get(j) and R0[j] == d
                R, U, a = R0, U0, d
            else:
                S0, V0 = add(one, S, -q, R), add(one, V, -q, U)
            assert j not in S0
            A[k] = (S0, V0)
        if pivots is not None:
            pivots.append((j, R, U))
        h = h * a
    return h, [v for r, v in A]


def deg(A):
    return max((v.degree() for u in A for v in u.values()), default=-1)


def fac(h):
    return sorted([str(f) for f, e in h.factor()[1]])


def arrpoly(A, m):
    arr = np.zeros((deg(A) + 1, len(A), m), np.float32)
    for i, r in enumerate(A):
        for j, u in r.items():
            arr[: len(u), i, j] = [int(a) for a in u]
    return arr


def to_poly(arr):
    a = np.array(arr, dtype=np.int32) % p
    return [
        {int(j): poly(*a[:, i, j]) for j in np.flatnonzero(b)}
        for i, b in enumerate(a.any(axis=0))
    ]


def jac(J, cur):
    return to_poly([(J @ v) % 31 for v in cur])


def product(X, Y):
    assert X.shape[-1] == Y.shape[1] and Y.shape[1] <= 450
    assert max(np.abs(X).max(), np.abs(Y).max()) <= 30 and p + 450 * 900 < 2**24
    out = np.zeros((len(X) + len(Y) - 1, X.shape[1], Y.shape[2]), np.float32)
    for i, u in enumerate(X):
        for j, v in enumerate(Y):
            out[i + j] = (out[i + j] + u @ v) % p
    return out


def projected(K, L, J, t, seed):
    rd = random.Random(seed)
    T = np.array([[rd.randrange(31) for j in range(t)] for i in K], dtype=np.float32)
    assert matrix(T).rank() == t
    B = (arrpoly(K, 126).transpose(0, 2, 1) @ T) % p
    Z = (J.reshape(-1, 126) @ B % p).reshape(len(B), len(J), 126, t)
    Z = Z.transpose(0, 1, 3, 2).reshape(len(B), -1, 126)
    C = product(Z, B).reshape(2 * len(B) - 1, len(J), t, t)
    assert np.array_equal(C, C.transpose(0, 1, 3, 2))
    Larr = arrpoly(L, len(J))
    Q = product(Larr, C.reshape(len(C), len(J), -1))
    E2 = list(cmb(range(t), 2))

    def fold(C):
        return np.stack(
            [C[:, :, t * i + j] * (1 if i == j else 2) % p for i, j in E2], axis=2
        )

    return B, Z, fold(C.reshape(len(C), len(J), -1)), fold(Q), E2


def times(D, E2, t):
    E3 = list(cmb(range(t), 3))
    return [
        {E3.index(tuple(sorted(E2[i] + (j,)))): v for i, v in d.items()}
        for d in D
        for j in range(t)
    ], E3


def popov(A):
    """Reduce equal leading positions by polynomial division."""
    B = {}
    for r in A:
        while r:
            d, j = max((v.degree(), j) for j, v in r.items())
            if j not in B:
                B[j] = d, r
                break
            e, w = B[j]
            if d < e:
                B[j] = d, r
                r, w, d, e = w, r, e, d
            r = add(one, r, -(r[j] // w[j]), w)
    return [w for d, w in B.values()]


def solve(pivots, Y, m):
    """Back substitution with a common denominator on the pivot equations."""
    num = [{} for i in range(m)]
    hh = one
    for j, r, u in reversed(pivots):
        rhs = {}
        for b, v in u.items():
            rhs = add(one, rhs, v, Y[b])
        rhs = add(hh, rhs, zero, {})
        for b, v in r.items():
            rhs = add(one, rhs, -v, num[b])
        for i, z in enumerate(num):
            if z:
                num[i] = add(r[j], z, zero, {})
        num[j] = rhs
        hh = hh * r[j]
    return hh, num


def cubic(K, L, J, t, seed, pivots):
    B, Z, Y, Q, E2 = projected(K, L, J, t, seed)
    D = to_poly(Q)
    n2 = len(E2)
    G = popov(D)
    E, E3 = times(G, E2, t)
    E = popov(E)
    if len(E) == len(E3):
        return herm(E, False)[0]
    h, U = solve(pivots, to_poly(Y), 126)
    M = product(Z, arrpoly(U, len(E2)))
    F = product(arrpoly(L, len(J)), M.reshape(len(M), len(J), -1))
    assert F.shape[2] == t * len(E2)
    R = np.zeros((len(F), len(L), len(E3)), np.float32)
    for a in range(t):
        for b, m in enumerate(E2):
            R[:, :, E3.index(tuple(sorted((a,) + m)))] += F[:, :, a * n2 + b]
    F = to_poly(R)
    e, V = herm(trans(E, len(E3)))
    assert len(V) == 1
    H = V[0]
    C = []
    for r, z in zip(D, F):
        f = sum((v * H[j] for j, v in z.items() if j in H), zero)
        if r or f:
            C.append(r | ({n2: f} if f else {}))
    C = popov(C)
    assert len(C) == len(G) + 1
    return e * herm(C, False)[0]


def curve(i):
    A = v(i, 0)
    B = v(i, 1)
    C = v(i, -1)
    return [A, ((B - C) * 16) % 31, ((B + C - 2 * A) * 16) % 31]


def packed(f):
    return [int(v) for v in f]


def line(J, i):
    pivots = []
    C = curve(i)
    assert all(
        np.array_equal(v(i, t), (C[0] + t * C[1] + (t * t % p) * C[2]) % p)
        for t in range(p)
    )
    A = jac(J, C)
    h, K = herm(trans(A, 126))
    g, L = herm(A, pivots=pivots)
    assert len(K) == [22, 20][i] and len(L) == len(J) - 126 + len(K)
    t = len(K) - 17
    tests = [cubic(K, L, J, t, seed, pivots) for seed in (15, 20)]
    bad = g * h * tests[0].gcd(tests[1])
    roots = sorted(int(r) for r, e in bad.roots())
    assert all(f.degree() == 1 for f, e in bad.factor()[1])
    points = {}
    for u in range(p + 1):
        x = v(i, u)
        M = mm(J, x)
        assert not mm(M, x).any()
        N, k = matrix(M).nullspace()
        special = (i, u) == (0, 30)
        bound = E.trial(J, arr(N)[:, :k], M, 17, 8, target=int(special))
        if special:
            assert bound["hilbert"] == [1, 10, 29, 9, 3, 1]
        else:
            assert bound["hilbert"][-1] == 0
        points[str(u) if u < p else "infty"] = dict(
            tangent=k,
            hilbert=bound["hilbert"],
            cut_sha256=sha256(json.dumps(bound, sort_keys=True).encode()).hexdigest(),
        )
    print("line", i, "exceptional parameters", roots, flush=True)
    return dict(
        tangent=len(K),
        kernel_degree=deg(K),
        left_degree=deg(L),
        pivot_products=[packed(h), packed(g)],
        cubic_tests=list(map(packed, tests)),
        exceptional=roots,
        points=points,
    )


def compute():
    _, model = Q.reconstruct()
    restrictions(model)
    full = E.raw(model)
    J = full[E.submat(full)].astype(np.float32)
    assert J.shape == (450, 126, 126)
    return dict(
        prime=p,
        lines=[line(J, i) for i in range(2)],
        full_sha256=sha256(full.tobytes()).hexdigest(),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: all geometric points on the two slope-two lines")
