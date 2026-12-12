#!/usr/bin/env python3
"""Full 18-cuts at extremal rays on the fivefold, by lifting multiplication tables."""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
from argparse import ArgumentParser
from hashlib import sha256
import json
import random
import numpy as np
import verify_fivefold_qstar_six_rays as rays
from verify_fivefold_qstar_six_rays import Q, S, p, n, raw, mm, matrix, arr, proj
import sympy as sym
import verify_intrinsic_orbit_action as action

CERTIFICATE = rays.CERTIFICATE.with_name("fivefold_qstar_extremes.json")
AXES = {5: 67, 7: 70, 17: 113, 18: 115}


def basic():
    E, d, q, der, N1, N2 = Q.local_basis()
    T = action.lie_action(5, sym.diag(1, -1, 0, -1, 1))
    assert T.is_diagonal() and T[103, 103] == T[125, 125] == 0
    for j, r in enumerate(N1 + N2):
        assert all(T[i, i] == S.W[j] for i in r)
    assert all(abs(T[i, i]) <= 4 for i in range(126))
    for j in [5, 17, 7, 18]:
        assert N1[j] == {AXES[j]: 1}
    zz = (1 + sym.I) / sym.sqrt(2)
    B = sym.Matrix([[0, 1], [1, 0]])
    W = sym.diag(zz * B, -zz, B / zz)
    for i in [103, 125, 113, 115]:
        assert action.pullback(5, W, {i: 1}) == (
            {i: 1} if i in [103, 125] else {67 if i == 113 else 70: sym.I}
        )
    J = raw({"E": E})
    assert J.shape == (1542, n, n)
    return J


def submat(J):
    basis = {}
    sums = J.sum(axis=(1, 2))
    for i in sorted(range(len(J)), key=lambda i: (sums[i], i)):
        d = {int(j): int(J[i].flat[j]) for j in np.flatnonzero(J[i])}
        while d:
            k = min(d)
            if k not in basis:
                a = pow(d[k], -1, 31)
                basis[k] = i, {j: b * a % 31 for j, b in d.items()}
                break
            a = d[k]
            for j, b in basis[k][1].items():
                t = (d.get(j, 0) - a * b) % 31
                if t:
                    d[j] = t
                elif j in d:
                    del d[j]
    return sorted(int(i) for i, w in basis.values())


red = S.res


def dot(x, y):
    return red(S.dot(x, y))


def order(m):
    return (sum((m >> k) & 15 for k in range(0, m.bit_length(), 4)), m)


def border(B, R):
    t, r, _ = R.shape
    v = [1 << (4 * i) for i in range(t)]
    ids = {m: i for i, m in enumerate(B)}
    E = {}
    for i, x in enumerate(v):
        for j, b in enumerate(B):
            if x + b not in ids:
                E.setdefault(x + b, []).append((i, j))
    cand = {}
    other = {}
    for m in sorted(E, key=order):
        possible = [
            (i, m - x) for i, x in enumerate(v) if (m & (15 * x)) and (m - x) not in ids
        ]
        if possible:
            other[m] = possible[0]
        else:
            cand[m] = len(cand)

    Z = np.zeros((t, r, len(cand)), np.float32)
    for m in sorted(E, key=order, reverse=True):
        if m in cand:
            for i, j in E[m]:
                Z[i, j, cand[m]] = 1
        else:
            i, a = other[m]
            k, l = E[a][0]
            s = R[k, l]
            q = np.flatnonzero(s)
            if not len(q):
                continue
            assert order(a) < order(B[q[0]])
            row = dot(s[None, q], Z[i, q])[0]
            for k, l in E[m]:
                Z[k, l] = row
    return list(cand), Z


def commutators(R, Z, start=0, stop=None):
    t, r, c = Z.shape
    rel = []
    masks = [np.flatnonzero(m.any(axis=0)) for m in R]
    rows = [m[:, q] for m, q in zip(R, masks)]
    for i in range(start, t if stop is None else stop):
        for j in range(i):
            delta = red(S.dot(rows[i], Z[j, masks[i]]) - S.dot(rows[j], Z[i, masks[j]]))
            active = delta.any(axis=1)
            if any(active):
                rel.append(delta[active])
    return np.vstack(rel) if rel else np.empty((0, c), np.float32)


def subquot(A):
    pvt, M = S.rr(A)
    occupied = set(pvt)
    free = [i for i in range(A.shape[1]) if i not in occupied]
    return free, pvt, M[:, free]


def project(X, free, pvt, M):
    if not pvt:
        return X
    part = X.reshape(-1, X.shape[-1])
    return S.sub(part[:, free], part[:, pvt], M).reshape(X.shape[:-1] + (len(free),))


def nonlinear(J, B, R, Z, L):
    t, r, c = Z.shape
    if not c:
        return np.empty((len(J), 0), np.float32)
    # product g_i * b, and its component in the kernel
    D = {m: i for i, m in enumerate(B)}
    V = {1 << (4 * i): i for i in range(t)}
    parents = [[] for _ in B]
    for l, b in enumerate(B[1:], 1):
        i = next(x for x in V if x * 15 & b)
        parents[D[b - i]].append((l, V[i]))
    mat = np.zeros((126, 126 * c), np.float32)
    X = []
    idx = []

    def flush():
        if X:
            mat[:] = red(mat + S.dot(L[:, idx], np.vstack(X)))
            X.clear()
            idx.clear()

    def step(k, F):
        q = np.flatnonzero(F.any(axis=0))
        if len(q) == 0:
            return
        for l, i in parents[k]:
            C = dot(F[:, q], Z[i, q])
            if C.any():
                X.append(C.reshape(-1))
                idx.append(l)
                if len(idx) >= 50:
                    flush()
            if parents[l]:
                step(l, dot(F[:, q], R[i, q]))

    step(0, L)
    flush()
    mat = mat.reshape(126, 126, c)
    assert np.array_equal(mat, mat.transpose(1, 0, 2))
    return red(16 * dot(J.reshape(len(J), -1), mat.reshape(-1, c)))


def lift(J, A, index, B, R, L, h, steps, batches=()):
    cols, rows, inv = index
    cand, Z = border(B, R)
    steps.append(dict(degree=h, old=len(B), candidates=len(cand)))
    start = 0
    for stop in (*batches, len(R)):
        assert start < stop <= len(R)
        C = commutators(R, Z, start, stop)
        free, piv, M = subquot(C)
        if batches:
            steps[-1].setdefault("batches", []).append([stop, len(C), len(free)])
        else:
            steps[-1]["commutation_rows"] = len(C)
        del C
        Z = project(Z, free, piv, M)
        cand = [cand[i] for i in free]
        steps[-1]["after_commutation"] = len(free)
        if not cand:
            return
        start = stop
    N = nonlinear(J, B, R, Z, L)
    U = np.zeros((n, len(cand)), np.float32)
    U[cols] = dot(-inv, N[rows])
    C = red(N + dot(A, U))
    free, piv, M = subquot(C)
    new = [cand[i] for i in free]
    steps[-1]["new"] = len(new)
    assert all(order(m)[0] == h for m in new)
    if not new:
        return
    Z = project(Z, free, piv, M)
    U = project(U, free, piv, M)
    L = np.hstack((L, U))
    B = B + new
    R = np.pad(np.dstack((R, Z)), ((0, 0), (0, len(new)), (0, 0)))
    return B, R, L


def trial(J, K, A, d=18, H=11, seed=15, batches=(), target=0, last=None):
    k = K.shape[1]
    t = k - d
    rng = random.Random(seed)
    T = np.asarray(
        [[rng.randrange(p) for i in range(t)] for j in range(k)], dtype=np.float32
    )
    I = mm(K, T)
    assert matrix(I).rank() == t and not mm(A, I).any()
    index = proj(A)
    B = [0] + [1 << (4 * i) for i in range(t)]
    R = np.zeros((t, t + 1, t + 1), np.float32)
    R[:, 0, 1:] = np.eye(t)
    L = np.pad(I, ((0, 0), (1, 0)))
    hs = [1, t]
    steps = []
    assert len(index[0]) == n - k and 2 <= H < 16
    for h in range(2, H + 1):
        old = len(B)
        state = lift(J, A, index, B, R, L, h, steps, batches)
        if state is None:
            hs.append(0)
            break
        B, R, L = state
        hs.append(len(B) - old)
        if batches:
            print(t, h, hs[-1], flush=True)
        if hs[-1] <= target and (last is None or h == H):
            break
    assert hs[-1] <= target
    if last is not None:
        assert hs[-1] > 0
        last.append(R[:, -sum(hs[-2:]) : -hs[-1], -hs[-1] :].astype(int).tolist())
    return dict(
        tangent=k,
        hilbert=hs,
        length=sum(hs),
        steps=steps,
        columns=index[0].tolist(),
        rows=index[1].tolist(),
        first=I.T.astype(int).tolist(),
    )


def compute():
    full = basic()
    indices = submat(full)
    assert len(indices) == 450
    J = full[indices].astype(np.float32)
    bounds = {}
    for i, k in [(18, 32), (17, 33)]:
        x = np.zeros(n, np.float32)
        x[[125, 103, AXES[i]]] = [1, p - 1, 1]
        A = mm(J, x)
        assert not mm(A, x).any()
        K, dim = matrix(A).nullspace()
        assert dim == k
        K = arr(K)[:, :k]
        data = trial(J, K, A)
        low = rays.local_cut(J, K, A, 3)
        assert data["first"] == low["first"] and data["hilbert"][:4] == low["hilbert"]
        print(i, data["hilbert"], data["length"], flush=True)
        bounds[i] = data
    return dict(
        prime=p,
        characters=S.W,
        axes=AXES,
        rows=indices,
        full_sha256=sha256(full.tobytes()).hexdigest(),
        bounds=bounds,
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
    print("PASS: full 18-cuts on the extremal character rays")
