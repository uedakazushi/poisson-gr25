#!/usr/bin/env python3
"""Test all 126 intrinsic Jacobi directions on the positive six-section.

After eliminating the image rows, multiply the lower order relations by
variables before using them at the next order. Hilbert function zero in
one degree bounds the dimension by Nakayama and the height theorem.
"""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement as comb
from math import prod
import json
import random

import numpy as np
import flint
import verify_fivefold_qstar_six_section as section

Q, S, p, n = section.Q, section.S, section.P, 126
CERTIFICATE = section.ROOT / "certificates" / "fivefold_qstar_six_rays.json"


def mm(A, B):
    assert A.shape[-1] <= n and np.abs(A).max() < p and np.abs(B).max() < p
    assert A.dtype == B.dtype == np.float32
    return (A @ B) % p


def raw(m):
    E = m["E"]
    jac = {}
    for i in range(n):
        for j in range(i, n):
            for k, a in Q.P.sparse_column(Q.P.linearized(E[i], E[j])).items():
                if k not in jac:
                    jac[k] = np.zeros((n, n), np.uint8)
                jac[k][i, j] = jac[k][j, i] = S.residue(a)
    return np.stack([jac[k] for k in sorted(jac)])


def recover(z, x):
    out = np.zeros(n, dtype=np.float32)
    out[125] = 1
    out[103] = 30
    for i, r in enumerate(z):
        out[i] = (
            int(out[i])
            + sum(
                a * prod(pow(t, int(e), p) for t, e in zip(x, k) if e)
                for k, a in r.items()
            )
        ) % p
    return out


def matrix(M):
    return flint.nmod_mat(np.asarray(M, dtype=np.int32).tolist(), p)


def arr(M):
    return np.array(M.tolist(), dtype=np.int32).astype(np.float32)


def rref(M):
    A, r = matrix(M).rref()
    return arr(A)[:r]


def unimod(A):
    # columns sparse dictionaries. find pivots unit times power of s covering at least 108
    r = 0
    orders = []
    while A:
        candidates = [
            (v.degree(), len(c), i, j)
            for i, c in enumerate(A)
            for j, v in c.items()
            if sum(bool(k) for k in v) == 1
        ]
        if not candidates:
            break
        deg, l, i, j = min(candidates)
        orders.append(deg)
        c = A.pop(i)
        piv = c.pop(j)
        c = {k: v * pow(int(piv[deg]), -1, p) for k, v in c.items()}
        shift = flint.nmod_poly([0] * deg + [1], p)
        for a in A:
            if j not in a:
                continue
            val = a.pop(j)
            for h in a:
                a[h] = a[h] * shift
            for h, u in c.items():
                t = a.get(h, 0) - u * val
                if t:
                    a[h] = t
                elif h in a:
                    del a[h]
        r += 1
    assert r >= 108
    return orders


def curve(J, z):
    f = np.stack([recover(z, x) for x in map(section.curve, range(4))])
    assert np.all((f[2:] - 2 * f[1:-1] + f[:-2]) % p == 0)
    assert all(not mm(mm(J, a), a).any() for a in f[:3])
    M = mm(J, np.array([f[0], f[1] - f[0]]).T)
    A = [{} for i in range(n)]
    for i, j in zip(*M.any(axis=-1).nonzero()):
        A[j][i] = flint.nmod_poly(M[i, j].astype(int).tolist(), p)
    return unimod(A)


def proj(A):
    piv = lambda m: np.argmax(rref(m) != 0, axis=1)
    cols = piv(A)
    rows = piv(A[:, cols].T)
    return cols, rows, arr(matrix(A[rows][:, cols]).inv())


def mons(t, d):
    return [sum(1 << (4 * i) for i in j) for j in comb(range(t), d)]


def local_cut(J, K, A, H):
    d, seed = 18, 15
    k = K.shape[1]
    t = k - d
    rng = random.Random(seed)
    T = np.asarray(
        [[rng.randrange(p) for i in range(t)] for j in range(k)], dtype=np.float32
    )
    I = mm(K, T)
    assert matrix(I).rank() == t
    assert not mm(A, I).any()
    cols, rows, inv = proj(A)
    assert len(cols) == n - k
    prods = {1: I}
    ms = {j: mons(t, j) for j in range(1, H + 1)}
    X = []
    RR = np.zeros((0, 0), np.float32)
    out = [1, t]
    for h in range(2, H + 1):
        idx = {m: i for i, m in enumerate(ms[h])}
        mat = np.zeros((len(J), len(idx)), np.float32)
        for i in range(1, h // 2 + 1):
            j = h - i
            temp = mm(J, prods[i])
            for r in range(len(ms[i])):
                block = mm(temp[:, :, r].copy(), prods[j])
                mat[:, [idx[m + ms[i][r]] for m in ms[j]]] += block * (
                    16 if i == j else 1
                )
        assert np.abs(mat).max() <= 44 * 30 * 16
        mat %= p
        U = np.zeros((n, len(idx)), np.float32)
        U[cols, :] = mm(-inv, mat[rows, :])
        prods[h] = U
        V = (mat + mm(A, U)) % p
        assert not V[rows].any()
        old = len(X)
        X.extend(ms[h])
        ids = {m: i for i, m in enumerate(X)}
        lines = []
        for a in ms[1]:
            extra = np.zeros((len(RR), len(X)), np.float32)
            extra[:, [ids[m + a] for m in X[:old]]] = RR
            lines.append(extra)
        if h == 2:
            fullV = V
        else:
            fullV = np.hstack((fullV, V))
        lines.append(fullV)
        pp, RR = S.rr(np.vstack(lines))
        out.append(len(X) - len(pp) - sum(out[2:]))
        if out[-1] == 0:
            break
    return dict(
        hilbert=out,
        columns=cols.tolist(),
        rows=rows.tolist(),
        first=I.T.astype(int).tolist(),
    )


def compute():
    model = section.reconstruct()
    J = raw(model).astype(np.float32)
    assert J.shape == (1542, n, n)
    coeff = [
        {
            tuple(map(int, k)): S.residue(a)
            for k, a in model["coefficients"][i].to_dict().items()
        }
        for i in range(n)
    ]
    assert all(sum(d * e for d, e in zip(section.D, k)) <= 4 for r in coeff for k in r)
    orders = curve(J, coeff)
    data = []
    cuts = {
        0: [1, 8, 24, 14, 0],
        1: [1, 8, 19, 3, 0],
        2: [1, 8, 19, 3, 0],
        9: [1, 3, 2, 0],
    }
    kernels = [26, 26, 26, 16, 16, 16, 16, 17, 15, 21]
    for i, x in enumerate(section.POINTS + [section.curve(0)]):
        f = recover(coeff, x)
        A = mm(J, f)
        assert not mm(A, f).any()
        K, k = matrix(A).nullspace()
        assert k == kernels[i]
        result = dict(tangent=k, Euler={j: int(c) for j, c in enumerate(f) if c})
        if i in cuts:
            B = local_cut(J, arr(K)[:, :k], A, len(cuts[i]) - 1)
            assert B["hilbert"] == cuts[i], B["hilbert"]
            result.update(B)
        data.append(result)
        print(i, k, result.get("hilbert"), flush=True)
    return dict(
        prime=p,
        jacobi_shape=list(J.shape),
        laurent_orders=orders,
        rays=data,
        source=sha256(Q.CERTIFICATE.read_bytes()).hexdigest(),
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
    print(
        "PASS: all geometric points on the linear section have full local dimension at most 18."
    )
