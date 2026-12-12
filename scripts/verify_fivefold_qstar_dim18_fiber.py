#!/usr/bin/env python3
"""Separate dimension 18 on the six-section and test multiplicity one at t=0."""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from argparse import ArgumentParser
from hashlib import sha256
import json
import random

import flint
import numpy as np
import verify_fivefold_qstar_extremes as E
import verify_fivefold_qstar_five_section as five
from verify_fivefold_qstar_six_rays import S, p, n, raw, mm, matrix, arr, proj
from verify_fivefold_qstar_six_rays import recover, section, unimod, mons

CERTIFICATE = E.CERTIFICATE.with_name("fivefold_qstar_dim18_fiber.json")


def curve_rank(J, coeff):
    # Only weight-two parameters vary, so the weight bound four implies
    # degree at most two in t. Check affinity and Jacobi by interpolation.
    f = np.stack([recover(coeff, section.curve(i)) for i in range(3)])
    assert not ((f[2] - 2 * f[1] + f[0]) % p).any()
    assert all(not mm(mm(J, a), a).any() for a in f)
    M = mm(J, np.stack((f[0], f[1] - f[0])).T)
    cols = [{} for j in range(n)]
    for i, j in zip(*M.any(axis=-1).nonzero()):
        cols[j][int(i)] = flint.nmod_poly(M[i, j].astype(int).tolist(), p)
    # unimod works in place, deleting pivot columns and pivot rows.
    orders = unimod(cols)
    assert len(orders) == 108 and len(cols) == 18
    g = flint.nmod_poly([], p)
    witnesses = []
    for j, col in enumerate(cols):
        for i in sorted(col):
            a = col[i]
            h = g.gcd(a)
            if h != g:
                witnesses.append(dict(row=i, column=j, entry=list(map(int, a))))
                g = h
    assert g == flint.nmod_poly([1], p)
    return dict(orders=orders, gcd_witnesses=witnesses)


def cubic_cut(J, A, d):
    """Use three or four tangent variables, eliminating the others through degree three."""
    K, k = matrix(A).nullspace()
    t = k - d
    assert t in (3, 4)
    rng = random.Random(15)
    T = np.asarray([[rng.randrange(p) for i in range(t)] for j in range(k)], np.float32)
    I = mm(arr(K)[:, :k], T)
    assert matrix(I).rank() == t and not mm(A, I).any()
    cols, rows, inv = proj(A)
    assert len(cols) == A.shape[1] - k
    x, xx, xxx = [mons(t, j) for j in (1, 2, 3)]
    quadrics = np.zeros((len(A), len(xx)), np.float32)
    JI = mm(J, I)
    for i, a in enumerate(x):
        sub = mm(JI[:, :, i].copy(), I)
        quadrics[:, [xx.index(a + b) for b in x]] += 16 * sub
    quadrics %= p
    U = np.zeros((A.shape[1], len(xx)), np.float32)
    U[cols] = mm(-inv, quadrics[rows])
    V = (quadrics + mm(A, U)) % p
    assert not V[rows].any()
    cubics = np.zeros((len(A), len(xxx)), np.float32)
    products = []
    for i, a in enumerate(x):
        ids = [xxx.index(a + b) for b in xx]
        cubics[:, ids] += mm(JI[:, :, i].copy(), U)
        prod = np.zeros_like(cubics)
        prod[:, ids] = V
        products.append(prod)
    cubics %= p
    W = (cubics + mm(A[:, cols], mm(-inv, cubics[rows]))) % p
    assert not W[rows].any()
    relations = np.hstack((V, W))
    multiples = np.pad(np.vstack(products), ((0, 0), (len(xx), 0)))
    r2 = matrix(V).rank()
    r3 = matrix(np.vstack((relations, multiples))).rank()
    hilbert = [1, t, len(xx) - r2, len(xxx) - (r3 - r2)]
    print(A.shape[1], d, k, hilbert, flush=True)
    assert hilbert == ([1, 4, 6, 1] if t == 4 else [1, 3, 3, 1])
    return dict(
        ambient=A.shape[1],
        cuts=d,
        tangent=k,
        hilbert=hilbert,
        ranks=[r2, r3],
        columns=cols.tolist(),
        rows=rows.tolist(),
        first=I.T.astype(int).tolist(),
    )


def at_zero(model, J, A, f):
    assert {i: v for i, v in enumerate(section.curve(0)) if v} == {
        0: 1,
        3: 2,
        9: 5,
        22: (-2 * 5) % p,
    }
    q = np.zeros(n, np.float32)
    q[[125, 103]] = [1, p - 1]
    assert np.array_equal(
        f,
        (
            q
            + np.array(
                [
                    {29: 1, 55: 2, 88: 5, 15: -50, 19: -10, 52: -10, 26: -14}.get(i, 0)
                    for i in range(n)
                ]
            )
        )
        % p,
    )
    positive = [i for i in range(n) if model["weights"][i] > 0]
    directions = (
        [{i: 1} for i in model["derivative"].selected] + model["N1"] + model["N2"]
    )
    U = np.zeros((n, len(directions)), np.float32)
    for j, col in enumerate(directions):
        for i, v in col.items():
            assert i in positive
            U[i, j] = S.residue(v)
    assert len(positive) == 116 and U.shape[1] == 113
    assert matrix(U).rank() == matrix(np.column_stack((U, (f - q) % p))).rank() == 113
    reduced = mm(mm(J, U).transpose(0, 2, 1), U)
    return [
        cubic_cut(J, A, 17),
        cubic_cut(J[:, positive][:, :, positive], A[:, positive], 9),
        cubic_cut(reduced, mm(A, U), 6),
    ]


def compute():
    model = section.reconstruct()
    full = raw(model)
    assert full.shape == (1542, n, n)
    indices = E.submat(full)
    assert len(indices) == 450
    J = full[indices].astype(np.float32)
    coeff = [
        {
            tuple(map(int, k)): S.residue(v)
            for k, v in model["coefficients"][i].to_dict().items()
        }
        for i in range(n)
    ]
    assert all(sum(d * e for d, e in zip(section.D, k)) <= 4 for r in coeff for k in r)
    for equations in model["equations"].values():
        for polynomial in equations:
            for v in polynomial.to_dict().values():
                S.residue(v)  # integral at 31 before changing the base DVR
    curve = curve_rank(J, coeff)
    print(curve["gcd_witnesses"], flush=True)
    rays = []
    for i, x in enumerate(section.POINTS + [section.curve(0)]):
        f = recover(coeff, x)
        A = mm(J, f)
        assert not mm(A, f).any()
        K, k = matrix(A).nullspace()
        assert k == [26, 26, 26, 16, 16, 16, 16, 17, 15, 21][i]
        data = dict(tangent=k, Euler={j: int(v) for j, v in enumerate(f) if v})
        if i < 3:
            data.update(E.trial(J, arr(K)[:, :k], A, d=17, H=8))
            expected = [1, 9, 33, 47, 21, 0] if i == 0 else [1, 9, 28, 24, 5, 0]
            assert data["hilbert"] == expected and data["length"] <= 111
            print("ABC"[i], expected, flush=True)
        if i == 9:
            data["slices"] = at_zero(model, J, A, f)
        rays.append(data)
    # Membership of the first curve of the five-section in the closed
    # seven-graph is checked on a chart by degree-two interpolation.
    for a, b in [(0, 1), (1, 1), (2, 1), (1, 0)]:
        x = five.ray(a, b, 0, 0)
        assert x[4] == (-x[16]) % p and x[11] == x[15] and x[12] == 2 * x[16] % p
        assert x[22] == -x[3] * x[9] % p
        assert all(
            not v or i in (0, 1, 2, 3, 4, 9, 11, 12, 15, 16, 22)
            for i, v in enumerate(x)
        )
    F = np.stack([recover(coeff, five.curve(2, s)) for s in range(5)])
    V = flint.nmod_mat([[pow(s, j, 31) for j in range(5)] for s in range(5)], 31)
    U = arr(V.inv() * matrix(F))
    diagonal = five.smith(mm(J, U.T), limit=109)
    assert len(diagonal) == 109 and all(len(v) == 1 and v[0] for v in diagonal)
    exc = recover(coeff, five.curve(1, 8))
    A = mm(J, exc)
    assert not mm(A, exc).any() and matrix(A).rank() == 106
    return dict(
        second_curve_109=diagonal,
        five_exceptional=cubic_cut(J, A, 17),
        prime=p,
        full_sha256=sha256(full.tobytes()).hexdigest(),
        rows=indices,
        curve=curve,
        rays=rays,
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
    print("PASS: dimension 18 forces t=0, with multiplicity one in three slices")
