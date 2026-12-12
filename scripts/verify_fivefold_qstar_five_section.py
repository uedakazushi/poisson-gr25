#!/usr/bin/env python3
"""Five hyperplanes after the four extremal directions are excluded."""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
from argparse import ArgumentParser
from hashlib import sha256
from math import prod
import json
import numpy as np
import flint
import verify_fivefold_qstar_extremes as E
from verify_fivefold_qstar_six_rays import (
    mm,
    arr,
    matrix,
    recover,
    local_cut,
    raw,
    section,
)

S, Q, p = section.S, section.Q, 31
CERTIFICATE = E.CERTIFICATE.with_name("fivefold_qstar_five_section.json")
FORMS = {
    5: {},
    7: {},
    17: {},
    18: {},
    14: {
        3: 1,
        21: 8,
        15: 7,
        2: 4,
        13: 13,
        16: 11,
        19: 7,
        4: 5,
        8: 13,
        20: 7,
        6: 25,
        0: 28,
        10: 21,
    },
    1: {
        3: 12,
        21: 18,
        15: 10,
        2: 25,
        13: 13,
        16: 6,
        19: 4,
        4: 15,
        8: 29,
        20: 23,
        6: 17,
        0: 20,
        10: 22,
    },
    9: {
        3: 30,
        21: 23,
        15: 4,
        2: 13,
        13: 19,
        16: 18,
        19: 16,
        4: 30,
        8: 25,
        20: 4,
        6: 20,
        0: 29,
        10: 15,
    },
    11: {
        3: 3,
        21: 5,
        15: 24,
        2: 18,
        13: 13,
        16: 26,
        19: 8,
        4: 6,
        8: 15,
        20: 24,
        6: 17,
        0: 2,
        10: 26,
    },
    12: {
        3: 21,
        21: 15,
        15: 21,
        2: 13,
        13: 21,
        16: 24,
        19: 12,
        4: 29,
        8: 19,
        20: 25,
        6: 15,
        0: 30,
        10: 3,
    },
}
INDS = [i for i in range(29) if i not in FORMS]


def cut(model):
    ctx = flint.nmod_mpoly_ctx.get(Q.NAMES, modulus=p)
    forms = list(ctx.gens())
    assert set(i for i in FORMS if not FORMS[i]) == set(E.AXES)
    assert len(FORMS) == 9
    for i, row in FORMS.items():
        assert i < 22 and all(j in INDS and j < 22 for j in row)
        forms[i] = sum((a * forms[j] for j, a in row.items()), ctx.constant(0))
    fs = []
    for d in range(2, 6):
        for f in model["equations"][d]:
            poly = ctx.from_dict({m: S.residue(a) for m, a in f.to_dict().items()})
            vals = poly.compose(*forms).to_dict()
            assert all(
                sum(a * b for a, b in zip(S.D, m)) == d and all(not m[i] for i in FORMS)
                for m in vals
            )
            if not vals:
                continue
            g = {
                sum(int(m[i]) << (4 * j) for j, i in enumerate(INDS)): int(a)
                for m, a in vals.items()
            }
            assert len(g) == len(vals)
            fs.append((d, 0, g))
    assert len(fs) == 135
    q = S.Quot(1, [0] * len(INDS), [S.D[i] for i in INDS], fs)
    for h, bound in enumerate([13, 93, 432, 1304, 1770, 15, 15, 18], 1):
        q.step(h, 0)
        print("weight", h, q.records[-1]["remaining"], flush=True)
        assert q.records[-1]["remaining"] == bound
        if h <= 6:
            q.data.pop((h - 2, 0), None)
    return q


def support(q):
    def mul(i, h):
        j = INDS.index(i)
        B, idx, M = q.data[h + q.d[j], 0]
        eye = np.eye(len(B), dtype=np.int32)
        return np.array(
            [
                M[idx[m]] if m in idx else eye[B.index(m)]
                for m in [b + q.var[j] for b in q.data[h, 0][0]]
            ],
            dtype=np.int32,
        )

    X = {i: mul(i, 6) for i in INDS if i < 22}
    Y = [mul(i, 6) for i in range(22, 29)]

    def z(i, j):
        return (X[i] @ mul(j, 7)) % p

    def check(*args):
        for v in args:
            assert not (v % p).any()

    check(
        X[8],
        X[21],
        X[6] - 15 * X[10] - 14 * X[19] + 7 * X[20],
        X[4] - 3 * X[13] + X[16],
        X[3]
        - 12 * X[10]
        + 9 * X[13]
        - 15 * X[15]
        + 15 * X[16]
        + 8 * X[19]
        + 14 * X[20],
        X[2] + 10 * X[10] + 12 * X[13] + 14 * X[15] + X[16] - 8 * X[19] + 13 * X[20],
        X[0] - 9 * X[10] - 11 * X[13] + X[15] - 6 * X[16] - 3 * X[19] - 15 * X[20],
    )
    check(
        z(13, 13),
        z(10, 0),
        z(10, 10) + 10 * z(10, 3),
        z(10, 20) + 15 * z(10, 3),
        z(20, 10) + 5 * z(20, 0),
        z(20, 20) + 28 * z(20, 0),
    )
    check(
        Y[1],
        Y[6],
        Y[5] + 12 * z(19, 19) - 10 * z(20, 20),
        Y[4] + 7 * z(20, 20) + 14 * Y[5],
    )

    def twice(i, j):
        return z(i, j) - z(j, i)

    errors = [z(10, 3), z(20, 0)] + [twice(i, j) for i in X for j in X if i < j]
    r = matrix(np.stack([v.ravel() for v in errors])).rank()
    errors += [z(19, 15) - 5 * z(19, 19), z(19, 16) + 3 * z(19, 19)]
    assert matrix(np.stack([v.ravel() for v in errors])).rank() == r
    return r


def residual(q, second):
    R = flint.nmod_mpoly_ctx.get(("a", "b", "u", "z", "v", "w"), modulus=31)
    a, b, u, z, v, w = R.gens()
    if second:
        a, b = 5 * u, -3 * u
        tests = [u * z - 2 * u * v - 11 * u * w, u**3 - 11 * u * w]
        variables = [u]
    else:
        u = R.constant(0)
        f = a * a - 9 * a * b + 8 * b * b - 12 * z
        tests = [
            a * w,
            b * w,
            (a + 2 * b) * v,
            b * f - 2 * b * v,
            a * f + 6 * b * v,
            b * b * v,
        ]
        variables = [a, b]
    zero = R.constant(0)
    xs = [
        -a + 6 * b + 3 * u,
        -14 * a - b + 8 * u,
        15 * a - 15 * b - 8 * u,
        -b,
        14 * u,
        zero,
        zero,
        zero,
        a,
        b,
        u,
        zero,
        zero,
        z,
        zero,
        v,
        w,
        168 * u * u,
        -12 * u * u,
        zero,
    ]
    assert INDS == [
        0,
        2,
        3,
        4,
        6,
        8,
        10,
        13,
        15,
        16,
        19,
        20,
        21,
        22,
        23,
        24,
        25,
        26,
        27,
        28,
    ]
    # Only weights 3 and 4 are needed.
    images = {}
    fs = []
    for d, t, g in q.fs:
        if d > 4:
            continue
        f = zero
        for m, c in g.items():
            if m not in images:
                images[m] = prod(
                    xs[j] ** ((m >> (4 * j)) & 15)
                    for j in range(len(xs))
                    if (m >> (4 * j)) & 15
                )
            f = f + c * images[m]
        if f:
            assert d >= 3
            fs.append(f)
            if d == 3:
                fs.extend(f * x for x in variables)
    tables = [f.to_dict() for f in fs + tests]
    mons = sorted(set().union(*tables))
    A = [[int(f.get(m, 0)) for m in mons] for f in tables]
    r = flint.nmod_mat(A, 31).rank()
    assert r == flint.nmod_mat(A[: len(fs)], 31).rank()
    return [len(fs), len(mons), r]


def ray(a, b, u, c):
    x = [0] * 29
    x[15], x[16], x[19] = a, b, u
    x[6] = 14 * u
    x[4] = -b
    x[3] = 15 * a - 15 * b - 8 * u
    x[2] = -14 * a - b + 8 * u
    x[0] = -a + 6 * b + 3 * u
    x[24] = c
    x[25] = 17 * u * u
    x[27] = -12 * u * u
    x[26] = -14 * x[27]
    x[22] = 2 * c + u * u + 13 * (a * a - 9 * a * b + 8 * b * b) * (1 - u)
    for j, form in FORMS.items():
        x[j] = sum(v * x[k] for k, v in form.items()) % 31
    return [v % 31 for v in x]


def curve(i, s):
    return (
        ray(s, 1, 0, 0) if i == 1 else ray(5, -3, 1, s) if i == 2 else ray(1, 0, 0, 0)
    )


def smith(M, limit=108):
    # Reduce one column at a time. All operations unimodular.
    A = [{} for _ in range(126)]
    for i, j in zip(*M.any(axis=-1).nonzero()):
        A[j][i] = flint.nmod_poly(M[i, j].astype(int).tolist(), 31)
    ds = []
    while len(ds) < limit:
        _, _, i, j = min(
            (v.degree(), len(c), i, j) for i, c in enumerate(A) for j, v in c.items()
        )
        v = A[i][j]
        for h in range(len(A)):
            if h == i or j not in A[h]:
                continue
            r = A[h][j] // v
            if r:
                for key, w in A[i].items():
                    a = A[h].get(key, 0) - r * w
                    if a:
                        A[h][key] = a
                    elif key in A[h]:
                        del A[h][key]
        if any(j in c for h, c in enumerate(A) if h != i):
            continue
        if v.degree() and any(w % v for w in A[i].values()):
            key = next(key for key, w in A[i].items() if w % v)
            A[i][key] %= v
            continue
        A.pop(i)
        ds.append(v)
    return [list(map(int, v.coeffs())) for v in ds]


def check_curves(full, z):
    J = full[E.submat(full)].astype(np.float32)
    assert len(J) == 450
    assert all(sum(d * e for d, e in zip(S.D, k)) <= 4 for r in z for k in r)
    diagonals = []
    for i in [1, 2]:
        F = np.stack([recover(z, curve(i, s)) for s in range(5)])
        V = flint.nmod_mat([[pow(s, j, 31) for j in range(5)] for s in range(5)], 31)
        U = arr(V.inv() * matrix(F))
        M = mm(J, U.T)
        ds = smith(M)
        print("diagonal", i, [v for v in ds if len(v) > 1], flush=True)
        for v in ds:
            for w, k in flint.nmod_poly(v, p).factor()[1]:
                assert i == 1 and list(map(int, w.coeffs())) == [23, 1]
        diagonals.append(ds)
    for i, s in [(0, 0), (1, 8)]:
        f = recover(z, curve(i, s))
        A = mm(J, f)
        assert not mm(A, f).any()
        K, k = matrix(A).nullspace()
        if not i:
            assert k == 18
        else:
            assert k == 20
            extra = local_cut(J, arr(K)[:, :k], A, 2)
            assert extra["hilbert"] == [1, 2, 0]
    return dict(diagonals=diagonals, infinity=18, exceptional=extra)


def compute():
    model = section.reconstruct()
    assert S.DTYPE == np.float32 and (p - 1) ** 2 * 18000 + p - 1 < 2**24
    assert sum(len(model["equations"][d]) for d in range(2, 6)) == 137
    full = raw(model)
    assert full.shape == (1542, 126, 126)
    coeff = [
        {
            tuple(map(int, k)): S.residue(a)
            for k, a in model["coefficients"][i].to_dict().items()
        }
        for i in range(126)
    ]
    curves = check_curves(full, coeff)
    q = cut(model)
    r = support(q)
    assert r == 1
    residual_ranks = [residual(q, t) for t in [False, True]]
    assert residual_ranks == [[76, 30, 16], [93, 14, 6]]
    return dict(
        prime=p,
        forms=FORMS,
        source=sha256(Q.CERTIFICATE.read_bytes()).hexdigest(),
        full_sha256=sha256(full.tobytes()).hexdigest(),
        records=q.records,
        auxiliary_rank=r,
        residual=residual_ranks,
        curves=curves,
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
    print("PASS: no point of the five-section survives the full local length test.")
