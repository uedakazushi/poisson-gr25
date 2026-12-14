#!/usr/bin/env python3
"""Vertical Jacobian on both seven-dimensional graphs and on five boundaries."""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from argparse import ArgumentParser
from hashlib import sha256
import json
import flint
import numpy as np
from fivefold_vertical_jacobian import augmented
from verify_fivefold_qstar_thirteen import graph
from verify_fivefold_qstar_rank_one import restore
from verify_fivefold_qstar_five_section import Q, S, mm, matrix, arr, section, smith
from verify_fivefold_qstar_six_rays import proj

FILE = Q.CERTIFICATE.with_name("fivefold_qstar_pf_seven.json")
A = (11, 2, 1, 26, 30, 30)
B = (26, 10, 29, 3, 1, 17)
ctx = flint.nmod_mpoly_ctx.get(("x", "y", "t"), 31)
x, y, t = ctx.gens()
SAMPLES = [(0, 0, 1, 0), (1, 6, 5, 6), (0, 1, 1, 1), (1, 11, 0, 11), (1, 16, 0, 16)]


def omega(a, b, c, d, e, u, v):
    z = [0 * a] * 29
    z[0], z[1], z[2], z[3], z[9], z[15], z[16] = a, b, c, d, e, u, v
    z[4], z[11], z[12], z[22] = -v, u, 2 * v, -d * e
    return z


def lines(model, J):
    A = (21, 6, 8, 9, 24, 21)
    B = (14, 12, 18, 9, 18, 3)
    X, Y = flint.fmpq_mpoly_ctx.get(("x", "y")).gens()
    a, b, c, d, e, v = [l * X + m * Y for l, m in zip(A, B, strict=True)]
    records = []
    for z in (omega(a, b, c, d, e, b, v), omega(a, b, -v, d, e, c, v)):
        cols = np.zeros((126, 5), np.float32)
        top = np.zeros(126, np.float32)
        for j, p in restore(model, z).items():
            assert p.total_degree() <= 4
            top[j] = S.residue(p(0, 1))
            for (i, k), h in p.to_dict().items():
                cols[j, int(k)] = (int(cols[j, int(k)]) + S.residue(h)) % 31
        assert matrix(mm(J, top)).rank() == 108
        pivots = smith(mm(J, cols), 108)
        assert len(pivots) == 108 and all(len(a) == 1 and a[0] for a in pivots)
        records.append(dict(A=A, B=B, at_infinity=108, units=[a[0] for a in pivots]))
    return records


def boundary(model, J):
    vals = [
        (3, 1, 2, 3, 4, 0, 0),
        (4, 1, 2, 0, 4, 5, 0),
        (5, -1, 2, 3, 4, 5, 0),
        (7, 1, 2, 0, 4, 5, 5),
        (13, 1, 2, 0, 0, 5, 3),
    ]
    out = []
    for i, a, d, e, r, s, t0 in vals:
        z = omega(a, e, -r, d, d, e, r)
        z[17], z[19], z[20] = 1, s, t0
        z[27] = -(4 * a + d) * s + (2 * a + d) * t0 - 4 * r
        assert all(not p(*z) for w in range(2, 6) for p in model["equations"][w])
        f = np.zeros(126, np.float32)
        for j, p in model["coefficients"].items():
            f[j] = S.residue(p(*z) + int(j == 125) - int(j == 103))
        M = mm(J, f)
        assert not mm(M, f).any() and matrix(M).rank() == 110
        out.append(dict(index=i, point=z, rank=110))
    return out


def plane(model, J, wt):
    X, Y, T = flint.fmpq_mpoly_ctx.get(("x", "y", "t")).gens()
    param = [a * X + b * Y for a, b in zip(A, B, strict=True)]
    coeff = restore(model, graph(*param, T))
    terms = {}
    for j, h in coeff.items():
        for ex, v in h.to_dict().items():
            ex = tuple(map(int, ex))
            assert ex[0] + ex[1] + 2 * ex[2] == wt[j]
            if ex not in terms:
                terms[ex] = np.zeros(126, np.float32)
            terms[ex][j] = S.residue(v)
    return [(m, mm(J, f)) for m, f in sorted(terms.items())]


def square(terms, wt, rwt, sample):
    X, Y, T, seed = sample
    M = (
        sum(
            (pow(X, a, 31) * pow(Y, b, 31) * pow(T, c, 31) % 31) * v
            for (a, b, c), v in terms
        )
        % 31
    )
    # Ties are broken deterministically. Both index sets are saved.
    rng = np.random.Generator(np.random.PCG64(seed))
    rows, cols = rng.permutation(len(M)), rng.permutation(126)
    rows = rows[np.argsort(rwt[rows], kind="stable")]
    cols = cols[np.argsort(-wt[cols], kind="stable")]
    c, r, _ = proj(M[rows][:, cols])
    assert len(c) == len(r) == 110
    R, C = rows[r], cols[c]
    return R, C, int(rwt[R].sum() - wt[C].sum())


# Interpolate at x=1. A homogeneous determinant of weight d has degrees
# at most d and floor(d/2) in y and t respectively.
def matdet(terms, R, C, d):
    E = np.stack([M[R][:, C] for v, M in terms])
    Z = np.zeros((d + 1, d // 2 + 1), np.float32)
    for i in range(d + 1):
        for j in range(d // 2 + 1):
            scalars = np.array(
                [
                    pow(i, int(b), 31) * pow(j, int(c), 31) % 31
                    for (a, b, c), M in terms
                ],
                np.float32,
            )
            L = mm(scalars, E.reshape(len(E), -1)).reshape(len(R), len(C))
            Z[i, j] = int(matrix(L).det())

    def iv(d):
        return arr(
            flint.nmod_mat(
                [[pow(i, j, 31) for j in range(d + 1)] for i in range(d + 1)], 31
            ).inv()
        )

    Z = mm(mm(iv(d), Z), iv(d // 2).T)
    out = ctx.constant(0)
    for i, j in zip(*np.nonzero(Z)):
        i, j = int(i), int(j)
        assert d >= i + 2 * j
        out += int(Z[i, j]) * x ** (d - i - 2 * j) * y**i * t**j
    return out


def mons(d):
    return [
        (d - 2 * j - i, i, j) for j in range(d // 2 + 1) for i in range(d - 2 * j + 1)
    ]


def span(G, degree):
    index = {m: i for i, m in enumerate(mons(degree))}
    rows = []
    for g, w in G:
        coeff = [(tuple(map(int, m)), int(c)) for m, c in g.to_dict().items()]
        for a, b, c in mons(degree - w):
            row = [0] * len(index)
            for (i, j, k), h in coeff:
                row[index[a + i, b + j, c + k]] = h
            rows.append(row)
    rank = flint.nmod_mat(rows, 31).rank()
    assert rank == len(index), (degree, len(rows), len(index), rank)
    return dict(degree=degree, rows=len(rows), rank=rank)


def compute():
    model = section.reconstruct()
    J = augmented(model)
    wt = np.asarray(Q.local_basis()[1], np.int32)
    rwt = np.array([sum(wt[list(np.argwhere(m)[0])]) for m in J], np.int32)
    assert all(
        np.all(wt[i] + wt[j] == k)
        for m, k in zip(J, rwt, strict=True)
        for i, j in [np.nonzero(m)]
    )
    a, b, c, e, r, s = [l * x + m * y for l, m in zip(A, B, strict=True)]
    D = (b * c - 2 * r * r) * ((2 * a + b) * s - 2 * e * e) - (
        t - c * s + 2 * e * r
    ) ** 2
    terms = plane(model, J, wt)
    minors = []
    G = []
    for sample in SAMPLES:
        R, C, d = square(terms, wt, rwt, sample)
        assert d < 31
        p = matdet(terms, R, C, d)
        assert p and not p % D
        g = p // D
        G.append((g, d - 4))
        minors.append(
            dict(
                at=sample[:3],
                seed=sample[3],
                rows=R.tolist(),
                columns=C.tolist(),
                weight=d,
                quotient=str(g),
            )
        )
    assert [w for g, w in G] == [20, 13, 13, 14, 14]
    return dict(
        prime=31,
        polar_sha256=sha256(J.astype(np.uint8).tobytes()).hexdigest(),
        A=A,
        B=B,
        f=str(D),
        minors=minors,
        span=span(G, 50),
        lines=lines(model, J),
        boundary=boundary(model, J),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.loads(json.dumps(compute()))
    if args.write:
        FILE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(FILE.read_text())
    print("PASS: vertical Jacobian on B_E, B_Omega and the five boundary graphs")
