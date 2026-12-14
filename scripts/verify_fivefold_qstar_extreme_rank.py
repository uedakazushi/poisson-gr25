#!/usr/bin/env python3
"""Five linear sections in the positive model and rank of orbit evaluation."""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from argparse import ArgumentParser
from hashlib import sha256
import json
import numpy as np
import flint
from verify_fivefold_qstar_max_fiber import (
    Q,
    E,
    P,
    V,
    positive,
    section,
    matrix,
    arr,
    mm,
)

FILE = E.CERTIFICATE.with_name("fivefold_qstar_extreme_rank.json")


def block(x):
    zero = x[0] * 0
    return [
        [zero, -x[17], -x[1] + x[15] - x[21], x[20] + x[8], -x[18]],
        [zero, x[11] - x[15], -x[12] + 2 * x[16], x[13], x[8]],
        [x[21], -x[16] - x[4], zero, x[14], -x[13]],
        [x[12] - x[16] + x[2], -x[5], zero, x[7], x[10] + x[14]],
    ]


def orbit(model):
    E0, _, _, lie = Q.C.C.chart_model()
    rr = {
        i: f + int(i == 125) - int(i == 103) for i, f in model["coefficients"].items()
    }
    tensor = V.combine({i: f for i, f in rr.items() if f}, E0)
    ctx = rr[0].context()

    def constant(T):
        return {k: w for (k, t), w in P.sparse_column(T).items() if not any(t[:5])}

    cols = [constant(P.lie_derivative(X, tensor)) for X in lie] + [constant(tensor)]
    rows = sorted(set().union(*cols))
    assert rows == [0, 1, 2, 3, 5, 6, 7, 9, 10, 12]
    p = [0, 4, 8, 9, 12, 14]
    q = [1, 2, 3, 10, 11]
    top = [0, 1, 3, 5, 9, 12]
    bottom = [2, 6, 7, 10]
    zero = ctx.constant(0)
    sub = [[cols[j].get(i, zero) for j in p] for i in top]
    assert all(w.total_degree() <= 0 for row in sub for w in row)
    det = flint.fmpq_mat([[w(*([0] * 29)) for w in row] for row in sub]).det()
    assert det == -20
    D = block(ctx.gens())
    for i, row in zip(bottom, D):
        assert [col.get(i, zero) for col in cols] == [
            row[q.index(j)] if j in q else zero for j in range(len(cols))
        ]
    return dict(
        top=top,
        pivots=p,
        det=str(det),
        bottom=bottom,
        columns=q,
        matrix=[list(map(str, row)) for row in D],
    )


def section_test(J, U, R, i, low, seed, expected):
    f = np.zeros(126, np.float32)
    f[[125, 103, E.AXES[i]]] = [1, 30, 1]
    assert not mm(mm(J, f), f).any()
    assert np.array_equal(U[:, 84 + i], np.eye(126)[E.AXES[i]])
    B = np.pad(mm(mm(J, f), U), ((0, 13), (0, 13)))
    B[-13:, -13:] = np.eye(13)
    if i == 17:
        # Fix x7 and x18 by adding them to two dummy rows, then
        # imposing zero on the same two dummy coordinates.
        B[-2:, 84 + np.array([7, 18])] = np.eye(2)
        B = np.vstack([B, np.eye(126, dtype=np.float32)[-2:]])
        R = np.pad(R, ((0, 2), (0, 0), (0, 0)))
    if low:
        D = np.array(block(np.eye(126, dtype=np.float32)[84:106]))
        j = 4 if i == 18 else 1
        W = np.array(
            [
                np.outer(D[0, j], D[k, l]) - np.outer(D[k, j], D[0, l])
                for l in range(5)
                if l != j
                for k in [1, 2, 3]
            ]
        )
        W = (W + W.transpose(0, 2, 1)) % 31
        assert not W[:, 84 + i, 84 + i].any()
        R = np.concatenate([R, W])
        B = np.vstack([B, W[:, :, 84 + i]])
    K, k = matrix(B).nullspace()
    trial = E.trial(
        R,
        arr(K)[:, :k],
        B,
        5,
        len(expected) - 1,
        seed=seed,
        target=expected[-1],
        batches=(2,) if low else (4, 8),
    )
    print(i, low, seed, k, trial["hilbert"], flush=True)
    assert trial["hilbert"] == expected
    return dict(
        axis=i,
        rank_one=low,
        tangent=k,
        seed=seed,
        hilbert=expected,
        data_sha256=sha256(json.dumps(trial, sort_keys=True).encode()).hexdigest(),
    )


def compute():
    model = section.reconstruct()
    ev = orbit(model)
    full = E.raw(model)
    J = full[E.submat(full)].astype(np.float32)
    U = positive(model)
    R = mm(mm(J, U).transpose(0, 2, 1), U)
    R = np.pad(R, ((0, 13), (0, 13), (0, 13)))
    tests = [
        (18, True, 15, [1, 7, 13, 9, 4, 3]),
        (17, True, 15, [1, 8, 16, 5, 0]),
        (17, False, 16, [1, 13, 60, 119, 94, 36, 1]),
        (18, False, 15, [1, 14, 75, 167, 254, 204, 57, 14, 6, 5]),
    ]
    return dict(
        orbit=ev,
        prime=31,
        sha256_full=sha256(full.tobytes()).hexdigest(),
        cuts=[section_test(J, U, R, *t) for t in tests],
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        FILE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(FILE.read_text()) == data
    print("PASS: orbit rank and positive five-cuts at P115 and P113")
