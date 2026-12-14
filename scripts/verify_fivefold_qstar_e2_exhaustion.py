#!/usr/bin/env python3
"""Separate the x17=1 candidates for the second 16-dimensional E component."""

from argparse import ArgumentParser
import json
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import flint
import numpy as np
from verify_fivefold_qstar_rank_one import P, Q, V, rank, restore, graph
from verify_fivefold_qstar_max_fiber import E, S, mm, matrix, arr

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_e2_exhaustion.json")
CTX = flint.fmpq_mpoly_ctx.get(("tau",))


def arc(j):
    """Polynomial arcs to pieces 3,4,5,7 from B2,B1,B1,B2 respectively."""
    one = CTX.constant(1)
    (h,) = CTX.gens()
    a, b, c, d, r = one, 2 * one, 3 * one, one, 4 * one
    s, t = 5 * one, 4 * h / 3
    if j == 3:
        s = t
    elif j == 4:
        t = h
        c = -t
        h = -t * t / 4
    elif j == 5:
        a = -one
        b = 2 - 16 * h / 9
    elif j == 7:
        c = 4 * h / 5
        t = s
    else:
        raise ValueError(j)
    v = [0 * one] * 29
    v[0], v[3], v[9], v[15], v[16], v[17], v[18], v[19], v[20] = (
        a,
        b,
        b,
        c,
        r,
        d,
        h,
        s,
        t,
    )
    v[1] = v[11] = c
    v[2] = v[4] = -r
    v[12] = 2 * r
    v[22] = -b * b
    v[27] = -(4 * a + b) * s + (2 * a + b) * t - 4 * r * d
    # Clear the weights of h in the chart x18 = 1.
    for i, p in enumerate(graph(int(j in {3, 7}))):
        w = 1 + int(i >= 22)
        total = max(w, p.total_degree())
        out = CTX.constant(0)
        for exps, scalar in p.to_dict().items():
            f = h ** (total - sum(exps)) * scalar
            for u, n in zip([a, b, c, d, s, t], exps):
                f *= u**n
            out += f
        assert out == v[i] * h ** (total - w)
    return v


def compute():
    source, model = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    raw = E.raw(model)
    J = raw[E.submat(raw)].astype(np.float32)
    assert J.shape == (450, 126, 126)
    _, _, _, lie = Q.C.C.chart_model()
    basis = model["E"]
    points = {}
    for j in (2, 3, 4, 5, 7):
        if j == 2:
            z = [CTX.constant(0)] * 29
            for i, c in {
                0: 1,
                1: -3,
                2: -20,
                3: 2,
                4: -4,
                9: 2,
                11: 3,
                12: 8,
                15: 3,
                16: 4,
                17: 1,
                22: -4,
            }.items():
                z[i] = CTX.constant(c)
        else:
            z = arc(j)
        assert all(
            not p.compose(*z) for w in range(2, 6) for p in model["equations"][w]
        )
        row = restore(model, z)
        val = V.combine({i: p(0) for i, p in row.items()}, basis)
        assert not P.sparse_column(P.linearized(val, val))
        data = {"z": [int(p(0)) for p in z]}
        assert all(p(0) == n for n, p in zip(data["z"], z))
        if j == 2:
            _, data["orbit"] = rank(
                [P.sparse_column(P.lie_derivative(u, val)) for u in lie], 14
            )
        else:
            data["arc"] = list(map(str, z))
            f = np.array(
                [S.residue(row[i](0)) if i in row else 0 for i in range(126)],
                dtype=np.float32,
            )
            A = mm(J, f)
            assert not mm(A, f).any()
            K, k = matrix(A).nullspace()
            assert k == (17 if j in (3, 7) else 16)
            data["rank"] = 126 - k
            if k == 17:
                test = E.trial(J, arr(K)[:, :k], A, 16, 4)
                assert test["hilbert"] == [1, 1, 0]
                data["cut"] = test
        points[j] = data
    return dict(prime=31, points=points)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: x17 exclusions for the E2 fibre")
