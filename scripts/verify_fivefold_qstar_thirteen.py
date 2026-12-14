#!/usr/bin/env python3
"""Six-dimensional components of the positive q* fibre. Uses no cached input."""

from argparse import ArgumentParser
import json
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import flint
import numpy as np

from verify_fivefold_qstar_max_fiber import (
    E,
    Five,
    S,
    V,
    P,
    positive,
    section,
    matrix,
    arr,
    mm,
    recover,
)

FILE = E.CERTIFICATE.with_name("fivefold_qstar_thirteen.json")


def graph(a, b, c, e, r, s, t):
    z = [0 * a] * 29
    z[0], z[3], z[6], z[9] = a, b, c, -2 * a
    z[1] = z[11] = z[15] = e
    z[2] = z[4] = -r
    z[12], z[16], z[19] = 2 * r, r, s
    z[22], z[24], z[25] = 2 * t + 2 * a * b - c * s, t, -c * s
    z[26], z[27] = -b * c, b * s
    return z


def compute():
    model = section.reconstruct()
    ctx = flint.fmpq_mpoly_ctx.get(tuple("abcerst"))
    z = graph(*ctx.gens())
    eqs = [p for d in range(2, 6) for p in model["equations"][d]]
    assert len(eqs) == 137 and all(not p.compose(*z) for p in eqs)
    restored = {
        i: p.compose(*z) + int(i == 125) - int(i == 103)
        for i, p in model["coefficients"].items()
    }
    tensor = V.combine({i: p for i, p in restored.items() if p}, model["E"])
    assert not P.sparse_column(P.linearized(tensor, tensor))
    assert [p(0, 0, 0, 0, 0, 0, 1) for p in z] == section.POINTS[5]

    raw = E.raw(model)
    J = raw[E.submat(raw)].astype(np.float32)
    assert J.shape == (450, 126, 126)
    U = positive(model)
    coeff = [
        {
            tuple(map(int, k)): S.residue(v)
            for k, v in model["coefficients"][i].to_dict().items()
        }
        for i in range(126)
    ]
    assert all(sum(d * e for d, e in zip(section.D, k)) <= 4 for r in coeff for k in r)
    # The substituted parameters have degree at most their Euler weight.
    F = []
    for t in range(5):
        point = Five.curve(2, t)
        assert point == [v % 31 for v in graph(11, 19, 14, 5, -3, 1, t)]
        f = recover(coeff, point)
        assert not mm(mm(J, f), f).any()
        F.append(f)
    assert all(not ((f - F[0] - t * (F[1] - F[0])) % 31).any() for t, f in enumerate(F))
    A = np.stack([mm(mm(J, f), U) for f in (F[0], (F[1] - F[0]) % 31)], axis=-1)
    pivots = Five.smith(A, 106)
    assert len(pivots) == 106 and all(len(v) == 1 and v[0] for v in pivots)
    H = mm(mm(J, U).transpose(0, 2, 1), U)
    H = np.pad(H, ((0, 13), (0, 13), (0, 13)))
    cuts = {}
    for i, h in ((2, [1, 2, 0]), (4, [1, 1, 0])):
        f = recover(coeff, section.POINTS[4 + i])
        A = mm(J, f)
        assert not mm(A, f).any()
        B = np.pad(mm(A, U), ((0, 13), (0, 13)))
        B[-13:, -13:] = np.eye(13)
        K, k = matrix(B).nullspace()
        assert k == {2: 7, 4: 6}[i]
        trial = E.trial(H, arr(K)[:, :k], B, 5, 2, seed=15)
        assert trial["hilbert"] == h
        cuts[i] = dict(tangent=k, trial=trial)
    return dict(
        B_E=list(map(str, z)), prime=31, gamma2_pivots=pivots, seed=15, cuts=cuts
    )


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.loads(json.dumps(compute()))
    if args.write:
        FILE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(FILE.read_text())
    print("PASS: B_E, gamma2 at all parameters, positive five-cuts at p2 and p4")
