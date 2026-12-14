#!/usr/bin/env python3
"""Witnesses for the nine-dimensional fibres over q* in the fivefold.

Evaluate the E-zero intersection point. Reconstruct the full Jacobian on a
weighted projective line in B_E over F_31, including its point at infinity.
All unknown divisors on the affine seven-space meet this fixed line after
projectivization. The mixed characteristic argument is in the manuscript.
"""

from argparse import ArgumentParser
import json
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import flint
import numpy as np

import verify_fivefold_ef_global as G
from verify_fivefold_qstar_pencils import evaluate
from verify_fivefold_qstar_thirteen import (
    E,
    Five,
    S,
    section,
    graph,
    mm,
    matrix,
    arr,
)

CERTIFICATE = E.CERTIFICATE.with_name("fivefold_qstar_six_dimensional.json")


def intersection(model):
    row = {i: G.Q(str(c)) for i, c in G.family("E", 0, -24).items()}
    tensor = G.V.combine(row, model["E"])
    assert not G.P.sparse_column(G.P.linearized(tensor, tensor))
    at = [1, 2, 3, 4, 5, 0]
    val = evaluate(tensor, at)
    assert val == {0: 144, 1: 312, 4: 192, 9: -8}
    delta = val[1] ** 2 - 4 * val[0] * val[4]
    pf = val[1] * val[9]
    assert delta == -13248 and pf == -2496
    return dict(
        euler=G.encode(row),
        point=at[:5],
        evaluation=G.encode(val),
        delta=int(delta),
        pf_acde=int(pf),
    )


def compute():
    model = section.reconstruct()
    witness = intersection(model)
    raw = E.raw(model)
    J = raw[E.submat(raw)].astype(np.float32)
    assert J.shape == (450, 126, 126)
    ctx = flint.fmpq_mpoly_ctx.get(("s", "t"))
    s, t = ctx.gens()
    z = graph(11 * s, 19 * s, 14 * s, 5 * s, -3 * s, s, t)
    coeff = [
        model["coefficients"][i].compose(*z) + int(i == 125) - int(i == 103)
        for i in range(126)
    ]
    assert all(i + 2 * j <= 4 for f in coeff for i, j in f.to_dict())
    assert all(j <= 1 for f in coeff for i, j in f.to_dict())

    def value(u, v):
        f = np.array([S.residue(p(u, v)) for p in coeff], dtype=np.float32)
        assert not mm(mm(J, f), f).any()
        return f

    infinity = value(0, 1)
    assert matrix(mm(J, infinity)).rank() == 110
    f, g = value(1, 0), value(1, 1)
    line = mm(J, np.stack([f, (g - f) % 31], axis=1))
    pivots = Five.smith(line, 110)
    assert len(pivots) == 110 and all(len(v) == 1 and v[0] for v in pivots[:-1])
    assert (
        flint.nmod_poly(pivots[-1], 31)
        == pivots[-1][-1] * flint.nmod_poly([18, 1], 31) ** 2
    )
    A = mm(J, value(1, 13))
    K, k = matrix(A).nullspace()
    assert k == 17
    cut = E.trial(J, arr(K)[:, :k], A, 16, 4)
    assert cut["hilbert"] == [1, 1, 0]
    return dict(
        intersection=witness,
        prime=31,
        infinity_rank=110,
        weighted_line=list(map(str, z)),
        pivots=pivots,
        at_13=cut,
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
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: E-zero evaluation, projective line and full 16-cut")
