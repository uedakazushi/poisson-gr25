#!/usr/bin/env python3
"""Rank-drop loci on the L components and a smooth point on the v=0 divisor."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json

import flint
import verify_fivefold_qstar_p113_graph as S
from verify_fivefold_qstar_extreme_rank import block

CERTIFICATE = S.CERTIFICATE.with_name("fivefold_qstar_l_divisors.json")


def minors(matrix):
    return [
        det
        for u, w in combinations(matrix, 2)
        for i, j in combinations(range(len(u)), 2)
        if (det := u[i] * w[j] - w[i] * u[j])
    ]


def restrictions(families):
    # For L_minus use ambient coordinates, also valid on the boundary r=0.
    context = flint.fmpq_mpoly_ctx.get(tuple("dcezbvthr"))
    d, c, e, z, b, v, t, h, r = context.gens()
    expected = {
        "first": [-16 * b * v],
        "second": [-4 * h * t],
        "graph": [-4 * r * v, 8 * b * v, 8 * t * v],
    }
    data = {}
    for name, coords in families.items():
        x = [f.compose(*context.gens()[:-1]) for f in coords]
        if name == "graph":
            x[3], x[17], x[24] = c, r, z
            x[22], x[27] = 6 * z - c * e, c * t
        D = block(x)
        values = minors(D)
        assert values == expected[name]
        data[name] = dict(
            D=[list(map(str, row)) for row in D], nonzero_minors=list(map(str, values))
        )
    return data


def compute():
    source = json.loads(S.CERTIFICATE.read_text())
    families = S.families()
    assert source["parameters"] == list("dcezbvth")
    for name, coords in families.items():
        assert list(map(str, coords)) == source["families"][name]["coordinates"]

    at = (1, 0, 1, 0, 1, 0, 1, 0)
    coords = families["graph"]
    ctx = coords[0].context()
    w = [f(*at) for f in coords]
    assert {i: z for i, z in enumerate(w) if z} == {
        0: 1,
        1: -1,
        3: 5,
        9: 1,
        11: 1,
        15: 1,
        17: 1,
        19: 1,
        20: 2,
        22: -5,
        27: 5,
    }
    assert not minors(block(w)) and any(any(row) for row in block(w))
    point = {
        i: value
        for i, f in source["families"]["graph"]["Euler"]
        if (value := flint.fmpq_mpoly(f, ctx)(*at))
    }
    # Check the normal coordinates independently of the graph certificate.
    # The corrections belong to the 84 selected Euler directions.
    E, weights, _, derivative, N1, N2 = S.Q.local_basis()
    correction = dict(point)
    correction[125] -= 1
    correction[103] += 1
    for value, row in zip(w, N1 + N2, strict=True):
        for i, a in row.items():
            correction[i] = correction.get(i, 0) - a * value
    correction = {i: a for i, a in correction.items() if a}
    assert set(correction) <= set(derivative.selected)
    assert all(weights[i] >= 2 for i in correction)

    q = S.V.combine(point, E)
    assert not S.P.sparse_column(S.P.linearized(q, q))
    columns = [S.P.sparse_column(S.P.linearized(q, e)) for e in E]
    _, jac = S.B.O.compact_rank(columns)
    assert len(columns) == 126 and jac["rank"] == 109
    return dict(
        source=sha256(S.CERTIFICATE.read_bytes()).hexdigest(),
        restrictions=restrictions(families),
        graph=dict(
            parameters=dict(zip(source["parameters"], at, strict=True)),
            coordinates=list(map(str, w)),
            Euler=S.encode(point),
            correction=S.encode(correction),
            all_Jacobi_zero=True,
            full_Jacobi=jac,
        ),
    )


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: L rank-drop loci and full Jacobi rank 109 on v=0, x17=1.")
