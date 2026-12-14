#!/usr/bin/env python3
"""Rank drop for G on B_Omega and the two full regular samples."""

from argparse import ArgumentParser
import json

import flint
from verify_fivefold_qstar_omega18 import INDICES
from verify_fivefold_qstar_rank_one import Q, V, P, rank, restore

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_omega_orbits.json")
CTX = flint.fmpq_mpoly_ctx.get(tuple("abcdeuv"))
ZERO = CTX.constant(0)
PIVOTS = (6, 0, 4, 5, 7, 9, 12, 8, 14)
PIVOT_ROWS = (
    (3, 3), (0, -1), (5, -1), (0, 1), (1, 0),
    (3, -1), (1, -1), (9, -1), (12, -1),
)
TEST_ROWS = (
    (10, -1), (0, 0), (9, 4), (2, -1),
    (9, 2), (3, 0), (12, 4), (12, 3), (12, 1),
)


def graph():
    z = [ZERO] * 29
    for j, p in zip(INDICES, CTX.gens(), strict=True):
        z[j] = p
    z[11], z[4], z[12], z[22] = z[15], -z[16], 2 * z[16], -z[3] * z[9]
    return z


def key(pair):
    k, i = pair
    return k, tuple(int(j == i) for j in range(6))


def residual(cols):
    order = PIVOTS + (1, 2, 3, 10, 11, 13)
    assert sorted(order) == list(range(15))
    rows = {
        k: [cols[i].get(k, ZERO) for i in order]
        for k in sorted(set().union(*cols))
    }
    pivots = []
    for ij in PIVOT_ROWS:
        w = rows.pop(key(ij))
        p = w[0]
        assert p and p.is_constant()
        pivots.append(str(p))
        z = [v / p for v in w[1:]]
        rows = {
            k: [x - row[0] * y for x, y in zip(row[1:], z, strict=True)]
            for k, row in rows.items()
        }
    a, b, c, d, e, u, v = CTX.gens()
    B, C = b - u, c + v
    h = a - d / 2 - e / 4
    j = a + d / 2 + 5 * e / 4
    k = -4 * a**2 - 6 * a * d - a * e + 8 * B * v - 8 * C * u - 2 * d * e
    A = 2 * a + e
    expected = [
        [C, 0, 0, 0, 0, 0],
        [0, -d**2 + 3 * d * e / 2, 0, 0, 0, 0],
        [0, -d * e + e**2 / 2, 0, 0, 0, 0],
        [0, 0, -B, 0, 0, 0],
        [0, -B * h, 2 * C * (d - e), 2 * B * v, -2 * B * u, B],
        [-2 * B * d, C * j, 0, -2 * C * v, 2 * C * u, C],
        [0, -4 * u * h, 4 * (d - e) * v, 8 * u * v, -8 * u**2, 4 * u],
        [-4 * d * u, 4 * v * j, 0, -8 * v**2, 8 * u * v, 4 * v],
        [-4 * B * u, k, 4 * C * v, 4 * A * v, -4 * A * u, 0],
    ]
    assert [rows[key(ij)] for ij in TEST_ROWS] == expected
    return list(rows.values()), dict(
        rows=PIVOT_ROWS, columns=PIVOTS, units=pivots, retained=TEST_ROWS,
        block=[list(map(str, row)) for row in expected],
    )


def symbolic_rank(rows, substitution):
    # Row operations over the rational function field, with denominators cleared.
    basis = {}
    for row in rows:
        w = [p.compose(*substitution) for p in row]
        for i in range(len(w)):
            if not w[i]:
                continue
            if i not in basis:
                basis[i] = w
                break
            z = basis[i]
            w = [z[i] * x - w[i] * y for x, y in zip(w, z, strict=True)]
    return len(basis)


def compute():
    source, model = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    E, _, _, lie = Q.C.C.chart_model()
    coeff = restore(model, graph())
    tensor = V.combine(coeff, E)
    assert not P.sparse_column(P.linearized(tensor, tensor))
    cols = [P.sparse_column(P.lie_derivative(f, tensor)) for f in lie]
    rows, report = residual(cols)
    a, b, c, d, e, u, v = CTX.gens()
    planes = ((a, b, c, d, e, ZERO, ZERO), (a, u, -v, d, e, u, v))
    indices = ((1, 2, 3, 4, 5, 0, 0), (1, 1, -3, 2, 3, 1, 3))
    samples = []
    for sub, at in zip(planes, indices, strict=True):
        assert symbolic_rank(rows, sub) == 4
        assert all(p(*at) == i for i, p in zip(at, sub, strict=True))
        val = V.combine({j: p(*at) for j, p in coeff.items()}, E)
        _, jac = rank([P.sparse_column(P.linearized(val, y)) for y in E], 108)
        samples.append(dict(point=at, jacobi=jac, generic_G=13))
    return dict(reduction=report, samples=samples)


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
    print("PASS: G-orbit rank on B_Omega and full regular samples")
