#!/usr/bin/env python3
"""The Xi6 condition on all chart evaluations in the positive q* fibre.

Verify selected coefficients giving the upper bound, then every coefficient
of the nine minors and every positive Jacobi equation on both graphs.
"""

from argparse import ArgumentParser
from itertools import combinations
import json

import flint
from verify_fivefold_qstar_omega18 import P, Q, V
from verify_fivefold_qstar_rank_one import restore

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_xi_exhaustion.json")
CTX = flint.fmpq_mpoly_ctx.get(Q.NAMES)
X = list(CTX.gens())
ZERO = CTX.constant(0)


def chart_matrix(model, z, order=None):
    tensor = V.combine(restore(model, z), model["E"])

    def entry(i, j):
        row = P.entry(tensor, i, j)
        assert all(k[5] == 0 for k in row)
        if order is None:
            return row
        return {k: p for k, p in row.items() if sum(k) <= order}

    A, B, D, E, C, F, G, H, I, _ = [entry(i, j) for i, j in combinations(range(5), 2)]

    def minus(row):
        return {m: -v for m, v in row.items()}

    return [[A, minus(F), D], [B, minus(P.add(H, G)), P.add(E, F)], [C, minus(I), G]]


def minor(M, i, j, k, l):
    return P.add(P.mul(M[i][k], M[j][l]), P.mul(M[i][l], M[j][k]), -1)


def pivot_minors(M):
    # Signs are chosen to match F1,...,F4 of the manuscript.
    return [
        minor(M, 1, 0, 0, 1),
        minor(M, 0, 1, 0, 2),
        minor(M, 1, 2, 0, 1),
        minor(M, 2, 1, 0, 2),
    ]


def coeff(row, variables):
    key = tuple(variables.count(i) for i in "abcde") + (0,)
    return row.get(key, ZERO)


def linear(model):
    rows = pivot_minors(chart_matrix(model, X, 1))
    assert not any(coeff(row, "") for row in rows)
    first = [[coeff(row, c) for c in "abcde"] for row in rows]
    x = X
    assert first == [
        [x[12] - 2 * x[16], -x[11] + x[15], 0, -x[13], -x[8]],
        [x[1] - x[15] + x[21], x[17], 0, -x[8] - x[20], x[18]],
        [0, x[5], -x[2] - x[12] + x[16], -x[7], -x[10] - x[14]],
        [0, x[4] + x[16], -x[21], -x[14], x[13]],
    ]
    z = [ZERO] * 22 + X[22:]
    a, b, c, d, e, r, s = [x[j] for j in (0, 3, 6, 9, 15, 16, 19)]
    z[0], z[1], z[2], z[3], z[4], z[6], z[9] = a, e, -r, b, -r, c, d
    z[11], z[12], z[15], z[16], z[19] = e, 2 * r, e, r, s
    assert all(not f.compose(*z) for row in first for f in row)
    columns = [
        [
            f.derivative(j).leading_coefficient() if f.derivative(j) else 0
            for j in range(22)
        ]
        for row in first
        for f in row
    ]
    assert flint.fmpq_mat(columns).rank() == 15
    return z, [list(map(str, row)) for row in first]


def quadratic(model, z):
    a, b, c, d, e, r, s = [X[j] for j in (0, 3, 6, 9, 15, 16, 19)]
    alpha = 2 * a + d
    y, y1, w, y3, y4, y5, y6 = X[22:]
    rows = pivot_minors(chart_matrix(model, z, 2))
    selected = [
        (1, "ab", -y1),
        (1, "bb", y6 / 2),
        (1, "bd", c * s + y3),
        (1, "be", ((2 * alpha - b) * s + y5) / 2),
        (3, "cd", -b * c - y4),
        (2, "ad", b * d + y - 2 * w - y3),
        (2, "bd", y5 - b * s),
        (3, "be", 2 * ((alpha + b) * c + y4)),
    ]
    assert all(coeff(rows[i - 1], mon) == p for i, mon, p in selected)
    z[22:] = [2 * w - b * d - c * s, ZERO, w, -c * s, -b * c, (b - 2 * alpha) * s, ZERO]
    assert [p.compose(*z) for _, _, p in selected] == [0] * 6 + [
        -2 * alpha * s,
        2 * alpha * c,
    ]
    jac = model["equations"][3][6].compose(*z)
    assert jac == alpha * (2 * c * s - w)
    return dict(
        selected=[[i, mon, str(p)] for i, mon, p in selected],
        substitution=list(map(str, z)),
        seventh_weight_three=str(jac),
    )


def check_graph(model, z):
    equations = [p for n in range(2, 6) for p in model["equations"][n]]
    assert len(equations) == 137 and all(not p.compose(*z) for p in equations)
    M = chart_matrix(model, z)
    pairs = list(combinations(range(3), 2))
    assert all(not minor(M, i, j, k, l) for i, j in pairs for k, l in pairs)
    return dict(graph=list(map(str, z)), jacobi=137, minors=9)


def compute():
    source, model = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    z, first = linear(model)
    second = quadratic(model, z)
    ctx = flint.fmpq_mpoly_ctx.get(tuple("abcdersw"))
    a, b, c, d, e, r, s, w = ctx.gens()

    def graph(values):
        g = [ctx.constant(0)] * 29
        for i, p in zip((0, 3, 6, 9, 15, 16, 19, 24), values, strict=True):
            g[i] = p
        return [p.compose(*g) for p in z]

    zero = ctx.constant(0)
    return dict(
        first=first,
        second=second,
        BE=check_graph(model, graph((a, b, c, -2 * a, e, r, s, w))),
        BOmega_section=check_graph(model, graph((a, b, zero, d, e, r, zero, zero))),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: Xi6 on the positive fibre, two graphs and all nine minors")
