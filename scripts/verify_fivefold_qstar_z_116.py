#!/usr/bin/env python3
"""Lift the first-character-two direction by the special evaluation chart.

Compute a section in one variable through order nine over the rationals.
The positive grading bound, not extrapolation of finite jets, identifies
the complete polynomial graph. See fivefold-qstar-z-116.tex.
"""

from argparse import ArgumentParser
import json

import sympy as S

import verify_fivefold_qstar_degenerations as G
import verify_fivefold_s_zero_component as Z
import verify_intrinsic_orbit_action as A

CERTIFICATE = Z.CERTIFICATE.with_name("fivefold_qstar_z_116.json")


def encode(x):
    return [[i, str(a)] for i, a in enumerate(x) if a]


def chart_data():
    t, a, b, c, d, u = Z.PARAMETERS
    _, g, mul, v, h = G.examples(t + 1)[115]
    assert h == 4
    D = A.lie_action(5, S.diag(1, 1, 1, 0, 0)) + 2 * S.eye(126)
    T = A.lie_action(5, S.diag(1, -1, 0, -1, 1))
    assert D.is_diagonal() and T.is_diagonal()
    w = [int(h * D[j, j] + T[j, j]) for j in range(126)]
    assert max(w) == 18 and w[116] == 2
    assert all(w[j] == h * D[j, j] + T[j, j] for j in range(126))
    fam = {
        j: S.cancel(z.subs({c: c * (t + 1), u: u * (t + 1)}, simultaneous=True))
        for j, z in Z.family().items()
    }
    m = dict(zip(Z.PARAMETERS, (-1, 1, -S.Rational(1, 2), 2, -S.Rational(1, 2), 0)))
    p = S.Matrix(list(fam.values()))
    p0 = p.subs(m)
    dp = p.jacobian(list(m)).subs(m)
    # Only c,u will be used. In these variables the new family is affine.
    assert (
        p.subs({x: y for x, y in m.items() if x not in (c, u)})
        == p0 + (c - 2) * dp[:, 3] + u * dp[:, 5]
    )
    B = S.zeros(126, len(fam))
    for l, j in enumerate(fam):
        for k, x in A.pullback(5, g.inv(), {j: 1}).items():
            B[k, l] = mul * v ** D[k, k] * x
    f = B * p0
    assert {i: f[i] for i in range(126) if w[i] <= 0 and f[i]} == {
        103: -1,
        125: 1,
        115: 1,
    }
    ops = [S.eye(126)] + list(A.lie_actions(5))
    M = S.Matrix.hstack(*(op * f for op in ops), B * dp)
    rows = [
        122,
        124,
        105,
        123,
        103,
        125,
        115,
        106,
        108,
        113,
        110,
        48,
        85,
        116,
        83,
        29,
        119,
        32,
    ]
    cols = [*range(7), *range(8, 17), 19, 21]
    N = M[rows, cols]
    assert N.det() == -S.Rational(5, 8)
    U = S.zeros(22, 18)
    for i, row in enumerate(N.inv().tolist()):
        U[cols[i], :] = S.Matrix([row])
    assert M[rows, :] * U == S.eye(18)
    assert all(D[j, j] == 1 for j in [115, 116, 118])
    return m, p, ops, B, f, M, U, rows, w


def compute():
    _, _, ops, _, f, M, U, rows, w = chart_data()
    X = []
    values = [f]
    record = []
    for k in range(1, 10):
        # Degree k when no degree-k source correction has yet been used.
        blocks = values + [S.zeros(126, 1)]
        residual = blocks[k]
        for r in range(1, k + 1):
            blocks = [
                sum(
                    (X[i - 1] * blocks[j - i] for i in range(1, min(k, j + 1))),
                    S.zeros(126, 1),
                )
                / r
                for j in range(k + 1)
            ]
            residual += blocks[k]
        wanted = S.eye(18)[:, rows.index(116)] if k == 1 else S.zeros(18, 1)
        uk = U * (wanted - residual[rows, :])
        assert not any(uk[16:19] + uk[20:21])
        target = residual + M * uk
        assert target[rows, :] == wanted
        hit = {i: y for i, y in enumerate(target) if w[i] == 2 * k and y}
        assert hit == ({116: 1, 118: 1} if k == 1 else {})
        X.append(
            S.SparseMatrix(sum((x * op for x, op in zip(uk, ops) if x), S.zeros(126)))
        )
        values.append(M[:, 16:] * uk[16:, :])
        record.append(
            dict(
                order=k,
                source=encode(uk),
                target=encode(target),
                weight_2k=Z.encode(hit),
            )
        )
    zz = (1 + S.I) / S.sqrt(2)
    R = S.Matrix([[0, 1], [1, 0]])
    W = S.diag(zz * R, -zz, R / zz)
    assert A.pullback(5, W, {103: -1, 125: 1}) == {103: -1, 125: 1}
    assert A.pullback(5, W, {70: 1}) == {115: S.I}
    assert A.pullback(5, W, {69: 1, 89: -1}) == {116: S.I, 118: S.I}

    return dict(
        projection=rows,
        source_columns=[*range(7), *range(8, 17), 19, 21],
        max_weight=max(w),
        orders=record,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    output = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(output, indent=2) + "\n")
    else:
        assert output == json.loads(CERTIFICATE.read_text())
    print(
        "PASS: both affine planes in the special evaluation fibre of the s-zero component"
    )
