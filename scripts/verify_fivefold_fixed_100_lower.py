#!/usr/bin/env python3
"""Fixed plane (1,0,0): nonpositive radical weights and degenerations into the torus locus."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json
import sympy as S
from verify_fivefold_fixed_planes import (
    X,
    W,
    NN,
    indices,
    jacobi,
    vec,
    span,
    F,
    raw,
    lie_actions,
    prove,
    rk,
    spans_plane,
    pullback,
    DEST as BASE,
)
from verify_fivefold_plane_pivots import pp, fpoint

DEST = BASE.with_name("fivefold_fixed_100_lower.json")
I = indices(NN[18])
L = lie_actions(5)
Z = S.Matrix([X[i] for i in I])
A, B, N, M = [L[j].extract(I, I) for j in [2, 12, 4, 7]]
up = {j: 0 for j in I if W[j][2] > 0}
zero = up | {j: 0 for j in I if W[j][2] == 0}
diag = up | {j: 0 for j in I if W[j][2] == 0 and W[j][1]}
nil = up | {69: 0, 89: 0, 100: 0, 107: 0, 19: X[62], 45: -X[93], 52: X[95], 77: X[82]}


def top(z):
    # Jacobi on the upper nilpotent line forces a common invariant scalar.
    a = z[95]
    return nil | {19: 0, 62: 0, 45: a, 52: a, 77: a, 82: a, 93: -a} | z


cases = [
    zero | {14: X[27], 34: -X[64], 29: 1},
    diag | {19: 1, 14: 0, 34: 0},
    diag | {19: 0, 62: 1, 27: 0, 64: 0},
    diag | {19: 0, 62: 0, 45: 1},
    diag | {19: 0, 62: 0, 45: 0, 93: 0, 52: 1},
    top({95: 1, 42: 0, 54: 0}),
    top({95: 0, 12: 1, 14: 0}),
    top({95: 0, 12: 0, 38: 1, 47: 0}),
    top({95: 0, 12: 0, 38: 0, 40: 1, 42: 0}),
    top({95: 0, 12: 0, 38: 0, 40: 0, 71: 1, 91: 0}),
]

GRAPHS = {
    "0.0": "{14: -x64*(x109*x42 + x109*x91 + 4*x64**2 - x97**2)/(x109*x97), 27: -x64*(x109*x42 + x109*x91 + 4*x64**2 - x97**2)/(x109*x97), 29: 1, 34: -x64, 36: -(2*x64 - x97)*(2*x64 + x97)*(x109*x42 + x109*x91 + 4*x64**2 - x97**2)/(x109**2*x97), 42: x42, 47: -(x109*x42 + x109*x91 + 4*x64**2 - x97**2)/x109, 54: (x102*x97 + x109*x42 + x109*x91 + 4*x64**2)/x97, 64: x64, 91: x91, 97: x97, 102: x102, 109: x109}",
    "0.1": "{29: 1, 36: x36, 42: x42, 47: -x109*x36/x97, 54: (x102*x97 + x109*x42 + x109*x91)/x97, 91: x91, 97: x97, 102: x102, 109: x109}",
    "1.0": "{19: 1, 29: x29, 45: 1, 52: 2 - x95, 62: 3, 77: x95 - 2, 82: 4 - x95, 93: -1, 95: x95}",
    "1.1": "{19: 1, 45: -x93, 52: -2*x93 - x95, 62: x62, 77: x95 - 2, 82: -2*x93 - x95 + 2, 93: x93, 95: x95}",
    "1.2": "{19: 1, 29: x29, 45: 3, 52: -x95 - 2, 62: -1, 77: x95 - 2, 82: -x95, 93: 1, 95: x95}",
    "1.3": "{19: 1, 45: x45, 52: -2*x93 - x95, 62: -1, 77: x95 - 2, 82: -2*x93 - x95 + 2, 93: x93, 95: x95}",
    "1.4": "{19: 1, 29: x29, 45: -1, 52: 6 - x95, 62: -1, 77: x95 - 2, 82: -x95, 93: 1, 95: x95}",
    "1.5": "{19: 1, 45: -x93, 52: x52, 62: -1, 77: x95 - 2, 82: -2*x93 - x95 + 2, 93: x93, 95: x95}",
    "1.6": "{19: 1, 29: x29, 45: -1, 52: -x95 - 2, 62: -1, 77: x95 + 6, 82: -x95, 93: 1, 95: x95}",
    "1.7": "{19: 1, 45: -x93, 52: -2*x93 - x95, 62: -1, 77: x77, 82: -2*x93 - x95 + 2, 93: x93, 95: x95}",
    "1.8": "{19: 1, 29: x29, 45: 1/3, 52: -(3*x95 - 2)/3, 62: 1/3, 77: (3*x95 + 2)/3, 82: -x95, 93: -1/3, 95: x95}",
    "1.9": "{19: 1, 45: -x93, 52: -2*x93 - x95, 62: -(x82 + 2*x93 + x95)/2, 77: -x82 - 2*x93, 82: x82, 93: x93, 95: x95}",
    "1.10": "{19: 1, 29: x29, 45: 1, 52: -x95 - 6, 62: -1, 77: x95 + 6, 82: -x95 - 4, 93: -1, 95: x95}",
    "1.11": "{19: 1, 45: -x93, 52: x82 - 2, 62: -1, 77: -x82 - 2*x93, 82: x82, 93: x93, 95: x95}",
    "1.12": "{19: 1, 29: x29, 45: 1, 52: 2 - x95, 62: -1, 77: x95 - 2, 82: -x95 - 4, 93: -1, 95: x95}",
    "1.13": "{19: 1, 29: x29, 45: 1, 52: 2 - x95, 62: -1, 77: x95 - 2, 82: 4 - x95, 93: 3, 95: x95}",
    "1.14": "{19: 1, 45: -x93, 52: -2*x93 - x95, 62: -1, 77: x95 - 2, 82: x82, 93: x93, 95: x95}",
    "1.15": "{19: 1, 45: (x82 + x95 - 2)/2, 52: x82 - 2, 62: -1, 77: x95 - 2, 82: x82, 93: x93, 95: x95}",
    "2.0": "{45: -x93, 52: -2*x93 - x95, 62: 1, 77: x95 + 2, 82: -2*x93 - x95 - 2, 93: x93, 95: x95}",
    "2.1": "{45: -x93, 52: -2*x93 - x95, 62: 1, 77: x95, 82: -2*x93 - x95, 93: x93, 95: x95}",
    "3.0": "{14: x47/2, 27: x27, 29: -x102*(2*x27 - x47)/8, 42: -x47 - x91, 45: 1, 47: x47, 52: 3, 54: x102, 77: -1, 82: 3, 91: x91, 93: -1, 95: -1, 102: x102}",
    "3.1": "{14: x14, 27: -x47/2, 29: x102*(2*x14 + x47)/8, 42: -x47 - x91, 45: 1, 47: x47, 52: 3, 54: x102, 77: -1, 82: 3, 91: x91, 93: -1, 95: -1, 102: x102}",
    "3.2": "{14: -(x42 + x91)/2, 27: (x42 + x91)/2, 29: -x102*(x42 + x91)/4, 42: x42, 45: 1, 47: x47, 52: 3, 54: x102, 77: -1, 82: 3, 91: x91, 93: -1, 95: -1, 102: x102}",
    "3.3": "{14: x47/2, 27: -x47/2, 29: x102*x47/4, 42: x42, 45: 1, 47: x47, 52: 3, 54: x102, 77: -1, 82: 3, 91: x91, 93: -1, 95: -1, 102: x102}",
    "3.4": "{42: -x91, 45: 1, 47: x47, 52: x52, 54: x102*(x47 - x91)*(x52 + 1)/(4*x47 - x52*x91 - x91), 77: -(x47 - x52*x91 + 2*x91)/(x47 - x91), 82: (3*x47 - x52*x91)/(x47 - x91), 91: x91, 93: -1, 95: -(x47 - x52*x91 + 2*x91)/(x47 - x91), 102: x102}",
    "3.5": "{42: -x91, 45: 1, 47: -x91*(-x102 + x54)*(x95 - 3)/(x54*(x95 + 1)), 52: 2 - x95, 54: x54, 77: x95, 82: -(x102*x95 - 3*x102 + x54)/x54, 91: x91, 93: -1, 95: x95, 102: x102}",
    "3.6": "{42: x42, 45: 1, 52: -(3*x42*x95 + 2*x91*x95 + 2*x91)/x42, 54: x102*(3*x42*x95 - x42 + 2*x91*x95 + 2*x91)/(4*x42*x95 + 3*x91*x95 + 3*x91), 77: x95, 82: -(3*x42*x95 + 2*x91*x95 + 2*x91)/x42, 91: x91, 93: (x42*x95 + x91*x95 + x91)/x42, 95: x95, 102: x102}",
    "3.7": "{42: x42, 45: 1, 52: 2 - x95, 54: x54, 77: x95, 82: 2 - x95, 91: -x42*(-x102*x95 + 3*x102 + 2*x54*x95 - 2*x54)/(x54*(x95 + 1)), 93: -(-x102*x95 + 3*x102 + x54*x95 - 2*x54)/x54, 95: x95, 102: x102}",
    "3.8": "{29: -x91*(2*x64 - x97)/8, 34: -x97/2, 42: -x91, 45: 1, 52: -1, 54: x102 + x97, 64: x64, 77: 3, 82: -1, 91: x91, 93: -1, 95: 3, 97: x97, 102: x102}",
    "3.9": "{29: -x64*x91/2, 34: x64, 42: -x91, 45: 1, 52: -1, 54: x102 - 2*x64, 64: x64, 77: 3, 82: -1, 91: x91, 93: -1, 95: 3, 97: x97, 102: x102}",
    "3.10": "{29: -x91*(2*x34 - x97)/8, 34: x34, 42: -x91, 45: 1, 52: -1, 54: x102 + x97, 64: -x97/2, 77: 3, 82: -1, 91: x91, 93: -1, 95: 3, 97: x97, 102: x102}",
    "3.11": "{29: x91*x97/4, 34: -x97/2, 42: -x91, 45: 1, 52: -1, 54: x54, 64: -x97/2, 77: 3, 82: -1, 91: x91, 93: -1, 95: 3, 97: x97, 102: x102}",
    "3.12": "{36: x36, 42: 2*x91*(x95 - 1)/(x95 + 1), 45: 1, 52: 2 - x95, 54: x102, 77: 1 - 2*x95, 82: 2 - x95, 91: x91, 93: -1, 95: x95, 97: x102*(3*x95 - 1)/(x95 - 3), 102: x102}",
    "3.13": "{42: x42, 45: 1, 52: 2 - x95, 54: x102, 77: -(x42*x95 + x42 + x91)/x91, 82: 2 - x95, 91: x91, 93: -1, 95: x95, 97: x102*(x42 + x91)*(x95 + 1)/(x91*(x95 - 3)), 102: x102}",
    "3.14": "{36: x36, 42: x42, 45: 1, 52: (x95 + 3)/2, 54: x102, 77: -(x95 - 1)/2, 82: (x95 + 3)/2, 91: 2*x42*(x95 + 1)/(x95 - 3), 93: -1, 95: x95, 97: -x102*(3*x95 - 1)/(x95 + 5), 102: x102}",
    "3.15": "{42: x42, 45: 1, 52: (x42*x95 + x42 + 3*x91)/x91, 54: x102, 77: -(x42*x95 + x42 + x91)/x91, 82: (x42*x95 + x42 + 3*x91)/x91, 91: x91, 93: -1, 95: x95, 97: -x102*(x42 + x91)*(x95 + 1)/(x42*x95 + x42 + 4*x91), 102: x102}",
    "3.16": "{42: -x91, 45: 1, 47: -x91*(3*x95 - 5)/(x95 + 1), 52: 2 - x95, 54: x54, 77: x95, 82: 2*x95 - 3, 91: x91, 93: -1, 95: x95, 102: -2*x54*(x95 - 1)/(x95 - 3), 109: x109}",
    "3.17": "{42: -x91, 45: 1, 47: x91*(3*x95 - 5)/(x95 + 1), 52: 2*x95 - 3, 54: -2*x102*(x95 - 1)/(x95 - 3), 77: x95, 82: 2 - x95, 91: x91, 93: -1, 95: x95, 102: x102, 109: x109}",
    "4.0": "{29: x29, 42: -x91, 52: 1, 54: x102, 77: -1, 82: 1, 91: x91, 95: -1, 102: x102}",
    "4.1": "{42: -x91, 47: x91*(x82 - 1), 52: 1, 54: x54, 77: -1, 82: x82, 91: x91, 95: -1, 102: x54*x82}",
    "4.2": "{36: x36, 42: 2*x91, 52: 1, 54: x102, 77: 2, 82: 1, 91: x91, 95: -1, 97: 3*x102, 102: x102}",
    "4.3": "{42: x77*x91, 52: 1, 54: x102, 77: x77, 82: 1, 91: x91, 95: -1, 97: x102*(x77 + 1), 102: x102}",
    "4.4": "{42: -x91, 47: x91*(x95 + 1)/x95, 52: 1, 54: x54, 77: x95, 82: -x95, 91: x91, 95: x95, 102: -x54*x95}",
    "4.5": "{36: x36, 42: x91/2, 52: 1, 54: x102, 77: -1, 82: 1, 91: x91, 95: 2, 97: -3*x102, 102: x102}",
    "4.6": "{42: x42, 52: 1, 54: x102, 77: -1, 82: 1, 91: x42*x95, 95: x95, 97: -x102*(x95 + 1), 102: x102}",
    "4.7": "{42: -x91, 47: 3*x91, 52: 1, 54: -2*x102, 77: 1/2, 82: -1/2, 91: x91, 95: 1/2, 102: x102, 109: x109}",
    "4.8": "{42: -x91, 47: -3*x91, 52: 1, 54: -x102/2, 77: -1, 82: -2, 91: x91, 95: -1, 102: x102, 109: x109}",
    "5.0": "{12: (x40 - x71)/2, 38: x38, 40: x40, 45: 1, 52: 1, 71: x71, 77: 1, 82: 1, 93: -1, 95: 1}",
    "5.1": "{12: x12, 40: x40, 45: 1, 52: 1, 71: x71, 77: 1, 82: 1, 93: -1, 95: 1}",
    "6.0": "{12: 1, 27: x47, 29: -3*x47**2/16, 36: x36, 38: -2, 40: x71 + 2, 42: -x47*(x71 + 2)/2, 47: x47, 71: x71, 91: x47*x71/2}",
    "6.1": "{12: 1, 36: x36, 38: x38, 40: x71 + 2, 71: x71}",
    "6.2": "{12: 1, 29: 9*x47**2/16, 36: x36, 38: 2/3, 40: x71 + 2, 42: 3*x47*(x71 + 2)/2, 47: x47, 71: x71, 91: -3*x47*x71/2}",
    "6.3": "{12: 1, 29: x29, 36: x36, 38: 2, 40: x71 + 2, 42: -x91, 71: x71, 91: x91}",
    "6.4": "{12: 1, 27: x27, 36: x36, 40: x71, 42: -x91, 71: x71, 91: x91}",
    "6.5": "{12: 1, 29: x47**2/4, 36: x36, 40: x71, 42: x47 - x91, 47: x47, 71: x71, 91: x91}",
    "6.6": "{12: 1, 29: x29, 36: x36, 40: x71 - 2, 71: x71}",
    "6.7": "{12: 1, 36: x36, 40: x40, 71: x71}",
    "6.8": "{12: 1, 29: -(6*x102*x36 - x91**2)/4, 34: x102, 36: x36, 38: 2/3, 40: 1, 42: x91, 47: 2*x91/3, 54: -x102, 64: x102, 71: -1, 91: x91, 97: 4*x102, 102: x102}",
    "6.9": "{12: 1, 29: x29, 34: -x97/2, 38: 2, 40: x71 + 2, 54: x71*x97/2, 64: -x97/2, 71: x71, 97: x97, 102: x97*(x71 + 2)/2}",
    "6.10": "{12: 1, 29: x36*x97/4, 34: -x97/2, 36: x36, 40: x71 + 4, 54: x97*(x71 + 2)/2, 64: -x97/2, 71: x71, 97: x97, 102: x97*(x71 + 2)/2}",
    "7.0": "{36: x36, 38: 1, 40: x71, 71: x71}",
    "8.0": "{14: x14, 29: x29, 36: x36, 40: 1, 71: 1}",
    "8.1": "{27: x27, 29: x29, 36: x36, 40: 1, 71: 1}",
    "8.2": "{14: x91/2, 27: -x91/2, 29: x29, 36: x36, 40: 1, 47: x91, 71: 1, 91: x91}",
    "8.3": "{14: -x91/2, 27: x91/2, 29: x29, 36: x36, 40: 1, 47: x91, 71: 1, 91: x91}",
    "8.4": "{29: x29, 36: x36, 40: 1, 54: x102, 71: 1, 102: x102}",
    "8.5": "{36: x36, 40: 1, 54: x102, 71: x71, 97: -x102*(x71 - 1)/(x71 + 1), 102: x102}",
    "9.0": "{36: x36, 54: x102, 71: 1, 97: -x102, 102: x102}",
}


def cover(i, gs, allj):
    fix = {X[k]: S.sympify(v) for k, v in cases[i].items()}
    vv = [X[k] for k in I if X[k] not in fix]
    eq = [S.expand(f.xreplace(fix)) for f in allj]
    rr = []
    for h in gs.values():
        full = {X[k]: h.get(k, S.Integer(0)) for k in I}
        assert all(
            not S.cancel(full[x] - S.sympify(y).xreplace(full)) for x, y in fix.items()
        )
        rr.append({x: full[x] for x in vv if full[x] != x})
    power = prove(vv, eq, rr)
    assert power <= 2
    return dict(key=i, size=len(gs), power=power)


def action(allj):
    D, S1, S2, S3 = S.Matrix(
        [
            [X[j] for j in row]
            for row in [
                [12, 38, 40, 71],
                [19, 45, 52, 77],
                [62, 93, 95, 82],
                [69, 100, 107, 89],
            ]
        ]
    ).tolist()
    triples = S.Matrix(
        [
            D,
            [S1[0] - S2[0], S1[1] + S2[1], S2[2] - S1[2], S1[3] - S2[3]],
            [-S3[0], S3[1], -S3[2], S3[3]],
        ]
    )
    for i in range(4):
        x, y, z = triples[:, i]
        assert triples[:, i].jacobian(Z) * A * Z == S.Matrix([0, 2 * x, y])
        assert triples[:, i].jacobian(Z) * B * Z == S.Matrix([y, 2 * z, 0])

    def sub(T, a):
        return T.extract([I.index(i) for i in a], range(len(I))) * Z

    assert sub(N, [14, 27, 29, 42, 54]) == S.Matrix(
        [X[19], X[62], X[34] + X[64], X[45] + X[77], X[89]]
    )
    assert sub(M, [34, 64, 29, 42, 54, 14, 47, 91]) == S.Matrix(
        [X[19], -X[62], X[14] - X[27], -X[40], X[45] + X[52], -X[12], -X[38], X[71]]
    )
    ws = {}
    for i in [0, 1]:
        g = S.eye(5)
        j = i + 3
        g[i, i] = g[j, j] = 0
        g[i, j] = 1
        g[j, i] = -1
        ws[i] = pullback(5, g, {k: X[k] for k in I if not any(W[k])})
    ids = [45, 93, 52, 95, 77, 82]
    assert [ws[0][k] for k in ids] == [X[93], X[45], -X[82], -X[77], -X[95], -X[52]]
    assert [ws[1][k] for k in ids] == [-X[93], -X[45], X[95], X[52], X[82], X[77]]
    # The seven-dimensional subgroup preserving the affine section numbered zero.
    p = vec({i: cases[0].get(i, X[i]) for i in I})
    for index in [2, 12, 4, 7, 5, 9, 14]:
        y = L[index] * p
        assert not y[29].free_symbols
        z = y - y[29] * p
        assert all(not z[i] for i in zero)
        assert z[14] == z[27] and z[34] == -z[64] and z[29] == 0
    # Jacobi on the nilpotent horizontal stratum, with all other layers set to zero.
    fix = {X[i]: S.sympify(v) for i, v in nil.items()} | {
        X[i]: S.Integer(0) for i in I if W[i][2] < 0
    }
    vv = [X[i] for i in I if X[i] not in fix]
    eq = [S.expand(f.xreplace(fix)) for f in allj]
    base = {X[62]: S.Integer(0), X[93]: -X[95], X[82]: X[95]}
    power = prove(
        vv, eq, [base | {X[38]: S.Integer(0)}, base | {X[40]: 2 * X[12] + X[71]}]
    )
    assert power <= 2
    return power


def torus(h):
    p = S.Matrix([h.get(i, 0) for i in I])
    for j, root in [(2, A), (12, B)]:
        Y = S.Matrix.hstack(*(k * p for k in [root, N, M]))
        E = S.Matrix.hstack(p, Y, *(L[k].extract(I, I) * p for k in [5, 9, 14]))
        r, s = rk(Y), rk(E)
        if 4 + r - s >= 2:
            return dict(status="higher", root=j, ranks=[r, s])
    raise AssertionError(h)


def line(h):
    p = vec(h)
    xs = sorted(p.free_symbols, key=str)
    assert len(xs) == 6
    assert not pp(26, 26) and not any(pp(*sorted([i, 26])) for i in h)
    vals = {x: S.Integer(7 + 11 * j) for j, x in enumerate(xs)}
    z = fpoint(h, vals)
    cols = (
        raw(z) + [z] + [fpoint({i: v.diff(x) for i, v in h.items()}, vals) for x in xs]
    )
    assert len(span(cols)) == 15 and len(span(cols + [{26: F(1)}])) == 16
    return dict(status="line", direction=26)


def degeneration(k, h):
    t, v = S.symbols("t v")
    a, b, d, e, f, c = [h.get(i, S.Integer(0)) for i in [14, 27, 47, 91, 29, 36]]
    # k0 layer from a common adjoint vector
    A, R, D, P, Y, u = 0, 0, 0, 0, 0, 0
    sub = {}
    if k == "6.3":
        P = X[71]
        A, R, D = 1, 2 + c * t, P + 2
        Y = (v * t) ** 2
        l, m = 1 / t, 0
        r = (R * v - e) * t / 2
        q = r + e * t
        p = r
        sub = {X[29]: v * v}
    elif k in ["6.4", "6.5"]:
        A, P = 1, X[71]
        D = P - c * t
        l, m = 1 / t, b / 2
        Y = ((b + d) * t / (2 + c * t)) ** 2
        u = b * t / 2
        r = (m * P - e) * t / 2
        q = -r
        p = r + d * t
    elif k == "8.4":
        sub = {X[102]: -v * v}
        l, m = 1 / t**2, 0
        Y = v * v * t * t
        D, A, P = 1, f * t * t / v**2, 1 + c * t * t
        u = (2 * A + c * t * t) * v * t / 2
        r = p = q = 0
    else:
        assert k in ["8.0", "8.1", "8.2", "8.3"]
        j = b - a
        g = -4 * f / (c * j * j)
        l, m = 1 / (g * t * t), j / (2 * t)
        A, D, P = t, 1, 1 + c / l
        Y = (j / (l * (2 * t + c / l))) ** 2
        u = (a + b) / (2 * l)
        r = (m * P - e) / (2 * l)
        q = -r
        p = r + d / l
    assert S.cancel(Y) != 0
    U = {
        12: A,
        38: R,
        40: D,
        71: P,
        19: u,
        62: u,
        45: -q,
        93: q,
        52: r,
        95: r,
        77: p,
        82: p,
        69: A * Y,
        100: -R * Y,
        107: D * Y,
        89: -P * Y,
    }
    return t, sub, {i: S.cancel(value) for i, value in U.items()}, l, m


def checkdeg(k, h, es):
    t, sub, U, l, m = degeneration(k, h)
    s = {X[i]: U.get(i, S.Integer(0)) for i in I}
    for f in es:
        assert not S.cancel(f.xreplace(s)), (k, f)
    p = vec(U)
    V = l * L[4] + m * L[7]
    w = p + V * p + V * V * p / 2
    assert not any(V * V * V * p)
    dest = {i: x.xreplace(sub) for i, x in h.items()}
    for i, x in enumerate(w):
        y = S.cancel(x).subs(t, 0)
        assert not S.cancel(y - dest.get(i, 0)), (k, i, x, y, dest.get(i, 0))
    return dict(status="degeneration", square_cover=bool(sub))


DEGEN = ["6.3", "6.4", "6.5", "8.0", "8.1", "8.2", "8.3", "8.4"]


def compute():
    assert NN[18] == (1, 0, 0)
    allj = jacobi(I)
    act = action(allj)
    gs = {k: S.sympify(v) for k, v in GRAPHS.items()}
    assert len(gs) == 68
    cuts = [
        cover(i, {k: v for k, v in gs.items() if k.startswith(f"{i}.")}, allj)
        for i in range(10)
    ]
    records = {}
    for k, h in gs.items():
        if k.startswith("0."):
            r = line(h)
        elif k in DEGEN:
            r = checkdeg(k, h, allj)
        elif not spans_plane(h):
            r = dict(status="collinear")
        else:
            r = torus(h)
        records[k] = r
    assert Counter(r["status"] for r in records.values()) == dict(
        collinear=23, higher=35, line=2, degeneration=8
    )
    return dict(
        nilpotent_power=act,
        cuts=cuts,
        records=records,
        totals=Counter(r["status"] for r in records.values()),
    )


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--certificate", type=Path, default=DEST)
    a = cli.parse_args()
    assert __debug__
    s = json.dumps(compute(), sort_keys=True, indent=2) + chr(10)
    if a.write:
        a.certificate.write_text(s)
    assert a.certificate.read_text() == s
    print("Verified all nonpositive strata of fixed plane (1,0,0).")
