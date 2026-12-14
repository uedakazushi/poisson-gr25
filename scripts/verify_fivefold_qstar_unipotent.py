#!/usr/bin/env python3
"""Three new 16-components through q*, their generic rings and constant image."""

from argparse import ArgumentParser
import json

import sympy as S

from verify_fivefold_qstar_rank_one import CTX, P, Q, V, graph, rank, restore
from verify_fivefold_qstar_omega18 import matrix_from_lie, pfaffian
from verify_fivefold_qstar_pencils import evaluate

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_unipotent.json")
# A polynomial full Jacobi tangent vector along the middle plane.
# Rows list Euler coefficients, in the order 1, a, d, a^2, ad.
EXTRA = (
    {
        2: -2, 3: 6, 5: 2, 6: 6, 11: 8, 12: 2, 14: -8,
        16: -6, 17: -54, 20: -6, 21: 2, 25: -6, 26: -192, 27: -2,
        28: -6, 30: 60, 31: -2, 32: -16, 33: 6, 34: 48, 35: -2,
        39: -48, 40: -2, 44: 10, 47: 16, 48: -24, 49: -4, 50: 48,
        51: 9, 53: -1, 54: 48, 61: -6, 65: 8, 67: 2, 69: 2,
        74: -6, 75: 8, 79: 8, 81: 8, 83: -6, 85: -10, 89: 6,
        91: 8, 92: -8, 94: -3, 101: -1, 105: -6, 107: -8, 108: -48,
        109: 2, 110: 2, 116: -24, 117: -8, 118: 10, 120: 8, 124: 12,
    },
    {
        2: -4, 3: 4, 5: 4, 6: 16, 11: 8, 12: 8, 14: -8,
        16: -4, 17: -4, 20: -4, 21: 8, 25: -4, 27: -8, 28: -4,
        30: 8, 31: -4, 32: -36, 33: 4, 35: -4, 36: -96, 40: -20,
        44: -4, 46: -96, 47: 32, 49: 8, 51: 15, 53: 1, 61: -4,
        65: 16, 67: 4, 69: 12, 71: -12, 74: -4, 75: 8, 79: 8,
        81: 20, 83: -10, 85: -4, 89: 4, 91: 20, 92: -20, 94: -11,
        101: 5, 105: -4, 107: -16, 109: 4, 110: 12, 116: -24, 117: -8,
        118: 4, 120: 8,
    },
    {
        6: 24, 11: 22, 12: 40, 14: -22, 21: 14, 36: -192, 40: -64,
        42: 12, 44: -16, 46: -192, 47: 32, 49: 16, 51: 18, 53: -2,
        71: -24, 75: 16, 79: 16, 81: 40, 83: -18, 85: -32, 92: -8,
        101: 6, 105: -8, 116: -48, 117: -16, 118: 32, 120: 16,
    },
    {
        6: 8, 12: -24, 21: 8, 27: -8, 32: -24, 40: 16, 47: 16,
        51: 6, 53: 2, 71: -8, 81: -24, 83: -4, 91: 8, 92: -24,
        94: -6, 101: 2,
    },
    {
        6: 16, 11: -12, 12: -48, 14: 12, 21: 20, 27: -16, 40: 32,
        42: -8, 47: 32, 51: 12, 53: 4, 71: -16, 81: -48, 83: 4,
        92: -48, 101: 4,
    },
)


def subfamily(i, model):
    free = ((1, 2), (0, 3), (0,))[i]
    u = [CTX.constant(1)] * 5 + [CTX.constant(0)]
    for j in free:
        u[j] = CTX.gen(j)
    z = [p.compose(*u) for p in graph(i)]
    return free, restore(model, z)


def constant_image(q):
    assert not pfaffian(q, 0, 1, 2, 3) and not pfaffian(q, 0, 1, 2, 4)
    A, B, C, D, E, F, G, H, I = [
        P.entry(q, i, j) for i, j in (
            (0, 1), (0, 2), (1, 2), (0, 3), (0, 4),
            (1, 3), (1, 4), (2, 3), (2, 4)
        )
    ]
    add, mul = P.add, P.mul
    # det M for the matrix with rows (A,-F,D), (B,-H-G,E+F), (C,-I,G).
    x = add(mul(I, add(E, F)), mul(G, add(H, G)), -1)
    y = add(mul(B, G), mul(C, add(E, F)), -1)
    z = add(mul(C, add(H, G)), mul(B, I), -1)
    assert not add(add(mul(A, x), mul(F, y)), mul(D, z))


def component(i, model, lie):
    free, coeff = subfamily(i, model)
    basis = model["E"]
    u = V.combine(coeff, basis)
    assert not P.sparse_column(P.linearized(u, u))
    constant_image(u)

    b = CTX.gen(1) if i == 0 else CTX.constant(1)
    action = [
        P.sparse_column(P.lie_derivative(lie[j], u))
        for j in (0, 3, 5, 10)
    ]
    X, Y, Z, T = action
    assert all(
        not (Y.get(k, 0) - b * X.get(k, 0) - b**2 * Z.get(k, 0))
        for k in set(X) | set(Y) | set(Z)
    )
    if i != 2:
        assert not T

    at = (1,) * 6
    val = V.combine({j: p(*at) for j, p in coeff.items()}, basis)
    action = [P.lie_derivative(f, val) for f in lie]
    origin = (0,) * 5
    assert evaluate(val, origin) == {1: 1, 9: 1}
    _, evaluation = rank([evaluate(t, origin) for t in action + [val]], 7)
    columns = [P.sparse_column(t) for t in action]
    _, g = rank(columns, 14 if i == 2 else 13)
    columns.append(P.sparse_column(val))
    _, h = rank(columns, 15 if i == 2 else 14)
    for j in free:
        v = {k: p.derivative(j)(*at) for k, p in coeff.items()}
        columns.append(P.sparse_column(V.combine(v, basis)))
    _, total = rank(columns, 16)
    result = dict(
        euler={str(k): str(p) for k, p in sorted(coeff.items())},
        parameters=free,
        G=g,
        H=h,
        actual=total,
        evaluation=evaluation,
        pfaffians_and_det_zero=True,
    )
    if i == 1:
        a, d = CTX.gen(0), CTX.gen(3)
        mons = (CTX.constant(1), a, d, a * a, a * d)
        row = {}
        for m, v in zip(mons, EXTRA, strict=True):
            for j, c in v.items():
                row[j] = row.get(j, 0) + m * c
        assert not P.sparse_column(P.linearized(u, V.combine(row, basis)))
        t = V.combine({j: p(*at) for j, p in row.items()}, basis)
        _, result["with_extra"] = rank(columns + [P.sparse_column(t)], 17)
        jac = [P.sparse_column(P.linearized(val, e)) for e in basis]
        _, result["augmented"] = rank(
            jac + [P.sparse_column(P.linearized(t, t))], 110
        )
    return result


def resultant():
    D, E, F, G, H, I = S.symbols("D E F G H I")
    v = S.Matrix([-F, -H - G, -I])
    w = S.Matrix([D, E + F, G])
    N = S.Matrix([[H, -F, D], [I, -G, E], list(v.cross(w))])
    syl = S.Matrix([list(v) + [0], [0] + list(v), list(w) + [0], [0] + list(w)])
    assert S.expand(N.det() + syl.det()) == 0


def compute():
    resultant()
    for j, entries in [
        (0, {(0, 1): 1, (4, 3): -1}), (3, {(0, 3): 1}),
        (5, {(4, 1): 1}), (10, {(2, 3): 1}),
    ]:
        assert matrix_from_lie({j: 1}).todok() == entries
    source, model = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    _, _, _, lie = Q.C.C.chart_model()
    return [component(i, model, lie) for i in range(3)]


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
    print("PASS: three 16-components with unipotent stabilizers")
