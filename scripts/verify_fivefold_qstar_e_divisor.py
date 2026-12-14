#!/usr/bin/env python3
"""The vertical Lie minor and the ordinary E1/E2 intersection over q_*."""

from argparse import ArgumentParser
from itertools import permutations
import json

import flint
from verify_fivefold_qstar_omega18 import matrix_from_lie
from verify_fivefold_qstar_rank_one import P, Q, V, rank, restore

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_e_divisor.json")
CTX = flint.fmpq_mpoly_ctx.get(tuple("abcerst"))
AT = (1, 2, 1, 1, 1, 3, 1)
VERTICAL = (8, 9, 14, 10, 11)


def graph():
    a, b, c, e, r, s, t = CTX.gens()
    z = [CTX.constant(0)] * 29
    z[0], z[3], z[6], z[15], z[16], z[19], z[24] = a, b, c, e, r, s, t
    z[1] = z[11] = e
    z[2] = z[4] = -r
    z[9], z[12] = -2 * a, 2 * r
    z[22], z[25], z[26], z[27] = 2 * t + 2 * a * b - c * s, -c * s, -b * c, b * s
    return z


def vertical_minor(tensor, lie):
    for i, j in zip((8, 9, 10, 11), (0, 1, 3, 4), strict=True):
        assert matrix_from_lie({i: 1}).todok() == {(2, j): 1}
    assert matrix_from_lie({14: 1}).todok() == {
        (i, i): w for i, w in enumerate((1, 1, -4, 1, 1))
    }
    # Each row specifies a bivector component and a chart monomial.
    rows = [
        (k, tuple(int(j == i) for j in range(6)))
        for k, i in ((3, -1), (9, -1), (12, -1), (12, 4), (12, 3))
    ]
    cols = [P.sparse_column(P.lie_derivative(lie[j], tensor)) for j in VERTICAL]
    mat = [[col.get(row, CTX.constant(0)) for col in cols] for row in rows]
    det = CTX.constant(0)
    for p in permutations(range(5)):
        term = CTX.constant(1)
        for i, j in enumerate(p):
            term *= mat[i][j]
            if sum(j < k for k in p[:i]) % 2:
                term = -term
        det += term
    a, b, c, e, r, s, t = CTX.gens()
    u = t - c * s + 2 * e * r
    f = (b * c - 2 * r**2) * ((2 * a + b) * s - 2 * e**2) - u**2
    assert det == -160 * f
    assert not f(*AT) and f.derivative(1)(*AT) == 10
    return dict(
        columns=VERTICAL,
        rows=rows,
        matrix=[list(map(str, row)) for row in mat],
        determinant=str(det),
    )


def node(basis, lie, coeff):
    row = {k: p(*AT) for k, p in coeff.items() if p(*AT)}
    val = V.combine(row, basis)
    action = [P.sparse_column(P.lie_derivative(f, val)) for f in lie]
    _, g = rank(action, 13)
    span, h = rank(action + [P.sparse_column(val)], 14)
    cols = [P.sparse_column(P.linearized(val, v)) for v in basis]
    derivative, jac = rank(cols, 109)

    # Extend the orbit to the full tangent space. The last two normal
    # directions have zero squares and a nonzero mixed term in the cokernel.
    normals = []
    for j, relation in enumerate(derivative.relations):
        if span.add(P.sparse_column(V.combine(relation, basis)), 16 + j)[0]:
            normals.append(relation)
    assert len(normals) == 3
    x, y = (V.combine(v, basis) for v in normals[1:])
    for v in (x, y):
        assert not P.sparse_column(P.linearized(val, v))
        assert not derivative.solve(P.sparse_column(P.linearized(v, v)))[0]
    mixed = P.sparse_column(P.linearized(x, y))
    _, augmented = rank(cols + [mixed], 110)
    return dict(
        parameters=AT,
        G=g,
        H=h,
        jacobi=jac,
        tangent_pair=[Q.C.encode(v) for v in normals[1:]],
        squares_in_image=True,
        with_mixed=augmented,
    )


def compute():
    source, model = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    _, _, _, lie = Q.C.C.chart_model()
    z = graph()
    assert all(not p.compose(*z) for w in range(2, 6) for p in model["equations"][w])
    coeff = restore(model, z)
    tensor = V.combine(coeff, model["E"])
    assert not P.sparse_column(P.linearized(tensor, tensor))
    return dict(
        graph=list(map(str, z)),
        vertical=vertical_minor(tensor, lie),
        sample=node(model["E"], lie, coeff),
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
    print("PASS: E-divisor vertical determinant and full Jacobi node")
