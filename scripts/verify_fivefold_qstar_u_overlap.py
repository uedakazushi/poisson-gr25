#!/usr/bin/env python3
"""Ordinary intersections B_i x_{P_*^+} iota(B_j) over Q(sqrt(-1)).

Project the finite stabilizer action to the 22 weight-one normal coordinates.
On the common linear subspace all higher corrections vanish by direct
Schouten brackets. Restrict the equations of both graphs on this subspace.
"""

from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json

import sympy as S

import verify_fivefold_qstar_positive as Q
import verify_intrinsic_orbit_action as A

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_u_overlap.json")
a, d, e, r, ell, q, s, t = parameters = S.symbols("a d e r l q s t")


def sparse(column):
    return {i: c for (i, _), c in column.todok().items()}


def encode(column):
    return [[i, str(c)] for i, c in sorted(sparse(column).items())]


def chart(column, E):
    return Q.V.combine({i: Q.F(str(c)) for i, c in sparse(column).items()}, E)


def graph():
    x = S.zeros(22, 1)
    x[0], x[3], x[9] = a, d, d
    x[1], x[11], x[15] = e, e, e
    x[2], x[4], x[12], x[16] = -r, -r, 2 * r, r
    x[17], x[18], x[19], x[20] = ell, q, s, t
    y = S.zeros(7, 1)
    y[0], y[5] = -(d**2), -(4 * a + d) * s + (2 * a + d) * t - 4 * r * ell
    common = r * q - e * t
    equations = [
        [common, (2 * a + d) * q + t**2, (2 * a + d) * e + r * t],
        [common, s - t],
        [common, e, r],
    ]
    return x, y, equations


def compute():
    E, weights, [origin], _, basis, _ = Q.local_basis()
    _, _, _, fields = Q.C.C.chart_model()
    N = S.SparseMatrix(
        126,
        22,
        {
            (i, j): S.Rational(str(c))
            for j, row in enumerate(basis)
            for i, c in row.items()
        },
    )
    qstar = S.eye(126)[:, 125] - S.eye(126)[:, 103]
    assert chart(qstar, E) == origin
    zeta = (1 + S.I) / S.sqrt(2)
    B = S.Matrix([[0, 1], [1, 0]])
    W = A.pullback_matrix(5, S.diag(zeta * B, -zeta, B / zeta))
    assert W * qstar == qstar and all(weights[i] == weights[j] for i, j in W.todok())
    # The symmetric lower block has chart Lie indices 5,6,7.
    blocks = [{(4, 1): 1}, {(4, 0): 1, (3, 1): 1}, {(3, 0): 1}]
    orbit = []
    for j, block in enumerate(blocks, 5):
        action = A.lie_action(5, S.SparseMatrix(5, 5, block))
        assert all(weights[i] == weights[k] + 1 for i, k in action.todok())
        v = action * qstar
        assert chart(v, E) == Q.P.lie_derivative(fields[j], origin)
        orbit.append(v)
    full = S.Matrix.hstack(N, *orbit)
    assert full.rank() == 25

    x, y, equations = graph()
    image = full.gauss_jordan_solve(W * N * x)[0].applyfunc(S.expand)
    assert (full * image - W * N * x).applyfunc(S.expand).is_zero_matrix
    normal = image[:22, :]
    gauge = image[22:, :]
    assert (-S.I * normal).applyfunc(S.expand) == S.Matrix(
        [a + d, r, -e, 0, -e, ell, s, q, 0, -d, -t, r, 2 * e, 0, 0, r, e, 0, 0, 0, 0, 0]
    )
    assert gauge == S.Matrix([0, -S.I * d, 0])
    comparison = x.jacobian(parameters).row_join(-normal.jacobian(parameters))
    assert comparison.rank() == 13

    # Unprimed coordinates on B_i and primed ones on B_j, before iota.
    left = dict(zip(parameters, (a, 0, e, r, 0, 0, 0, 0), strict=True))
    right = dict(
        zip(parameters, (-S.I * a, 0, -S.I * r, -S.I * e, 0, 0, 0, 0), strict=True)
    )
    kernel = S.Matrix([*left.values(), *right.values()]).jacobian([a, e, r])
    assert kernel.rank() == 3 and (comparison * kernel).is_zero_matrix
    assert y.xreplace(left).is_zero_matrix and y.xreplace(right).is_zero_matrix
    assert gauge.xreplace(right).is_zero_matrix
    center = N * x.xreplace(left)
    assert W * N * x.xreplace(right) == center
    family = [origin] + [chart(center.diff(v), E) for v in (a, e, r)]
    for u, v in combinations_with_replacement(family, 2):
        assert not Q.P.sparse_column(Q.P.linearized(u, v))

    ideals = []
    for i, I in enumerate(equations, 1):
        row = []
        for j, J in enumerate(equations, 1):
            restrictions = [f.xreplace(left) for f in I] + [
                f.xreplace(right) for f in J
            ]
            basis = list(S.groebner(restrictions, a, e, r, domain=S.QQ_I))
            expected = (
                [e, r]
                if 3 in (i, j)
                else ([a * e] if i == 1 else []) + ([a * r] if j == 1 else [])
            )
            assert basis == expected
            row.append(list(map(str, basis)))
        ideals.append(row)
    return dict(
        parameters=list(map(str, parameters)),
        x=encode(x),
        y=encode(y),
        equations=[list(map(str, I)) for I in equations],
        orbit_Euler=[encode(v) for v in orbit],
        weight_one_image=encode(normal),
        orbit_coefficients=encode(gauge),
        comparison_rank=13,
        left=list(map(str, left.values())),
        right=list(map(str, right.values())),
        center_Euler=encode(qstar + center),
        all_center_brackets_zero=True,
        intersection_ideals=ideals,
    )


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print(
        "PASS: B_i and iota(B_j), linear comparison rank 13, all nine ordinary intersections."
    )
