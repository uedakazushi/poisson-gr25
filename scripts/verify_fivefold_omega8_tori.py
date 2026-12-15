#!/usr/bin/env python3
"""Identify E3 and E8 over Omega_8 and certify the eight branches at R_*(0)."""

from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json

import sympy as S

import verify_intrinsic_orbit_action as A
from verify_fivefold_omega8_samples import E, L, P, Q, V, lie, raw
from verify_fivefold_omega8_open import ranks
from verify_fivefold_torus_exhaustion import W, ids, jacobi

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_tori.json")

R = {29: -8, 52: -1, 77: 1, 82: -1, 95: 1}
T = {19: 1, 45: -1, 52: 2, 62: -1, 77: -6, 82: 4, 93: 1, 95: -4, 103: 8}
I = [19, 29, 45, 52, 62, 77, 78, 82, 93, 95]
Y = [45, 77, 82, 93, 95]
OMEGA = S.zeros(5)
OMEGA[0, 3] = OMEGA[1, 4] = 1
OMEGA = OMEGA - OMEGA.T


def encode(row):
    return {str(i): str(x) for i, x in sorted(row.items()) if x}


def exact_pullback(g, row):
    assert g.T * OMEGA * g == OMEGA and g.det() == 1
    return A.pullback(5, g, {i: S.Rational(str(p)) for i, p in row.items()})


def conjugations():
    # First use a rational symplectic frame. Only one nonzero character
    # needs a final diagonal rescaling.
    g3 = (
        S.Matrix(
            [
                [-24, -6, 0, 4, -8],
                [24, 12, 0, 4, -16],
                [48, 27, 24, 0, 28],
                [-96, -12, 0, -16, 16],
                [24, 24, 0, -4, 32],
            ]
        )
        / 24
    )
    g8 = (
        S.Matrix(
            [
                [-3, 6, 0, -12, -2],
                [-3, 18, 0, 12, 6],
                [-8, 12, 24, 216, -40],
                [18, 0, 0, -144, -12],
                [0, -36, 0, 24, 24],
            ]
        )
        / 24
    )
    data = {}
    for name, at, g, target, j, c, chi, diagonal, expected in (
        ("E3", dict(k=2, B=-5, z=4), g3, R, 29, 6, (0, 0, -2), -32, (13, 14, 107)),
        ("E8", dict(k=2, r=3, t=2), g8, T, 103, -6, (-1, -1, -2), -3, (13, 14, 108)),
    ):
        v = raw(name, **at)
        tensor = V.combine(v, E)
        assert not P.sparse_column(P.linearized(tensor, tensor))
        moved = exact_pullback(g, v)
        assert W[j] == chi and all(W[i] == (0, 0, 0) for i in target if i != j)
        assert {
            i: x * (diagonal if i == j else 1) / c for i, x in moved.items()
        } == target
        orbit = [P.sparse_column(P.lie_derivative(F, tensor)) for F in lie]
        reports = [
            ranks(orbit),
            ranks(orbit + [P.sparse_column(tensor)]),
            ranks([P.sparse_column(P.linearized(tensor, U)) for U in E]),
        ]
        assert tuple(m["rank"] for m in reports) == expected
        data[name] = dict(
            parameters=at,
            coefficients=encode(v),
            frame=[[str(x) for x in row] for row in g.tolist()],
            moved=encode(moved),
            index=j,
            character=list(chi),
            character_value=diagonal,
            divisor=c,
            normalized=encode(target),
            G=reports[0],
            H=reports[1],
            jacobi=reports[2],
        )
    return data


def fixed_slice():
    assert ids("001") == I
    tensor = V.combine(R, E)
    J = [P.sparse_column(P.linearized(tensor, v)) for v in E]
    assert L.rank(J) == 107 and L.rank([J[i] for i in I]) == 3
    # Remove the two invariant orbit directions by fixing E29, E52.
    orbit = [P.sparse_column(P.lie_derivative(field, tensor)) for field in lie]
    orbit.append(P.sparse_column(tensor))
    fixed = [P.sparse_column(E[i]) for i in I if i not in (29, 52)]
    assert L.rank(orbit) == 14 and L.rank(orbit + fixed) == 22
    x = {i: S.Symbol("x" + str(i)) for i in I}
    params = [x[i] for i in Y]
    variations = {x[i]: R.get(i, 0) + (0 if i in (29, 52) else x[i]) for i in I}
    equations = [p.xreplace(variations).expand() for p in jacobi(I)]
    assert len(equations) == 13
    G = S.groebner(
        equations, *[x[i] for i in I if i not in (29, 52)], domain=S.QQ, order="grlex"
    )
    a, b, c, d, e = params
    cut = {x[19]: a + b / 2, x[62]: c / 2 - d + e / 2, x[78]: 0}
    assert all(not G.reduce(i - p)[1] for i, p in cut.items())
    polys = [S.Poly(p.xreplace(cut), *params) for p in equations]
    polys = [p for p in polys if p]
    assert all(p.is_homogeneous and p.total_degree() == 2 for p in polys)
    return params, polys


def lines():
    W1 = S.eye(5)[[0, 4, 2, 3, 1], :]
    W1[4, 1] = -1
    W2 = S.eye(5)[[1, 0, 2, 4, 3], :]
    # Directions of the actual affine lines R_0(d), R_2(d).
    derivs = [
        {19: -1, 45: -1, 52: 2, 62: 1, 77: -2, 93: 1, 95: 4},
        {19: 1, 45: 1, 52: -2, 62: -1, 77: 2, 93: 3, 95: 4},
    ]
    dirs = []
    for direction in derivs:
        for f, u in (
            [(0, 0), (0, 1), (1, 0), (2, 0)]
            if direction == derivs[0]
            else [(0, 0), (0, 1), (1, 0), (1, 1)]
        ):
            g = W1**u * (W2 * W1) ** f
            center = exact_pullback(g, R)
            tangent = exact_pullback(g, direction)
            assert set(center) <= set(I) and set(tangent) <= set(I)
            # E29 can be fixed independently by the complementary torus.
            assert center[29] and center[52] and not tangent.get(29, 0)
            assert not center.get(78, 0) and not tangent.get(78, 0)
            for i in I:
                if i != 29:
                    assert center.get(i, 0) == -center[52] * R.get(i, 0)
            v = [tangent.get(i, 0) + tangent.get(52, 0) * R.get(i, 0) for i in Y]
            assert v[0]
            dirs.append([S.Rational(x) / v[0] for x in v])
    return dirs


def coefficient_rank(polys, params, d):
    mon = [S.prod(p) for p in combinations_with_replacement(params, d)]
    return S.Matrix([[f.coeff_monomial(x) for x in mon] for f in polys]).rank()


def certify_ring():
    params, polys = fixed_slice()
    dirs = lines()
    assert all(
        not f.eval(dict(zip(params, v, strict=True))) for f in polys for v in dirs
    )
    assert coefficient_rank(polys, params, 2) == 7
    cubics = [f * S.Poly(x, *params) for f in polys for x in params]
    cubics.extend(
        S.Poly(params[0] * x * y, *params)
        for x, y in combinations_with_replacement(params, 2)
    )
    assert coefficient_rank(cubics, params, 3) == 35
    assert S.Matrix(dirs).rank() == 5
    assert (
        S.Matrix(
            [[u * v for u, v in combinations_with_replacement(row, 2)] for row in dirs]
        ).rank()
        == 8
    )
    assert [S.Matrix(group).rank() for group in (dirs[:4], dirs[4:])] == [3, 4]
    return dict(
        fixed_indices=I,
        jacobi_ranks=[107, 3],
        orbit_and_slice_rank=22,
        coordinates=Y,
        quadrics=list(map(lambda p: str(p.as_expr()), polys)),
        quadric_rank=7,
        cubic_rank_with_first_coordinate=35,
        lines=[[str(x) for x in row] for row in dirs],
        linear_and_quadratic_evaluation_ranks=[5, 8],
        span_dimensions=[3, 4],
    )


def compute():
    return dict(points=conjugations(), R_ring=certify_ring())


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
    print("PASS: E3 and E8, the eight lines at R_*(0) and the four axes at p")
