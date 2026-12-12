#!/usr/bin/env python3
"""Four specializations of tangent directions on C^z_18 at q_* + E_113."""

from argparse import ArgumentParser
from collections import Counter
import json

import sympy as S

import verify_fivefold_s_zero_component as Z
import verify_intrinsic_orbit_action as A

CERTIFICATE = Z.CERTIFICATE.with_name("fivefold_qstar_113_tangent.json")


def samples():
    q = S.Rational
    return [
        (
            [0, -q(16, 625), q(836, 18125), q(4, 25), q(4, 25), 1],
            S.Matrix(
                [
                    [-q(1, 5), q(21, 145), 0, -q(76, 145), -1],
                    [-q(4, 5), q(84, 145), 0, q(11, 145), -1],
                    [0, 0, q(3, 2), -q(12, 29), q(3, 2)],
                    [0, q(4, 3), 0, q(5, 3), 0],
                    [0, -q(1, 3), 0, -q(5, 3), 0],
                ]
            ),
            q(27, 2),
            -9,
        ),
        (
            [2, -q(972, 625), q(3528, 625), q(54, 25), -q(96, 25), 1],
            S.Matrix(
                [
                    [-q(9, 5), -q(27, 5), 0, q(24, 5), -1],
                    [-q(6, 5), -q(18, 5), 0, q(21, 5), -1],
                    [3, 9, -q(3, 2), -6, q(3, 2)],
                    [0, -2, 0, -q(5, 3), 0],
                    [0, 3, 0, q(5, 3), 0],
                ]
            ),
            q(9, 34),
            q(13, 51),
        ),
        (
            [3, -q(1764, 625), q(123444, 18125), q(84, 25), -q(216, 25), 1],
            S.Matrix(
                [
                    [-q(14, 5), -q(224, 145), 0, q(486, 145), -1],
                    [-q(6, 5), -q(96, 145), 0, q(254, 145), -1],
                    [8, q(128, 29), -q(16, 3), -q(120, 29), q(8, 3)],
                    [0, -q(3, 4), 0, -q(5, 8), 0],
                    [0, q(7, 4), 0, q(5, 8), 0],
                ]
            ),
            q(512, 57),
            q(8, 19),
        ),
        (
            [3, -q(8281, 2500), q(1505971, 272500), q(91, 25), -q(209, 25), 1],
            S.Matrix(
                [
                    [-q(13, 5), -q(468, 545), 0, q(1597, 545), -1],
                    [-q(7, 5), -q(252, 545), 0, q(943, 545), -1],
                    [q(9, 2), q(162, 109), -3, -q(435, 218), q(3, 2)],
                    [0, -q(7, 6), 0, -q(5, 6), 0],
                    [0, q(13, 6), 0, q(5, 6), 0],
                ]
            ),
            q(216, 79),
            q(51, 158),
        ),
    ]


def sparse(vector):
    return {j: value for j, value in enumerate(vector) if value}


def positive_slice():
    """Check the first preimage and the four identities on the straightened chart."""
    swap = S.eye(5)
    swap[1, 1] = swap[4, 4] = 0
    swap[1, 4], swap[4, 1] = -1, 1
    pres = []
    for _, g, _, _ in samples():
        chart = swap * g.inv()[:, 3:]
        chart = chart * chart[3:, :].inv()
        assert chart[2, 0] == 1
        pres.append([[str(x) for x in row] for row in chart.tolist()])
    point = swap * samples()[0][1].inv()[:, 3:]
    point = point * point[3:, :].inv()
    assert point == S.Matrix(
        [[1, S.Rational(21, 29)], [S.Rational(21, 29), 0], [1, 0], [1, 0], [0, 1]]
    )
    t, a, b, c, d, u = Z.PARAMETERS
    X, Y, R, W, al, be = S.symbols("X Y R W alpha beta")
    k = d / (t + 1)
    A = u * W + t
    P = u * W**2 + (1 + t) * W + c
    J = al * R + be * W
    xy = (1 - t) * R * X
    xz = (1 - t) * W * X + d * X + R * Y * (1 + k * u)
    yz = -b + a * X + Y * (W + c + d + k * u * W)
    q = al**2 * xy + al * be * xz + be**2 * yz
    nx = al * u * R**3 + be * R**2 * (u * W + 1)
    ny = al * R**2 * A + be * R * P
    nz = al * R * ((W - k) * A - k) + be * ((W - k) * P - a * R)
    f = al * nx + be * ny
    g = al * ny + be * nz
    value = a * be**2 - c * al * be - (t + k * u) * al * J
    terms = [
        -be * q.diff(R) + al * q.diff(W),
        be**2 * q.diff(X) - al * be * q.diff(Y) - be**2 * value,
        f - R * (u * J**2 + (1 + t) * be * J + c * be**2),
        (W - k) * f - R * g - R**2 * value,
    ]
    assert all(S.cancel(z) == 0 for z in terms)
    return dict(
        inverse_images=pres,
        identities=len(terms),
    )


def compute():
    omega = S.zeros(5)
    omega[0, 3] = omega[1, 4] = 1
    omega -= omega.T
    D = A.lie_action(5, S.diag(1, 1, 1, 0, 0)) + 2 * S.eye(126)
    T = A.lie_action(5, S.diag(1, -1, 0, -1, 1))
    assert D.is_diagonal() and T.is_diagonal()
    weights = [int(x) for x in (3 * D + T).diagonal()]
    assert S.diag(*weights) == 3 * D + T
    order = sorted(range(126), key=lambda j: (weights[j], j))
    assert min(weights) == -3 and [j for j, w in enumerate(weights) if w == -3] == [122]
    scales = [-S.Rational(125, 27)] * 2 + [
        -S.Rational(125, 1024),
        -S.Rational(125, 432),
    ]
    results, bases = [], []
    for (params, g, v, ratio), scalar in zip(samples(), scales, strict=True):
        assert params[0] + 1 != 0 and g.det() and g.T * omega * g == omega
        sub = dict(zip(Z.PARAMETERS, params))
        inv = g.inv()

        def push(row):
            values = {j: x.subs(sub) for j, x in row.items()}
            moved = A.pullback(5, inv, {j: x for j, x in values.items() if x})
            return S.Matrix(
                [scalar * v ** D[j, j] * moved.get(j, 0) for j in range(126)]
            )

        family = Z.family()
        point = push(family)
        low = {j: x for j, x in sparse(point).items() if weights[j] <= 0}
        assert low == {103: -1, 113: 1, 125: 1}
        vectors = [point] + [L * point for L in A.lie_actions(5)]
        vectors += [
            push({j: x.diff(z) for j, x in family.items()}) for z in Z.PARAMETERS
        ]
        submatrix = S.Matrix.hstack(*vectors)[[122, 124, 105, 123, 103, 125, 113], :]
        assert submatrix.rank() == 7
        # RREF after sorting coordinates by torus weight. Each row can be
        # rescaled independently to retain its least-weight component.
        rows = S.Matrix.hstack(*vectors)[order, :].T
        assert rows.shape == (22, 126)
        reduced, pivots = rows.rref()
        assert len(pivots) == 18
        initial = S.zeros(18, 126)
        orders = []
        for j, col in enumerate(pivots):
            w = weights[order[col]]
            orders.append(w)
            for i, k in enumerate(order):
                if reduced[j, i]:
                    assert weights[k] >= w
                    if weights[k] == w:
                        initial[j, k] = reduced[j, i]
        assert initial.rank() == 18
        assert Counter(orders) == {-3: 1, -2: 1, -1: 2, 0: 3, 1: 5, 2: 3, 3: 2, 5: 1}
        assert sparse(initial[2, :]) == {105: 1, 115: ratio}
        assert sparse(initial[16, :]) == {109: 1, 119: ratio}
        bases.append(initial)
        results.append(
            dict(
                parameters=list(map(str, params)),
                pushforward_matrix=[[str(a) for a in r] for r in g.tolist()],
                Euler_scale=str(v),
                transformed_point=Z.encode(sparse(point)),
                pivot_Euler=[order[i] for i in pivots],
                least_weights=orders,
                initial_rows=[Z.encode(sparse(initial[j, :])) for j in range(18)],
            )
        )
    for other in bases[1:]:
        assert [i for i in range(18) if bases[0][i, :] != other[i, :]] == [2, 16]
    assert [sparse(bases[0][i, :]) for i in (0, 1, 3, 4, 5, 6)] == [
        {j: 1} for j in (122, 124, 123, 103, 113, 125)
    ]
    central = A.lie_action(5, S.diag(0, 0, 1, 0, 0))
    torus = S.Matrix([[central[i, i], D[i, i], 1] for i in (103, 113, 125)])
    assert torus.det() != 0
    combined = S.Matrix.vstack(*bases).rank()
    assert combined == 20
    return dict(
        scales=list(map(str, scales)),
        orbit_minor=str(torus.det()),
        weights=weights,
        samples=results,
        combined_rank=combined,
        positive=positive_slice(),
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
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: tangent dimension of C^z_18 at q_* + E113 is at least 20")
