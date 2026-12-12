#!/usr/bin/env python3
"""Rational degenerations of the s-zero component to both extremal rays at q_*."""

from argparse import ArgumentParser
import json

import sympy as S

import verify_fivefold_s_zero_component as Z
import verify_intrinsic_orbit_action as A

CERTIFICATE = Z.CERTIFICATE.with_name("fivefold_qstar_degenerations.json")


def examples(tau):
    q = S.Rational
    return {
        113: (
            [-4, 0, q(36, 5), 0, -12, 1],
            S.Matrix(
                [
                    [3, q(9, 5), 0, -q(12, 5), -1],
                    [0, 0, 0, q(3, 5), -1],
                    [-6, -q(18, 5), q(15, 2), -q(12, 5), q(3, 2)],
                    [0, 0, 0, q(1, 3), 0],
                    [0, 1, 0, -q(1, 3), 0],
                ]
            ),
            -q(1, 135),
            -q(225, 2),
            3,
        ),
        115: (
            [tau - 1, 1, -q(1, 2), 2 * tau, -q(1, 2), 0],
            S.Matrix(
                [
                    [0, 0, 0, -1, -1],
                    [1, -1, 0, 0, 0],
                    [q(1, 2), -q(1, 2), 1, 0, 1],
                    [0, 1, 0, 0, 0],
                    [0, 0, 0, 1, 0],
                ]
            ),
            -S.Integer(1),
            -S.Integer(1),
            4,
        ),
    }


def compute():
    tau = S.Symbol("tau")
    D = A.lie_action(5, S.diag(1, 1, 1, 0, 0)) + 2 * S.eye(126)
    T = A.lie_action(5, S.diag(1, -1, 0, -1, 1))
    assert D.is_diagonal() and T.is_diagonal()
    omega = S.zeros(5)
    omega[0, 3] = omega[1, 4] = 1
    omega = omega - omega.T
    results = {}
    for i, (params, g, c, v, h) in examples(tau).items():
        assert g.det() != 0 and g.T * omega * g == omega
        assert params[0] + 1 != 0 and c * v != 0
        # Cancel before specialization. The second arc meets the boundary t = -1.
        values = dict(zip(Z.PARAMETERS, params))
        arc = {j: S.cancel(z.subs(values)) for j, z in Z.family().items()}
        assert all(z.is_polynomial(tau) for z in arc.values())
        point = {j: z.subs(tau, 0) for j, z in arc.items() if z.subs(tau, 0)}
        row = {j: c * z for j, z in A.pullback(5, g.inv(), point).items()}
        orders = {j: int(h * D[j, j] + T[j, j]) for j in row}
        assert all(orders[j] == h * D[j, j] + T[j, j] >= 0 for j in row)
        zero = {j: row[j] for j, e in orders.items() if e == 0}
        limit = {j: z * v ** D[j, j] for j, z in zero.items()}
        assert zero == {103: -1, 125: 1, i: 1 / v}
        assert limit == {103: -1, 125: 1, i: 1}
        print(i, "zero part", zero, flush=True)
        results[i] = dict(
            parameters=list(map(str, params)),
            point=Z.encode(point),
            pushforward_matrix=[[str(a) for a in r] for r in g.tolist()],
            scalar=str(c),
            Euler_scale=str(v),
            coefficient_degree_multiplier=h,
            Euler_and_t_orders=[[j, str(row[j]), orders[j]] for j in sorted(row)],
            limit=Z.encode(limit),
        )
    return results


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
    print("PASS: q_* + E113 and q_* + E115 are both in the s-zero component")
