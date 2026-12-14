#!/usr/bin/env python3
"""Check the rational evaluation formulas for the sextic and the seven jets.

The arguments proving geometric integrality, branch counts and cotangent
dimension are in fivefold-brho-two-branches.tex.
"""

from argparse import ArgumentParser
import json

import sympy as S
from verify_fivefold_brho_constants import ROOT, T, pfaffians

CERTIFICATE = ROOT / "certificates" / "fivefold_brho_two_branches.json"
chart = a, b, c, d, e = S.symbols("a b c d e")
params = alpha, beta, gamma = S.symbols("alpha beta gamma")
pairs = [(0, 1), (0, 2), (1, 2), (0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]


def bracket():
    E, *_ = T.B.O.G.C.C.chart_model()
    P = S.zeros(5)
    for (i, j), tensor in zip(T.P.pairs, T.V.combine(T.family(*params), E)):
        if j < 5:
            P[i, j] = S.expand(
                sum(
                    S.sympify(z) * S.prod(t**m for t, m in zip(chart, mon[:5]))
                    for mon, z in tensor.items()
                )
            )
            P[j, i] = -P[i, j]
    return P


def identities(P):
    A, B, C, D, E, F, G, H, I, J = [P[i, j] for i, j in pairs]
    U, V, W = 4 * alpha, e - 3 * alpha - beta, e + gamma - alpha
    eta, delta = c / b, d / b
    L = (E + F) / D
    N, R = E * (A * L + F / delta), E * delta * L - J
    assert all(
        S.cancel(diff) == 0
        for diff in [
            A + a * b * U - b * b * d,
            D - a * d * (V - W),
            E - b * d * V,
            F + b * d * W,
            G,
            J - d * V * (U + W),
            B - eta * A + (eta * D - E) / delta,
            C + eta * F / delta,
            H - eta * F + J / delta,
            I + eta * J / delta,
            b**3 * R - N,
            a - b / L,
            U - (delta * b - A / b**2) * L,
            V - E / (delta * b * b),
            W + F / (delta * b * b),
        ]
    )
    q = T.CAP.matrix(S.symbols("A B C D E F G H I J"))
    u, v = S.symbols("u v")
    shear = T.CAP.shear(u, v)
    moved = shear * q * shear.T
    assert S.expand(pfaffians(moved)[0] - pfaffians(q)[0] + u * pfaffians(q)[3]) == 0
    assert S.expand(moved[1, 4] - q[1, 4] - v * q[1, 2]) == 0
    x = dict(zip(chart + params, [2, 3, 5, 7, 11, 1, 0, 0]))
    assert [f.subs(x) for f in [L, N, R]] == [S.Rational(3, 2), -5292, -196]
    return P.subs(x)


def section(P, q, g):
    B = T.CAP.linear(g, 1)
    Y = B * q * B.T
    h = pfaffians(Y)
    assert h[3] and Y[1, 2]
    M = T.CAP.shear(h[0] / h[3], -Y[1, 4] / Y[1, 2]) * B
    Z = M * q * M.T
    p = pfaffians(Z)
    assert p[0] == Z[1, 4] == 0 and p[2] * p[4]
    eta, delta = -p[3] / p[4], -p[2] / p[4]
    A, _, _, D, E, F, _, _, _, J = [Z[i, j] for i, j in pairs]
    assert D and E + F
    L = (E + F) / D
    N, R = E * (A * L + F / delta), E * delta * L - J
    assert N and R
    b0, e0 = 3, 11
    mu = b0**3 * R / N
    U = (delta * b0 - mu * A / b0**2) * L
    V, W = mu * E / (delta * b0**2), -mu * F / (delta * b0**2)
    coords = [
        b0 / L,
        b0,
        b0 * eta,
        b0 * delta,
        e0,
        U / 4,
        e0 - 3 * U / 4 - V,
        W + U / 4 - e0,
    ]
    x = dict(zip(chart + params, coords))
    inv = M.inv()
    assert inv * P.subs(x) * inv.T / mu == q
    deriv = [inv * P.diff(r).subs(x) * inv.T / mu for r in chart]
    jac = S.Matrix(10, 5, lambda i, j: deriv[j][pairs[i]])
    mat = jac * M
    rows = [
        mat[i, j] for i, j in [(0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (1, 1), (3, 0)]
    ]
    return (
        dict(
            g=g.tolist(),
            parameters=list(map(str, coords)),
            multiplier=str(mu),
            jets=list(map(str, rows)),
        ),
        rows,
    )


def compute():
    P = bracket()
    q = identities(P)
    vals = [int(q[i, j]) for i, j in pairs]
    assert vals == [39, 157, 150, -28, 168, -210, 0, -686, -560, 784]
    frames = [S.Matrix([[1, 0], [i, 1]]) for i in [0, 1, -1, 2, -2, 3]] + [
        S.Matrix([[1, 1], [0, 1]])
    ]
    data, rows = zip(*(section(P, q, g) for g in frames))
    m = S.Matrix(rows).applyfunc(
        lambda r: int(S.numer(r)) * pow(int(S.denom(r)), -1, 101) % 101
    )
    assert m.det() % 101 == 15
    return dict(q=vals, sections=data, mod101=m.tolist(), det_mod101=15)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    assert __debug__
    data = json.loads(json.dumps(compute(), default=int))
    if opt.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print(
        "PASS: sextic inverse identities, seven evaluation sections, determinant 15 mod 101"
    )
