#!/usr/bin/env python3
"""Four constant intersections of plane 90 and geometric generic fibers, over Q."""

from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
import verify_fivefold_plane_open as O
from verify_fivefold_plane_ninety import X
from verify_fivefold_qstar_capture import linear, shear, matrix
import sympy as S
import json
import flint

KEYS = ["s0_3_6.0", "s0_3_6.2", "f1_10.0", "f0_4.1"]


def representatives():
    out = {}
    cert = json.loads(O.DEST.read_text())["records"]
    for k, b, j, g in O.reduction():
        if k not in KEYS:
            continue
        h, d, vals = O.data(b, j, g)
        assert d == 14 and cert[k]["status"] == "component"
        assert cert[k]["evaluation"] == (7 if k == KEYS[-1] else 9)
        M = O.matrix().xreplace({X[i]: h.get(i, S.S.Zero).xreplace(vals) for i in O.I})
        assert M == M.applyfunc(S.expand)
        out[k] = M
    return [out[k] for k in KEYS]


F = flint.fmpq


def forms(vars):
    A, B, C, D, E, F0, G, H, I, J = vars
    d = B**2 - 4 * A * C
    n1, n2 = E - F0, G - H
    K = d * J + C * n1**2 - B * n1 * n2 + A * n2**2
    m = (
        A * ((H + G) * G - (E + F0) * I)
        - F0 * (B * G - C * (E + F0))
        + D * (B * I - C * (H + G))
    )
    p3, p4 = -A * I + B * G - C * E, A * H - B * F0 + C * D
    T = -(A * p3**2 + B * p3 * p4 + C * p4**2)
    r = d * m + T
    N = d * K - r
    x, y = -B * n1 + 2 * A * n2, B * n2 - 2 * C * n1
    u, v, z, w = (
        d * D + A * x,
        d * (E + 2 * F0) + A * y + B * x,
        d * (2 * G + H) + B * y + C * x,
        d * I + C * y,
    )
    disc = (
        v * v * z * z
        - 4 * u * z**3
        - 4 * w * v**3
        - 27 * u * u * w * w
        + 18 * u * v * z * w
    )
    quotient, rem = divmod(disc, 108 * d)
    assert not rem
    V = 2 * r * r - 3 * d * r * m + F(3, 4) * d**2 * m * m - quotient
    return d, T, r, N, V


def equations(T, r, N, V):
    f0 = 36 * T**2 - 3 * V - 38 * T * r + 8 * r**2
    f2 = (
        9 * r * T * (N + r) ** 2
        + 12 * (N + r) * ((r + T) * V - 4 * r * T**2)
        + 16 * (r * T + T**2 - V) ** 2
    )
    return f0, f2


DEST = O.DEST.with_name("fivefold_plane_values.json")
a, b, c, d, e = O.base


def coefficients(M):
    return [
        M[i, j]
        for i, j in (
            (0, 1),
            (0, 2),
            (1, 2),
            (0, 3),
            (0, 4),
            (1, 3),
            (1, 4),
            (2, 3),
            (2, 4),
            (3, 4),
        )
    ]


def convert(vars, f):
    ctx = flint.fmpq_mpoly_ctx.get(tuple(map(str, vars)))
    return ctx.from_dict({k: F(str(v)) for k, v in S.Poly(f, *vars).terms()})


def universal(ms):
    ctx = flint.fmpq_mpoly_ctx.get(tuple("ABCDEFGHIJ"))
    delta, T, r, N, V = forms(ctx.gens())
    # The resultant identity r - Delta*m = -Theta is checked independently.
    symbols = S.symbols("A B C D E F G H I J")
    A, B, C, D, E, F0, G, H, I, J = symbols
    z = S.Symbol("t")
    resultant = S.resultant(
        A * z**2 + B * z + C, D * z**3 + (E + 2 * F0) * z**2 + (2 * G + H) * z + I, z
    )
    assert r == -convert(symbols, resultant)
    f0, f2 = equations(T, r, N, V)
    out = []
    for i, (f, power, n) in enumerate([(f0, 1, 8), (f2, 2, 16), (-T, 0, 5)]):
        h, rem = divmod(f, delta**power)
        assert not rem and divmod(h, delta)[1] and h.total_degree() == n
        assert h(0, 1, 0, 0, 0, 0, 0, 0, 0, 1) == 0
        value = h(0, 1, 0, 0, 0, 1, 1, 0, 0, 0)
        assert value == [36, 16, -1][i]
        cm = [convert(O.base, g) for g in coefficients(ms[i])]
        assert not h.compose(*cm)
        out.append(
            dict(
                degree=n,
                count=len(h),
                power=power,
                Q000=str(value),
                sha256=sha256(str(h).encode()).hexdigest(),
            )
        )
    return out


def normal(M, g):
    L = linear(g, 1)
    D = (L * M * L.T).applyfunc(S.factor)
    assert D[0, 1] == D[1, 2] == 0
    B = D[0, 2]
    T = shear(D[2, 3] / B, -D[0, 4] / B)
    D = (T * D * T.T).applyfunc(S.factor)
    assert D[2, 3] == D[0, 4] == 0
    return B, D[0, 3], D[1, 3], D[1, 4], D[2, 4], D[3, 4]


def slice_equations():
    B, x, y, z, w, h = S.symbols("B x y z w h")
    R = x * w
    T = y * z
    V = x * z**3 + w * y**3
    N = B * h + T - R
    f0, f2 = equations(T, R, N, V)
    g = 3 * x * y * (N + R) + 4 * (x * z - y * y) ** 2
    assert not S.expand(f2 - g * g.xreplace({x: w, w: x, y: z, z: y}))
    assert S.factor(S.discriminant(f0, x)) == (2 * w * y + 3 * z**2) ** 2 * (
        24 * w * y + z**2
    )
    assert S.gcd_list(S.Poly(f0, x).all_coeffs()) == 1
    vals = [0, B, 0, x, 0, y, z, 0, w, h]
    d0, s0, r0, n0, v0 = forms([convert((B, x, y, z, w, h), k) for k in vals])
    for left, right in zip(
        (d0, s0, r0, n0, v0), (B**2, B**3 * T, B**3 * R, B**3 * N, B**6 * V)
    ):
        assert left == convert((B, x, y, z, w, h), right)
    return dict(
        first=str(f0),
        second_factor=str(g),
        discriminant=str(S.factor(S.discriminant(f0, x))),
    )


def normalized(ms):
    r, s, t, p, u, v = S.symbols("r s t p u v")
    subs = [
        {a: 1, d: 3 * (r + s) / 2 - 2, c: (3 * r * s + 4 + 2 * e) / 5},
        {a: 1, d: (p - 5) / 4, c: (t * p - 1 + 4 * e) / 4},
        {c: 1, b: (-42 * t - 116) / 30, e: 0},
    ]
    frames = [[[r, 1], [s, 1]], [[1, 0], [t, 1]], [[1, t], [0, 1]]]
    rows = []
    for i, M in enumerate(ms[:3]):
        if i == 2:
            assert (M.diff(a) + M.diff(e)).is_zero_matrix
        else:
            assert M.diff(b).is_zero_matrix
        B, x, y, z, w, h = normal(M.xreplace(subs[i]), S.Matrix(frames[i]))
        row = dict(normal=list(map(str, (B, x, y, z, w, h))))
        if i == 2:
            assert not z and B == -w == S.Rational(14, 3)
            assert not S.cancel(h + x - (3 * t + 29) * y - 7)
            assert S.Matrix([x, y]).jacobian([d, a]).det() == S.Rational(2, 3)
            assert S.Poly(x, d, a).total_degree() == S.Poly(y, d, a).total_degree() == 1
        else:
            U, V, W = [
                S.factor(f) for f in (x * z / y**2, w * y / z**2, B * h / (y * z))
            ]
            row.update(u=str(U), v=str(V), k=str(W))
            if i == 0:
                j = (2 * r + 1) / (2 * s + 1)
                assert not S.cancel(U - 4 * j * (3 * j + 1) / (j + 3) ** 2)
                assert not S.cancel(V - 4 * (j + 3) / (3 * j + 1) ** 2)
                assert not S.cancel(
                    j
                    - (-20 * u * v - 3 * u - 3 * v + 36).xreplace({u: U, v: V})
                    / (12 * u * v + u + 9 * v - 12).xreplace({u: U, v: V})
                )
                assert not S.cancel(8 * U**2 * V**2 - 38 * U * V - 3 * U - 3 * V + 36)
                num, den = W.as_numer_denom()
                assert max(S.degree(f, e) for f in (num, den)) == 1
                der = S.factor(num.diff(e) * den - num * den.diff(e))
                assert der
                row.update(mobius=str(der))
            else:
                assert not S.cancel(U - (p + 2 * t - 2) / (2 * t - 2))
                assert not S.cancel(3 * U * (W + 1) + 4 * (U - 1) ** 2)
                assert S.degree(V, e) == 1
        rows.append(row)
    return rows


def square(M):
    A, B, C, D, E, f, g, h, i, j = coefficients(M)
    assert not any((A, B, D, E)) and C == c and f == -d / 2
    k = S.factor(C * j - f * i + g * h)
    assert not S.expand(k - 7 * a * c + (18 * a + e) ** 2 / 2)
    C, f, g, h, i, j, t, u, v = S.symbols("C f g h i j t u v")
    Z = matrix([0, 0, C, 0, 0, f, g, h, i, j])
    L = shear(u, v) * linear(S.Matrix([[1, 0], [t, 1]]), 1)
    P = L * Z * L.T
    A, B, C1, D, E, F1, G1, H1, I1, J1 = coefficients(P)
    assert not any((A, B, D, E)) and not S.expand(G1 + H1 - (g + h + 3 * f * t))
    assert C1 == C and F1 == f
    assert S.Matrix([G1, I1]).jacobian([v, u]).det() == -(C**2)
    assert not S.expand(C1 * J1 - F1 * I1 + G1 * H1 - (C * j - f * i + g * h))
    return dict(pfaffian=str(k), tangent=[str(G1), str(H1), str(I1)])


def compute():
    ms = representatives()
    return dict(
        representatives={k: list(map(str, coefficients(M))) for k, M in zip(KEYS, ms)},
        hypersurfaces=universal(ms),
        slice=slice_equations(),
        normalized=normalized(ms),
        square=square(ms[-1]),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--certificate", type=Path, default=DEST)
    arg = parser.parse_args()
    assert __debug__
    data = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if arg.write:
        arg.certificate.write_text(data)
    assert arg.certificate.read_text() == data
    print("PASS", arg.certificate.name)
