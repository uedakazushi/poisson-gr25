#!/usr/bin/env python3
"""Exact equations for the geometric generic evaluation fibre of C^q_17.

Rebuild the two-plane in the 126 Euler directions and check the triangular
solution of all ten evaluation equations for the dominant family.
"""

from argparse import ArgumentParser
from hashlib import sha256
import json

import sympy as S
import verify_fivefold_qstar_new17 as N

CERTIFICATE = N.CERTIFICATE.with_name("fivefold_qstar_q17_general.json")


def upper(M):
    return [M[i, j] for i, j in N.Q.CHART_PAIRS]


def skew(entries):
    M = S.zeros(5)
    for (i, j), z in zip(N.Q.CHART_PAIRS, entries, strict=True):
        M[i, j], M[j, i] = z, -z
    return M


def compute():
    a, b, c, d, e, u, v = S.symbols("a b c d e u v")
    p, q, r, s, t, lam = S.symbols("p q r s t lam")
    X, Y = S.symbols("X Y")
    E, *_ = N.Q.POS.C.C.chart_model()
    plane = N.family(u, v)
    M = N.GEO.chart_matrix(N.V.combine(plane, E), (a, b, c, d, e))
    previous = json.loads(N.CERTIFICATE.read_text())["geometry"]
    assert len(E) == 126
    assert [[i, str(z)] for i, z in sorted(plane.items())] == previous["Euler_plane"]
    assert all(
        S.expand(x - S.sympify(y)) == 0
        for x, y in zip(upper(M), previous["chart_upper_triangle"], strict=True)
    )

    # Rows r(p,1) and s(q,1) of g, and the vertical multiplier lam.
    g = S.Matrix([[r * p, r], [s * q, s]])
    coords = S.Matrix([[a, b], [b, c]])
    H = g * coords * g.T
    L = S.diag(S.Matrix([H[0, 0], H[0, 1], H[1, 1]]).jacobian([a, b, c]), lam * g)
    A, B, D, E0, C, F, G, H0, I, J = upper(L * M * L.T)

    def binary(x, y):
        return M[0, 1] * x**2 + M[0, 2] * x * y + M[1, 2] * y**2

    assert (
        S.expand(
            A * X**2
            + B * X * Y
            + C * Y**2
            - g.det() * binary(r * p * X + s * q * Y, r * X + s * Y)
        )
        == 0
    )
    relation = 8 * (a * p + b) * (a * q + b) - 1
    roots = {p: (t - b) / a, q: (1 / (8 * t) - b) / a}
    assert S.cancel(relation.subs(roots)) == 0
    assert S.cancel((a * p + b).subs(roots) - t) == 0
    assert S.cancel((a * q + b).subs(roots) - 1 / (8 * t)) == 0
    assert (
        S.cancel((q - roots[q].subs(t, a * p + b)) - relation / (8 * a * (a * p + b)))
        == 0
    )

    # Quotients witness the identities modulo c-a*p*q and relation.
    quotients = {}

    def check(name, delta):
        num = S.expand(delta.subs(c, a * p * q))
        quotient = S.cancel(num / relation)
        assert S.denom(quotient) == 1 and S.expand(num - quotient * relation) == 0
        quotients[name] = str(S.factor(quotient))

    check(
        "factorization",
        binary(X, Y) - 8 * a * b * (b * v - 1) * (X - p * Y) * (X - q * Y),
    )
    Bstar = -8 * a * b * (b * v - 1) * r**2 * s**2 * (p - q) ** 3
    Dstar = 4 * lam * r**3 * (c - a * p**2) * (p * d + e)
    Istar = 4 * lam * s**3 * (c - a * q**2) * (q * d + e)
    for name, delta in zip(
        "ABCDFGI", [A, B - Bstar, C, D - Dstar, F, G, I - Istar], strict=True
    ):
        check(name, delta)
    det = -16 * a * c * lam**2 * r**3 * s**3 * (p - q) ** 3
    check("mixed_determinant", S.Matrix([D, I]).jacobian([d, e]).det() - det)
    coeff = 2 * b * lam**2 * r * s * (p - q)
    assert S.expand(J.diff(u) - coeff) == 0
    assert E0.diff(u) == H0.diff(u) == 0

    # Invert the two mixed entries before the shear.
    B0, EE, HH, J0, delta, kappa = S.symbols("B0 EE HH J0 delta kappa")
    W1 = B0 / (4 * lam * r**3 * (c - a * p**2))
    W2 = B0 / (4 * lam * s**3 * (c - a * q**2))
    inverse = {d: (W1 - W2) / (p - q), e: (p * W2 - q * W1) / (p - q)}
    assert all(S.cancel(z.subs(inverse) - B0) == 0 for z in (Dstar, Istar))

    # B0 is the common value of B,D,I. With d,e fixed, E,H are
    # independent of u and the last entry is J0 + delta*u.
    R = skew([0, B0, B0, EE, 0, 0, 0, HH, B0, J0 + delta * u])
    T = S.eye(5)
    alpha, beta = HH / B0, -EE / B0
    T[3, 0] = T[4, 1] = alpha
    T[3, 1] = T[4, 2] = beta
    sol = (kappa * B0 - J0 - EE * HH / B0) / delta
    result = (T * R * T.T / B0).subs(u, sol).applyfunc(S.cancel)
    assert result == skew([0, 1, 1, 0, 0, 0, 0, 0, 1, kappa])
    return dict(
        source=sha256(N.CERTIFICATE.read_bytes()).hexdigest(),
        free_parameters=["a", "b", "v", "t", "r", "s", "lam", "B00", "B01", "B11"],
        ordered_roots=[str(roots[p]), str(roots[q])],
        relation_after_c_equals_apq=str(relation),
        relation_quotients=quotients,
        B=str(Bstar),
        D=str(Dstar),
        I=str(Istar),
        mixed_determinant=str(det),
        vertical_u_coefficient=str(coeff),
        shear=[str(alpha), str(beta)],
        u=str(sol),
        normalized_upper_triangle=list(map(str, upper(result))),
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
    print("PASS: Euler two-plane and inversion of all ten evaluation equations.")
