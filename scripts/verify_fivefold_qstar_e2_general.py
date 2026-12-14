#!/usr/bin/env python3
"""Generic evaluation of C^{E,2}_16 over Omega_8.

Check the inverse of the evaluation of R(h,k,m,n), including the shear
that avoids extracting a square root of a quadratic equation.
"""

from argparse import ArgumentParser
from hashlib import sha256
import json

import sympy as S
import verify_fivefold_e_zero_constants as E

N = E.SECOND
CERTIFICATE = E.CERTIFICATE.with_name("fivefold_qstar_e2_general.json")
a, b, c, d, e = S.symbols("a b c d e")
h, k, m, n = S.symbols("h k m n")
A, B, C, D, P, F, G, H, I, J = S.symbols("A B C D E F G H I J")


def quadratic(M):
    return M[0, 3] - a * (M[0, 4] + M[1, 3]) + a**2 * M[1, 4]


def shear():
    alpha, beta = S.symbols("alpha beta")
    T = S.eye(5)
    T[3, 0] = T[4, 1] = alpha
    T[3, 1] = T[4, 2] = beta
    M = S.Matrix(
        [
            [0, A, B, D, P],
            [-A, 0, C, F, G],
            [-B, -C, 0, H, I],
            [-D, -F, -H, 0, J],
            [-P, -G, -I, -J, 0],
        ]
    )
    L = A - a * B + a**2 * C
    moved = T * M * T.T
    assert S.expand(quadratic(moved) - quadratic(M) - beta * L) == 0
    assert moved[:3, :3] == M[:3, :3]
    sol = -quadratic(M) / L
    assert S.cancel(quadratic(moved).subs(beta, sol)) == 0
    return dict(before=str(quadratic(M)), coefficient=str(L), solution=str(sol))


def inverse(A, B, C, P, F, G, J):
    z = S.cancel((B - a * C) / A)
    y = S.cancel((P - a * G) / A)
    x = S.cancel(y * (F + y * A) / G)
    w = S.cancel(G / y)
    t = S.cancel((J - A * y**2) / (y * (a * y - x)))
    return {
        c: z,
        d: x,
        e: y,
        h: (t - w) / 4,
        k: (3 * t + w) / 4,
        m: z * t - C,
        n: A + a * t,
    }


def compute():
    basis, *_ = N.G.C.C.chart_model()
    assert len(basis) == 126
    row = N.family(h, k, m, n)
    R = N.R.chart_matrix(row, basis, (a, b, c, d, e))
    old = json.loads(E.CERTIFICATE.read_text())["second_constant_intersection"]
    assert [[i, str(x)] for i, x in sorted(row.items())] == old["linear_Euler_family"]
    assert N.G.matrix_encode(R) == old["chart_matrix"]

    # The original b is retained as a parameter after normalizing to b=1.
    M = R.subs(b, 1)
    scaled = R.subs({a: b * a, c: b * c, d: b * d, e: b * e})
    normalized = M.subs({x: b**2 * x for x in (h, k, m, n)})
    assert all(S.expand(x) == 0 for x in scaled - normalized)

    A0, B0, D0, E0, C0, F0, G0, H0, I0, J0 = N.upper(M)
    L = S.factor(A0 - a * B0 + a * a * C0)
    assert S.expand(quadratic(M)) == 0
    assert S.expand(L - A0 * (1 - a * c)) == 0
    assert S.expand(A0 * H0 - B0 * F0 + C0 * D0) == 0
    assert S.expand(A0 * I0 - B0 * G0 + C0 * E0) == 0
    recovered = inverse(A0, B0, C0, E0, F0, G0, J0)
    assert all(S.cancel(x - y) == 0 for x, y in recovered.items())

    # Conversely, impose the shear equation and the two Pfaffians
    # on a generic matrix, then recover every one of the ten entries.
    DD = a * (P + F) - a**2 * G
    HH = (B * F - C * DD) / A
    II = (B * G - C * P) / A
    target = [A, B, DD, P, C, F, G, HH, II, J]
    sol = inverse(A, B, C, P, F, G, J)
    actual = N.upper(M.subs(sol, simultaneous=True))
    assert all(S.cancel(x - y) == 0 for x, y in zip(actual, target, strict=True))
    sample = {a: 2, c: 3, d: 1, e: 2, h: 1, k: 1, m: 1, n: 1}
    values = [int(z.subs(sample)) for z in (A0, L, G0, e * (a * e - d))]
    assert values == [-3, 15, -4, 6]
    return dict(
        source=sha256(E.CERTIFICATE.read_bytes()).hexdigest(),
        free_parameters=[
            "a",
            "original_b",
            "g00",
            "g01",
            "g10",
            "g11",
            "lambda",
            "alpha",
            "mu",
            "B00",
            "B01",
            "B11",
        ],
        shear=shear(),
        sample_b_one={str(x): y for x, y in sample.items()},
        nonvanishing_values=values,
        inverse={str(x): str(S.factor(y)) for x, y in sol.items()},
        recovered_entries=list(map(str, target)),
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
    print("PASS: shear and both inverse identities for the generic E2 evaluation.")
