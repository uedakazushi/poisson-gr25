#!/usr/bin/env python3
"""Fivefold evaluation on the two 17-dimensional components dominating W0.

Check the normalized polynomial graphs over Q, the change to the canonical
kernel coordinates, all Jacobi identities and the lifts to the intrinsic
Euler basis. Exhaustion follows from the dimension argument in the paper.
"""

from argparse import ArgumentParser
import json
from itertools import combinations
from pathlib import Path

from flint import fmpq
import sympy as S

import verify_fivefold_constant_strata as C0

CERTIFICATE = (
    Path(__file__).resolve().parents[1]
    / "certificates/fivefold_seventeen_evaluation.json"
)

a, b, c, d, e = chart = S.symbols("a b c d e")
D, E, F, G, H, I, J = base = S.symbols("D E F G H I J")
r, m, v, L, x, y, M, N = S.symbols("r m v L x y M N")
pairs = [(0, 1), (0, 2), (1, 2), (0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]


def bivector(entries):
    mat = S.zeros(5)
    for (i, j), val in zip(pairs, entries):
        mat[i, j] = val
        mat[j, i] = -val
    return mat


def kernel():
    h = H + 2 * G
    j = E + 2 * F
    P = -r * h * h + h * v / 2 - 3 * m * I / 2 + r * I * j
    Q = r * h * D - m * j / 2 + 3 * D * v / 2 - r * j * j
    T = -m * v + r * (-h * m - 2 * r * h * j + 2 * r * D * I + v * j - L)
    return bivector(
        [
            r * a,
            1 + 2 * r * b,
            r * c,
            D - m * a + 2 * r * D * b,
            E + (r * h - v) * a + (m + 2 * r * j) * b - r * D * c + r * d,
            F + (r * h * a - m * b + 3 * r * D * c - r * d) / 2,
            G + (3 * r * I * a + v * b + r * j * c + r * e) / 2,
            H - r * I * a + (2 * r * h - v) * b + (m + r * j) * c - r * e,
            I + 2 * r * I * b + v * c,
            J
            + P * a
            + L * b
            + Q * c
            - (r * h + v / 2) * d
            + (r * j - m / 2) * e
            + T * (a * c - b * b),
        ]
    ).applyfunc(S.expand)


def additive():
    P = H * M + I * N - y * H + x * I
    Q = -D * M - E * N - y * D + x * E
    T = -x * M - y * N
    return bivector(
        [
            0,
            1,
            0,
            D + x * a,
            E + y * a,
            F,
            G,
            H - x * c,
            I - y * c,
            J + P * a + L * b + Q * c + M * d + N * e + T * (a * c - b * b),
        ]
    ).applyfunc(S.expand)


def jacobi(B):
    return [
        S.expand(
            sum(
                B[i, k] * S.diff(B[u, w], chart[k])
                for i, u, w in ((i0, j0, k0), (j0, k0, i0), (k0, i0, j0))
                for k in range(5)
            )
        )
        for i0, j0, k0 in combinations(range(5), 3)
    ]


def coefficients(B):
    return [S.expand(B[i, j]) for i, j in pairs]


def check_horizontal():
    f, g, h = S.symbols("f g h")
    z = S.Matrix([[a, b], [b, c]])
    shift = z * S.Matrix([[f, g], [g, h]]) * z
    first = S.Matrix([shift[0, 0], shift[0, 1], shift[1, 1]]).jacobian((a, b, c))
    sigma = S.Matrix([[0, 0, 1], [0, 0, 0], [-1, 0, 0]])
    derivative = first * sigma + sigma * first.T

    def entries(B):
        return (
            B[1, 2].coeff(b),
            (B[0, 2].coeff(b) - 2 * B[0, 1].coeff(a)) / 2,
            B[0, 1].coeff(b),
        )

    assert entries(derivative) == (f, g, h)
    assert entries(kernel()) == entries(additive()) == (0, 0, 0)
    return [str(derivative[i, j]) for i, j in pairs[:3]]


def check_kernel(B):
    # Express the brackets in the corrected affine fiber coordinates for r != 0.
    h = H + 2 * G
    j = E + 2 * F
    dn = d + h * a + m * b / r - D * c - 2 * F / r
    en = e + I * a + v * b / r - j * c + 2 * G / r
    jac = S.Matrix([a, b, c, dn, en]).jacobian(chart)
    shifted = (jac * B * jac.T).applyfunc(S.expand)
    T = B[3, 4].coeff(a).coeff(c)
    k = shifted[3, 4].subs(dict.fromkeys(chart, 0))
    canonical = bivector(
        [
            r * a,
            1 + 2 * r * b,
            r * c,
            0,
            r * dn,
            -r * dn / 2,
            r * en / 2,
            -r * en,
            0,
            T * (a * c - b * b - b / r) + k,
        ]
    )
    assert all(S.cancel(z) == 0 for z in shifted - canonical)
    assert all(z == 0 for z in jacobi(B))
    return {"d_shift": str(dn), "e_shift": str(en), "canonical_constant": str(k)}


def check_additive(B):
    P, Q, T = S.symbols("P Q T")
    general = S.Matrix(B)
    general[3, 4] = J + P * a + L * b + Q * c + M * d + N * e + T * (a * c - b * b)
    general[4, 3] = -general[3, 4]
    equations = jacobi(general)
    actual = [(i, S.expand(f)) for i, f in enumerate(equations) if f != 0]
    expected = [
        D * y - E * x + D * M + E * N + Q + a * (T + x * M + y * N),
        F * M + G * N,
        -H * y + I * x + H * M + I * N - P - c * (T + x * M + y * N),
    ]
    assert actual == list(zip((5, 8, 9), map(S.expand, expected)))
    assert [f for f in jacobi(B) if f != 0] == [F * M + G * N]
    return {str(i): str(f) for i, f in actual}


def compare(K, A):
    # Degree-zero coefficients recover all seven evaluation coordinates.
    for B in (K, A):
        assert B.subs(dict.fromkeys(chart, 0)) == bivector([0, 1, 0, *base])
        assert B[3, 4].coeff(b, 1) == L
    diff = K - A
    other_vars = (r, m, v, x, y, M, N)
    tests = [
        diff[i, j].coeff(z)
        for i, j, z in [
            (0, 1, a),
            (0, 4, b),
            (2, 3, b),
            (0, 3, a),
            (2, 4, c),
            (3, 4, d),
            (3, 4, e),
        ]
    ]
    derivative = S.Matrix(tests).jacobian(other_vars)
    assert all(
        S.expand(t) == 0 for t in derivative * S.Matrix(other_vars) - S.Matrix(tests)
    )
    determinant = derivative.det()
    assert abs(determinant) == 1
    assert diff.subs(dict.fromkeys(other_vars, 0)) == S.zeros(5)
    return {"linear_tests": [str(t) for t in tests], "determinant": str(determinant)}


def lift(B, params, basis, span, weights):
    """Solve for each parameter monomial separately in the full Euler basis."""
    table = {}
    for i, j in pairs:
        slot = C0.P.pairs.index((i, j))
        poly = S.Poly(B[i, j], *params, *chart, domain=S.QQ)
        for mon, coef in poly.terms():
            if not coef:
                continue
            key = mon[: len(params)]
            table.setdefault(key, {})[(slot, mon[len(params) :] + (0,))] = fmpq(
                str(coef)
            )
    terms = {}
    for mon, vector in table.items():
        rem, row = span.solve(vector)
        assert not rem
        term = S.prod(var**n for var, n in zip(params, mon))
        for i, coef in row.items():
            assert weights[i] == sum(mon[len(base) :])
            terms[i] = terms.get(i, 0) + S.Rational(str(coef)) * term
    result = C0.V.combine(terms, basis)
    back = chart_matrix(result)
    assert back == B
    return {str(i): str(S.expand(f)) for i, f in sorted(terms.items())}


def chart_matrix(tensor):
    out = S.zeros(5)
    for (i, j), slot in zip(C0.P.pairs, tensor):
        if j < 5:
            value = S.expand(
                sum(
                    S.sympify(k) * S.prod(z**n for z, n in zip(chart, mon))
                    for mon, k in slot.items()
                )
            )
            out[i, j] = value
            out[j, i] = -value
    return out


def axes(basis):
    out = {}
    for index in (67, 70, 113, 115):
        B = chart_matrix(C0.V.combine({125: 1, 103: -1, index: 1}, basis))
        assert B.subs(dict.fromkeys(chart, 0)) == bivector([0, 1, 0] + [0] * 6 + [1])
        # In the gauge slice the mixed terms in b of ad and ce vanish at q*.
        assert B[0, 1].coeff(b) == B[1, 2].coeff(b) == 0
        assert B[0, 2].coeff(b) - 2 * B[0, 1].coeff(a) == 0
        tests = {
            70: B[1, 2].coeff(a),
            115: B[0, 1].coeff(c),
            67: B[2, 4].coeff(b),
            113: B[0, 3].coeff(b),
        }
        assert tests[index] == -1
        out[str(index)] = [str(f) for f in coefficients(B)]
    return out


def check_omega(K, A, basis):
    # The vertical Pfaffians at all chart points on the normalized kernel graph.
    def pf(B, i):
        return S.expand(B[0, 1] * B[2, i] - B[0, 2] * B[1, i] + B[0, i] * B[1, 2])

    p = pf(K, 3)
    q = pf(K, 4)
    assert p.subs(dict.fromkeys(chart, 0)) == -F
    assert q.subs(dict.fromkeys(chart, 0)) == -G
    assert p.coeff(d).subs(dict.fromkeys((a, b, c, e), 0)) == r / 2
    subs = {r: 0, F: 0, G: 0}
    assert S.expand(p.subs(subs)) == b * m / 2
    assert S.expand(q.subs(subs)) == -b * v / 2
    assert all(pf(A, i).subs({F: 0, G: 0}) == 0 for i in (3, 4))
    # Restrict the seven-parameter Omega graph to the additive qstar fiber.
    u = N / 4
    w = -M / 4
    bb = u - x
    cc = -w - y
    row = {
        125: 1,
        103: -1,
        29: L / 2,
        53: bb,
        54: cc,
        51: -u,
        83: -2 * u,
        94: u,
        101: u,
        34: -w,
        64: -w,
        97: 2 * w,
        102: w,
        26: S.expand(4 * bb * w - 4 * cc * u - 8 * u * w),
    }
    qstar = {**dict.fromkeys(base, 0), J: 1}
    assert chart_matrix(C0.V.combine(row, basis)) == A.subs(qstar)
    return {
        "kernel_vertical_Pfaffians": [str(p), str(q)],
        "additive_qstar_in_Omega": {str(i): str(z) for i, z in sorted(row.items())},
    }


def compute():
    K, A = kernel(), additive()
    basis, weights, _, _ = C0.chart_model()
    span = C0.L.Span()
    for i, tensor in enumerate(basis):
        span.add(C0.P.sparse_column(tensor), i)
    assert len(span) == 126
    return {
        "chart_pairs": [str(chart[i]) + str(chart[j]) for i, j in pairs],
        "horizontal_orbit_derivative": check_horizontal(),
        "kernel_canonical": check_kernel(K),
        "additive_Jacobi_before_elimination": check_additive(A),
        "intersection": compare(K, A),
        "omega": check_omega(K, A, basis),
        "kernel_graph": [str(f) for f in coefficients(K)],
        "additive_graph": [str(f) for f in coefficients(A)],
        "kernel_Euler": lift(K, base + (r, m, v, L), basis, span, weights),
        "additive_Euler": lift(A, base + (x, y, M, N, L), basis, span, weights),
        "extreme_axes": axes(basis),
    }


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    assert report == json.loads(CERTIFICATE.read_text())
    print("PASS fivefold_seventeen_evaluation")
