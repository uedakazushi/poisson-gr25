#!/usr/bin/env python3
"""First jets and the normalization over Q000 for the fivefold C^z_18.

Use the straightened brackets from verify_fivefold_s_zero_geometry and the
normal coordinates from verify_fivefold_cubic_obstructions. Exact rational
identities. Scheme consequences are proved in fivefold-z-general-fiber.tex.
"""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from itertools import combinations, combinations_with_replacement
import json
import flint
import sympy as s
import verify_fivefold_cubic_obstructions as O

CERTIFICATE = (
    Path(__file__).resolve().parents[1]
    / "certificates"
    / "fivefold_z_general_fiber.json"
)
x, y, z, r, w = s.symbols("x y z r w")
coords = s.Matrix([x, y, z, r, w])
al, be, ga = s.symbols("alpha beta gamma")
a, b, c, p, m, n, rho = s.symbols("a b c p m n rho")
u, B, A, P, G, F, I, J, D = s.symbols("u B A P G F I J D")
U, V, t, h, j, xi = s.symbols("U V t h j xi")
pairs = list(combinations(range(5), 2))


def zero(M):
    for val in M:
        assert s.cancel(val) == 0, val


def skew(v):
    assert len(v) == 10
    M = s.zeros(5)
    for (i, k), f in zip(pairs, v):
        M[i, k], M[k, i] = f, -f
    return M


target = skew([0, 1, al, 0, 0, 1, 1, 0, be, ga])


def frame(a, b, c, d, m, n, rho):
    return s.Matrix(
        [
            [a * a, 2 * a * b, b * b, 0, 0],
            [a * c, a * d + b * c, b * d, 0, 0],
            [c * c, 2 * c * d, d * d, 0, 0],
            [rho * a * m, rho * (a * n + b * m), rho * b * n, rho * a, rho * b],
            [rho * c * m, rho * (c * n + d * m), rho * d * n, rho * c, rho * d],
        ]
    )


def pull(M, L):
    Mi = M.inv()
    return (Mi * L.xreplace(dict(zip(coords, M * coords))) * Mi.T).applyfunc(s.cancel)


def gauge(Q, i, k, l):
    S = s.Matrix([[x, y], [y, z]])
    Z = s.Matrix([[i, k], [k, l]])
    R = -S * Z * S
    d, e = -s.Matrix([[r, w]]) * Z * S
    Y = s.Matrix([R[0, 0], R[0, 1], R[1, 1], d, e]).jacobian(coords)
    return Y * Q + Q * Y.T


def centered(u, B, A, P, G, F, I, D):
    K = B - u * D
    return skew(
        [
            (B - A) * (x + r),
            (B - A) * w + (I - K) * x + K * (r + y),
            3 * u * r,
            2 * B * r + u * w,
            (D * P - F) * x + (P - G) * y + K * w,
            2 * A * r + u * w,
            P * r + (A + B) * w,
            G * r + (A + D * u) * w,
            (F - D * P) * r + (P + D * (A + B)) * w,
            0,
        ]
    )


def straightened():
    t0, c0, k, l0, s0, a0, b0 = s.symbols("t0 c0 k l0 s0 a0 b0")
    X, Y, R, W = 1 + x, 1 + y, 1 + r, l0 + w
    A0 = u * W + t0
    B0 = u * W + s0
    P0 = u * W**2 + (t0 + s0) * W + c0
    L = skew(
        [
            (s0 - t0) * R * X,
            (s0 - t0) * W * X + k * (t0 + s0) * X + R * Y * (s0 + k * u),
            u * R**3,
            R**2 * B0,
            -b0 + a0 * X + Y * (s0 * W + c0 + k * (t0 + s0) + k * u * W),
            R**2 * A0,
            R * P0,
            R * ((W - k) * A0 - k * s0),
            (W - k) * P0 - a0 * R,
            0,
        ]
    )
    q = L.subs(dict.fromkeys(coords, 0))
    v, B1, A1, P1, G1, F1, I1 = [
        q[i, k] for i, k in [(0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4), (0, 2)]
    ]
    zero([q[0, 1] - B1 + A1, q[3, 4], I1 - B1 + 2 * G1 - (A1 + B1 - v) * (l0 - k)])
    lin = L.xreplace({a: t * a for a in coords}).diff(t).subs(t, 0)
    zero(lin - centered(v, B1, A1, P1, G1, F1, I1, l0 - k))


def average(b, U, V, P, G, F, T, D, xi):
    return skew(
        [
            b * r,
            b * w + xi * r + (D * V - G) * x + (V - D * U) * y,
            3 * U * r,
            U * w + 2 * V * r - b * T * x,
            (D * P - F) * x + (P - D * V) * y + xi * w,
            U * w + 2 * V * r + b * T * x,
            P * r + 2 * V * w,
            (2 * G - D * V) * r + (1 - xi) * T * x + b * T * y + (D * U + V) * w,
            (F - D * P) * r + (1 - xi) * T * y + (D * V + G + P) * w,
            -3 * b * T * r,
        ]
    )


def intermediate(A, B, u, G, P, F, I, D, H):
    l = 2 * H - D * (A + B) + I + 2 * G
    return skew(
        [
            (B - A) * (r + x),
            l * r + (B - A) * w + (D * (A + B) - H - 2 * G) * x + (B - D * u) * y,
            3 * r * u,
            2 * B * r + u * w,
            l * w + (D * P - F) * x + (P - G - H) * y,
            2 * A * r + u * w,
            P * r + (A + B) * w,
            (G - H) * r + (A + D * u) * w,
            (F - D * P) * r + (D * (A + B) - H + P) * w,
            0,
        ]
    )


def frame_identities():
    L = frame(a, b, c, p, m, n, rho)
    Y = L * target * L.T
    zero(
        [
            Y[3, 4] - rho**2 * (a * p - b * c) * (ga - m + n + m * n),
            Y[0, 1]
            - Y[0, 4]
            + Y[1, 3]
            - (a * p - b * c) * (a * b - rho * ((n - 1) * a + (1 + m) * b)),
        ]
    )
    I0 = (
        D * ((2 * c - 1) / p * u + A + B)
        - (2 * c - 1) / p * (A + B) / 2
        + (B - A) / (2 * p)
        - 2 * G
    )
    H = c * (A - D * u) / p
    Q = skew([B - A, I0, u, B, J, A, P, G, F, 0])
    M = frame(1, 0, c, p, 0, 0, 1)
    Q1 = M * Q * M.T
    u1, B1, A1, P1, G1, F1, I1 = [
        s.expand(Q1[i, k])
        for i, k in [(0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4), (0, 2)]
    ]
    zero([I1 - B1 + 2 * G1 - (c + p * D) * (A1 + B1 - u1)])
    J0 = centered(u1, B1, A1, P1, G1, F1, I1, c + p * D)
    zero(pull(M, J0) - intermediate(A, B, u, G, P, F, I0, D, H))
    N = frame(1, 0, 0, 1, h / 2, 0, 1 / h)
    R = frame(1, b, 0, 1, j - 1, 1 - b * j, 1)
    zero(
        a**2 * M * N * R
        - frame(
            a,
            a * b,
            a * c,
            a * (c * b + p),
            j + h / 2 - 1,
            1 - b * j + b * h / 2,
            a / h,
        )
    )
    Q0 = skew([b, 1, U, V, 0, V, P, G, F, -b * h * h / 4])
    gs, ps = 1 + b * be - j, 1 + b * be
    vs = 1 + 2 * b + b * b * be - b * j
    us = al + 3 * b + 3 * b * b + b**3 * be - 2 * b * b * j
    zero(
        R * target * R.T
        - Q0.subs({U: us, V: vs, P: ps, G: gs, F: be, h**2: 4 * (j * j - (1 + ga) / b)})
    )
    sub = [
        V / h - b / 2,
        V / h + b / 2,
        U / h,
        G / h - s.Rational(1, 2),
        P / h,
        F / h,
        s.Integer(1),
    ]
    zero(
        N * Q0 * N.T
        - skew(
            [
                b,
                1,
                U / h,
                V / h + b / 2,
                0,
                V / h - b / 2,
                P / h,
                G / h - s.Rational(1, 2),
                F / h,
                0,
            ]
        )
    )
    Z = intermediate(*sub, D, xi / 2 + (D * V - G) / h)
    zero(
        h * pull(N, Z)
        + gauge(Q0, 1, 0, 0) * h / 2
        - average(b, U, V, P, G, F, h * h / 4, D, xi)
    )
    return R, us, vs, ps, gs


def etale():
    zeroes = {a: 1, b: 0, c: 0, p: 1, m: 0, n: 0, rho: 1}
    L = frame(a, b, c, p, m, n, rho)
    f = L * target * L.T
    v = s.Matrix([f[i, k] for i, k in pairs])
    M = v.jacobian([a, b, c, p, m, n, rho, al, be, ga]).subs(zeroes)
    d = s.factor(M.det(method="domain-ge"))
    assert d and not d.free_symbols
    return int(d)


def jet_column(Z):
    return s.Matrix([Z[i, k].expand().coeff(x0) for i, k in pairs for x0 in coords])


def orbit_matrix():
    return s.Matrix.hstack(*[jet_column(gauge(target, *e)) for e in s.eye(3).tolist()])


def mon(d):
    return [b**i * t**j for i in range(d + 1) for j in range(d - i + 1)]


def jet_matrix(R, U, V, P, G):
    full = jet_column(pull(R, average(b, U, V, P, G, be, j * j - (1 + ga) / b, D, xi)))
    N = orbit_matrix()
    ids = [0, 1, 5]
    assert abs(N[ids, :].det()) == 2
    Z = (
        (full - N * N[ids, :].inv() * full[ids, :])
        .subs(j, (t + b + 1) / (2 * b))
        .applyfunc(s.expand)
    )
    Z0 = Z.subs({D: 0, xi: 0})
    Z1, Z2 = Z.diff(D), Z.diff(xi)
    zero(Z - Z0 - D * Z1 - xi * Z2)
    W = (Z0 + Z2).row_join(b * Z0 + Z1).row_join(b * Z0)

    def row(i):
        out = []
        for k, d in enumerate([2, 2, 3]):
            poly = s.Poly(W[i, k].expand(), b, t)
            assert poly.total_degree() <= d
            out.extend([poly.coeff_monomial(m) for m in mon(d)])
        return out

    return s.Matrix([row(i) for i in range(50)])


def scroll(B0, T0, L, M, N):
    return s.Matrix(
        [
            f * mm.subs({b: B0, t: T0})
            for f, d in zip([L, M, N], [2, 2, 3])
            for mm in mon(d)
        ]
    )


def tangent(C):
    B0 = (al - 1) / (be - 1)
    T0 = -(2 * al * be - al - be) / (be - 1)
    L = (1 - al * be) * (al - 1) / (2 * (be - 1) ** 2)
    arc = scroll(B0 + h * L, T0 - h * be * L, 1, 1 + h * be * B0, h)
    point, vec = arc.subs(h, 0), arc.diff(h).subs(h, 0)
    zero(C.subs(ga, al * be - al - be) * vec)
    return point.subs({al: 0, be: 0}), vec.subs({al: 0, be: 0})


def weight_two(vec):
    # Rank of the products of hyperplanes annihilating the center.
    l1, l2, l3 = s.symbols("l1 l2 l3")
    mons = list(scroll(b, t, l1, l2, l3))
    assert vec[12] == 1
    lin = [v - d * mons[12] for i, (v, d) in enumerate(zip(mons, vec)) if i != 12]
    quad = sorted(
        set(x * y for x, y in combinations_with_replacement(mons, 2)), key=str
    )

    def row(f):
        coef = s.expand(4 * f).as_coefficients_dict()
        assert set(coef) <= set(quad)
        assert all(v.is_Integer for v in coef.values())
        return [int(coef.get(k, 0)) for k in quad]

    M = flint.fmpz_mat([row(x * y) for x, y in combinations_with_replacement(lin, 2)])
    assert len(quad) == 115 and M.rank() == 114
    return [M.nrows(), M.ncols(), 114]


def normal_point(x0):
    E, _, Q, _, N1, _ = O.local_basis()

    def jet(z):
        return s.Matrix(
            [
                s.Rational(str(poly.get(tuple(int(i == j) for i in range(6)), 0)))
                for (r, q), poly in zip(O.P.pairs, z)
                if q < 5
                for j in range(5)
            ]
        )

    N = s.Matrix.hstack(*(jet(O.V.combine(row, E)) for row in N1))
    L = orbit_matrix().subs({al: 0, be: 0, ga: 0})
    M = N.row_join(L)
    assert M.rank() == 25
    vals = M.gauss_jordan_solve(x0)[0]
    assert vals[5] == -1 and all(5 not in row for row in O.K_BASIS)
    return [str(v) for v in vals]


def compute():
    straightened()
    C = jet_matrix(*frame_identities())
    rows = [
        2,
        3,
        6,
        7,
        8,
        10,
        11,
        13,
        15,
        16,
        18,
        19,
        20,
        21,
        25,
        28,
        30,
        31,
        33,
        35,
        46,
        48,
    ]
    det = s.factor(C[rows, :].det(method="domain-ge"))
    assert (
        s.expand(
            det
            - 16 * (be - 2) * (ga + 1) ** 2 * (al * be - 1) * (al * be - al - be - ga)
        )
        == 0
    )
    C0 = C.subs({al: 0, be: 0, ga: 0})
    assert C0.rank() == 21
    pt, vec = tangent(C)
    return dict(
        version="v0.66",
        frame_identities=True,
        etale_determinant=etale(),
        jet_matrix_sha256=sha256(str(C).encode()).hexdigest(),
        rows=rows,
        determinant=str(det),
        rank_Q000=21,
        center_Q000=list(map(str, vec)),
        normal_and_U2_Q000=normal_point(C0 * pt),
        weight_two=weight_two(vec),
        source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: C^z_18 jet projection, rank 22/21, center, K-test, products 114/115")
