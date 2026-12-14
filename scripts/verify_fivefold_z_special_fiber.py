#!/usr/bin/env python3
"""Exact first-jet and Hilbert function tests at q* for C^z_18.

The argument identifying the two exceptional images, the general flat limit
and the Hilbert--Samuel multiplicity is in fivefold-z-special-fiber.tex.
"""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as s
import verify_fivefold_z_general_fiber as general

CERTIFICATE = (
    Path(__file__).resolve().parents[1]
    / "certificates"
    / "fivefold_z_special_fiber.json"
)
a, b, c, p, m, n, rho = general.a, general.b, general.c, general.p, general.m, general.n, general.rho
al, de, ep, be = s.symbols("alpha delta epsilon beta")
j, t, D, xi = general.j, general.t, general.D, general.xi
h, l1, l2 = s.symbols("h l1 l2")
base = [al, de, ep, be]
origin = dict.fromkeys(base, 0)
Q = general.skew([0, 1, al, 0, 0, de, ep, 0, be, 1])


def frames():
    F = general.frame(a, b, c, p, m, n, rho)
    Y = F * Q * F.T
    J = s.Matrix([Y[i, k] for i, k in general.pairs]).jacobian(
        [b, c, p, m, n, rho] + base
    )
    det = J.subs(origin | {a: 1, b: 0, c: 0, p: 1, m: 0, n: 0, rho: 1}).det()
    assert det == -4
    general.zero(
        [
            Y[3, 4] - rho**2 * (a * p - b * c) * (1 - de * m + ep * n + m * n),
            Y[0, 1]
            - Y[0, 4]
            + Y[1, 3]
            - (a * p - b * c) * (a * b - rho * (a * (n - de) + b * (ep + m))),
        ]
    )
    H = s.Symbol("H")
    L = general.frame(1, b, 0, 1, j - ep, de - b * j, 1)
    M = general.frame(1, 0, c, p, 0, 0, 1)
    N = general.frame(1, 0, 0, 1, H / 2, 0, 1 / H)
    general.zero(
        a**2 * M * N * L
        - general.frame(
            a, a * b, a * c, a * (c * b + p), j + H / 2 - ep,
            de - b * j + b * H / 2, a / H
        )
    )
    P = ep + b * be
    G = P - j
    V = de + 2 * b * ep + b**2 * be - b * j
    U = al + 3 * b * de + 3 * b**2 * ep + b**3 * be - 2 * b**2 * j
    T = j**2 - (1 + de * ep) / b
    general.zero(
        L * Q * L.T - general.skew([b, 1, U, V, 0, V, P, G, be, -b * T])
    )
    return L, general.average(b, U, V, P, G, be, T, D, xi)


def jets():
    L, J = frames()
    full = general.jet_column(general.pull(L, J))
    N = s.Matrix.hstack(
        *[general.jet_column(general.gauge(Q, *v)) for v in s.eye(3).tolist()]
    )
    ids = [0, 1, 5]
    assert abs(N[ids, :].det()) == 2
    Z = (
        (full - N * N[ids, :].inv() * full[ids, :])
        .subs(j, (t + de + b * ep) / (2 * b))
        .applyfunc(s.expand)
    )
    Z0, Z1, Z2 = Z.subs({D: 0, xi: 0}), Z.diff(D), Z.diff(xi)
    general.zero(Z - Z0 - D * Z1 - xi * Z2)
    W = s.Matrix.hstack(Z0 + Z2, b * Z0 + Z1, b * Z0).applyfunc(s.expand)
    S = s.zeros(50, 3)
    for k, degree in enumerate([2, 2, 3]):
        for i in range(50):
            f = s.Poly(W[i, k], b, t, domain=s.QQ[al, de, ep, be])
            assert f.total_degree() <= degree
            S[i, k] = sum(
                v * b**r * t**d * h**(degree - r - d)
                for (r, d), v in f.terms()
            )
    C = s.Matrix(
        [
            [
                s.Poly(W[i, k], b, t).coeff_monomial(w)
                for k, d in enumerate([2, 2, 3])
                for w in general.mon(d)
            ]
            for i in range(50)
        ]
    )
    assert C.subs(dict(zip(base, [1, 2, 3, 4]))).rank() == 22
    return S, C


def center(S, C):
    C0 = C.subs(origin)
    assert C0.rank() == 18
    A, B, C3 = [S[:, k].subs(origin) for k in range(3)]
    general.zero((C3 - h * B).subs(t, 0))
    X = S * s.Matrix([l1, l2, 1])
    # The chart h=1 is dense in the proposed smooth center.
    general.zero(
        X.subs(h, 1).subs(
            {l1: 0, l2: -1, al: -b * de, ep: -b * be, t: de - b**2 * be},
            simultaneous=True,
        )
    )
    # Differential in the normal variables l1,l2+h,t-h*de-b*ep,
    # h*al+b*de,h*ep+b*be. Compute in h!=0 and check on b!=0.
    d = X.jacobian([l1, l2, t, al, ep, de, be]).subs(origin | {l1: 0, l2: -h, t: 0})
    R = d[:, :5]
    R[:, 4] += b * R[:, 2]
    R[:, 3:] = R[:, 3:].applyfunc(lambda f: s.cancel(f / h))
    general.zero(b * R[:, 3] - d[:, 5] - h * d[:, 2])
    general.zero(b * R[:, 4] - d[:, 6])
    mon = [h * h, h * b, b * b]
    blocks = [
        s.Matrix([[s.Poly(f, h, b).coeff_monomial(w) for w in mon] for f in R[:, k]])
        for k in range(5)
    ]
    general.zero(R - s.Matrix.hstack(*[M * s.Matrix(mon) for M in blocks]))
    assert s.Matrix.hstack(*blocks).rank() == 15
    # Modulo the span of the second component, the residual row space
    # consists of bh U, b^2 U, h^2 V, bh V.
    L = s.Matrix.hstack(*C0.T.nullspace()).T
    quotient = L * s.Matrix.hstack(*blocks)
    assert list(quotient.rref()[1]) == [10, 11, 12, 13]
    assert all(
        not any(quotient[:, k]) for k in range(15) if k not in [10, 11, 12, 13]
    )
    # Directions invisible in the quotient at the two endpoints.
    W = ((C3 - h * B) / t).applyfunc(s.cancel)
    core = s.Matrix.hstack(A, B, W)
    for chart, idx, slot in [({h: 1, b: 0}, 3, 0), ({h: 0, b: 1}, 4, 1)]:
        K = core.subs(chart)
        v = R[:, idx].subs(chart) - (-1)**slot * K[:, slot].diff(t).subs(t, 0) / 2
        assert K.subs(t, 0).row_join(v).rank() == 3
    return R


def hilbert():
    d, z = s.symbols("d z")

    def choose(n, k):
        return s.prod(n - i for i in range(k)) / s.factorial(k)

    core = choose(2 * d + 2, 2) * choose(d + 2, 2)
    scroll = (2 * d + 1) * choose(d + 4, 4)
    relation = 2 * d * choose(d + 3, 4)
    common = (2 * d + 1) * choose(d + 2, 2)
    generic = (d + 1) * (d + 2) * (33 * d**2 + 43 * d + 12) / 24
    assert not s.expand(core + scroll - relation - common - generic)
    # Generate sum f(d) z^d by applying f(z d/dz) to 1/(1-z).
    def series(f):
        out = 0
        for coeff in s.Poly(f, d).all_coeffs():
            out = s.cancel(z * s.diff(out, z) + coeff / (1 - z))
        return out

    cone1 = series(core) / (1 - z) ** 4
    cone2 = (series(scroll) - z * series(relation)) / (1 - z) ** 4
    assert s.cancel(cone2 * (1 - z) ** 9) == 1 + 10 * z + 8 * z**2
    degrees = [
        int(s.cancel(f * (1 - z) ** 9).subs(z, 1)) for f in [cone1, cone2]
    ]
    assert degrees == [24, 19]
    return degrees


def compute():
    S, C = jets()
    R = center(S, C)
    return dict(
        version="v0.68",
        etale_determinant=-4,
        jet_matrix_sha256=sha256(str(C).encode()).hexdigest(),
        ranks_general_and_special=[22, 18],
        center_vanishing=True,
        exceptional_coefficients_sha256=sha256(str(R).encode()).hexdigest(),
        exceptional_span_rank=15,
        quotient_coordinates=["hb U", "b^2 U", "h^2 V", "hb V"],
        endpoint_tangents=True,
        flat_limit_hilbert_identity=True,
        tangent_cycle_degrees=hilbert(),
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
    print("PASS: C^z_18 at q*, center, exceptional span, flat limit, degrees 24 + 19")
