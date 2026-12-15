#!/usr/bin/env python3
"""Double nonvertical component with a quintic evaluation hypersurface.

All tangent and obstruction ranks are in the complete Euler space.
The polynomial Jacobi kernel and the evaluation identities are checked
as exact polynomial identities over the rationals.
"""

from argparse import ArgumentParser
from pathlib import Path
import json
import flint
import sympy as S

from verify_fivefold_omega8_model import (
    E,
    F,
    L,
    P,
    V,
    lie,
    mirror,
    model,
    pfaffian,
    weights,
)
from verify_fivefold_omega8_open import SLOTS, ranks
from verify_fivefold_qstar_open_fourteen import matrix_from_lie
from verify_fivefold_brho_constants import T, pfaffians

CERTIFICATE = (
    Path(__file__).resolve().parents[1] / "certificates" / "fivefold_quintic.json"
)
R = flint.fmpq_mpoly_ctx.get(("x",))
(x,) = R.gens()
NORMAL = {64: F(8, 9), 34: F(8, 9), 67: F(1), 48: F(8, 9), 29: F(-91, 54), 26: F(-8)}
GENERATORS = [{10: 1, 1: 1, 8: -9}, {11: 1}]


def encode(row):
    return {str(i): str(v) for i, v in sorted(row.items()) if v}


def source():
    _, co, den = model()
    ring = flint.fmpq_mpoly_ctx.get(("k", "r", "tau"))
    k, r, tau = ring.gens()
    zero = ring.constant(0)

    def restored(**parameters):
        row = [zero] * 29
        row[28] = k
        for label, value in parameters.items():
            row[SLOTS[label]] = zero + value
        divisor = den.compose(*row)
        assert divisor(2, 3, 0)
        coeff = [p.compose(*row) for p in co]
        assert all(not p % divisor for p in coeff)
        coeff = {i: p // divisor for i, p in enumerate(coeff) if p}
        pi = V.combine(coeff, E)
        assert not P.sparse_column(P.linearized(pi, pi))
        assert not any(pfaffian(pi, 0, 1, 2, j) for j in [3, 4])
        return coeff

    # Dilate by r on T0. For the second chart, use 2r+3 tau^2.
    t0 = restored(h=r, A=r * r, a=-r * r / 2, f=2 * (k - 1))
    delta = 2 * r + 3 * tau**2
    other = restored(
        q=tau * delta,
        s=delta,
        B=r * delta,
        e=4 * (k - 1),
        a=12 * (k - 1) * tau - r * delta / 2,
    )
    limit = V.combine(
        {i: v.subs({2: 0}) for i, v in other.items() if v.subs({2: 0})}, E
    )
    doubled = V.combine({i: v * 2 ** weights[i] for i, v in t0.items()}, E)
    assert not P.sparse_column(P.badd(limit, mirror(doubled), -1))
    point = {i: p(2, 3, 0) for i, p in t0.items() if p(2, 3, 0)}
    return point, dict(
        T0=encode(t0),
        second_chart=encode(other),
        both_families_Poisson_and_vertical=True,
        mirror_specialization=True,
        point=encode(point),
    )


def curve(point):
    full = {}
    L.accumulate(full, point, (1 - x) ** 2)
    L.accumulate(full, NORMAL, -9 * x * (1 - x) ** 2)
    L.accumulate(full, {64: 1, 48: 1, 34: 1, 26: -9}, -8 * x * x * (1 - x))
    L.accumulate(full, {29: F(32, 3)}, x * x * (3 - x))
    q = V.combine(full, E)
    assert not P.sparse_column(P.linearized(q, q))
    entries = P.entry(q, 0, 1)
    assert not entries and not pfaffian(q, 0, 1, 2, 3)
    assert pfaffian(q, 0, 1, 2, 4) == {
        (0, 1, 0, 0, 0, 0): 8 * x * (x - 1) ** 3,
        (2, 1, 0, 0, 0, 0): -648 * x * (x - 1) ** 3,
    }
    orbit = [P.sparse_column(P.lie_derivative(v, q)) for v in lie]
    for g in GENERATORS:
        result = {}
        for i, value in g.items():
            L.accumulate(result, orbit[i], value)
        assert not result
    a, b = map(matrix_from_lie, GENERATORS)
    assert all((v * w).is_zero_matrix for v in [a, b] for w in [a, b])
    assert a.todok() == {(1, 4): 1, (2, 0): -9, (2, 3): 1}
    assert b.todok() == {(2, 4): 1}
    assert a.rank() == 2 and b.rank() == 1
    return full, q


def jacobi_kernel(full, q, der, normal):
    # Determine the coefficients by fixed-pivot lifting; then check
    # the whole polynomial identity, including the highest terms.
    zero = F(0)
    coeff = [
        {
            i: v.to_dict().get((j,), zero)
            for i, v in full.items()
            if v.to_dict().get((j,), zero)
        }
        for j in range(4)
    ]
    parts = [V.combine(c, E) for c in coeff]
    assert not P.sparse_column(
        P.badd(V.combine({i: x**i for i in range(4)}, parts), q, -1)
    )
    divisor = ((1 - x) ** 4 * (2 * x + 13) / 13).to_dict()
    kernel = []
    out = {}
    for j in range(8):
        col = {}
        for i in range(1, min(j, 3) + 1):
            L.accumulate(
                col, P.sparse_column(P.linearized(parts[i], kernel[j - i])), -1
            )
        rem, preimage = der.solve(col)
        assert not rem
        L.accumulate(preimage, normal, divisor.get((j,), zero))
        kernel.append(V.combine(preimage, E))
        L.accumulate(out, preimage, x**j)
    assert all(out.get(i, R.constant(0))(0) == normal.get(i, 0) for i in range(126))
    assert not P.sparse_column(P.linearized(q, V.combine(out, E)))
    return out


def verify_tangent(point, full, q):
    p = V.combine(point, E)
    orbit = [P.sparse_column(P.lie_derivative(v, p)) for v in lie] + [
        P.sparse_column(p)
    ]
    jac = [P.sparse_column(P.linearized(p, b)) for b in E]
    der = L.Span()
    for i, col in enumerate(jac):
        der.add(col, i)
    tangent = L.Span()
    for i, col in enumerate(orbit):
        tangent.add(col, i)
    assert tangent.relations == GENERATORS
    prime = V.combine(
        {i: v.derivative(0)(0) for i, v in full.items() if v.derivative(0)(0)}, E
    )
    assert tangent.add(P.sparse_column(prime), 16)[0]
    for rel in der.relations:
        w = V.combine(rel, E)
        if tangent.add(P.sparse_column(w), 17)[0]:
            break
    assert len(tangent) == 16
    kernel = jacobi_kernel(full, q, der, rel)
    # Two Pfaffian derivatives cut out the entire vertical scheme at p.
    deform = {i: R.constant(v) for i, v in point.items()}
    L.accumulate(deform, rel, x)
    pf = pfaffian(V.combine(deform, E), 0, 1, 2, 3)
    assert pf[(2, 3, 0, 0, 0, 0)].derivative(0)(0) == F(-4374, 13)
    frame = orbit + [P.sparse_column(prime), P.sparse_column(w)]
    obstruction = P.sparse_column(P.linearized(w, w))
    at2 = V.combine({i: v(2) for i, v in full.items() if v(2)}, E)
    moved = [P.sparse_column(P.lie_derivative(v, at2)) for v in lie] + [
        P.sparse_column(at2)
    ]
    evaluation = [
        {row: v for row, v in col.items() if not any(row[1])} for col in moved
    ]
    checks = dict(
        G=ranks(orbit[:-1]),
        H=ranks(orbit),
        family=ranks(frame[:-1]),
        tangent=ranks(frame),
        Jacobi=ranks(jac),
        Jacobi_plus_obstruction=ranks(jac + [obstruction]),
        full_source=ranks(frame + [P.sparse_column(E[i]) for i in der.selected]),
        evaluation_at_two=ranks(evaluation),
    )
    assert [v["rank"] for v in checks.values()] == [13, 14, 15, 16, 110, 111, 126, 9]
    return dict(
        **checks,
        generators=[encode(g) for g in GENERATORS],
        normal=encode(rel),
        image_preimages=der.selected,
        kernel=encode(kernel),
        vertical_derivative="-4374/13",
        kernel_identity=True
    )


def quintic_identity():
    a, b, c, d, e, f, g, h, i, j = S.symbols("A B C D E F G H I J")
    M = T.CAP.matrix((a, b, c, d, e, f, g, h, i, j))
    p = pfaffians(M)
    assert p[3] == -a * i + b * g - c * e and p[4] == a * h - b * f + c * d

    def form(m, z):
        return m[0, 1] * z[3] ** 2 + m[0, 2] * z[3] * z[4] + m[1, 2] * z[4] ** 2

    theta = S.expand(form(M, p))
    zeta = S.Symbol("zeta")
    Dmat = S.Matrix([[zeta + b, 2 * c], [-2 * a, zeta - b], [-p[4], p[3]]])
    delta, m3, m4 = [
        S.expand(Dmat.extract(rows, [0, 1]).det()) for rows in [[0, 1], [0, 2], [1, 2]]
    ]
    assert delta == zeta**2 - b**2 + 4 * a * c
    assert S.expand(p[4] * m3 - p[3] * m4) == 2 * theta
    assert theta.coeff(i, 2) == a**3 and theta.coeff(d, 2) == c**3
    normal = T.CAP.normal(0, 1, 1, 0, 0)
    assert form(normal, pfaffians(normal)) == -1
    r, s, t, v, u, w = S.symbols("r s t v u w")
    pp = S.Matrix(S.symbols("p0:5"))
    for act, character in [
        (T.CAP.linear(S.Matrix([[1, t], [0, 1]]), 1), 1),
        (T.CAP.linear(S.Matrix([[1, 0], [t, 1]]), 1), 1),
        (T.CAP.linear(S.diag(r, s), v), v**2 * (r * s) ** 9),
        (T.CAP.shear(u, w), 1),
    ]:
        assert (
            S.cancel(
                form(act * M * act.T, act.det() * act.inv().T * pp)
                - character * form(M, pp)
            )
            == 0
        )
    return dict(quintic=str(theta), Q000=-1, weight="lambda^2 det(g)^9", scaling="mu^5")


def normalized(b, c, d, e, g, h, i, j):
    # Input A=0 and F=C D/B, so p_4=0.
    l = c / b
    e1 = e - l * d
    h1 = h - l**2 * d
    g1 = g - l * e
    i1 = i - l * h - 2 * l * g + l**2 * e + l**3 * d
    return b, d, g1, i1, j + e1 * (h1 - g1) / b


def check_normalization():
    b, c, d, e, g, h, i, j = S.symbols("B C D E G H I J")
    M = T.CAP.matrix([0, b, c, d, e, c * d / b, g, h, i, j])
    L0 = T.CAP.linear(S.Matrix([[1, 0], [-c / b, 1]]), 1)
    V0 = L0 * M * L0.T
    L1 = T.CAP.shear(V0[2, 3] / b, -V0[0, 4] / b)
    b1, d1, g1, i1, j1 = normalized(b, c, d, e, g, h, i, j)
    Y = T.CAP.matrix([0, b1, 0, d1, 0, 0, g1, 0, i1, j1])
    assert (L1 * V0 * L1.T - Y).applyfunc(S.cancel) == S.zeros(5)
    rho, nu, mu = S.symbols("rho nu mu")
    diag = T.CAP.linear(S.diag(1, rho), nu)
    M0 = T.CAP.matrix([0, b, 0, d, 0, 0, g, 0, i, j])
    rhs = T.CAP.matrix(
        [
            0,
            b * rho**2,
            0,
            nu * d,
            0,
            0,
            nu * rho**2 * g,
            0,
            nu * rho**3 * i,
            nu**2 * rho * j,
        ]
    )
    ell = S.Symbol("ell")
    assert T.CAP.linear(S.diag(ell, ell * rho), ell * nu) == ell**2 * diag
    assert diag * M0 * diag.T == rhs


def verify_normalizer(a, b, c, d, e, t, A, B, C, D, E1, F1, G, H, I, J):
    assert (
        A == 0
        and S.expand(B - (1 - 81 * a**2)) == 0
        and S.expand(C - 3 * b * (1 - 27 * a)) == 0
    )
    assert S.expand(D - (1 - 9 * a) * B) == 0 and S.expand(E1 + 9 * b * B) == 0
    assert (
        S.expand(F1 - (1 - 9 * a) * C) == 0 and S.expand(G + 8 * t * b + 9 * b * C) == 0
    )
    assert S.expand(H.diff(d) - 3 - 81 * a) == 0
    assert (
        S.expand(I.subs(b, 0) - 1) == 0
        and S.expand(J.diff(d).subs(b, 0) - 8 * (t - 1)) == 0
    )
    K0 = S.symbols("k0:4")
    l, m = S.symbols("l0:3"), S.symbols("m0:3")

    def sym(p):
        return S.Matrix([[p[0], p[1]], [p[1], p[2]]])

    K = S.Matrix(2, 2, K0)
    U = sym((a, b, c))
    W = K * U + U * K.T + sym(l) - U * sym(m) * U
    vel = S.Matrix([W[0, 0], W[0, 1], W[1, 1]])
    jac = vel.jacobian((a, b, c))
    tensor = T.CAP.matrix([A, B, C, D, E1, F1, G, H, I, J])
    hor = tensor[:3, :3]
    scale = S.Symbol("scale")
    line = (
        sum((vel[j] * hor.diff(v) for j, v in enumerate((a, b, c))), S.zeros(3))
        - jac * hor
        - hor * jac.T
        + scale * hor
    )
    eq = [co for p in line for co in S.Poly(p, a, b, c).coeffs()]
    mat, _ = S.linear_eq_to_matrix(eq, [*K0, *l, *m, scale])
    assert mat.rank() == 8
    assert mat * S.Matrix(
        [0, 0, 0, K0[3], m[0] / 81, 0, l[2], m[0], 0, 0, 2 * K0[3]]
    ) == S.zeros(len(eq), 1)
    r, s, u, w, p, q, k = S.symbols("r s u w p q k")
    delta = 81 * s * a + r
    moved = (w * d + p * a + q * b + k) / delta
    action = S.Matrix(
        [
            (r * a + s) / delta,
            u * b / delta,
            u**2 * (c - 81 * s * b * b / delta),
            moved,
            u * (w * e + p * b + q * c - 81 * s * b * moved),
        ]
    )
    jac = action.jacobian((a, b, c, d, e))

    def bracket(i, j):
        return (jac[i, :] * tensor * jac[j, :].T)[0]

    det = r * r - 81 * s * s
    assert S.cancel(bracket(0, 2) - u**2 * det * B / delta**2) == 0
    assert S.cancel(bracket(0, 3) - det * w * D / delta**3) == 0
    assert S.cancel(bracket(0, 4).subs(b, 0) - u * q * det * B / delta**2) == 0
    assert S.cancel(bracket(2, 4).subs({q: 0, b: 0}) - u**3 * w) == 0
    assert (
        S.cancel(bracket(1, 4).subs(q, 0).diff(b).subs(b, 0) + 8 * t * u**2 * w / delta)
        == 0
    )
    assert (
        S.cancel(
            bracket(3, 4).subs({q: 0, b: 0}).diff(d) - 8 * u * w**2 * (t - 1) / delta
        )
        == 0
    )


def normalized_evaluation(q):
    check_normalization()
    a, b, c, d, e, t, z = S.symbols("a b c d e t z")
    base = [a, b, c, d, e]

    # t=x/(x-1); work with the scaled family Q(x)/(x-1)^2.
    def entry(j, l):
        ans = 0
        for m, p in P.entry(q, j, l).items():
            assert not m[5]
            cp = sum(
                S.Rational(str(v)) * (t / (t - 1)) ** deg
                for (deg,), v in p.to_dict().items()
            )
            ans += S.cancel((t - 1) ** 2 * cp) * S.prod(
                w**k for w, k in zip(base, m[:5], strict=True)
            )
        return ans

    A, B, C, D, E1, F1, G, H, I, J = [
        entry(j, l)
        for j, l in [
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
        ]
    ]
    verify_normalizer(a, b, c, d, e, t, A, B, C, D, E1, F1, G, H, I, J)
    assert not A and S.cancel(B * F1 - C * D) == 0
    U, V1 = 1 - 9 * a, 1 + 9 * a
    bn, dn, gn, inorm, jn = (
        S.cancel(v.subs({b: V1 * z})) for v in normalized(B, C, D, E1, G, H, I, J)
    )
    assert (
        S.cancel(bn - U * V1)
        == S.cancel(dn - U**2 * V1)
        == S.cancel(gn + 8 * t * V1 * z)
        == 0
    )
    assert S.cancel(inorm.diff(d) - 72 * z / U) == 0
    chi = (t - 1) / (9 * z)
    tail = 64 * z * t * (2 * t - 1) / 3 - 96 * z**2 * (5 * t - 2)
    assert S.cancel(jn - U * (1 + chi) * inorm + U * chi - V1 * tail) == 0
    # An actual nondegenerate point for all divisions in the inverse map.
    test = {a: 1, c: 3, d: 4, e: 5, t: 2, z: S.Rational(1, 5)}
    assert all(p.subs(test) for p in [U, V1, z, t, t - 1, bn, dn, gn, chi])
    return dict(
        chart=["t=x/(x-1)", "b=(1+9a)z"],
        I=str(S.factor(inorm)),
        I_d=str(72 * z / U),
        chi=str(chi),
        tail=str(tail),
        sample_normalized=list(
            map(str, [r.subs(test) for r in [bn, dn, gn, inorm, jn]])
        ),
    )


def endpoints(full):
    # The four coefficient vectors span a projective 3-space.
    powers = [{i: c for i, f in full.items()
               if (c := f.to_dict().get((j,), 0))} for j in range(4)]
    assert ranks([P.sparse_column(V.combine(v, E)) for v in powers])["rank"] == 4
    ends = [{i: f(1) for i, f in full.items() if f(1)}, powers[3]]
    assert ends == [{29: F(64, 3)}, {67: F(-9), 29: F(9, 2)}]
    a, b = (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0)
    for j, entries in [(29, {(3, 4): {b: 2}}),
                       (67, {(2, 3): {a: -1}, (2, 4): {b: -1}})]:
        for m in range(5):
            for n in range(m + 1, 5):
                assert P.entry(E[j], m, n) == entries.get((m, n), {})
    checks = []
    for point, size in zip(ends, [5, 8], strict=True):
        p = V.combine(point, E)
        orbit = [P.sparse_column(P.lie_derivative(v, p)) for v in lie]
        g = ranks(orbit)
        h = ranks(orbit + [P.sparse_column(p)])
        assert g["rank"] == h["rank"] == size
        checks.append(dict(point=encode(point), G=g, H=h))
    return checks



def compute():
    point, src = source()
    full, q = curve(point)
    tensor = dict(
        Euler=encode(full),
        Jacobi_zero=True,
        A_zero=True,
        p4_zero=True,
        minus_p3="8*x*(x-1)^3*b*(1-81*a^2)",
    )
    return dict(
        source=src,
        curve=tensor,
        endpoints=endpoints(full),
        rank_and_identities=verify_tangent(point, full, q),
        constants=quintic_identity(),
        rational_inverse=normalized_evaluation(q),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print(
        "PASS: nonvertical double component, quintic evaluation and rational inverse."
    )
