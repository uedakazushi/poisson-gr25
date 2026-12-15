#!/usr/bin/env python3
"""Ranks along B(t), normal obstructions, and smooth 14-dimensional orbits."""

from argparse import ArgumentParser
from itertools import combinations_with_replacement, combinations
from pathlib import Path
import json

from flint import fmpq_mpoly_ctx
import sympy as S

from verify_fivefold_nonvertical_e5 import (
    E,
    F,
    P,
    V,
    Q,
    at,
    bracket,
    col,
    curve,
    evaluate,
    orbit,
    pfaffian,
    ranks,
    t,
)
from verify_fivefold_quintic_local import determinant_up_to_sign, span, sample, convert
from verify_fivefold_qstar_open_fourteen import matrix_from_lie

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_b_local.json")
RING = fmpq_mpoly_ctx.get(("t",))
B, R = curve()
MINUS_EIGHT = S.Integer(-8)
SPECIAL = {
    S.Rational(a): r
    for a, r in (
        (-64, 109),
        (-24, 108),
        ("-128/7", 110),
        (-16, 109),
        ("-144/11", 110),
        ("-32/3", 103),
        (-8, 110),
        ("-48/7", 110),
        (-4, 108),
        (0, 109),
        (16, 109),
    )
}
EXTRA = {
    S.Integer(-64): [{70: 1, 5: F(-7, 50), 31: F(-21, 50)}, {114: 1, 37: F(7, 50)}],
    S.Rational(-128, 7): [{115: 1}],
    S.Rational(-144, 11): [{122: 1}],
    S.Rational(-48, 7): [{108: 1, 29: F(-49, 50)}],
    MINUS_EIGHT: [{103: 1}],
}
HEIGHTS = {
    S.Integer(-64): [F(3, 2), F(1)],
    S.Rational(-128, 7): [F(3, 2)],
    S.Rational(-144, 11): [F(5, 2)],
    S.Rational(-48, 7): [F(1, 2)],
    MINUS_EIGHT: [F(0)],
}


def clear(row):
    return V.combine(
        {
            i: RING.from_dict(
                {m: F(str(v)) for m, v in S.Poly(S.cancel(z * (t + 14)), t).terms()}
            )
            for i, z in row.items()
        },
        E,
    )


def matrices():
    q = clear(B)
    r = clear(R)
    b = V.combine(
        {
            i: RING.from_dict(
                {
                    m: F(str(v))
                    for m, v in S.Poly(S.cancel(z * (t + 14)), t).diff(t).terms()
                }
            )
            for i, z in B.items()
        },
        E,
    )
    assert not bracket(q, q) and not bracket(q, r)
    O = convert(orbit(q) + [col(q), col(b), col(r)])
    J = convert([bracket(q, e) for e in E] + [bracket(r, r)])
    return O, J


def minor(cols, expected, reverse=False):
    allrows = sorted({k for c in cols for k in c}, reverse=reverse)
    if reverse:
        ids = {k: j for j, k in enumerate(allrows)}
        C = [{ids[r]: v for r, v in c.items()} for c in cols]
    else:
        C = cols
    D = span(sample(C, F(1)))
    assert len(D) == expected
    rows = [allrows[i] if reverse else i for i in D.pivots]
    Z = [
        {i: cols[j][k] for i, k in enumerate(rows) if k in cols[j]} for j in D.selected
    ]
    det = determinant_up_to_sign(Z)
    assert det(1)
    return det, dict(
        columns=D.selected,
        rows=[[i, *m] for i, m in rows],
        at_one=str(abs(det(1))),
        factors=[[str(f), e] for f, e in det.factor()[1]],
    )


def check_six(a):
    q = at(B, a)
    v = at(B, a, True)
    s = at(R, a)
    T = [v, s]
    obs = [bracket(s, s)]
    reps = []
    for extra, height in zip(EXTRA[a], HEIGHTS[a], strict=True):
        w = V.combine(extra, E)
        assert not bracket(q, w) and not bracket(w, w)
        obs.extend(bracket(w, x) for x in T)
        T.append(w)
        p = P.badd(q, w)
        G = orbit(p)
        H = G + [col(p)]
        hrel = span(H).relations
        X, Y = [
            matrix_from_lie({i: c for i, c in relation.items() if i != 15})
            for relation in hrel
        ]
        assert hrel[1][15] == 1 and 15 not in hrel[0]
        assert [int((X**j).rank()) for j in range(1, 4)] == [3, 1, 0]
        assert S.Rational(str(height)) == Y[2, 2] + Y[2, 2] / 4
        assert S.Rational(str((14 + a) / 14)) == X[0, 4]
        vert = all(not pfaffian(p, 0, 1, 2, j) for j in [3, 4])
        assert vert == (a == MINUS_EIGHT)
        checks = dict(
            G=ranks(G),
            H=ranks(H),
            Jacobi=ranks([bracket(p, e) for e in E]),
            evaluation=ranks(evaluate(G)),
        )
        assert [v["rank"] for v in checks.values()][:3] == [14, 14, 112]
        if a in (S.Integer(-64), S.Rational(-128, 7)):
            assert checks["evaluation"]["rank"] == 10
        reps.append(
            dict(
                **checks,
                extra={str(i): str(c) for i, c in extra.items()},
                vertical=vert,
                lie=[[str(v) for v in row] for row in (X.tolist() + Y.tolist())]
            )
        )
    frame = ranks(orbit(q) + [col(q)] + [col(x) for x in T])
    assert frame["rank"] == 126 - SPECIAL[a]
    obstruction = ranks([bracket(q, e) for e in E] + obs)
    assert obstruction["rank"] == SPECIAL[a] + len(obs)
    return dict(representatives=reps, frame=frame, obstruction=obstruction)


def vertical_signatures():
    from verify_fivefold_omega8_samples import raw

    out = {}
    for label, expected in [("Z6", [2, 1, 0]), ("E2", [3, 1, 0]), ("E4", [3, 2, 1])]:
        G = orbit(V.combine(raw(label), E))
        kernel = span(G).relations
        assert len(kernel) == 1
        A = matrix_from_lie(kernel[0])
        profile = [int((A**k).rank()) for k in (1, 2, 3)]
        assert profile == expected and A.trace() == 0
        out[label] = dict(
            orbit=ranks(G),
            matrix=[[str(v) for v in row] for row in A.tolist()],
            profile=profile,
        )
    return out


def quadratics(a):
    """Find a complementary tangent frame; compare the row space in coker D."""
    q = at(B, a)
    tangents = [at(B, a, True), at(R, a)]
    O = orbit(q) + [col(q)]
    J = [bracket(q, e) for e in E]
    D = span(J)
    T = span(O + list(map(col, tangents)))
    extras = []
    for rel in D.relations:
        w = V.combine(rel, E)
        if T.add(col(w), 16 + len(tangents))[0]:
            tangents.append(w)
            extras.append({str(i): str(v) for i, v in rel.items()})
    assert len(T) + len(D) == 126
    u, s, b, c, d, e = S.symbols("u s b c d e")
    variables = (u, s, b, c, d, e)[: len(tangents)]
    rows = {}
    for i, j in combinations_with_replacement(range(len(tangents)), 2):
        residual, _ = D.solve(bracket(tangents[i], tangents[j]))
        for k, v in residual.items():
            rows[k] = rows.get(k, 0) + S.Rational(str(v)) * variables[i] * variables[
                j
            ] * (1 if i == j else 2)
    forms = {
        -24: [b * u, c * u, d * u, s**2, c * s, d * s, d * (5 * c + 14 * d)],
        -16: [
            175 * b * u - 48 * d * s,
            35 * c * u + 16 * d * s,
            s**2,
            s * (b - 5 * c),
            (b + 2 * c) * (3 * b - c),
        ],
        -4: [b * u - 3 * e * s, c * u, d * u + 2 * e * s, s**2, b * s, c * s, d * s],
        16: [
            5 * b * u + 144 * d * s,
            5 * c * u - 96 * d * s,
            s**2,
            s * (2 * b - 7 * c),
            c * (b - c),
        ],
    }[a]

    def coeff(f):
        return {idx: F(str(v)) for idx, v in S.Poly(f, *variables, domain=S.QQ).terms()}

    equations = list(map(coeff, forms))
    target = span(equations)
    actual = span([coeff(f) for f in rows.values()])
    assert len(actual) == len(target) == len(forms)
    assert all(not actual.solve(w)[0] for w in equations)
    return dict(
        frame=ranks(O + list(map(col, tangents))),
        extra=extras,
        obstructions=list(map(str, forms)),
    )


def minus24():
    import verify_intrinsic_orbit_action as A
    from verify_fivefold_torus_exhaustion import W

    a = S.Integer(-24)
    q = at(B, a)
    s = at(R, a)
    J = [bracket(q, e) for e in E]
    D = span(J)
    b0 = {61: 1, 30: 2, 28: -1, 25: -1, 17: -1}
    c0 = {92: 1}
    d0 = {
        120: 1,
        49: F(7, 2),
        36: F(147, 50),
        81: F(7, 5),
        44: F(7, 10),
        74: F(7, 5),
        92: F(-14, 5),
    }
    e0 = {114: F(21, 100), 37: F(147, 200)}
    b, c, d, e = [V.combine(x, E) for x in (b0, c0, d0, e0)]
    T = [at(B, a, True), s, b, c, d]
    assert all(not bracket(q, x) for x in T)
    assert len(span(orbit(q) + [col(q)] + list(map(col, T)))) == 18

    def lift(w, n):
        out = []
        for j in range(n):
            residual, coeff = D.solve(bracket(b, w))
            assert not residual
            coeff = {k: -v for k, v in coeff.items()}
            out.append(coeff)
            w = V.combine(coeff, E)
        assert not bracket(b, w)
        return out

    S1 = lift(s, 2)
    D1 = lift(d, 3)
    obs = [bracket(x, y) for x, y in combinations_with_replacement(T, 2)]
    J2 = ranks(J + obs)
    J3 = ranks(
        J
        + obs
        + [
            P.sparse_column(
                P.badd(P.linearized(b, e), P.linearized(d, V.combine(D1[0], E)))
            )
        ]
    )
    assert J2["rank"] == 115 and J3["rank"] == 116
    plane = [
        (1, 0, b0),
        (0, 1, c0),
        (1, 1, {93: F(1, 7), 62: F(-1, 7)}),
        (2, 1, {63: F(-1, 49)}),
    ]
    line = [(0, 1, d0), (0, 2, e0)]
    out = {}
    for name, tab, expected in [
        ("plane", plane, [14, 15, 111, 8]),
        ("conic", line, [14, 14, 112, 10]),
    ]:
        row = {i: S.sympify(v).subs(t, a) for i, v in B.items()}
        ring = fmpq_mpoly_ctx.get(("b", "c"))
        x, y = ring.gens()
        coeff = {i: ring.constant(F(str(v))) for i, v in row.items()}
        for j, k, w in tab:
            for i, v in w.items():
                coeff[i] = coeff.get(i, 0) + x**j * y**k * v
                row[i] = row.get(i, 0) + S.Rational(str(v))
        poly = V.combine(coeff, E)
        assert not bracket(poly, poly)
        p = V.combine({i: F(str(v)) for i, v in row.items()}, E)
        assert all(not pfaffian(p, 0, 1, 2, j) for j in [3, 4]) == (name == "plane")
        G = orbit(p)
        H = G + [col(p)]
        checks = dict(
            G=ranks(G),
            H=ranks(H),
            Jacobi=ranks([bracket(p, f) for f in E]),
            evaluation=ranks(evaluate(G)),
        )
        assert [v["rank"] for v in checks.values()] == expected
        X = matrix_from_lie(span(G).relations[0])
        assert X.trace() == 0 and [(X**j).rank() for j in [1, 2, 3]] == [3, 1, 0]
        out[name] = dict(**checks, euler={str(i): str(v) for i, v in row.items()})
    g = S.eye(5)
    g[4, 1] = S.Rational(7, 25)
    new = A.pullback(5, g, row)
    X0 = S.zeros(5)
    X0[0, 4] = X0[1, 3] = -S.Rational(5, 7)
    X0[2, 1] = 1
    Y = S.diag(1, 0, 1, -1, 0)
    vec = S.Matrix([new.get(i, 0) for i in range(126)])
    assert A.lie_action(5, X0) * vec == S.zeros(126, 1)
    assert A.lie_action(5, Y) * vec == -vec
    old = {i: S.sympify(v).subs(t, -64) for i, v in B.items()}
    old.update({114: 1, 37: S.Rational(7, 50)})
    h = S.eye(5)
    h[1, 4], h[2, 0] = S.symbols("l r")
    moved = A.pullback(5, h, old)
    assert W[86] == W[88]
    assert (moved[86], moved[88], new[86], new[88]) == (-5, 25, -5, 5)
    return dict(
        **out,
        quadratic=J2,
        cubic=J3,
        lifts=[[{str(i): str(v) for i, v in x.items()} for x in z] for z in (S1, D1)]
    )


def compute():
    O, J = matrices()
    M = O[:-2]
    report = {}
    roots = set()
    for name, cols, size in [
        ("orbit", M, 13),
        ("family", O[:-1], 14),
        ("kernel", O, 15),
        ("jacobi", J[:-1], 111),
        ("augmented", J, 112),
    ]:
        m, c = minor(cols, size)
        records = [c]
        if size >= 111:
            n, d = minor(cols, size, True)
            m = m.gcd(n)
            records.append(d)
        for f, _ in m.factor()[1]:
            assert f.degree() == 1
            if -f[0] / f[1] != -14:
                roots.add(S.Rational(str(-f[0] / f[1])))
        report[name] = records
    assert roots == set(SPECIAL) | {S.Rational(-112, 3), S.Integer(-9)}
    direct = {}
    for a in sorted(roots):
        jj = sample(J, F(str(a)))
        hh = sample(O, F(str(a)))
        vals = [ranks(m) for m in [hh[:-2], hh[:-1], hh, jj[:-1], jj]]
        h = 12 if a in [S.Rational(-32, 3), -16, -4, 16] else 13
        r = SPECIAL.get(a, 111)
        assert [d["rank"] for d in vals] == [
            h,
            h + 1,
            h + 2,
            r,
            r + int(a != S.Rational(-32, 3)),
        ]
        direct[str(a)] = vals
    return dict(
        minors=report,
        minus24=minus24(),
        vertical_signatures=vertical_signatures(),
        quadratics={str(a): quadratics(a) for a in (-24, -16, -4, 16)},
        exceptions=direct,
        smooth_orbits={str(a): check_six(a) for a in EXTRA},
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
    print("PASS: ranks on the B curve, seven regular orbits and normal obstructions.")
