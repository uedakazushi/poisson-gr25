#!/usr/bin/env python3
"""All rank jumps on the nonvertical quintic curve, over Q[x]."""

from argparse import ArgumentParser
from pathlib import Path
import json
from flint import fmpq_poly as Poly
from verify_fivefold_quintic import (
    E,
    F,
    L,
    P,
    V,
    curve,
    encode,
    lie,
    ranks,
    source,
    jacobi_kernel,
)

CERTIFICATE = (
    Path(__file__).resolve().parents[1] / "certificates" / "fivefold_quintic_local.json"
)


def bracket(a, b):
    return P.sparse_column(P.linearized(a, b))


def at(polys, a):
    return V.combine({i: v(a) for i, v in polys.items() if v(a)}, E)


def derivative(polys):
    return {i: v.derivative(0) for i, v in polys.items() if v.derivative(0)}


def span(cols):
    result = L.Span()
    for j, col in enumerate(cols):
        result.add(col, j)
    return result


def matrices():
    point, _ = source()
    co, q = curve(point)
    p = V.combine(point, E)
    jac = [bracket(p, b) for b in E]
    tangent = span(
        [P.sparse_column(P.lie_derivative(v, p)) for v in lie]
        + [P.sparse_column(p), P.sparse_column(at(derivative(co), F(0)))]
    )
    assert len(tangent) == 15
    D = span(jac)
    for rel in D.relations:
        if tangent.add(P.sparse_column(V.combine(rel, E)), 17)[0]:
            break
    assert len(tangent) == 16
    kn = jacobi_kernel(co, q, D, rel)
    k = V.combine(kn, E)
    j = convert([bracket(q, b) for b in E] + [bracket(k, k)])
    h = convert(
        [P.sparse_column(P.lie_derivative(v, q)) for v in lie]
        + [
            P.sparse_column(q),
            P.sparse_column(V.combine(derivative(co), E)),
            P.sparse_column(k),
        ]
    )
    return co, kn, j, h


def univariate(p):
    g = Poly()
    for (j,), c in p.to_dict().items():
        g[j] = c
    return g


def convert(columns):
    return [{i: univariate(v) for i, v in col.items()} for col in columns]


def sample(cols, a):
    return [{i: v(a) for i, v in col.items() if v(a)} for col in cols]


def determinant_up_to_sign(cols):
    """Eliminate one row and one column at a time.

    For pivot v and entry w, subtract (w/g) times the pivot column
    after multiplying the target by v/g, with g=gcd(v,w). Divide out
    the resulting column content. Keep both scalings and ignore only
    the sign of the pivot permutations.
    """
    C = {j: y.copy() for j, y in enumerate(cols)}
    N = Poly([1])
    D = Poly([1])
    zero = Poly()
    while C:
        cnt = {}
        for col in C.values():
            for k in col:
                cnt[k] = cnt.get(k, 0) + 1
        _, p, q = min(
            ((cnt[k] - 1) * (len(col) - 1) + v.degree(), j, k)
            for j, col in C.items()
            for k, v in col.items()
        )
        piv = C.pop(p)
        v = piv.pop(q)
        N *= v
        for j, col in C.items():
            if q not in col:
                continue
            w = col.pop(q)
            if not piv:
                continue
            g = v.gcd(w)
            h = v // g
            w = w // g
            D *= h
            row = {
                i: col.get(i, zero) * h - w * piv.get(i, zero)
                for i in col.keys() | piv.keys()
            }
            common = zero
            for x in row.values():
                common = common.gcd(x)
                if common.degree() == 0:
                    break
            if not common:
                return zero
            common *= next(x.leading_coefficient() for x in row.values() if x)
            N *= common
            C[j] = {i: x // common for i, x in row.items() if x}
    assert not N % D
    return N // D


def verify_minor(cols, n, expected):
    base = sample(cols, F(0))
    D = span(base)
    assert len(D) == n
    rows = list(D.pivots)
    square = [
        {i: cols[j][k] for i, k in enumerate(rows) if k in cols[j]} for j in D.selected
    ]
    det = determinant_up_to_sign(square)
    data = ranks(base)
    assert abs(det(0)) == abs(F(data["det"]))
    assert det / det(0) == expected / expected(0)
    return dict(
        at_zero=data, normalized_factors=[[str(f), e] for f, e in expected.factor()[1]]
    )


def transverse(co, h):
    """An actual conic on the second skew-torus component through Pi(-2)."""
    import sympy as S
    from verify_intrinsic_orbit_action import pullback
    from verify_fivefold_skew_torus import FIXED, three_planes
    from verify_fivefold_quintic import R

    r = S.Symbol("r")
    g = S.Matrix(
        [
            [S.Rational(1, 2), 0, 0, -S.Rational(1, 18), 0],
            [0, 0, 0, 0, 1],
            [
                -S.Rational(9, 4) - 9 / (2 * r),
                S.Rational(4, 9),
                1,
                1 / (2 * r),
                2 / (3 * r),
            ],
            [9, 0, 0, 1, 0],
            [0, -1, 0, 0, 1 / (2 * r)],
        ]
    )
    forms = S.zeros(5)
    forms[0, 3] = forms[1, 4] = 1
    forms = forms - forms.T
    assert g.det() == 1 and (g.T * forms * g - forms).applyfunc(S.cancel) == S.zeros(5)
    vals = (-486 / r, 189 * r - 243 * r**2 / 2, 27 * r**2 / 2 - 27 * r)
    row = three_planes(*vals)[1]
    moved = pullback(5, g, {i: z for i, z in zip(FIXED, row, strict=True) if z})
    conic = {
        i: R.from_dict({m: F(str(c)) for m, c in S.Poly(z, r, domain=S.QQ).terms()})
        for i, z in moved.items()
    }
    assert max(univariate(v).degree() for v in conic.values()) == 2
    assert not bracket(V.combine(conic, E), V.combine(conic, E))
    assert at(conic, F(0)) == at(co, F(-2))
    checks = ranks(h[:-1] + [P.sparse_column(at(derivative(conic), F(0)))])
    assert checks["rank"] == 16
    return dict(family=encode(conic), rank=checks)


def exceptional(co, kn, J, H, a):
    j = sample(J, a)
    h = sample(H, a)
    result = dict(
        family=ranks(h[:-1]),
        tangent=ranks(h),
        Jacobi=ranks(j[:-1]),
        obstruction=ranks(j),
    )
    assert [d["rank"] for d in result.values()] == [
        15,
        16,
        110 - int(a in (F(-1, 5), F(-1, 2))),
        110 + int(a == F(-13, 2)),
    ]
    D = span(j[:-1])
    T = span(h)
    z = at(kn, a)
    u = at(derivative(co), a)
    if len(D) == 109:
        for rel in D.relations:
            w = V.combine(rel, E)
            if T.add(P.sparse_column(w), 18)[0]:
                break
        assert len(T) == 17
        checks = ranks(j + [bracket(u, w), bracket(z, w), bracket(w, w)])
        assert checks["rank"] == 113
        result.update(
            extra=encode(rel), frame=ranks(h + [P.sparse_column(w)]), quadratics=checks
        )
    elif a == -2:
        result["conic"] = transverse(co, h)
        rem, r = D.solve(bracket(z, z))
        assert not rem
        r = {i: -v / 2 for i, v in r.items()}
        A = V.combine(r, E)
        c1 = bracket(u, A)
        L.accumulate(c1, bracket(z, at(derivative(kn), a)), 1)
        c2 = bracket(z, A)
        assert D.add(c1, 126)[0]
        rem, coefs = D.solve(c2)
        assert not rem and coefs[126] == F(-3389, 312)
        checks = ranks(j[:-1] + [c1, c2])
        assert checks["rank"] == 111
        result.update(lift=encode(r), cubics=checks, slope=str(-coefs[126]))
    return result


def compute():
    co, kn, J, H = matrices()
    x = Poly([0, 1])
    factors = (5 * x + 1) * (2 * x + 13) * (2 * x + 1)
    checks = dict(
        family=verify_minor(H[:-1], 15, (x - 1) ** 29),
        tangent=verify_minor(H, 16, (x + 2) * (x - 1) ** 33),
        Jacobi=verify_minor(J[:-1], 110, factors * (x - 1) ** 217),
        obstruction=verify_minor(J, 111, factors * (x + 2) * (x - 1) ** 225),
    )
    points = {
        str(a): exceptional(co, kn, J, H, a)
        for a in (F(-13, 2), F(-2), F(-1, 2), F(-1, 5))
    }
    return dict(minors=checks, points=points)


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
    print("PASS: quintic curve ranks, exceptional quadratics and cubic obstruction.")
