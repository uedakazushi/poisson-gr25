#!/usr/bin/env python3
"""Exhaust the remaining character strata of plane 90."""

from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations_with_replacement as comb
import json
import sympy as S

from verify_fivefold_plane_open import (
    C,
    F,
    L,
    X,
    W,
    I,
    base,
    raw,
    span,
    bracket2,
    lift,
    reduction,
    data,
    matrix,
    evrank,
)
from verify_fivefold_plane_pivots import fpoint

DEST = C.DEST.with_name("fivefold_plane_closed.json")
# Coordinates in lexicographic order of their names. A star is a free parameter.
CUTS = {
    "f2_10.1": "0 1 0 1",
    "f2_10.2": "0 1 0 1",
    "f2_11.1": "0 0 1 1",
    "f2_4.0": "1 1 0",
    "f2_7.0": "0 1 1 0",
    "f3_0.0": "0 0 1 1 * *",
    "f3_0.1": "0 0 1 1 * *",
    "f3_14_0.1": "1 0 0 * 0 1",
    "f3_2.0": "0 0 1 * 1",
    "f3_6.0": "0 0 1 * 1",
    "f3_8.0": "0 0 1 * 1",
    "f3_8.1": "0 0 1 * 1",
    "h2_0.0": "* 0 1 1",
    "h2_11.0": "0 * 1 1 0",
    "h2_11.1": "0 1 1 0 *",
    "h2_3.0": "* 0 1 0 1",
    "h2_5.1": "0 0 1 1",
    "h3_1.0": "7 18 29 * 51",
    "h3_3.0": "0 0 1 1 *",
    "h3_4.1": "0 0 1 * 1",
    "h3_4.2": "0 0 1 * 1",
    "h3_5.0": "* 0 0 1 1",
    "h3_7_0.1": "7 18 29 * 51 62",
    "s3_3.0": "1 1 0 * * 0 0",
}
# Unlisted cases use E_103.
DIRECTIONS = {
    "h2_0.0": {66: 1},
    "h2_3.0": {66: 1},
    "h2_5.1": {67: 3, 59: 2, 35: 3},
    "h2_11.0": {59: 1},
    "h2_11.1": {59: 1},
    "h3_3.0": {83: 1},
    "h3_4.2": {83: 1, 67: -1, 81: -2, 65: 2},
    "h3_5.0": {122: 1, 88: 1, 108: -1},
    "h3_7_0.1": {64: 51, 35: -1},
    "f2_10.2": {71: 1, 40: -1, 12: 3, 48: -4},
    "f2_4.0": {71: 1, 12: -1, 40: 3, 41: 4},
    "f2_7.0": {91: 5, 42: 1, 47: -2, 14: -1, 27: 1},
}


def jacobian(q):
    return span([bracket2(q, {i: F(1)}) for i in range(126)])


def complement(q, J):
    V = span(raw(q))
    bs = []
    for v in J.relations:
        if V.add(v, 100 + len(bs))[0]:
            bs.append(v)
    return bs


def arc(k, q):
    shifts = [2 - a - b + c for a, b, c in W]
    if k == "f2_11.1":
        J = jacobian(q)
        bs = complement(q, J)
        assert len(bs) == 6
        r = {}
        for v, c in zip(bs, [0, 0, -49, 238, 296, 224]):
            L.accumulate(r, v, F(c))
    else:
        r = {i: F(v) for i, v in DIRECTIONS.get(k, {103: 1}).items()}
    if not bracket2(r, r):
        return {1: r}
    if k != "f2_11.1":
        J = jacobian(q)
    assert {shifts[i] for i in r} == {2}
    return lift(J, r, 2, shifts)


def check_curve(h, R, terms):
    # First check all nonconstant coefficients of [h,R_i].
    # Then test every coefficient in t at R=0, including the highest power.
    poly = {}
    for i, f in h.items():
        for m, c in (S.Poly(f, *R).terms() if R else [((), f)]):
            poly.setdefault(m, {})[i] = F(str(c))
    jacobi = {}
    for m, v in poly.items():
        for n, u in poly.items():
            p = tuple(i + j for i, j in zip(m, n))
            L.accumulate(jacobi.setdefault(p, {}), bracket2(u, v), F(1))
    assert not any(jacobi.values())
    assert all(
        not bracket2(v, b) for m, v in poly.items() if any(m) for b in terms.values()
    )
    D = {0: poly.get((0,) * len(R), {}), **terms}
    for n in range(1, 2 * max(D) + 1):
        residual = {}
        for j, v in D.items():
            if n - j in D:
                L.accumulate(residual, bracket2(v, D[n - j]), F(1))
        assert not residual
    return {
        str(n): {str(i): str(c) for i, c in term.items()} for n, term in terms.items()
    }


def normal_slice(q):
    J = jacobian(q)
    bs = complement(q, J)
    assert len(J) == 106 and len(bs) == 6
    # For each monomial, U is the implicit correction and E the remainder.
    ranks = []

    U = {(i,): b for i, b in enumerate(bs)}
    E = {}
    keys = []
    for n in range(2, 4):
        rhs = {}
        for t, u in U.items():
            for s, v in U.items():
                if len(t) + len(s) != n or s < t:
                    continue
                a = tuple(sorted(t + s))
                L.accumulate(
                    rhs.setdefault(a, {}), bracket2(u, v), F(-1, 2) if s == t else F(-1)
                )
        for a in comb(range(len(bs)), n):
            r, v = J.solve(rhs.get(a, {}))
            E[a] = r
            if v:
                U[a] = v
            keys.append(a)
        M = []
        for a in keys:
            col = {((), i): c for i, c in E[a].items()}
            for b in keys:
                if len(b) >= len(a):
                    continue
                u = list(a)
                for j in b:
                    if j not in u:
                        break
                    u.remove(j)
                else:
                    col.update({(tuple(u), i): c for i, c in E[b].items()})
            M.append(col)
        V = span(M)
        ranks.append(len(V))

    # Dual of the cubic piece by projection of the relation space.
    units = [
        {key: c for i, c in u.items() if len(key := keys[i]) == 3} for u in V.relations
    ]
    R = span(units)
    assert ranks == [14, 68] and len(R) == 2
    # A quartic dual tensor must contract into this space in each coordinate.
    C = []
    for a in comb(range(6), 4):
        C.append({(j, a[:i] + a[i + 1 :]): F(1) for i, j in enumerate(a)})
    for j in range(6):
        for i in R.selected:
            C.append({(j, k): c for k, c in units[i].items()})
    assert len(C) == len(span(C)) == 138
    # Dual of m^2/m^4 on the sorted quadratic and cubic monomials.
    assert len(V.relations) == len(span(V.relations)) == 9
    dual = [
        {"".join(str(i + 1) for i in keys[j]): str(c) for j, c in u.items()}
        for u in V.relations
    ]
    return dict(
        jacobi_rank=len(J),
        jet_ranks=ranks,
        prolongation_rank=len(C),
        jet_dual=dual,
        hilbert=[1, 6, 21 - ranks[0], 56 - ranks[1] + ranks[0]],
    )


def image(q):
    M = matrix().xreplace({X[i]: S.Rational(str(q.get(i, 0))) for i in I})
    a, b, c, d, e = base
    assert [M[i, j] for i in range(5) for j in range(i + 1, 5)] == [
        6 * b,
        10 * c,
        2 * d,
        2 * b + 8 * e,
        0,
        -b - e,
        0,
        0,
        0,
        -b + c - e,
    ]
    s = -3 * b / (5 * c)
    u = -(2 * b + 8 * e) / (10 * c)
    U = S.Matrix(
        [
            [1, 2 * s, s**2, 0, 0],
            [0, 1, s, 0, 0],
            [0, 0, 1, 0, 0],
            [0, 0, 0, 1, s],
            [0, 0, 0, 0, 1],
        ]
    )
    V = S.eye(5)
    V[3, 1] = V[4, 2] = u
    N = V * U * M * U.T * V.T
    assert [S.cancel(N[i, j]) for i in range(5) for j in range(i + 1, 5)] == [
        0,
        10 * c,
        S.cancel(2 * d + 6 * s * e),
        0,
        0,
        -b - e,
        0,
        0,
        0,
        -b + c - e,
    ]
    # Upper triangular centralizer preserving the character line.
    B, T, H, l, r = S.symbols("B T H l r")
    m, x, y = S.symbols("m x y")
    z = S.Matrix(
        [
            l * l * (a + 2 * x * b + x * x * c),
            l * m * (b + x * c),
            m * m * c,
            l * r * (d + x * e + y * (b + x * c)),
            m * r * (e + y * c),
        ]
    )
    A = z.jacobian(base)
    N = A * M * A.T - l * l * M.xreplace(dict(zip(base, z)))
    assert not S.expand(N[0, 2])
    assert not S.expand(N[0, 1] - 4 * l**3 * m * x * c)
    assert not S.expand(N[1, 3].subs(x, 0) - l * l * m * ((l - r) * b + r * y * c))
    assert not S.expand(N[3, 4].subs({x: 0, y: 0, r: l}) - l * l * m * (l - m) * c)
    # With a chosen common root the remaining action is diagonal.
    m = 10 * r * (r * H - l * T) / (l * B)
    assert S.cancel(l * m * r**2 * H - l * l * m * r * T - l * l * m * m * B / 10) == 0
    assert evrank(M) == 8
    return 8


def analyze(k, h, bound, vals):
    coords = sorted(vals, key=str)
    cuts = CUTS[k].split()
    assert len(coords) == len(cuts)
    fixed = {x: S.Integer(y) for x, y in zip(coords, cuts) if y != "*"}
    R = [x for x in coords if x not in fixed]
    h0 = {i: u for i, f in h.items() if (u := S.cancel(f.xreplace(fixed)))}
    sample = {x: S.Integer(7 + 11 * i) for i, x in enumerate(R)}
    q = fpoint(h0, sample)
    T = raw(q)
    assert len(span(T)) == 14 and not bracket2(q, q)
    T += [fpoint({i: f.diff(x) for i, f in h0.items()}, sample) for x in R]
    assert len(span(T)) == bound == 14 + len(R)
    record = dict(
        dimension=bound,
        cut=dict(zip(map(str, coords), cuts)),
        section={str(i): str(f) for i, f in h0.items()},
    )
    if k == "f2_10.1":
        return dict(record, status="component", evaluation=image(q), **normal_slice(q))
    terms = arc(k, q)
    assert terms and len(span(T + [terms[1]])) == bound + 1
    return dict(record, status="excluded", curve=check_curve(h0, R, terms))


def compute():
    report = {k: analyze(k, *data(b, j, g)) for k, b, j, g in reduction() if j >= 2}
    assert len(report) == 24 and set(report) == set(CUTS)
    return report


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--certificate", type=Path, default=DEST)
    args = parser.parse_args()
    assert __debug__
    text = json.dumps(compute(), sort_keys=True, indent=2) + chr(10)
    if args.write:
        args.certificate.write_text(text)
    assert args.certificate.read_text() == text
    print("Verified 24 plane-90 families over characters 2,3.")
