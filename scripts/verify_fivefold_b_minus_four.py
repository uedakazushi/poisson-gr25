#!/usr/bin/env python3
"""Full Poisson completion at B(-4), and identification of its four branches."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations_with_replacement
import json

import sympy as S

from verify_fivefold_b_local import (
    B, R, CERTIFICATE as SOURCE, E, F, V, at, bracket, col, orbit, span, t,
)
from verify_fivefold_omega8_tori import exact_pullback, W
from verify_fivefold_omega8_model import L
import verify_fivefold_nonvertical_p6 as M
import verify_fivefold_projective_lines as lines
import verify_fivefold_qstar_open_rays as rays

CERTIFICATE = SOURCE.with_name("fivefold_b_minus_four.json")
u, s, b, c, d, e = Z = S.symbols("u s b c d e")
J = [
    u*b-3*e*s+c*e*(b/7-5*d/42), u*d+2*e*s+2*c*e*d/21, u*c, s*c, s**2,
    s*b-2*c*d**2/7, s*d+c*d*(5*d-2*b)/42, c*d*(2*b+7*d), c**2*d,
]
GB = S.groebner(J+[u*s, u**2], u, s, c, b, d, e, domain=S.QQ)
A = S.Integer(-4)


def weight(i):
    x, y, z = W[i]
    p, q = x+z+1, y+2*z+1
    assert (3*p-q) % 2 == 0
    return (p, (3*p-q)//2)


def frac(row):
    return {i: F(str(q)) for i, v in row.items()
            if (q := S.sympify(v).subs(t, A))}


def encode(row):
    return {str(i): str(v) for i, v in sorted(row.items()) if v}


def tensor(row):
    return V.combine(row, E)


def frame():
    q = at(B, A)
    D = span([bracket(q, x) for x in E])
    O = span(orbit(q)+[col(q)])
    assert len(O) == 12 and len(D) == 108
    N = [frac({i: S.diff(v, t) for i, v in B.items()}), frac(R)]
    for i, y in enumerate(N):
        assert O.add(col(tensor(y)), 16+i)[0]
    for r in D.relations:
        if O.add(col(tensor(r)), 16+len(N))[0]:
            N.append(r)
    assert len(N) == 6 and len(O) == 18
    assert [set(map(weight, y)) for y in N] == [
        {(0, 0)}, {(1, 1)}, {(0, 1)}, {(1, 0)}, {(0, 1)}, {(-1, 0)}]
    assert all(not bracket(q, tensor(y)) for y in N)
    return q, D, N


def monomial(m):
    return S.sympify(S.prod(Z[i] for i in m))


@lru_cache(None)
def normal(m):
    poly = S.Poly(GB.reduce(monomial(m))[1], Z)
    return {tuple(i for i in range(6) for _ in range(p[i])): F(str(v))
            for p, v in poly.terms() if v}


def lift(D, N, reduced):
    # Solve in the selected 108 columns in increasing total degree.
    rows = {(i,): r.copy() for i, r in enumerate(N)}
    p = {m: tensor(x) for m, x in rows.items()}
    if reduced:
        rows[(3, 5)] = {i: -v/7 for i, v in N[0].items()}
        rows[(2, 3)] = {i: -v/21 for i, v in N[1].items()}
    residual, cols = {}, {}
    for k in range(2, 9 if reduced else 4):
        for a, h in combinations_with_replacement(p, 2):
            if len(a)+len(h) != k:
                continue
            m = tuple(sorted(a+h))
            parts = normal(m) if reduced else {m: F(1)}
            if parts:
                rhs = bracket(p[a], p[h])
                for w, v in parts.items():
                    assert len(w) >= k
                    L.accumulate(cols.setdefault(w, {}), rhs, -v/2 if a == h else -v)
        for m, cl in list(cols.items()):
            if len(m) != k:
                continue
            rem, g = D.solve(cl)
            assert set(g) <= set(D.selected)
            if reduced:
                assert not rem, (m, len(rem))
            for key, v in rem.items():
                residual.setdefault(key, {})[m] = v
            if g:
                L.accumulate(rows.setdefault(m, {}), g, F(1))
        for m, g in rows.items():
            if len(m) == k:
                p[m] = tensor(g)
    return rows, residual


def cubics(rows):
    mons = sorted({k for row in rows.values() for k in row}, key=lambda m: (len(m), m))
    mat = S.Matrix([[S.Rational(str(row.get(m, 0))) for m in mons]
                    for row in rows.values()])
    H, piv = mat.rref()
    P = [S.expand(sum(H[i, j]*monomial(m) for j, m in enumerate(mons)))
         for i in range(len(piv))]
    extra = [sum(v*S.prod(z**p for z, p in zip(Z, m))
                 for m, v in S.Poly(z0*g, Z).terms() if sum(m) == 3)
             for g in J[:7] for z0 in Z]

    def rank(polys):
        cols = [dict(S.Poly(f, Z).terms()) for f in polys]
        return S.Matrix([[x.get(k, 0) for x in cols]
                         for k in set().union(*cols)]).rank()

    h = rank(extra)
    assert rank(extra+J[-2:]) == h+2
    assert rank(extra+P) == rank(extra+P+J[-2:]) == h+9
    return dict(products=h, residual=[str(g) for g in P])


def verify_lift(rows, N):
    # Direct check of the entire polynomial, including degrees 9 through 16.
    allrows = {(): frac(B), **rows}
    tensors = {m: tensor(r) for m, r in allrows.items()}
    check = {}
    for i, j in combinations_with_replacement(tensors, 2):
        parts = normal(tuple(sorted(i+j)))
        if parts:
            rhs = bracket(tensors[i], tensors[j])
            for m, v in parts.items():
                L.accumulate(check.setdefault(m, {}), rhs, v if i == j else 2*v)
    assert all(not p for p in check.values())

    # The extra root vector fixes the central point and acts on B' by N_e.
    from verify_fivefold_nonvertical_e5 import A as action
    g = S.zeros(5)
    g[2, 4] = 1
    X = action.lie_action(5, g)

    def vec(r):
        return S.Matrix([S.Rational(str(r.get(j, 0))) for j in range(126)])

    assert X*vec(allrows[()]) == S.zeros(126, 1)
    assert X*vec(N[0]) == vec(N[5])

    def sample(indices):
        out = {}
        for m, p in allrows.items():
            if set(m) <= indices:
                L.accumulate(out, p, F(1))
        return out

    return sample({2, 4, 5}), sample({2, 3}), sample({3, 5})


def identify(p, y, z):
    # P6 chart, including the scalar 1/5.
    a0, b0, c0, d0, e0 = M.base
    a = S.Rational(35, 16)
    coords = S.Matrix([c0, b0, a0, a*(e0-b0/15), a*(d0-a0/15)])
    mat = coords.jacobian(M.base)
    target = M.entries(S.Rational(49, 16), -S.Rational(35, 48), S.Rational(7, 96))
    assert (mat*M.chart(p)*mat.T/5-target.xreplace(
        dict(zip(M.base, coords)))).applyfunc(S.expand) == S.zeros(5)
    # The chart point lies in the smooth locus.
    assert len(span([bracket(tensor(p), x) for x in E])) == 111

    # Conjugate to the open orbit r_3.
    r = S.Rational
    g = S.Matrix([[105, -105, 0, -r(2205, 16), -r(735, 16)],
                  [-r(4, 21), 0, 0, 0, -r(1, 4)],
                  [14, 0, 1, 0, -r(147, 8)],
                  [r(4, 2205), 0, 0, 0, -r(1, 140)],
                  [1, 1, 0, -r(63, 16), -r(35, 16)]])
    g[2, 3] -= r(441, 4)
    m = exact_pullback(g, y)
    t1, t2, t3 = S.Integer(1), r(8, 189), -r(441, 2)
    scaled = {i: r(4, 3)*v*t1**W[i][0]*t2**W[i][1]*t3**W[i][2]
              for i, v in m.items() if v}
    assert scaled == rays.curve(1)

    # Shear followed by Weyl reflection.
    h = S.eye(5)
    h[0, 0] = h[3, 3] = 0
    h[0, 3], h[3, 0], h[2, 4] = 1, -1, 7
    image = exact_pullback(h, z)
    assert set(image) <= set(lines.lines()[8][1])
    for poly in lines.IDEALS["8"][0].split(","):
        f = S.sympify(poly)
        assert f.subs({lines.x[i]: image.get(i, 0) for i in lines.lines()[8][1]}) == 0
    assert len(span([bracket(tensor(z), x) for x in E])) == 112
    return dict(open_orbit=encode(scaled), mixed=encode(image))


def primary_decomposition():
    aux = S.Dummy("aux")
    order = (u, s, c, b, d, e)
    ideals = [
        [c, 2*b+3*d, s**2, s*d, d**2, u*d+2*s*e],
        [u, s, c], [u, s, d, e], [u, s, d, b],
        [c*e+7*u, s, c**2, d],
        J+[u*s, u**2, c**2, b**3, d**3],
    ]
    result = ideals[0]
    for ideal in ideals[1:]:
        gens = [aux*f for f in result]+[(1-aux)*f for f in ideal]
        gb = S.groebner(gens, aux, *order, domain=S.QQ)
        result = [p for p in gb if not p.has(aux)]
    assert result == list(S.groebner(J, *order, domain=S.QQ))
    for idx, witness in [(4, b**3*c*e), (5, c*d**2)]:
        for j, ideal in enumerate(ideals):
            gb = S.groebner(ideal, *order, domain=S.QQ)
            assert bool(gb.reduce(witness)[1]) == (idx == j)
    last = S.groebner(ideals[-1], *order, domain=S.QQ)
    assert all(poly.monoms()[0][-1] == 0 for poly in last.polys)
    return dict(ideals=[list(map(str, gs)) for gs in ideals],
                last_basis=list(map(str, last)))



def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    _, D, N = frame()
    _, raw = lift(D, N, False)
    report = cubics(raw)
    rows, _ = lift(D, N, True)
    report.update(
        ideal=[str(f) for f in J],
        primary=primary_decomposition(),
        truncated_basis=[str(f) for f in GB],
        coefficients={str(monomial(m)): encode(p) for m, p in sorted(rows.items())},
        samples=identify(*verify_lift(rows, N)),
    )
    if args.write:
        CERTIFICATE.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    assert report == json.loads(CERTIFICATE.read_text())
    print("B(-4): nine relations, four branches verified")


if __name__ == "__main__":
    main()
