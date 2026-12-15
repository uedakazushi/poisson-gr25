#!/usr/bin/env python3
"""All global Poisson components through B(-32/3) via weighted limits."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json

import sympy as S
from sympy.matrices.normalforms import invariant_factors
import verify_fivefold_b_weight as BW
import verify_fivefold_torus_exhaustion as TE
from verify_fivefold_b_special import (
    CERTIFICATE as SOURCE, E, F, W, bracket, col, normal_basis, orbit, serialize, span,
)
from verify_fivefold_b_special_plane import combine, wt
from verify_fivefold_omega8_tori import OMEGA
from verify_fivefold_skew_torus import FIXED, three_planes
from verify_intrinsic_orbit_action import lie_action, pullback

CERTIFICATE = SOURCE.with_name("fivefold_b_special_branches.json")
T0 = [19, 45, 52, 62, 77, 82, 93, 95]
U = [3, -3, -6, -3, -6, 0, 3, 0]
V = [5, 5, 20, -5, -20, 30, -5, -10]
a = S.Symbol("a")
half = S.Rational(1, 2)


def rational(x):
    return S.Rational(str(x))


def tensor(row):
    return combine({i: F(str(v)) for i, v in row.items() if v})


def move(g, row):
    assert (g.T*OMEGA*g-OMEGA).applyfunc(S.cancel) == S.zeros(5)
    assert S.cancel(g.det()-1) == 0
    y = pullback(5, g, row)
    return {i: S.factor(v) for i, v in y.items() if S.cancel(v)}


def frame(r, b, c):
    return S.Matrix([[1, 0, 0, 0, 1], [0, -half/r, 0, -half/r, 0],
                     [0, c, 1, b, 0], [0, -half, 0, half, 0], [r, 0, 0, 0, -r]])


def smith(xs, ys):
    keys = sorted(set().union(*xs, *ys))
    matrix = S.Matrix([[rational(x.get(i, 0))+a*rational(y.get(i, 0))
                        for x, y in zip(xs, ys)] for i in keys])
    factors = invariant_factors(matrix, domain=S.QQ[a])
    return [S.factor(S.Poly(v, a).monic().as_expr()) for v in factors if v]


def pencil():
    left, right = [tensor(dict(zip(T0, values))) for values in (U, V)]
    assert all(not bracket(x, E[i]) for x in (left, right) for i in T0)
    rg = smith(orbit(left), orbit(right))
    assert len(rg) == 12
    assert S.expand(S.prod(rg)-a**2*(a**2-S.Rational(9, 25))) == 0
    records = {}
    total, defect = 0, {}
    for w in sorted(set(W)):
        inds = [i for i, v in enumerate(W) if v == w]
        factors = smith([bracket(left, E[i]) for i in inds],
                        [bracket(right, E[i]) for i in inds])
        total += len(factors)
        for f in factors:
            roots = S.roots(f, a)
            assert sum(roots.values()) == S.degree(f, a)
            for v in roots:
                defect[v] = defect.get(v, 0)+1
        records[str(w)] = list(map(str, factors))
    assert total == 106
    assert defect == {S.Integer(0): 12, S.Rational(1, 5): 3, -S.Rational(1, 5): 3,
                      S.Rational(3, 5): 7, -S.Rational(3, 5): 7}
    return dict(orbit=list(map(str, rg)), jacobi=records)


def fixed_slice(point, fixed, expected):
    z = tensor(point)
    assert set(point) <= set(fixed)
    assert not bracket(z, z)
    orb = orbit(z)
    jo = [bracket(z, v) for v in E]
    d = len(span(orb+[col(E[i]) for i in fixed]))-len(fixed)
    r = len(span(jo))
    f = len(span([jo[i] for i in fixed]))
    assert len(span(orb)) == 12 and r == expected and d+len(fixed)-f == 126-r
    return dict(point=serialize(point), fixed=fixed, smooth=d, full=r, restricted=f,
                quadratic=quadratic_bound(point) if expected == 106 else None)


def quadratic_bound(point):
    z = tensor(point)
    G = span(orbit(z))
    J = span([bracket(z, v) for v in E])
    N = []
    for i, rel in enumerate(J.relations):
        v = combine(rel)
        if G.add(col(v), 20+i)[0]:
            N.append(v)
    assert len(N) == 8
    X = S.symbols("x0:8")
    pairs = list(combinations_with_replacement(range(8), 2))
    remainders = [J.solve(bracket(N[i], N[j]))[0] for i, j in pairs]
    A = S.Matrix([[rational(v.get(k, 0)) for v in remainders]
                  for k in sorted(set().union(*remainders))])
    B, piv = A.rref()
    forms = [sum(B[j, h]*X[l]*X[r]*(1 if l == r else 2)
                 for h, (l, r) in enumerate(pairs)) for j in range(len(piv))]
    assert len(forms) == 7
    gb = S.groebner(forms, *X, order="grevlex", domain=S.QQ)
    heads = [p.LM(order=gb.order).as_expr() for p in gb.polys]
    # Numerator of the Hilbert series by inclusion and exclusion.
    coeffs = {S.Integer(1): 1}
    for h in heads:
        for m, k in list(coeffs.items()):
            v = S.lcm(h, m)
            coeffs[v] = coeffs.get(v, 0)-k
    num = sum(k*a**S.total_degree(m, *X) for m, k in coeffs.items())
    assert S.expand(num-(1+4*a+3*a**2)*(1-a)**4) == 0
    return dict(forms=list(map(str, forms)), leading=list(map(str, heads)))


def monodromy():
    h = S.eye(5)
    h[1, 1], h[4, 4], h[1, 4], h[4, 1] = 0, 0, 1, -1
    g = frame(1, 21*half/5, -21*half/5)*h
    w = S.eye(5)[:, [1, 0, 2, 4, 3]]
    assert g.inv()*S.diag(-1, 1, -1, -1, 1)*g == w*S.diag(1, 1, -1, 1, 1)
    gen = frame(a, -21/(2*a*(3-5*a)), -21/(2*a*(3+5*a)))
    trans = (gen.inv()*gen.subs(a, -a)).applyfunc(S.cancel)
    lines = TE.zero()
    K = lines[0].jacobian([TE.m, TE.n, TE.p])
    out = []
    for j, r in enumerate(lines):
        v = move(trans, dict(zip(T0, r.diff(TE.q))))
        b = K.row_join(S.Matrix([v.get(i, 0) for i in T0]))
        ids = [k for k, x in enumerate(lines) if b.row_join(x.diff(TE.q)).rank() == 4]
        assert len(ids) == 1
        out.append(ids[0])
    assert out == [7, 2, 1, 3, 5, 4, 6, 0]
    return out



def positive(base, N):
    def pos(s, c):
        v = base.copy()
        for i, y in [(1, s), (3, c)]:
            for j, x in N[i].items():
                v[j] = v.get(j, 0)+y*x
        return {j: v for j, v in v.items() if v}

    assert all(not bracket(tensor(x), tensor(y))
               for x, y in combinations_with_replacement([base, N[1], N[3]], 2))
    g = frame(a, -21/(2*a*(3-5*a)), -21/(2*a*(3+5*a)))
    y = move(g, pos(1, 5*a**2/3))
    assert set(y) == set(T0)
    assert all(S.cancel(3*y[j]-x-a*z) == 0 for j, x, z in zip(T0, U, V))
    t = S.eye(5)
    t[1, 1], t[4, 4], t[1, 4], t[4, 1] = 0, 0, 1, -1
    y = move(frame(1, 21*half/5, -21*half/5)*t, pos(0, S.Rational(5, 3)))
    assert [y[i] for i in T0] == [-S.Rational(5, 3)*x for x in [1,-1,2,-1,-6,4,1,-4]]
    assert set(y) == set(T0)
    res = {"112": fixed_slice(y, TE.ids("112"), 105)}
    skew = {i: x-z/5 for i, x, z in zip(T0, map(S.Integer, U), map(S.Integer, V))}
    assert all(S.Matrix(row).jacobian([u, v, w]).row_join(
        S.Matrix([skew.get(i, 0) for i in FIXED])).rank() == 3
        for u, v, w in [S.symbols("u v w")] for row in three_planes(u, v, w))
    res["211"] = fixed_slice(skew, FIXED, 103)
    h = S.eye(5)
    h[2, 1], h[2, 3] = 7, -S.Rational(35, 3)
    y = move(h, pos(1, 0))
    assert y[104] == -S.Rational(5, 3)
    ids = TE.ids("110")
    res["110"] = fixed_slice(y, ids, 106)
    up, down = TE.roots("110")
    act = TE.exp(up, TE.U)*TE.exp(down, TE.V)
    assert {j: x for j, x in zip(ids, act[ids.index(104), :]) if x} == {
        56: TE.V**2, 62: TE.V, 93: TE.V, 104: 1}
    h = frame(S.Rational(3, 5), 0, -S.Rational(35, 12))*S.eye(5)[:, [1, 0, 2, 4, 3]]
    y = move(h, pos(1, S.Rational(3, 5)))
    assert y[34] == -S.Rational(35, 6)
    ids = [i for i, (x, b, c) in enumerate(W) if not x and b == c]
    res["101"] = fixed_slice(y, ids, 106)
    return res


def nonpositive(q, base):
    ids = [i for i, (x, b, c) in enumerate(W) if x == b+c]
    minus = [[i for i in ids if wt(i) == k and i != 101] for k in [-1, -2]]
    assert minus == [[51, 53, 83, 94, 125], [48, 105, 123]]
    assert [i for i in ids if wt(i) == 0] == BW.J
    at_q = dict(zip(BW.X, [base[i] for i in BW.J]))
    through = [j for j, prime in enumerate(BW.PRIMES, 1)
               if all(S.sympify(v).subs(at_q) == 0 for v in prime)]
    assert through == [7, 9, 11, 12, 14]
    m = S.zeros(5)
    m[2, 3] = 1
    A = lie_action(5, m)
    assert (A*A)[:, BW.J] == S.zeros(126, len(BW.J))
    samples = {}
    for j in through:
        y = BW.parameterization(BW.PRIMES[j-1])
        z = BW.tensor(y)
        v = A[:, BW.J]*S.Matrix([x.subs(BW.AT) for x in y])
        image = {i: x for i, x in enumerate(v) if x}
        assert image and set(image) <= set(minus[1])
        ranks = [len(span([bracket(z, E[i]) for i in sub])) for sub in minus]
        assert ranks == [5, 2]
        samples[str(j)] = dict(point=list(map(str, [x.subs(BW.AT) for x in y])),
                               negative=ranks, derivative=serialize(image))
    J = span([bracket(q, E[i]) for i in minus[0]])
    assert len(J) == 3
    normals = [combine({minus[0][i]: v for i, v in row.items()}) for row in J.relations]
    assert all(not bracket(q, E[i]) for i in minus[1])
    pairs = [bracket(x, y) for x, y in combinations_with_replacement(normals, 2)]
    assert len(span(pairs)) == 3
    return samples


def compute():
    q, N, _ = normal_basis()
    coords = span([col(x) for x in E])

    def row(x):
        return {i: rational(v) for i, v in coords.solve(col(x))[1].items()}

    base = row(q)
    return dict(permutation=monodromy(), positive=positive(base, list(map(row, N))), smith=pencil(),
                nonpositive=nonpositive(q, base))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2, sort_keys=True)+"\n")
    assert data == json.loads(CERTIFICATE.read_text())
    print("B(-32/3): fifteen incident components and fixed slices verified")
