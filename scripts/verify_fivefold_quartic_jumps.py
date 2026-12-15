#!/usr/bin/env python3
"""Normal slices and orbit identifications at the ten jumps of the quartic family."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations_with_replacement
import json
import sympy as S

from verify_fivefold_nonvertical_e5 import (
    A, E, F, V, at, bracket, col, evaluate, orbit, t, CERTIFICATE,
)
from verify_fivefold_jump_sextics import FRAME
from verify_fivefold_binary_quartic import quartic
from verify_fivefold_quintic_local import span, L, Poly, determinant_up_to_sign
from verify_fivefold_projective_lines import W
from verify_fivefold_plane_comparison import source, plane, clean
from verify_fivefold_b_geometry import chart, base, a, b, c, d, e
from verify_fivefold_jump_smooth import e as unit
from verify_fivefold_nonvertical_p1 import t as P2, w as parameter

DEST = CERTIFICATE.with_name("fivefold_quartic_jumps.json")
K = unit(2, 3)
D = unit(0, 4)+unit(1, 3)-unit(0, 3)


def add(*rows):
    result = {}
    for q in rows:
        L.accumulate(result, q, F(1))
    return result


def mul(x, row):
    return {k: x*v for k, v in row.items() if x*v}


def encode(row):
    return {str(k): str(v) for k, v in sorted(row.items()) if v}


def vec(q):
    return S.SparseMatrix(126, 1, {(i, 0): v for i, v in clean(q).items()})


def jac(p):
    return [bracket(p, z) for z in E]


def sample(q, dims, tangents=()):
    p = at(q)
    assert not bracket(p, p)
    g = orbit(p)
    f = g + [col(p)]
    full = f + [col(at(v)) for v in tangents]
    ranks = [len(span(u)) for u in [g, f, full, evaluate(g), jac(p)]]
    assert ranks == dims, (ranks, dims)
    return dict(point=encode(q), dimensions=ranks)


def canonical(q):
    vals = [a+b+c/4, b+c/2, c, d+e/2, e]
    inverse = [a-b+c/4, b-c/2, c, d-e/2, e]
    m = S.Matrix(vals).jacobian(base)
    return (m*chart(clean(q))*m.T).xreplace(dict(zip(base, inverse))).applyfunc(S.factor)


def push(p, vals, target, factor):
    m = S.Matrix(vals).jacobian(base)
    diff = m*p*m.T - factor*target.xreplace(dict(zip(base, vals)))
    assert diff.applyfunc(S.expand) == S.zeros(5)


def lift(j, value):
    rem, q = j.solve(value)
    assert not rem
    return mul(-1, q)


def fifth(r, j, directions, data):
    t0, x, y, z, w = directions
    act = A.lie_action(5, K)
    assert act*vec(r) == act*vec(w) == S.zeros(126, 1)
    assert act*vec(t0) == vec(w)
    q = add(r, mul(F(-1056, 61), x), mul(F(-149, 122), y), mul(F(7, 128), w))
    data["xyw"] = sample(q, [13, 14, 15, 10, 111], [x, y, w])
    beta = S.Rational(528, 61)
    p2 = chart({i: S.sympify(f).subs(parameter, beta) for i, f in P2.items()})
    v = -(beta-3)/3
    push(p2, [a+S.Rational(488939, 10775040), b, c+S.Rational(9, 7360),
              d+v*b, e+v*c+S.Rational(461, 3904)], canonical(q), -4)

    # A polynomial surface transverse to both previously found branches.
    tab = {(1, 0): y, (0, 1): z}
    for deg in range(2, 13):
        pol = defaultdict(dict)
        for (i, u), (k, v) in combinations_with_replacement(tab.items(), 2):
            m = tuple(s+t for s, t in zip(i, k))
            if sum(m) == deg:
                L.accumulate(pol[m], bracket(at(u), at(v)), F(1, 2) if i == k else F(1))
        for m, q0 in pol.items():
            if q0:
                assert deg <= 6
                tab[m] = lift(j, q0)
    for (i, k), u in tab.items():
        assert all((sum(W[l][:2])+2, W[l][2]) == (i+k, k-i) for l in u)
    q = add(r, *(mul(2**i*3**k, u) for (i, k), u in tab.items()))
    data["yz"] = {str(m): encode(u) for m, u in tab.items()}
    M = S.Matrix([["7/96", "7/768", 0, "-1/14", "4/7"],
                  [0, 0, 0, "1/7", "-8/7"], [0, 0, 1, "8/7", 0],
                  [0, 0, 0, "768/49", "-768/49"],
                  [1, 1, 0, "-48/49", "3072/49"]])
    omega = unit(0, 3)+unit(1, 4)-unit(3, 0)-unit(4, 1)
    assert M.T*omega*M == omega
    q8 = A.pullback(5, M, clean(q))
    assert q8 == {19: 84, 45: 24, 52: 60, 62: 12, 77: 12, 82: 36,
                  90: -S.Rational(1769472, 343), 93: -24, 95: -12}
    data["skew8"] = sample(q, [13, 14, 14, 10, 111])
    data["frame"] = [list(map(str, row)) for row in M.tolist()]


def seventh(r, j, directions, data, old):
    _, x, y, z, w = directions
    X, Y, Z, U = map(at, [x, y, z, w])
    assert bracket(U, U) == mul(2, bracket(Z, U))
    c0 = lift(j, bracket(Y, Z))
    c1 = lift(j, bracket(Y, U))
    data["lifts"] = [encode(v) for v in [c0, c1]]
    C, B = at(c0), at(c1)

    def obs(u, v):
        return j.solve(bracket(u, v))[0]

    o = obs(X, Z)
    assert o and obs(X, U) == mul(F(12, 5), o)
    assert obs(Y, C) == mul(F(32, 245), o)
    assert obs(Y, B) == mul(F(-96, 245), o)
    assert len(span([obs(Z, C), add(obs(Z, B), obs(U, C)), obs(U, B)])) == 3
    # Polynomial kernel on the whole plane, with weighted degrees 2 through 4.
    tab = {(1, 0): add(mul(F(-12, 5), z), w),
           (0, 2): add(mul(F(96, 245), z), mul(F(32, 245), w))}
    for deg in range(3, 7):
        for i in range(deg//2+1):
            k = deg-2*i
            rhs = add(bracket(X, at(tab.get((i-1, k), {}))),
                      bracket(Y, at(tab.get((i, k-1), {}))))
            if rhs:
                assert deg <= 4
                tab[i, k] = lift(j, rhs)
    data["plane_kernel"] = {str(m): encode(u) for m, u in tab.items()}
    q = add(r, mul(2, x), mul(3, y))
    data["xy"] = sample(q, [14, 14, 15, 10, 110], [x, y])
    v = S.symbols("v")
    action = 7*A.lie_action(5, D)-8*v*A.lie_action(5, K)
    assert action*vec(x) == S.zeros(126, 1)
    assert (action*(vec(r)+v*vec(y))).applyfunc(S.expand) == S.zeros(126, 1)
    q = add(r, z)
    data["z"] = sample(q, [14, 14, 14, 10, 112])
    push(canonical(q), [256*c, 64*b, 16*a, 16*e-8, 4*d], chart(old["J9"]), 8)
    return add(q, mul(-1, w))


def double_axis(n, r, j, directions, data, old):
    _, x, y = directions
    X, Y = at(x), at(y)
    c0 = lift(j, bracket(X, Y))
    data["xy"] = encode(c0)
    C = at(c0)
    obs = [j.solve(bracket(X, C))[0]]
    if n == 11:
        c1 = lift(j, bracket(Y, C))
        assert not bracket(Y, at(c1))
        data["xy2"] = encode(c1)
    else:
        obs.append(j.solve(bracket(Y, C))[0])
    q = add(r, x)
    data["x"] = sample(q, [14, 14, 14, 10, 112])
    if n == 11:
        s = S.sqrt(10)
        k = -7*s/80
        push(canonical(q), [s**2*c, s*b, a, k*s*e, k*d], chart(old["B1"]), s/40)
    else:
        s = S.sqrt(-S.Rational(10, 7))
        k = S.Rational(7, 4)
        push(canonical(q), [a, s*b, s**2*c, k*d, k*s*e], chart(old["B3"]), 7*s/40)
    return add(r, y), obs


def frame(n, row):
    def rational(q):
        return {i: F(str(v)) for i, v in q.items() if v}
    r = rational({k: z.subs(t, S.Rational(n, 4)) for k, z in row.items()})
    slope = rational({k: z.diff(t) for k, z in row.items()})
    p = at(r)
    assert not bracket(p, p)
    j = span(jac(p))
    g = orbit(p)
    space = span(g+[col(at(slope))])
    directions = [slope]
    for i, v in enumerate(j.relations):
        if space.add(col(V.combine(v, E)), i+20)[0]:
            directions.append(v)
    assert len(space)+len(j) == 126
    assert len(span(g))+len(directions) == len(space)
    assert len(span(g)) == (12 if n == 5 else 13)
    for q in [r]+directions:
        assert len({(sum(W[k][:2]), W[k][2]) for k in q}) == 1
    return r, j, directions


def minor(row):
    p = jac(at(row, 0))
    u = jac(at(row, 0, True))
    current = None
    out = []
    for shift in range(4):
        cols = [(i*11+shift*31)%126 for i in range(126)]
        key = sorted(set().union(*(z.keys() for z in p)))
        key = key[43*shift:]+key[:43*shift]
        rho = {k:l for l,k in enumerate(key)}
        h = span([{rho[k]:v for k,v in p[i].items()} for i in cols])
        rows = [key[k] for k in h.pivots]
        assert len(h) == 112
        selected = [cols[i] for i in h.selected]
        m = [{k: Poly([p[i].get(r,0)*4,u[i].get(r,0)]) for k,r in enumerate(rows)
              if r in p[i] or r in u[i]} for i in selected]
        det = determinant_up_to_sign(m)
        current = current.gcd(det) if current else det
        out.append([selected,[str(r) for r in rows],str(det/det(0))])
    assert current(0)
    assert {int(-f[0]/f[1]) for f, _ in current.factor()[1]} == {-3,-1,1,3,4,5,6,7,9,11,13}
    assert all(f.degree() == 1 and (-f[0]/f[1]).denominator == 1 for f, _ in current.factor()[1])
    assert len(span(jac(at(row, S.Rational(-3,4))))) == 112
    return out


def compute():
    old = {}
    for name, p in source().items():
        y, (a0, b0, _) = plane(p)
        if a0 == b0 == S.Rational(1, 2):
            old[name] = p if y[0] > 0 else A.pullback(5, FRAME, p)
    assert set(old) == {"J5", "J9", "J14", "B1", "B3"}
    row = A.pullback(5, FRAME, quartic(t))
    records = dict(minors=minor(row))
    for n in [-1, 1, 3, 4, 5, 6, 7, 9, 11, 13]:
        r, j, ex = frame(n, row)
        data = dict(base=encode(r), directions=[encode(z) for z in ex], jacobi=len(j))
        records[str(n)] = data
        pairs = {(i, k): bracket(at(ex[i]), at(ex[k]))
                 for i, k in combinations_with_replacement(range(len(ex)), 2)}
        pairs = {ik: v for ik, v in pairs.items() if v}
        independent = [(0, i) for i in range(1, len(ex)-(n == 5))]
        extra = set()
        higher = []
        q = add(r, ex[1])
        if n == 3:
            z = mul(F(1, 2), lift(j, pairs[1, 1]))
            assert not bracket(at(z), at(z)) and not bracket(at(z), at(ex[1]))
            data["x2"] = encode(z)
            q = add(q, z)
            extra.add((1, 1))
        elif n == 5:
            independent.append((1, 3))
            extra.update([(2, 3), (3, 4)])
            for ik in extra:
                assert not j.solve(pairs[ik])[0]
            fifth(r, j, ex, data)
        elif n == 7:
            independent += [(1, 3), (3, 4)]
            extra.update([(2, 3), (2, 4), (1, 4), (4, 4)])
            q = seventh(r, j, ex, data, old)
        elif n == 9:
            independent.append((1, 1))
        elif n in (11, 13):
            extra.add((1, 2))
            q, higher = double_axis(n, r, j, ex, data, old)
        assert set(pairs) == set(independent) | extra
        obs = [j.solve(pairs[k])[0] for k in independent] + higher
        assert len(span(obs)) == len(obs)
        data["obstruction_rank"] = len(obs)
        if n not in (5, 9):
            data["open"] = sample(q, [14, 14, 14, 10, 111 if n == 11 else 112])
            assert A.lie_action(5, D)*vec(q) == S.zeros(126, 1)
            coords = plane(clean(q))[0]
            assert coords == (S.S.Half, S.S.Half, S.Rational(
                0 if n == 4 else 1 if n in (3, 11, 13) else -1, 2))
            data["semisimple"] = list(map(str, coords))
            data["chart"] = display(canonical(q))
    for name in ("J5", "J9"):
        p = old[name]
        assert A.lie_action(5, unit(0, 4)+unit(1, 3))*vec(p) == S.zeros(126, 1)
        records[name] = display(chart(p))
    return records


def display(m):
    return [str(S.expand(m[i, k])) for i in range(5) for k in range(i+1, 5)]


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        DEST.write_text(json.dumps(result, indent=2)+"\n")
    else:
        assert result == json.loads(DEST.read_text())
    print("PASS: ten quartic jumps, eight open orbits and one double component.")
