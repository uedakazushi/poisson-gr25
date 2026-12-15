#!/usr/bin/env python3
"""Three root-free planes with a relation among their three weight lines."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement, permutations, product
from functools import lru_cache
from pathlib import Path
import hashlib
import json
import sympy as S
import polyvectors as P
from verify_sixfold_q30_dimension import schouten, add_wedge
from verify_sixfold_torus_nonroot import root, tor, br, matrix, orders, label, sign, X, d
from collections import defaultdict

D = {
    6: [(0, 1, -1, 1, -1), (0, 1, 0, -2, 1)],
    12: [(-1, 1, 0, -1, 1), (1, -1, 1, -1, 0)],
    14: [(0, 0, 1, -2, 1), (1, 1, -1, 0, -1)],
}


def neg(x):
    return tuple(-i for i in x)


def plus(x, y):
    return tuple(i + j for i, j in zip(x, y))


def defs(w):
    i, k = [i for i, x in enumerate(w) for _ in range(x)]
    j, l = [i for i, x in enumerate(w) for _ in range(-x)]
    return [(i, j, k, l)] + ([(i, l, k, j)] if i != k and j != l else [])


zero = (0,) * 5


@lru_cache(None)
def prepare(n):
    x, y = D[n]
    ws = [x, y, neg(plus(x, y))]
    assert all(sum(abs(u) for u in w) == 4 for w in ws)
    weights = {k: w for k, w in zip("abcABC", ws + [neg(w) for w in ws])}
    chars = {w: k for k, w in weights.items()}
    labels = {k: [(k + str(i), m) for i, m in enumerate(defs(w))] for k, w in weights.items()}
    vars = [S.symbols(k) for l in labels.values() for k, m in l]
    vectors = [P.wedge(P.vf(i, j), P.vf(k, l)) for L in labels.values() for _, (i, j, k, l) in L]
    bases = root + tor + vectors
    weights2 = [zero] * 12 + [weights[x.name[0]] for x in vars]
    vv = list(S.symbols("r:6")) + list(S.symbols("s:6")) + vars
    col = defaultdict(list)
    mons = defaultdict(list)
    for i, j in combinations_with_replacement(range(len(vv)), 2):
        b0 = br(bases[i], bases[j])
        if not b0:
            continue
        key = plus(weights2[i], weights2[j])
        k = chars.get(key, "0" if key == zero else "".join(sorted([vv[i].name[0], vv[j].name[0]])))
        col[k].append(b0)
        mons[k].append(vv[i] * vv[j] * (1 if i == j else 2))
    eq = {}
    for k, ls in col.items():
        rr, p = matrix(ls).rref()
        eq[k] = [S.expand(z) for z in rr[: len(p), :] * S.Matrix(mons[k])]
    return weights, labels, vv, bases, eq


def components(labels):
    return {k: [S.Symbol(v) for v, _ in labels[k]] for k in labels}


def rules(n):
    w, L, vv, Z, eq = prepare(n)
    Q = components(L)
    groups = {k: [Z[vv.index(x)] for x in Q[k]] for k in Q}
    z = vv[6:12]
    sol = {}
    for k, B in groups.items():
        C = matrix([br(q, t) for q in B for t in tor] + [br(q, t) for q in B for t in root])
        M, p = C.rref()
        M = M[: len(p), :]
        m = len(B)
        u, v = S.symbols("u v")
        J = M[:3, :6]
        assert J.rank() == 3
        H = M[: 3 * m, : 6 * m]
        assert H == S.diag(*([J] * m)) and not any(M[3 * m :, : 6 * m])
        for perm in orders:
            r = S.Matrix(sign(perm))
            b = -M[:, 6 * m :] * S.Matrix.vstack(*[r * y for y in [u, v][:m]])
            if m == 1:
                sols = [(1,)] if not any(b[3:, :]) else []
            else:
                polys = list(b[6:, :]) + list(b[:3, :] * v - b[3:6, :] * u)
                gd = S.gcd_list(polys, u, v)
                assert gd != 0
                gs = S.Poly(gd.subs(u, 1), v)
                rs = S.roots(gs)
                assert sum(rs.values()) == gs.degree() and all(x.is_Rational for x in rs)
                sols = [(1, x) for x in rs] + ([(0, 1)] if not gd.subs(u, 0) else [])
            for ab in sols:
                h = 3 * (ab[0] == 0)
                rhs = b[h : h + 3, :].subs(dict(zip([u, v], ab)))
                sol.setdefault((k, perm), []).append((ab, J, rhs))
    ranks = {}
    for i, j in combinations(Q, 2):
        if i.lower() == j.lower():
            continue
        C = matrix([br(a, b) for a in groups[i] for b in groups[j]])
        ranks[i + j] = C.rank()
        if i.islower() == j.islower():
            if n == 12 and i + j == "AB":
                assert [list(x) for x in C.nullspace()] == [[-1, 1, 1, 0]]
            else:
                assert C.rank() == len(groups[i]) * len(groups[j])
        else:
            if n == 12 and i + j in ("aB", "bA"):
                assert C.rank() == 1
                assert list(C.rref()[0][0, :]) == [0, 1, -1, 1]
            else:
                assert C.rank() == 0

    out = []
    for i, j in combinations(Q, 2):
        if i.lower() == j.lower():
            continue
        mid = next((k for k, v in w.items() if v == plus(w[i], w[j])), None)
        for perm in orders:
            for (ai, Ji, yi), (aj, Jj, yj) in product(
                sol.get((i, perm), []), sol.get((j, perm), [])
            ):
                H = Ji.col_join(Jj)
                assert H.rank() == 5
                p = list(S.linsolve((H, yi.col_join(yj)), *z))
                if not p:
                    continue
                X = dict(zip(Q[i] + Q[j], ai + aj))
                vs = Q[mid] if mid else []
                sub = (
                    dict(zip(vv[:12], sign(perm) + list(p[0])))
                    | {x: 0 for x in vv[12:] if x not in vs}
                    | X
                )
                req = [S.expand(s.xreplace(sub)) for s in sum(eq.values(), [])]
                req = [s for s in req if s]
                assert all(x.free_symbols <= set(vs) for x in req)
                if req and not vs:
                    continue
                t = list(S.linsolve(req, vs)) if req else [tuple(vs)]
                if not t:
                    continue
                assert len(t) == 1 and all(S.sympify(r).is_Rational for r in t[0])
                sub.update(dict(zip(vs, t[0])))
                out.append(([i, j, mid], perm, [sub[x] for x in vv]))
    return out, ranks


def spec(e, sig):
    return (
        ([sig * 2, 0, 1, 0, 1, 2] if e == 1 else [0, -2, -sig, -2, sig, 2])
        + [0, d, 0, -d, 0, 0]
        + [1, 1, e, (sig if e == -1 else 1), -1, -1, e, (-sig if e == -1 else -1)]
    )


def mov(w, g):
    return tuple(w[g.index(i)] for i in range(5))


def action(g, k, w):
    return next(k2 for k2 in w if w[k2] == mov(w[k], g))


def change(g, k, a, w):
    l = action(g, k, w)
    t = [0] * len(a)
    for (i, j, u, v), h in zip(defs(w[k]), a):
        r = tuple(g[x] for x in (i, j, u, v))
        if r not in defs(w[l]):
            r = r[2:] + r[:2]
            h = -h
        t[defs(w[l]).index(r)] = h
    return l, tuple(t)


def transform(g, r):
    y = S.zeros(5)
    for (i, j), h in zip(combinations(range(4), 2), r):
        y[g[i], g[j]] = h
        y[g[j], g[i]] = -h
    return [y[i, j] - y[i, 4] + y[j, 4] for i, j in combinations(range(4), 2)]


def norm(iv, g, w, L, sp):
    y = transform(g, iv[:6])
    u = 2 / S.sympify(y[-1]) if sp else y[0]
    z = tuple(r * u for r in y)
    a = {}
    i = 12
    for k in w:
        h = len(L[k])
        l, t = change(g, k, iv[i : i + h], w)
        i += h
        if any(t):
            a[l] = tuple(u * q for q in t)
    f = {k: next(S.sympify(p) for p in a[k] if p) for k in a}
    if sp:
        h = f["a"] * f["b"]
        fac = dict(a=1 / f["a"], b=1 / f["b"], c=h, A=f["a"], B=f["b"], C=1 / h)
    else:
        fac = {k: 1 / p for k, p in f.items()}
        if len(a) == 3:
            i, j, m = next((i, j, m) for i, j, m in permutations(a) if plus(w[i], w[j]) == w[m])
            fac[m] = fac[i] * fac[j]
    return z + tuple((k, tuple(fac[k] * p for p in a[k])) for k in sorted(a))


def group(n, R, sp=False):
    w, L, vv, Z, eq = prepare(n)
    G = [g for g in permutations(range(5)) if {mov(t, g) for t in w.values()} == set(w.values())]
    base = {norm(iv, G[0], w, L, sp): i for i, (_, _, iv) in enumerate(R)}
    assert len(base) == len(R)

    orbs = {}
    for i, (_, _, iv) in enumerate(R):
        if any(i in o for o in orbs.values()):
            continue
        orb = {base[norm(iv, g, w, L, sp)] for g in G}
        orbs[i] = sorted(orb)

    return orbs, G


def web(n):
    # Eliminate root monomials in the weight-zero equations.
    w, L, vv, Z, eq = prepare(n)
    mons = [a * b for a, b in combinations_with_replacement(vv[:6], 2)]
    lhs = S.Matrix([[s.coeff(x) for x in mons] for s in eq["0"]])
    rel = lhs.T.nullspace()
    assert len(rel) == {6: 5, 12: 7, 14: 4}[n]
    rules = []
    Q = components(L)
    t = Q["c"][0] * Q["C"][0] if n == 14 else 0
    for k in "ab" if n == 14 else "abc":
        a = Q[k]
        b = Q[k.upper()]
        rules.append(a[0] * b[0] - t)
        if len(a) == 2:
            rules.extend([a[0] * b[1] + b[0] * a[1], a[1] * b[1] + t])
    rows = [(r.T * S.Matrix(eq["0"]))[0].expand() for r in rel]
    quads = [S.Poly(h, *vv).as_dict() for h in rows + rules]
    assert matrix(quads).rank() == matrix(quads[len(rows) :]).rank() == len(rel)
    return list(map(str, rules))


def opposite():
    # Plane 14 with cC nonzero. Compare two ideals over Q for each sign.
    w, L, vv, Z, eq = prepare(14)
    r0, r1, r2, r3, r4, r5, s0, s1, s2, s3, s4, s5, a, b, b1, c, A, B, B1, C = vv
    z = S.Symbol("z")
    vs = vv[:12] + [c, C, A, z]
    out = []
    for e in (1, -1):
        sub = {a: 1, b: 1, b1: e, B: A, B1: -e * A}
        polys = [p.xreplace(sub) for p in sum(eq.values(), [])] + [A * z - 1]
        target = [s0, s1 + s3, s2, s4, s5, 4 * A + r5**2, A * z - 1]
        if e == 1:
            target.extend(
                [r1, r3, 2 * r2 - r5, 2 * r4 - r5, r0**2 - r5**2, 2 * c + r5 * A, 2 * C * A - r5]
            )
        else:
            target.extend(
                [r0, r1 + r5, r3 + r5, r2 + r4, 4 * r4**2 - r5**2, c + r4 * A, C * A - r4]
            )

        def gb(ps):
            return list(S.groebner(ps, *vs, order="grevlex", domain=S.QQ, method="f5b"))

        assert gb(polys) == gb(target)
        out.append(list(map(str, target)))
    return out


def lift_extra(n, q):
    w, L, vv, Z, eq = prepare(n)
    row = {}
    for coef, (_, (i, j, k, l)) in zip(q, sum(L.values(), [])):
        if coef:
            add_wedge(row, P.labels.index((i, j)), P.labels.index((k, l)), coef)
    return row


def lift(n, word, iv):
    t = lift_extra(n, iv[12:])
    for x, (i, j) in zip(iv[6:12], combinations(range(20, 24), 2)):
        add_wedge(t, i, j, x)
    out = []
    for m in range(5):
        h = {}
        cyc = word + (4,)
        for i, j in combinations(cyc[m:] + cyc[:m], 2):
            add_wedge(h, P.labels.index((i, j)), P.labels.index((j, i)), S.Integer(1))
        a = schouten(h | t, h | t)
        b = schouten(h, h)
        if all(S.expand(a.get(k, 0) - b.get(k, 0)) == 0 for k in set(a) | set(b)):
            out.append(m)
    return out


def excluded_lift(iv):
    # All possible S-invariant lifts differ by a diagonal coboundary.
    row = lift_extra(14, iv[12:])
    for x, (i, j) in zip(iv[6:12], combinations(range(20, 24), 2)):
        add_wedge(row, i, j, x)
    hh = S.symbols("h:4")
    t = hh + (0,)
    std = {}
    for i, j in combinations(range(5), 2):
        x = iv[list(combinations(range(4), 2)).index((i, j))] if j < 4 else 0
        ii, jj = P.labels.index((i, j)), P.labels.index((j, i))
        add_wedge(row, ii, jj, x + t[i] - t[j])
        add_wedge(std, ii, jj, 1)
    om = schouten(std, std)
    r = schouten(row, row)
    lam = S.Symbol("m")
    pol = [S.expand(r.get(k, 0) - lam * om.get(k, 0)) for k in set(om) | set(r)]
    assert not any(d in x.free_symbols for x in pol)
    assert list(S.groebner(pol, *hh, lam, domain=S.QQ)) == [1]


def stats(n, iv):
    w, L, vv, Z, eq = prepare(n)
    V = S.Matrix(iv)
    sub = dict(zip(vv, V))
    assert all(not S.expand(s.xreplace(sub)) for s in sum(eq.values(), []))
    pars = sorted(V.free_symbols, key=str)
    ss = {x: 17 + 12 * j for j, x in enumerate(pars)}

    def biv(val):
        row = [{} for _ in range(15)]
        for c, b in zip(val, Z):
            if c:
                row = P.badd(row, b, c)
        return row

    val = V.subs(ss)
    val = val * S.ilcm(*[x.q for x in val])
    rep = biv([int(x) for x in val])
    loc = len(vv) - P.rank_columns([br(rep, z) for z in Z])
    pt = (1, 3, 7, 11, 17, 23)
    entries = S.zeros(6)
    for (i, j), r in zip(P.pairs, rep):
        entries[i, j] = P.evaluate(r, pt)
        entries[j, i] = -entries[i, j]
    assert entries.rank() >= 4
    pf = S.factor(S.Poly.from_dict(P.bivector_pfaffian(rep), *X).as_expr())
    if pf == 0:
        for x in pars:
            assert not any(V.diff(x, 2))
        for q in product(range(4), repeat=len(pars)):
            assert not P.bivector_pfaffian(biv(list(V.subs(dict(zip(pars, q))))))
    zero_pf = bool(P.bivector_pfaffian(biv(list(val[:12, :]) + [0] * (len(vv) - 12))))
    root_of_pf = None
    if any(iv[:6]):
        # Along the free decomposable Cartan direction the Pfaffian is affine.
        assert len(pars) == 1
        x = pars[0]
        p0, p1 = (P.bivector_pfaffian(biv(list(V.subs(x, i)))) for i in range(2))
        if x == d:
            assert p0 == p1 and p0
        elif pf:
            assert zero_pf
            diff = P.add(p1, p0, -1)
            if diff:
                k = next(iter(diff))
                t = S.cancel(-S.sympify(p0.get(k, 0)) / diff[k])
                assert not P.add(p0, diff, t)
                root_of_pf = str(t)
    return {
        "excluded_parameter": root_of_pf,
        "sample": list(map(int, val)),
        "tangent_bound": loc,
        "rank": 6 if pf else 4,
        "pfaffian": str(pf),
        "central_nonzero": zero_pf,
    }


def zero_rows(n, R, G):
    w, L, vv, Z, eq = prepare(n)
    Q = components(L)
    h, u = S.symbols("h u")
    cart = S.Matrix(R[0][2][6:12])
    tangent = list(cart.diff(next(iter(cart.free_symbols))) * h)
    pairs = [(i, j) for i in "abc" for j in "ABC" if i.lower() != j.lower()]
    seen = set()
    rec = []
    for i, j in pairs:
        if (i, j) in seen:
            continue
        orb = set()
        for g in G:
            a, b = [action(g, k, w) for k in [i, j]]
            orb.add((a, b) if a.islower() else (b, a))
        assert not seen.intersection(orb)
        seen.update(orb)
        if n == 14 and i + j in ("aC", "cA"):
            continue
        sub = dict(zip(Q[i], [1, u]))
        sub.update(dict(zip(Q[j], [1 + u, u] if len(Q[i]) == len(Q[j]) == 2 else [1, u])))
        iv = [0] * 6 + tangent + [sub.get(x, 0) for x in vv[12:]]
        st = stats(n, iv)
        row = lift_extra(n, iv[12:])
        cybe = all(not S.expand(x) for x in schouten(row, row).values())
        rec.append(
            dict(
                pair=i + j,
                orbit=["".join(x) for x in sorted(orb)],
                coefficients=list(map(str, iv)),
                cybe=cybe,
                **st
            )
        )
    assert seen == set(pairs)
    return rec


def check_log_chart():
    """Poisson brackets for the special plane-14 representative in torus coordinates."""
    from flint import fmpz_mpoly_ctx

    ctx = fmpz_mpoly_ctx.get(tuple("abcdef"))
    x0, x1, x2, x3, x4, x5 = ctx.gens()
    u = x0 * x3 - x1 * x2
    v = x0 * x5 - x1 * x4
    w = x2 * x5 - x3 * x4
    disc = v * v - 2 * u * w
    r = disc + 1 + 2 * (x0 * x5 + x1 * x4 - x2 * x3)
    h = u * x2 - v * x0
    den = x0 + h
    # z_i = seq[i]/den**power[i].
    seq = [r * x0**2, x0**2, u * x0, (v - 1) * x0, (disc - 1) * x0**2, h**2 - disc * x0**2, den]
    power = [2, 1, 1, 1, 2, 2]
    ds = [[f.derivative(i) for i in range(6)] for f in seq]
    basis = prepare(14)[3]
    for t in [0, 1]:
        pars = S.Matrix(spec(1, 1)).subs(d, t)
        row = [{} for _ in range(15)]
        for n, b in zip(pars, basis, strict=True):
            if n:
                row = P.badd(row, b, int(n))
        ell = [ctx.from_dict(v) for v in row]

        def bracket(i, j):
            return sum(
                c * (ds[i][a] * ds[j][b] - ds[i][b] * ds[j][a])
                for c, (a, b) in zip(ell, P.pairs, strict=True)
            )

        m = [4, 0, 0, 0, -4, -1 - t, 0, -2, -4, 1, 0, -2, 0, -2, -4]
        extra = [bracket(i, 6) for i in range(6)]
        for (i, j), c in zip(P.pairs, m, strict=True):
            assert (
                den * bracket(i, j) - power[j] * seq[j] * extra[i] + power[i] * seq[i] * extra[j]
                == c * den * seq[i] * seq[j]
            )


def check_residue_ranks():
    # Representatives of valuation and one constant leading monomial.
    data = [
        ((2, 2, 1, 1, 2, 0), (0, 0, 0, 0, 0, 1)),
        ((0, 0, 1, 0, 0, 2), (0, 0, 0, 1, 0, 0)),
        ((0, 0, 0, 0, 0, 1), (1, 0, 0, 0, -2, 0)),
        ((-2, -1, -1, -1, -2, -2), (0, 0, 0, 0, -1, 1)),
    ]
    for k, rank in enumerate([0, 4, 13, 18, 13, 4, 0]):
        basis = list(combinations(range(6), k))
        n = len(basis)
        M = S.zeros(4 * n, n)
        for r, (nu, ell) in enumerate(data):
            assert sum(x * y for x, y in zip(nu, ell)) == 0
            for j, v in enumerate(basis):
                for p, i in enumerate(v):
                    tail = v[:p] + v[p + 1 :]
                    for h, a in enumerate(ell):
                        if a and h not in tail:
                            w = tuple(sorted(tail + (h,)))
                            M[n * r + basis.index(w), j] += nu[i] * a * (-1) ** (p + w.index(h))
        assert M.rank() == rank


def check_special_symmetry():
    w, L, _, _, _ = prepare(14)
    iv = spec(1, 1)
    G = [g for g in permutations(range(5)) if {mov(t, g) for t in w.values()} == set(w.values())]
    assert len(G) == 8
    involution = (1, 0, 4, 3, 2)
    for g in G:
        r = transform(g, iv[:6])
        if {g[0], g[1]} != {0, 1}:
            assert r[0] == 0
        else:
            assert r[0] == 2 * (-1) ** (g[0] == 1) and r[-1] == 2 * (-1) ** (g[2] == 4)
    assert transform(involution, iv[:6]) == [-x for x in iv[:6]]
    i = 12
    for k in w:
        n = len(L[k])
        p = iv[i : i + n]
        assert change(involution, k, p, w) == (k, tuple(-x for x in p))
        i += n


def check_special_regular():
    """For every d, the full Jacobi matrix has rank 228 in the special family."""
    p, q = ([{} for _ in range(15)] for _ in range(2))
    for t, w in zip(spec(1, 1), prepare(14)[3], strict=True):
        for j, a in enumerate((p, q)):
            c = int(S.sympify(t).coeff(d, j))
            if c:
                for i, v in enumerate(w):
                    a[i] = P.add(a[i], v, c)
    m = len(P.B)
    T = matrix([br(t, w) for t in (q, p) for w in P.B])
    C, pivots = T.rref()
    k = len(pivots)
    n = sum(i < m for i in pivots)
    assert (m, n, k - n) == (276, 212, 208)
    N = S.Matrix.hstack(*C[n:k, m:].nullspace())
    a = C[:n, m:]*N
    b = C[:n, :m]*N
    D, pivots = b.row_join(a).rref()
    assert len(pivots) == 20
    m = N.cols
    assert m == 68 and D[:20, :m].col_join(D[:20, m:]).rank() == 40


def main():
    check_special_regular()
    check_residue_ranks()
    check_special_symmetry()
    check_log_chart()
    result = {}
    for n in D:
        print("Checking", n, flush=True)
        rel = web(n)
        rows, ranks = rules(n)
        orbs, G = group(n, rows)
        assert (len(rows), len(orbs)) == {6: (6, 5), 12: (14, 11), 14: (64, 14)}[n]
        records = []
        for k, ls in orbs.items():
            pair, word, iv = rows[k]
            st = stats(n, iv)
            m = lift(n, word, iv)
            assert st["tangent_bound"] == 4
            records.append(
                dict(
                    index=k,
                    orbit=ls,
                    order=label(word),
                    pair=pair,
                    coefficients=list(map(str, iv)),
                    cuts=m,
                    **st
                )
            )
        result[n] = dict(relations=rel, cross=ranks, ordinary=records, zero=zero_rows(n, rows, G))
        if n == 14:
            special = [(e, j, spec(e, j)) for e, j in product([1, -1], repeat=2)]
            assert group(n, special, True)[0] == {0: [0, 1, 2, 3]}
            result[n].update(opposite=opposite(), special=stats(14, special[0][-1]))
            excluded_lift(special[0][-1])
        print(
            [(p["index"], p["rank"], p["central_nonzero"], p["cuts"]) for p in records], flush=True
        )
        print(
            [(p["pair"], p["rank"], p["tangent_bound"], p["cybe"]) for p in result[n]["zero"]],
            flush=True,
        )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    dest = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_t2_triple.json"
    report = {
        "planes": main(),
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    data = json.dumps(report, sort_keys=True, indent=2) + "\n"
    if parser.parse_args().write:
        dest.write_text(data)
    assert dest.read_text() == data
    print("Three root-free planes verified.")
