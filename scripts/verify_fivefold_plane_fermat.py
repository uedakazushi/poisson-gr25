#!/usr/bin/env python3
"""Plane 89, squarefree cubic. Rank certificates on the plane and three lines."""

from argparse import ArgumentParser
from itertools import combinations_with_replacement as comb
from pathlib import Path
import json, subprocess
import sympy as S
import flint
from verify_fivefold_plane_anchor import (
    DEST as BASE,
    I,
    X,
    W,
    B,
    D,
    system,
    span,
    raw,
    fpoint,
    bracket2,
    F,
    at,
    evaluate,
    orbit,
    graphs,
)

DEST = BASE.with_name("fivefold_plane_fermat.json")
u, v = X[58], X[73]
fix = {
    X[78]: S.Integer(1),
    X[18]: S.Integer(0),
    X[43]: S.Integer(0),
    X[59]: S.Integer(1),
    X[72]: S.Integer(1),
    X[76]: -u,
    X[75]: -v,
}
vs = [X[i] for i in I if X[i] not in fix and X[i] not in (u, v)]
R, U, V, T = X[10], X[56], X[57], X[71]
YY = [R, U, V, T]
delta = 8 * u**3 + 8 * v**3 + 12 * u * v - 1
eta = u**3 + v**3 - 3 * u * v + 1
mu = 2 * (u * v - 1) * U + (v * v - u) * V + (v - u * u) * T - eta
lam = (
    2 * R * eta
    + 3 * U * (u**3 - v**3)
    + 3 * V * (u * u * v + u - 2 * v * v)
    + 3 * T * (-2 * u * u + u * v * v + v)
)


def equations():
    dd = {w: [] for w in [-1, 0, 1, 2]}
    weights = {X[i]: W[i][2] for i in I}
    for f in system(89):
        z = {
            sum(weights[t] * e for t, e in m.as_powers_dict().items() if t in weights)
            for m in S.Add.make_args(f)
        }
        (w,) = z
        dd[w].append(f)
    top = dd[1] + dd[2]
    assert len(top) == 18
    special = {
        X[18]: 0,
        X[43]: 0,
        X[59]: 0,
        X[72]: 0,
        X[58]: 7,
        X[76]: -6,
        X[73]: S.Rational(1, 3),
        X[75]: -S.Rational(1, 3),
        X[78]: 1,
    }
    M = S.Matrix([f.xreplace(special) for f in top]).jacobian(
        [x for x in vs if x not in YY]
    )
    det = M.det()
    assert det
    first = [f.xreplace(fix) for f in top]
    C, rhs = S.linear_eq_to_matrix(first, vs)
    Q = [f.xreplace(fix) for w in (0, -1) for f in dd[w]]
    assert len(Q) == 21
    return C, rhs, Q, det


def solve(C, b, free, target=None):
    pivots = [i for i, x in enumerate(vs) if x not in free]
    lhs = C[:, pivots].to_DM()
    rhs = b - C[:, [vs.index(x) for x in free]] * S.Matrix(free)
    n, d = lhs.solve_den(rhs.to_DM())
    den = n.domain.to_sympy(d)
    assert den
    if target is None:
        target = den
    else:
        assert (
            S.expand(lhs.det().as_expr() - 4194304 * target**2) == 0
            or S.expand(lhs.det().as_expr() + 4194304 * target**2) == 0
        )
    sol = {vs[i]: S.cancel(x * target / den) for i, x in zip(pivots, n.to_Matrix())}
    sol.update({x: x * target for x in free})
    return sol, target


def context(vars):
    return flint.fmpq_mpoly_ctx.get(tuple(map(str, vars)))


def convert(f, vars, ctx):
    return ctx.from_dict({i: flint.fmpq(str(c)) for i, c in S.Poly(f, *vars).terms()})


def composition(Q, sol, den, vars):
    ctx = context(vars)
    H = {x: convert(f, vars, ctx) for x, f in sol.items()}
    L = convert(den, vars, ctx)
    outs = []
    for f in Q:
        z = ctx.constant(0)
        for m, c in S.Poly(f, *vs).terms():
            h = L ** (2 - sum(m)) * convert(c, vars, ctx)
            for i, j in enumerate(m):
                if j:
                    h *= H[vs[i]] ** j
            z += h
        outs.append(z)
    return outs


def fmt(f):
    return str(f).replace("**", "^")


PAIR = list(comb(range(5), 2))
MONOM = [tuple(c.count(i) for i in range(4)) for c in PAIR]
ctx = context([u, v])


def mat(F):
    return [
        [ctx.from_dict({m[4:]: c for m, c in f.terms() if m[:4] == w}) for w in MONOM]
        for f in F
    ]


def minor(M, rows, cols):
    H = [[M[j][i] for i in cols] for j in rows]
    n = len(rows)
    assert len(cols) == len(set(rows)) == len(set(cols)) == n
    den = ctx.constant(1)
    for i in range(n - 1):
        if not H[i][i]:
            j = next(j for j in range(i + 1, n) if H[j][i])
            H[i], H[j] = H[j], H[i]
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                num = H[j][k] * H[i][i] - H[i][k] * H[j][i]
                H[j][k], residue = divmod(num, den)
                assert not residue
        den = H[i][i]
    return H[-1][-1]


def reduce_rows(sol, Q):
    F = composition(Q, sol, delta, YY + [u, v])
    c = context(YY + [u, v])
    delta1 = convert(delta, YY + [u, v], c)
    assert all(not f % delta1 for f in F)
    return mat([f // delta1 for f in F])


def rankcheck(data, fp, p, K, name):
    vars = YY + [u, v]
    F = mat([convert(p * x, vars, context(vars)) for x in [1, *YY]]) + data
    factor = convert(delta * eta * (u**3 - v**3), [u, v], ctx)
    ans = []
    prev = ctx.constant(0)
    for rows, cols in K:
        assert len(rows) == fp
        m = minor(F, rows, cols)
        assert m
        while (h := m.gcd(factor)).total_degree() > 0:
            m = m // h
        ans.append(dict(rows=rows, cols=cols, degree=int(m.total_degree())))
        prev = prev.gcd(m)
        if not prev.total_degree():
            return ans
    raise AssertionError(str(prev)[:50])


MINORS = {
    "L": [
        [
            [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13],
            [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12],
        ],
        [
            [4, 6, 11, 9, 7, 14, 19, 20, 15, 21, 5, 18, 23],
            [3, 2, 4, 8, 6, 10, 12, 9, 13, 7, 11, 0, 1],
        ],
    ],
    "M": [
        [
            [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15],
            [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14],
        ],
        [
            [4, 6, 11, 9, 7, 14, 19, 20, 15, 21, 5, 18, 23, 0, 3],
            [3, 2, 4, 8, 6, 10, 12, 9, 13, 14, 7, 11, 5, 0, 1],
        ],
    ],
}

g = (4 * u * u + 2 * u - 3) / 4
valuesA = [S.Integer(0)] * 4
valuesB = [S.Integer(0), u * v - 1, v - u * u, v * v - u]
valuesC = [S.Integer(0), (4 * u * u + 6 * u + 5) / 4, -g, g]


def generic_lines(C, b, Q):
    results = []
    for i, y in enumerate([S.Rational(1, 2) - u, -1 - u, u]):
        fr = YY if i else [X[40], X[41], V, T]
        sol, den = solve(C.xreplace({v: y}), b.xreplace({v: y}), fr)
        eq = composition([f.xreplace({v: y}) for f in Q], sol, den, fr + [u])

        # All identities in Q(u), excluding only finitely many u.
        def vals(point):
            return ",".join(
                fmt(S.expand((x - z).xreplace({v: y}))) for x, z in zip(fr, point)
            )

        if not i:
            target = "ideal K=" + vals([0, 0, *valuesB[2:]]) + ";"
        elif i == 1:
            target = "ideal K=x10,x56+x71,x57+x71;"
            es = {v: y, R: 0, U: -T, V: -T}
            assert S.expand(mu.xreplace(es)) == S.expand(lam.xreplace(es)) == 0
        else:
            target = f"ideal G1={vals(valuesA)};ideal G2={vals(valuesB)};ideal G3={vals(valuesC)};ideal K=intersect(intersect(G1,G2),G3);"
        pgm = f"""ring A=(0,{u}),({','.join(map(str,fr))}),dp;
option(redSB);
ideal I={','.join(map(fmt,eq))};
ideal J=std(I);
{target}
if(size(reduce(K,J))==0 && size(reduce(J,std(K)))==0){{"VERIFIED";}}
quit;
"""
        p = subprocess.run(
            ["Singular", "-q"], input=pgm, text=True, capture_output=True, check=True
        )
        assert "?" not in p.stdout + p.stderr and "VERIFIED" in p.stdout.splitlines(), (
            i,
            p.stdout,
            p.stderr,
        )
        results.append(dict(v=str(y), denominator=str(S.factor(den)), target=target))
    return results


def complex_test(sol):
    vals = {x: f / delta for x, f in sol.items()}
    m = B.xreplace(fix).xreplace(vals)
    n = D.xreplace(fix).xreplace(vals)
    prod = m * m[3, :].cross(m[4, :]).T
    d = S.Matrix([-2 * u * u - v, -u - 2 * v * v, 4 * u * v - 1, 0, 0])
    assert not any(S.cancel(f) for f in prod - 6 * lam * d / delta)
    assert S.cancel(n[:, :3].det(method="domain-ge") - 2 * mu) == 0


def point(sol, j):
    values = [valuesA, valuesB, valuesC][j]
    sub = dict(zip(YY, values))
    if j == 2:
        sub[v] = u
    h = {}
    for i in I:
        t = X[i]
        f = sol[t] / delta if t in sol else fix.get(t, t)
        z = S.factor(f.xreplace(sub))
        if z:
            h[i] = z
    env = {X[i]: h.get(i, 0) for i in I}
    assert S.cancel(lam.xreplace(env)) == 0
    if j == 1:
        assert all(not env[x] for x in vs if x not in YY)
    ranks = [A.xreplace(env).to_DM().rank() for A in (B, D)]
    assert ranks == [2, 3], (j, ranks)
    args = [u] if j == 2 else [u, v]
    vals = {u: S.Integer(7), v: S.Integer(18)}
    q = fpoint(h, vals)
    orb = raw(q)
    tangent = orb + [fpoint({i: f.diff(x) for i, f in h.items()}, vals) for x in args]
    gdim = len(span(orb))
    dim = len(span(tangent))
    assert gdim == 14 and dim == 14 + len(args)
    J = len(span([bracket2(q, {i: F(1)}) for i in range(126)]))
    ev = len(span(evaluate(orbit(at(q)))))
    if j == 1:
        line = {79: S.Integer(1), 60: S.Integer(1), 74: v, 77: -u}
        for x in args:
            assert all(f.is_polynomial(x) and S.degree(f, x) <= 2 for f in h.values())
        for a in range(4):
            for b in range(4):
                env0 = {u: S.Integer(a), v: S.Integer(b)}
                l = fpoint(line, env0)
                assert not bracket2(fpoint(h, env0), l) and not bracket2(l, l)
        assert len(span(tangent + [fpoint(line, vals)])) == dim + 1
    else:
        assert J == 126 - dim and ev == 10
    return dict(
        point={i: str(f) for i, f in h.items()},
        ranks=ranks,
        orbit=gdim,
        dimension=dim,
        jacobi=J,
        evaluation=ev,
    )


def compute():
    from verify_intrinsic_orbit_action import lie_actions

    sub = [10, 56, 57, 71]
    assert all(i not in next(graphs(1)) for i in sub)
    for k in [10, 13]:
        M = lie_actions(5)[k]
        assert all(M[i, j] == 0 for i in sub for j in I if j not in sub)
    C, b, Q, d = equations()
    sol, _ = solve(C, b, YY, delta)
    complex_test(sol)
    a = reduce_rows(sol, Q)
    # Test the 21 equations after the elimination of the other 18.
    for j, values in enumerate([valuesA, valuesB, valuesC]):
        z = [*values, S.Integer(1)]
        y = u if j == 2 else v
        h = [convert((z[r] * z[s]).xreplace({v: y}), [u, v], ctx) for r, s in PAIR]
        for row in a:
            f = sum(x * w for x, w in zip(row, h))
            if j == 2:
                assert not f % convert(v - u, [u, v], ctx)
            else:
                assert not f
    minors = {
        name: rankcheck(a, rank, p, MINORS[name], name)
        for name, p, rank in [("L", lam, 13), ("M", mu, 15)]
    }
    lines = generic_lines(C, b, Q)
    pts = [point(sol, j) for j in range(3)]
    return dict(charts=pts, minors=minors, lines=lines, degenerate_determinant=str(d))


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--certificate", type=Path, default=DEST)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    assert __debug__
    text = json.dumps(compute(), indent=2, sort_keys=True) + chr(10)
    if args.write:
        args.certificate.write_text(text)
    assert args.certificate.read_text() == text
    print("Verified plane 89, squarefree cubic of the anchor.")
