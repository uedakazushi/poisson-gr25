#!/usr/bin/env python3
"""Plane 89 with a cubic anchor. Exceptional fibers of the Fermat chart."""

from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations_with_replacement as comb
import functools, json, subprocess
import sympy as S
import flint
from flint import fmpz_mat, fmpq_poly as poly
from verify_fivefold_plane_fermat import (
    DEST as BASE,
    I,
    X,
    B,
    D,
    u,
    v,
    vs,
    fix,
    R,
    U,
    V,
    T,
    YY,
    delta,
    eta,
    lam,
    mu,
    equations,
    solve,
    composition,
    reduce_rows,
    mat,
    minor,
    ctx,
    convert,
    context,
    MINORS,
    MONOM,
    PAIR,
    F,
    bracket2,
    span,
    raw,
    evaluate,
    orbit,
    at,
)
from verify_fivefold_plane_pivots import L
from verify_intrinsic_orbit_action import lie_actions

DEST = BASE.with_name("fivefold_plane_fermat_fibers.json")


def verify(pgm):
    p = subprocess.run(
        ["Singular", "-q"],
        input=pgm + "\nquit;\n",
        check=True,
        text=True,
        capture_output=True,
    )
    assert "?" not in p.stdout + p.stderr and "VERIFIED" in p.stdout.splitlines(), (
        p.stdout,
        p.stderr,
    )


ring = flint.fmpq_mpoly_ctx.get(("x", "y"))
x, y = ring.gens()


@functools.cache
def pwr(n):
    """Power sums u^(3n)+v^(3n) in the invariant coordinates."""
    if not n:
        return ring.constant(2)
    if n == 1:
        return y
    return y * pwr(n - 1) - x**3 * pwr(n - 2)


def project(f):
    p = ring.constant(0)
    for (i, j), c in f.terms():
        if (i - j) % 3:
            continue
        p += c * x ** min(i, j) * pwr(abs(i - j) // 3)
    return p


def invariants(f):
    a, b = ctx.gens()
    return [v for m in [1, a, b, a * a, b * b, a**3] if (v := project(m * f))]


H = (8 * y + 12 * x - 1) * (y - 3 * x + 1) * (y * y - 4 * x**3)


def reduced(f):
    while (h := f.gcd(H)).total_degree() > 0:
        f = f // h
    return f


def cof(A, sub):
    out = []
    for i in [0, 4, 14]:
        c = signed_minor(A, sub, [j for j in range(15) if i != j])
        out.append(c if i % 2 == 0 else -c)
    w = out[0] * out[2] - out[1] ** 2
    f = convert(delta * eta * (u**3 - v**3), [u, v], ctx)
    assert w
    while (h := w.gcd(f)).total_degree() > 0:
        w = w // h
    return w


def off_lines(sol, Q):
    a = reduce_rows(sol, Q)
    variables = YY + [u, v]
    report = {}
    for name, p, r in [("L", lam, 13), ("M", mu, 15)]:
        A = mat([convert(p * z, variables, context(variables)) for z in [1, *YY]]) + a
        F0 = convert(delta * eta * (u**3 - v**3), [u, v], ctx)
        ms = []
        for rows, cols in MINORS[name]:
            assert len(rows) == len(cols) == r
            f = minor(A, rows, cols)
            assert f
            while (g := f.gcd(F0)).total_degree() > 0:
                f = f // g
            ms.append(f)
        target = "x+2,y-20"
        if name == "M":
            ms.append(cof(A, MINORS[name][0][0][:14]))
            target = "1"
        polys = [reduced(t) for f in ms for t in invariants(f)]
        verify(f"""ring A=0,(x,y),dp;
ideal I={','.join(map(str,polys))};
ideal J=std(I);
ideal K={target};
poly h={H};
if(size(reduce(h^2*K,J))==0){{"VERIFIED";}}
""")
        report[name] = dict(
            degrees=[int(f.total_degree()) for f in ms],
            traces=[int(f.total_degree()) for f in polys],
            target=target,
        )
    return report


def line_mats(i, C, b, Q):
    y = [S.Rational(1, 2) - u, -1 - u, u][i]
    fr = YY if i else [X[40], X[41], V, T]
    sol, den = solve(C.xreplace({v: y}), b.xreplace({v: y}), fr)
    eq = composition([f.xreplace({v: y}) for f in Q], sol, den, fr + [u])
    M = []
    for f in eq:
        row = [poly() for _ in MONOM]
        for m, c in f.terms():
            row[MONOM.index(m[:4])][m[4]] = c
        M.append(row)
    G = poly()
    for row in M:
        for f in row:
            G = G.gcd(f)
    M = [[f // G for f in row] for row in M]

    triples = list(comb(range(5), 3))
    MM = [tuple(m.count(i) for i in range(4)) for m in triples]
    N = []
    for j in range(5):
        for row in M:
            z = [poly() for _ in triples]
            for mon, f in zip(PAIR, row):
                z[triples.index(tuple(sorted([*mon, j])))] = f
            N.append(z)
    idx = [k for k, x in enumerate(vs) if x not in fr]
    det = C.xreplace({v: y})[:, idx].to_DM().det().as_expr()
    return N, MM, G, den, det


def interp_det(M):
    """Newton interpolation at consecutive integers centered at zero."""
    deg = sum(max(f.degree() for f in row) for row in M)
    p = poly()
    L = poly([1])
    for i in range(deg + 1):
        t = (-1) ** i * ((i + 1) // 2)
        a = fmpz_mat([[f(t) for f in row] for row in M]).det()
        p += L * ((a - p(t)) / L(t))
        L *= poly([-t, 1])
    return p


def checkupper(M, H):
    """An exact degree bound for all minors of order H+1."""
    deg = max(max(f.degree() for f in row) for row in M) * (H + 1)
    for t in range(-(deg // 2), deg - deg // 2 + 1):
        m = fmpz_mat([[f(t) for f in row] for row in M])
        assert m.rank() <= H


# Every two lines specify one determinant, rows followed by columns.
BLOCKS = [
    """
41 19 50 83 6 9 68 12 46 74 7 64 27 4 11 55 53 8 30 90 70 54 94 72 15 28 95 82 73 78
18 24 22 30 14 11 19 3 31 6 9 4 7 12 34 33 2 16 26 32 8 20 29 17 10 27 25 21 13 23
29 47 48 16 24 90 5 10 17 31 64 26 51 82 3 58 62 89 49 63 73 100 92 11 88 104 2 34 66 52
10 12 34 9 3 25 24 32 31 18 13 7 4 21 14 22 16 33 30 17 19 27 28 26 8 6 11 23 2 20
59 78 47 34 17 23 86 0 43 64 104 77 10 42 70 103 5 48 21 57 54 20 98 30 6 14 16 95 75 8
22 7 23 28 6 12 30 18 32 29 19 10 25 13 3 31 33 14 8 20 4 34 11 24 21 17 26 9 16 2
73 4 54 61 104 1 26 59 62 35 83 20 103 66 96 41 9 31 46 5 53 17 77 45 48 84 36 33 58 22
27 14 2 10 28 30 7 31 8 33 12 18 23 34 16 25 19 9 22 26 13 29 6 11 3 4 21 24 17 20
""",
    """
41 19 50 83 6 9 68 12 46 74 7 64 27 4 11 55 53 8 30 90 70 54 94 72 15 28 95 82 73 78 102
18 24 22 1 30 14 11 5 19 3 15 31 6 9 4 7 12 2 16 26 32 8 20 29 17 10 27 25 21 0 13
29 47 48 16 24 90 5 10 17 31 64 26 51 82 3 58 62 89 49 63 73 100 92 11 88 104 2 34 66 52 60
10 1 12 9 3 0 25 24 32 31 5 18 13 7 4 21 14 22 16 33 17 19 27 28 26 8 6 11 23 2 15
""",
    """
41 19 50 83 6 9 68 12 46 74 7 64 27 4 11 55 53 8 30 90 70 54 94 72 15 28 95 82 73 78 102 100
18 24 22 1 30 14 11 5 19 3 15 31 6 9 4 7 12 33 2 16 26 32 8 20 29 17 10 27 25 21 0 13
29 47 48 16 24 90 5 10 17 31 64 26 51 82 3 58 62 89 49 63 73 100 92 11 88 104 2 34 66 52 60 102
10 1 12 9 3 0 25 24 32 31 5 18 13 7 4 21 14 22 16 33 30 17 19 27 28 26 8 6 11 23 2 15
59 78 47 34 17 23 86 0 43 64 104 77 10 42 70 103 5 48 21 57 54 20 98 30 6 14 16 95 75 8 49 13
22 7 23 28 6 12 30 18 32 0 29 19 10 25 13 3 31 33 14 8 5 20 1 4 11 24 21 17 26 9 16 2
""",
]
LINE_MINORS = []
for block in BLOCKS:
    rows = [list(map(int, row.split())) for row in block.strip().splitlines()]
    LINE_MINORS.append(list(zip(rows[::2], rows[1::2])))


def check_lines(C, b, Q):
    results = []
    for i, expected in enumerate(
        [
            (4 * u - 1) * (4 * u**2 - 2 * u + 1) * (32 * u**2 - 16 * u - 1),
            (2 * u + 1) * (u * u + u + 1),
            u * (u - 1) * (u + 2) * (2 * u + 7) * (2 * u + 1) * (4 * u - 1),
        ]
    ):
        M, MM, G, den, det = line_mats(i, C, b, Q)
        assert all(f.denom() == 1 for row in M for f in row)
        M = [[f.numer() for f in row] for row in M]
        rank = [30, 31, 32][i]
        if i != 2:
            upper = [[f for f, w in zip(row, MM) if sum(w) > 1] for row in M]
            checkupper(upper, [26, 28][i])
        common = poly()
        for rows, cols in LINE_MINORS[i]:
            assert len(rows) == len(set(rows)) == len(cols) == len(set(cols)) == rank
            f = interp_det([[M[j][k] for k in cols] for j in rows])
            assert f
            common = common.gcd(f)

        def expr(f):
            return sum(S.Rational(str(c)) * u**k for k, c in enumerate(f))

        bad = S.Poly(expr(common) * expr(G) * den * det, u).sqf_part().monic()
        assert bad == S.Poly(expected, u, domain=S.QQ).monic()
        results.append(
            dict(
                rank=rank,
                upper=[26, 28, None][i],
                exceptions=str(expected),
                minors=LINE_MINORS[i],
                common_degree=int(common.degree()),
            )
        )
    return results


def specialized(C, b, Q, aa, bb, d):
    t = S.Symbol("t")
    theta = S.sqrt(d)
    sub = {u: aa, v: bb}
    N = C.row_join(b).xreplace(sub).xreplace({t: theta}).to_DM(extension=True)
    M, piv = N.rref()
    Z = M.to_Matrix().xreplace({theta: t}) if d > 0 else M.to_Matrix()
    assert len(vs) == 22 and len(vs) not in piv
    free = [vs[k] for k in range(len(vs)) if k not in piv]
    env = {
        vs[k]: S.expand(
            Z[j, -1] - sum(Z[j, m] * x for m, x in enumerate(vs) if x in free)
        )
        for j, k in enumerate(piv)
    }
    expr = [S.expand(f.xreplace(sub).xreplace(env)) for f in Q]
    eq = [S.rem(f, t**2 - d, t) if f.has(t) else f for f in expr]
    return free, env, eq


def specialset():
    t = S.Symbol("t")
    return [
        (S.Rational(a), S.Rational(a), -3) for a in [0, 1, -2, "-7/2", "1/4", "-1/2"]
    ] + [(1 + t, 1 - t, 3), ((2 + t) / 8, (2 - t) / 8, 6)]


t, s = S.symbols("t s")
q = S.Rational


def extra_charts():
    f = {
        0: [[(q(9, 4)), q(5, 4), 3 * (t - 1) / 8, 3 * (t + 1) / 8]],
        1: [[(V - 5 * T) / 3, T - V, V, T]],
        2: [
            [
                (14 * t - 3) / 8,
                q(21, 8),
                (-33 + 3 * t) / 8,
                (33 + 3 * t) / 8,
            ]
        ],
        5: [],
        6: [[(6 * t - 15) / 16, q(-15, 16), -(27 * t + 33) / 16, (33 - 27 * t) / 16]],
    }
    a = (3 + 6 * s) / (1 + s + s**2)
    b = s * a
    f[5].append([(6 - a - b) / 2, (a - 3) / 2, a, b, q(3, 4)])
    for d in [q(9, 4), -q(3, 4)]:
        f[5].append([T - q(3, 4), T - q(3, 4), T + d, T + d, T])
    # conic through x38=0,x41=3/4
    a = (-72 - 24 - 24 * s) / (64 + 32 * s + 16 * s * s)
    b = q(3, 4) + s * a
    f[5].append([a, a, b, b, S.Integer(0)])
    return f


def red(f, d):
    f = S.cancel(f)
    if not f.has(t):
        return f
    a, b = S.fraction(f)
    return S.rem(a * S.invert(b, t**2 - d, t), t**2 - d, t)


def known():
    return [
        {X[int(i)]: S.sympify(f) for i, f in h["point"].items()}
        for h in json.loads(BASE.read_text())["charts"]
    ]


def check_fiber(i, free, env, eq, charts):
    a, b, d = specialset()[i]
    other = extra_charts().get(i, [])
    eqs = []

    def point(row):
        eqs.append([x - y for x, y in zip(free, row)])

    use = ["FBS", "S", "FBS", "FBS", "BS", "", "FB", "B"][i]
    for name in use:
        h = charts["FBS".index(name)]
        row = [red(h.get(z, S.Integer(0)).xreplace({u: a, v: b}), d) for z in free]
        sub = dict(zip(free, row))
        assert not any(red(f.xreplace(sub), d) for f in eq)
        for z, form in env.items():
            assert not red(
                form.xreplace(sub) - h.get(z, S.Integer(0)).xreplace({u: a, v: b}), d
            )
        point(row)
    if i == 1:
        eqs.append([U + V - T, 3 * X[41] - V + 5 * T])
    elif i == 5:
        A, B, C, D = [X[j] for j in (37, 38, 40, 41)]
        eqs.extend(
            [
                [
                    4 * T - 3,
                    2 * B - C + 3,
                    2 * A + C + D - 6,
                    C**2 + C * D + D**2 - 3 * C - 6 * D,
                ],
                [
                    4 * D - 4 * T - 9,
                    4 * C - 4 * T - 9,
                    4 * B - 4 * T + 3,
                    4 * A - 4 * T + 3,
                ],
                [
                    4 * D - 4 * T + 3,
                    4 * C - 4 * T + 3,
                    4 * B - 4 * T + 3,
                    4 * A - 4 * T + 3,
                ],
                [T, C - D, A - B, 64 * B**2 + 32 * B * D + 16 * D**2 + 72 * B - 9],
            ]
        )
    elif i in [0, 2]:
        point(other[0])
        point([z.xreplace({t: -t}) for z in other[0]])
    elif i == 6:
        point(other[0])
    if other:
        for row, generators in zip(other, eqs[len(use) :]):
            assert all(not red(f.xreplace(dict(zip(free, row))), d) for f in generators)

    def ideal(L):
        return ",".join(
            str(S.expand(f)).replace("**", "^").replace("^2/", "^(2)/") for f in L
        )

    cmd = [
        f"ring A=(0,t),({','.join(map(str,free))}),dp;minpoly=t^2-({d});",
        "ideal J=std(ideal(" + ideal(eq) + "));",
        "ideal K=" + ideal(eqs[0]) + ";",
    ]
    for gs in eqs[1:]:
        cmd.append("K=intersect(K,ideal(" + ideal(gs) + "));")
    power = 2 if i == 3 else 1
    cmd.append("if(size(reduce(K^" + str(power) + ',J))==0){"VERIFIED";}')
    verify("\n".join(cmd))
    return dict(
        free=list(map(str, free)),
        known=use,
        power=power,
        targets=[ideal(gs) for gs in eqs],
    )


def evaluate_row(i, row, free, env, eq):
    a, b, d = specialset()[i]
    sub = dict(zip(free, row))

    def val(k):
        z = X[k]
        f = env.get(z, sub.get(z, fix.get(z, z)))
        return S.factor(red(f.xreplace(sub | {u: a, v: b}), d))

    h = {k: x for k in I if (x := val(k))}
    e = {X[k]: h.get(k, S.Integer(0)) for k in I}
    assert not any(red(f.xreplace(sub), d) for f in eq)
    z = [m.xreplace(e).xreplace({t: S.sqrt(d)}) for m in [B, D]]
    return h, [m.to_DM(extension=True).rank() for m in z]


def conjugacy(i, h, charts):
    g = lie_actions(5)
    if i == 0:
        z = (t - 1) / 2
        for k in I:
            f = charts[2].get(X[k], S.Integer(0)).xreplace({u: S.Integer(0)})
            e = int(g[9][k, k] - g[14][k, k]) % 3
            assert red(f * z**e - h.get(k, 0), -3) == 0
    else:
        assert i == 6
        p = S.Matrix([h.get(k, 0) for k in range(126)])
        for j, sign in [(10, 1), (13, -1), (10, 1)]:
            r = p
            for k in range(1, 6):
                r = g[j] * r
                p += r * (S.Integer(sign) ** k / S.factorial(k))
            assert not any(r)
        for k, f in enumerate(p):
            y = h.get(k, S.Integer(0)).xreplace({t: -t})
            assert S.expand(f * (-1) ** int(g[9][k, k] % 2) - y) == 0


def signed_minor(M, rows, cols):
    # Cofactor identities require actual signs, unlike rank tests.
    A = [[M[i][j] for j in cols] for i in rows]
    n = len(rows)
    assert len(cols) == n
    sign = 1
    den = ctx.constant(1)
    for i in range(n - 1):
        if not A[i][i]:
            j = next(j for j in range(i + 1, n) if A[j][i])
            A[i], A[j] = A[j], A[i]
            sign = -sign
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                f = A[j][k] * A[i][i] - A[i][k] * A[j][i]
                A[j][k], r = divmod(f, den)
                assert not r
        den = A[i][i]
    return sign * A[-1][-1]


def pair(h):
    return tuple(
        {i: F(str(c)) for i, f in h.items() if (c := S.expand(f).coeff(t, n))}
        for n in [0, 1]
    )


def joined(a, b):
    return {(i, 0): c for i, c in a.items()} | {(i, 1): c for i, c in b.items()}


def times(a, d):
    return {i: c * d for i, c in a.items()}


def doubles(a, b, d):
    """Restrict scalars from Q(t) to Q, t^2=d."""
    return [r for x, y in zip(a, b) for r in [joined(x, y), joined(times(y, d), x)]]


def split(z):
    return tuple({i // 2: c for i, c in z.items() if i % 2 == n} for n in [0, 1])


def compare(i, h):
    """Orbit and Jacobi ranks, and a three-term transverse deformation at fiber 2."""
    d = specialset()[i][2]
    a, b = pair(h)
    assert not bracket2(a, b)
    w = bracket2(a, a)
    L.accumulate(w, bracket2(b, b), F(d))
    assert not w
    g = span(doubles(raw(a), raw(b), d))
    ev = span(doubles(evaluate(orbit(at(a))), evaluate(orbit(at(b))), d))
    J = span(
        doubles(*[[bracket2(q, {j: F(1)}) for j in range(126)] for q in [a, b]], d)
    )
    assert len(g) == 28 and len(ev) == 20
    report = dict(orbit=14, evaluation=10, jacobi=len(J) // 2)
    if i == 6:
        assert len(J) == 224
        return dict(report, status="component")
    assert i == 2 and len(J) == 222
    for x in J.relations:
        r, s = split(x)
        if g.add(joined(r, s), 200)[0]:
            break
    else:
        raise AssertionError

    terms = {1: (r, s)}
    for k in range(2, 7):
        rhs = {}
        for l in range(1, k):
            if l not in terms or k - l not in terms:
                continue
            c, e = terms[l]
            j, h = terms[k - l]
            w = bracket2(c, j)
            L.accumulate(w, bracket2(e, h), F(d))
            z = bracket2(c, h)
            L.accumulate(z, bracket2(e, j), F(1))
            L.accumulate(rhs, joined(w, z), F(-1, 2))
        o, l = J.solve(rhs)
        assert not o and (k <= 3 or not l)
        if l:
            terms[k] = split(l)
        # Compare the lifted derivative to the exact target.
        if k in terms:
            m, n = terms[k]
            w = bracket2(a, m)
            L.accumulate(w, bracket2(b, n), F(d))
            z = bracket2(a, n)
            L.accumulate(z, bracket2(b, m), F(1))
            assert joined(w, z) == rhs
        else:
            assert not rhs

    assert list(terms) == [1, 2, 3]
    return dict(
        report,
        status="arc",
        arc=[[{j: str(v) for j, v in p.items()} for p in terms[k]] for k in [1, 2, 3]],
    )


def group_checks():
    """Horizontal stabilizers for all five cubic-anchor components."""
    from verify_fivefold_plane_anchor import graphs, first

    g = lie_actions(5)
    ids = [10, 56, 57, 71]
    assert all(
        g[n][i, j] == 0 for n in [10, 13] for i in ids for j in I if j not in ids
    )
    upper, lower = [g[n].extract(ids, ids) for n in (10, 13)]
    z = S.Matrix(YY)
    assert upper * z == S.Matrix([0, -T, 2 * U, 0])
    assert lower * z == S.Matrix([0, V, 0, -2 * U])
    swap = S.diag(-1, -1, 1, 1) * upper.exp() * (-lower).exp() * upper.exp()
    assert swap * z == S.Matrix([-R, U, -T, -V])
    assert [(g[9][i, i], g[14][i, i]) for i in ids] == [
        (-1, -1),
        (-1, -1),
        (-2, 0),
        (0, -2),
    ]
    for k, j, vals, expected, n in [
        (
            5,
            2,
            {X[56]: 9, X[57]: 9},
            {10: 2, 13: -5, 15: -5, 23: -1, 41: -1, 56: 9, 59: 1, 78: 1},
            3,
        ),
        (
            14,
            1,
            {X[4]: 1, X[57]: 0},
            {4: 1, 10: q(1, 3), 13: q(-2, 3), 15: q(-2, 3), 56: 1, 78: 1},
            4,
        ),
    ]:
        h = list(graphs(k))[j]
        p = S.Matrix([h.get(i, S.Integer(0)).xreplace(vals) for i in range(126)])
        if k == 5:
            r = p
            for a in range(1, 6):
                r = g[10] * r
                p += r * (-q(1, 2)) ** a / S.factorial(a)
            assert not any(r)
        assert {i: f for i, f in enumerate(p) if f} == expected
        assert first(p).nullspace() == [S.Matrix([0, 1, 0])]
        weights = [g[9][i, i] - g[14][i, i] for i in expected]
        assert [w for w in weights if w] == [-n]
    return dict(F=1, S=2, R=1, T=3, Q=4)


def compute():
    C, b, Q, _ = equations()
    sol, _ = solve(C, b, YY, delta)
    off = off_lines(sol, Q)
    lines = check_lines(C, b, Q)
    charts = known()
    fibers = []
    for i, args in enumerate(specialset()):
        free, env, eq = specialized(C, b, Q, *args)
        info = check_fiber(i, free, env, eq, charts)
        info.update(parameter=list(map(str, args)), other=[])
        for j, row in enumerate(extra_charts().get(i, [])):
            h, ranks = evaluate_row(i, row, free, env, eq)
            item = dict(ranks=ranks, point={k: str(f) for k, f in h.items()})
            if i in [1, 5]:
                assert sum(ranks) < 5
                item.update(status="inexact")
            else:
                assert ranks == [2, 3]
                if i in [0, 6]:
                    conjugacy(i, h, charts)
                if i == 0:
                    item.update(status="S")
                else:
                    item.update(compare(i, h))
            info["other"].append(item)
        fibers.append(info)
    return dict(
        off_lines=off, lines=lines, fibers=fibers, stabilizer_orders=group_checks()
    )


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
    print("Verified all exceptional Fermat fibers in plane 89.")
