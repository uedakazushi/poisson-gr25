#!/usr/bin/env python3
"""Three complete transverse ideals, their four orbit branches and two stabilizers."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from math import gcd
import json

import sympy as S

from verify_fivefold_plane_regular import CERTIFICATE, graphs, planes, section, X
from verify_fivefold_plane_negative import W, dot, jacobian
from verify_fivefold_shear_exclusions import E, F, L, bracket, co, col, evaluate, orbit, pfaffian, span
from verify_fivefold_omega8_tori import OMEGA
from verify_intrinsic_orbit_action import lie_action, pullback
from verify_fivefold_shear_eight import CAP, chart, coefficients, symtensor, P

DEST = CERTIFICATE.with_name("fivefold_plane_crossings.json")
DATA = {
    25: (18, 6, [82, 95], [2, 3]),
    36: (8, 2, [93, 95], [-3]),
    39: (36, 2, [113], [1]),
}
FRAMES = {
    (25, 2): S.Matrix([[-2, 0, 0, 0, 0], [0, 0, 0, 0, -1], [-2, 0, 1, "1/2", 0],
                       [1, 0, 0, "-1/2", 0], [0, 1, 0, 0, 0]]),
    (25, 3): S.Matrix([[-1, 0, 0, 0, 0], [0, 0, 0, 0, -1], ["1/8", 0, 1, 1, 0],
                       ["1/8", 0, 0, -1, 0], [0, 1, 0, 0, 0]]),
    (36, -3): S.Matrix([[-1, 0, 0, 0, 0], [0, -1, 0, 0, 0], [0, "-1/24", 1, 0, "1/3"],
                        [0, 0, 0, -1, 0], [0, "-1/8", 0, 0, -1]]),
    (39, 1): S.Matrix([["1/9", "-5/6", 0, 0, "-1/2"], ["-35/36", "-17/18", 0, "1/2", "-1/2"],
                       ["-1/18", "-2/9", 1, 1, -2], ["1/18", "1/9", 0, 1, -1],
                       ["1/6", "2/9", 0, -1, 0]]),
}
P2 = {2: 6, 36: 1, 52: 1, 77: 2, 82: 1, 95: -1}
P3 = {6: 1, 17: 1, 18: 1, 58: -1, 61: S.Rational(1, 2), 76: -3}
a, b = S.symbols("a b")
TARGET = {
    25: [(a-3*b)**2*(a-2*b)],
    36: [(a+3*b)**2*(a+b), (a+3*b)**2*b**2],
    39: [],
}


def encode(row):
    return {str(i): str(v) for i, v in sorted(row.items())}


def regular_lines(rows):
    generators = {
        25: {(3, 0): 1, (2, 3): -4},
        36: {(4, 1): 3, (2, 4): 4},
        39: {(1, 0): 3, (2, 3): 6, (3, 4): -3, (4, 1): 2},
    }
    rec = []
    for n, k in [(n, s[0]) for n, s in DATA.items()] + [(38, 5), (38, 24)]:
        p = section(rows[n, k])
        i, j, r, m = planes()[n][1]
        assert i > j > 0 and abs(r) not in (i, j)
        weights = sorted({W[h] for h in p})
        M = S.Matrix(weights)
        assert M*S.Matrix([i, j, r]) == S.ones(len(weights), 1)*m
        extended = M.row_join(S.ones(len(weights), 1))
        index = gcd(*(int(extended.extract(u, v).det()) for u in combinations(range(M.rows), 3)
                      for v in combinations(range(4), 3)))
        assert index == (2 if n == 38 else 1)
        N = S.SparseMatrix(5, 5, generators.get(n, {}))
        if n != 38:
            Y = S.diag(i, j, r, -i, -j)
            assert N**5 == S.zeros(5) and Y*N-N*Y == -m*N
            assert N.T*OMEGA+OMEGA*N == S.zeros(5)
            x = S.SparseMatrix(126, 1, {(h, 0): w for h, w in p.items()})
            assert lie_action(5, N)*x == S.zeros(126, 1)
        rec.append(dict(key=[n, k], weights=weights, index=index, nilpotent=[list(map(int, row)) for row in N.tolist()]))
    return rec


def obstruction_graph(n, q, U, D):
    """Coefficient (d,j) multiplies a**(d-j)*b**j (j = 0 on the line)."""
    k, unit, ids, slopes = DATA[n]
    _, normal, _ = planes()[n]
    shifts = [normal[-1]-dot(normal, w) for w in W]
    assert all(shifts[i] == 0 for i in q)
    basis = [r for r in D.relations if U.add(col(co(r)), len(U)+30)[0]]
    assert [max(r) for r in basis] == ids
    assert all(shifts[i] == unit for r in basis for i in r)
    graph = {(1, j): r for j, r in enumerate(basis)}
    terms = {key: co(r) for key, r in graph.items()}
    occupied = set()
    equations, ranks = [], []
    limit = max(shifts)//unit
    for d in range(2, 2*limit+1):
        rhs = defaultdict(dict)
        for (h, i), x in terms.items():
            for (l, j), y in terms.items():
                if h+l != d or (h, i) > (l, j):
                    continue
                scale = F(-1, 2) if (h, i) == (l, j) else F(-1)
                L.accumulate(rhs[i+j], bracket(x, y), scale)
        rows = defaultdict(dict)
        for j, z in rhs.items():
            rem, lift = D.solve(z)
            assert all(shifts[i] == unit*d for i in lift)
            if lift:
                graph[d, j] = lift
                terms[d, j] = co(lift)
            for i, c in rem.items():
                rows[i][j] = c
        assert occupied.isdisjoint(rows)
        occupied.update(rows)
        independent = L.Span()
        for r in rows.values():
            if independent.add(r, len(independent))[0]:
                f = sum(S.Rational(str(c))*a**(d-j)*b**j for j, c in r.items())
                equations.append(S.factor(f))
        ranks.append(len(independent))
    assert max(d for d, j in graph) <= limit
    gb = lambda seq: S.groebner(seq, a, b, domain=S.QQ)
    assert gb(equations) == gb(TARGET[n])
    cert = dict(normal=normal, unit=unit, limit=limit, column_ids=ids,
                graph={f"{d},{j}": encode(v) for (d, j), v in graph.items()},
                obstruction_ranks=ranks, equations=list(map(str, equations)),
                ideal=list(map(str, TARGET[n])))
    return graph, cert


def identify(n, slope, q, graph, rows):
    point = q.copy()
    for (d, j), row in graph.items():
        L.accumulate(point, row, F(slope**(d-j)))
    g = FRAMES[n, slope]
    assert g.T*OMEGA*g == OMEGA and g.det() == 1
    y = pullback(5, g, {i: S.Rational(str(v)) for i, v in point.items()})
    if n == 25:
        assert y == (P2 if slope == 2 else P3)
        normal = (1, 1, 3, 0) if slope == 2 else (1, 0, 0, 1)
        assert {dot(normal, W[i]) for i in y} == {normal[3]}
    else:
        target = rows[38, 24 if n == 36 else 5]
        subs = {X[i]: y[i] for i in target if target[i] == X[i]}
        assert len(subs) == 3 and {i: z.subs(subs) for i, z in target.items()} == y
    x = co({i: F(str(v)) for i, v in y.items()})
    assert not bracket(x, x)
    G = orbit(x)
    H = G+[col(x)]
    dims = [len(span(z)) for z in (G, H, evaluate(H))]
    assert dims == [14 if slope == 2 else 15, 15, 10]
    assert any(pfaffian(x, *r) for r in combinations(range(5), 4))
    return dict(slope=slope, before=encode(point), frame=[list(map(str, row)) for row in g.tolist()],
                representative=encode(y), orbit_and_evaluation=dims)


def stabilizers():
    c, d, r, k, u, v, t = S.symbols("c d r k u v t")
    det = a*d-b*c
    g2 = S.diag(S.Matrix([[a, b], [c, d]]), r, S.Matrix([[d, -c], [-b, a]]))
    g3 = S.Matrix([[1, 0, 0, 0, 0], [0, a, 0, 0, b], [0, u, r, 0, v],
                   [0, 0, 0, det, 0], [0, c, 0, 0, d]])
    expected = {
        2: [a-d**2*t, 6*b+c**2*t, c**3-3*t**3+3*t, c*d, c*t**2+c,
            2*d**3-t**3-t, d*t**2-d, r-t, k-t**2, t**4-1],
        3: [a-d**2*k, b, c, d**3-k, r-k, u, v, k**2-1, t-1],
    }
    records = {}
    for j, y, g in [(2, P2, g2), (3, P3, g3)]:
        variables = [a, b, c, d, r, k] + ([u, v] if j == 3 else []) + [t]
        assert g.T*OMEGA*g == det*OMEGA
        expr = pullback(5, g, y)
        conditions = [det-1, t*r*k-1]
        table = {}
        for i in sorted(set(expr) | set(y)):
            p, den = S.cancel(expr.get(i, 0)-k*y.get(i, 0)).as_numer_denom()
            assert S.reduced(den, [det-1], *variables)[1].subs(r, 1) != 0
            assert all(S.cancel(f/r).is_number or S.cancel(f/det).is_number
                       for f, _ in S.factor_list(den)[1])
            h = S.reduced(p, [det-1], *variables)[1]
            if h:
                conditions.append(h)
                table[i] = h
        basis = S.groebner(conditions, *variables, order="lex", domain=S.QQ)
        assert list(basis) == list(S.groebner(expected[j], *variables, order="lex", domain=S.QQ))
        records[str(j)] = dict(equations=encode(table), lex=list(map(str, basis)))
    return records


def evaluation(p):
    def on_chart(row):
        m = S.zeros(5)
        for (i, j), f in zip(P.pairs, symtensor(row)):
            if j < 5:
                m[i, j] = S.factor(sum(c*S.prod(x**h for x, h in zip(chart, mon))
                                       for mon, c in f.items()))
                m[j, i] = -m[i, j]
        return m

    def delta(m):
        x, y, z = coefficients(m)[:3]
        return S.factor(y**2-4*x*z)

    a, b, c, d, e = chart
    m = on_chart(p)
    h = a*c-b**2
    assert S.expand(4*delta(m)-a**2*h**2) == 0
    M = CAP.linear(S.Matrix([[b, -a], [a*c-2*b**2, a*b]]), 1)
    q = (M*m*M.T).applyfunc(S.factor)
    M = CAP.shear(q[2, 3]/q[0, 2], -q[0, 4]/q[0, 2])
    normal = coefficients((M*q*M.T).applyfunc(S.factor))
    A, B, C, x, E0, y, z, H, w, f = normal
    assert not (A or C or E0 or H)
    assert all(S.cancel(v) == 0 for v in (
        B+a**3*h**3/2, x+a*(a**2+2*b*h), y-a*b*(a**2+3*b*h), z+a**3*b**2))
    assert all(S.Poly(t, d, e).total_degree() <= 1 for t in [w, f])
    det = S.factor(S.Matrix([w, f]).jacobian([d, e]).det())
    assert S.cancel(det+6*a**3*b**2*h**3) == 0
    probes = [S.factor(delta(on_chart(row)).subs({b: 1, c: 1, d: 0, e: 1})) for row in (P2, P3)]
    assert all(S.Poly(t, a).degree() == 2 and S.discriminant(t, a) for t in probes)
    return dict(chart=list(map(str, coefficients(m))), normal=list(map(str, normal)),
                jacobian=str(det), probes=list(map(str, probes)))


def compute():
    rows = {key: p for key, p, _ in graphs()}
    results = []
    for n, (k, _, ids, slopes) in DATA.items():
        q = {i: F(str(v)) for i, v in section(rows[n, k]).items()}
        x = co(q)
        assert not bracket(x, x)
        U = span(orbit(x))
        D = jacobian(q)
        assert len(U) == 14 and 126-len(D) == len(U)+len(ids)
        graph, cert = obstruction_graph(n, q, U, D)
        points = [identify(n, s, q, graph, rows) for s in slopes]
        results.append(dict(label=[n, k], point=encode(q), transverse=cert, branches=points))
    return dict(crossings=results, stabilizers=stabilizers(), line_groups=regular_lines(rows),
                evaluation=evaluation(section(rows[25, 18])))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    doc = compute()
    payload = json.dumps(doc, indent=2, sort_keys=True)+"\n"
    if args.write:
        DEST.write_text(payload)
    assert DEST.read_text() == payload
    print("Three transverse ideals, four orbit identifications and two full stabilizers verified.")
