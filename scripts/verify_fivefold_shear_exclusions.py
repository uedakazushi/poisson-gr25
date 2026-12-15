#!/usr/bin/env python3
"""Graph, rank, arc and transverse-length certificates for the seven shear lines."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations, combinations_with_replacement as cwr
import subprocess
import json
import sympy as S
import verify_fivefold_mixed_exclusions as A
from verify_fivefold_nonvertical_e5 import (
    E,
    F,
    V,
    P,
    bracket,
    orbit,
    col,
    evaluate,
    pfaffian,
    ranks,
)
from verify_fivefold_quintic_local import span, L
from verify_fivefold_projective_roots import SHEAR, WITNESS
from verify_fivefold_b_orbits import ROOTS, column

DEST = A.DEST.with_name("fivefold_shear_exclusions.json")
X = A.C.x
MAXIMAL = {(3, 8), (3, 15), (6, 12), (7, 7)}
# case, piece: free variables; values of the nonzero dependent variables; arc supports
CHARTS = """

3,1;28,30,41;8=x41**2*(x28+2*x30)/(8*x28**2),10=x41*(3*x28+2*x30)/(4*x28),13=-x41/2,15=-x41*(x28+x30)/(2*x28),17=-2*x28-x30,23=x41*(x28-2*x30)/(4*x28),25=-x28/2-x30,32=2*x28*(x28+x30)/x41;6,11
3,2;8,23,41,56;10=-x23+2*x41-x56,13=-x41/2+x56/2,15=x23-2*x41+2*x56,17=(-x23+x41)*(x23-3*x41+3*x56)/x8,25=(-x23+x41)*(x23-x41+x56)/x8,28=(-x23+x41)*(x41-x56)/(2*x8),30=(x23-x41)*(x23-x41+2*x56)/x8,32=-(x23-x41)**2*(x23-2*x41+3*x56)/x8**2,61=-x56*(x23-x41)/x8;43,45,52,54,73,77,82,93,95,102
3,3;8,23,41,56;10=-x23+7*x41/4-x56/4,13=-x41/2+x56/2,15=x23-3*x41/2+x56/2,17=(-x23+x41)*(4*x23-9*x41+3*x56)/(4*x8),25=(-x23+x41)*(4*x23-3*x41+x56)/(4*x8),28=(-x23+x41)*(x41-x56)/(2*x8),30=(x23-x41)*(2*x23-x41+x56)/(2*x8),32=-(x23-x41)**2*(4*x23-5*x41+3*x56)/(4*x8**2),61=-x56*(x23-x41)/x8;19,52,62,73,75,77,82,95/79,84
3,4;17,30,32,61;25=-x30/2,28=-x30/2;14
3,5;28,30,32,61;17=-2*x28-x61,25=x28;48
3,6;25,30,32,61;17=x30-x61,28=-x30/2;48
3,7;28,30,32,61;17=x30-x61,25=-x30/2;48
3,8;8,10,15,23,56;13=-x56,17=(x10*x15-5*x10*x56-5*x15*x56+7*x56**2)/x8,25=(x10*x23-x10*x56+x15*x56-2*x23*x56+3*x56**2)/x8,28=x56*(2*x10+x15-3*x56)/x8,30=(-4*x10*x56+x15*x23-5*x15*x56+x23*x56+3*x56**2)/x8,32=(x10-2*x56)*(x15+x56)*(x23-3*x56)/x8**2,41=3*x56,61=x56*(2*x10+x15-3*x56)/x8;
3,9;28,30,41;10=-x41,13=x41,15=-x41,17=-2*x28-x30,23=-x41,25=x28+x30/2,32=x30*(x28+x30)/(2*x41);26
3,10;23,28,41;10=x23,13=-x23,15=-x23**2/x41,17=-x28*(x23+x41)/x41,30=x28*(x23-x41)/x41,32=x28**2/x41;26
3,11;23,28,30,61;10=x23*(x28+x61)/(x28-x30),13=-x23*x28/(x28-x30),15=-x23*x28/(x28-x30),17=-2*x28-x61,25=-x30-x61,32=(x28-x30)*(x28+x30+x61)/x23,41=x23*(x28+2*x61)/(x28-x30),56=x23*x61/(x28-x30);55,86,88,99,104,106,108,119
3,12;30,32,56,61;10=-x56*(x30-2*x61)/(2*x61),13=x30*x56/(2*x61),15=x30*x56/(2*x61),17=x30-x61,23=-3*x30*x56/(2*x61),25=-x30-x61,28=-x30/2,41=-x56*(x30-4*x61)/(2*x61);55,86,88,99,104,106,108,119
3,13;17,32,41,56,61;10=x41-x56,13=-x56,15=-x41+2*x56,23=x41,25=x61,28=x61,30=-2*x61;1
3,14;13,17,28,61;10=x13*(x17-x61)/(2*x28),15=-x13*(x17+x61)/(2*x28),23=x13*(x17-3*x61)/(2*x28),25=x61,30=-2*x61,32=x28*(x17+3*x61)/(2*x13),41=x13*(x17-3*x61)/(2*x28),56=-x13*x61/x28;55,86,88,99,104,106,119
3,15;28,30,41,56;10=x41-x56,13=-x41/3,15=-x41+2*x56,17=(-6*x28*x41+3*x28*x56-x30*x41)/x41,23=x41,25=-x30/2,32=(6*x28+3*x30)*(3*x28*x41-3*x28*x56+x30*x41)/(2*x41*(x41-3*x56)),61=3*x28*x56/x41;
3,16;15,28,30,56;10=-x15*(2*x28-x30)/(2*x28),13=x15,17=-2*x28+x30/2,23=-x15*(x28-x30)/x28,25=-x30/2,32=-x28*(2*x28+x30)/(2*x15),41=-x15*(x28-x30)/x28,61=-x28*x56/x15;62,64,93,102/55,86,88,99,104,106,119
3,17;32,41,56,61;10=3*x41/5+x56/5,13=-x41/5-2*x56/5,15=-x41/5-2*x56/5,17=-x61*(4*x41+3*x56)/(5*x56),23=x41,25=x61*(2*x41-x56)/(5*x56),28=x61*(x41+2*x56)/(5*x56),30=-2*x61*(2*x41-x56)/(5*x56);62,64,93,102/55,86,88,99,104,106,119
3,18;17,30,41,56,61;10=x41/2+x56/2,13=-x56,15=-x56,23=x41,25=-x30/2,28=x61,32=(x30+2*x61)*(x17-x30+x61)/(x41-3*x56);1
6,1;10;;5
6,2;11,13,15;18=-x13*x15/x11;0
6,3;11,15,56;13=-x15,18=x15**2/x11,21=-x11*x56/x15,23=x56,58=-x15*x56/x11;0
6,4;11,15,23;10=x23,13=-x23,21=-x11*x23/(x15+x23),41=-x23**2/x15;26
6,5;11,13,21,41;10=(2*x11*x41-x13*x21+x21*x41)/(x11+2*x21),15=(-3*x11*x41+2*x13*x21)/(x11+2*x21),23=x41,56=(-x11*x41+x13*x21+x21*x41)/(x11+2*x21);48,51,53,55,83,86,88,94,99,101,104,119
6,6;11,21,41,56;10=-2*x56,13=x41+4*x56,15=x41+4*x56,23=x41;14,19,27,42,45,47,52,62,77,93/48,51,53,55,83,86,88,94,99,101,104,119/105,123
6,7;15,21,41,56;10=-x15/2+x41/2,13=x15,23=x41;14,19,42,45,47,52,77/48,51,53,55,83,86,88,94,99,101,104,119
6,8;21,23,41,56;10=x41-x56,13=-x41+2*x56,15=-x41+2*x56;48,51,53,55,83,86,88,94,99,101,104,119
6,9;21,23,41,56;10=2*x41,13=-3*x41,15=-3*x41,58=(x23-x41)*(x41+x56)/x21;14,19,27,42,47,52,62,77,82,91/101
6,10;21,41,56;11=-x21,13=-x56,15=x56,18=-x56**2/x21,23=x56,58=x56**2/x21,76=x41*x56/x21;0
6,11;11,21,56;10=-2*x56*(x11+x21)/x11,13=x56*(x11+2*x21)/x11,15=x56*(3*x11+2*x21)/x11,18=x56**2/x11,23=-x21*x56/x11,41=-2*x21*x56/x11,58=-x56**2/x11,76=-2*x56**2/x11;48,51,53,55,83,86,88,90,94,99,119
6,12;11,15,21,41;10=-x15/2+x41/2,13=x15/2-3*x41/2,18=(x15+3*x41)**2/(16*x11),23=x41,56=(x11*x15-x11*x41-x15*x21-3*x21*x41)/(4*x11),58=-(x15+3*x41)**2/(16*x11),76=-(x15+3*x41)**2/(16*x11);
6,13;21,41,56,76;10=x41-x56,11=-x21,13=-2*x41+x56,15=-x41+2*x56,18=-x76,23=x41,58=x76;14,19,27,42,47,62,77,82,91/53,83,101
7,1;24,28,30,57;3=2*x24,16=2*x24-x57,17=x30*(2*x24-x57)/(2*x24),25=-x28+x30,29=-(2*x28-3*x30)*(2*x28+x30)/(16*x24),61=x30*x57/(2*x24);94,51,45,76,58,18,93,101,53/78,116,118,121
7,2;25,29,30,61;17=x30-x61,28=-x30/2;48
7,3;28,29,30,61;17=x30-x61,25=-x30/2;48
7,4;28,29,30,61;17=-2*x28-x61,25=x28;48
7,5;17,29,30,61;25=-x30/2,28=-x30/2;14
7,6;3,24,28,57;16=2*x24-x57,17=x28*(2*x24-x57)/x24,25=x28,29=x28**2/x24,30=x28*x3/x24,61=x28*x57/x24;19,53,62,101/85,116,118,121,122
7,7;24,28,30,57;3=-2*x24/3,16=2*x24-x57,17=-3*x30*(2*x24-x57)/(2*x24),25=x28,29=(2*x28+x30)*(6*x28-9*x30)/(16*x24),61=-3*x30*x57/(2*x24);
7,8;24,29,30,57,61;3=-2*x24,16=2*x24-x57,17=-x30-x61,25=-x30/2,28=-x30/2;2
7,9;24,25,28,57,61;16=-x57,17=-x61,29=x25*x28/x24;2
7,10;24,28,30,57,61;16=-x57,17=-x30-x61,25=x28,29=(2*x28-x30)*(2*x28+x30)/(4*x24);2
7,11;16,17,24,57;25=x17*x24/x16,28=x17*x24/x16,29=x17**2*x24/x16**2,61=x17*x57/x16;9,10,13,14
7,12;24,28,29,57;16=-2*x24-x57,17=-x28*(2*x24+x57)/x24,25=x28,61=x28*x57/x24;41,42,47,48
10,1;2,16,24,57,76;;0
10,2;2,3,16,24,58;18=x58,57=(-x16*x3+2*x2*x58+2*x24*x3)/x3,76=-x58*(x2*x58+2*x24*x3)/x3**2,78=-x58**2/x3;0
10,3;2,3,16,18,57,76;58=(x16*x3-x18*x2+x3*x57)/x2,78=x3*x76/x2;0
34,1;1,3,16,22,57;24=(x1*x16+2*x1*x57-x22*x3)/x1,59=x3*(x1*x16+3*x1*x57-2*x22*x3)/x1**2;7
34,2;16,22,24,57,59;;7
78,1;0,1,22,26;;4
105,1;1,7,22;;0
"""


def charts():
    for line in CHARTS.split():
        key, free, terms, arcs = line.split(";")
        point = {int(i): X[int(i)] for i in free.split(",")}
        for item in terms.split(",") if terms else []:
            i, c = item.split("=")
            point[int(i)] = S.sympify(c)
        yield tuple(map(int, key.split(","))), dict(sorted(point.items())), [
            list(map(int, v.split(","))) for v in arcs.split("/") if v
        ]


def string(f):
    return str(f).replace("**", "^")


def cover(n, I, ps):
    names = ",".join("x" + str(i) for i in I)
    eq = ",".join(string(f) for f in A.C.L.jacobi(I)) or "0"
    lines = [
        f"ring r{n}=0,({names},u),dp;",
        f"ideal J=std(ideal({eq}));",
        "ideal K=1;",
        "int k;",
    ]
    for j, p in enumerate(ps):
        G = [S.cancel(X[i] - p.get(i, 0)).as_numer_denom() for i in I]
        Eqs = ",".join(string(S.expand(h)) for h, dv in G if h)
        den = S.prod(sorted(set(dv for h, dv in G), key=str))
        Pj = f"P{j}"
        lines.extend(
            [
                (
                    f"ideal {Pj}=std(eliminate(ideal({Eqs},u*({string(den)})-1),u));"
                    if Eqs
                    else f"ideal {Pj}=std(ideal(0));"
                ),
                f'if(size(reduce(J,{Pj}))>0){{"FAIL";}}',
                f'if(dim({Pj})!={1+sum(v==X[i] for i,v in p.items())}){{"FAIL";}}',
                f"K=intersect(K,{Pj});",
            ]
        )
    for i, j in combinations(range(len(ps)), 2):
        lines.append(
            f'if(size(reduce(P{i},P{j}))==0||size(reduce(P{j},P{i}))==0){{"FAIL";}}'
        )
    lines.extend(
        [
            "K=std(K);",
            'for(k=1;k<=size(K);k++){if(reduce(reduce(reduce(K[k],J)^2,J)^2,J)!=0){"FAIL";}}',
            f'"DONE{n}";',
        ]
    )
    return "\n".join(lines)


def verify_cover():
    lines = A.C.lines()
    cases = sorted(set(SHEAR) & set(WITNESS))
    assert {n for (n, k), p, s in charts()} == set(cases)
    cmd = []
    for n in cases:
        ps = [p for (m, j), p, s in charts() if m == n]
        I = lines[n][1]
        assert all(
            set(p) <= set(I)
            and set().union(*(v.free_symbols for v in p.values()))
            == {X[i] for i, v in p.items() if X[i] == v}
            for p in ps
        )
        cmd.append(cover(n, I, ps))
    result = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(cmd) + "\nquit;\n",
        capture_output=True,
        text=True,
        check=True,
    )
    log = result.stdout + result.stderr
    assert log.count("DONE") == len(cases) and not any(
        v in log for v in ("FAIL", "?", "error", "ERROR", "halt")
    ), log[:1200]


def normalize(p):
    ts = [i for i, v in p.items() if v == X[i]]
    for i, j in combinations(ts, 2):
        if A.C.W[i] != A.C.W[j]:
            sub = {X[i]: 1, X[j]: 1}
            point = {l: S.cancel(v.subs(sub)) for l, v in p.items()}
            if not all(z and not z.has(S.zoo, S.nan) for z in point.values()):
                continue
            return point, [i, j]
    return p, []


def rank(p, arc):
    cols = [{} for _ in range(15)]
    for i, v in p.items():
        for c, w in zip(cols, A.action(i)):
            A.add(c, w, v)
    for x in sorted(set().union(*(v.free_symbols for v in p.values())), key=str):
        cols.append(A.vector({i: z.diff(x) for i, z in p.items()}))
    if arc:
        cols.append(A.vector(arc))
    rr = dict.fromkeys(r for c in cols for r in c)
    ids = dict(zip(rr, range(len(rr))))
    mat = S.SparseMatrix(
        len(rr),
        len(cols),
        {(ids[i], j): S.cancel(v) for j, c in enumerate(cols) for i, v in c.items()},
    )
    return [
        mat[:, :k].to_DM().rank() for k in [15, len(cols) - int(bool(arc)), len(cols)]
    ]


def section(key, p):
    assign = {
        (3, 3): {8: 1, 23: 1, 41: 1},
        (3, 8): {8: 1, 10: 0, 56: 1},
        (3, 15): {41: 1, 28: 0, 30: 1},
        (6, 12): {41: 1, 15: 0, 11: 1},
        (7, 1): {24: 1, 30: 0, 28: 1},
        (7, 7): {24: 1, 30: 0, 28: 1},
    }
    if key not in assign:
        return normalize(p)[0]
    sub = {X[i]: c for i, c in assign[key].items()}
    for i in sub:
        assert p[X.index(i)] == i
    assert all(v.as_numer_denom()[1].subs(sub) != 0 for v in p.values())
    return {i: y for i, v in p.items() if (y := S.cancel(v.subs(sub)))}


def co(row):
    return V.combine(row, E)


def get(p, xs):
    return co({i: F(str(v.subs(xs))) for i, v in p.items() if v.subs(xs)})


def verify_family():
    doc = []
    for key, p, supp in charts():
        h = section(key, p)
        assert bool(supp) == (key not in MAXIMAL)
        a, b, c = A.arc(99, 0, h, supp) if supp else ({}, {}, {})
        g, d, m = rank(h, a)
        assert m == d + int(bool(supp))
        # The full graph has the same orbit saturation as this section.
        if key in {(3, 3), (3, 8), (3, 15), (6, 12), (7, 1), (7, 7)}:
            assert rank(normalize(p)[0], {})[1] == d
        doc.append(
            dict(
                case=key[0],
                piece=key[1],
                graph=A.encode(p),
                section=A.encode(h),
                orbit=g,
                dimension=d,
                arc=[A.encode(x) for x in (a, b, c)],
            )
        )
    assert len(doc) == 50
    return doc


from verify_intrinsic_orbit_action import lie_action as Zaction


def jet_rank(equations, k, m):
    pivots = {}

    def insert(row):
        while row:
            j = min(row, key=lambda t: (len(t), t))
            if j not in pivots:
                pivots[j] = {u: v / row[j] for u, v in row.items()}
                return True
            L.accumulate(row, pivots[j], -row[j])
        return False

    independent = [row for row in equations.values() if insert(row.copy())]
    for i in range(1, k - 1):
        for w in cwr(range(m), i):
            for h in independent:
                insert(
                    {tuple(sorted(a + w)): c for a, c in h.items() if len(a) + i <= k}
                )
    from math import comb

    return comb(k + m, m) - len(pivots)


def jets(D, vs):
    m = len(vs)
    result = [1 + m]
    tab = {1: {(i,): v for i, v in enumerate(vs)}}
    equations = defaultdict(dict)
    for k in range(2, 5):
        ts = defaultdict(dict)
        for i in range(1, k // 2 + 1):
            for u, v in tab[i].items():
                for w, h in tab[k - i].items():
                    if i * 2 == k and w < u:
                        continue
                    L.accumulate(
                        ts[tuple(sorted(u + w))],
                        bracket(v, h),
                        F(-1, 2) if u == w else F(-1),
                    )
        tab[k] = {}
        for mon, vals in ts.items():
            rem, y = D.solve(vals)
            if y:
                tab[k][mon] = co(y)
            for a, c in rem.items():
                equations[a][mon] = c
        result.append(jet_rank(equations, k, m))
    return result


def maximal(key, p):
    ts = sorted(set().union(*(v.free_symbols for v in p.values())), key=str)
    xs = dict(zip(ts, [137, 173]))
    if key == (7, 7):
        xs = {ts[0]: 5}
    q = get(p, xs)
    ds = [get({i: v.diff(x) for i, v in p.items()}, xs) for x in ts]
    G = orbit(q)
    TT = G + [col(v) for v in ds]
    J = [bracket(q, e) for e in E]
    D = span(J)
    T = span(TT)
    ev = ranks(evaluate(TT))
    r = 15 if key == (3, 8) else 14
    m = {(3, 8): 1, (3, 15): 1, (6, 12): 0, (7, 7): 7}[key]
    assert len(span(G)) == 13 and len(T) == r and len(D) + r + m == 126
    assert ev["rank"] == (8 if key == (7, 7) else 10)
    us = []
    for rel in D.relations:
        if T.add(col(co(rel)), len(T) + 30)[0]:
            us.append(rel)
    assert len(us) == m
    t = column(p)
    if key[0] == 3:
        H = S.diag(-4, 6, -4, 6, -4)
        N = ROOTS[9] + ((X[15] - 3) * ROOTS[3] if key[1] == 8 else S.zeros(5))
    elif key[0] == 6:
        H = S.diag(6, -4, -4, -4, 6)
        N = ROOTS[9]
    else:
        H = S.diag(0, 1, 0, 0, -1)
        N = ROOTS[7]
    assert H * N == N * H and N**2 == S.zeros(5)
    for Z in [H, N]:
        assert not (Zaction(5, Z) * t).applyfunc(S.cancel).todok()
    result = dict(
        point={str(i): str(x) for i, x in xs.items()},
        orbit=ranks(G),
        family=ranks(TT),
        jacobi=ranks(J),
        evaluation=ev,
    )
    if m == 1:
        support = list(us[0])
        y = A.solve(p, support, {max(support): 1}, {})
        assert not A.pair(p, y)
        v = co(us[0])
        assert D.solve(bracket(v, v))[0]
        result.update(normal=A.encode(y))
    if m == 7:
        result["jets"] = jets(D, list(map(co, us)))
    return result


from flint import fmpq_poly as Poly

ONE = Poly([1])


def primitive(*cols):
    p = None
    for vec in cols:
        for x in vec.values():
            p = x if p is None else p.gcd(x)
            if p.degree() == 0:
                break
    if p:
        for vec in cols:
            for i in vec:
                vec[i] = vec[i] // p
        c = next(x for vec in cols for x in vec.values())
        d = c[c.degree()]
        for vec in cols:
            for i in vec:
                vec[i] = vec[i] / d


def scale_sub(v, x, w, y):
    for i in v:
        v[i] *= x
    L.accumulate(v, w, -y)


class PolySpan:
    def __init__(self):
        self.pivots = {}
        self.relations = []

    def reduce(self, vec, lift):
        den = ONE
        for k, (old, pre) in sorted(self.pivots.items()):
            if k not in vec:
                continue
            v, u = vec[k], old[k]
            g = v.gcd(u)
            v, u = v // g, u // g
            scale_sub(vec, u, old, v)
            if lift is not None:
                scale_sub(lift, u, pre, v)
            den *= u
            denentry = {0: den}
            primitive(vec, lift or {}, denentry)
            den = denentry[0]
        return den

    def add(self, vec, j, lifting=False):
        vec = {i: ONE * v for i, v in vec.items() if v}
        lift = {j: ONE} if lifting else None
        self.reduce(vec, lift)
        if not vec:
            if lift is not None:
                primitive(lift)
                self.relations.append(lift)
            return False
        primitive(vec, lift or {})
        self.pivots[min(vec)] = vec, lift
        return True

    def __len__(self):
        return len(self.pivots)


def sparse_rank(columns):
    pivots = {}
    for c in columns:
        v = c.copy()
        while v:
            k = min(v)
            if k not in pivots:
                primitive(v)
                pivots[k] = v
                break
            row = pivots[k]
            a, b = v[k], row[k]
            g = a.gcd(b)
            scale_sub(v, b // g, row, a // g)
            primitive(v)
    return len(pivots)


def jet_low():
    y = Poly([0, 1])
    q = co(
        {
            3: ONE * F(-2, 3),
            16: 2 - y,
            24: ONE,
            25: ONE,
            28: ONE,
            29: ONE * F(3, 4),
            57: y,
        }
    )
    D = PolySpan()
    for j, e in enumerate(E):
        D.add(bracket(q, e), j, True)
    T = PolySpan()
    for c in orbit(q) + [col(P.badd(E[57], E[16], -1))]:
        T.add(c, None)
    assert len(T) == 14 and len(D) == 105
    vs = [co(row) for row in D.relations if T.add(col(co(row)), None)]
    assert len(vs) == 7
    two = {}
    denominators = ONE
    for i, j in cwr(range(7), 2):
        v = bracket(vs[i], vs[j])
        if i == j:
            v = {k: c / 2 for k, c in v.items()}
        pre = {}
        den = D.reduce(v, pre)
        denominators *= den // den.gcd(denominators)
        two[i, j] = (v, pre, den)
    aa = {
        key: {k: (denominators // den) * c for k, c in v.items()}
        for key, (v, _, den) in two.items()
    }
    assert sparse_rank(aa.values()) == 15
    bb = defaultdict(dict)
    for ij, (_, pre, den) in two.items():
        w = co({l: (denominators // den) * c for l, c in pre.items()})
        for k, v in enumerate(vs):
            L.accumulate(bb[tuple(sorted(ij + (k,)))], bracket(v, w), ONE)
    vectors = [{(0, k): v for k, v in c.items()} for c in aa.values()]
    for ijk, c in bb.items():
        den = D.reduce(c, None)
        column = {(0, k): v for k, v in c.items()}
        for i in set(ijk):
            ij = list(ijk)
            ij.remove(i)
            column.update({(i + 1, k): den * v for k, v in aa[tuple(ij)].items()})
        vectors.append(column)
    assert len(vectors) == 112 and sparse_rank(vectors) == 97
    return [8, 21, 23]


def verify():
    verify_cover()
    doc = verify_family()
    for key, p, supp in charts():
        if key not in MAXIMAL:
            continue
        row = next(row for row in doc if (row["case"], row["piece"]) == key)
        row["maximal"] = maximal(key, section(key, p))
        if key == (7, 7):
            assert row["maximal"]["jets"] == [8, 21, 23, 23]
            row["maximal"]["generic_jets"] = jet_low()
    return doc


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    doc = json.loads(json.dumps(verify()))
    if args.write:
        DEST.write_text(json.dumps(doc, indent=2) + "\n")
    else:
        assert doc == json.loads(DEST.read_text())
    print("PASS: 50 shear pieces, 46 transverse arcs, four maximal saturations.")
