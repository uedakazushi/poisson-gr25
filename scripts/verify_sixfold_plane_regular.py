#!/usr/bin/env python3
"""Regular projective one-parameter subgroups and the thirty isolated lifts.
All ranks, brackets, and character relations are checked in characteristic zero.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
from pathlib import Path
import json

import sympy as S
from sympy.matrices.normalforms import smith_normal_decomp
from verify_sixfold_plane_rigid import C, P, rank, kernel, square_matrix
from verify_sixfold_torus_multiroot import null

DEST = C.DEST.with_name("sixfold_plane_regular.json")
DUP = [[2, 9], [4, 10], [5, 12]]
CURVES = (1, 13, 17, 19, 29)
OBSTRUCTED = (5, 7, 12, 26)


def det(a, b, c):
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def enumerate_spaces():
    e = [[int(i > j) for j in range(4)] for i in range(5)]
    V = defaultdict(list)
    for v, (x, y) in zip(P.B, P.gpairs):
        a, b = P.labels[x]
        c, d = P.labels[y]
        V[tuple(e[a][j] - e[b][j] + e[c][j] - e[d][j] for j in range(4))].append(v)
    mult = {k: rank(list(map(P.sparse_column, v))) for k, v in V.items() if max(k) > 0}
    assert len(V) == 111 and Counter(mult.values()) == {1: 40, 2: 20, 6: 10}
    Q = {}
    for v, a, b, c in combinations(sorted(mult), 4):
        p, q, r, s = [(a[i] - v[i], b[i] - v[i], c[i] - v[i]) for i in range(4)]
        z = (det(q, r, s), -det(p, r, s), det(p, q, s), -det(p, q, r))
        if min(z) > 0:
            pass
        elif max(z) < 0:
            z = tuple(-x for x in z)
        else:
            continue
        g = gcd(*z)
        z = tuple(u // g for u in z)
        l = sum(a * b for a, b in zip(v, z))
        if l > 0:
            Q[z, l] = None
    for z, l in Q:
        u = {w: d for w, d in mult.items() if sum(a * b for a, b in zip(w, z)) == l}
        Q[z, l] = (len(u), sum(u.values()))
    return Q


def wtmat(h):
    W = defaultdict(list)
    G = defaultdict(list)
    for j, (a, b) in enumerate(P.labels):
        G[h[a] - h[b]].append(P.vectors[j])
    for l, (u, v) in enumerate(P.gpairs):
        a, b = P.labels[u]
        c, d = P.labels[v]
        W[h[a] - h[b] + h[c] - h[d]].append(P.B[l])
    return W, G


def weights(q):
    a = S.eye(5)
    w = [a[i, :] - a[j, :] for i in range(2, 5) for j in range(2)]
    D = []
    V = []
    for (i, j), f in zip(P.pairs, q):
        for m, c in sorted(f.items()):
            D.append(w[i] + w[j] - sum((x * b for x, b in zip(m, w)), S.zeros(1, 5)))
            V.append(S.Rational(c))
    return S.Matrix.vstack(*D)[:, :4], V


def sgn(q):
    D, V = weights(q)
    W, U, A = smith_normal_decomp(D, domain=S.ZZ)
    assert U * D * A == W
    assert abs(U.to_DM().det()) == abs(A.det()) == 1
    assert all(not W[i, j] for i in range(W.rows) for j in range(4) if i != j)
    inv = [abs(W[i, i]) for i in range(4)]
    m = sum(x != 0 for x in inv)
    rst = [S.prod(x**y for x, y in zip(V, U.row(i))) for i in range(m, len(V))]
    return inv, rst


def ordered(q, h):
    h = list(h)
    pi = [sorted(h).index(i) for i in h]
    sel = []
    for l, (u, v) in enumerate(P.gpairs):
        a, b = P.labels[u]
        c, d = P.labels[v]
        if h[a] - h[b] + h[c] - h[d] == 1:
            sel.append(l)
    k = kernel([P.sparse_column(P.B[l]) for l in sel] + [P.sparse_column(q)])
    z = next(r / r[-1] for r in k if r[-1])

    def V(u):
        a, b = P.labels[u]
        r = P.vf(pi[a], pi[b])
        if a == b:
            r = [P.add(x, y, -1) for x, y in zip(r, P.vf(pi[4], pi[4]))]
        return r

    return C.combine(
        [
            (-c, P.wedge(V(i), V(j)))
            for c, l in zip(z, sel)
            for i, j in [P.gpairs[l]]
            if c
        ]
    )


def grading(q):
    v = S.Matrix(S.symbols("h:4") + (0,))
    w = [v[i] - v[j] for i in range(2, 5) for j in range(2)]
    X = list(
        {
            w[i] + w[j] - sum(a * b for a, b in zip(w, m)) - 1
            for (i, j), p in zip(P.pairs, q)
            for m in p
        }
    )
    r = S.solve(X, list(v[:4, 0]), dict=True)[0]
    return v.xreplace(r).subs({S.Symbol("h0"): 100})


INDEX = [
    (23, 2, "1/3 5/3"),
    (23, 7, "3 7"),
    (23, 8, "1 3"),
    (23, 9, "3"),
    (23, 25, "0"),
    (32, 1, "5/7"),
    (32, 4, "7/5"),
    (32, 10, "-1 1/2"),
    (32, 22, "-1/7"),
    (32, 23, "-1"),
    (33, 10, "-7 -5"),
    (36, 9, "-1/9 1/9"),
    (37, 16, "2/3 1"),
    (38, 5, "0"),
    (38, 11, "-1/3"),
    (38, 13, "-3/7 -1/7"),
    (38, 15, "-3/5"),
    (38, 24, "0"),
    (39, 7, "-5 -1"),
    (39, 15, "-3/7 -1/7"),
]


def reps():
    source = {
        tuple(d["key"]): d
        for d in json.loads(C.DEST.read_text())["rows"]
        if d["maximal"] and "parameter" not in d["fiber"]
    }
    assert len(source) == 30
    assert {
        key
        for key, d in source.items()
        if d["fiber"]["ideal"] not in (["1"], [], ["z0*z1 - z1/5"])
    } == {(n, k) for n, k, v in INDEX}
    i = 0
    for n, k, values in INDEX:
        d = source[n, k]
        y = {int(j): S.Rational(c) for j, c in d["row"].items()}
        basis = C.action_matrix(y).nullspace()
        assert C.encode_basis(basis) == d["fiber"]["basis"]
        z, w = S.symbols("z0 z1")
        roots = list(map(S.Rational, values.split()))
        if (n, k) == (23, 9):
            assert d["fiber"]["ideal"] == [
                "z0**2 - 2*z0 - 3",
                "z0*z1 + z1",
            ] and roots == [3]
        else:
            target = [S.prod(z - u for u in roots)] + ([w] if len(basis) == 2 else [])
            assert list(map(S.sympify, d["fiber"]["ideal"])) == list(
                map(S.expand, target)
            )
        for u in roots:
            q = C.combine(
                [(c, C.euler(j)) for j, c in y.items()]
                + list(zip(u * basis[0], C.KERNEL))
            )
            den = S.ilcm(1, *[S.Rational(v).q for c in q for v in c.values()])
            q = [{m: int(den * v) for m, v in c.items()} for c in q]
            assert not any(P.linearized(q, q))
            i += 1
            yield i, (n, k), u, int(den), q
    assert i == 30


def bracket(p, q):
    return P.sparse_column(P.linearized(p, q))


def column(p):
    return P.sparse_column(p)


def encode(q):
    assert all(int(v) == v for v in column(q).values())
    return [
        [i, "".join(map(str, m)), int(v)] for (i, m), v in sorted(column(q).items())
    ]


def wt_check(h, q):
    D, V = weights(q)
    assert D * h[:4, :] == S.ones(len(V), 1)


def jacobi(i, q, h):
    W, G = wtmat(h)
    stats = []
    B = None
    r = None
    for w, F in sorted(W.items()):
        D = [bracket(q, v) for v in F]
        g = [P.lie_derivative(y, q) for y in G[w - 1]]
        d = rank(list(map(column, F)))
        j = rank(D)
        o = rank(list(map(column, g)))
        if d - j > o:
            assert B is None and d - j == o + 1
            B = next(b for b in null(F, D) if rank(list(map(column, g + [b]))) == o + 1)
            assert not bracket(q, B) and rank(list(map(column, F + [B]))) == d
            r = w
        stats.append([str(w), d, j, o])
    assert sum(a[1] for a in stats) == 252
    orbit = sum(a[3] for a in stats)
    assert orbit == (22 if i == 17 else 23)
    data = dict(blocks=stats, orbit=orbit, tangent=sum(a[1] - a[2] for a in stats))
    if i in OBSTRUCTED:
        assert r == 0
        D = [bracket(q, v) for v in W[-1]]
        delta = rank(D + [bracket(B, B)]) - rank(D)
        assert delta == 1
        data["obstruction"] = [rank(D), rank(D) + delta]
        data["normal"] = encode(B)
        return data, None
    if i not in CURVES:
        assert B is None
        return data, None
    assert r == 1
    a, z = {
        1: (90, [1, 0, -2, 0]),
        13: (5, [-2, -3, 4, 0]),
        19: (2, [-5, 0, 0, 0]),
    }.get(i, (1, [0] * 4))
    g = [P.lie_derivative(u, q) for u in P.vectors[-4:]]
    b = C.combine([(a, B)] + list(zip(z, g)))
    m = gcd(*map(int, column(b).values()))
    b = [{k: int(v) // m for k, v in p.items()} for p in b]
    wt_check(h, b)
    assert not bracket(q, b) and not bracket(b, b)
    assert rank(list(map(column, g + [b]))) == len(G[0]) - (i == 17) + 1
    assert rank(list(map(column, W[1] + [b]))) == rank(list(map(column, W[1])))
    data["line"] = encode(b)
    return data, b


def symmetry(i, q, b):
    g = [column(P.lie_derivative(y, q)) for y in P.vectors]
    K = kernel(g)
    assert len(K) == 1 + (i == 17)
    if i != 17:
        N = square_matrix(K[0])
        assert N**5 == S.zeros(5)
        if i <= 14:
            h = grading(q)
            assert S.diag(*h) * N - N * S.diag(*h) == N
    out = [[list(v), str(c)] for k in K for v, c in zip(P.labels, k) if c]
    if b:
        t = S.Symbol("t")
        M = {
            1: [(3, 1, 1), (4, 0, 1)],
            13: [(2, 1, 1), (3, 0, 1)],
            17: [(2, 4, 9), (4, 1, 7)],
            19: [(1, 0, 3 * t - 1), (3, 4, t + 1), (4, 1, t - 1)],
            29: [(1, 0, t - 7), (3, 4, 7), (4, 1, 1)],
        }[i]
        V = [
            P.linear_combination([v for _, _, v in M], c)
            for c in zip(*(P.vf(j, k) for j, k, v in M))
        ]
        q1 = P.badd(q, b, t)
        assert not any(S.expand(c) for c in column(P.lie_derivative(V, q1)).values())
        if i == 17:
            assert not any(
                S.expand(c) for c in column(P.lie_derivative(P.vf(0, 0), q1)).values()
            )
    return out


def rank_check(q, b):
    # A nonzero four-row principal Pfaffian at the central point.
    def pf4(i, j, k, l):
        def term(a, b, c, d):
            return P.mul(P.entry(q, a, b), P.entry(q, c, d))

        return P.add(P.add(term(i, j, k, l), term(i, k, j, l), -1), term(i, l, j, k))

    assert any(pf4(*r) for r in combinations(range(6), 4))
    t = S.Symbol("t")
    p = P.badd(q, b, t) if b else q
    pf = {m: S.factor(v) for m, v in P.bivector_pfaffian(p).items() if S.expand(v)}
    return [[list(m), str(v)] for m, v in sorted(pf.items())]


def profile(i, p, v, seen, stats):
    # Work in the common ordered basis. Generic and exceptional supports
    # are obtained from the zeroes of all homogeneous linear coefficients.
    a = column(p)
    b = column(v) if v else {}
    support = sorted(set(a) | set(b))
    V = [(a.get(key, 0), b.get(key, 0)) for key in support]
    params = [0]
    if v:
        params = ["generic", "infty"] + sorted(
            set(-S.Rational(x) / y for x, y in V if y)
        )
        c = P.badd(p, v, 1009)
        assert sorted(column(c)) == support
        M, _ = weights(c)
        j, k = next(
            (j, k)
            for j, k in combinations(range(len(V)), 2)
            if M.row(j) == M.row(k) and V[j][0] * V[k][1] != V[j][1] * V[k][0]
        )
        stats["ratio"] = [[j, k], list(map(str, V[j])), list(map(str, V[k]))]
    strata = []
    for t in params:
        if t == "infty":
            q = v
        elif t == "generic":
            q = c
        else:
            q = P.badd(p, v, t) if v else p
        D = weights(q)[0]
        K = D.nullspace()
        tuples = [tuple(r[j] for r in K) for j in range(4)] + [(0,) * len(K)]
        mult = sorted(Counter(tuples).values(), reverse=True)
        expected = {
            (1, "infty"): [1, 1, 1, 1, 1],
            (19, S.Rational(1, 3)): [3, 2],
            (19, 1): [2, 2, 1],
            (17, "infty"): [3, 1, 1],
            (29, "infty"): [2, 1, 1, 1],
        }.get((i, t), [4, 1] if i == 17 else [5])
        assert mult == expected
        assert len(K) == (2 if t == "infty" and i in [17, 29] else int(expected != [5]))
        code = tuple(sorted(column(q)))
        if not K:
            seen[code].add(i)
        strata.append(
            [str(t), mult, [j for j, k in enumerate(support) if k not in code]]
        )
    if v:
        stats["strata"] = strata


def compute():
    planes = enumerate_spaces()
    assert (
        len(planes) == 2370
        and max(n for n, d in planes.values()) == 10
        and max(d for n, d in planes.values()) == 32
    )
    assert max(sum(z) for z, l in planes) == 23 and max(l for z, l in planes) == 15
    assert Counter(n for n, d in planes.values()) == dict(
        zip(range(4, 11), [1453, 589, 227, 64, 25, 8, 4])
    )
    rows = []
    collisions = defaultdict(list)
    seen = defaultdict(set)
    supports = {}
    for i, key, u, den, q in reps():
        h = grading(q)
        wt_check(h, q)
        assert len(set(h)) == 5
        levels = sorted(h)
        d = S.ilcm(*[e.q for e in levels])
        gaps = tuple(int((y - x) * d) for x, y in zip(levels, levels[1:]))
        if i != 17:
            assert (gaps, d) in planes
            assert gaps == ((2, 1, 1, 1) if i in [15, 16, 18] else (1, 1, 1, 1))
        else:
            assert list(h) == [100, -1, 1, 2, 0]
        assert d == (3 if i <= 14 else 1)
        p = ordered(q, h)
        inv, rst = sgn(p)
        assert inv == [1, 1, 1, 0 if i == 17 else d]
        code = tuple(sorted(column(p)))
        collisions[gaps, d, code, tuple(rst)].append(i)
        stats, b = jacobi(i, q, h)
        v = ordered(b, h) if b else None
        profile(i, p, v, seen, stats)
        pf = rank_check(q, b)
        if b:
            support = set(code) | set(column(v))
            supports[i] = support
            assert (weights(q)[0].col_join(weights(b)[0])).rank() == (
                3 if i == 17 else 4
            )
            stats["generic_support"] = [
                [j, "".join(map(str, m))] for j, m in sorted(support)
            ]
        rows.append(
            dict(
                index=i,
                plane=list(key),
                u=str(u),
                denominator=den,
                diagram=[str(x) for x in h],
                sorted_coordinates=encode(p),
                smith=list(map(int, inv)),
                invariants=list(map(str, rst)),
                stabilizer=symmetry(i, q, b),
                pfaffian=pf,
                generic_rank=6 if pf else 4,
                **stats
            )
        )
    assert [g for g in collisions.values() if len(g) > 1] == DUP
    assert sorted(sorted(s) for s in seen.values() if len(s) > 1) == DUP
    assert supports[1] != supports[13] and supports[19] != supports[29]
    return dict(
        candidates=[[*z, l, n, m] for (z, l), (n, m) in sorted(planes.items())],
        duplicates=DUP,
        rows=rows,
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--certificate", type=Path, default=DEST)
    args = ap.parse_args()
    assert __debug__
    payload = json.dumps(compute(), sort_keys=True, separators=(",", ":")) + "\n"
    if args.write:
        args.certificate.write_text(payload)
    assert args.certificate.read_text() == payload
    print("PASS", args.certificate.name)
