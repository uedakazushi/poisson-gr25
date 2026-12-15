#!/usr/bin/env python3
"""Exact transverse polynomial arcs on mixed two-torus pieces of the fivefold.

For every row outside the list of maximal saturations, reconstruct the arc
from supports by solving linear systems. Work on a rational section for the
two independent torus weights, never only at an isolated test point.
"""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
import json

import sympy as S

import verify_fivefold_projective_lines as C
from verify_fivefold_nonvertical_e5 import E, col, bracket, orbit

DEST = C.DEST.with_name("fivefold_mixed_exclusions.json")
MAXIMAL = {
    (5, 1), (5, 2), (5, 5), (8, 0), (9, 1), (17, 0), (17, 1),
    (17, 5), (17, 6), (19, 0), (32, 6),
}

# j,k = first order support / optional second and third order supports.
SUPPORTS = """
5,0=44,49,74,81,92,112
5,3=19,39,45,46,52,62,77,82,93/44,49,74,81,92,112
5,4=19,39,45,52,62,77,82,93/44,49,74,81,92,112
5,6=32
5,16=3
9,0=19,45,52,62,77,82,93/69,89,100,107
9,4=45,52,77,82,93,95
9,9=16,24,57
11,0=68,78
11,1=49,74,81,92,112
11,7=57
11,8=59
11,10=24
12,0=19,35,45,52,62,67,77,82,93/69,89,100,107
12,1=19,35,45,52,62,67,77,82,93/69,89,100,107
12,2=19,45,52,62,67,77,82,93/69,89,107
12,3=11
12,4=11
12,5=19,35,45,52,62,77,82,93/69,89,100,107
14,3=44,74,81,92,112
16,1=36
17,2=19,45,52,62,68,77,93/55,86,88,99,104,119
17,3=0
17,4=19,39,45,46,52,62,77,93/50,55,86,88,99,104,113,119/122
17,10=0
17,12=0
18,3=0
20,0=19,35,45,52,62,67,77,93/55,86,88,99,104,119
20,1=19,35,45,52,62,67,77,93/55,86,88,99,104,119
20,5=26
20,6=26
20,7=0
20,8=26,36
20,11=14
21,0=21
21,5=48
23,0=50,103
23,1=50,103
23,2=25
23,3=103
23,4=103
23,5=103
25,1=78
26,3=2
27,0=19,52,62,77,82,95
28,0=32
28,1=103
28,2=103
28,3=103
28,4=103
28,5=103
28,11=2
28,12=29
29,0=4,22
29,1=8
29,3=8
29,7=3
32,0=55,86,88,99,103,104,119
32,1=62,93/55,86,88,99,103,104,119
32,7=5
33,0=0
44,0=14
44,1=48
44,2=48
44,3=48
46,1=14
46,5=48
48,4=36,48
48,5=1
49,0=6,9
49,3=6,9
49,4=6,9
59,0=9
61,1=0
62,0=41
62,1=9,11,21/6
63,0=4
63,1=4
64,0=9
64,1=9
72,1=6
75,0=0
75,2=0
76,1=0
76,2=0
77,0=2
77,1=3
79,0=0
82,0=11
87,0=2
90,1=0
93,0=0
94,0=0
97,0=1
99,0=0
101,0=0
103,0=1
104,0=4
106,0=5
115,0=1
116,0=1
119,0=0
120,0=3
121,0=3
124,0=0
133,0=1
134,0=1
135,0=0
137,0=0
139,0=2
140,0=0
143,0=1
144,0=1
145,0=0
147,0=2
149,0=1
150,0=1
152,0=1
153,0=1
"""


def graph(case, k):
    n, indices = case["case"], case["indices"]
    piece = case["pieces"][k]
    j, h = piece["index"]
    ideal = C.split(n, C.IDEALS[str(n)][j])[h]
    xs = [C.x[i] for i in indices]
    linear = [e for e in ideal if S.Poly(e, *xs).total_degree() == 1]
    q = [e for e in ideal if e not in linear]
    row = list(S.linsolve(linear, xs))[0] if linear else xs
    if q:
        assert len(q) == 1
        equation = S.expand(q[0].subs(dict(zip(xs, row))))
        t = next(x for x in xs if S.degree(equation, x) == 1)
        root, = S.solve(equation, t)
        row = [S.factor(v.subs(t, root)) for v in row]
    assert all(not S.cancel(e.subs(dict(zip(xs, row)))) for e in ideal)
    free = [i for i, v in zip(indices, row) if v == C.x[i]]
    assert len(free) == piece["dim"]
    assert set().union(*(v.free_symbols for v in row)) == {C.x[i] for i in free}
    u, v = {(9, 4): (71, 102), (12, 2): (71, 61)}.get(
        (n, k), next((i, j) for i in free for j in free if C.W[i] != C.W[j])
    )
    assert {u, v} <= set(free) and S.Matrix([C.W[u], C.W[v]]).rank() == 2
    at = {C.x[u]: 1, C.x[v]: 1}
    point = {i: S.cancel(e.subs(at)) for i, e in zip(indices, row) if e}
    assert all(z and not z.has(S.zoo, S.nan) for z in point.values())
    return point, [u, v], [C.x[i] for i in free if i not in (u, v)]


def add(a, b, t=1):
    for i, v in b.items():
        a[i] = a.get(i, 0) + v * t
    return a


def tidy(a):
    return {i: z for i, v in a.items() if (z := S.cancel(v))}


def qq(column):
    return {i: S.Rational(str(v)) for i, v in column.items()}


@lru_cache(None)
def comm(i, j):
    return qq(bracket(E[i], E[j]))


@lru_cache(None)
def action(i):
    return list(map(qq, orbit(E[i])))


def pair(a, b):
    c = {}
    for i, x in a.items():
        for j, y in b.items():
            add(c, comm(*sorted((i, j))), x * y)
    return tidy(c)


def solve(point, support, fixed, rhs):
    # Solve [point, y] = rhs with the indicated fixed coordinates.
    indices = sorted(set(support) - set(fixed))
    goal = tidy(add(rhs.copy(), pair(point, fixed), -1))
    if not indices:
        assert not goal
        return fixed
    cs = [pair(point, {j: 1}) for j in indices] + [goal]
    entries = sorted(set().union(*cs))
    mat = S.Matrix([[c.get(i, 0) for c in cs] for i in entries])
    reduced, pivots = mat.to_DM().rref()
    assert tuple(pivots) == tuple(range(len(indices))), (support, pivots)
    vals = reduced.to_Matrix()[:len(indices), -1]
    return tidy(fixed | dict(zip(indices, vals)))


def arc(n, k, point, supports):
    fixed = {max(supports[0]): S.Integer(1)}
    if (n, k) == (9, 4):
        q = C.x[97]
        fixed = {93: 1, 95: (5*q-1)/(q+3)}
    if (n, k) == (12, 2):
        q = C.x[40]
        fixed = {93: 1, 82: -(q+5)/(2*q)}
    a = solve(point, supports[0], fixed, {})
    rhs = {i: -z/2 for i, z in pair(a, a).items()}
    b = solve(point, supports[1], {}, rhs) if len(supports) > 1 else {}
    assert not pair(point, a)
    assert not tidy(add(pair(point, b), rhs, -1))
    c = solve(point, supports[2], {}, {i: -z for i, z in pair(a, b).items()}) if len(supports) > 2 else {}
    assert not tidy(add(pair(a, b), pair(point, c)))
    assert not tidy(add(pair(b, b), pair(a, c), 2))
    assert not pair(b, c) and not pair(c, c)
    return a, b, c


def vector(a):
    out = {}
    for i, x in a.items():
        add(out, qq(col(E[i])), x)
    return out


def ranks(point, params, a):
    columns = [{} for _ in range(15)]
    for i, v in point.items():
        for c, w in zip(columns, action(i), strict=True):
            add(c, w, v)
    for x in params:
        columns.append(vector({i: z.diff(x) for i, z in point.items()}))
    if a:
        columns.append(vector(a))
    rows = dict.fromkeys(r for c in columns for r in c)
    ids = dict(zip(rows, range(len(rows))))
    mat = S.SparseMatrix(len(rows), len(columns), {
        (ids[i], j): S.cancel(v) for j, c in enumerate(columns) for i, v in c.items()
    })

    def rank(m):
        return m.to_DM(extension=True).rank()

    g = rank(mat[:, :15])
    d = rank(mat[:, :15 + len(params)])
    assert d == g + len(params)
    if a:
        assert rank(mat) == d + 1
    return g, d


def encode(row):
    return {str(i): str(S.factor(v)) for i, v in sorted(row.items())}


def verify():
    data = {}
    for s in SUPPORTS.split():
        key, groups = s.split("=")
        data[tuple(map(int, key.split(",")))] = [
            list(map(int, t.split(","))) for t in groups.split("/")
        ]
    cases = json.loads(C.DEST.read_text())["cases"]
    ids = [(c["case"], r[0]) for c in cases for r in c.get("mixed_orbits", [])]
    assert len(ids) == 130 and set(ids) - MAXIMAL == set(data)
    assert set(ids) - set(data) == MAXIMAL
    out = []
    for n, k in sorted(ids):
        point, units, params = graph(cases[n], k)
        assert not pair(point, point)
        a, b, c = arc(n, k, point, data[n, k]) if (n, k) in data else ({}, {}, {})
        g, d = ranks(point, params, a)
        out.append(dict(case=n, piece=k, units=units, point=encode(point),
                        a=encode(a), b=encode(b), c=encode(c), orbit=g, dimension=d))
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    doc = verify()
    if args.write:
        DEST.write_text(json.dumps(doc, indent=2) + "\n")
    else:
        assert json.loads(DEST.read_text()) == doc
    print("PASS", Counter((row["dimension"], bool(row["a"])) for row in doc))
