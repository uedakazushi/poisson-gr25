#!/usr/bin/env python3
"""Upper layers on axes 86 and 87. Exact graph covers, orbits and obstructions."""

from argparse import ArgumentParser
from pathlib import Path
import json, subprocess
from itertools import combinations_with_replacement
from collections import Counter
from sympy.matrices.normalforms import smith_normal_form
from verify_fivefold_plane_eightyfive import (
    P,
    I,
    W,
    X,
    D,
    S,
    g,
    vs,
    restrict,
    eq,
    higher,
    integral,
)
from verify_fivefold_plane_eightyone import E, evaluation
from verify_fivefold_plane_constants import tensor_matrix, pfaffians
from verify_fivefold_mixed_triple import w
import verify_fivefold_rho_stabilizers as rho
import verify_fivefold_plane_comparison as old

DEST = D.DEST.with_name("fivefold_plane_upper.json")

GRAPHS = {
    (86, 0): [
        {9: "1", 20: "x20", 33: "-1/5", 60: "1", 63: "-2/5", 65: "1", 96: "-1/5"},
        {
            6: "-5*x91/14",
            9: "1",
            14: "3*x91/7",
            20: "-11/5",
            27: "-3*x91/7",
            33: "-1/5",
            42: "-5*x91/7",
            47: "6*x91/7",
            60: "1",
            63: "-2/5",
            65: "1",
            91: "x91",
            96: "-1/5",
        },
        {
            6: "5*x97**2/16",
            9: "1",
            13: "-3*x97/2",
            14: "3*x97**2/8",
            20: "1/5",
            27: "3*x97**2/8",
            33: "-1/5",
            34: "-x97/2",
            36: "15*x97**3/32",
            41: "-3*x97/2",
            42: "5*x97**2/8",
            47: "3*x97**2/2",
            48: "-5*x97**3/8",
            54: "-x97/2",
            60: "1",
            63: "-2/5",
            64: "-x97/2",
            65: "1",
            91: "-7*x97**2/8",
            96: "-1/5",
            97: "x97",
            102: "-11*x97/10",
        },
        {
            6: "-11*x91/18",
            9: "1",
            14: "x91/9",
            20: "-13/11",
            27: "-5*x91/9",
            33: "1/11",
            42: "-11*x91/9",
            47: "2*x91/9",
            60: "1",
            63: "2/11",
            65: "1",
            91: "x91",
            96: "-15/11",
        },
        {
            9: "1",
            20: "x96/2 - 1/2",
            33: "-x96/4 - 1/4",
            60: "1",
            63: "-x96/2 - 1/2",
            65: "1",
            96: "x96",
        },
        {
            6: "x97**2/8",
            9: "1",
            13: "-3*x97/2",
            14: "x97**2/4",
            20: "1",
            27: "x97**2/4",
            33: "-1",
            34: "-x97/2",
            36: "3*x97**3/16",
            41: "-3*x97/2",
            42: "x97**2/4",
            47: "5*x97**2/4",
            48: "-x97**3/4",
            54: "-x97/2",
            60: "1",
            63: "-2",
            64: "-x97/2",
            65: "1",
            91: "-3*x97**2/4",
            96: "3",
            97: "x97",
            102: "-7*x97/2",
        },
        {
            6: "-3*x91/2",
            9: "1",
            13: "-3*x97/2",
            14: "x91",
            20: "-5/3",
            27: "-x91",
            33: "1/3",
            34: "-x97/2",
            36: "-9*x91*x97/4",
            41: "-3*x97/2",
            42: "-3*x91",
            47: "-2*x91 + 9*x97**2/4",
            54: "-5*x97/2",
            60: "1",
            63: "2/3",
            64: "-x97/2",
            65: "1",
            91: "x91",
            96: "-7/3",
            97: "x97",
            102: "x97/2",
        },
    ],
    (86, 1): [
        {9: "1", 20: "-2", 33: "1", 63: "2", 96: "-4"},
        {9: "1", 20: "1/2", 33: "1", 63: "2", 96: "1/6", 109: "-25/12"},
    ],
    (86, 2): [
        {
            6: "x6",
            9: "1",
            14: "x6",
            20: "1",
            36: "x54*x6",
            41: "-x54",
            48: "-x54*x6",
            54: "x54",
        },
    ],
    (86, 3): [
        {
            6: "x6",
            9: "1",
            13: "17/9",
            14: "22/27",
            15: "11/9",
            23: "-1/9",
            27: "-2/27",
            36: "x36",
            41: "5/9",
            42: "-2/27",
            47: "32/27",
            48: "40/81",
            56: "1",
            91: "2/3",
        },
        {
            6: "x6",
            9: "1",
            13: "9/5",
            14: "14/25",
            15: "7/5",
            23: "-1/5",
            27: "-2/25",
            36: "x36",
            41: "1",
            42: "6/25",
            47: "24/25",
            48: "8/25",
            56: "1",
            91: "2/5",
        },
        {
            6: "x6",
            9: "1",
            13: "2*x91 + 1",
            14: "x91**2 + x91",
            15: "x91 + 1",
            23: "-x91/2",
            27: "-x91**2/2",
            36: "-x6*x91",
            41: "1",
            42: "-x91**2 + x91",
            47: "x91**2 + 2*x91",
            48: "2*x91**2",
            56: "1",
            91: "x91",
        },
        {
            6: "x6",
            9: "1",
            13: "7*x91/3 + 1/3",
            14: "4*x91**2/3 + x91/3",
            15: "4*x91/3 + 1/3",
            23: "1/3 - 2*x91/3",
            27: "-2*x91**2/3 + x91/3",
            36: "-x6*x91",
            41: "x91/3 + 1/3",
            42: "-2*x91**2/3 + x91/3",
            47: "5*x91**2/3 + 2*x91/3",
            48: "2*x91**3/3 + 2*x91**2/3",
            56: "1",
            91: "x91",
        },
        {
            6: "x6",
            9: "1",
            13: "(-x36 + 9*x6*x91 - 20*x6)/(-x36 + x6*x91 - 4*x6)",
            14: "(-x36*x91 + 4*x36 + x6*x91**2 + 8*x6*x91 - 16*x6)/(-x36 + x6*x91 - 4*x6)",
            15: "3",
            23: "-1",
            27: "-x91",
            36: "x36",
            41: "3 - x91",
            42: "8 - 5*x91",
            47: "(-4*x36*x91 + 8*x36 - 4*x6*x91**2 + 24*x6*x91 - 32*x6)/(-x36 + x6*x91 - 4*x6)",
            48: "(-4*x36*x91 + 16*x36 - 12*x6*x91**2 + 64*x6*x91 - 64*x6)/(-x36 + x6*x91 - 4*x6)",
            56: "1",
            91: "x91",
        },
    ],
    (86, 4): [
        {6: "x6", 9: "1", 36: "x36", 41: "1"},
        {6: "x6", 9: "1", 13: "x47", 36: "-x6", 41: "1", 47: "x47"},
        {
            6: "x6",
            9: "1",
            13: "7",
            14: "12",
            15: "4",
            23: "-2",
            27: "-6",
            36: "-3*x6",
            41: "1",
            42: "-6",
            47: "15",
            48: "18",
        },
        {
            6: "x6",
            9: "1",
            13: "4",
            14: "4",
            15: "4",
            23: "-2",
            27: "-4",
            36: "-2*x6",
            41: "1",
            42: "-2",
            47: "6",
            48: "4",
        },
        {9: "1", 41: "1", 96: "x96"},
    ],
    (86, 5): [
        {6: "x6", 9: "1", 13: "x13"},
        {
            6: "x6",
            9: "1",
            13: "-4*x23",
            14: "4*x23**2",
            15: "-2*x23",
            23: "x23",
            27: "-2*x23**2",
            36: "2*x23*x6",
            42: "-4*x23**2",
            47: "4*x23**2",
        },
        {6: "x6", 9: "1", 36: "x36"},
        {9: "1", 96: "x96"},
    ],
    (87, 0): [
        {
            8: "1",
            11: "x11",
            13: "-x41/2",
            15: "x41/4",
            17: "x41**2/8",
            21: "x21",
            23: "x41",
            25: "-x41**2/4",
            26: "-3*x21*x41/4",
            28: "-x41**2/4",
            30: "3*x41**2/8",
            32: "-x41**3/16",
            41: "x41",
        },
        {
            8: "1",
            11: "(-2*x15*x21 + 2*x21*x56)/(x23 - x56)",
            13: "-x56",
            15: "x15",
            17: "-5*x15*x56 + 7*x56**2",
            21: "x21",
            23: "x23",
            25: "x15*x56 - 2*x23*x56 + 3*x56**2",
            26: "(-x15*x21*x23 + 5*x15*x21*x56 - x21*x23*x56 - 3*x21*x56**2)/(x23 - x56)",
            28: "x15*x56 - 3*x56**2",
            30: "x15*x23 - 5*x15*x56 + x23*x56 + 3*x56**2",
            32: "-2*x15*x23*x56 + 6*x15*x56**2 - 2*x23*x56**2 + 6*x56**3",
            41: "3*x56",
            56: "x56",
            61: "x15*x56 - 3*x56**2",
        },
        {
            8: "1",
            11: "x11",
            13: "5*x56/3",
            15: "-x56/3",
            17: "10*x56**2/3",
            21: "x21",
            23: "-13*x56/3",
            25: "-14*x56**2/3",
            26: "-2*x11*x56 + 2*x21*x56",
            28: "-10*x56**2/3",
            30: "16*x56**2/3",
            32: "8*x56**3/3",
            41: "-7*x56/3",
            56: "x56",
            61: "2*x56**2",
        },
        {
            8: "1",
            13: "-x41/2 + x56/2",
            15: "x41/4 + x56/4",
            17: "3*x41**2/8 - x41*x56/2 + x56**2/8",
            21: "x21",
            23: "7*x41/4 - x56/4",
            25: "-3*x41**2/4 + x41*x56/4",
            26: "-3*x21*x41/4 + x21*x56/4",
            28: "-3*x41**2/8 + x41*x56/2 - x56**2/8",
            30: "15*x41**2/16 - x41*x56/8 - x56**2/16",
            32: "-9*x41**3/32 - 3*x41**2*x56/32 + 5*x41*x56**2/32 - x56**3/32",
            41: "x41",
            56: "x56",
            61: "-3*x41*x56/4 + x56**2/4",
        },
        {
            8: "1",
            11: "(x21*x41 - 3*x21*x56)/(2*x41 + 2*x56)",
            13: "-x41/2 + x56/2",
            15: "x56",
            17: "x41**2 - 3*x41*x56 + 2*x56**2",
            21: "x21",
            23: "2*x41 - x56",
            25: "-x41**2 + x41*x56",
            26: "(-x21*x41**2 - 4*x21*x41*x56 + 5*x21*x56**2)/(2*x41 + 2*x56)",
            28: "-x41**2/2 + x41*x56 - x56**2/2",
            30: "x41**2 - x56**2",
            32: "-2*x41**2*x56 + 4*x41*x56**2 - 2*x56**3",
            41: "x41",
            56: "x56",
            61: "-x41*x56 + x56**2",
        },
    ],
    (87, 1): [
        {8: "1", 18: "1", 58: "1"},
    ],
    (87, 2): [
        {8: "1", 11: "-x61", 17: "x61", 61: "x61", 76: "1"},
    ],
    (87, 3): [
        {15: "x15", 18: "1", 30: "x15*x33", 33: "x33"},
        {18: "1", 58: "x58"},
        {6: "x6", 18: "1", 58: "2"},
        {17: "-x61", 18: "1", 58: "-1", 61: "x61"},
        {18: "1", 58: "1/2", 70: "x70"},
        {
            18: "1",
            33: "x33",
            35: "x33*x96 - x96**2",
            60: "3*x96",
            63: "-2*x96",
            65: "3*x96",
            96: "x96",
        },
    ],
    (87, 4): [
        {17: "x61/2", 18: "1", 58: "-1", 61: "x61", 70: "x70", 76: "3"},
        {6: "x6", 17: "2*x61", 18: "1", 58: "-1", 61: "x61", 76: "-3"},
        {18: "1", 35: "x67", 58: "-1", 61: "x61", 67: "x67", 76: "1"},
        {
            18: "1",
            33: "x96",
            35: "-3*x96**2/4",
            58: "-1",
            61: "x61",
            63: "x96",
            65: "-3*x96",
            67: "9*x96**2/4",
            76: "1",
            96: "x96",
        },
        {
            18: "1",
            33: "x96",
            35: "-x65**2/16 + x65*x96/8 + 3*x96**2/16",
            58: "-1",
            60: "x65/2 + 3*x96/2",
            63: "-x65/2 - x96/2",
            65: "x65",
            67: "x65**2/16 - 3*x65*x96/8 + 9*x96**2/16",
            76: "1",
            96: "x96",
        },
        {
            18: "1",
            33: "x96",
            35: "x67",
            58: "-1",
            60: "2*x96",
            63: "-x96",
            65: "x96",
            67: "x67",
            76: "1",
            96: "x96",
        },
        {11: "-x21", 17: "x17", 18: "1", 21: "x21", 58: "-1", 76: "-1"},
        {
            10: "-x41",
            11: "9*x41**2/4",
            15: "3*x41",
            17: "x17",
            18: "1",
            21: "3*x41**2/4",
            23: "x41",
            41: "x41",
            58: "-1",
            76: "-1",
        },
        {
            10: "-x56",
            11: "x56**2",
            15: "2*x56",
            18: "1",
            21: "-x56**2/2",
            23: "x56/2",
            41: "x56",
            56: "x56",
            58: "-1",
            76: "-2",
        },
        {
            10: "-x41",
            11: "9*x41**2/4",
            15: "3*x41",
            18: "1",
            21: "3*x41**2/4 - 3*x41*x56/2",
            23: "x41",
            41: "x41",
            56: "x56",
            58: "-1",
            76: "-1",
        },
        {
            10: "-x56/2",
            11: "-x21",
            15: "3*x56/2",
            18: "1",
            21: "x21",
            23: "x56/2",
            41: "x56/2",
            56: "x56",
            58: "-1",
            76: "-1",
        },
        {17: "(x61*x76 - x61)/(x76 + 1)", 18: "1", 58: "-1", 61: "x61", 76: "x76"},
        {
            18: "1",
            33: "x96/2",
            58: "-1",
            60: "x96",
            63: "-x96",
            65: "x96",
            76: "2",
            96: "x96",
        },
    ],
}


def hp86(F):
    p = {9: 1, 59: 0, 10: 0}
    p.update(F)
    return {i: S.sympify(p.get(i, X[i])) for i in I(86) if p.get(i, 1)}


sets = [
    {65: 1, 15: 0},
    {65: 0, 33: 1, 23: 0},
    {65: 0, 33: 0, 20: 1, 13: 0},
    {65: 0, 33: 0, 20: 0, 56: 1},
    {65: 0, 33: 0, 20: 0, 56: 0, 41: 1},
    {65: 0, 33: 0, 20: 0, 56: 0, 41: 0},
]


def normal():
    for j in range(5):
        a, b, c = [(0, 0, 1), (1, 0, 1), (0, 1, 1), (X[58], 0, 0), (-1, X[76], 0)][j]
        fixed = {8: c, 18: a if c else 1, 58: a, 76: b, 68: 0}
        fixed.update({6: 0, 10: 0} if c else {13: 0, 20: 0})
        yield j, {i: S.sympify(fixed.get(i, X[i])) for i in I(87) if fixed.get(i, 1)}


def shift(h, k, t):
    u = S.SparseMatrix(126, 1, {(i, 0): S.sympify(x) for i, x in h.items()})
    M = P.lie_actions(5)[k] * t
    v = u
    for j in range(1, 7):
        u = M * u / j
        v += u
    assert not any(u)
    return {i: S.factor(x) for i, x in enumerate(v) if S.cancel(x)}


def norm(h):
    if not h.get(9):
        h = E.A.pullback(5, w(1), h)
    if h.get(59):
        h = shift(h, 2, h[59] / h[9])
    h = {i: x / h[9] for i, x in h.items()}
    h = shift(h, 6, -h.get(10, 0))
    if h.get(65):
        t = h.get(15, 0) / h[65]
    elif h.get(33):
        t = -h.get(23, 0) / h[33]
    elif h.get(20):
        t = -h.get(13, 0) / (2 * h[20])
    elif h.get(13, 0) != h.get(56, 0):
        t = -h.get(6, 0) / (h.get(13, 0) - h.get(56, 0))
    else:
        t = 0
    h = shift(h, 12, t)
    h = shift(h, 6, -h.get(10, 0))
    return h


def legacy():
    out = {}
    for k, h in old.source().items():
        if k not in ("J6", "J15", "B2", "B6"):
            continue
        if old.plane(h)[0][0] == 1:
            h = E.A.pullback(5, w(0), h)
        out[k] = norm(h)

    return out


def transverse(n, h):
    ans = dict(point=P.encode(h))
    g, d, J, basis, shifts, weights, q = P.point(n, h)
    assert g == d == P.rank_section(h), (n, h, g, d)
    for i, (v, t) in enumerate(zip(basis, shifts)):
        arc = (
            P.lift(J, v, t, weights)
            if t
            else ({1: v} if not P.bracket2(v, v) else None)
        )
        if not arc:
            continue
        coeff = {0: q} | arc
        for r in range(2 * max(coeff) + 1):
            total = {}
            for j, c in coeff.items():
                if r - j in coeff:
                    P.L.accumulate(total, P.bracket2(c, coeff[r - j]), P.F(1))
            assert not total
        assert len(P.span(P.raw(q) + [arc[1]])) == g + 1
        return ans | dict(
            status="arc",
            sample=P.encode(q),
            dimension=d,
            direction=i,
            arc={str(j): P.encode(a) for j, a in arc.items()},
        )
    raise AssertionError((n, h, shifts))


def cover(n, key, h, graphs):
    x = vs(h)
    original = integral(eq(n, h), x)
    code = [
        f"ring r=0,({D.formula(x)},u,w),dp;",
        "option(redSB);",
        f"ideal H={original};",
        "ideal J=std(H);",
        "ideal K=1;",
    ]
    for j, p in enumerate(graphs):
        sub = {X[i]: p.get(i, S.S.Zero) for i in I(n) if X[i] in x}
        assert (
            restrict(h, sub) == p
            and set(sub) == set(x)
            and all(sub[v] == v for v in vs(p))
        )
        pol, den = [], set()
        for t, v in sub.items():
            a, b = S.cancel(t - v).as_numer_denom()
            if a:
                pol.append(a)
            if b.free_symbols:
                den.add(b)
        s = D.formula(pol)
        prod = D.formula([S.prod(sorted(den, key=str))])
        body = f"eliminate(ideal({s},1-u*({prod})),u)" if den else "ideal(" + s + ")"
        graph = f"graph{j}"
        code.append(f"ideal {graph}=std({body});")
        code.append(f'if(size(reduce(H,{graph}))>0){{"FAIL";}}')
        code.append(f"K=intersect(K,{graph});")
    code += [
        "K=std(K); int i;int j;poly t;",
        "for(i=1;i<=size(K);i++){t=reduce(K[i],J);",
        "for(j=1;j<=12;j++){if(t==0){break;} t=reduce(t*K[i],J);}",
        '"POWER",j;}',
        '"FIN";quit;',
    ]
    r = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(code) + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [
        a.split()
        for a in (r.stdout + r.stderr).splitlines()
        if a and not a.startswith("//")
    ]
    assert lines[-1] == ["FIN"] and all(a[0] == "POWER" for a in lines[:-1]), (
        key,
        lines[:5],
    )
    powers = [int(a[1]) for a in lines[:-1]]
    assert max(powers) <= 3, (key, max(powers))
    return powers


FAM = {
    (86, 0, 6): {1: 8, 22: -16, 26: 12 * X[97]},
    (86, 2, 0): {39: X[6], 45: 1},
    (86, 4, 0): {0: 1},
}
KNOWN = {(86, 0, 1): "B2", (86, 0, 3): "J6", (86, 0, 5): "B6", (86, 3, 0): "J15"}


def new(n, h):
    q = restrict(
        h,
        (
            {X[97]: S.Integer(4)}
            if n == 86
            else {X[56]: S.Integer(3), X[11]: S.S.One, X[21]: S.S.Zero}
        ),
    )
    a, b, J, basis, _, _, v = P.point(n, q)
    assert a == b == 14 == P.rank_section(h)
    assert len(basis) == 112 - len(J) == (0 if n == 86 else 2)
    obs = [
        J.solve(P.bracket2(t, u))[0] for t, u in combinations_with_replacement(basis, 2)
    ]
    assert len(P.span(obs)) == len(obs)
    assert any(pfaffians(tensor_matrix(q)))
    minor = E.rank(evaluation(E.orbit(E.at(q))), 10)
    c = S.Matrix([q.get(i, 0) for i in range(126)])
    (a,) = S.Matrix.hstack(*(M * c for M in P.lie_actions(5))).nullspace()
    N = sum((v * j for v, j in zip(a, E.A.lie_basis(5))), S.zeros(5))
    assert N**5 == S.zeros(5)
    Z = smith_normal_form(S.Matrix([W[i] for i in q]), domain=S.ZZ)
    assert abs(Z[:3, :].det()) == 2
    t = S.Symbol("t")
    m = shift(q, 12, t)
    if n == 86:
        assert m[15] == -t
    else:
        assert m[6] == 2 * t and not m.get(10)
        assert shift(m, 4, -2 * t)[21] == 32 * t
    return dict(
        point=P.encode(q),
        generator=[list(map(str, r)) for r in N.tolist()],
        jacobian=len(J),
        length=1 + len(basis),
        normal=[P.encode(t) for t in basis],
        obstructions=len(obs),
        minor=minor,
    )


def classify(key, h, li):
    n, j, k = key
    d = dict(point=P.encode(h))
    if not D.spans_plane(h):
        return d | dict(status="line")
    r = higher(n, h)
    if r is not None:
        return d | dict(status="torus", witness=r)
    if key in FAM:
        t = {i: S.sympify(x) for i, x in FAM[key].items()}
        assert not any(S.cancel(f) for q in (h, t) for f in P.bracket2(q, t).values())
        a = P.rank_section(h)
        assert P.rank_section(h, t) == a + 1
        return d | dict(status="family", dimension=a, tangent=P.encode(t))
    if key in KNOWN:
        q = norm(restrict(h, {v: S.Integer(7 + 11 * j) for j, v in enumerate(vs(h))}))
        name = KNOWN[key]
        return d | dict(status="known", name=name, diagonal=old.diagonal(q, li[name]))
    if key in [(87, 0, 0), (87, 4, 1), (87, 4, 0)]:
        p = {6: 1, 17: 1, 18: 1, 58: -1, 61: S.Rational(1, 2), 76: -3}
        if j == 0:
            p0 = rho.C.family(S.Integer(-1)) | {
                106: S.Integer(1),
                90: S.Rational(1, 32),
            }
            p = shift(
                {i: v * 32 for i, v in E.A.pullback(5, w(0) * w(1), p0).items()}, 7, 16
            )
        elif k == 0:
            p = {i: -v for i, v in E.A.pullback(5, w(1), p).items()}
        assert restrict(h, {X[i]: S.sympify(p.get(i, 0)) for i in I(n)}) == p
        return d | dict(status="known", name="P3" if j else "p0", sample=P.encode(p))
    if (j, k) == (0, 2):
        return d | dict(status="new", group=new(n, h))
    return transverse(n, h)


def top():
    out = {}
    for n in (86, 87):
        l = I(n)
        c = S.Matrix([X[i] for i in l])
        acts = {}
        for k in ([2, 12, 6] if n == 86 else [2, 12, 4, 7]):
            y = P.lie_actions(5)[k].extract(l, l) * c
            acts[str(k)] = P.encode({i: v for i, v in zip(l, y) if v and W[i][2] >= 0})
        out[str(n)] = acts
    assert set(g(86, 1)) == {9, 59} and set(g(87, 1)) == {8, 18, 58, 68, 76}
    hs = hp86({})
    polys = [f for f in eq(86, hs) if S.Poly(f, *vs(hs)).total_degree() == 1]
    R = [X[70], X[63] - 2 * X[33], X[60] - X[65], X[15] + 2 * X[23] - X[56]]
    assert (
        S.Matrix(polys + R).jacobian(vs(hs)).rank()
        == S.Matrix(polys).jacobian(vs(hs)).rank()
        == 4
    )
    assert not any(f.subs(dict.fromkeys(vs(hs), 0)) for f in polys)
    Q = eq(87, {i: X[i] for i in g(87, 1)})
    assert Q and all(
        not S.cancel(f / (X[76] * (X[18] + X[58]))).free_symbols for f in Q
    )
    for i in (65, 33, 20, 56, 41):
        assert S.Matrix([W[9], W[i]]).rank() == 2
    for i in (58, 76):
        assert S.Matrix([W[8], W[i]]).rank() == 2
    return out


def compute():
    out = dict(strata=[], summary={}, actions=top())
    li = legacy()
    for n, charts in [(86, enumerate(map(hp86, sets))), (87, normal())]:
        cnt = Counter()
        for j, h in charts:
            ps = [{k: S.sympify(v) for k, v in a.items()} for a in GRAPHS[n, j]]
            powers = cover(n, j, h, ps)
            gs = [classify((n, j, k), p, li) for k, p in enumerate(ps)]
            cnt.update(t["status"] for t in gs)
            out["strata"].append(
                dict(n=n, key=j, initial=P.encode(h), powers=powers, graphs=gs)
            )
        out["summary"][str(n)] = dict(cnt)
    return out


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--certificate", type=Path, default=DEST)
    parser.add_argument("--write", action="store_true")
    arg = parser.parse_args()
    assert __debug__
    data = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if arg.write:
        arg.certificate.write_text(data)
    assert data == arg.certificate.read_text()
    print("PASS", arg.certificate.name)
