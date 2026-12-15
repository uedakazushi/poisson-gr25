#!/usr/bin/env python3
"""Plane 89 on x78!=0, with a non-squarefree or vanishing cubic."""

from argparse import ArgumentParser
from pathlib import Path
import subprocess, json
from itertools import combinations
import sympy as S
from verify_fivefold_plane_ninety import DEST as BASE, CASES, W, X
from verify_fivefold_plane_diagonal import system
from verify_fivefold_plane_pivots import F, span, bracket2, raw, fpoint
from verify_fivefold_nonvertical_e5 import at, evaluate, orbit
from verify_intrinsic_orbit_action import lie_actions, lie_basis

DEST = BASE.with_name("fivefold_plane_anchor.json")
I = CASES[89][-1]
D = S.Matrix(
    [
        [S.sympify(z) for z in row]
        for row in json.loads(BASE.read_text())["89"]["differential"]
    ]
)


def first(x):
    return S.Matrix(
        [
            [x[10] + x[23] - x[56], x[24] + x[3] - x[57], x[4]],
            [x[37], -x[12] + x[38] - x[71], x[10] - x[13] + x[56]],
            [x[40] + x[71], -2 * x[10] - x[15] + x[41], -x[16] + x[57]],
            [x[72], x[43] + x[75], -x[18] + x[58]],
            [-x[43] + x[73], x[18] + x[76], x[59]],
        ]
    )


B = first(X)


def fixed(k):
    j, u, v = {
        1: (1, None, 1),
        2: (1, None, 0),
        3: (2, 0, 1),
        4: (2, 1, 0),
        5: (2, 0, 0),
        6: (3, 1, 0),
    }.get(k, (3, 0, 0))
    a, b, c, d = [(), (0, 1, 0, 0), (1, 0, 0, 0), (0, 0, 0, 0)][j]
    h = {78: 1, 18: 0, 43: 0, 59: a, 72: d}
    if u is not None:
        h[58] = S.Rational(u + b, 3)
    if v is not None:
        h[73] = S.Rational(v + c, 3)
    h.update({76: b - h.get(58, X[58]), 75: c - h.get(73, X[73])})
    if k >= 13:
        h.update({37: 0, 38: 0, 41: X[23], 71: int(k == 13), 56: int(k == 14)})
    return {X[i]: S.sympify(f) for i, f in h.items()}


def graphs(k):
    for H in GRAPHS.get(k, []):
        yield {j: S.sympify(x) for j, x in H.items()}


def fmt(f):
    return str(S.expand(f)).replace("**", "^").replace(" ", "")


def cover(k):
    fix = fixed(k)
    vv = [X[i] for i in I if X[i] not in fix]
    eq = [v for f in system(89) if (v := S.expand(f.xreplace(fix)))]
    lines = [
        f'ring R=0,(u,{",".join(map(str,vv))}),dp;',
        "option(redSB);",
        f'ideal J=std(ideal({",".join(map(fmt,eq))}));',
        "ideal K=1;",
    ]
    for j, h in enumerate(graphs(k)):
        env = {X[i]: h.get(i, S.Integer(0)) for i in I}
        assert all(
            not S.cancel(x.xreplace(env) - y.xreplace(env)) for x, y in fix.items()
        )
        assert all(not S.cancel(f.xreplace(env)) for f in eq)
        assert all(x in vv and env[x] == x for v in h.values() for x in v.free_symbols)
        vals = [(x - env[x]).as_numer_denom() for x in vv if env[x] != x]
        cond = ",".join(fmt(n) for n, d in vals)
        den = S.prod(set(d for n, d in vals))
        G = f"ideal({cond})"
        if den.free_symbols:
            G = f"eliminate(ideal({cond},u*({fmt(den)})-1),u)"
        lines.append(f"K=intersect(K,{G});")
    if k == 15:
        lines.append("K=K*ideal(" + fmt(D[1:, 3:].det().xreplace(fix)) + ");")
    if k == 7:
        lines.append("K=ideal(x1,x2,x11,x21,x22,x36);")
    lines.extend(
        [
            "K=std(K);int j;int n;poly f;",
            "for(j=1;j<=size(K);j++){",
            "f=reduce(K[j],J);for(n=1;n<=10;n++){if(f==0){break;}f=reduce(f*K[j],J);}",
            '"POWER",n;}',
            '"DONE";quit;',
        ]
    )
    p = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(lines) + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    out = [
        r.split()
        for r in (p.stdout + p.stderr).splitlines()
        if r and not r.startswith("//")
    ]
    assert out[-1] == ["DONE"] and all(
        r[0] == "POWER" and int(r[1]) <= 10 for r in out[:-1]
    ), (k, out[:7])
    return max(int(r[1]) for r in out[:-1])


GRAPHS = {
    1: [
        {
            1: "2*x58**2/3",
            2: "-2*x58**3 + x58**2",
            4: "6*x58**3 - 3*x58**2",
            11: "-2*x58/9",
            12: "-1/9",
            13: "-x58/3",
            15: "x58/3",
            16: "3*x58**2 - x58",
            21: "(-4*x58**2 + x58)/(18*x58 - 9)",
            22: "2*x58**2/3 - x58/3",
            24: "-2*x58**2 + x58",
            36: "-4*x58/(54*x58 - 27)",
            37: "-2/(54*x58 - 27)",
            38: "-2*x58/(18*x58 - 9)",
            40: "1/9",
            41: "x58",
            58: "x58",
            73: "1/3",
            75: "-1/3",
            76: "1 - x58",
            78: "1",
        },
        {
            56: "x58/3",
            57: "-x58**2 + x58",
            58: "x58",
            71: "1/9",
            73: "1/3",
            75: "-1/3",
            76: "1 - x58",
            78: "1",
        },
        {
            12: "x71 - 1/9",
            37: "2/27 - 2*x71/3",
            40: "1/9 - x71",
            71: "x71",
            73: "1/3",
            75: "-1/3",
            76: "1",
            78: "1",
        },
    ],
    2: [
        {16: "1/4", 21: "x38/2", 38: "x38", 58: "1/2", 76: "1/2", 78: "1"},
        {
            2: "1/4",
            3: "1/2",
            36: "x37/2",
            37: "x37",
            57: "1/4",
            58: "1/2",
            76: "1/2",
            78: "1",
        },
        {4: "x4", 16: "-2*x24 - x57", 24: "x24", 57: "x57", 76: "1", 78: "1"},
        {
            2: "-x3*x58 + x3",
            3: "x3",
            4: "x4",
            16: "-x57 - x58**2 + x58",
            57: "x57",
            58: "x58",
            76: "1 - x58",
            78: "1",
        },
        {
            3: "x57",
            10: "2*x56/3",
            13: "-x56",
            15: "-x56",
            16: "-x57",
            23: "x56/3",
            41: "x56/3",
            56: "x56",
            57: "x57",
            58: "1",
            78: "1",
        },
        {2: "x3", 3: "x3", 12: "x71", 40: "-x71", 71: "x71", 76: "1", 78: "1"},
        {
            12: "x71",
            16: "x57",
            24: "-x57",
            40: "-x71",
            57: "x57",
            71: "x71",
            76: "1",
            78: "1",
        },
    ],
    3: [
        {
            1: "1/18",
            3: "-1/6",
            16: "1/3",
            22: "-1/9",
            36: "-2/27",
            38: "-2/9",
            40: "-1/9",
            59: "1",
            73: "1/3",
            75: "-1/3",
            78: "1",
        },
        {57: "1/3", 59: "1", 71: "1/9", 73: "1/3", 75: "-1/3", 78: "1"},
    ],
    4: [
        {
            2: "-x3/3",
            3: "x3",
            4: "x4",
            16: "-x57 - 1/9",
            57: "x57",
            58: "1/3",
            59: "1",
            76: "-1/3",
            78: "1",
        }
    ],
    5: [
        {3: "x3", 4: "x4", 16: "-x57", 57: "x57", 59: "1", 78: "1"},
        {4: "x4", 16: "-2*x24 - x57", 24: "x24", 57: "x57", 59: "1", 78: "1"},
        {
            3: "2*x57/9",
            4: "2*x57**2/(9*x56)",
            10: "2*x56/9",
            13: "-5*x56/9",
            15: "-5*x56/9",
            16: "-7*x57/9",
            23: "-x56/9",
            24: "-x57/9",
            41: "-x56/9",
            56: "x56",
            57: "x57",
            59: "1",
            78: "1",
        },
    ],
    6: [
        {
            2: "-x3/3",
            3: "x3",
            4: "x4",
            16: "-x57 - 1/9",
            57: "x57",
            58: "1/3",
            76: "-1/3",
            78: "1",
        }
    ],
    13: [
        {
            3: "2*x23**2/3",
            4: "x23**3/6",
            10: "-x23/3",
            12: "-1",
            13: "-x23/3",
            15: "-7*x23/3",
            16: "-3*x23**2/4",
            23: "x23",
            24: "x23**2/4",
            40: "3",
            41: "x23",
            57: "x23**2/4",
            71: "1",
            78: "1",
        },
        {3: "x3", 12: "1", 40: "-1", 71: "1", 78: "1"},
        {12: "1", 16: "x57", 24: "-x57", 40: "-1", 57: "x57", 71: "1", 78: "1"},
        {12: "1/2 - x40/2", 40: "x40", 71: "1", 78: "1"},
        {12: "1/3", 16: "-x57/3", 24: "-x57/3", 40: "1/3", 57: "x57", 71: "1", 78: "1"},
    ],
    14: [
        {
            3: "x23*x57 + x57/3",
            4: "x23*x57**2 + x57**2/3",
            10: "x23 + 1/3",
            13: "-x23 - 2/3",
            15: "-x23 - 2/3",
            16: "-2*x23*x57 - x57",
            23: "x23",
            24: "x23*x57",
            41: "x23",
            56: "1",
            57: "x57",
            78: "1",
        },
        {
            3: "x57/3",
            4: "x4",
            10: "1/3",
            13: "-2/3",
            15: "-2/3",
            16: "-x57",
            56: "1",
            57: "x57",
            78: "1",
        },
        {
            3: "-x24 + x57",
            4: "-3*x24**2 + 3*x24*x57",
            10: "2/3",
            13: "-1",
            15: "-1",
            16: "-2*x24 - x57",
            23: "1/3",
            24: "x24",
            41: "1/3",
            56: "1",
            57: "x57",
            78: "1",
        },
    ],
}
GRAPHS[15] = [
    {
        3: "x24",
        4: "x24**2/x23",
        10: "x23",
        13: "-x23",
        15: "-x23",
        16: "-2*x24",
        23: "x23",
        24: "x24",
        41: "x23",
        78: "1",
    }
]


def limit_check():
    h = next(graphs(1))
    q = next(graphs(3))
    M = lie_actions(5)[10]
    t = S.Symbol("t")
    p = S.Matrix([h.get(i, 0) for i in range(126)])
    r = p
    for k in range(1, 6):
        p = M * p
        r += p * t ** (2 * k) / S.factorial(k)
    assert not any(p)
    A = lie_actions(5)[9]
    for i, f in enumerate(r):
        if not f and i not in q:
            continue
        z = S.cancel(f.xreplace({X[58]: (t * t + 1) / 3}) * t ** A[i, i] - q.get(i, 0))
        if z:
            a, b = z.as_numer_denom()
            assert S.degree(a, t) < S.degree(b, t)
    point = fpoint(h, {X[58]: S.Integer(7)})
    tangent = fpoint({i: v.diff(X[58]) for i, v in h.items()}, {X[58]: S.Integer(7)})
    assert len(span(raw(point))) == 14 and len(span(raw(point) + [tangent])) == 15
    return 15


def curve(key, h):
    if key == (1, 1):
        Y = X[58]
        v = {80: S.Integer(1), 60: -Y, 77: S.Rational(1, 3)}
        points = [0, 1, 2, 3]
    elif key == (3, 1):
        Y = X[58]
        v = {68: S.Integer(9), 63: S.Integer(3), 65: S.Integer(-3), 61: S.Integer(1)}
        points = [0]
    else:
        Y = X[57]
        h = {i: f.xreplace({Y: S.Integer(1)}) for i, f in h.items()}
        v = {
            41: S.Integer(1),
            10: S.Integer(-1),
            15: S.Integer(-1),
            37: S.Integer(-1),
            4: S.Integer(-1),
        }
        points = [1]
    assert all(f.is_polynomial(Y) for f in [*h.values(), *v.values()])
    assert max(S.degree(f, Y) for f in h.values()) + max(
        S.degree(f, Y) for f in v.values()
    ) < len(points)
    assert 2 * max(S.degree(f, Y) for f in v.values()) < len(points)
    for i in points:
        values = {Y: S.Integer(i)}
        q = fpoint(h, values)
        r = fpoint(v, values)
        assert not bracket2(q, r) and not bracket2(r, r)
    env = {Y: S.Integer(7)}
    q = fpoint(h, env)
    r = fpoint(v, env)
    T = raw(q)
    g = len(span(T))
    if key == (1, 1):
        T.append(fpoint({i: f.diff(Y) for i, f in h.items()}, env))
    d = len(span(T))
    assert (g, d) == {(1, 1): (14, 15), (3, 1): (14, 14), (13, 4): (13, 13)}[key]
    assert len(span(T + [r])) == d + 1
    return dict(status="line", dimension=d)


def analyze(k, j, h):
    env = {X[i]: h.get(i, 0) for i in I}
    ranks = [A.xreplace(env).to_DM().rank() for A in (B, D)]
    obj = dict(ranks=ranks, point={i: str(x) for i, x in h.items()})
    key = (k, j)
    if sum(ranks) < 5:
        return dict(obj, status="complex")
    assert ranks == [2, 3], (key, ranks)
    if key == (1, 0):
        return dict(obj, status="remaining", dimension=limit_check())
    if key == (3, 0):
        return dict(obj, status="limit")
    if key in [(1, 1), (3, 1), (13, 4)]:
        return dict(obj, **curve(key, h))
    if key == (14, 0):
        # U-orbits of the collinear specialization.
        M = lie_actions(5)[10]
        t = S.Symbol("t")
        y = X[57]
        p = S.Matrix([h.get(i, 0) for i in range(126)])
        assert not any((M * p - p.diff(y) * 2).applyfunc(S.expand))
        return dict(obj, status="higher_torus")
    assert key in [(5, 2), (14, 1)]
    sample = (
        {X[56]: S.Integer(9), X[57]: S.Integer(9)}
        if k == 5
        else {X[57]: S.Integer(0), X[4]: S.Integer(1)}
    )
    q = fpoint(h, sample)
    g = len(span(raw(q)))
    J = span([bracket2(q, {i: F(1)}) for i in range(126)])
    ev = len(span(evaluate(orbit(at(q)))))
    assert (g, len(J), ev) == (14, 112, 10), (key, g, len(J), ev)
    return dict(
        obj,
        status="component",
        dimension=g,
        jacobi_rank=len(J),
        evaluation=ev,
        sample={i: str(v) for i, v in q.items()},
    )


def compute():
    report = {}
    for k in [7, *GRAPHS]:
        results = [analyze(k, j, h) for j, h in enumerate(graphs(k))]
        report[str(k)] = dict(power=cover(k), charts=results)
    return report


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
    print("Verified plane 89, cubic strata of the anchor.")
