#!/usr/bin/env python3
"""Positive radical layers in the (1,0,0) fixed plane of the fivefold."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json, subprocess
import sympy as S
import flint
from verify_fivefold_fixed_planes import (
    X,
    W,
    NN,
    indices,
    jacobi,
    vec,
    span,
    F,
    bracket2,
    raw,
    lie_actions,
    evaluate,
    orbit,
    at,
    rk,
    spans_plane,
    chart,
    tensor_matrix,
    coefficients,
    forms,
    convert,
    eval_alt,
    transform,
    pullback,
    DEST as BASE,
)
from verify_fivefold_plane_pivots import pp, fpoint
from verify_fivefold_plane_algebroid import fmt

DEST = BASE.with_name("fivefold_fixed_100.json")
I = indices(NN[18])
L = lie_actions(5)
Z = S.Matrix([X[i] for i in I])
A, B, N, M = [L[j].extract(I, I) for j in [2, 12, 4, 7]]

s0 = {78: 1, 43: 0, 98: 0}
cases = [
    s0 | {73: 1, 80: 0, 75: 0},
    s0 | {73: 1, 80: 0, 87: 0},
    s0 | {73: 0, 80: 0, 75: 1, 87: 0},
    s0 | dict.fromkeys([73, 80, 75, 87], 0),
]
Z0 = {78: 0, 43: 1, 98: 0, 80: 0, 87: 0, 45: 0}
Z1 = {78: 0, 43: 0, 98: 0, 80: 0, 87: 0}
cases.extend(
    [
        Z0 | {75: 0, 40: 0},
        Z0 | {73: -1, 71: 0},
        Z0 | {73: -1, 75: -1, 40: 0},
        Z1 | {73: 1, 75: 0, 38: 0, 93: 0},
        Z1 | {73: 0, 75: 1, 40: 0, 77: 0},
    ]
)
D = {1: X[75], 4: X[73]}


def rel(i):
    t = D[i]
    return (3 if i == 1 else 1) * (t * t + t) + 1


GRAPHS = {
    "0.0": "{38: x38, 40: x71, 71: x71, 73: 1, 78: 1}",
    "0.1": "{38: x71, 40: x71, 45: x95/3, 52: -x95/3, 71: x71, 73: 1, 77: x95, 78: 1, 82: -x95/3, 93: x95, 95: x95}",
    "0.2": "{38: 2/9, 45: -x95, 47: -4*x95/3, 52: x95, 73: 1, 77: x95, 78: 1, 82: -5*x95, 87: 6*x95, 93: x95, 95: x95}",
    "0.3": "{73: 1, 78: 1, 82: -x87, 87: x87}",
    "0.4": "{38: 1/4, 40: 1/4, 42: 2*x95/3, 45: x95/3, 47: 2*x95/3, 52: -5*x95/3, 54: 32*x95**2/9, 71: 1/4, 73: 1, 77: x95, 78: 1, 82: x95, 87: -8*x95/3, 89: 16*x95**2/3, 91: -2*x95/3, 93: -x95/3, 95: x95, 100: -16*x95**2/9, 102: 32*x95**2/9, 107: -16*x95**2/3, 109: 128*x95**3/27}",
    "0.5": "{45: x95/3, 52: -x95/3, 73: 1, 77: x95, 78: 1, 82: -3*x95, 87: 8*x95/3, 89: -16*x95**2/3, 93: x95, 95: x95, 100: -16*x95**2/9, 102: -32*x95**2/9, 107: 16*x95**2/3, 109: -128*x95**3/27}",
    "1.0": "{36: -x38*x75, 38: x38, 40: x71 + x75, 71: x71, 73: 1, 75: x75, 78: 1}",
    "1.1": "{36: -(x107*x75 + 3*x75*x95**2 + 2*x95**2)/(3*x107), 38: -(-x107 + 6*x75*x95**2 + 3*x95**2)/(3*x107), 40: -x95**2/x107, 42: 2*x95/3, 45: x95*(2*x75 + 1), 52: -x95, 54: x107*x75, 71: -(x107*x75 + x95**2)/x107, 73: 1, 75: x75, 77: x95, 78: 1, 82: -x95, 89: -x107, 91: 2*x95*(3*x75 + 1)/3, 93: x95*(2*x75 + 1), 95: x95, 97: -x107*(3*x75 + 2)/3, 100: -x107*(2*x75 + 1), 102: x107*x75, 107: x107}",
    "1.2": "{36: x36, 38: 3*x36/2, 40: -(27*x36 - 4)/6, 42: 8*x95/21, 45: -3*x95/7, 52: -5*x95/7, 71: -(27*x36 - 8)/6, 73: 1, 75: -2/3, 77: x95, 78: 1, 82: -5*x95/7, 91: -16*x95/21, 93: -x95/7, 95: x95}",
    "1.3": "{38: x71, 40: x71, 45: x95/3, 52: -x95/3, 71: x71, 73: 1, 77: x95, 78: 1, 82: -x95/3, 93: x95, 95: x95}",
    "1.4": "{36: (3*x71 + 1)/27, 38: (3*x71 + 1)/9, 40: (3*x71 - 1)/3, 42: -2*x91, 45: -3*x91/4, 52: 15*x91/4, 71: x71, 73: 1, 75: -1/3, 77: -21*x91/4, 78: 1, 82: 15*x91/4, 91: x91, 93: -9*x91/4, 95: -21*x91/4}",
    "1.5": "{36: 1 - x71, 38: 1 - x71, 40: x71 - 1, 45: -x95, 52: -x95/3, 71: x71, 73: 1, 75: -1, 77: x95, 78: 1, 82: -x95/3, 91: -4*x95/3, 93: -x95/3, 95: x95}",
    "2.0": "{36: -x38, 38: x38, 40: x71, 71: x71, 75: 1, 78: 1}",
    "2.1": "{12: -(x40 - x71)/2, 40: x40, 71: x71, 75: 1, 78: 1}",
    "3.0": "{12: x71*(x82 + x95)/(2*x82), 19: x62 - x82 - x95, 40: -x71*x95/x82, 52: -x95, 62: x62, 69: x82*(2*x62 - 3*x82 - 3*x95)*(2*x62 + x82 + x95)/(8*x71*(x82 + x95)), 71: x71, 77: -x82, 78: 1, 82: x82, 89: -x82**2*(2*x62 - 3*x82 - 3*x95)*(2*x62 + x82 + x95)/(4*x71*(x82 + x95)**2), 95: x95, 107: -x82*x95*(2*x62 - 3*x82 - 3*x95)*(2*x62 + x82 + x95)/(4*x71*(x82 + x95)**2)}",
    "3.1": "{38: x38, 40: x71, 45: -(x38*x82 - x38*x95 + x71*x82 + x71*x95)/(2*x71), 52: x82, 71: x71, 77: x95, 78: 1, 82: x82, 89: (x38*x82 - x38*x95 - 2*x71*x82 - 2*x71*x95)*(x38*x82 - x38*x95 + 2*x71*x82 + 2*x71*x95)/(4*x38**2*x71), 93: -(x38*x82 - x38*x95 - x71*x82 - x71*x95)/(2*x71), 95: x95, 100: (x38*x82 - x38*x95 - 2*x71*x82 - 2*x71*x95)*(x38*x82 - x38*x95 + 2*x71*x82 + 2*x71*x95)/(4*x38*x71**2), 107: -(x38*x82 - x38*x95 - 2*x71*x82 - 2*x71*x95)*(x38*x82 - x38*x95 + 2*x71*x82 + 2*x71*x95)/(4*x38**2*x71)}",
    "4.0": "{36: x36, 38: x36*(x73 + 1)/x71, 43: 1, 71: x71, 73: x73}",
    "4.1": "{36: x95**4*(x73 + 2)/(3*x107**2), 38: -x95**2*(x73 + 2)/(3*x107), 42: 2*x95**3*(x73 - 1)/(3*x107), 43: 1, 47: x73*x95**3/(3*x107), 52: 2*x95*(x73 - 1)/3, 54: -2*x95**2*(x73 - 1)/3, 71: -x95**2*(x73 + 1)/x107, 73: x73, 77: x95, 82: x95*(x73 - 1)/3, 89: -x107, 91: x95**3*(x73 + 5)/(3*x107), 93: -x95*(x73 + 1), 95: x95, 97: -x95**2*(2*x73 + 1)/3, 100: x107*(2*x73 + 1)/3, 102: -x95**2*(x73 - 1)/3, 107: x107, 109: -x107*x95/3}",
    "4.2": "{36: -x71*(x71*x95 + 3*x91)/(4*x95), 38: x71, 42: -(x71*x95 + 3*x91)/3, 43: 1, 47: x71*x95/3, 52: -2*x95/3, 54: x95**2/9, 71: x71, 73: -(5*x71*x95 + 3*x91)/(x71*x95 + 3*x91), 77: x95, 82: -2*x95*(x71*x95 + x91)/(x71*x95 + 3*x91), 91: x91, 93: 4*x71*x95**2/(3*(x71*x95 + 3*x91)), 95: x95, 102: x95**2*(5*x71*x95 + 3*x91)/(9*(x71*x95 + 3*x91))}",
    "4.3": "{36: 2*x38*x71, 38: x38, 42: 16*x38*x71*x93/(x38 - 2*x71), 43: 1, 47: 2*x38*x93*(3*x38 - 2*x71)/(x38 - 2*x71), 52: -4*x38*x93/(x38 - 2*x71), 54: -4*x93**2*(3*x38 - 2*x71)/(x38 - 2*x71), 71: x71, 73: -1/2, 77: 2*x93*(x38 + 2*x71)/(x38 - 2*x71), 82: -x93*(x38 + 2*x71)/(x38 - 2*x71), 91: -2*x71*x93*(7*x38 + 2*x71)/(x38 - 2*x71), 93: x93, 95: 2*x93*(x38 + 2*x71)/(x38 - 2*x71), 102: -2*x93**2*(3*x38 - 2*x71)/(x38 - 2*x71)}",
    "4.4": "{36: 2*x38**2*(x93 + x95)/(x93 - 3*x95), 38: x38, 42: -x38*(x93 + x95), 43: 1, 47: -x38*(x93 - x95)/2, 52: -(x93 + x95)/2, 54: -x93*(x93 - x95)/2, 71: -2*x38*(x93 + x95)/(x93 - 3*x95), 73: -2, 77: x95, 82: -x95, 91: 3*x38*(x93 - x95)*(x93 + x95)/(x93 - 3*x95), 93: x93, 95: x95, 102: -x93*(x93 - x95)}",
    "4.5": "{36: -x71**2*(3*x52 - 2*x95)/(4*x95), 38: -x71*(3*x52 - 2*x95)/(4*x95), 42: -x71*(3*x52 - 2*x95)/3, 43: 1, 47: x71*(3*x52 - 2*x95)*(3*x52 + x95)/(12*x95), 52: x52, 54: -x95*(3*x52 + x95)/9, 71: x71, 77: x95, 82: -x95/3, 91: x71*(x52 - x95), 93: -x95/3, 95: x95}",
    "5.0": "{36: x36, 38: x38, 43: 1, 73: -1}",
    "5.1": "{36: x36, 40: x40, 43: 1, 73: -1, 75: x75}",
    "5.2": "{36: x36, 42: x91*(x75 - 1)/(x75 + 1), 43: 1, 73: -1, 75: x75, 91: x91}",
    "5.3": "{36: x36, 40: -4*x36*x82/x91, 42: (2*x36*x82**2 - x91**2)/x91, 43: 1, 52: x82, 54: x82**2/4, 73: -1, 75: -4*x36*x82**2/x91**2, 77: x82*(4*x36*x82**2 - 3*x91**2)/(2*x91**2), 82: x82, 91: x91, 95: -x82*(4*x36*x82**2 + 3*x91**2)/(2*x91**2), 97: x36*x82**4/x91**2, 102: x82**2/4}",
    "5.4": "{36: x40**2/4, 40: x40, 42: -x40*x95/4, 43: 1, 52: -x95/2, 54: x102, 73: -1, 75: -1, 77: x95/2, 82: -x95/2, 91: x40*x95/2, 95: x95, 97: x102, 102: x102}",
    "5.5": "{36: x36, 40: 4*x36*x95/x91, 42: 6*x36*x95**2/x91, 43: 1, 52: -x95, 54: -(3*x36*x95**2 + x91**2)/(4*x36), 73: -1, 75: 1, 77: 2*x95, 82: -x95, 91: x91, 95: x95, 97: (3*x36*x95**2 + x91**2)/(4*x36), 102: -(3*x36*x95**2 + x91**2)/(4*x36)}",
    "5.6": "{36: x36, 43: 1, 54: x102, 73: -1, 75: 1, 91: x91, 97: -x102, 102: x102}",
    "5.7": "{36: x36, 40: x40, 42: x42, 43: 1, 54: x102, 73: -1, 75: -1, 97: x102, 102: x102}",
    "6.0": "{36: x36, 42: 2*x36*x95/x71, 43: 1, 52: -x95/2, 54: x95**2*(16*x36 - 3*x71**2)/(16*x71**2), 71: x71, 73: -1, 75: -1, 77: x95/2, 82: -x95/2, 91: -3*x71*x95/4, 95: x95, 97: x95**2*(16*x36 - 3*x71**2)/(16*x71**2), 102: x95**2*(16*x36 - 3*x71**2)/(16*x71**2)}",
    "6.1": "{36: x36, 42: x42, 43: 1, 54: x102, 73: -1, 75: -1, 97: x102, 102: x102}",
    "7.0": "{40: x40, 42: -x40*x95/3, 45: x95/3, 52: -x95/3, 71: -x40*(3*x82 - 2*x95)/(4*x95), 73: 1, 77: x95, 82: x82, 91: -x40*(3*x82 - 2*x95)/12, 95: x95, 102: x95*(3*x82 + x95)/9}",
    "8.0": "{12: x12, 36: x36, 71: x71, 75: 1}",
    "8.1": "{36: 4*x71**2*x93*(2*x93 + x95)/(2*x93 - x95)**2, 42: -4*x71*x93*(2*x93 + x95)/(2*x93 - x95), 45: -x93, 52: x93, 71: x71, 75: 1, 82: x93, 91: -x71*(10*x93**2 + x93*x95 + x95**2)/(2*x93 - x95), 93: x93, 95: x95, 97: 3*x93*(3*x93 + x95)}",
    "8.2": "{36: x36, 42: x91, 45: -x95/2, 52: x95/2, 75: 1, 82: x95/2, 91: x91, 93: x95/2, 95: x95, 97: 15*x95**2/4}",
}


def prove(vv, eq, covers, index):
    code = [
        f"ring r=0,({fmt(vv)},w),dp;",
        "option(redSB);",
        f"ideal J=std(ideal({fmt(eq)}));",
        "ideal K=1;",
    ]
    for j, row in enumerate(covers):
        cuts, den = [], set()
        sy = set(vv) - set(row)
        for x, g in row.items():
            assert x in vv and g.free_symbols <= sy
            f, d = S.cancel(x - g).as_numer_denom()
            cuts.append(f)
            if d.free_symbols:
                den.add(d)
        if index in [1, 4] and j == 1:
            cuts.append(rel(index))
        c = fmt(cuts)
        y = (
            f"eliminate(ideal({c},w*({fmt([S.prod(den)])})-1),w)"
            if den
            else f"ideal({c})"
        )
        code.extend(
            [
                f"ideal H{j}=std({y});",
                f'if(size(reduce(J,H{j}))){{"FAIL";}}',
                f"K=intersect(K,H{j});",
            ]
        )
    code += [
        "K=std(K);int i;int b;poly t;",
        "for(i=1;i<=size(K);i++){",
        "t=reduce(K[i],J);",
        "for(b=0;b<=8;b++){if(t==0){break;}t=reduce(t^2,J);}",
        '"SQUARE",b;',
        '}"DONE";quit;',
    ]
    p = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(code) + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    out = [
        line.split()
        for line in (p.stdout + p.stderr).splitlines()
        if line and not line.startswith("//")
    ]
    assert out[-1] == ["DONE"] and all(
        v[0] == "SQUARE" and int(v[1]) <= 8 for v in out[:-1]
    ), out[:10]
    return max([int(v[1]) for v in out[:-1]] + [0])


def cover(i, gs, allj):
    assert list(gs) == [f"{i}.{j}" for j in range(len(gs))]
    ps = gs.values()
    fix = {X[k]: S.sympify(v) for k, v in cases[i].items()}
    vv = [X[k] for k in I if X[k] not in fix]
    eq = [S.expand(f.xreplace(fix)) for f in allj]
    rr = []
    for h in ps:
        full = {X[k]: h.get(k, S.Integer(0)) for k in I}
        assert all(
            not S.cancel(full[x] - S.sympify(y).xreplace(full)) for x, y in fix.items()
        )
        rr.append({x: full[x] for x in vv if full[x] != x})
    power = prove(vv, eq, rr, i)
    assert power <= 2
    return dict(key=i, size=len(gs), power=power)


g = S.eye(5)
g[0, 0] = g[3, 3] = 0
g[0, 3] = 1
g[3, 0] = -1


def invert(h):
    u = pullback(5, g, h)
    if u.get(78):
        v = transform(u, 4, -1)
        v = {i: z * (-1) ** abs(W[i][1]) for i, z in v.items()}
        if v.get(87):
            v = transform(v, 12, S.cancel(v.get(75, 0) / v[87]))
        return {i: S.cancel(z) for i, z in v.items() if S.cancel(z)}
    return u


K = ["0.2", "0.4", "1.1", "1.2", "1.3", "8.2"]


def point(k, h):
    sub = {X[j]: S.Integer(0) for j in I}
    sub[X[95]] = S.Integer(1)
    sub[X[107]] = S.Integer(1)
    if k == "1.1":
        sub[X[95]] = S.Integer(0)
        del sub[X[75]]
    if k == "8.2":
        sub[X[36]] = S.Integer(1)
    return {i: z for i, x in h.items() if (z := x.xreplace(sub))}


def action(allj):
    ids = [43, 98, 73, 80, 75, 87, 78]
    x, y, z, v, r, s, h = [X[j] for j in ids]

    def sub(T, a):
        return T.extract([I.index(i) for i in a], range(len(I))) * Z

    assert sub(A, ids) == S.Matrix([0, x, 0, z, 0, -r, 0])
    assert sub(B, ids) == S.Matrix([y, 0, v, 0, -s, 0, 0])
    assert sub(N, ids) == S.Matrix([h, 0, h, 0, -h, 0, 0])
    assert sub(M, ids) == S.Matrix([0, h, 0, h, 0, h, 0])
    w = pullback(5, g, {i: X[i] for i in I})
    assert [w[i] for i in ids] == [z, v, x, y, r, s, h]
    assert sub(N, [40, 71, 38, 45, 93, 77]) == S.Matrix([r - x, z - r, x + z, v, y, v])
    assert sub(M, [40, 71, 38, 45, 93, 77]) == S.Matrix([0, 0, 0, x, z, -r])
    # Upper Jacobi equations after killing x78.
    eq = [
        f
        for f in allj
        if f.free_symbols <= {X[j] for j in I if W[j][2] >= 0}
        and any(term.free_symbols <= {x, y, z, v, r, s} for term in S.Add.make_args(f))
    ]
    assert len(eq) == 5
    high = [S.expand(f.subs({h: 0, y: 0})) for f in eq]
    assert high == [
        S.expand(f)
        for f in (
            -2 * r * (z + x),
            -2 * (z * s + x * v + 2 * x * s),
            2 * (2 * z * s + r * v - x * v + x * s),
            2 * (z * s - r * v + x * s),
            -2 * v * s,
        )
    ]
    return dict(positive=ids, equations=[str(f) for f in high])


def quadratic_rank(C, i):
    t = D[i]
    a = C.subs(t, 0)
    b = C.diff(t)
    assert not any(b.diff(t))
    e = 3 if i == 1 else 1
    r = rk(a.row_join(-b / e).col_join(b.row_join(a - b)))
    assert r % 2 == 0
    return r // 2


def torus(h, k):
    p = vec(h)
    if k.startswith("3."):
        y = S.Matrix.hstack(L[2] * p, L[12] * p, (L[2] * L[12] - L[12] * L[2]) * p)
        ((a, b, c),) = y.nullspace()
        assert S.cancel(a * b + c * c) != 0
        return dict(status="semisimple")
    if k == "4.1":
        p = p.subs({X[107]: 1, X[95]: 1})
        rank = lambda x: quadratic_rank(x, 4)
    else:
        rank = rk
    for root in [12, 2]:
        Y = S.Matrix.hstack(*(L[i] * p for i in [root, 4, 7]))
        E = S.Matrix.hstack(p, Y, *(L[i] * p for i in [5, 9, 14]))
        r, s = rank(Y), rank(E)
        if 4 + r - s >= 2:
            return dict(status="higher", root=root, ranks=[r, s])


LINES = {
    "0.3": {15: 7, 6: 1, 11: -7, 8: 1},
    "5.6": {113: 1, 50: 1},
    "5.7": {22: 1, 1: -1},
    "6.1": {22: 1, 1: -1},
}


def exclude(k, h):
    if not spans_plane(h):
        return dict(status="collinear")
    if k not in LINES:
        y = torus(h, k)
        assert y, k
        return y
    p = vec(h)
    xs = sorted(p.free_symbols, key=str)
    C = S.Matrix.hstack(*(T * p for T in L), p, p.jacobian(xs))
    assert rk(C) == 15
    vals = {x: S.Integer(7 + 11 * j) for j, x in enumerate(xs)}
    z = fpoint(h, vals)
    w = {i: F(x) for i, x in LINES[k].items()}
    assert not bracket2(z, z) and not bracket2(z, w) and not bracket2(w, w)
    T = span(raw(z) + [z])
    assert len(T) == 15 and T.add(w, 500)[0]
    return dict(status="transverse", direction=LINES[k])


def algebraic(p):
    u = X[75]
    rows = {}
    for j in range(126):
        for k in p:
            for y, w in pp(*sorted([j, k])).items():
                d = rows.setdefault(y, {})
                d[j] = d.get(j, 0) + p[k] * S.Rational(str(w))
    J = S.SparseMatrix(
        len(rows),
        126,
        {(a, b): c for a, row in enumerate(rows.values()) for b, c in row.items()},
    )
    C = S.Matrix.hstack(*(T * vec(p) for T in L))

    def ev(h):
        rows = eval_alt(orbit(at(h)))
        return S.Matrix(
            [[S.Rational(str(row.get(i, 0))) for i in range(15)] for row in rows]
        )

    E = ev({i: v.subs(u, 0) for i, v in p.items()}) + u * ev(
        {i: v.diff(u) for i, v in p.items()}
    )
    return [quadratic_rank(W, 1) for W in [C, C.row_join(vec(p)), J, E]]


DUP = {
    "0.2": "0.2",
    "0.4": "0.5",
    "1.1": "1.1",
    "1.2": "1.4",
    "1.3": "1.5",
    "8.2": "8.2",
}


def regular(k, gs):
    p = point(k, gs[k])
    if k == "1.1":
        ranks = algebraic(p)
    else:
        z = {i: F(str(x)) for i, x in p.items()}
        assert not bracket2(z, z)
        a = raw(z)
        ranks = [
            len(span(a)),
            len(span(a + [z])),
            len(span([bracket2(z, {i: F(1)}) for i in range(126)])),
            len(span(evaluate(orbit(at(z))))),
        ]
    assert ranks == [14, 15, 111, [9, 10, 10, 10, 9, 9][K.index(k)]], (k, ranks)
    if ranks[-1] == 9:
        M = tensor_matrix(p)
        d, t, r, n, v = forms([convert(chart, f) for f in coefficients(M)])
        assert d and not ((n + r) if k == "1.3" else (n * t - t * t + v))
    y = invert(p)
    if k == "8.2":
        y = transform(y, 7, -1)
    sub = {X[i]: S.sympify(y.get(i, 0)) for i in I}
    h = gs[DUP[k]]
    for i in I:
        z = S.cancel(S.sympify(h.get(i, 0)).xreplace(sub) - sub[X[i]])
        if k == "1.1":
            z = S.rem(z, rel(1), X[75])
        assert not z, (k, i, z)
    if k == "1.1":
        assert y[75] == -1 - X[75]
    if k in ["0.2", "0.4"]:
        assert (y[95], y[87]) == ((-1, -6) if k == "0.2" else (1, S.Rational(8, 3)))
    if k in ["0.2", "8.2"]:
        m, r = (S.I, S.I) if k == "0.2" else (S.Integer(1), -1)
        g1 = S.diag(1, m, r, 1, 1 / m)
        assert pullback(5, g1, y) == {i: -x for i, x in p.items()}
    return dict(
        status="component",
        image=DUP[k],
        point={int(i): str(x) for i, x in p.items()},
        ranks=ranks,
    )


def values():
    ctx = flint.fmpq_mpoly_ctx.get(tuple("ABCDEFGHIJ"))
    d, t, r, n, v = forms(ctx.gens())
    f = (n * t - t * t + v) // (d * d)
    a, b, c, x, l, y, z, u, w, h = ctx.gens()
    p0, p1, p2, p3, p4 = (
        c * h - y * w + z * u,
        -b * h + x * w - l * u,
        a * h - x * z + l * y,
        -a * w + b * z - c * l,
        a * u - b * y + c * x,
    )
    assert f == -(p0 * p4 * p4 - p1 * p3 * p4 + p2 * p3 * p3)
    assert (
        f * d * d == n * t - t * t + v
        and f % d
        and len(f) == 61
        and f.total_degree() == 6
    )
    _, b, _, x, _, y, z, _, w, h = ctx.gens()
    assert f.compose(0 * b, b, 0 * b, x, 0 * b, y, z, 0 * b, w, h) == b * b * (
        x * z**3 + w * y**3 + (b * h - x * w) * y * z
    )
    return dict(terms=len(f), degree=int(f.total_degree()))


def compute():
    gs = {k: S.sympify(v) for k, v in GRAPHS.items()}
    assert NN[18] == (1, 0, 0)
    assert len(gs) == 36 and gs["0.1"] == gs["1.3"]
    h = gs["8.2"]
    b = X[95]
    p = vec(h)
    d = (L[12] - b * L[4] / 2) * p
    assert d == 4 * b * b * p.diff(X[91]) + 2 * X[91] * p.diff(X[36])
    allj = jacobi(I)
    cuts = [
        cover(i, {k: v for k, v in gs.items() if k.startswith(f"{i}.")}, allj)
        for i in range(9)
    ]
    records = {}
    for k, h in gs.items():
        if k in K:
            records[k] = regular(k, gs)
        elif k in DUP.values() or k == "0.1":
            records[k] = dict(status="duplicate")
        else:
            records[k] = exclude(k, h)
    return dict(
        action=action(allj),
        cuts=cuts,
        records=records,
        values=values(),
        totals=Counter(r["status"] for r in records.values()),
    )


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--certificate", type=Path, default=DEST)
    a = cli.parse_args()
    assert __debug__
    s = json.dumps(compute(), sort_keys=True, indent=2) + chr(10)
    if a.write:
        a.certificate.write_text(s)
    assert a.certificate.read_text() == s
    print("Verified the positive strata of fixed plane (1,0,0).")
