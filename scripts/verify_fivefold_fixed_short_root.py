#!/usr/bin/env python3
"""Y5, the pointwise torus (1,1,0). Certify all graphs and six components."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json
import sympy as S

from verify_fivefold_fixed_planes import (
    DEST as OLD,
    NN,
    indices,
    jacobi,
    vec,
    prove,
    W,
    X,
    lie_actions,
    spans_plane,
    rk,
    F,
    span,
    raw,
    bracket2,
    at,
    orbit,
    evaluate,
    eval_alt,
    pullback,
    tensor_matrix,
    chart,
    forms,
    convert,
    coefficients,
)
from verify_fivefold_plane_values import a, b, c, d, e, normal

DEST = OLD.with_name("fivefold_fixed_short_root.json")
I = indices(NN[15])
J = jacobi(I)
VERTICAL = (29, 32, 48)


def cuts():
    out = [
        {78: k, **{i: int(i == j) for i in VERTICAL}} for k in (0, 1) for j in (29, 32)
    ]
    row = {78: 1, **dict.fromkeys(VERTICAL, 0)}
    for i, j, m in [(20, 44, {19: X[45]}), (33, 49, {52: 0}), (60, 74, {77: 0})]:
        for y in (0, 1):
            out.append({**row, i: 1, j: y, **m})
        row.update({i: 0, j: 0, **m})
    out.append({**row, 66: 1, 111: 0})
    return out


def sl2():
    assert NN[15] == (1, 1, 0) and len(I) == 26
    E, G = (lie_actions(5)[i].extract(I, I) for i in [10, 13])
    z = S.Matrix([X[i] for i in I])
    assert not (E * z)[I.index(78)] and not (G * z)[I.index(78)]
    assert [(E * z)[I.index(i)] for i in VERTICAL] == [X[48], 2 * X[29], 0]
    assert [(G * z)[I.index(i)] for i in VERTICAL] == [X[32], 0, 2 * X[29]]
    for i, h, j in [
        (20, X[19] - X[45], -X[44]),
        (33, -X[52], -X[49]),
        (60, X[77], X[74]),
    ]:
        triple = S.Matrix([X[i], h, j])
        assert triple.jacobian(z) * E * z == S.Matrix([h, 2 * j, 0])
        assert triple.jacobian(z) * G * z == S.Matrix([0, 2 * X[i], h])
    quartic = S.Matrix([((E**i) * z)[I.index(66)] for i in range(5)])
    assert quartic[-1] and not (quartic[-1] / X[111]).free_symbols
    assert ((E**5) * z)[I.index(66)] == 0
    assert quartic.jacobian(z) * G * z == S.Matrix(
        [i * (5 - i) * quartic[i - 1] for i in range(5)]
    )
    fix = {X[i]: S.sympify(y) for i, y in cuts()[-1].items() if i not in (66, 111)}
    linear = [
        f.xreplace(fix)
        for f in J
        if f.has(X[78]) and not f.has(*(X[i] for i in VERTICAL))
    ] + [v.xreplace(fix) for v in quartic]
    Z = S.linear_eq_to_matrix(linear, list(z))[0]
    M = S.Matrix([X[i].xreplace(fix) for i in I if W[i][0]])
    assert S.linear_eq_to_matrix(list(M), list(z))[0].col_join(Z).rank() == Z.rank()


GRAPHS = {
    "0.0": "{19: x93/3, 29: 1, 45: x93/3, 52: 2*x93/3 - x95, 62: -x93/3, 77: -2*x93/3 + x95, 82: 4*x93/3 - x95, 93: x93, 95: x95}",
    "0.1": "{19: x95/4, 29: 1, 33: x96/5, 45: x95/4, 52: -x95/2, 60: x96/5, 62: -x95/4, 63: x96/5, 65: x96/5, 66: 8*x96**2/(25*x95), 77: x95/2, 93: 3*x95/4, 95: x95, 96: x96}",
    "0.2": "{19: -x93, 29: 1, 45: -x93, 52: -2*x93 - x95, 62: -3*x93, 77: 2*x93 + x95, 82: -4*x93 - x95, 93: x93, 95: x95}",
    "0.3": "{19: -x93, 29: 1, 45: -x93, 52: 6*x93 - x95, 62: x93, 77: -6*x93 + x95, 82: 4*x93 - x95, 93: x93, 95: x95}",
    "0.4": "{19: -x93, 29: 1, 45: -x93, 52: -2*x93 - x95, 62: x93, 77: 2*x93 + x95, 82: 4*x93 - x95, 93: x93, 95: x95}",
    "0.5": "{19: x95/4, 29: 1, 33: x96, 45: x95/4, 52: -x95/2, 60: x96, 62: 3*x95/4, 63: x96, 65: 5*x96, 66: 8*x96**2/x95, 77: x95/2, 93: -x95/4, 95: x95, 96: x96}",
    "0.6": "{19: x95/2, 29: 1, 45: x95/2, 62: 3*x95/2, 65: x65, 81: x81, 82: x95, 93: -x95/2, 95: x95}",
    "0.7": "{19: x95/2, 29: 1, 45: x95/2, 62: -x95/2, 82: x95, 93: 3*x95/2, 95: x95, 96: x96, 112: x112}",
    "0.8": "{19: x93, 29: 1, 45: -x93, 52: -2*x93 - x95, 62: -x93, 77: 6*x93 + x95, 82: -x95, 93: x93, 95: x95}",
    "0.9": "{19: -3*x93, 29: 1, 45: -x93, 52: -2*x93 - x95, 62: -x93, 77: -2*x93 + x95, 82: -x95, 93: x93, 95: x95}",
    "0.10": "{19: x93, 29: 1, 45: -x93, 52: 6*x93 - x95, 62: -x93, 77: -2*x93 + x95, 82: -x95, 93: x93, 95: x95}",
    "0.11": "{19: x93, 29: 1, 45: 3*x93, 52: -2*x93 - x95, 62: -x93, 77: -2*x93 + x95, 82: -x95, 93: x93, 95: x95}",
    "0.12": "{19: -x93, 29: 1, 45: -x93, 49: -x112, 52: -2*x93, 62: -3*x93, 74: x112, 77: 2*x93, 81: -5*x112, 82: -4*x93, 92: -x112, 93: x93, 111: 2*x112**2/x93, 112: x112}",
    "0.13": "{19: x93/3, 29: 1, 45: x93/3, 49: -x112/5, 52: 2*x93/3, 62: -x93/3, 74: x112/5, 77: -2*x93/3, 81: -x112/5, 82: 4*x93/3, 92: -x112/5, 93: x93, 111: -6*x112**2/(25*x93), 112: x112}",
    "0.14": "{19: -x93, 29: 1, 45: -x93, 62: x93, 65: x65, 66: x66, 81: (-x65**2*x96 + 8*x65*x66*x93)/x66**2, 82: (-x65*x96 + 6*x66*x93)/x66, 93: x93, 95: (x65*x96 - 2*x66*x93)/x66, 96: x96, 111: (x65**2*x96**2 - 8*x65*x66*x93*x96)/x66**3, 112: (x65*x96**2 - 8*x66*x93*x96)/x66**2}",
    "0.15": "{19: 3*x95/2, 29: 1, 33: -x96, 45: 3*x95/2, 49: -x95**2/x96, 60: -x96, 62: x95/2, 63: -x96, 65: x96, 66: -2*x96**2/x95, 74: x95**2/x96, 81: x95**2/x96, 82: x95, 92: -x95**2/x96, 93: x95/2, 95: x95, 96: x96, 111: 2*x95**3/x96**2, 112: -x95**2/x96}",
    "0.16": "{19: -x95/2, 29: 1, 33: x96, 45: -x95/2, 49: (4*x66*x95*x96 - 4*x96**3)/x66**2, 52: (2*x66*x95 - 4*x96**2)/x66, 60: x96, 62: x95/2, 63: x96, 65: x96, 66: x66, 74: (-4*x66*x95*x96 + 4*x96**3)/x66**2, 77: (-2*x66*x95 + 4*x96**2)/x66, 81: (4*x66*x95*x96 - 4*x96**3)/x66**2, 82: x95, 92: (4*x66*x95*x96 - 4*x96**3)/x66**2, 93: x95/2, 95: x95, 96: x96, 111: (-16*x66*x95*x96**2 + 16*x96**4)/x66**3, 112: (-4*x66*x95*x96 + 4*x96**3)/x66**2}",
    "1.0": "{20: -x65/2 + x96/2, 32: 1, 33: x96, 60: -x65 + 2*x96, 63: -x65/2 - x96/2, 65: x65, 96: x96}",
    "1.1": "{20: x65/2 - x96/2, 32: 1, 33: x96, 60: x65, 63: -x65/2 - x96/2, 65: x65, 96: x96}",
    "1.2": "{20: -x65/2 + x96/2, 32: 1, 33: 2*x65 - x96, 60: x65, 63: -x65/2 - x96/2, 65: x65, 96: x96}",
    "1.3": "{19: -x93, 32: 1, 33: -x96, 45: -x93, 52: 2*x93, 60: -x96, 62: x93, 63: x96, 65: x96, 66: x66, 77: -2*x93, 93: x93, 96: x96}",
    "1.4": "{32: 1, 33: -x63, 60: -x63, 63: x63, 65: x63**2/x96, 66: x66, 96: x96}",
    "1.5": "{19: (-3*x65*x82 - x82*x96)/(10*x65 - 2*x96), 32: 1, 33: x65, 45: (-3*x65*x82 - x82*x96)/(10*x65 - 2*x96), 52: 8*x65*x82/(5*x65 - x96), 60: x65, 62: (3*x65*x82 + x82*x96)/(10*x65 - 2*x96), 63: -3*x65/2 + x96/2, 65: x65, 66: (5*x65**2 - 6*x65*x96 + x96**2)/(8*x82), 77: -8*x65*x82/(5*x65 - x96), 82: x82, 93: (11*x65*x82 - 7*x82*x96)/(10*x65 - 2*x96), 95: (-11*x65*x82 - x82*x96)/(5*x65 - x96), 96: x96}",
    "1.6": "{19: -x93, 32: 1, 33: x96, 45: -x93, 52: 16*x93*x96/(x65 + 3*x96), 60: x96, 62: (-7*x65*x93 + 11*x93*x96)/(x65 + 3*x96), 63: x65/2 - 3*x96/2, 65: x65, 66: (-x65**2 - 2*x65*x96 + 3*x96**2)/(16*x93), 77: -16*x93*x96/(x65 + 3*x96), 82: (-2*x65*x93 + 10*x93*x96)/(x65 + 3*x96), 93: x93, 95: (-2*x65*x93 - 22*x93*x96)/(x65 + 3*x96), 96: x96}",
    "1.7": "{19: -x93, 32: 1, 33: x96, 45: -x93, 52: -4*x93*x96/x63, 60: x96, 62: x93, 63: x63, 65: x96, 66: (x63**2 + x63*x96)/(4*x93), 77: 4*x93*x96/x63, 82: 2*x93, 93: x93, 95: (-2*x63*x93 + 4*x93*x96)/x63, 96: x96}",
    "1.8": "{19: x95/2, 32: 1, 45: x95/2, 62: -x95/2, 63: x63, 66: x66, 82: -x95, 93: -x95/2, 95: x95}",
    "1.9": "{19: -x93, 32: 1, 33: -x63, 45: -x93, 52: 8*x63*x93/(3*x63 + x96), 60: -x63, 62: x93, 63: x63, 65: x96, 66: (3*x63**2 + 4*x63*x96 + x96**2)/(8*x93), 77: -8*x63*x93/(3*x63 + x96), 82: (2*x63*x93 - 2*x93*x96)/(3*x63 + x96), 93: x93, 95: (-6*x63*x93 + 6*x93*x96)/(3*x63 + x96), 96: x96}",
    "1.10": "{19: x93 - x95, 32: 1, 33: (6*x93*x96 - 7*x95*x96)/(2*x93 - 5*x95), 45: x93 - x95, 49: (4*x93**2 - 12*x93*x95 + 5*x95**2)/(4*x96), 52: 2*x93 - 3*x95, 60: (6*x93*x96 - 7*x95*x96)/(2*x93 - 5*x95), 62: x93, 63: x96, 65: x96, 66: (-16*x93*x96**2 + 24*x95*x96**2)/(4*x93**2 - 20*x93*x95 + 25*x95**2), 74: (-4*x93**2 + 12*x93*x95 - 5*x95**2)/(4*x96), 77: -2*x93 + 3*x95, 81: (-4*x93**2 + 12*x93*x95 - 5*x95**2)/(4*x96), 82: x95, 92: (-4*x93**2 + 12*x93*x95 - 5*x95**2)/(4*x96), 93: x93, 95: x95, 96: x96, 112: (4*x93**2 - 12*x93*x95 + 5*x95**2)/(4*x96)}",
    "1.11": "{19: (x63*x96 - x66*x93)/x66, 32: 1, 45: (x63*x96 - x66*x93)/x66, 62: (6*x63**2*x96 - 7*x63*x66*x93 + x63*x96**2 - x66*x93*x96)/(x63*x66 - x66*x96), 63: x63, 65: (7*x63*x96 - 8*x66*x93)/(x63 - x96), 66: x66, 82: (2*x63*x96 - 2*x66*x93)/x66, 92: (7*x63**2*x96**2 - 8*x63*x66*x93*x96)/(x63*x66**2 - x66**2*x96), 93: x93, 95: (2*x63**2*x96 - 2*x63*x66*x93 + 5*x63*x96**2 - 6*x66*x93*x96)/(x63*x66 - x66*x96), 96: x96}",
    "4.0": "{20: 1, 33: x96, 60: x96 + 2/3, 63: -x96 - 1/3, 65: x96 + 2/3, 78: 1, 96: x96}",
    "5.0": "{19: 1, 20: 1, 33: -x112 - 2/3, 44: 1, 45: 1, 49: -x112 - 2/3, 60: -x112, 62: 1/3, 63: x112 + 1/3, 65: -x112, 74: x112, 78: 1, 81: -x112 - 2/3, 82: -2/3, 92: x112 + 1/3, 93: 1/3, 95: -2/3, 96: -x112 - 2/3, 112: x112}",
    "5.1": "{19: -1, 20: 1, 33: -x112 - 2/3, 44: 1, 45: -1, 49: -x112 - 2/3, 60: -x112, 62: -1/3, 63: x112 + 1/3, 65: -x112, 74: x112, 78: 1, 81: -x112 - 2/3, 82: 2/3, 92: x112 + 1/3, 93: -1/3, 95: 2/3, 96: -x112 - 2/3, 112: x112}",
    "5.2": "{19: 1, 20: 1, 33: -x112 - 2, 44: 1, 45: 1, 49: -x112 - 2, 60: -x112 - 4, 62: -1, 63: x112 + 3, 65: -x112, 66: 4, 74: x112 + 4, 78: 1, 81: -x112 - 6, 82: -2, 92: x112 + 3, 93: -1, 95: -2, 96: -x112 - 6, 111: -4, 112: x112}",
    "5.3": "{19: -1, 20: 1, 33: -x112 - 2, 44: 1, 45: -1, 49: -x112 - 2, 60: -x112 - 4, 62: 1, 63: x112 + 3, 65: -x112, 66: -4, 74: x112 + 4, 78: 1, 81: -x112 - 6, 82: 2, 92: x112 + 3, 93: 1, 95: 2, 96: -x112 - 6, 111: 4, 112: x112}",
    "6.0": "{33: 1, 60: 1, 63: -1, 65: 1, 66: x66, 78: 1, 96: 1}",
    "7.0": "{33: 1, 49: 1, 60: 1, 63: -1, 65: 1, 74: -1, 78: 1, 81: 1, 92: -1, 96: 1, 112: -1}",
    "10.0": "{66: 1, 78: 1}",
}


def cover(graphs):
    out = []
    for j, row in enumerate(cuts()):
        fix = {X[i]: S.sympify(y) for i, y in row.items()}
        vv = [X[i] for i in I if i not in row]
        eq = [v for f in J if (v := S.expand(f.xreplace(fix)))]
        rows = []
        for k, h in graphs.items():
            if not k.startswith(f"{j}."):
                continue
            sy = {i for i in h if h[i] == X[i]}
            assert sy <= set(I) - set(row) and set(h) <= set(I)
            im = {X[i]: h.get(i, S.S.Zero) for i in I}
            assert all(not S.cancel(im[x] - y.xreplace(im)) for x, y in fix.items())
            rows.append({x: im[x] for x in vv if x != im[x]})
        out.append([len(rows), prove(vv, eq, rows)])
    assert sum(x for x, _ in out) == len(graphs)
    return out


def sample(h):
    return {
        x: S.Integer(7 + 11 * j)
        for j, x in enumerate(sorted(vec(h).free_symbols, key=str))
    }


def torus(k, h):
    z = vec(h)
    L = lie_actions(5)
    if k[0] in ("5", "7"):
        assert (L[10] + L[13]) * z == S.zeros(126, 1)
        return "torus"
    if k in {"1.4", "1.5", "1.6", "1.7", "1.9"}:
        e = L[10] * z
        r = rk(S.Matrix.hstack(z, e, *(L[i] * z for i in [5, 9, 14])))
        assert 4 + int(any(e)) - r == 2
        return "torus"


def check_point(p):
    assert set(p) <= set(I)
    sub = {X[i]: p.get(i, 0) for i in I}
    assert all(not S.cancel(f.xreplace(sub)) for f in J)


def exclude(k, h):
    z = vec(h)
    u = sorted(z.free_symbols, key=str)
    grad = z.jacobian(u)
    L = lie_actions(5)
    D = S.Matrix.hstack(*(A * z for A in L), z, grad)
    if k.startswith("1."):
        for i in [5, 9, 14, 10]:
            y = L[i] * z
            y -= z * y[32]
            residual = y - grad * S.Matrix([y[int(str(x)[1:])] for x in u])
            assert all(not S.cancel(f) for f in residual)
        bound = 12 + len(u)
    else:
        assert k == "6.0"
        bound = rk(D)
    t = S.Symbol("t")
    if k == "1.8":
        p, q, r = X[63], X[66], X[95]
        extra = {29: t / 2, 62: t * p, 65: t * q, 81: p * t * t - 2 * r * t, 82: t * p}
    elif k == "1.10":
        p, q, r = X[93], X[95], X[96]
        extra = {29: 2 * t * r * (2 * p - 3 * q), 48: t * (2 * p - q) * (2 * p - 5 * q)}
    elif k == "1.11":
        extra = {29: t * X[66], 48: 2 * t * X[63]}
    else:
        r = -t * t / 2
        s = r * (2 - t)
        extra = {
            19: -r / 2,
            20: -t / 4,
            44: r - s / 2,
            45: -r / 2,
            49: -2 * r,
            60: t / 2,
            62: r / 2,
            63: -t / 4,
            65: -t / 2,
            74: 4 * r - s,
            81: -6 * r + 2 * s,
            82: r,
            92: 3 * r - s / 2,
            93: r / 2,
            95: r,
            96: t,
            111: -4 * r**2,
            112: s,
        }
    y = z + vec(extra)
    assert y.subs(t, 0) == z
    point = sample(h) if k != "6.0" else {X[66]: S.S.One}
    if k == "6.0":
        y = y.xreplace(point)
    check_point({i: y[i] for i in I})
    A = D.xreplace(point)
    assert (
        rk(A) == bound
        and rk(A.row_join(y.diff(t).subs(t, 0).xreplace(point))) == bound + 1
    )
    if k == "6.0":
        assert bound == rk(A[:, :16]) == 14
    return f"excluded:{bound}"


def smooth(h, specialization=None):
    z = vec(h)
    sub = sample(h) if specialization is None else specialization
    p = {i: F(str(y)) for i in I if (y := z[i].xreplace(sub))}
    assert not bracket2(p, p)
    cols = raw(p)
    d = len(span([bracket2(p, {i: F(1)}) for i in range(126)]))
    assert (len(span(cols)), len(span(cols + [p]))) == (14, 15)
    grad = [{i: F(str(y)) for i in I if (y := z[i].diff(x).xreplace(sub))} for x in sub]
    r = len(span(cols + [p] + grad))
    assert r == 126 - d
    ev = [len(span(m(orbit(at(p))))) for m in (evaluate, eval_alt)]
    return [r, max(ev)]


def in_graph(q, h):
    sub = {X[i]: q.get(i, S.S.Zero) for i in I}
    assert all(not S.cancel(q.get(i, 0) - h.get(i, S.S.Zero).xreplace(sub)) for i in I)


def orbits(gs):
    switch = S.eye(5)[[1, 0, 2, 4, 3], :]
    w = S.Matrix(
        [
            [0, 0, 0, 1, 0],
            [0, 0, 0, 0, 1],
            [0, 0, 1, 0, 0],
            [-1, 0, 0, 0, 0],
            [0, -1, 0, 0, 0],
        ]
    )
    A = switch * S.diag(1, 1, S.I, 1, 1)
    B = w * S.diag(-1, 1, S.I, -1, 1)
    P = {
        i: v.xreplace({X[95]: S.Integer(4), X[96]: S.Integer(5)})
        for i, v in gs["0.1"].items()
    }
    Q = {i: v.xreplace({X[95]: S.S.One, X[96]: S.S.One}) for i, v in gs["0.15"].items()}
    assert smooth(P) == [15, 9] and smooth(Q) == [15, 8]
    for m, k in [(A, "0.12"), (B, "0.13"), (A * B, "0.5")]:
        r = pullback(5, m, P)
        in_graph({i: v / r[29] for i, v in r.items()}, gs[k])
        assert r != {i: y * r[29] for i, y in P.items()}
    assert pullback(5, A, Q) == Q and pullback(5, B, Q) == {i: -v for i, v in Q.items()}
    assert pullback(5, A * B, Q) == {i: -v for i, v in Q.items()}
    assert A * A == S.diag(1, 1, -1, 1, 1) and B * B == -S.eye(5)
    assert (A * B) ** 2 == S.eye(5)
    # The two 16-dimensional graphs differ by exchange of horizontal axes.
    in_graph(pullback(5, A, gs["0.6"]), gs["0.7"])
    # The old L point, after division by 32.
    r = S.sqrt(2) / 64
    L = {32: S.S.One, 19: r, 45: r, 52: -2 * r, 62: -r, 66: 8 * r, 77: 2 * r, 93: -r}
    in_graph(L, gs["1.3"])
    return P, Q


def fibers(P, Q):
    U, V, t, u = S.symbols("U V t u")
    out = []
    for j, p in enumerate([P, Q]):
        M = tensor_matrix(p)
        D, T, r, N, f = forms([convert(chart, x) for x in coefficients(M)])
        assert D and T and not r and bool(f) == (j == 0)
        if j:
            M = M.subs(c, -a - b * (u + 1 / u)).applyfunc(S.factor)
            g = S.Matrix([[u, 1], [1, u]])
        else:
            g = S.Matrix([[1, 0], [-b, a]])
        B, x, y, z, w, h = normal(M, g)
        assert B and y and z and not w and bool(x) == (j == 0)
        if j:
            f = t * d
            prime = 2 * a * u + b * (u * u + 1)
            check = {a: -b * (u * u + 1) / (2 * u)}
        else:
            f = (
                -d
                * (U * (a - 2 * b) ** 2 - 4 * a * b + 16 * a * c - 8 * b * b)
                / (4 * a * (a - 2 * b))
            )
            assert S.cancel((x * z - U * y * y).subs(e, f)) == 0
            assert S.cancel((x * z - U * y * y).diff(e))
            prime = b
            check = {b: 0}
        g = S.cancel((B * h / y / z).subs(e, f) - V)
        m, n = g.as_numer_denom()
        assert m.diff(d, 3) == 0 and not m.diff(d).subs(d, 0)
        num, den = S.cancel(-2 * m.subs(d, 0) / m.diff(d, 2)).as_numer_denom()
        r = S.cancel(num / prime)
        assert not r.as_numer_denom()[1].free_symbols
        assert S.cancel(r.subs(check)) and S.cancel(den.subs(check))
        out.append(
            dict(
                prime=str(prime),
                numerator=str(S.factor(num)),
                denominator_at_prime=str(S.factor(den.subs(check))),
            )
        )
    return out


def compute():
    gs = {k: S.sympify(v) for k, v in GRAPHS.items()}
    sl2()
    cut = cover(gs)
    P, Q = orbits(gs)
    data = {}
    for k, h in gs.items():
        if not spans_plane(h):
            data[k] = "line_support"
        elif status := torus(k, h):
            data[k] = status
        elif k in ("1.8", "1.10", "1.11", "6.0"):
            data[k] = exclude(k, h)
        else:
            data[k] = smooth(h)
    assert Counter(v for v in data.values() if isinstance(v, str)) == {
        "line_support": 13,
        "torus": 10,
        "excluded:15": 2,
        "excluded:16": 1,
        "excluded:14": 1,
    }
    assert {k: v for k, v in data.items() if isinstance(v, list)} == {
        **dict.fromkeys(["0.1", "0.5", "0.12", "0.13"], [15, 9]),
        "0.6": [16, 6],
        "0.7": [16, 6],
        "0.14": [17, 8],
        "0.15": [15, 8],
        "0.16": [16, 10],
        "1.3": [15, 8],
    }
    return dict(
        cuts=cut,
        plane=list(NN[15]),
        data=data,
        representatives=[{str(i): str(v) for i, v in h.items()} for h in (P, Q)],
        fibers=fibers(P, Q),
    )


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--certificate", type=Path, default=DEST)
    args = cli.parse_args()
    assert __debug__
    body = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if args.write:
        args.certificate.write_text(body)
    assert args.certificate.read_text() == body
    print("PASS fixed plane 15, 6 components")
