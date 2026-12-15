#!/usr/bin/env python3
"""Classify positive strata on the pointwise one-torus (1,1,1) of Y5."""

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
    orbit,
    evaluate,
    at,
    bracket2,
)
from verify_fivefold_plane_pivots import pp

DEST = OLD.with_name("fivefold_fixed_111.json")
I = indices(NN[19])
UP = [68, 79, 80, 84, 87, 98, 114, 117]


def cuts():
    top = [
        {80: 1, 98: X[98]},
        {80: 1, 98: -1, 87: X[87]},
        {80: 1, 68: 1},
        {80: 1, 98: -1, 87: -1, 68: 1},
        {80: 1, 98: -1, 87: -2, 114: 1},
        {98: 1, 114: 1},
        {98: 1},
        {87: 1},
        {68: 1},
    ]
    for q, piv in zip(
        top,
        [
            (20, 45),
            (20, 45),
            (20, 33),
            (20, 33),
            (20, 45),
            (33, 93),
            (33, 93),
            (52, 65),
            (33, 66),
        ],
    ):
        yield {i: q.get(i, 0) for i in UP + list(piv) if q.get(i, 0) != X[i]}


GRAPHS = {
    "0.0": "{66: x66, 80: 1, 98: 1}",
    "0.1": "{60: x60, 74: x74, 77: x77, 80: 1}",
    "0.2": "{42: -8*x93**2 + 4*x93*x95, 52: -2*x95, 77: -2*x93 + 2*x95, 80: 1, 82: -2*x95, 91: 4*x93**2 - 2*x93*x95, 93: x93, 95: x95, 98: -1/2}",
    "0.3": "{42: -2*x77**2 + 3*x77*x95 - x95**2, 52: -x95, 77: x77, 80: 1, 82: -x95, 91: 4*x77**2 - 6*x77*x95 + 2*x95**2, 93: -2*x77 + x95, 95: x95, 98: -2}",
    "0.4": "{42: x95**2/(x98**2 - 2*x98 + 1), 52: 3*x95/(x98 - 1), 77: -2*x95/(x98 - 1), 80: 1, 82: 3*x95/(x98 - 1), 91: x95**2*x98/(x98**2 - 2*x98 + 1), 93: (-x95*x98 - x95)/(x98 - 1), 95: x95, 98: x98}",
    "0.5": "{5: x60*x96/3 - x96**2/9, 17: -x60*x95 + x95*x96/3, 25: x60*x95 - x95*x96/3, 33: x96, 42: (3*x60*x95**2 - x95**2*x96)/x96, 52: -3*x95, 60: x60, 63: -2*x96/3, 65: x96/3, 77: 3*x60*x95/x96, 80: 1, 82: -3*x95, 93: x95, 95: x95, 96: x96}",
    "1.0": "{5: x31, 17: x61, 25: -x61, 28: -x61, 31: x31, 42: -x91, 47: -x91, 61: x61, 80: 1, 87: -1, 91: x91, 98: -1}",
    "1.1": "{5: -x91*x96**2/x95**2, 17: x91*x96/x95, 25: -x91*x96/x95, 28: -x91*x96/x95, 31: -x91*x96**2/x95**2, 33: 2*x96, 42: -x91, 47: -x91, 52: -2*x95, 60: x96, 61: x91*x96/x95, 63: -x96, 65: x96, 77: x95, 80: 1, 82: -x95, 87: -1, 91: x91, 95: x95, 96: x96, 98: -1}",
    "1.2": "{5: 3*x63**2/4 + x63*x96/2, 31: 9*x63**2/4 + 3*x63*x96 + x96**2, 33: -3*x63 - x96, 60: -2*x63 - x96, 63: x63, 65: -2*x63 - x96, 80: 1, 87: -1, 96: x96, 98: -1}",
    "1.3": "{33: 2*x96, 49: 2*x81, 52: -2*x95, 60: x96, 63: -x96, 65: x96, 74: -x81, 77: x95, 80: 1, 81: x81, 82: -x95, 87: -1, 92: -x81, 95: x95, 96: x96, 98: -1, 112: -x81}",
    "1.4": "{42: -x91, 47: x91, 52: -x95, 77: x95, 80: 1, 82: -2*x95, 87: 1, 91: x91, 95: x95, 98: -1}",
    "1.5": "{42: x95**2/4, 47: -x87*x95**2/4, 52: x87*x95/2 - 3*x95/2, 77: x95, 80: 1, 82: -x87*x95/2 - 3*x95/2, 87: x87, 91: -x95**2/4, 95: x95, 98: -1}",
    "1.6": "{33: x96, 60: x96/2, 63: -x96, 65: x96, 80: 1, 87: -2, 96: x96, 98: -1}",
    "1.7": "{49: -x92, 74: x92, 80: 1, 81: -x92/2, 87: -1/2, 92: x92, 98: -1, 112: 2*x92}",
    "2.0": "{5: x96**2/9, 25: -2*x96**2/3, 26: -x96**3, 28: 2*x96**2/3, 30: -x96**2/3, 31: -x96**2/3, 42: x96**2, 45: -x96, 60: 2*x96/3, 61: 2*x96**2, 63: -5*x96/3, 65: 4*x96/3, 66: x96/3, 68: 1, 77: -x96, 80: 1, 96: x96}",
    "3.0": "{5: x96**2/4, 25: -2*x96**2, 26: -8*x96**3, 28: 2*x96**2, 30: -2*x96**2, 31: -3*x96**2/4, 42: 4*x96**2, 45: -2*x96, 47: 4*x96**2, 52: 2*x96, 60: x96, 61: 8*x96**2, 63: -3*x96, 65: 3*x96, 66: x96/2, 68: 1, 77: -2*x96, 80: 1, 82: -2*x96, 87: -1, 91: -4*x96**2, 93: 2*x96, 95: -2*x96, 96: x96, 98: -1}",
    "4.0": "{33: 2*x74, 49: -2*x74, 60: x74, 63: -2*x74, 65: 2*x74, 74: x74, 80: 1, 81: -2*x74, 87: -2, 92: 2*x74, 96: 2*x74, 98: -1, 112: 2*x74, 114: 1}",
    "5.0": "{91: x112*x92, 92: x92, 95: x111, 96: x112, 98: 1, 111: x111, 112: x112, 114: 1}",
    "6.0": "{45: -x77, 52: -3*x77, 77: x77, 82: -3*x77, 91: -x77**2 + x77*x95, 95: x95, 98: 1}",
    "6.1": "{91: x92*x96, 92: x92, 95: x95, 96: x96, 98: 1}",
    "7.0": "{61: -x66*x81, 66: x66, 81: x81, 82: x82, 87: 1}",
    "7.1": "{45: -x95, 47: 3*x82*x95 + 9*x95**2, 77: x95, 82: x82, 87: 1, 93: x95, 95: x95}",
    "8.0": "{5: x5, 17: -x96**2/3, 20: x96/3, 25: -x96**2/3, 26: -x96**3, 28: 2*x96**2/3, 30: -x96**2/3, 31: -x5, 60: x96/3, 61: 2*x96**2, 63: -5*x96/3, 65: 4*x96/3, 68: 1, 96: x96}",
    "8.1": "{5: x5, 25: -x96**2/4, 26: -3*x96**3/16, 28: x96**2/4, 30: -x96**2/8, 31: -x5, 60: x96/2, 61: 5*x96**2/8, 63: -x96, 65: 3*x96/4, 68: 1, 96: x96}",
    "8.2": "{14: -x95*x96, 17: 2*x65*x96/3 - 11*x96**2/9, 19: x95, 20: x96/3, 25: 2*x65*x96/3 - 11*x96**2/9, 26: x65**2*x96/2 - 11*x65*x96**2/6 + 5*x96**3/9, 27: 3*x65*x95/2 - x95*x96, 28: x65*x96/6 + 4*x96**2/9, 30: -7*x65*x96/3 + 25*x96**2/9, 42: -x95*x96, 45: 2*x95, 47: -2*x95*x96, 52: 3*x95, 60: x96/3, 61: -x65**2/2 - x65*x96/6 + 28*x96**2/9, 62: (-3*x65*x95 + 2*x95*x96)/(2*x96), 63: x65/2 - 7*x96/3, 65: x65, 68: 1, 77: -x95, 82: 5*x95, 91: 3*x95*x96, 93: -2*x95, 95: x95, 96: x96}",
    "8.3": "{17: 2*x63*x96/3 + x65*x96/3 + x96**2/3, 20: x96/3, 25: 2*x63*x96/3 + x65*x96/3 + x96**2/3, 26: x63*x65*x96 - x63*x96**2/3 + 2*x65*x96**2/3 - 2*x96**3/9, 28: -x63*x96/3 + x65*x96/3 - x96**2/3, 30: -4*x63*x96/3 - 5*x65*x96/3 - x96**2/3, 60: x96/3, 61: -x63*x65 - 5*x63*x96/3 - 5*x65*x96/3 - 7*x96**2/9, 63: x63, 65: x65, 68: 1, 96: x96}",
    "8.4": "{61: -x63*x65, 62: x62, 63: x63, 65: x65, 68: 1}",
    "8.5": "{17: -4*x63*x96 - 7*x96**2, 20: 4*x63 + 7*x96, 25: 2*x63*x96 + 3*x96**2, 26: 3*x63*x96**2 + 4*x96**3, 28: -x63*x96 - x96**2, 30: 2*x63*x96 + 3*x96**2, 60: -2*x63 - 3*x96, 61: -3*x63*x96 - 3*x96**2, 63: x63, 65: -2*x63 - 2*x96, 68: 1, 96: x96}",
    "8.6": "{17: -x63*x96 - 2*x96**2, 20: x63 + 2*x96, 25: x63*x96/2 + x96**2/2, 26: 3*x63*x96**2 + 4*x96**3, 28: -x63*x96 - x96**2, 30: 2*x63*x96 + 3*x96**2, 60: -x63/2 - x96/2, 61: -3*x63*x96 - 3*x96**2, 63: x63, 65: -2*x63 - 2*x96, 68: 1, 96: x96}",
}


def cover(graphs, J):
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


def compatible(h, q):
    result = {}
    for i, x in h.items():
        for j, y in q.items():
            for r, v in pp(*sorted([i, j])).items():
                result[r] = result.get(r, 0) + S.Rational(str(v)) * x * y
    return all(not S.cancel(v) for v in result.values())


def act(z, j, t):
    op = lie_actions(5)[j]
    y = z
    for d in range(1, 10):
        y = op * y
        if not any(y):
            return z
        z += y * t**d / S.factorial(d)
    raise AssertionError(j)


def check_action(J):
    assert NN[19] == (1, 1, 1) and len(I) == 45 and len(J) == 139
    assert UP == [i for i in I if W[i][2] > 0]
    assert {W[i][2] for i in UP} == {1}
    L = lie_actions(5)
    assert [j for j, g in enumerate(L) if any(g.extract(I, I))] == [
        3,
        4,
        5,
        9,
        10,
        13,
        14,
    ]
    assert all(not any(g.extract(UP, [i for i in I if i not in UP])) for g in L)
    assert all(not any(L[j].extract(UP, I)) for j in [3, 4])
    R, x, a, h, m, b, D, y = [X[i] for i in UP]
    assert L[10].extract(UP, UP) * S.Matrix([X[i] for i in UP]) == S.Matrix(
        [b - m, 0, x, -D, 2 * h - y, y, 0, 2 * D]
    )
    assert L[13].extract(UP, UP) * S.Matrix([X[i] for i in UP]) == S.Matrix(
        [0, a, 0, m, -2 * R, R, y - h, 2 * b - m]
    )
    assert [W[i] for i in [80, 98, 87, 79, 84, 117]] == [(0, -1, 1)] * 3 + [
        (-1, 0, 1)
    ] * 3
    assert W[68] == (1, -2, 1) and W[114] == (-2, 1, 1)
    F2 = [f for f in J if f.free_symbols <= {X[i] for i in UP}]
    assert F2 == [
        2 * y * R + 4 * R * x + 2 * a * m + 2 * m * b,
        -2 * D * R + 2 * y * a - 4 * x * b - 2 * h * b,
        2 * D * R - 2 * x * m + 4 * a * h + 2 * h * b,
        4 * D * a + 2 * D * m - 2 * y * x - 2 * y * h,
    ]
    u = S.Symbol("u")
    F = 2 * R * h + (2 * b - u) * (b + a)
    G = D * R + h * (b + 2 * a)
    H = (u - 2 * b + 2 * a) * D + 2 * h**2
    assert all(
        not S.expand(f.xreplace({x: 0, y: -2 * h, m: u - 2 * b}) - g)
        for f, g in zip(F2, [-2 * F, -2 * G, 2 * G, 2 * H])
    )
    assert not S.expand(2 * h * G - D * F - (b + 2 * a) * H + a * (u + 4 * a) * D)
    M = [i for i in I if W[i][2] == 0]
    assert all(not any(L[j].extract(M, [i for i in I if i not in UP])) for j in [3, 4])
    for cut in cuts():
        piv = [i for i in cut if i not in UP]
        top = S.Matrix([cut.get(i, X[i]) for i in UP])
        B = S.Matrix.hstack(*(L[j].extract(piv, UP) * top for j in [3, 4]))
        assert abs(B.det()) == 1


def extra_torus(h):
    z = vec(h)
    A = S.Matrix.hstack(*(lie_actions(5)[j] * z for j in [3, 4, 10, 5, 9, 14]), z)
    return rk(A) - rk(A[:, :3]) <= 2


LINES = {
    "0.1": {10: 1},
    "1.0": {109: 1},
    "5.0": {37: 1, 23: 1, 22: X[112], 36: X[112]},
    "6.1": {23: 1, 22: X[96]},
    "7.0": {15: 1, 11: X[82], 2: X[66]},
    "8.4": {3: 1, 1: X[63]},
}


def arc(k, t, gs):
    if k == "2.0":
        v = "0.4"
        sub = {X[98]: t, X[95]: t * (t - 1) * (t - 3) / 9}
        c, a, b = 1 / t, -t / 9, -1
    elif k == "3.0":
        v = "1.5"
        sub = {X[87]: t - 1, X[95]: -t}
        c, a, b = -1 / t, 0, -2
    else:
        assert k == "8.0"
        v = "1.4"
        sub = {X[91]: -S.Rational(4, 9) - 4 * t, X[95]: -S.Rational(4, 3)}
        c, a, b = -S.Rational(1, 2), S.Rational(1, 3), -S.Rational(1, 3)
    z = vec(gs[v]).xreplace(sub)
    for j, y in [(10, c), (3, a), (4, b)]:
        z = act(z, j, y)
    return vec(
        {i: S.cancel(z[i] * (t ** (1 - W[i][0]) if k == "8.0" else 1)) for i in I}
    )


def strict(k, gs, J):
    h = gs[k]
    z = vec(h)
    u = sorted(z.free_symbols, key=str)
    D = S.Matrix.hstack(*(L * z for L in lie_actions(5)), z, z.jacobian(u))
    d = rk(D)
    if k in LINES:
        point = {x: S.Integer(7 + 11 * i) for i, x in enumerate(u)}
        v = LINES[k]
        assert compatible(h, v) and compatible(v, v), k
        tangent = vec(v).xreplace(point)
    else:
        t = S.Symbol("t")
        point = {x: S.S.One for x in u}
        y = arc(k, t, gs)
        assert y.free_symbols == {t}
        assert all(g.is_polynomial(t) for g in y)
        assert y.subs(t, 0) == z.xreplace(point)
        assert all(not S.expand(f.xreplace({X[i]: y[i] for i in I})) for f in J)
        tangent = y.diff(t).subs(t, 0)
        assert d == rk(D[:, :16].xreplace(point)) == 14
    A = D.xreplace(point)
    assert rk(A) == d and rk(A.row_join(tangent)) == d + 1, k
    return d


def regular(k, h):
    v = vec(h)
    t = S.Symbol("t")
    if k == "1.3":
        a, b, c = X[81], X[95], X[96]
        p = {a: 1, b: 0, c: 1}
        sub = {b: b - 2 * t * a, c: c + t * b - t**2 * a}
        assert (act(v, 10, t) - v.xreplace(sub)).applyfunc(S.expand) == S.zeros(126, 1)
    else:
        assert k == "4.0"
        p = {X[74]: 1}
        assert S.expand(act(v, 10, t)[84]) == -t
    q = {i: F(str(r)) for i, f in h.items() if (r := f.xreplace(p))}
    assert not bracket2(q, q)
    A = raw(q)
    D = span([bracket2(q, {i: F(1)}) for i in range(126)])
    assert (len(span(A)), len(span(A + [q])), len(D)) == (14, 15, 111)
    assert len(span(evaluate(orbit(at(q))))) == 10
    assert (q[87] + 2 * q[98]) / q[80] == (-3 if k == "1.3" else -4)
    assert W[74] == W[81] == (-1, 1, 0) and W[96] == (1, -1, 0)
    assert all((a + c) % 2 == 1 for i in q for a, b, c in [W[i]])
    return {int(i): str(r) for i, r in q.items()}


def compute():
    gs = {k: S.sympify(v) for k, v in GRAPHS.items()}
    J = jacobi(I)
    check_action(J)
    proofs = cover(gs, J)
    assert proofs == [
        [6, 2],
        [8, 1],
        [1, 1],
        [1, 2],
        [1, 0],
        [1, 0],
        [2, 0],
        [2, 1],
        [7, 2],
    ]
    cases = {}
    ranks = {}
    pts = {}
    for k, h in gs.items():
        if not spans_plane(h):
            status = "line"
        elif extra_torus(h):
            status = "torus"
        elif k in ("1.3", "4.0"):
            status = "component"
            pts[k] = regular(k, h)
        else:
            status = "deformation"
            ranks[k] = strict(k, gs, J)
        cases[k] = status
    assert Counter(cases.values()) == {
        "line": 14,
        "torus": 4,
        "component": 2,
        "deformation": 9,
    }
    assert ranks == {
        "0.1": 15,
        "1.0": 15,
        "2.0": 14,
        "3.0": 14,
        "5.0": 17,
        "6.1": 16,
        "7.0": 16,
        "8.0": 14,
        "8.4": 15,
    }
    return dict(indices=I, graphs=cases, cover=proofs, ranks=ranks, points=pts)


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
    print("PASS Y5 fixed plane 19, two components with positive radical weight")
