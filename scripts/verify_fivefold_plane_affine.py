#!/usr/bin/env python3
"""Exhaust affine anchors on plane 89 and isolate the extra component."""

from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
import sympy as S
import json
from verify_fivefold_plane_algebroid import (
    DEST as OLD,
    I,
    X,
    diff,
    rk,
    operators,
    prove,
    equations,
)
from verify_fivefold_plane_ninety import field, a, b, c, d, e
from verify_fivefold_plane_pivots import point, bracket2, span
from verify_fivefold_nonvertical_e5 import orbit, at, evaluate
from verify_fivefold_quartic_jumps import canonical, DEST as JUMPS
from verify_fivefold_plane_quadratic import cent, density, vec

DEST = OLD.with_name("fivefold_plane_affine.json")
TOP = [18, 43, 58, 59, 72, 73, 75, 76, 78]
LOW = [1, 2, 11, 21, 22, 36]
TRI = {**{i: S.S.Zero for i in [37, 38] + TOP}, 41: X[23]}


def normalize(M, v):
    z = M.xreplace({X[i]: f for i, f in TRI.items()})
    p = S.Matrix(v)
    F = S.Matrix([z[1, 2], z[2, 0], z[0, 1]])
    B = F.jacobian([a, b, c])
    assert not any((B * S.Matrix([a, b, c]) - F).applyfunc(S.expand))
    P = z[:3, 3:]
    assert not any(P[:, 1].diff(d))
    A = P[:, 0].diff(d)
    C = P[:, 1].diff(e)
    eq = list(B * p) + list(B.T * p) + list(p.cross(A)) + list(p.cross(C))
    vv = [X[i] for i in I if i not in TRI and i not in LOW]
    (t,) = S.linsolve(eq, vv)
    h = {
        i: f
        for i, x in enumerate(X)
        if x in vv and (f := S.expand(t[vv.index(x)])) != x
    }
    return {
        i: S.sympify(f).xreplace({X[j]: a for j, a in h.items()})
        for i, f in TRI.items()
    } | h


GRAPHS = {
    "1.0": "{1: x1, 2: x2, 4: x4, 11: -x21, 21: x21, 22: x22}",
    "1.1": "{1: x1, 2: x2, 4: x4, 11: 2*x2*x56/x4, 13: 3*x56, 15: x56, 21: 2*x2*x56/x4, 22: x22, 23: x56, 36: -2*x22*x56/x4, 41: x56, 56: x56}",
    "1.2": "{1: x1, 2: x2, 4: x4, 10: 2*x56, 13: -9*x56, 15: -9*x56, 21: -4*x2*x56/x4, 22: x22, 23: -5*x56, 41: -5*x56, 56: x56}",
    "1.3": "{1: x1, 2: x2, 4: x4, 11: (x13*x2 - x2*x56)/x4, 13: x13, 15: x56, 21: 2*x2*x56/x4, 23: x56, 41: x56, 56: x56}",
    "1.4": "{1: x1, 2: x2, 4: x4, 11: -x21, 13: -x56, 15: x56, 21: x21, 23: x56, 41: x56, 56: x56}",
    "1.5": "{1: x1, 2: x2, 4: x4, 10: -2*x56, 11: (8*x2*x56 - x21*x4)/x4, 13: 11*x56, 15: 11*x56, 21: x21, 23: 7*x56, 41: 7*x56, 56: x56}",
    "1.6": "{1: x1, 2: x2, 4: x4, 10: -x23/3 + x56/3, 13: 5*x23/3 - 2*x56/3, 15: 5*x23/3 - 2*x56/3, 21: (x2*x23 + x2*x56)/x4, 23: x23, 41: x23, 56: x56}",
    "1.7": "{1: x1, 2: x2, 11: x11, 13: x23, 15: x23, 21: x21, 22: x22, 23: x23, 36: x36, 41: x23}",
    "1.8": "{1: x1, 10: -2*x56/3, 13: x23 + 4*x56/3, 15: x23 + 4*x56/3, 21: x21, 23: x23, 36: x36, 41: x23, 56: x56}",
    "1.9": "{1: x1, 2: x2, 10: x23, 11: 3*x21, 13: 2*x23, 15: -x23, 21: x21, 23: x23, 36: x36, 41: x23}",
    "1.10": "{1: x1, 10: x23 - x56, 11: (3*x21*x23 - x21*x56)/(x23 + x56), 13: 2*x23 + x56, 15: -x23 + 2*x56, 21: x21, 23: x23, 36: x36, 41: x23, 56: x56}",
    "1.11": "{1: x1, 10: 2*x56, 13: x23 - 4*x56, 15: x23 - 4*x56, 21: x21, 22: x22, 23: x23, 41: x23, 56: x56}",
    "1.12": "{1: x1, 2: x2, 10: x23 - x56, 11: (3*x21*x23 - 5*x21*x56)/(x23 + x56), 13: 2*x23 - 3*x56, 15: -x23 + 2*x56, 21: x21, 23: x23, 41: x23, 56: x56}",
    "1.13": "{1: x1, 10: x23 - x56, 11: x11, 13: (x11*x23 + x11*x56 - x21*x23 + 2*x21*x56)/x21, 15: -x23 + 2*x56, 21: x21, 23: x23, 41: x23, 56: x56}",
    "1.14": "{1: x1, 2: x2, 10: 2*x56/3, 13: x23 - 4*x56/3, 15: x23 - 4*x56/3, 21: x21, 23: x23, 41: x23, 56: x56}",
    "1.15": "{1: x1, 10: -2*x56, 11: x11, 13: x23 + 4*x56, 15: x23 + 4*x56, 21: x21, 23: x23, 41: x23, 56: x56}",
    "1.16": "{1: x1, 10: -x15/2 + x23/2, 13: x15, 15: x15, 21: x21, 23: x23, 41: x23, 56: x56}",
    "3.0": "{1: -x22, 2: x2, 11: x11, 15: x15, 22: x22, 36: x36}",
    "3.1": "{1: x22, 2: (x11*x21 + x22**2 + x22*x36)/x21, 3: -2*x71, 11: x11, 12: -3*x71, 15: (-2*x22*x71 - 2*x36*x71)/x21, 16: -x71, 21: x21, 22: x22, 24: -x71, 36: x36, 40: -x71, 57: -x71, 71: x71}",
    "3.2": "{1: x1, 2: x2, 3: 2*x1*x71/x36, 11: x11, 12: (2*x1*x71 - x36*x71)/x36, 15: (-2*x11*x71 + 2*x2*x71)/x36, 16: -x71, 22: -x36, 24: -x71, 36: x36, 40: -x71, 57: -x71, 71: x71}",
    "3.3": "{1: x36, 2: x2, 3: 2*x71, 11: x11, 12: x71, 15: x15, 16: -x71, 22: -x36, 24: -x71, 36: x36, 40: -x71, 57: -x71, 71: x71}",
    "3.4": "{1: x1, 2: x2, 11: x11, 12: x40, 16: x40, 21: x21, 22: x22, 24: x40, 36: x36, 40: x40}",
    "3.5": "{2: x11, 11: x11, 12: x40, 16: x40, 22: -x36, 24: x40, 36: x36, 40: x40, 57: -x71, 71: x71}",
}


def mk(g):
    return {X[i]: g.get(i, S.S.Zero) for i in I}


def coverage(j, gf, q):
    fix = {X[i]: v for i, v in q.items()}
    if j in (0, 2):
        r = rk(diff()[1].xreplace(fix))
        assert r < 3
        return dict(rank=r)
    vv = [X[i] for i in I if i not in q]
    eq = [v for f in equations() if (v := S.expand(f.xreplace(fix)))]
    rows = []
    for k, h in gf.items():
        if k.split(".")[0] != str(j):
            continue
        sub = mk(h)
        assert not any(S.cancel(f.xreplace(sub) - sub[x]) for x, f in fix.items())
        rows.append({x: sub[x] for x in vv if x != sub[x]})
    return dict(squarings=prove(vv, eq, rows), graphs=len(rows))


def known(M, g, n):
    q = json.loads(JUMPS.read_text())[str(n)]["open"]["point"]
    y = canonical({int(i): S.Rational(v) for i, v in q.items()})
    q = S.sympify(
        "{1:-1/2,2:1/2,4:1/4,10:-1/4,13:9/8,15:9/8,21:1,22:-1,23:5/8,41:5/8,56:-1/8}"
        if n == 1
        else "{1:-1/2,2:1/4,4:1/4,10:-1/4,11:1,13:11/8,15:11/8,23:7/8,41:7/8,56:1/8}"
    )
    assert not any((M.xreplace(mk(q)) - y).applyfunc(S.cancel))
    assert vec(g).xreplace(mk(q)) == vec(q)
    assert density(g) == 7 and cent(vec(q)).rank() == 7
    return dict(status="known", n=n)


def process(M, k, g):
    r = [rk(T.xreplace(mk(g))) for T in diff()]
    if sum(r) < 5:
        return dict(status="complex", ranks=r)
    z = vec(g)
    u = cent(z)[:, :2]
    U = S.Matrix.hstack(u, *(operators()[j] * z for j in (5, 9, 14)))
    r0, r1 = rk(u), rk(U)
    if 4 + r0 - r1 > 1:
        return dict(status="torus", ranks=[r0, r1])
    if k in ("1.2", "1.5"):
        return known(M, g, 1 if k == "1.2" else -1)
    if k == "3.4":
        assert g == {i: X[i] for i in LOW + [40]} | {i: X[40] for i in (12, 16, 24)}
        return dict(status="congruent")
    a, d, J, basis, deg, shifts, w = point(89, g)
    assert a == 14 and deg == [2] and rk(cent(z)) == 7
    b = basis[0]

    def fmt(y):
        return {str(i): str(x) for i, x in y.items()}

    out = dict(sample=fmt(w), direction=fmt(b), dims=[a, d, 126 - len(J)])
    if k == "1.9":
        assert d == 14 and density(g) == 7 and not bracket2(b, b)
        return dict(out, status="line")
    assert k == "1.7" and d == 16 and density(g) == 9
    assert g == {i: X[i] for i in LOW + [23]} | {i: X[23] for i in (13, 15, 41)}
    obstruction = J.solve(bracket2(b, b))[0]
    assert obstruction and orbit_rank(g) == 14
    assert len(span(evaluate(orbit(at(w))))) == 10
    return dict(
        out,
        status="new",
        obstruction=fmt({min(obstruction): obstruction[min(obstruction)]}),
    )


from verify_fivefold_plane_pivots import raw, F
from itertools import combinations


from verify_intrinsic_orbit_action import lie_actions


def orbit_rank(g):
    z = S.Matrix([g.get(i, 0) for i in range(126)])
    return rk(S.Matrix.hstack(*(op * z for op in lie_actions(5))))


def block():
    g = S.sympify(GRAPHS["1.7"])
    a, d, J, basis, deg, shifts, w = point(89, g)
    p, q = next(
        (i, j)
        for i, j in combinations(LOW, 2)
        if len(span(raw(w) + [{i: F(1)}, {j: F(1)}])) == 16
    )
    assert (p, q) == (2, 11)
    z = {i: S.Rational(str(v)) for i, v in w.items()} | {p: X[p], q: X[q]}
    ids = [i for i, t in enumerate(shifts) if t == 2]
    rows = {}
    for k, i in enumerate(ids):
        for j, v in z.items():
            for r, c in bracket2({i: F(1)}, {j: F(1)}).items():
                rows.setdefault(r, [0] * len(ids))[k] += S.Rational(str(c)) * v
    B = S.Matrix(list(rows.values()))
    assert B.shape == (379, 45)
    gen = rk(B)
    sample = rk(B.xreplace({X[j]: S.Rational(str(w[j])) for j in [p, q]}))
    assert gen == sample == 39
    return [p, q, len(ids), gen, sample]


def compute():
    M = field(I)
    gf = {k: S.sympify(v) for k, v in GRAPHS.items()}
    cover = [
        coverage(j, gf, normalize(M, p))
        for j, p in enumerate([(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1)])
    ]
    rec = {}
    for k, v in gf.items():
        rec[k] = process(M, k, v)
        print(k, rec[k]["status"], flush=True)
    return dict(
        block=block(),
        cover=cover,
        graphs=rec,
        totals=Counter(v["status"] for v in rec.values()),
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
    print("PASS plane 89, affine anchors")
