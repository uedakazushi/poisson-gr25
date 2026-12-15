#!/usr/bin/env python3
"""Mixed Schouten block, binary cubic covers and the 77 transverse orbit."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations_with_replacement
import json
from pathlib import Path

import sympy as S
import verify_fivefold_plane_diagonal as D
import verify_fivefold_projective_roots as R
from verify_fivefold_projective_planes import B, Span, action, dot, W, spans_plane
from verify_fivefold_nonvertical_e5 import A, at, F, col, orbit, evaluate
from verify_fivefold_plane_negative import jacobian, span
from verify_fivefold_b_geometry import chart, a, b, c, d, e

DEST = D.DEST.with_name("fivefold_plane_cubic.json")
y = D.y
pair = D.U.A.pair


def block():
    _, _, plane, I = D.CASES[71]
    assert plane == (1, 1, -3, 4)
    J = [i for i, w in enumerate(W) if dot(plane[:3], w) == 6]
    assert all(not B.pair(i, j) for i, j in combinations_with_replacement(J, 2))
    assert set(I).isdisjoint(J)
    T = Span()
    for i in I:
        for j in J:
            T.add(B.pair(*sorted((i, j))), 126*i+j)
    links = sorted(set().union(*(action()[j, i] for j in J for i in I)))
    assert (len(J), len(T), len(links)) == (9, 3, 5)
    return dict(source=I, target=J, mixed_rank=len(T), columns=links)


@lru_cache(None)
def layers(n):
    _, _, plane, I = D.CASES[n]
    assert plane == {77:(1, 1, 0, 1), 80:(1, 1, 3, 2)}[n]
    high = [i for i in I if W[i][2] == 1]
    low = [i for i in I if W[i][2] != 1]
    assert len(high) == 8 and {W[i][2] for i in low} == {-1 if n == 77 else 0}
    # Use the existing column verifier with an auxiliary index.
    assert -1 not in R.BINARY
    R.BINARY[-1] = (3, 1, 1)
    try:
        _, forms = R.binary(-1, (1, -1, 0), high)
    finally:
        del R.BINARY[-1]
    columns = [z for form in forms["binary_forms"] for z in form["columns"]]
    return columns, low


def family(n, k):
    columns, other = layers(n)
    modes = [[1, 0, 0, 1], [0, 1, 0, 0], [1, 0, 0, 0],
             [0, 0, 0, 0, 1, 0], [0]*6+[1, 0]]
    mode = modes[k]
    values = mode + list(y[len(mode):8])
    p = {}
    for v, column in zip(values, columns):
        for i, r in column:
            p[i] = p.get(i, 0) + S.Rational(r)*v
    extra = y[8:8+len(other)]
    p.update(dict(zip(other, extra)))
    return {i:v for i,v in p.items() if v}, y[len(mode):8+len(other)], extra


# Each row gives the values of the remaining y_i in increasing order.

GRAPHS = {
    (77, 0): [
    ],
    (77, 1): [
        '0 0 -1/3 0 0 0 0 0 0 0 0 y15 0 0 0 0 0 0',
        'y6+1/3 0 y6 0 0 0 y10 0 0 0 0 0 0 0 0 0 -2*y10*y6+y10/3 0',
        '1/2 0 1/6 0 0 -y21 y10 0 y21 0 0 0 0 y21 0 0 0 y21',
    ],
    (77, 2): [
        '0 0 0 0 y8 0 0 0 0 0 0 y15 0 0 0 0 0 0',
        'y6 0 y6 0 y8 0 0 0 0 0 0 0 0 0 0 0 -2*y6*y8 0',
    ],
    (77, 3): [
        '1 0 0 0 0 0 0 0 0 0 0 0 0 0 y20 0',
    ],
    (77, 4): [
    ],
    (80, 0): [
        '0 0 -y7**2 y7 -y17 -y18 0 y17*y7 y18*y7 y17*y7**2 y18*y7**2 y17*y7**2 y18*y7**2 y17 y18 y17*y7 y18*y7 0 0 0',
    ],
    (80, 1): [
        '-1/2 0 5/6 0 0 y9 0 0 0 0 0 0 0 0 0 0 0 0 0 0',
        '-2 0 -2/3 0 0 y9 0 0 0 0 0 0 0 0 0 0 0 0 0 0',
        '0 0 1/3 0 0 0 0 0 0 y13 y14 0 0 0 0 0 0 0 0 0',
        '0 0 -2/3 0 0 0 0 0 0 0 0 y15 y16 0 0 0 0 0 0 0',
        '2/3 0 -1/3 0 0 0 y20/2 0 -y20/2 -y20/4 0 y20/2 0 0 0 0 y20 0 0 0',
        '1/2 0 -1/6 0 0 0 y20 0 -2*y20 -y20 0 y20 0 0 0 0 y20 0 0 0',
        '-1 0 -2/3 0 0 0 0 0 0 0 y14 0 -y22 0 0 0 0 0 y22 0',
        '0 0 1/3 0 0 0 0 0 0 0 y14 0 -y22 0 0 0 0 0 y22 0',
        '-1 0 4/3 0 -2*y22 0 0 0 0 0 y22 0 y22 0 0 0 0 0 y22 0',
        'y4 0 -2/3 0 0 0 0 0 0 0 0 0 0 0 y23*(2*y4-1)/3 y23 0 0 0 y23',
    ],
    (80, 2): [
        '0 0 0 0 y8 y9 0 0 0 0 2*y16 0 y16 0 0 0 0 0 0 0',
        '0 0 0 0 0 y9 0 0 0 0 2*y16+y22 0 y16 0 0 0 0 0 y22 0',
    ],
    (80, 3): [
        '0 0 0 0 y10 0 0 0 0 0 0 0 0 0 0 0 0 0',
    ],
    (80, 4): [
    ],
}

def graph(n, k, j, p, variables, row):
    data = [S.sympify(z) for z in row.split()]
    sub = dict(zip(variables, data, strict=True))
    assert set().union(*(v.free_symbols for v in data)) == {x for x,v in sub.items() if x == v}
    equations = [x-v for x,v in sub.items() if x != v]
    h = {i:S.expand(v.xreplace(sub)) for i,v in p.items() if v.xreplace(sub)}
    key = n, k, j
    if key == (80, 0, 0):
        z = y[7]
        equations.append(z**3-1)
        # Residual action preserving X^3+Y^3, with a change of free variables.
        h0 = {i:v.subs(z, 1) for i,v in h.items()}
        for i, f in h0.items():
            a0, a1, _ = W[i]
            value = z**((a1-a0) % 3)*f.xreplace({y[17]:z**2*y[17], y[18]:z*y[18]})
            assert not S.rem(value-h[i], z**3-1, z)
        h = h0
    if key == (80, 1, 9):
        z = y[4]
        equations.append(z**2-z+1)
        assert not spans_plane(h)
        assert all(not S.rem(v, z**2-z+1, z) for v in pair(h,h).values())
    else:
        assert not pair(h,h)
    return D.formula([f.as_numer_denom()[0] for f in equations]), h


def covers():
    out = []
    for (n,k), rows in GRAPHS.items():
        p, variables, extra = family(n,k)
        cuts, solved = [], []
        for j, row in enumerate(rows):
            cut, h = graph(n,k,j,p,variables,row)
            cuts.append(cut)
            info = dict(cut=cut, point=D.encode(h), collinear=not spans_plane(h))
            if spans_plane(h):
                if n == 77:
                    info.update(arc77(k, j, h))
                else:
                    targets = {(0,0):[33,49,52], (1,2):[18], (1,3):[21,92],
                               (2,0):[0], (2,1):[0]}
                    info.update(D.line(h, targets[k,j]))
            solved.append(info)
        powers = D.cover(n,k,p,extra,cuts)
        out.append(dict(plane=n, mode=k, powers=powers, graphs=solved))
    return out


def fixed(row):
    return {i:S.Rational(v) for i,v in row.items()}


P = fixed({34:1, 53:-1, 54:-1, 64:1, 79:"1/2", 84:"-1/2", 102:1, 117:"1/2"})
V = fixed({61:1, 17:-1, 30:-1})
M = fixed({50:-1, 79:1, 84:-1, 101:2, 114:1, 117:-1})


def arc77(k, j, h):
    assert (k,j) in ((1,2), (2,1))
    xs = set().union(*(v.free_symbols for v in h.values()))
    rep = {i:v.xreplace(dict.fromkeys(xs,S.Integer(1))) for i,v in h.items()}
    point = A.pullback(5, D.FRAME, rep)
    assert point == (P if k == 1 else M)
    if k == 1:
        v = V
        assert not pair(P,V) and not pair(V,V)
        expected = [15,15,16]
    else:
        t = S.Symbol("t")
        curve = M | {79:1-t, 84:t-1, 50:-1-t/(2-t), 53:2*t/(2-t)}
        v = {i:f.diff(t).subs(t,0) for i,f in curve.items() if f.diff(t)}
        assert not pair(curve,curve)
        expected = [14,14,15]
    # Parameter directions are included both before and after the frame.
    ranks = D.U.rank(h, {})
    assert ranks[0] == ranks[1] == expected[0]
    assert D.U.rank(point,v) == expected
    return dict(frame=D.encode(point), tangent=D.encode(v), ranks=expected)


def component():
    normal = (-1, -1, 0)
    assert {dot(normal,W[i]) for i in P} == {1}
    assert {dot(normal,W[i]) for i in V} == {-1}
    j0 = len(jacobian({i:F(str(v)) for i,v in P.items()}))
    assert j0 == 110
    q = P | V
    assert not pair(q,q)
    x = at(q)
    g = orbit(x)
    dims = [len(span(g)), len(span(g+[col(x)])), len(span(evaluate(g))),
            len(jacobian({i:F(str(v)) for i,v in q.items()}))]
    assert dims == [15, 16, 9, 110]
    m = chart(q)
    assert m[0,1] == m[0,4] == m[1,3] == m[3,4] == 0
    assert m[0,2] == -c*d and m[1,2] == -c*e
    assert S.expand(2*m[0,3]-2*a**2-2*a-d**2) == 0
    assert S.expand(2*m[1,4]+2*b**2+4*b+e**2) == 0
    assert S.expand(m[2,3]+m[1,4]+(2*a+1)*c) == 0
    assert m[2,4] == -2*c*(b+1)
    assert m[:4,:4].det() != 0
    log_coordinates(m)
    return dict(point=D.encode(q), boundary_jacobian=j0, ranks=dims, chart=[str(m[i,j]) for i in range(5)
                                                      for j in range(i+1,5)])


def log_coordinates(m):
    x, z = a+S.Rational(1,2), b+1
    k = S.I*S.sqrt(2)
    X, Y = m[0,3], -m[1,4]
    h = c*X/Y-a
    u, v = x+k*d/2, z+k*e/2
    assert not S.expand(u*(x-k*d/2)-X-S.Rational(1,4))
    assert not S.expand(v*(z-k*e/2)-Y-1)
    T = S.Matrix([h,u,X,v,Y]).jacobian([a,b,c,d,e])
    target = S.zeros(5)
    target[1,2] = -k*u*X
    target[3,4] = k*v*Y
    assert all(not S.cancel(f) for f in T*m*T.T-target+target.T)
    # The involution negating the vertical coordinates.
    L = S.diag(1,1,1,-1,-1)
    assert all(not S.expand(f) for f in L*m*L.T+m.xreplace({d:-d,e:-e}))


def main():
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--certificate", type=Path, default=DEST)
    args = parser.parse_args()
    result = dict(block71=block(), cubic=covers(), component=component())
    data = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if args.write:
        args.certificate.write_text(data)
    assert args.certificate.read_text() == data
    print("Verified planes 71, 77, 80 and the transverse 16-dimensional orbit.")


if __name__ == "__main__":
    main()
