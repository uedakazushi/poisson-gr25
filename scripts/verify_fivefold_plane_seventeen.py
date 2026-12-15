#!/usr/bin/env python3
"""The 83rd plane, its transverse 17-fold and its evaluation image."""

from argparse import ArgumentParser
from collections import Counter
import json

import flint
import sympy as S

import verify_fivefold_projective_planes as P
import verify_fivefold_qstar_capture as C
import verify_fivefold_shear_exclusions as U
from verify_fivefold_plane_negative import jacobian
from verify_fivefold_plane_constants import tensor_matrix
from verify_fivefold_shear_eight import chart, forms
from verify_fivefold_brho_constants import cubic, pfaffians
from verify_fivefold_torus_exhaustion import jacobi
from verify_intrinsic_orbit_action import lie_basis, lie_actions

DEST = P.CERTIFICATE.with_name("fivefold_plane_seventeen.json")
s, t, z = S.symbols("s t z")
Y = {3: 1, 9: 1, 16: s+t, 24: s, 57: s-t, 66: 1, 18: z, 58: z, 76: -2*s*z, 78: -z**2}
Y = {i: S.sympify(v) for i, v in Y.items()}


def planes():
    def category(a, b, c, m):
        return (a == b) + (b == 0) + (abs(c) == a) + (abs(c) == b)
    data = json.loads(P.CERTIFICATE.read_text())
    rows = sorted((category(*r['plane']), len(r['indices']), r['plane'], r['indices'])
                  for r in data['planes'] if not r['excluded'])
    assert Counter(i for i, *_ in rows) == {0: 40, 1: 42, 2: 6, 3: 3}
    assert rows[82][2] == [1, 0, -1, 3] and rows[83][2] == [1, 0, 0, 2]
    return rows


def vec(p):
    return S.SparseMatrix(126, 1, {(i, 0): v for i, v in p.items()})


def test_linear(I, y):
    p = {i: U.X[i] for i in I}
    assert not jacobi(I)
    assert not U.A.pair(p, y) and not U.A.pair(y, y)
    M = S.Matrix.hstack(*(g*vec(p) for g in lie_actions(5)))
    J = [i for i in range(126) if i not in I]
    M = M[J, :]
    b = vec(y)[J, :]
    d = M.to_DM().rank()
    assert M.row_join(b).to_DM().rank() == d+1
    return dict(indices=I, tangent=d+len(I), transverse=U.A.encode(y))


def ranks(value):
    at = {s: 2, t: 3, z: value}
    c = {i: U.F(str(v.subs(at))) for i, v in Y.items() if v.subs(at)}
    q = U.get(Y, at)
    G = U.orbit(q)
    T = G+[U.col(U.get({i: v.diff(k) for i, v in Y.items()}, at)) for k in at]
    r = [len(U.span(G)), len(U.span(G+[U.col(q)])), len(U.span(T[:-1])),
         len(U.span(T)), 126-len(jacobian(c)), len(U.span(U.evaluate(T)))]
    assert r[:2] == [14, 14+value] and r[3:5] == [17, 19-2*value], r
    assert value or r[2] == 16
    assert not value or r[5] == 8
    return r


def image():
    m = tensor_matrix(Y)
    ctx = flint.fmpq_mpoly_ctx.get(tuple(map(str, (*chart, s, t, z))))

    def convert(f):
        return ctx.from_dict({k: flint.fmpq(int(v.p), int(v.q))
                              for k, v in S.Poly(f, *chart, s, t, z).terms()})

    a, b, d, e, c, f, g, h, i, j = [convert(m[u, v]) for u in range(5) for v in range(u+1, 5)]
    delta = b*b-4*a*c
    assert delta and not (delta*j+c*(e-f)**2-b*(e-f)*(g-h)+a*(g-h)**2)
    p, q, r = c*j-f*i+g*h, -b*j+d*i-e*h, a*j-d*g+e*f
    l, w = -a*i+b*g-c*e, a*h-b*f+c*d
    assert l and w and not (p*w*w-q*l*w+r*l*l)
    v = m.subs(dict(zip(chart, [1, 0, 0, 0, 1])))
    assert S.expand(forms(v).det()) == -z
    x, y, u, k = S.symbols("x y u k")
    Q = C.normal(x, y, u, k, -y*u)
    assert C.invariants(Q)[1] == 0
    assert S.expand(cubic(pfaffians(Q))-(y*k-u**2)*(x*u-y**2)) == 0
    assert C.invariants(C.normal(0, 0, 0, 0, 1))[1] == 1
    assert C.invariants(C.normal(0, 1, 1, 0, 0))[1] == 1
    return dict(delta=str(delta), pfaffians=list(map(str, [l, w])),
                special_matrix=[[str(y) for y in row] for row in v.tolist()])


def compute():
    rows = planes()
    I = rows[82][-1]
    p = {i: U.X[i] for i in I}
    y = U.A.solve(p, [7, 11, 21], {21: S.Integer(1)}, {})
    a = test_linear(I, y)
    I = rows[83][-1]
    assert I == [1, 3, 5, 7, 9, 16, 22, 24, 31, 57, 59, 66]
    b = test_linear([i for i in I if i not in (1, 3, 5)], {41: S.Integer(1)})
    assert not U.A.pair(Y, Y)
    assert lie_basis(5)[8] == S.eye(5)[:, 3]*S.eye(5)[0, :]
    assert lie_actions(5)[8]*vec(Y) == S.zeros(126, 1)
    eq = jacobi(I)
    assert len(eq) == 3
    return dict(planes=[p for _, _, p, _ in rows], first=a, second=b, restricted=list(map(str, eq)),
                family=U.A.encode(Y), ranks=[ranks(0), ranks(1)], evaluation=image())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(compute(), indent=2)+"\n"
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text() == result
    print("Verified planes 82 and 83, the 17-dimensional component and its evaluation image.")
