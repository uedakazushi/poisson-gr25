#!/usr/bin/env python3
"""Exact cubic obstruction, orbit data and generic evaluation of D_(19,0)."""
from argparse import ArgumentParser
from itertools import combinations
import json
import sympy as S

import verify_fivefold_projective_lines as C
from verify_fivefold_nonvertical_e5 import (
    A, E, P, at, bracket, col, evaluate, orbit, rank, symtensor, t,
)
from verify_fivefold_brho_constants import T

Q = T.CAP
DEST = C.DEST.with_name("fivefold_mixed_triple.json")
Z = {17: -(1+t), 61: 1-t, 18: -1, 58: 1, 76: t}
X = {19: 2*(3+4*t-3*t**2), 62: -2*(3-4*t-3*t**2),
     77: -(9+7*t+3*t**2-3*t**3), 78: -8*t, 82: 9-7*t+3*t**2+3*t**3}
f = (1+3*t**2)*(47-3*t**2)
Y = {53: -f, 79: 8*(1+t)*(7-3*t**2), 84: -8*(1-t)*(7-3*t**2), 83: -t*f, 101: f}


def lines():
    rows = json.loads(C.DEST.read_text())["cases"]
    for j, k, indices, ideal in [
        (19, 0, [17, 18, 25, 28, 30, 58, 61, 76],
         "x30,x28,x25,x18+x58,x17*x58+x58*x61-x17*x76+x61*x76"),
        (32, 6, [10, 13, 15, 23, 26, 41, 56], "x56,x13+x23,x10-x23,x23^2+x15*x41")
    ]:
        row = rows[j]
        assert row["indices"] == indices and row["pieces"][k]["index"] == [k, 0]
        assert row["ideals"][k] == ideal
    for i in Z:
        assert C.W[i] == (1, 0, -1 if i in (17, 61) else 1)
    for i in (10, 13, 15, 23, 26, 41):
        assert C.W[i] == (1, 1, -2 if i == 26 else 0)


def triple():
    z, x, y = map(symtensor, (Z, X, Y))
    for rel in [bracket(z, z), bracket(z, x)]:
        assert not any(S.expand(v) for v in rel.values())
    a, b = bracket(x, x), bracket(z, y)
    assert not any(S.expand(a.get(i, 0)+2*b.get(i, 0)) for i in set(a)|set(b))
    z, x, y = [at(row, 2) for row in (Z, X, Y)]
    J = [bracket(z, u) for u in E]
    G = orbit(z)
    family = G+[col(at(Z, 2, True))]
    return dict(parameter=2, G=rank(G, 14), family=rank(family, 15),
                with_kernel=rank(family+[col(x)], 16), J=rank(J, 110),
                obstructed=rank(J+[bracket(x, y)], 111), evaluation=rank(evaluate(G), 10))


def w(i):
    g = S.eye(5)
    g[i, i] = g[i+3, i+3] = 0
    g[i+3, i] = -1
    g[i, i+3] = 1
    return g


def stabilizer():
    assert A.pullback(5, w(1), Z) == {i: -S.sympify(c).subs(t, -t) for i, c in Z.items()}
    v = S.SparseMatrix(126, 1, {(i, 0): c for i, c in Z.items()})
    W = S.Matrix.hstack(*(M*v for M in A.lie_actions(5)))
    rows = [1, 2, 5, 8, 13, 14, 16, 17, 18, 19, 20, 53, 54, 67]
    minor = S.factor(W[rows, :14].det())
    assert minor == 20*t*(t-1)*(t+1)**6
    u = lambda i, j: S.SparseMatrix(5, 5, {(i, j): 1})
    for point, extra in [(0, [u(3, 0)]), (1, [u(3, 1)+u(4, 0)]),
                         (-1, [-u(1, 0)+u(3, 4)]), (None, [u(1, 4), u(4, 1)])]:
        def value(B):
            return B.diff(t) if point is None else B.subs(t, point)
        assert value(W).rank() == 14-len(extra)
        for g in extra:
            assert A.lie_action(5, g)*value(v) == S.zeros(126, 1)
    return dict(rows=rows, columns=list(range(14)), minor=str(minor))


def coefficients(M):
    return [S.factor(M[i, j]) for i, j in
            [(0, 1), (0, 2), (1, 2), (0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]]


def chart():
    v = symtensor(A.pullback(5, w(0), Z))
    a, b, c, d, e = coords = S.symbols("a b c d e")
    F = -b*(t+1)
    J = e*(t+1)
    M = Q.matrix([d*F, e*F-2*c*d, -2*c*e, -t*(2*a+d**2), -d*J, F, -e**2, -2*c+e**2, 0, J])
    for i, j in combinations(range(5), 2):
        p = P.entry(v, i, j)
        assert not any(m[5] for m in p)
        entry = sum(x*S.prod(u**l for u, l in zip(coords, m)) for m, x in p.items())
        assert S.expand(entry-M[i, j]) == 0
    return list(map(str, coefficients(M)))


def evaluation():
    D, F, G, I, J, r, s, h, w0, l, lam = S.symbols("D F G I J r s h w l L")
    q = Q.matrix([0, 1, 0, D, 0, F, G, 0, I, J])
    diag = Q.linear(S.diag(1, w0), 1)
    assert coefficients(diag*q*diag.T/w0**2) == [0, 1, 0, D/w0**2, 0, F/w0, G, 0, I*w0, J/w0]
    frame = Q.linear(S.Matrix([[r, s], [1, 1]]), 1)
    U = frame*q*frame.T
    T0 = Q.shear(S.cancel(U[2, 4]/U[1, 2]), h)
    a, b, c, _, e, f1, g, H, i, j = coefficients(T0*U*T0.T)
    k = g+H
    assert i == 0 and S.expand(S.diff(g, h)-c) == 0
    assert a == r*s*(r-s) and b == (r+s)*(r-s) and c == r-s
    assert S.expand(k-(D+F-G-I)*(r-s)) == 0
    assert S.expand(f1-(r-s)*((D+F)*r-(G+I)*s)) == 0
    R = S.factor(a*k**2-b*f1*k+c*f1**2)
    assert R == (D+F)*(G+I)*(r-s)**5
    y = g.subs(F, -D)/(r-s)
    rel = y**2-(D**2-D*G+G**2-J)-(s/r)*(G+I)*(y+G-D)
    assert S.cancel((a*j+e*f1).subs(F, -D)-rel*r*s*(r-s)**2) == 0
    assert S.expand(k.subs(F, -D)+(G+I)*(r-s)) == 0
    assert Q.linear(l*S.eye(2), lam) == S.diag(l**2, l**2, l**2, l*lam, l*lam)
    return dict(horizontal_relation=str(R), second_factor="r*s*(r-s)^2")


def involution():
    a, b, c, l, r, s, z, i, j, k = S.symbols("a b c l r s w i j k")
    g = l*S.Matrix([[r, s*z], [1, z]])
    B = S.Matrix([[i, j], [j, k]])
    point = S.Matrix([[a, b], [b, c]])
    lo = g.inv().T*B.row_join(S.eye(2))
    hi = g.row_join(S.zeros(2))+point*lo
    new_lo = (-lo[0, :]).col_join(-hi[1, :])
    new_hi = (-hi[0, :]).col_join(lo[1, :])
    gp = S.Matrix([[-1, b/c], [0, -1/c]])*g
    Bp = B+l**2/c*S.Matrix([[1, z], [z, z**2]])
    assert all(S.cancel(e) == 0 for e in gp.T*new_lo-Bp.row_join(S.eye(2)))
    assert S.cancel((new_hi[:, 2:]*gp.T)[1, 1]+1/c) == 0
    assert S.cancel(gp[0, 0]-gp[0, 1]/z+l*(r-s)) == 0
    pull = S.diag(-1, 1, 1, -1, 1)*w(1)
    v = A.pullback(5, w(0), Z)
    assert A.pullback(5, pull, v) == {i: S.sympify(c).subs(t, -t) for i, c in v.items()}


def compute():
    lines()
    involution()
    return dict(stabilizer=stabilizer(), chart=chart(), evaluation=evaluation(), triple=triple())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        DEST.write_text(json.dumps(data, indent=2)+"\n")
    else:
        assert data == json.loads(DEST.read_text())
    print("PASS: D_(19,0), cubic obstruction, stabilizers and evaluation")
