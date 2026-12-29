#!/usr/bin/env python3
"""Secant stabilizer on Y5. Exact fixed equations and full 126-column test."""

from itertools import combinations

import sympy as S

from verify_fivefold_fixed_001_finite import P, ad, b, c, coord, d, pairs, pol, sp
from verify_fivefold_nonvertical_e5 import E, F, P as Euler, bracket, evaluate, orbit
from verify_fivefold_quintic_local import span

alpha, beta, p, q, t, u, g, l = pars = S.symbols("alpha beta p q t u g l")
A, B, C, D, R = chart = S.symbols("A B C D R")
idx = list(combinations(range(5), 2))


def fixed():
    # Indices of the ten symmetric pairs start at zero.
    K = S.Matrix.vstack(ad(b)[0], ad(d)[0])
    assert K.rank() == 39
    x = (None,) + S.symbols("x1:12")
    Y = S.zeros(50, 1)
    for ij, z in {
        (0, 1): x[1], (0, 2): x[2], (0, 4): x[3], (0, 5): 2*x[4],
        (1, 2): x[4], (1, 3): x[5], (1, 4): x[6], (1, 5): x[7],
        (1, 6): -x[8]/2, (3, 4): x[8], (4, 6): x[9],
    }.items():
        Y[pairs.index(ij)] = z
    Y[45], Y[49] = x[10], x[11]
    M = Y.jacobian(x[1:])
    assert M.rank() == 11 and not any(K*M)
    v, eq = pol(M)
    assert list(v) == list(x[1:])
    # Exact linear combinations of the quadratic equations, before specialization.
    I = S.groebner(eq, *v, order="grevlex", domain=S.QQ)
    w, y, z, h, i, j, s = x[4], x[8], x[10], x[5], x[7], x[9], x[11]
    tests = [
        s**2, (2*w-y)*(2*z+2*w+y), 2*z*z+4*w*w+8*w*y+y*y,
        -4*z*z+(2*w+y)**2-8*h*i, i*(i-j),
        4*z*j-8*s*x[6]+(2*w-y)*(2*i-j),
        (2*w+3*y)*x[2]-(20*w+6*y)*h, (12*w+10*y)*i-(6*w+y)*j,
    ]
    assert all(not I.reduce(f.expand())[1] for f in tests)
    repl = dict(zip(v, (q, beta, u, -3*t/2, 0, p, alpha, t, alpha, t, 0)))
    assert {f.xreplace(repl).expand() for f in eq} == {0, 8*(alpha*q - beta*p)}
    Y = Y.xreplace(repl)
    assert P*Y[:45, :] == S.Matrix(coord(2*beta*d + 4*alpha*b - 6*t*c))
    X = -P*Y[:45, :]/6 + S.Matrix(coord(g*b+l*d))
    return Y, X


def field(T):
    Z, T = S.Matrix([[A, B], [B, C]]), S.Matrix(T)
    w = T[2:, :2]*Z + T[2:, 2:]
    h = Z*w - T[:2, :2]*Z - T[:2, 2:]
    return S.Matrix([h[0], h[1], h[3], *(S.Matrix([[D, R]])*w)])


def wedge(v, w):
    return v*w.T-w*v.T


def form(Y, X):
    U = [field(T) for T in sp]
    e = S.Matrix([0, 0, 0, -D, -R])
    psi = wedge(S.eye(5)[:, 3], S.Matrix([0, D/2, R, 0, 0]))
    psi -= wedge(S.eye(5)[:, 4], S.Matrix([D, R/2, 0, 0, 0]))
    M = t*psi + wedge(e, S.Matrix.hstack(*U)*X)
    M += sum((Y[k]*wedge(U[i], U[j]) for k, (i, j) in enumerate(pairs)), S.zeros(5))
    col = S.Matrix([M[i, j] for i, j in idx]).expand()
    expected = [
        q-beta*B, u+4*t*B, -D*(2*beta/3+l), 4*t*D+R*(beta/3-l),
        p-alpha*B, 0, -D*alpha, D*(2*alpha/3-g), -R*(alpha/3+g), 0,
    ]
    assert not any((col-S.Matrix(expected)).expand())
    return M, col


def bivector(col):
    # Pad the unused sixth variable as in verify_fivefold_nonvertical_e5.
    z = [{m+(0,): F(str(v)) for m, v in S.Poly(f, *chart).terms() if v} for f in col]
    return z[:4]+[{}]+z[4:7]+[{}]+z[7:9]+[{}]+z[9:]+[{}, {}]


def check():
    Y, X = fixed()
    M, col = form(Y, X)
    base = dict(zip(pars, [1, 2, 3, 6, 1, 0, 5, 7]))
    assert S.Matrix.hstack(*[ad(x)[0]*Y.xreplace(base) for x in sp]).rank() == 8
    m = M.xreplace(base).xreplace(dict(zip(chart, [1, 2, 3, 4, 5])))
    assert m.rank() == 4
    point = bivector(col.xreplace(base))
    assert not bracket(point, point)
    assert len(E) == 126
    J = [bracket(point, v) for v in E]
    O = orbit(point)
    tangent = col.subs(q, beta*p/alpha).jacobian([a for a in pars if a != q]).xreplace(base)
    T = [Euler.sparse_column(bivector(v)) for v in tangent.columnspace()]
    ranks = (len(span(J)), len(span(O)), len(span(O+[Euler.sparse_column(point)])),
             len(span(O+T)), len(span(evaluate(O+T))))
    print("Jacobi, G, H, image, evaluation", ranks)
    assert ranks == (110, 12, 13, 16, 10)
    print("verified")


if __name__ == "__main__":
    check()
