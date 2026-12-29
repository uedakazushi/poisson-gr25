#!/usr/bin/env python3
"""Tangent-line horizontal stabilizer on Y5, in both signs (over Q)."""

import sympy as S

from verify_fivefold_fixed_001_secant import (
    P, ad, c, coord, d, pairs, pol, sp, field, wedge, form, fixed,
    E, F, Euler, bracket, span, bivector, A, B, C, D, R, idx, chart,
    alpha, beta, p, q, t, u, g, l,
)
from verify_fivefold_nonvertical_e5 import V, orbit, evaluate
from verify_intrinsic_orbit_action import pullback

r, s, j, k, z = S.symbols("r s j k z")
pars = (r, s, j, k, t, g, l)


def tangent_kernel():
    K = S.Matrix.vstack(ad(c)[0], ad(d)[0])
    assert K.rank() == 39
    v = S.symbols("x1:12")
    x = (None,) + v
    col = S.zeros(50, 1)
    for ij, val in {
        (0, 1): x[1], (0, 2): -x[4]+2*x[5], (0, 3): x[2], (0, 4): x[3],
        (0, 5): -x[8], (0, 6): x[4], (1, 2): -x[8]/2, (1, 3): x[5],
        (1, 4): x[6], (1, 5): x[9]/2, (1, 6): x[7],
        (3, 4): x[8], (4, 6): x[9],
    }.items():
        col[pairs.index(ij)] = val
    col[45], col[46] = x[10], x[11]
    M = col.jacobian(v)
    assert M.rank() == 11 and not any(K*M)
    variables, eq = pol(M)
    assert list(variables) == list(v)
    I = S.groebner(eq, *v, order="grevlex", domain=S.QQ)
    tests = [
        x[11]**2, x[9]**2, x[4]*x[9]+x[8]**2-x[10]**2,
        x[2]*x[9]-4*x[5]*x[8],
        2*x[10]*x[7]-x[10]*x[8]-2*x[11]*x[6]+x[4]*x[9],
        2*x[3]*x[7]+x[3]*x[8]-2*x[4]*x[6],
    ]
    assert all(not I.reduce(f.expand())[1] for f in tests)
    out = {}
    for sign in (-1, 1):
        f = sign*t
        vals = S.Matrix([r, s, j*k/f, j, 0, k, f/2, f, 0, t, 0])
        sub = dict(zip(v, vals))
        assert all(not e.xreplace(sub).expand() for e in eq)
        out[sign] = M*vals
    return out


def chart_form(Y, sign):
    f = sign*t
    U = [field(T) for T in sp]
    xi = -P*Y[:45, :]/6+S.Matrix(coord(g*c+l*d))
    e = S.Matrix([0, 0, 0, -D, -R])
    psi = wedge(S.eye(5)[:, 3], S.Matrix([0, D/2, R, 0, 0]))
    psi -= wedge(S.eye(5)[:, 4], S.Matrix([D, R/2, 0, 0, 0]))
    M = t*psi + wedge(e, S.Matrix.hstack(*U)*xi)
    M += sum((Y[a]*wedge(U[i], U[b]) for a, (i, b) in enumerate(pairs)), S.zeros(5))
    col = S.Matrix([M[i, b] for i, b in idx]).expand()
    expected = S.Matrix([
        r-s*C, j*k/f-2*j*C, D*(2*j/3-l)-s*R, (t+f)*D-R*(4*j/3+l),
        k-2*f*C, D*((f-3*t)/6-g), R*((3*t-5*f)/6-g),
        (f-t)*R, 0, 0,
    ])
    assert not any((col-expected).expand())
    return col


x,y,v,w = S.symbols('x y v w')


def transformed(col,U,V=S.zeros(5,1)):
    M=S.zeros(5)
    for i,(i0,i1) in enumerate(idx):
        M[i0,i1]=col[i]
    M=M-M.T
    W=(U*M*U.T).xreplace(dict(zip(chart,U.inv()*(S.Matrix(chart)-V))))
    return S.Matrix([W[i0,i1] for i0,i1 in idx])


def normalizer(M, eps):
    f=t*eps
    for U,V0,do in [
        (S.eye(5),S.Matrix([0,0,v,0,0]),{r:r+s*v,k:k+2*f*v}),
        (S.Matrix([[1,2*w,w**2,0,0],[0,1,w,0,0],[0,0,1,0,0],[0,0,0,1,w],[0,0,0,0,1]]),S.zeros(5,1),{r:r+w*j*k/f+w*w*k,s:s+2*w*j+2*f*w*w,j:j+2*f*w,l:l+2*g*w}),
        (S.diag(x**2,x*y,y**2,x,y),S.zeros(5,1),{r:x**3*y*r,s:x**3/y*s,j:x**2*j,k:x*y**3*k,t:x*y*t,g:x*y*g,l:x*x*l})
    ]:
        assert not any((transformed(M,U,V0)-M.xreplace(do)).expand())


def dimensions(Y, col):
    sample = dict(zip(pars, [2, 3, 5, 7, 1, 13, 11]))
    assert S.Matrix.hstack(*[ad(x)[0]*Y.xreplace(sample) for x in sp]).rank() == 8
    point = bivector(col.xreplace(sample))
    assert not bracket(point, point)
    G = orbit(point)
    T = col.jacobian(pars).xreplace(sample)
    J = G + [Euler.sparse_column(bivector(T[:, i])) for i in range(T.cols)]
    ranks = (len(span(G)), len(span(G+[Euler.sparse_column(point)])),
             len(span(J)), len(span(evaluate(J))))
    assert ranks == (12, 13, 15, 10)
    print("G, H, family, evaluation", ranks)


def minus(target):
    M, _ = form(*fixed())
    # Push forward by the chart action of [[1,1],[0,z]].
    L = S.Matrix([[1, 2, 1, 0, 0], [0, z, z, 0, 0], [0, 0, z**2, 0, 0],
                  [0, 0, 0, 1, 1], [0, 0, 0, 0, z]])
    x, y = 2*t/z-j, 2*t/z+j-s*z
    a = k/z**3
    sub = dict(zip(chart, L.inv()*S.Matrix(chart)))
    sub.update({alpha: x, beta: y, t: t/z, p: a, q: a*y/x, u: r/z-a-a*y/x,
                g: g/z, l: l-g/z})
    assert not (alpha*q-beta*p).xreplace(sub).cancel()
    N = (L*M*L.T).xreplace(sub)
    for h, (i, b) in enumerate(idx):
        num, den = N[i, b].cancel().as_numer_denom()
        assert den.subs(z, 0) and not num.subs(z, 0).has(S.zoo)
        assert not ((num/den).subs(z, 0)-target[h]).cancel()


def as_column(co):
    return V.combine({i: F(str(a)) for i, a in co.items() if a}, E)


def plus(target):
    path = [
        {55: 1, 104: -1, 115: -2, 116: S.Rational(1, 2), 118: -S.Rational(1, 2),
         119: 2, 121: -S.Rational(1, 2), 124: 1},
        {19: 1, 44: 4, 45: -1, 52: -2, 62: -1, 74: -8, 77: -2, 81: -8,
         86: -4, 92: -4, 93: 1},
        {10: -16, 15: 32, 49: -16, 56: 16}, {13: 64},
    ]
    pt = dict(zip(pars, [1, -2, 0, 0, 1, S.Rational(2, 3), 1]))
    terms = [as_column(vec) for vec in path]
    assert terms[0] == bivector(target.xreplace(pt))
    for n in range(7):
        total = {}
        for i in range(4):
            if 0 <= n-i < 4:
                for key, val in bracket(terms[i], terms[n-i]).items():
                    total[key] = total.get(key, 0)+val
        assert not any(total.values())
    end = {i: sum(vec.get(i, 0) for vec in path) for i in range(126)}
    assert len(E) == 126
    ranks = [len(span([bracket(v, h) for h in E])) for v in (terms[0], as_column(end))]
    assert ranks == [110, 110]
    print("endpoint Jacobi ranks", ranks)
    m = S.Rational(1, 8)
    L = S.Matrix([[1, -1, 0, m, -m], [0, 0, 0, -m, -m], [0, 0, 1, 0, 0],
                  [0, 0, 0, 4*m, -4*m], [4, 4, 0, 0, 0]])
    after = pullback(5, L, {i: a for i, a in end.items() if a})
    assert after == {19: -5, 45: 3, 62: 5, 77: 32, 82: -10, 93: -3, 95: 6}
    a, b, h = (S.Matrix(v) for v in ([2*A, B, 0, D, 0], [0, B, 2*C, 0, R],
                                      [0, 0, 0, -5*D, -5*R]))
    M = 8*wedge(a, b)+S.Rational(6, 5)*wedge(a, h)-2*wedge(b, h)
    after[77] -= 16
    assert as_column(after) == bivector([M[i, j0] for i, j0 in idx])


if __name__ == "__main__":
    both = tangent_kernel()
    for sign, test in [(-1, minus), (1, plus)]:
        col = chart_form(both[sign], sign)
        normalizer(col, sign)
        dimensions(both[sign], col)
        test(col)
    print("verified")
