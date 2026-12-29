#!/usr/bin/env python3
"""Euler support six on Y4: reconstruction, equivalences and actual arcs.

Run from the repository root with SymPy.  The calculation is over Q and
rational function fields, with no substitution of numerical test values.
"""
from itertools import combinations

import sympy as s

from verify_fourfold_component_slices import (
    Space, basis_and_fields, lie, linear, schouten, unpack,
)

assert __debug__
triples = list(combinations(range(8), 3))
p, q, a, r, b, D, c, e = [s.eye(8)[i, :] for i in range(8)]  # D stands for -d
x, y, z, t, j, w, g, f = s.symbols("x y z t j w g f")
A, B, C, R = s.symbols("A B C R")
k, l, m, h, u = s.symbols("k l m h u")
delta, rho, eta = s.symbols("delta rho eta")


def mat(*args):
    K = s.zeros(6)
    for i, col, v in args:
        K[i, col] += v
    return K


def restore(H, axes, K):
    """Rows of S are e_1,e_2,e_3,l_1,l_2,l_3 in the global Euler basis."""
    assert K*K == s.zeros(6)
    V = s.eye(6)[:, axes]
    S = ((V.row_join(K*V)).inv()*s.Matrix.vstack(*H)).applyfunc(s.factor)
    out = {}
    for i, J in enumerate(triples):
        U = S[:, J]
        out[i] = (sum(U[[d+3, (d+1) % 3, (d+2) % 3], :].det() for d in range(3))
                  + t*U[:3, :].det())
    return clean(out)


def clean(P):
    return {i: val for i, v in P.items() if (val := s.factor(v)) != 0}


def check(P, Q, scale=1):
    diff = clean({i: P.get(i, 0) - scale*Q.get(i, 0) for i in P.keys() | Q.keys()})
    assert not diff, diff


def translate(A=0, B=0, C=0, R=0):
    return s.Matrix.vstack(
        p+A*c+C*a-2*B*b+(A*C-B*B)*e, q-A*D+R*a-B*c-C*b+(A*R-B*C)*e,
        a+A*e, r-B*D+R*b-2*C*c+(B*R-C*C)*e, b+B*e, D-R*e, c+C*e, e,
    )


def shear(t):
    return s.Matrix.vstack(
        p, q+2*t*p, a, r+t*q+t*t*p, b+t*a, D-3*t*c-3*t**2*b-t**3*a,
        c+2*t*b+t**2*a, e,
    )


def act(P, M):
    return clean({i: sum(v*M[triples[l], J].det() for l, v in P.items())
                  for i, J in enumerate(triples)})


def torus(P, d=delta, scalar=1):
    weights = (2, 0, 3, -2, 1, -3, -1, 0)
    degrees = (2, 2, 1, 2, 1, 1, 1, 0)
    return {i: scalar*v*rho**sum(weights[k] for k in triples[i])
            * d**(sum(degrees[k] for k in triples[i])-4) for i, v in P.items()}


def aa(t):
    return {1: t, 2: 1, 6: -1, 12: 1, 28: -1}


def bb(k, l=1):
    return {2: 1, 6: -1, 7: k, 17: l, 41: l}


def cc(k, l, h):
    return {2: 1, 6: -2, 0: k, 7: l, 42: h}


def dd(t):
    return {17: 1, 41: 1, 51: 1, 52: -1, 54: t}


def e1(u, h, l):
    return {10: u, 17: -1, 25: -4, 41: 2, 42: h, 44: -u, 45: l, 53: 1, 54: u}


def phi(h, k, u, l, m):
    return {7: k, 10: u, 17: 1, 25: h, 41: -2, 42: l, 45: m}


def ff(i, k, m):
    if i == 1:
        return {10: k, 17: 2, 41: -1, 44: m}
    return {17: 2, 20: k, 41: 1, 55: m}


def reconstruct():
    check(restore([c, b, a+D, r, q, p], [3, 4, 5], mat((0, 5, 1), (1, 3, -1), (2, 4, 1))),
          aa(-t))
    check(restore([c, b, a, r, q-e, p], [1, 2, 5], mat((0, 5, 1), (3, 1, -1), (4, 2, 1))),
          bb(t), -1)
    K = mat((0, 5, x), (3, 2, y), (4, 2, 2*z), (3, 1, -z))
    check(restore([e, b, a, r, q, p], [1, 2, 5], K), cc(-y/z, 2*z*t, 2*z/x), -1/(2*z))
    K = mat((3, 0, -1), (4, 2, -1), (5, 1, 1))
    check(restore([e, c, b, a+D, r, p], [0, 1, 2], K), dd(-t))
    K = mat((4, 0, x), (5, 0, 2*y), (4, 3, y), (5, 3, 4*z), (1, 0, -2*z), (4, 2, -z))
    check(restore([e, c, b, a, q, p+D], [0, 2, 3], K), e1(y/z, -4*z*t, (2*x*z-y*y)/z**2),
          1/(4*z))
    K = mat((1, 0, 1), (2, 0, j), (3, 0, -j*j), (4, 0, g), (4, 1, j*j/2),
            (4, 2, -j), (4, 3, -s.Rational(1, 2)), (5, 0, f),
            (5, 1, -j*y+j*j*z), (5, 2, y), (5, 3, z))
    e0 = restore([a, e, b, p, c, q], [0, 2, 3], K)
    assert s.cancel(e0[0]+1/(y-2*j*z)) == 0
    for i in (1, 3):
        K = mat((i, 0, 1), (4, 0, g), (4, 4-i, -s.Rational(1, 2)), (5, 0, f),
                (5, 2, y), (5, 4-i, z))
        axes = [0, 2, 4-i]
        if i == 3:
            check(restore([a, e, b, p, c, q], axes, K), phi(-1/y, 2*g, (f+2*g*z)/y, t, 2*z/y))
        constants = ([-t, (f+2*g*z)/y, 2*g] if i == 1 else [-2*g, -(f+2*g*z)/y, t])
        check(restore([e, c, b, a, p, D], axes, K),
              ff(i, 2*z/y, (i-2)/y) | dict(zip([42, 45, 54], constants)))
    print("K to trivector: seven strata, including Z1 = 0")


def actions():
    check(act(bb(k), translate(R=R)), bb(k))
    check(torus(bb(k), 1), bb(k*rho**3), rho**3)
    check(act(cc(k, l, h), shear(t)*translate(R=R)), cc(k+3*t, l-R, h))
    check(torus(cc(0, 0, h)), cc(0, 0, h*delta**-3*rho), delta*rho**3)
    check(act(dd(t), s.Matrix.vstack(r, q, -D, p, c, -a, b, e)), dd(-t))
    check(act(dd(t), translate(A, R=R)), dd(t))
    for i, v in torus(dd(t)).items():
        expect = delta**-2*t if i == 54 else rho**3/delta*dd(t)[i]
        assert s.rem(s.cancel(v-expect).as_numer_denom()[0], rho**6-1, rho) == 0
    e1_image = act(e1(u, h, l), shear(t)*translate(-2*t))
    check(e1_image, e1(u-9*t, e1_image[42], e1_image[45]))
    check(act(e1(u, h, l), translate(0, B, C)), e1(u, h+2*B*u-3*C, l-6*B))
    check(torus(e1(0, 0, 0), rho**-5), e1(0, 0, 0), rho**8)
    U = u+(2*h+1)*t
    check(act(phi(h, k, u, l, m), shear(t)*translate(0, B, C, R)),
          phi(h, k, U+B*k, l+B*B*k+2*B*U+(h-1)*C+2*m*t, m+(h+2)*B))
    d = eta*rho**3
    check(torus(phi(h, k, u, l, m), d, eta),
          phi(h, eta*rho**6*k, rho**2*u, l/eta/rho**2, m/eta/rho**4))
    for i, coeffs in [(1, [2*B*k+C, -A*k+B, -3*A]), (3, [3*C, -B+C*k, -A-2*B*k])]:
        check(act(ff(i, k, m), translate(A, B, C, R)),
              ff(i, k, m) | dict(zip([42, 45, 54], coeffs)))
    f1 = act(ff(1, k, m), shear(t))
    check(f1, ff(1, k+2*t, m) | {i: f1.get(i, 0) for i in (42, 45, 54)})
    check(torus(ff(1, 0, m), d, eta), ff(1, 0, m/eta/rho**6))
    check(torus(ff(3, k, m), d, eta), ff(3, k/rho**2, m/eta/rho**10))
    print("residual actions: exact identities")


def arcs():
    def top(P, n):
        coeffs = {i: s.Poly(v, R) for i, v in P.items()}
        assert max(poly.degree() for poly in coeffs.values()) == n
        return {i: poly.nth(n) for i, poly in coeffs.items()}
    check(top(act(bb(k, -R**2), translate(R)), 2), dd(-k), -1)
    K = (5*R+u)/2
    L = -3*R**4/4-3*u*R**3/4+l*R**2/2
    H = R**5*h/2+R**8-R**7*K/2-R**4*L
    assert s.Poly(H, R).LC() == s.Rational(1, 2)
    check(top(act(cc(K, L, H), translate(R, -R**2, R**3/2)), 5), e1(u, h, l),
          s.Rational(1, 2))
    print("arcs: B to D, C to E1")


def contraction(P):
    """Columns indexed by contracted directions, rows by resulting pairs."""
    pairs = list(combinations(range(8), 2))
    M = s.zeros(len(pairs), 8)
    for i, v in P.items():
        J = triples[i]
        for n, j in enumerate(J):
            M[pairs.index(J[:n]+J[n+1:]), j] = (-1)**n*v
    return pairs, M


def supports():
    psi = {0: 1, 10: u, 22: x, 25: -x*x/4, 17: w/2, 41: w, 45: x*w/2, 42: z}
    pairs, M = contraction(psi)
    axes = [0, 1, 2, 4, 6, 7]  # p, q, a, b, c, 1
    rows = [pairs.index(J) for J in [(0, 1), (0, 4), (0, 7), (0, 2), (1, 2), (2, 4)]]
    assert M[:, [3, 5]].is_zero_matrix
    assert s.factor(M[rows, axes].det()) in [w**3/4, -w**3/4]
    assert M[:, 6].subs(w, 0).is_zero_matrix
    q8 = {42: 3, 48: 3, 51: 2, 52: -1}  # times three
    _, M = contraction(q8)
    assert M[:, [0, 1]].is_zero_matrix and M.rank() == 6
    basis, fields = basis_and_fields()
    P = linear(basis, q8)
    assert len(Space([lie(f, unpack(P)) for f in fields]+[P])) == 8
    print("support of Psi, support and H-orbit dimension of q8")


def intrinsic():
    # Independent of the K criterion: all intrinsic chart Schouten coefficients.
    basis, _ = basis_and_fields()
    for P in [aa(t), bb(k), cc(k, l, h), dd(t), e1(u, h, l), phi(h, k, u, l, m),
              ff(1, k, m), ff(3, k, m)]:
        V = unpack(linear(basis, P))
        assert not clean(schouten(V, V))
    print("intrinsic Jacobi: all lower and upper terms")


if __name__ == "__main__":
    reconstruct()
    actions()
    arcs()
    supports()
    intrinsic()
