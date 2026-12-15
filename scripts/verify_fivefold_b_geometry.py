#!/usr/bin/env python3
"""Diagonal foliations on the Segre surface and global E5 orbit leaves.

The Poisson tensors are read from their Euler coefficients. Verify the
chart transformations, the Lie brackets and the four primitives on the
solvable group. Rational centre and leaf arguments are in the paper.
"""
from argparse import ArgumentParser
from itertools import combinations
import json
import sympy as S

from verify_fivefold_nonvertical_e5 import (
    CERTIFICATE as OLD, P, curve, plane, symtensor, t, u, v,
)

CERTIFICATE = OLD.with_name("fivefold_b_geometry.json")
a, b, c, d, e = S.symbols("a b c d e")
base = (a, b, c, d, e)
p, q, alpha, beta = S.symbols("p q alpha beta")
L = p-16*q
M = 3*p+32*q
weights = (2*M-L, M, L, 2*M, M+L)


def chart(row):
    tensor = symtensor(row)
    result = S.zeros(5)
    for i, j in combinations(range(5), 2):
        poly = P.entry(tensor, i, j)
        assert not any(m[5] for m in poly)
        result[i, j] = S.factor(sum(
            coeff*S.prod(x**l for x, l in zip(base, m[:5]))
            for m, coeff in poly.items()))
    return result-result.T


def wedge(x, y):
    return x*y.T-y*x.T


def check(M):
    assert M.applyfunc(S.cancel).is_zero_matrix


def changed(pi, vals, target):
    jac = S.Matrix(vals).jacobian(base)
    check(jac*pi*jac.T-target)
    return S.factor(jac.det())


def segre():
    A = {14: p+4*q, 27: -p-4*q, 47: 2*p+8*q,
         42: 3*p+52*q, 91: -2*(p+14*q)}
    D = {55: p+24*q, 86: -20*q, 88: -2*p-28*q,
         99: 2*p+28*q, 104: 4*p+36*q, 119: 20*q}
    z = chart(A)*alpha+chart(D)*beta
    T = S.diag(*weights)*S.Matrix(base)
    X = S.Matrix([0, beta, 0, alpha*b, alpha*c])
    check(z-wedge(X, T))
    at = {p: t, q: 1, alpha: 7/(2*(t+14)), beta: S.Rational(1, 4)}
    check(z.subs(at)-chart(curve()[0]))
    h = alpha/beta
    systems = [
        (z, (b/beta, a, c, d-h*b*b/2, e-h*b*c), (2*M-L, L, 2*M, L+M)),
        (z.subs(beta, 0), (e/(alpha*c), a, c, b, d-b*e/c), (2*M-L, L, M, 2*M)),
        (z.subs(beta, 0), (d/(alpha*b), a, c, b, e-c*d/b), (2*M-L, L, M, L+M)),
    ]
    info = []
    for tensor, vals, wt in systems:
        target = S.zeros(5)
        for i, w in enumerate(wt, 1):
            target[0, i] = w*vals[i]
        determinant = changed(tensor, vals, target-target.T)
        assert determinant != 0
        info.append(dict(coords=list(map(str, vals)), det=str(determinant)))
    # The two monomial coordinate changes for the rational centre.
    for mat, wt in [
        ([[0, 1, 0, 0], [0, -1, 0, 1], [1, 3, 0, -2], [0, 2, 1, -2]],
         [2*M-L, L, 2*M, L+M]),
        ([[0, 1, 0, 0], [0, 0, 1, 0], [1, 1, -2, 0], [0, 0, -2, 1]],
         [2*M-L, L, M, 2*M]),
    ]:
        m = S.Matrix(mat)
        assert abs(m.det()) == 1
        check(m*S.Matrix(wt)-S.Matrix([L, M, 0, 0]))
    assert S.Matrix([L, M]).jacobian((p, q)).det() == 80
    return dict(weights=list(map(str, weights)), systems=info)


def qplane():
    tensor = chart(plane(u, v))
    X = S.Matrix([0, 1, 0, b, c])
    T = S.diag(20, 8, -4, 16, 4)*S.Matrix(base)
    Y = S.Matrix([0, 0, v, -a*u, -b*u])
    Z = S.Matrix([0, 0, 0, 0, 1])
    check(tensor-wedge(X, T)-wedge(Y, Z))
    D, E = d-b*b/2, e-b*c
    target = S.zeros(5)
    target[0, 1] = -20*a
    target[1, 2] = -4*c
    target[1, 3] = 16*D
    target[1, 4] = 4*E
    target[2, 4] = v
    target[3, 4] = -a*u
    assert changed(tensor, (a, b, c, D, E), target-target.T) == 1
    info = []
    for row, f, z in [(tensor, c/v, v*D+a*u*c),
                      (tensor.subs(v, 0), -D/(a*u), a*u*c)]:
        y = b-4*f*E
        coords = (y, a, z, f, E)
        goal = S.zeros(5)
        goal[0, 1], goal[0, 2], goal[3, 4] = 20*a, 16*z, 1
        det = changed(row, coords, goal-goal.T)
        assert det != 0
        info.append(dict(f=str(f), z=str(z), det=str(det)))
    # Now use independent (y,a,z,f,e') in place of (a,b,c,d,e).
    source = S.zeros(5)
    source[0, 1], source[0, 2], source[3, 4] = 20*b, 16*c, 1
    s, cas = b/c, c**5/b**4
    check(S.Matrix([b-cas*s**5, c-cas*s**4]))
    goal = S.zeros(5)
    goal[0, 1], goal[2, 3] = 1, 1
    dar = changed(source-source.T, (a/(4*s), s, d, e, cas), goal-goal.T)
    assert dar != 0
    return dict(charts=info, darboux_det=str(dar))


def group():
    def mat(i, j):
        m = S.zeros(5)
        m[i, j] = 1
        return m
    X = mat(0, 4)+mat(1, 3)+mat(2, 1)
    Y = v*mat(1, 4)-u*mat(2, 0)
    Z = mat(2, 4)
    T = S.diag(10, -2, 6, -10, 2)
    k = u+v
    assert X*Y-Y*X == k*Z
    for w, m in zip([8, -4, 4], [X, Y, Z]):
        assert T*m-m*T == w*m and Z*m == m*Z
    x, y, z, l = S.symbols("x y z l", nonzero=True)
    nil = x*X+y*Y+z*Z
    assert (nil**3).is_zero_matrix
    n = S.eye(5)+nil+nil**2/2
    inv = S.eye(5)-nil+nil**2/2
    assert n*inv == S.eye(5)
    # l=exp(4s). Right Maurer--Cartan form, ordered X,D,Y,Z.
    R = S.Matrix([[1, 0, 0, -2*x/l],
                  [0, 0, 0, 1/(4*l)],
                  [0, 1, 0, y/l],
                  [-k*y/2, k*x/2, 1, (-4*z+6*k*x*y)/(4*l)]])
    coords = [x, y, z, l]
    generators = [X, T, Y, Z]
    for j, coord in enumerate(coords):
        velocity = n.diff(coord) if j < 3 else n*T/(4*l)
        check(velocity*inv-sum((R[i, j]*m for i, m in enumerate(generators)), S.zeros(5)))
    ad = S.Matrix([[l**2, -8*x, 0, 0],
                   [0, 1, 0, 0],
                   [0, 4*y, 1/l, 0],
                   [-k*y*l**2, -4*z+6*k*x*y, k*x/l, l]])
    for j, factor in enumerate([l**2, 1, 1/l, l]):
        check(factor*n*generators[j]*inv
              - sum((ad[i, j]*m for i, m in enumerate(generators)), S.zeros(5)))
    omega = S.diag(*([S.Matrix([[0, 1], [-1, 0]])]*2))
    J = S.Matrix([l**2*(1+4*k*y*y)/8, -x+4*y*z-2*k*x*y*y, (z-k*x*y/2)/l, -l*y])
    check(J.jacobian(coords)-ad.T*omega*R)
    assert S.factor(J.jacobian(coords).det()) != 0
    assert S.expand(8*J[0]-4*k*J[3]**2) == l**2
    assert S.cancel(-J[1]-4*J[2]*J[3]) == x
    return dict(primitives=list(map(str, J)), jacobian=str(S.factor(J.jacobian(coords).det())))


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = dict(segre=segre(), plane=qplane(), group=group())
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+"\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print("PASS: Segre foliations, E5 Darboux charts and projective leaf primitives")
