"""Exact checks for the rank-two net theorem on Gr(2,5).

The 70-row matrices impose necessary conditions, so their rank gives a
lower bound for the rank of the full system. The proof gives the converse.
The remaining checks are identities in polynomial rings over Z.
"""
from itertools import combinations
from random import Random

import sympy as sp
from flint import fmpz_mat


def projection():
    rng = Random(245)
    pairs = list(combinations(range(5), 2))
    cols = list(combinations(range(1, 10), 2))
    for k in range(2):
        tests = []
        for _ in range(70):
            mat = [[rng.randint(-3, 3) for _ in range(5)] for _ in range(3)]
            M = [[a[i]*b[j]-a[j]*b[i] for i, j in pairs]
                 for a, b in combinations(mat, 2)]
            tests.append([int(fmpz_mat([[r[0]+k*r[7], r[i], r[j]]
                                         for r in M]).det()) for i, j in cols])
        rank = fmpz_mat(tests).rank()
        assert rank == (25, 36)[k]
        print("rank(r), columns, rank, nullity:", 2*(k+1), len(cols),
              rank, len(cols)-rank)


def vec(name, n=3):
    return sp.Matrix(sp.symbols(name+"1:"+str(n+1)))


def zero(M):
    assert all(sp.expand(x) == 0 for x in M)


def star():
    # In V = Ce + Cs + T write xi = s wedge x + y and z = t s + u.
    # Graph lifts dx_i -> (dx_i, a cross dx_i) in the six horizontal
    # coordinates replace the omitted x_i by -a cross e_i.
    m, u, a, r = map(vec, ("m", "u", "a", "r"))
    I = sp.eye(3)
    M = sp.Matrix.hstack(*(m.cross(I[:, i]) for i in range(3)))
    A = sp.Matrix.hstack(*(a.cross(I[:, i]) for i in range(3)))
    du = sp.zeros(3, 1)
    dt = sp.zeros(3, 1)
    for i in range(3):
        du += M[:, i].cross(u).cross(A[:, i])
        for j in range(i):
            dt += M[j, i]*A[:, j].cross(A[:, i])
    zero(du - m.dot(u)*a - m.dot(a)*u)
    zero(dt + m.dot(a)*a)
    # N_a's skew part for the terms of degree 2 in a.
    p = vec("p")
    N = (m.dot(a)*r.dot(a)*p - (m.dot(p)*r.dot(a)+m.dot(a)*r.dot(p))*a)
    H = N.jacobian(r)
    zero(H-H.T-2*m.dot(a)*(p*a.T-a*p.T))
    print("star: two mixed terms, quadratic skew part verified")


def bracket(a, b):
    return a[0]*b[1]-a[1]*b[0]


def top():
    x, y, u, v, a, b, c, d = [vec(t, 2) for t in "xyuvabcd"]
    # Degree 3 and the x-only part in degree 2 of the Pfaffian.
    f2 = 3*bracket(x, y)
    g1 = bracket(x, u) + bracket(y, v)
    M2 = y*y.T
    M1 = x*a.T + b*x.T + y*c.T + d*y.T
    t = sp.Symbol("t")
    pf = sp.expand(t**3*f2*g1 - (t**2*M2+t*M1).det())
    assert sp.expand(pf.coeff(t, 3)-bracket(x, y)*(3*g1+bracket(y, a+b))) == 0
    assert sp.expand(pf.coeff(t, 2).subs(dict.fromkeys(y, 0))
                     - bracket(x, a)*bracket(x, b)) == 0
    # Degree 1 exceptional factorization F(t,w) = w tensor s(t).
    p, q, z = sp.eye(2)[:, 0], sp.eye(2)[:, 1], sp.zeros(2, 1)

    def wedge(i, j, k, l):
        A, B = i.col_join(j), k.col_join(l)
        return A*B.T-B*A.T

    P = (wedge(p, z, x, z) + wedge(z, p, y, z) +
         wedge(q, z, z, x) + wedge(z, q, z, y))
    zero(P*sp.Matrix([1, 0, 0, 1]))
    assert sp.Matrix(list(P)).jacobian(x.col_join(y)).rank() == 3
    print("top: Pfaffian, common linear integral and span verified")


if __name__ == "__main__":
    projection()
    star()
    top()
