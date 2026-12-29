#!/usr/bin/env python3
"""The two rank-six-support ninefolds: exact equations and rational charts.

Modular interpolation only proposes three short equations. Each equation is
verified by an independent polynomial identity over ZZ.  No modular rank,
sample vanishing or interpolation bound is used in the proof.
"""
from itertools import combinations
from math import prod, isqrt, lcm
from random import Random

from flint import fmpz_mpoly_ctx, nmod_mat
import sympy as s

if not __debug__:
    raise RuntimeError("Run this verifier without -O")
TRIPLES = list(combinations(range(8), 3))
PRIME = 2**61-1


def matmul(U, V):
    return [[sum(a*b for a, b in zip(row, col) if a and b) for col in zip(*V)]
            for row in U]


def minor(U, V, W, i, j, k):
    return (U[i]*(V[j]*W[k]-V[k]*W[j]) + U[j]*(V[k]*W[i]-V[i]*W[k])
            + U[k]*(V[i]*W[j]-V[j]*W[i]))


# The ordered Euler basis is (p,q,a,r,b,-d,c,1).
def shear(v):
    return [[1, 0, 0, 0, 0, 0, 0, 0],
            [2*v, 1, 0, 0, 0, 0, 0, 0],
            [0, 0, 1, 0, 0, 0, 0, 0],
            [v*v, v, 0, 1, 0, 0, 0, 0],
            [0, 0, v, 0, 1, 0, 0, 0],
            [0, 0, -v**3, 0, -3*v**2, 1, -3*v, 0],
            [0, 0, v**2, 0, 2*v, 0, 1, 0],
            [0, 0, 0, 0, 0, 0, 0, 1]]


def reverse(X):
    return [X[3], X[1], [-x for x in X[5]], X[0], X[6], [-x for x in X[2]], X[4], X[7]]


def translate(A=0, B=0, C=0, D=0):
    return [[1, 0, C, 0, -2*B, 0, A, A*C-B*B],
            [0, 1, D, 0, -C, -A, -B, A*D-B*C],
            [0, 0, 1, 0, 0, 0, 0, A],
            [0, 0, 0, 1, D, -B, -2*C, B*D-C*C],
            [0, 0, 0, 0, 1, 0, 0, B],
            [0, 0, 0, 0, 0, 1, 0, -D],
            [0, 0, 0, 0, 0, 0, 1, C],
            [0, 0, 0, 0, 0, 0, 0, 1]]


def orbit(A, B, C, D, x, y, m, l):
    P = matmul(shear(x), reverse(matmul(shear(y), reverse(translate(A, B, C, D)))))
    p, q, a, r, b, neg_d, c, _ = P
    return [l*minor(p, q, r, *I) + minor(p, q, b, *I) - minor(p, a, r, *I)
            + m*(minor(p, r, neg_d, *I) - minor(q, r, c, *I)) for I in TRIPLES]


def weight(I):
    wt = [(2, 2), (2, 0), (1, 3), (2, -2), (1, 1), (1, -3), (1, -1), (0, 0)]
    return sum(wt[i][0] for i in I)-4, sum(wt[i][1] for i in I)


WEIGHTS = list(map(weight, TRIPLES))


def monomials(n, d, m, start=0):
    if n == 0:
        if d == m == 0:
            yield ()
        return
    if abs(d) <= 2*n and abs(m) <= 6*n:
        for j in range(start, 56):
            a, b = WEIGHTS[j]
            for I in monomials(n-1, d-a, m-b, j):
                yield (j,)+I


def reconstruct(x):
    a, b, c, d = PRIME, 0, x, 1
    while c > isqrt(PRIME//2):
        q = a//c
        a, b, c, d = c, d, a-q*c, b-q*d
    assert 0 < abs(d) <= isqrt(PRIME//2)
    return c, d


def evaluate(form, V):
    return sum(c*prod(V[i] for i in I) for I, c in form.items())


def equation(degree, wt, index, universal):
    cols = sorted(monomials(degree, -degree, wt), key=lambda I: set(I) <= {17, 25, 41})
    size = len(cols)
    rng = Random(21)
    samples = []
    for _ in range(size+10):
        values = [x % PRIME for x in orbit(*(rng.randrange(11) for _ in range(8)))]
        samples.extend(prod(values[i] for i in I) % PRIME for I in cols)
    matrix = nmod_mat(size+10, size, samples, PRIME)
    reduction, rank = matrix.rref()
    pivots = [next(i for i in range(size) if reduction[l, i]) for l in range(rank)]
    # Canonical kernel vector, with exactly one free coefficient set to one.
    index_col = cols.index((index,)*degree)
    for free in sorted(set(range(size))-set(pivots)):
        vector = {free: 1}
        vector.update({p: int(-reduction[l, free]) for l, p in enumerate(pivots)})
        if vector.get(index_col):
            break
    else:
        raise ValueError("no candidate")
    out = {cols[i]: reconstruct(coef) for i, coef in vector.items() if coef}
    den = lcm(*(b for a, b in out.values()))
    form = {I: a*(den//b) for I, (a, b) in out.items()}
    assert form[(index,)*degree] != 0
    # Exact verification on the entire dense parameterization, in eight indeterminates.
    assert not evaluate(form, universal)
    print("degree", degree, "columns", size, "terms", len(form), "integer identity verified")
    return form


def transform(P, T):
    return [s.factor(sum(v*minor(*(T[i] for i in TRIPLES[h]), *I) for h, v in P.items()))
            for I in TRIPLES]


def coordinates(P):
    return [P.get(i, 0) for i in range(56)]


def same(actual, expected):
    assert s.cancel(actual-expected) == 0, s.factor(actual-expected)


def match(actual, expected):
    for a, b in zip(actual, coordinates(expected)):
        same(a, b)


def charts(Q2, Q3, Q4):
    x, k, b, u, w, y, d, M, z, L = s.symbols("x k b u w y d M z L")
    t, al, be, ga, m, n, j, p, ell = s.symbols("t al be ga m n j p ell")
    E = {0: x, 7: k, 9: b, 10: u, 17: w, 22: y, 25: d, 41: M, 42: z, 45: L}
    H = E | {25: -y*y/(4*x), 41: 2*w-b*y/x, 45: y*(w-b*y/(4*x))/x}
    psi_s, psi_w = (y+2*b)/x, 2*w/x
    psi = {0: x, 10: u-b*k/x, 17: x*psi_w/2, 22: x*psi_s, 25: -x*psi_s**2/4,
           41: x*psi_w, 42: z, 45: x*psi_w*psi_s/2}
    image = transform(psi, translate(0, b/x, k/x))
    same(image[42].diff(z), 1)
    match(image, H | {42: image[42]})
    D = E | {0: -y*y/(4*d), 9: -y*(4*w+y*L/d)/(4*d), 41: -2*w-y*L/d}
    same(D[41], 2*w-D[9]*y/D[0])
    same(L, y*(w-D[9]*y/(4*D[0]))/D[0])
    same(evaluate(Q2, transform(H, translate(1))), -(4*x*w+(y+2*b)**2)/4)
    G = d/w
    S = y*L/(2*d*w)
    same(2*D[0]*w/(y+2*D[9])**2, -G/(2*(G-2-S)**2))
    same(evaluate(Q3, coordinates(D)), 24*d*w**2*((G-2-S)**2-G))
    same(evaluate(Q4, coordinates({17: 2, 41: -1, 44: -1})), 90*73920)
    print("E0 charts and restrictions of three forms verified")

    W = m-t*n
    P = {0: al*t**3, 5: al*t**2, 7: t*(W-j), 8: al*t**2, 9: -p*t, 10: u, 17: j,
         19: -al*t, 20: p, 22: -be*t**2, 24: al*t**2, 25: ga*t, 32: be*t, 35: -al*t,
         40: be*t, 41: m, 42: z, 43: al*t, 44: ga, 45: ell, 53: be, 54: n, 55: al}
    E1 = {0: P[0], 7: P[7], 9: P[9], 10: u, 17: W, 22: P[22], 25: P[25],
          41: j+t*n, 42: z, 45: ell+u/t}
    match(transform(E1, translate(1/t)), P)

    def substitute(obj, data):
        return {i: s.sympify(v).subs(data, simultaneous=True) for i, v in obj.items()}

    J = 2*m-3*t*n-be*p/al
    first = {ga: -be**2/(4*al), j: J, u: -t*ell-be*(2*W+J+t*n)/(4*al)}
    E2 = substitute(E1, first)
    match(coordinates(E2), substitute(H, {E[i]: v for i, v in E2.items()}))
    same(evaluate(Q2, coordinates(substitute(P, first))),
         -(4*al*W*t+(be*t+2*p)**2)/4)
    M1 = -2*W+be*(u+t*ell)/ga
    second = {al: -be**2/(4*ga), j: M1-t*n, p: -be*(2*W-M1)/(4*ga)}
    E3 = substitute(E1, second)
    match(coordinates(E3), substitute(D, {E[i]: v for i, v in E3.items()}))
    same(2*E3[0]*W/(E3[22]+2*E3[9])**2,
         -W*ga*t/(2*(ga*t-2*W+be*(u+t*ell)/(2*ga))**2))
    print("F charts, rational map and restriction of the quadratic verified")


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--show-equations", action="store_true",
                        help="also print each nonzero coefficient after its sorted indices")
    opts = parser.parse_args()
    images = orbit(*fmpz_mpoly_ctx.get(tuple("ABCDxyml")).gens())
    forms = [equation(n, w, i, images) for n, w, i in ((2, 2, 20), (3, 9, 25), (4, 12, 41))]
    charts(*forms)
    if opts.show_equations:
        for form in forms:
            for indices, coefficient in sorted(form.items()):
                print(*indices, coefficient)
