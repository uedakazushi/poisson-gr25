#!/usr/bin/env python3
"""Closed-orbit reduction and components of the (3,1,1) fixed scheme.

The two singleton labels are 3,4, occupying the first two rows of the chart.
All ranks are over Q. The only ideal tests use Singular over Q in order dp.
"""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, combinations_with_replacement as cw, permutations, product
from pathlib import Path
import json

import sympy as s

import polyvectors as P
from verify_sixfold_torus_multiroot import div
from verify_sixfold_torus_nonroot import br, matrix
from verify_sixfold_311_positive import ground, combo, fmt, sing
from verify_sixfold_cyclic_all import resonances, compatible


DEST = Path(__file__).resolve().parents[1] / 'certificates' / 'sixfold_311_closed.json'
W = ground()
V = {(i, j): P.vf(i+2, j+2) for i, j in product(range(3), repeat=2)}
ST = [V[i, j] for i, j in permutations(range(3), 2)]
ST += [[P.add(a, b, -1) for a, b in zip(V[i, i], V[2, 2])] for i in (0, 1)]
I = [P.add({}, P.add(a, b), -1) for a, b in zip(P.vf(0, 0), P.vf(1, 1))]
K = [P.add(a, b, -1) for a, b in zip(P.vf(1, 1), P.vf(0, 0))]
T = P.wedge(P.vf(0, 1), P.vf(1, 0))
TAU = P.wedge(P.vf(0, 0), P.vf(1, 1))
MON = [tuple(int(j == i) for i in range(6)) for j in range(6)]
ABC = list(cw(range(3), 3))


def act(A, B):
    """Vector field (Ax, By) on triples x and y."""
    return [{MON[2*j+d]: U[i, j] for j in range(3) if U[i, j]}
            for i in range(3) for d, U in enumerate([A, B])]


def mat(vs):
    return matrix([P.sparse_column(q) for q in vs])


def rank(A):
    return A.to_DM().rank()


def divergence_blocks(q):
    r = div(q)
    return [s.Matrix(3, 3, lambda i, j: r[2*i+d].get(MON[2*j+d], 0)) for d in (0, 1)]


def M(q):
    A, B = divergence_blocks(q)
    return A-B-s.trace(A-B)*s.eye(3)/3


def rows_of_M(vs):
    return s.Matrix.hstack(*[M(b).reshape(9, 1) for b in vs])


def mod_space(basis, operator):
    """Rows of the operator followed by projection modulo the basis."""
    n = len(basis)
    C = mat(basis + [P.lie_derivative(operator, q) for q in basis])
    R, piv = C.to_DM().to_field().rref()
    assert tuple(piv[:n]) == tuple(range(n))
    return R.to_Matrix()[n:len(piv), n:]


def forms():
    yield 'two_equal', s.diag(1, 1, -2), [-1, -1, 2]
    yield 'jordan', s.Matrix([[1, 1, 0], [0, 1, 0], [0, 0, -2]]), [-1, -1, 2]
    yield 'short', s.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]]), [2, -1, -1]
    yield 'long', s.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]]), [1, 0, -1]


def regular_M():
    """Regular diagonal M, using only the zero-weight part of the equations."""
    a, b = s.symbols('a b')
    A = s.diag(a, b, -a-b)
    q = W[:12]
    Y = s.symbols('y0:12')
    y, = s.linsolve((rows_of_M(q), A.reshape(9, 1)), Y)
    assert y[8]-y[11] == (-2*a-b)/5
    assert y[10]-y[11] == (-a-2*b)/5
    # Row reduction on the constant columns only, so there is no localization.
    R = mat(q + [P.lie_derivative(act(A, -A), z) for z in q])
    J = s.Matrix.hstack(*R[:, :12].T.nullspace()).T * R[:, 12:] * s.Matrix(y)
    f = (a-b)*(3*a+3*b-10*Y[11])
    polys = [s.Poly(p, *Y, a, b).as_dict() for p in J]
    mat0 = matrix(polys)
    assert rank(mat0) == rank(matrix(polys + [s.Poly(f, *Y, a, b).as_dict()]))
    return str(f)


def nonzero_M():
    R = rows_of_M(W)
    assert rank(R) == 8
    cert = {}
    for name, A, weights in forms():
        L = mod_space(W, act(A, -A))
        equations = L.col_join(R)
        rhs = s.zeros(L.rows, 1).col_join(A.reshape(9, 1))
        variables = s.symbols('z0:54')
        sol, = s.linsolve((equations, rhs), variables)
        kept = [i for i, p in enumerate(sol) if p]
        # Lie derivative has the opposite sign to the pushforward weight.
        H = s.diag(*weights)
        for i in kept:
            D = P.sparse_column(P.lie_derivative(act(H, H), W[i]))
            C = P.sparse_column(W[i])
            assert any(D == {k: -m*v for k, v in C.items() if m} for m in range(10))
        cert[name] = dict(quotient_rank=L.rows, affine_dimension=54-rank(equations),
                          weights=weights, allowed=kept)
    assert [(d['quotient_rank'], d['affine_dimension']) for d in cert.values()] == [
        (33, 18), (47, 6), (32, 19), (45, 8)]
    return cert


def cubic(index, transposed=False):
    terms = []
    for i, j, k in sorted(set(permutations(index))):
        l, m = (k+1) % 3, (k+2) % 3
        terms.append(P.wedge(V[i, l], V[j, m]) if transposed
                     else P.wedge(V[l, i], V[m, j]))
    return combo([1]*len(terms), terms)


F = [cubic(index) for index in ABC]
G = [cubic(index, True) for index in ABC]


def diagonal_term(i, j):
    d = combo([1]*3, [P.wedge(V[i, k], V[k, j]) for k in range(3)])
    return combo([6, 1], [d, P.wedge(I, div(d))])


D = [diagonal_term(i, j) for i, j in product(range(3), repeat=2)]


def triple(u, v, w):
    b = P.wedge(u, v)
    return [P.add(P.add(P.mul(P.entry(b, i, j), w[k]),
                        P.mul(P.entry(b, j, k), w[i])),
                  P.mul(P.entry(b, k, i), w[j])) for i, j, k in P.triples]


def models():
    R = [P.wedge(v, w) for v, w in combinations(ST+[I], 2)]
    model = R + [P.wedge(K, v) for v in ST] + [T, TAU]
    assert len(model) == rank(mat(model)) == 46
    assert rank(mat(W+model)) == rank(mat(W)) == 54
    assert not any(rows_of_M(model))
    assert rank(mat(R+F+G+D)) == 36
    assert rank(mat([P.wedge(v, w) for v, w in combinations(ST, 2)]+F+G)) == 28
    assert rank(mat(F+G+D)) == 28
    assert not any(any(div(q)) for q in F+G+D)
    assert rank(s.Matrix.hstack(*[divergence_blocks(q)[0].reshape(9, 1) for q in R])) == 8
    # The x-column is a Poisson subalgebra. Its own divergence isolates L.
    xx = [(i % 2 == j % 2 == 0) for i, j in P.pairs]

    def first(q):
        return [r if k else {} for k, r in zip(xx, q)]

    assert rank(mat([first(q) for q in F])) == 10
    assert not any(any(first(q)) for q in G)
    assert not any(any(div(first(q))) for q in F)
    for j, p in enumerate(D):
        a = s.zeros(3)
        a[j] = 1
        L = a - s.trace(a)*s.eye(3)/3
        assert divergence_blocks(first(p))[0] == 9*L
        # On the first column D_L is -3 x wedge Lx.
        assert first(p) == first(combo([-3], [P.wedge(I, act(L, L))]))
    # L=0. [T,T] is independent of the span of brackets of F,G.
    jac = [br(q, r) for q, r in cw(F+G, 2)]
    rank0 = rank(matrix(jac))
    rank1 = rank(matrix(jac+[br(T, T)]))
    triples = rank(mat([triple(*t) for t in combinations(ST, 3)]))
    assert (rank0, rank1, triples) == (35, 36, 56)
    return dict(kernel_M=46, divergence_kernel=28, jacobi_ranks=[rank0, rank1],
                sl3_triples=triples)



def restrictions(name):
    # Coefficients in the kernel bases appearing in the text.
    u, v = s.symbols('u0:4'), s.symbols('v0:10')
    a, b = s.symbols('a b')
    if name == 'regular':
        return [b*(v[4]-u[0]-6*a-3*b), a*(v[4]-u[0]+3*a+6*b)]
    if name in ('two_equal', 'jordan'):
        return [1]
    if name == 'resonant':
        return [v[i] for i in (1, 2, 3, 5, 7, 8)] + [
            v[6]*v[0], v[6]*v[9], v[6]*u[1]]
    if name == 'short':
        return [v[i] for i in (3, 4, 6, 7, 8)] + [
            v[j]*u[i] for j in (5, 9) for i in (2, 3)]
    assert name == 'long'
    return list(v[4:])


def jacobi_equations(basis, coeff):
    pairs = list(cw(range(len(basis)), 2))
    J = matrix([br(basis[i], basis[j]) for i, j in pairs])
    R, pivots = J.to_DM().to_field().rref()
    x = s.Matrix([(1 if i == j else 2)*coeff[i]*coeff[j] for i, j in pairs])
    equations = R.to_Matrix()[:len(pivots), :] * x
    return [s.expand(s.together(h).as_numer_denom()[0]) for h in equations if s.expand(h)]


def cubic_cases():
    c, a, b = s.symbols('c a b')
    examples = [('regular', s.diag(1, 3, -4)), ('resonant', s.diag(1, 0, -1))]
    examples.extend((key, L) for key, L, _ in forms())
    out = {}
    for key, L in examples:
        ker = mat([P.lie_derivative(act(L, L), q) for q in F]).nullspace()
        if key == 'regular':
            # For arbitrary diag(a,b,-a-b), pairwise distinct and nonzero,
            # only F_012 has weight zero. The chosen sample realizes that case.
            assert len(ker) == 1 and ker[0][4] == 1
            L = s.diag(a, b, -a-b)
        ind = [i for i, r in enumerate(L) if r]
        Q = G + [combo(z, F) for z in ker] + [D[i] for i in ind] + [T]
        us = list(s.symbols('u0:'+str(len(ker))))
        vs = list(s.symbols('v0:10'))
        coeff = vs + us + [L[i] for i in ind] + [c]
        var = vs + us + [c] + ([a, b] if key == 'regular' else [])
        eq = jacobi_equations(Q, coeff)
        tests = restrictions(key)
        code = f"""ring r=0,({fmt(var)}),dp;
option(redSB);
ideal K=std(ideal({fmt(eq)}));
ideal R=reduce(ideal({fmt(tests)}),K);
size(R);dim(K);size(K);"""
        rem, dim, size = map(int, sing(code))
        assert rem == 0
        out[key] = dict(invariant_F=[[str(t) for t in z] for z in ker],
                        equations=len(eq), ideal_dimension=dim, basis_size=size,
                        zero_remainder=list(map(str, tests)))
    return out


def labeled_supports():
    rays = resonances()
    selected = [i for i, (_, w, _, _) in enumerate(rays) if sum(map(bool, w)) == 3]
    pairs = [[i, j] for i, j in combinations(selected, 2)
             if compatible(rays[i], rays[j])
             and all(bool(a) == bool(b) for a, b in zip(rays[i][1], rays[j][1]))]
    counts = dict(sorted(Counter(rays[i][0] for i in selected).items()))
    assert counts == {'A0': 10, 'A1': 5, 'A2': 5, 'B0': 5}
    assert len(pairs) == 5 and all(rays[i][0] == 'A0' for pair in pairs for i in pair)
    return dict(singles=counts, pairs=pairs, labeled_counts=[20, 2*len(selected), 2*len(pairs)])


def run():
    return dict(regular_M=regular_M(), nonzero_M=nonzero_M(),
                zero_M=models(), cubic_cases=cubic_cases(), supports=labeled_supports())


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--certificate', type=Path, default=DEST)
    args = parser.parse_args()
    assert __debug__
    data = json.dumps(run(), indent=2) + '\n'
    if args.write:
        args.certificate.write_text(data)
    assert data == args.certificate.read_text()
    print('PASS', args.certificate)
