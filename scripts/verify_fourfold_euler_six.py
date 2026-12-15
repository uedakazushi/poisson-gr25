#!/usr/bin/env python3
"""Exact support-six recognition. Run from the repository root with SymPy."""
from functools import lru_cache
from itertools import combinations, product
from math import prod

import sympy as S
from verify_fourfold_component_slices import FOUR, linear, multiply, partial, plus, sign, unit

assert __debug__
a, b, c, d = [unit((i,)) for i in FOUR]
H = [{(0, 2): 1, (1, 1): -1}, {(0, 3): 1, (1, 2): -1}, a,
     {(1, 3): 1, (2, 2): -1}, b, {(3,): -1}, c, unit(())]
A, B, C, D = S.eye(4).tolist()
P, Q, R = S.eye(3).tolist()
L = [1, 0, 0, 1]
O = [0]*4
u, v, w, x, y, z = S.symbols('u v w x y z')
k = S.symbols('k:11')


@lru_cache(None)
def determinant(I, J):
    if not I:
        return unit(())
    ans = {}
    for i, h in enumerate(I):
        f = H[h] if J[0] < 0 else partial(H[h], J[0])
        if f:
            plus(ans, multiply(f, determinant(I[:i]+I[i+1:], J[1:])), (-1)**i)
    return ans


def point(t, l, h=(0, 0, 0)):
    return [h[0], h[1], l[0], h[2], l[1], -l[3], l[2], t]


def equations(center):
    # The two pivots are constants and give a frame over the ENTIRE chart.
    order = [7, 5, 6, 4, 2, 3, 1, 0]
    E = S.Matrix(center)[:, order]
    pivots = E.rref()[1]
    assert len(pivots) == 2 and E[:, pivots].det() in (-1, 1)
    X = [{order[j]: t for j, t in enumerate(f) if t} for f in E.nullspace()]
    Y = [linear(H, h) for h in X]
    cols, normal = [], []
    for i in range(6):
        p = {}
        for T in product(*[h.items() for j, h in enumerate(X) if i != j]):
            Z, coeffs = zip(*T)
            if len(set(Z)) == 5:
                plus(p, determinant(tuple(sorted(Z)), (-1, 0, 1, 2, 3)),
                     (-1)**i*sign(Z)*prod(coeffs))
        normal.append(p)
        for g in Y:
            cols.append({(j, m): S.expand(t) for j in FOUR
                         for m, t in plus(multiply(partial(p, j), g),
                                          multiply(p, partial(g, j)), -2).items() if t})
    ids = sorted(set().union(*cols))
    rows = [[int(i % 7 == 0) for i in range(36)]]
    rows.extend([col.get(m, 0) for col in cols] for m in ids)
    return S.Matrix(rows), Y, normal


def solve_linear(mat):
    # Only nonzero rational pivots are allowed.
    matrix = S.polys.matrices.DomainMatrix.from_Matrix(mat, fmt='sparse').to_sparse()
    ring = matrix.domain
    assert ring.is_ZZ or ring.is_PolynomialRing
    rows, pivots, keys = matrix.rep, {}, set(range(36))
    while True:
        opts = [(len(row), j, i) for j, row in rows.items() for i, t in row.items()
                if ring.is_ZZ or t.is_ground]
        if not opts:
            break
        _, j, i = min(opts)
        row = rows.pop(j)
        assert row[i]
        keys.remove(i)
        pivots[i] = row
        for l, r in rows.items():
            if i in r:
                rows[l] = {h: t for h in r.keys() | row.keys()
                           if (t := row[i]*r.get(h, ring.zero)-r[i]*row.get(h, ring.zero))}
    assert len(keys) <= len(k)
    param = dict(zip(sorted(keys), k))
    eq = [sum(ring.to_sympy(t)*param[i] for i, t in r.items()).as_content_primitive()[1]
          for r in rows.values() if r]
    for i, row in reversed(pivots.items()):
        param[i] = S.cancel(-sum(ring.to_sympy(t)*param[j] for j, t in row.items() if j != i)
                            / ring.to_sympy(row[i]))
    return S.Matrix(6, 6, lambda i, j: param[6*i+j]), eq, len(keys)


def strengthen(eq):
    # The replacement by a square-free part preserves the zero SET.
    variables = sorted(set(k).union(*(e.free_symbols for e in eq)), key=str)
    while True:
        G = S.groebner(eq, *variables, order='grevlex', domain=S.QQ)
        def reduce(f):
            return G.reduce(S.expand(f))[1]
        extra = [S.expand(S.sqf_part(p.as_expr(), *variables)) for p in G.polys]
        extra = [p for p in extra if reduce(p)]
        if not extra:
            return reduce
        eq += extra


def reduce_matrix(center):
    mat, Y, normal = equations(center)
    M, eq, number = solve_linear(mat)
    sq = M*M
    reduce = strengthen(eq + list(sq - S.eye(6)*sq[0, 0]))
    assert not reduce(sq[0, 0])
    return M.applyfunc(reduce), number, reduce, mat, Y, normal


def charts():
    for s in (P, Q):
        assert equations([point(1, O), point(0, O, s)])[0].rank() == 36
    for h, j in [(A, C), (B, C), (A, D), (B, D)]:
        assert equations([point(0, h), point(0, j)])[0].rank() == 36
    for h, j in [(C, P), (C, Q), (D, P)]:
        assert equations([point(0, h), point(0, O, j)])[0].rank() == 36
    E = point(1, O, (x, y, z))
    rows = [
        ('distinct', [E, point(0, L, (u, 0, w))], 1, (u, w, x, y, z), 1),
        ('double', [E, point(0, C, (u, v, w))], 1, (), 0),
        ('triple', [E, point(0, D, (u, v, w))], 6, (u, v, w, x), y),
        ('tangent', [point(0, D, (u, 0, 0)), point(0, C, (v, w, 0))],
         3, (u, v, w), 1),
        ('mixed', [point(0, L), point(0, O, (u, v, 1))], 4, (), 0),
        ('mixed-Q', [point(0, D, (u, 0, 0)), point(0, O, Q)], 11, (), 0),
        ('mixed-R', [point(0, D, (u, 0, 0)), point(0, O, R)], 11, (), 1),
        ('pure-Q', [point(0, O, P), point(0, O, R)], 6, (), 0),
        ('double-R', [point(0, C), point(0, O, R)], 2, (), 0)]
    for name, center, num, must_vanish, factor in rows:
        M, n, red, *_ = reduce_matrix(center)
        assert n == num
        indices = list(combinations(range(6), 3))
        minors = {red(M[I, J].det()) for I in indices for J in indices}
        minors.discard(S.Integer(0))
        assert bool(minors) == bool(factor)
        for m in minors:
            assert all(not red(m*h) for h in must_vanish)
            if factor == y:
                assert S.expand(m.subs(y, 0)) == 0
        print(name, n, len(minors), flush=True)



def allowed(name, mat, M, red, indices):
    def e(i, j):
        t = S.zeros(6)
        t[i, j] = 1
        return t
    basis = {'A': [e(0, 5)-e(1, 3)+e(2, 4)], 'B': [e(0, 5)-e(3, 1)+e(4, 2)],
             'C': [e(0, 5), e(3, 2), 2*e(4, 2)-e(3, 1)],
             'D': [-e(3, 0)-e(4, 2)+e(5, 1)],
             'E1': [e(4, 0), 2*e(5, 0)+e(4, 3), 4*e(5, 3)-2*e(1, 0)-e(4, 2)]}
    if name in ('E0', 'F'):
        t, i, j, l, g, f, s = ((3, 0, 2, 5, 1, 4, -1) if name == 'E0'
                                else (0, 2, 3, 4, 5, 1, 1))
        basis[name] = [2*e(i, t)-e(g, l), e(j, t)+s*e(g, j), 2*e(l, t)-e(g, i),
                       e(g, t), e(f, t), e(f, i), e(f, j), e(f, l)]
    span = S.Matrix.hstack(*(b.reshape(36, 1) for b in basis[name]))
    assert mat*span == S.zeros(mat.rows, span.cols)
    # Test every equation cutting out the listed subspace on the rank-three locus.
    for t in span.T.nullspace():
        h = red((t.T*M.reshape(36, 1))[0])
        if h:
            assert all(not red(M[I, J].det()*h) for I in indices for J in indices)



def survivors():
    T = point(1, O)
    L0 = point(0, L)
    D0 = point(0, D)
    Q0, R0 = [point(0, O, h) for h in (Q, R)]
    rows = [
        ('A', [T, L0], 1, [0]),
        ('B', [point(1, O, Q), D0], 1, [0]),
        ('C', [D0, point(0, C)], 3, [0, 2]),
        ('D', [L0, Q0], 1, [0]),
        ('E0', [D0, R0], 11, [1, 5]),
        ('E1', [point(0, D, P), R0], 5, [4]),
        ('F', [Q0, R0], 11, [7, 2])]
    for name, center, num, witness in rows:
        mat, Y, normal = equations(center)
        M, eq, n = solve_linear(mat)
        assert n == num and not eq
        W = M.subs({t: int(i in witness) for i, t in enumerate(k)})
        assert W.rank() == 3 and W*W == S.zeros(6) and mat*W.reshape(36, 1) == S.zeros(mat.rows, 1)
        h = {}
        for i, j in product(range(6), repeat=2):
            plus(h, multiply(normal[i], Y[j]), -M[i, j])
        sq = M*M
        red = strengthen(list(sq - S.eye(6)*sq[0, 0]))
        assert not red(sq[0, 0])
        redzero = strengthen(list(sq) + list(h.values()))
        indices = list(combinations(range(6), 3))
        allowed(name, mat, M, red, indices)
        assert all(not redzero(M[I, J].det()) for I in indices for J in indices)
        print(name, n, 'rank three exists and implies generic Poisson rank four')


if __name__ == '__main__':
    charts()
    survivors()
