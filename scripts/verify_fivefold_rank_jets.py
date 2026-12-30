#!/usr/bin/env python3
"""Evaluation charts for rank two on an odd symplectic Grassmannian."""
from itertools import combinations
from collections import Counter
from sympy import Matrix, Poly, symbols, ilcm
from verify_sixfold_rank_jets import rank, differential, orbit_bivector


x = symbols('a b c d e')
a,b,c,d,e = x
pairs = list(combinations(range(5), 2))


def terms(expr):
    for m, coeff in Poly(expr, *x).terms():
        if coeff:
            yield tuple(i for i, k in enumerate(m) for _ in range(k)), coeff


def basis():
    pluecker = Matrix([1, a, b, c, d, e, a*c-b*b, a*e-b*d, b*e-c*d])
    jet = pluecker.row_join(pluecker.jacobian(x))
    spaces = [[] for _ in range(5)]
    for rows in combinations(range(9), 4):
        col = {}
        for i,j in pairs:
            cols = [0] + [t+1 for t in range(5) if t not in (i,j)]
            val = (-1)**(i+j+1)*jet.extract(rows,cols).det(method='domain-ge')
            for m, coeff in terms(val):
                col[i,j,m] = coeff
        degrees = {len(m) for i,j,m in col}
        assert len(degrees) == 1
        spaces[degrees.pop()].append(col)
    return spaces


def fields():
    S = Matrix([[a,b],[b,c]])
    r = Matrix([[d,e]])
    def field(M, v):
        result = {}
        for index, expr in enumerate((M[0,0], M[0,1], M[1,1], v[0], v[1])):
            for m,w in terms(expr):
                result[index,m] = w
        return result
    units = [Matrix(2,2,lambda i,j: int(i == k and j == l))
             for k in range(2) for l in range(2)]
    linear = [field(E*S+S*E.T,r*E.T) for E in units]
    linear += [field(S.zeros(2),v*S) for v in [Matrix([[1,0]]),Matrix([[0,1]])]]
    linear += [field(S.zeros(2),r)]
    quadratic = [field(S*C*S,r*C*S) for C in [units[0],units[1]+units[2],units[3]]]
    return linear, quadratic


SPACES = basis()
DIMS = [rank(w) for w in SPACES]
LINEAR, QUADRATIC = fields()


def report(q):
    p = Matrix(5,5,lambda i,j:q.get((i,j),0)-q.get((j,i),0))
    lin, quad = [[differential(q, field) for field in f] for f in [LINEAR,QUADRATIC]]
    o = Matrix([[col[key,()] for key in pairs] for col in lin])
    constraints = []
    for row in o.nullspace():
        factor = ilcm(*(v.q for v in row))
        constraints.append(dict(zip(pairs, list(factor*row))))
    def combined(col):
        out = differential(q,col)
        for (i,j,m),w in col.items():
            for t, h in enumerate(constraints):
                out['rank',t,m] += w*h[i,j]
        return out
    directions = [orbit_bivector(q, f) for f in QUADRATIC]
    assert rank(SPACES[1]+directions) == DIMS[1]
    assert all(not any(combined(w).values()) for w in directions)
    raw = [n-rank([differential(q,col) for col in w]) for n,w in zip(DIMS, SPACES)]
    refined = [n-rank([combined(col) for col in w]) for n,w in zip(DIMS,SPACES)]
    return dict(rank=p.rank(), raw=raw, orbit=(rank(lin), rank(quad)), refined=refined,
                positive=sum(refined[1:])-rank(quad))


if __name__ == '__main__':
    print('dim W', DIMS)
    assert DIMS == [10,35,45,31,5]
    orbits = {
        'semisimple nonzero': {(0,2):1,(0,3):1,(2,4):1,(3,4):1},
        'semisimple one': {(0,2):1,(0,3):1},
        'semisimple zero': {(0,2):1},
        'nilpotent z': {(0,1):1,(1,4):1},
        'nilpotent y': {(0,1):1,(1,3):1},
        'nilpotent zero': {(0,1):1},
        'rank two nonroot': {(1,3):1,(1,4):1},
        'rank two root': {(1,3):1},
        'rank one nonroot': {(0,4):1},
        'rank one root plus': {(0,3):1,(3,4):1},
        'rank one root': {(0,3):1},
        'vertical': {(3,4):1},
    }
    # dim orbit, dim kernels in degrees one and two, quadratic orbit rank
    expected = [(7,17,6,3), (6,13,4,3), (5,9,0,3),
                (6,14,2,3), (5,12,1,3), (4,8,0,3),
                (5,11,4,3), (4,9,1,3), (4,9,1,3),
                (3,7,1,3), (2,3,0,2), (1,5,3,3)]
    assert len(expected) == len(orbits) == 12
    for (name, q), (d, k1, k2, r) in zip(orbits.items(), expected):
        data = report(q)
        print(name, data)
        assert data["rank"] == 2
        assert data["refined"] == [d, k1, k2, 0, 0]
        assert data["orbit"] == (d, r)
