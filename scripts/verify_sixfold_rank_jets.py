#!/usr/bin/env python3
"""Gr(2,5): ranks at constant Poisson tensors, in graph coordinates X in Mat(3,2).

Run with Python 3 and sympy (tested with 1.14.0).
All matrices have exact integral entries; no sample is used as an upper
bound for a rank at a general point. The optional extra rows in each
degree are differentials of necessary pointwise rank constraints, not
the assertion that all solutions of the linearized system integrate.
"""
from collections import Counter
from itertools import combinations

from sympy import Matrix, ZZ, ilcm
from sympy.polys.matrices import DomainMatrix


def rank(columns):
    """Rank over Q of a sparse matrix given by integer columns."""
    rows, data = {}, {}
    for j, col in enumerate(columns):
        for key, val in col.items():
            if val:
                i = rows.setdefault(key, len(rows))
                data.setdefault(i, {})[j] = ZZ(val)
    matrix = DomainMatrix(data, (len(rows), len(columns)), ZZ)
    return len(matrix.rref_den(method='FF')[-1])


def bivectors():
    """X[i,a] has index 2*i+a. A monomial is a tuple of indices."""
    translations = [[(i, ())] for i in range(6)]
    # AX and XD, omitting the repeated scalar direction.
    linear = [[(2*i+a, (2*j+a,)) for a in range(2)]
              for i in range(3) for j in range(3)]
    linear += [[(2*i+a, (2*i+b,)) for i in range(3)]
               for a in range(2) for b in range(2) if (a,b) != (1,1)]
    # X C X for C a 2-by-3 elementary matrix.
    quadratic = [[(2*i+a, (2*i+b, 2*j+a)) for i in range(3) for a in range(2)]
                 for j in range(3) for b in range(2)]
    fields = [(degree, field)
              for degree, block in enumerate([translations, linear, quadratic])
              for field in block]
    spaces = [[] for _ in range(5)]
    for (d, u), (e, v) in combinations(fields, 2):
        col = Counter()
        for i, m in u:
            for j, n in v:
                if i != j:
                    key = (min(i,j), max(i,j), tuple(sorted(m+n)))
                    col[key] += 1 if i < j else -1
        spaces[d+e].append({k: w for k, w in col.items() if w})
    return spaces, linear, quadratic


def differential(q, p):
    """[q,p] up to a common sign; p may be a vector or a bivector."""
    result = Counter()
    for key, val in p.items():
        *indices, monomial = key
        for (a,b), u in q.items():
            for k, l, c in ((a,b,u), (b,a,-u)):
                mult = monomial.count(l)
                if mult and k not in indices:
                    rest = list(monomial)
                    rest.remove(l)
                    sign = (-1)**sum(i < k for i in indices)
                    out = (tuple(sorted([k] + indices)), tuple(sorted(rest)))
                    result[out] += val * c * mult * sign
    return result


def orbit_bivector(q, vector):
    return {(i, j, m): v for ((i, j), m), v in differential(q, vector).items() if v}


def constant(A, B):
    """A columns in the row-pair order 12,20,01 are [a,b,c] for
    symmetric blocks [[a,b],[b,c]]. B multiplies [[0,1],[-1,0]].
    """
    assert Matrix(B).is_symmetric()
    q = Counter()
    for (i,j), (a,b,c) in zip([(1,2),(2,0),(0,1)], Matrix(A).T.tolist()):
        for k, l, v in ((0,0,a), (0,1,b), (1,0,b), (1,1,c)):
            q[tuple(sorted([2*i+k,2*j+l]))] += v*(1 if i < j else -1)
    for i in range(3):
        for j in range(3):
            q[tuple(sorted([2*i,2*j+1]))] += B[i][j]*(1 if i <= j else -1)
    return {k: v for k, v in q.items() if v}


def tensors(q):
    """Recover the 6-by-6 skew matrix and the two doubled Cauchy matrices."""
    p = Matrix(6, 6, lambda a,b: q.get((a,b),0)-q.get((b,a),0))
    a2 = Matrix([[2*p[2*i,2*j], p[2*i,2*j+1]+p[2*i+1,2*j], 2*p[2*i+1,2*j+1]]
                 for i,j in [(1,2),(2,0),(0,1)]]).T
    b2 = Matrix(3, 3, lambda i,j: p[2*i,2*j+1]-p[2*i+1,2*j])
    return p, a2, b2


def rank_constraints(q):
    """dM(ker M) subset im M for the three matrices at q."""
    pairs = [(j, u.T, v) for j, m in enumerate(tensors(q))
             for u in m.T.nullspace() for v in m.nullspace()]
    columns = {}
    for key in combinations(range(6), 2):
        ms = tensors({key: 1})
        columns[key] = [(u*ms[j]*v)[0] for j, u, v in pairs]
    # Convert every rational linear equation to a row of integers.
    for j in range(len(pairs)):
        factor = ilcm(*(v[j].q for v in columns.values()))
        for col in columns.values():
            col[j] *= factor
    return columns


def combined(q, p, rows):
    col = differential(q, p)
    for (a,b,m), val in p.items():
        for j, u in enumerate(rows[a,b]):
            if u:
                col['rank', j, m] += val*u
    return col


SPACES, LINEAR, QUADRATIC = bivectors()
DIMS = [rank(w) for w in SPACES]


def report(A, B):
    q = constant(A, B)
    p, a2, b2 = tensors(q)
    assert a2 == 2*Matrix(A) and b2 == 2*Matrix(B)
    return report_q(q)


def report_q(q):
    """Report exact ranks for any constant tensor indexed by pairs i < j."""
    p, a2, b2 = tensors(q)
    raw = [rank([differential(q, col) for col in w]) for w in SPACES]
    rows = rank_constraints(q)
    extra = [rank([combined(q, col, rows) for col in w]) for w in SPACES]
    kernels = [d-r for d, r in zip(DIMS, raw)]
    refined = [d-r for d, r in zip(DIMS, extra)]
    orbit = [rank([differential(q, Counter(f)) for f in family])
             for family in [LINEAR, QUADRATIC]]
    quad = [orbit_bivector(q, Counter(f)) for f in QUADRATIC]
    assert rank(SPACES[1]+quad) == DIMS[1]
    assert all(not any(combined(q, w, rows).values()) for w in quad)
    return dict(ranks=(p.rank(), a2.rank(), b2.rank()),
                det=(p.det(), a2.det()/8, b2.det()/8),
                schouten=raw, kernel=kernels, refined=refined, orbit=orbit,
                positive=sum(refined[1:])-orbit[1])


if __name__ == '__main__':
    print('dim W', DIMS)
    assert DIMS == [15,66,90,66,15]
    I = [[1,0,0],[0,1,0],[0,0,1]]
    R = [[1,0,0],[0,1,0],[0,0,0]]
    S = [[1,0,0],[0,0,0],[0,0,0]]
    Z = [[0,0,0]]*3
    G = [[1,2,3],[2,4,7],[3,7,19]]
    H = [[2,1,2],[1,1,4],[2,4,20]]
    K = [[1,2,3],[2,5,7],[3,7,20]]
    for name, A, B in [('IG',I,G), ('II',I,I), ('IH',I,H), ('IS',I,S),
                       ('IZ',I,Z), ('RG',R,G), ('RK',R,K), ('SG',S,G),
                       ('SS',S,S), ('SZ',S,Z), ('ZI',Z,I), ('ZS',Z,S)]:
        outcome = report(A,B)
        print(name, outcome)
        if name == 'IG':
            assert outcome['det'][0:2] == (1,1)
            assert outcome['schouten'] == [0,20,90,66,15]
            assert outcome['orbit'] == [12,6]

        if name in ('RG', 'RK'):
            assert outcome['ranks'] == (6,2,3)
            assert (outcome['kernel'][2], outcome['refined'][2]) == (
                (3,1) if name == 'RG' else (2,0))

    # Four mixed orbits of rank-two tensors q = x wedge y.
    for name, x, y, expected in [
        ('two roots', [1,0,0,0,0,0], [0,0,0,1,0,0], (7,20,2)),
        ('double root', [1,0,0,1,0,0], [0,1,0,0,0,0], (6,18,2)),
        ('hyperplane 1', [1,0,0,1,0,0], [0,0,0,0,1,0], (8,23,5)),
        ('hyperplane 2', [1,0,0,1,0,0], [0,0,1,0,0,1], (9,26,3))
    ]:
        q = {(i,j): x[i]*y[j]-x[j]*y[i] for i,j in combinations(range(6),2)}
        outcome = report_q({k:v for k,v in q.items() if v})
        print(name, outcome)
        assert outcome['ranks'][0] == 2
        assert outcome['refined'] == [*expected, 0, 0]
        assert outcome['orbit'] == [expected[0], 6]
