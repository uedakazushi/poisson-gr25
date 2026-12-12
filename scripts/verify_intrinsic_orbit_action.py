#!/usr/bin/env python3
"""Exact pullback on every intrinsic Euler coordinate of Y4, Y5 and Y6.

2026-12-12 / v0.63. Import from scripts, with SymPy and exact coefficients:

    from verify_intrinsic_orbit_action import *
    n = 5
    g = S.diag(2, 2, 2, 1, 1)
    row = pullback(n, g, {0: 1, 9: -2})
    v = S.eye(len(euler_indices(n)))[:, 0]
    tangent = [M*v for M in lie_actions(n)]
    assert lie_action(n, lie_basis(n)[0])*v == tangent[0]

All matrices act on coefficient COLUMNS, so P(g @ h) = P(h) @ P(g).
The argument g acts on V, not on V*. The Lie basis consists of trace-free
5 by 5 matrices. A scalar 5 by 5 generator acts as zero. For H add a
separate scaling generator, the identity on the bivectors and zero on the
constant coordinate in (1, pi). No Jacobi test is implicit in this module.
"""
from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

import sympy as S


ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/intrinsic_orbit_action.json'
PAIRS = tuple(combinations(range(5), 2))
EQUATIONS = (((0, 3), (1, 4)), ((1, 3), (2, 4)))
IDENTITY = S.eye(5)


def _codim(n):
    if n not in (4, 5, 6):
        raise ValueError('expected n in {4, 5, 6}')
    return 6 - n


@lru_cache(None)
def section_pairs(n):
    """Lexicographic pairs on V, omitting 03 for Y5, and 03 and 13 for Y4."""
    omit = {first for first, _ in EQUATIONS[:_codim(n)]}
    return tuple(p for p in PAIRS if p not in omit)


@lru_cache(None)
def euler_indices(n):
    """Euler basis, zero-based tuples of section indices in lexicographic order."""
    return tuple(combinations(range(len(section_pairs(n))), n-1))


def _exact_matrix(x):
    x = S.ImmutableMatrix(x)
    if x.shape != (5, 5) or x.has(S.Float):
        raise ValueError('expected an exact 5 by 5 matrix on V')
    return x


@lru_cache(None)
def _splitting(n):
    # Columns: defining linear forms first, then standard quotient lifts.
    basis = S.eye(10)
    col = {p: basis[:, i] for i, p in enumerate(PAIRS)}
    columns = [col[p]+col[q] for p,q in EQUATIONS[:_codim(n)]]
    columns.extend(col[p] for p in section_pairs(n))
    R = S.ImmutableMatrix.hstack(*columns)
    return R, R.inv()


def _plucker(g, infinitesimal):
    # The column indexed by ij contains the expansion of p_ij after pullback.
    out = S.zeros(10)
    for j, (a,b) in enumerate(PAIRS):
        for i, (r,s) in enumerate(PAIRS):
            if infinitesimal:
                out[i,j] = (g[a,r]*int(b == s) + int(a == r)*g[b,s]
                            - g[a,s]*int(b == r) - int(a == s)*g[b,r])
            else:
                out[i,j] = g[a,r]*g[b,s] - g[a,s]*g[b,r]
    return out


def _blocks(n, g, infinitesimal):
    c = _codim(n)
    R, inv = _splitting(n)
    block = inv*_plucker(g, infinitesimal)*R
    if any(S.cancel(f) != 0 for f in block[c:, :c]):
        raise ValueError('matrix does not preserve the equations of Y'+str(n))
    return block[:c, :c], block[c:, c:]


def _insert(indices, j):
    """Sort (indices...,j), with the sign of the sorting permutation."""
    if j in indices:
        return None
    skips = sum(i > j for i in indices)
    return tuple(sorted(indices+(j,))), (-1)**skips


def _columns(matrix):
    cols = [[] for _ in range(matrix.cols)]
    for (i,j), c in matrix.todok().items():
        cols[j].append((i,c))
    return cols


def _wedge_image(source, columns, factor):
    terms = {():factor}
    for j in source:
        after = {}
        for key, value in terms.items():
            for i, c in columns[j]:
                result = _insert(key, i)
                if result is None:
                    continue
                target, sign = result
                after[target] = after.get(target,0) + value*sign*c
        terms = {key:x for key,x in after.items() if x != 0}
    return terms


def _pullback_data(n, g):
    g = _exact_matrix(g)
    det = S.cancel(g.det())
    if det == 0:
        raise ValueError('singular matrix on V')
    eq, quot = _blocks(n, g, False)
    factor = S.cancel(eq.det()/det**2)
    return _columns(quot), factor


def pullback(n, g, row):
    """Pull back sparse Euler coefficients {index: scalar} without building P(g)."""
    columns, factor = _pullback_data(n, g)
    basis = euler_indices(n)
    index = {key:j for j,key in enumerate(basis)}
    out = {}
    for j, value in row.items():
        if not 0 <= j < len(basis):
            raise ValueError('Euler index out of range')
        value = S.sympify(value)
        if value.has(S.Float):
            raise ValueError('expected exact Euler coefficients')
        for key,c in _wedge_image(basis[j],columns,factor*value).items():
            i = index[key]
            out[i] = out.get(i,0)+c
    return {i:c for i,v in sorted(out.items()) if (c:=S.cancel(v)) != 0}


def pullback_matrix(n, g):
    """Return P(g), including det(g*|L) / det(g)^2; column j represents g*E_j."""
    columns, factor = _pullback_data(n, g)
    basis = euler_indices(n)
    index = {key:j for j,key in enumerate(basis)}
    entries = {}
    for j, source in enumerate(basis):
        for key, c in _wedge_image(source,columns,factor).items():
            entries[index[key],j] = S.cancel(c)
    return S.ImmutableSparseMatrix(len(basis),len(basis),entries)


def lie_action(n, X):
    """Derivative of pullback at the identity, for any X preserving L infinitesimally."""
    X = _exact_matrix(X)
    eq, quot = _blocks(n, X, True)
    shift = eq.trace()-2*X.trace()
    basis = euler_indices(n)
    index = {key:j for j,key in enumerate(basis)}
    columns = _columns(quot)
    entries = {}
    for j, source in enumerate(basis):
        row = {j:shift}
        for p, slot in enumerate(source):
            remaining = source[:p]+source[p+1:]
            for i,c in columns[slot]:
                result = _insert(remaining, i)
                if result is None:
                    continue
                key, sign = result
                h = index[key]
                row[h] = row.get(h,0)+sign*(-1)**(len(remaining)-p)*c
        for h, value in row.items():
            if value != 0:
                entries[h,j] = S.cancel(value)
    return S.ImmutableSparseMatrix(len(basis),len(basis),entries)


@lru_cache(None)
def lie_basis(n):
    """Trace-free stabilizer of L; RREF kernel in row-major free-column order."""
    c = _codim(n)
    R, inv = _splitting(n)
    symbols = S.symbols('x0:25')
    X = S.Matrix(5,5,symbols)
    block = inv*_plucker(X,True)*R
    equations = [X.trace(), *block[c:, :c]]
    constraints = S.Matrix(equations).jacobian(symbols)
    return tuple(S.ImmutableMatrix(v.reshape(5,5)) for v in constraints.nullspace())


@lru_cache(None)
def lie_actions(n):
    """Sparse derivative matrices, in lie_basis(n) order, for G only."""
    return tuple(lie_action(n,X) for X in lie_basis(n))


# Verification below uses chart differentiation, not the quotient block matrix.
def _chart(n):
    rows = {4:((0,1),(1,2),(2,3)),
            5:((0,1),(1,2),(3,4)),
            6:((0,1),(2,3),(4,5))}[n]
    return tuple(S.Matrix([[int(j==h) for j in row] for row in rows]+[[0,0],[0,0]])
                 for h in range(n))


def _check_frame(n, frame, tangents):
    assert frame[3:,:] == S.eye(2)
    for first,second in EQUATIONS[:_codim(n)]:
        assert frame.extract(first,(0,1)).det()+frame.extract(second,(0,1)).det() == 0
    # Each free variable occurs with coefficient one at at least one position.
    positions = [next(iter(T.todok())) for T in tangents]
    J = S.Matrix([[D[p] for D in tangents] for p in positions])
    assert J == S.eye(n)


def _chart_euler(n, frame, tangents):
    """All chart values via determinants of [section; partial derivatives]."""
    _check_frame(n,frame,tangents)
    def plucker(i,j):
        u,v = frame[i,0],frame[i,1]
        s,t = frame[j,0],frame[j,1]
        return [u*t-v*s]+[D[i,0]*t+u*D[j,1]-D[i,1]*s-v*D[j,0] for D in tangents]
    values = [plucker(i,j) for i,j in section_pairs(n)]

    @lru_cache(None)
    def minor(rows,cols):
        if len(rows)==1:
            return values[cols[0]][rows[0]]
        return sum((-1)**h*values[j][rows[0]]*minor(rows[1:],cols[:h]+cols[h+1:])
                   for h,j in enumerate(cols) if values[j][rows[0]])

    result = []
    for i,j in combinations(range(n),2):
        rows = (0,)+tuple(h+1 for h in range(n) if h not in (i,j))
        result.append([(-1)**(i+j-1)*minor(rows,key) for key in euler_indices(n)])
    minor.cache_clear()
    return S.Matrix(result)


def _chart_pullback(n, transform, P):
    tangents = _chart(n)
    frame = S.zeros(5,2)
    frame[3:,:] = S.eye(2)
    for h,T in enumerate(tangents):
        frame += (h+1)*T
    raw = transform*frame
    normalizer = raw[3:,:].inv()
    target = raw*normalizer
    positions = [next(iter(D.todok())) for D in tangents]
    J = S.zeros(n)
    for h,T in enumerate(tangents):
        B = transform*T
        moved = (B-target*B[3:,:])*normalizer
        for i,p in enumerate(positions):
            J[i,h] = moved[p]
        assert moved == sum((J[i,h]*D for i,D in enumerate(tangents)),S.zeros(5,2))
    pairs = list(combinations(range(n),2))
    wedge_J = S.Matrix([[J[i,k]*J[j,l]-J[i,l]*J[j,k] for k,l in pairs] for i,j in pairs])
    at_source = _chart_euler(n,frame,tangents)
    at_target = _chart_euler(n,target,tangents)
    assert J.det() != 0
    assert wedge_J*at_source*P == at_target
    return at_source,at_target,J


def _record(matrix):
    return [[int(i),int(j),str(c)] for (i,j),c in sorted(matrix.todok().items())]


def _digest(matrix):
    return sha256(json.dumps(_record(matrix),separators=(',',':')).encode()).hexdigest()


def _verify_lie(n):
    basis, actions = lie_basis(n), lie_actions(n)
    expected = {4:8,5:15,6:24}[n]
    assert len(basis)==expected
    assert S.Matrix.hstack(*(X.reshape(25,1) for X in basis)).rank()==expected
    size = len(euler_indices(n))
    unit = S.ImmutableSparseMatrix.eye(size)
    assert lie_action(n,S.eye(5)).nnz()==0
    assert pullback_matrix(n,3*S.eye(5))==unit
    certificates = []
    for X,D in zip(basis,actions):
        assert X.trace()==0
        if X.is_diagonal():
            denominator = S.ilcm(*(c.q for c in X.diagonal()))
            g = S.diag(*(2**(denominator*c) for c in X.diagonal()))
            assert D.is_diagonal()
            weights = [denominator*D[i,i] for i in range(size)]
            assert all(w.is_integer for w in weights)
            finite = S.ImmutableSparseMatrix.diag(*(2**w for w in weights))
            check = 'diagonal cocharacter at 2'
        else:
            assert X**3 == S.zeros(5)
            g = S.eye(5)+X+X**2/2
            term,finite = D,unit
            order = 1
            while term.nnz():
                assert order < size
                finite += term
                order += 1
                term = (term*D)/order
            check = f'finite exp, D^{order}=0'
        assert finite == pullback_matrix(n,g)
        certificates.append({'X':_record(X),'check':check,'nnz':D.nnz(),'sha256':_digest(D)})
    # Include a non-traceless representative and both noncommuting orders.
    X = sum(((j+1)*M for j,M in enumerate(basis)), S.eye(5))
    D = sum(((j+1)*M for j,M in enumerate(actions)), S.ImmutableSparseMatrix.zeros(size))
    assert lie_action(n,X)==D
    Y = basis[0]
    bracket = X*Y-Y*X
    assert bracket != S.zeros(5)
    assert lie_action(n,bracket)==actions[0]*D-D*actions[0]
    return certificates


def _verify_dimension(n):
    h = S.eye(5)
    if n==4:
        h[0,3] = h[0,4] = h[1,3] = 1
    elif n==5:
        h[4,1] = 1
    else:
        h[3,0] = 1
    g = S.diag(2,2,2,1,1)
    transform = g*h
    P = pullback_matrix(n,transform)
    Pg,Ph = pullback_matrix(n,g),pullback_matrix(n,h)
    assert P == Ph*Pg and P != Pg*Ph
    assert pullback_matrix(n,3*transform)==P
    assert _pullback_data(n,transform)[1]==S.Rational(2**(6-n),8**2)
    source,target,J = _chart_pullback(n,transform,P)
    # A single Euler basis element is a decomposable (Gaussian) Poisson tensor.
    index = next(j for j in range(P.cols) if P[:,j].nnz()>=2
                 and source[:,j].norm(1) and target[:,j].norm(1))
    q = {index:1}
    moved = pullback(n,transform,q)
    assert moved == {i:x for (i,j),x in P[:,index].todok().items()}
    assert pullback(n,transform.inv(),moved)==q
    assert pullback(n,3*S.eye(5),q)==q
    assert pullback(n,transform,{index:3})=={i:3*x for i,x in moved.items()} != moved
    # The unused Pluecker section and determinant factor are both essential.
    if n<6:
        invalid = S.eye(5)
        invalid[0,0] = 2
        for operation in (pullback_matrix,lie_action):
            try:
                operation(n,invalid)
            except ValueError:
                pass
            else:
                raise AssertionError('accepted a matrix not preserving L')
    def encode(row):
        return [[int(i),str(c)] for i,c in sorted(row.items())]
    return {'n':n,'sections':['p'+str(i)+str(j) for i,j in section_pairs(n)],
            'euler_count':len(euler_indices(n)), 'traceless_lie_basis':_verify_lie(n),
            'column_convention':'P(gh)=P(h)P(g) != P(g)P(h)',
            'g':_record(g),'h':_record(h),'gh':_record(transform),
            'determinant_factor':str(_pullback_data(n,transform)[1]),
            'P_gh_sha256':_digest(P),'P_gh_nnz':P.nnz(),
            'p34_free_coordinates':list(range(1,n+1)), 'chart_jacobian':_record(J),
            'all_euler_columns_chart_values_checked':True,
            'gaussian_source':encode(q),'pullback_by_gh':encode(moved),
            'pullback_by_3I5':encode(q),'reverse_map_checked':True,
            'H_scale_3_after_pullback':encode({i:3*x for i,x in moved.items()})}


def compute():
    return {'date':'2026-12-12','version':'v0.63',
            'source_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'coefficient_field':'Q',
            'pullback':'det(g)^(-2) det(g*|L) exterior^(n-1)(g*|B)',
            'checks':[_verify_dimension(n) for n in (4,5,6)]}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: full Y4/Y5/Y6 Euler pullbacks, Lie action, exact chart and composition tests')
