#!/usr/bin/env python3
"""Generic length five of the fourth component through q30."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json

from flint import fmpq, nmod_mat
import sympy as S
from sympy.polys.matrices import DomainMatrix

import polyvectors as P
import verify_sixfold_q30_new_component as U
import verify_sixfold_q30_triangle as D
import verify_sixfold_q30_diamond as A

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'sixfold_diamond_length.json'
C = U.C
X, Y, Z, e = U.PARAMETERS
sample = {X: 2, Y: 3, Z: 5, e: 7}


def model():
    z = D.z
    T = S.diag(0, 1, 1)
    r = S.Matrix([[1, X, 1], [-1, z[0]+z[1], -1], [Y, -1, Z]])
    b = S.Matrix([[0, z[1], z[2]], [-z[1], 0, e], [-z[2], -e, 0]])
    Q = S.zeros(3).row_join(r).col_join((-r.T).row_join(b))
    H = S.eye(3).row_join(T).col_join(S.zeros(3).row_join(S.eye(3)))
    v = S.Matrix(D.xx)[[0, 2, 4, 1, 3, 5], :]
    order = [0, 3, 1, 4, 2, 5]
    return (H*Q*H.T)[order, order].xreplace(dict(zip(z, H.inv()*v))).applyfunc(S.expand)


def extra_tangents():
    # Two polynomial sections of the tangent kernel in the B_i basis.
    t0 = {
        5: -16*(X*Y + 1)*(X*Z + 2),
        6: -5*(X*Y + 1)*(3*X*Z + 4),
        23: -5*X*(X*Y + 1),
        24: -5*X*(X*Y + 1),
        31: -16*(X*Y + 1)*(X*Z + 2),
        32: -5*(X*Y + 1)*(3*X*Z + 4),
        45: -10*X**3*Z**2 + 5*X**2*Y*Z*e - 10*X**2*Y - 6*X**2*Z**2 - 10*X**2*Z + 10*X*Y*e + 5*X*Z*e - 6*X*Z - 10*X + 10*e,
        48: -4*(X*Y + 1)*(X*Z + 2),
        52: 2*(2*X**2*Y**2*Z - 3*X**2*Z**2 + 4*X*Y**2 + 2*X*Y*Z - 3*X*Z + 4*Y),
        57: -(X*Y + 1)*(11*X*Z + 12),
        61: -4*(X*Y + 1)*(X*Z + 2),
        63: 4*(X*Y + 1)*(X*Z + 2),
        64: 4*(X*Y + 1)*(X*Z + 2),
        65: -8*(X*Y + 1)*(X*Z + 2),
        67: -5*X*(X*Y + 1),
        77: -2*(X*Y + 1)*(8*X*Z + 11),
        83: 5*(X*Y + 1)*(X*Z + 2),
        85: -11*(X*Y + 1)*(X*Z + 2),
        87: -4*(X*Y + 1)*(X*Z + 2),
        88: 10*X**3*Z**2 - 5*X**2*Y*Z*e + 6*X**2*Z**2 + 10*X**2*Z - 10*X*Y*e - 5*X*Z*e + 6*X*Z - 10*e,
        92: 4*X*Z*(X*Z + 1),
        125: 2*X*Z*(X*Z + 1),
        126: -6*X**3*Z**2 + 5*X**2*Y*Z*e - 6*X**2*Z + 10*X*Y*e + 5*X*Z*e + 10*e,
        127: -6*X**3*Z**2 + 5*X**2*Y*Z*e - 6*X**2*Z**2 - 6*X**2*Z + 10*X*Y*e + 5*X*Z*e - 6*X*Z + 10*e,
        140: -4*X*Z*(X*Z + 1),
        141: 2*X*Z*(X*Z + 1),
        158: 10*Z*(X*Z + 1),
        189: -6*X*Z*(X*Z + 1),
        194: -2*X*Z*(X*Z + 1),
        197: -2*X*Z*(X*Z + 1),
        201: -6*X*Z*(X*Z + 1),
        206: -2*X*Z*(X*Z + 1),
        209: -2*X*Z*(X*Z + 1),
    }
    t1 = {
        1: -5*(X*Y + 1)*(X*Z + 2),
        2: -5*(X*Y + 1)*(X*Z + 2),
        5: -6*(X*Y + 1)*(X*Z + 2),
        6: -5*(X*Y + 1)*(X*Z + 4*Y - 2*Z),
        23: 5*(X*Y + 1)*(2*X*Y - X + 2),
        24: 5*(X*Y + 1)*(2*X*Y - X + 2),
        31: -11*(X*Y + 1)*(X*Z + 2),
        32: -10*(X*Y + 1)*(X*Z + 2*Y - Z + 1),
        45: 5*X**3*Y*Z - 10*X**3*Z**2 + 15*X**2*Y**2*Z + 20*X**2*Y**2 - 45*X**2*Y*Z - 6*X**2*Z**2 - 5*X**2*Z + 30*X*Y**2 + 3*X*Y*Z - 10*X*Y - 51*X*Z + 30*Y - 12*Z - 30,
        48: (X*Y + 1)*(X*Z + 2),
        52: 14*X**2*Y**2*Z + 5*X**2*Y*Z - 6*X**2*Z**2 + 28*X*Y**2 + 2*X*Y*Z + 10*X*Y - X*Z + 28*Y - 12*Z + 10,
        57: -2*(X*Y + 1)*(3*X*Z + 10*Y - 5*Z + 1),
        61: -4*(X*Y + 1)*(X*Z + 2),
        63: -(X*Y + 1)*(X*Z + 2),
        64: 4*(X*Y + 1)*(X*Z + 2),
        65: -3*(X*Y + 1)*(X*Z + 2),
        66: -10*(X*Y + 1)*(X*Z + 2),
        67: 5*(X*Y + 1)*(2*X*Y - X + 2),
        77: -(X*Y + 1)*(11*X*Z + 20*Y - 10*Z + 12),
        85: -6*(X*Y + 1)*(X*Z + 2),
        87: (X*Y + 1)*(X*Z + 2),
        88: 10*X**3*Z**2 - 15*X**2*Y**2*Z + 15*X**2*Y*Z + 6*X**2*Z**2 + 10*X**2*Z - 30*X*Y**2 - 3*X*Y*Z - 10*X*Y + 21*X*Z - 30*Y + 12*Z - 10,
        92: 4*Z*(X**2*Z + 2*X*Y + X + 2),
        109: 5*(X*Y + 1)*(X*Z + 2),
        110: 10*(X*Y + 1)*(X*Z + 2),
        125: 2*Z*(X**2*Z + 2*X*Y + X + 2),
        126: -6*X**3*Z**2 + 5*X**2*Y*Z*e - 27*X**2*Y*Z - 6*X**2*Z + 10*X*Y*e - 30*X*Y + 5*X*Z*e - 27*X*Z + 10*e - 30,
        127: -6*X**3*Z**2 + 15*X**2*Y**2*Z + 5*X**2*Y*Z*e - 27*X**2*Y*Z - 6*X**2*Z**2 - 6*X**2*Z + 30*X*Y**2 + 3*X*Y*Z + 10*X*Y*e - 30*X*Y + 5*X*Z*e - 33*X*Z + 30*Y - 12*Z + 10*e - 30,
        131: 20*(X*Y + 1)*(X*Z + 2),
        136: 5*(X*Y + 1)*(X*Z + 2),
        139: 5*(X*Y + 1)*(X*Z + 2),
        140: -4*Z*(X**2*Z + 2*X*Y + X + 2),
        141: 2*Z*(X**2*Z + 2*X*Y + X + 2),
        147: 15*(X*Y + 1)*(X*Z + 2),
        155: 5*(X*Y + 1)*(X*Z + 2),
        158: -10*Z*(X*Y*Z - X*Z + Z - 1),
        189: -6*Z*(X**2*Z + 2*X*Y + X + 2),
        194: -2*Z*(X**2*Z + 2*X*Y + X + 2),
        197: -2*Z*(X**2*Z + 2*X*Y + X + 2),
        201: -6*Z*(X**2*Z + 2*X*Y + X + 2),
        206: -2*Z*(X**2*Z + 2*X*Y + X + 2),
        209: -2*Z*(X**2*Z + 2*X*Y + X + 2),
    }
    return t0, t1


def rank_bound(matrix):
    """Sparse elimination with a preference for constant pivots."""
    field_matrix = DomainMatrix.from_Matrix(matrix).to_field()
    rows = list(field_matrix.to_dod().values())
    pivots = []
    while rows:
        counts = Counter(j for row in rows for j in row)
        _, _, i, j = min(
            (int(not (x.numer.is_ground and x.denom.is_ground)),
             (counts[j]-1)*(len(row)-1), i, j)
            for i, row in enumerate(rows) for j, x in row.items())
        r = rows.pop(i)
        pivot = r.pop(j)
        p = {k: x/pivot for k, x in r.items()}
        for row in rows:
            a = row.pop(j, None)
            if a:
                for k, x in p.items():
                    v = row.get(k, 0)-a*x
                    if v:
                        row[k] = v
                    else:
                        row.pop(k, None)
        pivots.append(j)
        rows = [row for row in rows if row]
    assert len(pivots) == 62
    return pivots


def bivector(M):
    return C.Bivector([C.CTX.from_dict({k: fmpq(str(v))
                        for k, v in S.Poly(M[i, j], *D.xx).terms() if v})
                       for i, j in P.pairs])


def generic(fields, q, affine, extra):
    const = q.subs(dict.fromkeys(D.xx, 0))
    L = bivector(q-const)
    full, image = U.Span(), U.Span()
    for i, b in enumerate(fields):
        if max(S.Poly(v, *D.xx).total_degree() for v in b) == 2:
            u = bivector(b)
            if full.add(u.column(), i)[0]:
                image.add(L.bracket(u), i)
    assert len(full) == 90 and len(image) == 82
    h = [sum((S.Rational(str(c))*fields[i] for i, c in row.items()), S.zeros(6))
         for row in image.relations]
    m1 = [A.jacobian_column(q, fields[i]) for i in affine]
    m2 = [A.jacobian_column(const, b) for b in h]
    M = S.Matrix.hstack(*m1, *m2)
    assert M.shape == (140, 89) and M.subs(sample).rank() == 61
    v, w = [sum((c*fields[i] for i, c in row.items()), S.zeros(6)).applyfunc(S.expand)
            for row in extra]
    D.zero(A.jacobian_column(q, v))
    D.zero(A.jacobian_column(q, w))
    aug = M.row_join(S.Matrix.hstack(A.jacobian_column(v, v), A.jacobian_column(v, w),
                                     A.jacobian_column(w, w)))
    return rank_bound(aug)


def jets(p, basis, v, w):
    prime = 65521
    cols = [p.bracket(b) for b in basis]
    keys = sorted(set().union(*cols, *(x.bracket(y) for x in (v, w) for y in basis)))
    index = {m: i for i, m in enumerate(keys)}

    def to_mat(rows):
        mat = nmod_mat(len(rows), len(index), prime)
        for j, row in enumerate(rows):
            for m, x in row.items():
                assert m in index
                mat[j, index[m]] = int(x.numerator)*pow(int(x.denominator), -1, prime) % prime
        return mat

    def pivots(M):
        reduced, rank = M.rref()
        return [next(j for j in range(M.ncols()) if reduced[i, j]) for i in range(rank)]

    def submatrix(M, rows, cols):
        return nmod_mat([[int(M[i, j]) for j in cols] for i in rows], prime)

    mat = to_mat(cols)
    idx, targets = pivots(mat.transpose()), pivots(mat)
    assert len(idx) == 224
    base = submatrix(mat, idx, range(len(index)))
    minor = submatrix(mat, idx, targets)
    inverse = minor.inv()

    def project(M):
        lift = submatrix(M, range(M.nrows()), targets)*inverse
        return M-lift*base, lift

    quad = to_mat([v.bracket(v), v.bracket(w), w.bracket(w)])
    quad = nmod_mat([[1, 0, 0], [0, 2, 0], [0, 0, 1]], prime)*quad
    Q, lift = project(quad)
    assert Q.rank() == 1
    pivot = pivots(Q)[0]
    a, b, c = [int(Q[i, pivot]) for i in range(3)]
    disc = (b*b-4*a*c) % prime
    assert disc
    s, t, u = [C.combine(basis, {j: fmpq(-int(lift[i, k])) for k, j in enumerate(idx)})
               for i in range(3)]
    def sum_of(x, y):
        U.add(x, y, 1)
        return x
    cub = to_mat([v.bracket(s), sum_of(w.bracket(s), v.bracket(t)),
                  sum_of(w.bracket(t), v.bracket(u)), w.bracket(u)])
    T, _ = project(cub)
    # In the self-bracket the factor 2 cancels the half in the quadratic correction.
    rows = [[int(Q[i, j]) for i in range(3)]+[int(T[i, j]) for i in range(4)]
            for j in range(len(index))]
    rows += [[0, 0, 0, a, b, c, 0], [0, 0, 0, 0, a, b, c]]
    table = nmod_mat(rows, prime)
    I, J = pivots(table.transpose()), pivots(table)
    assert len(I) == 5
    det = submatrix(table, I, J).det()
    assert det
    return dict(prime=prime, pivot_determinant=int(minor.det()),
                quadratic=[a, b, c], discriminant=disc, rows=I, columns=J,
                third_order_determinant=int(det))


def compute():
    fields = D.fields_on_graph()
    space = U.Span()
    for i, m in enumerate(fields):
        if all(S.Poly(c, *D.xx).total_degree() <= 1 for c in m):
            space.add(A.column(D.column(m)), i)
    assert len(space) == 81
    q = model()
    basis = [C.Bivector.from_chart(b) for b in P.B]

    def decompose(m):
        rem, lift = space.solve(A.column(D.column(m)))
        assert not rem
        return lift

    origin = decompose(q.subs(dict.fromkeys(sample, 0)))
    family = {i: S.Rational(str(c)) for i, c in origin.items()}
    for var in sample:
        direction = decompose(q.diff(var))
        U.add(family, {i: S.Rational(str(c)) for i, c in direction.items()}, var)
    poly = U.polynomial(family, 1, basis)
    U.identity(poly, poly)

    def specialize(row):
        return {i: fmpq(str(S.sympify(c).subs(sample))) for i, c in row.items()}

    row = specialize(family)
    p = C.combine(basis, row)
    O = U.Span()
    for j, g in enumerate(P.vectors):
        O.add(P.sparse_column(P.lie_derivative(g, U.J.from_B(row))), j)
    O.add(p.column(), 24)
    for j, var in enumerate(sample):
        O.add(C.combine(basis, decompose(q.diff(var))).column(), j+25)
    assert len(O) == 26
    extra = extra_tangents()
    v, w = [C.combine(basis, specialize(r)) for r in extra]
    assert not p.bracket(v) and not p.bracket(w)
    O.add(v.column(), 29)
    O.add(w.column(), 30)
    assert len(O) == 28
    result = jets(p, basis, v, w)
    print('Full three-jet test', result, flush=True)
    pivots = generic(fields, q, space.selected, extra)
    return dict(generic_pivots=pivots, sample=result)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    data = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(data, indent=2)+'\n')
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print('PASS: diamond generic ring has Hilbert function (1,2,2)')
