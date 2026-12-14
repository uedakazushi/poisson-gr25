#!/usr/bin/env python3
"""Fourth component through q30 and its generic tangent space.

Compute the generic affine Jacobian over Q(X,Y,Z,t). Use a prime field
only for lower bounds on the rank in the full (252-direction) calculation.
"""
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

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'sixfold_q30_diamond.json'
C = U.C
X, Y, Z, t = U.PARAMETERS
R = S.Rational
sample = {X: 279, Y: 140, Z: 5, t: 1}
xx = D.xx


def family():
    row = C.L.QROW.copy()
    U.add(row, C.Q.ADDITIONS, 1)
    ans = {i: R(str(c)) for i, c in row.items()}
    U.add(ans, {68: 279-X, 123: Y-140, 77: 25*(Z-5), 24: 14*(Z-5)}, 1)
    variation = {
        1: -1225, 2: 25*Z, 5: -875, 6: 100*Z/7, 32: 100*Z/7,
        46: -625, 48: 5*X/7-Y, 52: -R(10, 7), 53: -R(2125, 7),
        57: -25*Z/7, 62: -875, 63: 875, 83: -25*Z/7,
        84: -25*Z/7, 85: -25*Z/7, 87: R(3125, 7), 136: -625, 137: 625,
    }
    U.add(ans, variation, t)
    return ans


def graph_model():
    z = D.z
    T = S.Matrix([[-R(5, 7)*t, t, R(14, 25)], [0, 0, 0], [0, 0, 0]])
    r = S.Matrix([[120050*t-1225*z[0], 85750*t-875*z[0], 0],
                  [X-875*z[0], Y-625*z[0], 0], [-2, 0, 175]])
    b = S.Matrix([[0, 120050-25*Z*z[1], 75-25*Z*z[2]],
                  [-120050+25*Z*z[1], 0, -250], [-75+25*Z*z[2], 250, 0]])
    Q = S.zeros(3).row_join(r).col_join((-r.T).row_join(b))
    H = S.eye(3).row_join(T).col_join(S.zeros(3).row_join(S.eye(3)))
    v = S.Matrix(xx)[[0, 2, 4, 1, 3, 5], :]
    order = [0, 3, 1, 4, 2, 5]
    return (H*Q*H.T)[order, order].xreplace(dict(zip(z, H.inv()*v))).applyfunc(S.expand)


def column(row):
    return {i: fmpq(str(c)) for i, c in enumerate(row) if c}


def jacobian_column(A, B):
    out = []
    for i, j, k in P.triples:
        poly = S.Poly(sum(
            A[p, l]*B[q, r].diff(xx[l])+B[p, l]*A[q, r].diff(xx[l])
            for p, q, r in [(i, j, k), (j, k, i), (k, i, j)] for l in range(6)
        ), *xx)
        assert poly.total_degree() <= 1
        out.extend(poly.coeff_monomial(v) for v in xx+[1])
    return S.Matrix(out)


def affine_rank(matrix):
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
    assert len(pivots) == 59
    return pivots


def specialize(row):
    return {i: fmpq(str(S.sympify(c).subs(sample))) for i, c in row.items()}


def full_minor(p, basis):
    prime = 65521
    cols = [p.bracket(b) for b in basis]
    keys = sorted(set().union(*cols))
    index = {m: i for i, m in enumerate(keys)}
    mat = nmod_mat(len(cols), len(keys), prime)
    for j, row in enumerate(cols):
        for m, x in row.items():
            mat[j, index[m]] = int(x.numerator)*pow(int(x.denominator), -1, prime) % prime

    def pivots(M):
        reduced, rank = M.rref()
        return [next(j for j in range(M.ncols()) if reduced[i, j]) for i in range(rank)]
    rows = pivots(mat.transpose())
    positions = pivots(mat)
    assert len(rows) == len(positions) == 224
    det = nmod_mat([[int(mat[i, j]) for j in positions] for i in rows], prime).det()
    assert det
    return dict(prime=prime, det=int(det), column_indices=rows, target_indices=positions)


def tangents(A, fields, row, basis):
    space = U.Span()
    for i, m in enumerate(fields):
        if all(S.Poly(c, *xx).total_degree() <= 1 for c in m):
            space.add(column(D.column(m)), i)
    assert len(space) == 81
    M = S.Matrix.hstack(*(jacobian_column(A, fields[i]) for i in space.selected))
    assert M.shape == (140, 81)
    pivots = affine_rank(M)
    q = specialize(row)
    p = C.combine(basis, q)
    J = U.Span()
    for v, i in enumerate(space.selected):
        J.add(column(M[:, v].subs(sample)), i)
    assert len(J) == 59
    O = U.Span()
    for j, g in enumerate(P.vectors):
        O.add(P.sparse_column(P.lie_derivative(g, U.J.from_B(q))), j)
    assert len(O) == 21
    O.add(p.column(), 24)
    assert len(O) == 22
    for j, param in enumerate(U.PARAMETERS):
        d = specialize({i: S.diff(c, param) for i, c in row.items()})
        O.add(C.combine(basis, d).column(), 25+j)
    assert len(O) == 26
    extra = []
    witnesses = []
    for j, r in enumerate(J.relations):
        v = C.combine(basis, r)
        assert not p.bracket(v)
        if O.add(v.column(), 29+j)[0]:
            extra.append(v)
            witnesses.append({str(i): str(c) for i, c in r.items()})
    assert len(extra) == 2 and len(O) == 28
    print('Affine rank 59 over Q(X,Y,Z,t). Orbit and family ranks 21,22,26,28.')
    minor = full_minor(p, basis)
    return dict(affine_basis=space.selected, pivots=pivots, extra=witnesses,
                jacobi_minor=minor)


def compare(fields):
    W, V = [S.Matrix.hstack(*(D.column(sum((c*fields[i] for i, c in row.items()), S.zeros(6)))
                              for row in rows)) for rows in D.frame()]
    piv = list(W.T.rref()[1])
    pick = W[piv, :].inv()

    def coords(A):
        return pick*A[piv, :]

    q, tangent, speed = D.normalized_jet(diamond=True)
    assert speed == -25
    n = U.extend(U.coordinates()[1], U.fixed_basis())
    N = D.column(sum((c*fields[i] for i, c in n.items()), S.zeros(6)))
    rem = tangent-speed*V*coords(q)
    D.zero(rem-W*coords(rem)+25*Z/28*(N-W*coords(N)))
    dp = (245000*R(5, 28)*speed+122500*25*Z/28).subs(sample)
    assert dp == -546875
    return dict(speed=str(speed), coefficient_N="-25*Z/28", commutator_derivative=str(dp))


def compute():
    row = family()
    fields = D.fields_on_graph()
    A = graph_model()
    D.zero(A-sum((c*fields[i] for i, c in row.items()), S.zeros(6)))
    det = A.subs(sample).subs(dict.fromkeys(xx, 0)).det()
    assert det
    basis = [C.Bivector.from_chart(b) for b in P.B]
    poly = U.polynomial(row, 1, basis)
    count = U.identity(poly, poly)
    print('Exact Jacobi identity:', count, 'monomials')
    return dict(jacobi=count, det_origin=str(det), comparison=compare(fields),
                ranks=tangents(A, fields, row, basis))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    data = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(data, indent=2)+'\n')
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print('PASS: fourth component at q30 and generic tangent dimension 28')
