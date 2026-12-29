#!/usr/bin/env python3
"""Rank-two projection component on Gr(2,5), exact tangent certificate."""
from verify_sixfold_plane_rigid import P, rank
import sympy as S


def verify():
    # Rows of the graph matrix follow the two identity rows.
    A, y, B, C, D, R = chart = S.symbols("A y B C D R")
    Z = S.Matrix([[B, C], [D, R]])
    X = S.Matrix([[1, 3, 0, 4], [5, -2, 7, 6], [13, 11, -1, -2], [5, 1, 3, 2]])
    assert X.trace() == 0
    L = X[2:, 2:]+X[2:, :2]*Z
    f = X[:2, 2:]+X[:2, :2]*Z-Z*L
    theta = -S.trace(L)-5
    q = [{m: int(v) for m, v in S.Poly(z, *chart).terms() if v}
         for z in [f[0]-theta*(B-y), *list(f), *[0]*10]]
    assert P.pairs[:5] == [(0, n) for n in range(1, 6)]
    assert not any(P.linearized(q, q))
    full = [P.sparse_column(b) for b in P.B]
    assert rank(full) == rank(full+[P.sparse_column(q)]) == 252
    jac = rank([P.sparse_column(P.linearized(q, b)) for b in P.B])
    orbit = [P.sparse_column(P.lie_derivative(v, q)) for v in P.vectors]
    assert (jac, rank(orbit), rank(orbit+[P.sparse_column(q)])) == (223, 23, 24)
    print("verified Jacobi rank 223, tangent 29, orbits 23 and 24")


if __name__ == "__main__":
    verify()
