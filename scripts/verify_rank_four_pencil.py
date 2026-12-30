#!/usr/bin/env python3
"""Rank four and rank drop for Euler lifts from the smooth pencil, over Q."""
from itertools import combinations, combinations_with_replacement

import polyvectors as P
import verify_intrinsic_fourfold as W
from verify_fourfold_cut_extension import euler, restrict, span, jacobi_rows
from verify_fivefold_rank_four_smooth import pf, vanish_on_cell


def wedge_five(v, square):
    rows = []
    for t in combinations(range(6), 5):
        row = {}
        for i, j in enumerate(t):
            row = P.add(row, P.mul(v[j], square[t[:i] + t[i+1:]]), (-1)**i)
        rows.append(row)
    return P.sparse_column(rows)


def verify():
    basis, coordinates, fields = W.model()
    lifts = [P.badd(W.zero(), v, -1) for v in euler(4)]
    assert all(restrict(v, 4) == q for v, q in zip(lifts, basis, strict=True))

    def lift(v, w):
        err, row = coordinates.solve(P.sparse_column(P.wedge(v, w)))
        assert not err
        return W.linear_combination(lifts, row)

    def check(vectors, equations):
        pairs = combinations_with_replacement(range(len(vectors)), 2)
        space = span(jacobi_rows(vectors, pairs).values())
        assert len(space) == len(equations)
        assert all(not space.solve(eq)[0] for eq in equations)
        print('Jacobi span', equations)

    a, b, c, d, e, _, h, z = fields
    check([lift(b, x) for x in (h, z, a, c, d)], [{(0, 0): 1}, {(0, 1): 1}])
    check([lift(h, z)], [{(0, 0): 1}])
    check([lift(e, h), lift(e, z), lift(e, a), lift(d, P.badd(h, z))],
          [{(0, 0): 1, (0, 1): -1}, {(0, 1): 1, (1, 1): -1},
           {(0, 3): 1, (1, 3): -1}, {(2, 3): 1}])
    g = [P.vf(i, j) for i in range(5) for j in range(5) if i != j]
    g += [P.badd(P.vf(i, i), P.vf(4, 4), -1) for i in range(4)]
    directions = euler(6)
    assert len(span(P.sparse_column(q) for q in directions)) == 252
    for tau in (1, 0):
        q = lift(P.badd(e, d, tau), P.badd(h, z))
        assert not any(P.linearized(q, q))
        square = pf(q, q)
        assert any(square.values())
        assert all(vanish_on_cell(p, True) for p in square.values())
        assert len(span(wedge_five(v, square) for v in g)) == 24
        orbit = len(span(P.sparse_column(P.lie_derivative(v, q)) for v in g))
        tangent = 252 - len(span(P.sparse_column(P.linearized(u, q))
                                 for u in directions))
        assert (orbit, tangent) == ((23, 23) if tau else (22, 25))
        print('tau', tau, 'orbit', orbit, 'tangent', tangent)


if __name__ == '__main__':
    verify()
