#!/usr/bin/env python3
"""Rank at most two for Euler lifts from the smooth pencil, over Q."""
from itertools import combinations, combinations_with_replacement

import polyvectors as P
import verify_intrinsic_fourfold as W
from verify_fourfold_cut_extension import euler, restrict, span, jacobi_rows, L


def pfaffian(left, right):
    def coefficient(i, j, k, m):
        def pair(a, b, c, d):
            return P.mul(P.entry(left, a, b), P.entry(right, c, d))
        return P.add(P.add(pair(i, j, k, m), pair(i, k, j, m), -1),
                     pair(i, m, j, k))
    return P.sparse_column([coefficient(*t) for t in combinations(range(6), 4)])


def verify():
    basis, coordinates, fields = W.model()
    lifts = [P.badd(W.zero(), v, -1) for v in euler(4)]
    assert all(restrict(v, 4) == q for v, q in zip(lifts, basis, strict=True))

    def lift(v, w):
        err, row = coordinates.solve(P.sparse_column(P.wedge(v, w)))
        assert not err
        return W.linear_combination(lifts, row)

    def check(name, vectors, dimension, required):
        rows = {}
        for i, j in combinations_with_replacement(range(len(vectors)), 2):
            q = pfaffian(vectors[i], vectors[j])
            if i != j:
                L.accumulate(q, pfaffian(vectors[j], vectors[i]), 1)
            for key, val in q.items():
                rows.setdefault(key, {})[i, j] = val
        space = span(rows.values())
        assert len(space) == dimension
        for pair in required:
            assert not space.solve({pair: 1})[0]
        print(name, 'Pfaffian span', dimension, 'contains', required)

    a, b, c, d, e, _, h, z = fields
    check('double', [lift(b, x) for x in (h, z, a, c, d)], 4, [(0, 0)])
    check('semisimple', [lift(h, z)], 1, [(0, 0)])
    check('nilpotent and resonances',
          [lift(e, h), lift(e, z), lift(e, a), lift(d, P.badd(h, z))],
          7, [(0, 0), (0, 1), (1, 1)])
    pure = lifts[46:56]
    check('cube', pure, 0, [])
    assert not len(span(jacobi_rows(pure, combinations_with_replacement(
        range(len(pure)), 2)).values()))
    assert all(not P.entry(q, i, j) for q in pure
               for i, j in combinations(range(1, 6), 2))
    print('cube: Jacobi identically zero, common E03 factor')


if __name__ == '__main__':
    verify()
