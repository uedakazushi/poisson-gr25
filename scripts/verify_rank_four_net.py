#!/usr/bin/env python3
"""Exclude the two nets with full Pfaffian span by necessary linear equations."""
from itertools import combinations, combinations_with_replacement
from random import Random

from flint import fmpz_mat

pairs = list(combinations(range(5), 2))
comp = (0, 3, 4, 6, 7, 8, 9)
indices = list(combinations(range(7), 4))


def wedge(x, y):
    return [x[i]*y[j]-x[j]*y[i] for i, j in pairs]


def matrix(k):
    rng = Random(1701)
    units = [[int(i == j) for j in range(5)] for i in range(5)]
    rows = []
    for _ in range(90):
        a, b = [e[:2]+[rng.randint(-5, 5) for _ in range(3)]
                for e in units[:2]]
        T = [wedge(a, b)]+[wedge(u, v) for u in (a, b) for v in units[2:]]
        A = [[t[2]+t[6], t[5]+t[8], t[1]+k*t[9]]+[t[i] for i in comp]
             for t in T]
        row = [int(fmpz_mat([r[:3]+[r[i+3] for i in I] for r in A]).det())
               for I in indices]
        row += [A[0][i]*A[0][j] for i, j in combinations_with_replacement(range(3), 2)]
        rows.append(row)
    return fmpz_mat(rows)


if __name__ == '__main__':
    for k in range(2):
        M = matrix(k)
        rank = M.rank()
        assert rank == 40+k
        print('coefficient, dimensions, rank:', k, M.nrows(), M.ncols(), rank)
        if k == 0:
            kernel = fmpz_mat([[int(i == 40)-int(i in (1, 11))] for i in range(41)])
            assert (M*kernel).is_zero()
            assert indices[1] == (0, 1, 2, 4) and indices[11] == (0, 2, 3, 5)
            print('only possible four-form:', indices[1], '+', indices[11])
