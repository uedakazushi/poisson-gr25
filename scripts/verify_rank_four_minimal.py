#!/usr/bin/env python3
"""Lower bound for spans of T tensor exterior^5 T on the Gr(2,5) cone."""
from itertools import combinations
from random import Random

from flint import fmpz_mat, nmod_mat

PAIRS = list(combinations(range(5), 2))
FIVES = list(combinations(range(10), 5))


def wedge(x, y):
    return [x[i]*y[j] - x[j]*y[i] for i, j in PAIRS]


def samples():
    rng = Random(1701)
    units = [[int(i == j) for j in range(5)] for i in range(5)]
    for _ in range(26):
        a, b = [e[:2] + [rng.randint(-5, 5) for _ in range(3)]
                for e in units[:2]]
        yield [wedge(a, b)] + [wedge(u, v) for u in (a, b) for v in units[2:]]


def rows(prime):
    for tangent in samples():
        for five in combinations(tangent, 5):
            minors = [int(fmpz_mat([[v[i] for i in subset] for v in five]).det())
                      for subset in FIVES]
            for t in tangent:
                yield [(x*d) % prime for x in t for d in minors]


if __name__ == '__main__':
    p = 1009
    matrix = nmod_mat(list(rows(p)), p)
    size = matrix.nrows(), matrix.ncols()
    rank = matrix.rank()
    print('matrix, prime, rank, corank:', size, p, rank, size[1]-rank)
    assert size == (3822, 2520) and rank == 2485
