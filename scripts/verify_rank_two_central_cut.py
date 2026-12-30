"""Exact independent checks for the six-form kernel and its divisibility tests.

Finite tangent samples give a lower bound on rank. The upper bound and the
identity for all linear forms are proved in rank-two-central-cut.tex.
"""
from itertools import combinations
from random import Random
from flint import fmpz_mat

rng = Random(1701)
pairs = list(combinations(range(5), 2))
sixes = list(combinations(range(10), 6))
units = [[int(i == j) for j in range(5)] for i in range(5)]


def wedge(a, b):
    return [a[i]*b[j]-a[j]*b[i] for i, j in pairs]


def tangent():
    # U has pivot columns 0 and 1.  The radial and six graph
    # derivatives span the tangent space to the affine cone.
    a, b = [u[:2]+[rng.randint(-5, 5) for _ in range(3)] for u in units[:2]]
    T = [wedge(a, b)]+[wedge(u, v) for u in (a, b) for v in units[2:]]
    return T


def evaluation():
    for rows in combinations(tangent(), 6):
        yield [int(fmpz_mat([[row[i] for i in I] for row in rows]).det())
               for I in sixes]


def exterior_rows(form):
    for J in combinations(range(10), 7):
        row = [0]*len(sixes)
        for k, i in enumerate(J):
            row[sixes.index(J[:k]+J[k+1:])] = (-1)**k*form[i]
        if any(row):
            yield row


def linear(i, j):
    return wedge(units[i], units[j])


def check():
    rows = [row for _ in range(38) for row in evaluation()]
    n = len(sixes)
    assert n == 210
    # Additional rows test ell wedge K = 0.
    for forms, want in [
        ([], 35),
        ([linear(0, 1)], 10),
        ([linear(0, 1), linear(0, 2)], 4),
        ([linear(0, 1), linear(2, 3)], 1),
        ([[x+y for x, y in zip(linear(0, 1), linear(2, 3))]], 1),
    ]:
        extra = [r for f in forms for r in exterior_rows(f)]
        actual = n-fmpz_mat(rows+extra).rank()
        assert actual == want
        print("equations, kernel dimension:", len(rows)+len(extra), actual)


def pencil():
    # ell0=p03+p14, ell1=p13+p24. Delete p03 and p13 for the quotient.
    comp = (0, 1, 3, 4, 6, 7, 8, 9)
    rows = []
    for _ in range(75):
        T = tangent()
        rows.append([int(fmpz_mat([[r[2]+r[6], r[5]+r[8]]
                                   + [r[i] for i in I] for r in T]).det())
                     for I in combinations(comp, 5)])
    assert fmpz_mat(rows).rank() == 50
    print("seven-form evaluation: 56 columns, rank 50")


if __name__ == "__main__":
    check()
    pencil()
