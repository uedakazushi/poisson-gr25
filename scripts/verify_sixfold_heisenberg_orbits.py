#!/usr/bin/env python3
"""Exact cusp coordinates, Pfaffians and lattice indices for the Heisenberg theorem."""
from argparse import ArgumentParser
from itertools import permutations
from pathlib import Path
import json

import polyvectors as P
from verify_genus4_component import coefficients
from verify_heisenberg_families import (
    gaussian_curve, invariant_basis, pure_family, reflection,
)

CERTIFICATE = (Path(__file__).resolve().parents[1] / 'certificates'
               / 'sixfold_heisenberg_orbits.json')


def scale(p, c):
    return P.badd([{} for _ in P.pairs], p, c)


def leading(i):
    # At P_i, ord(w-i)=5 and ord(t)=1 or 2. Modulo terms above order 2 ord(t)
    # we may thus evaluate w=i in every polynomial coefficient of Pi_B.
    def extract(a, j):
        return sum(c * i**l for (k,l), c in a.items() if k == j)
    assert all(extract(a,j) == 0 for a in coefficients() for j in (0,1))
    return [extract(a,2) for a in coefficients()]


def determinant(v):
    total = 0
    for p in permutations(range(4)):
        n = sum(p[i] > p[j] for j in range(4) for i in range(j))
        x = (-1)**n
        for i,j in enumerate(p):
            x *= v[(i+j) % 5]
        total += x
    return total


def compute():
    labels, _, basis, _ = invariant_basis()
    indices = [0,1,3,9]
    chart = [1,2,3,5,7,11]
    gauss = scale(gaussian_curve()[0], 10)
    data = [
        ('Psi+', [3,1,3,1], pure_family(basis,1)[0][0], 22000),
        ('Psi-', [-3,-1,3,1], pure_family(basis,-1)[0][0], -22000),
        ('10 Gamma', [-1,3,-3,-1], gauss, 0),
        ('10 R Gamma', [-3,-1,-1,3], reflection(gauss), -630000),
        ('P2', [-28,4,12,4], None, -5632000),
        ('P4', [-8,-16,-8,24], None, 80640000),
    ]
    rows = {}
    for tag, cs, original, expected in data:
        v = [0]*len(labels)
        p = [{} for _ in P.pairs]
        for i,c in zip(indices,cs):
            v[i] = c
            p = P.badd(p, basis[i], c)
        if original is None:
            assert leading(int(tag[1])) == v
        else:
            assert p == original
        pf = P.evaluate(P.bivector_pfaffian(p),chart)
        assert pf == expected
        rows[tag] = dict(coordinates=cs, pfaffian=int(pf))
    weights = [[2,-1,0,0,-1], [2,0,-1,-1,0], [0,1,-1,-1,1]]
    assert all(abs(determinant(v)) == 5 for v in weights)
    return dict(chart=chart, basis=[labels[i] for i in indices],
                cusps=rows, weights=weights, indices=[5,5,5])


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2, sort_keys=True)+'\n')
    assert json.loads(CERTIFICATE.read_text()) == data
    print('Heisenberg cusps and lattice indices verified.')
