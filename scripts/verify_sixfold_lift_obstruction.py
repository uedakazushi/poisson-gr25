#!/usr/bin/env python3
"""Linear algebra in the two hyperplane cases for the sharp lift bound on Gr(2,5)."""

from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

from flint import fmpq_mat
import sympy as S

DEST = Path(__file__).resolve().parents[1]/"certificates"/"sixfold_lift_obstruction.json"


def test(rank):
    # M = Mat(2,3) in row-major order. Take the dual units in Mat(3,2)
    # as the six inputs to P,Q. Normalize Q_22 to zero in each pair.
    e = [v.reshape(2, 3) for v in S.eye(6).columnspace()]
    if rank == 1:
        basis = e[1:]
        probes = (1, 2)
    else:
        basis = e[1:4]+[e[5], e[0]-e[4]]
        probes = (1, 3)
    w = (e[0]+(rank-1)*e[4]).reshape(6, 1)
    assert all(not h.reshape(1, 6).dot(w) for h in basis)
    variables = S.symbols("p:72")
    P, Q = [], []
    for i in range(6):
        part = variables[12*i:12*(i+1)]
        P.append(S.Matrix(2, 2, part[:4]))
        Q.append(S.Matrix(3, 3, (*part[4:], 0)))
    constraints, tensors = [], []
    for h in basis:
        B = S.Matrix.hstack(*[(p*h-h*q).reshape(6, 1) for p, q in zip(P, Q)])
        # For B(X) = h X h, interchanging the two column indices
        # gives the rank-one symmetric tensor h (x) h.
        T = S.Matrix(6, 6, lambda i, j: B[3*(i//3)+j%3, 3*(j//3)+i%3])
        constraints.extend(T[i, j]-T[j, i] for i, j in combinations(range(6), 2))
        constraints.extend(T*w)
        tensors.append(T)

    # The squares of two probe coordinates and all their linear combinations
    # are proportional to themselves with a common linear factor.
    i, j = probes
    a, b = tensors[0][i, i], tensors[j-1][j, j]
    assert basis[0] == e[i] and basis[j-1] == e[j]
    consequences = []
    for h, T in zip(basis, tensors):
        u, v = h.reshape(6, 1)[i], h.reshape(6, 1)[j]
        consequences += [T[i, i]-a*u, 2*T[i, j]-a*v-b*u, T[j, j]-b*v]

    def matrix(rows):
        data = S.Matrix(rows).jacobian(variables)
        return fmpq_mat([[int(v) for v in row] for row in data.tolist()])

    M = matrix(constraints)
    enlarged = matrix(constraints+consequences)
    expected = {1: 61, 2: 66}[rank]
    assert M.rank() == enlarged.rank() == expected

    def pivot_cols(m):
        r, n = m.rref()
        return [next(j for j in range(r.ncols()) if r[i, j]) for i in range(n)]

    ci, ri = pivot_cols(M), pivot_cols(M.transpose())
    det = fmpq_mat([[M[r, s] for s in ci] for r in ri]).det()
    assert det
    return dict(normal_rank=rank, probes=list(probes), rank=expected,
                enlarged_rank=enlarged.rank(), rows=ri, columns=ci,
                determinant=str(det), original_shape=[M.nrows(), M.ncols()],
                enlarged_shape=[enlarged.nrows(), enlarged.ncols()])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    report = dict(date="2026-12-15", version="v0.82", field="Q",
                  hyperplanes=[test(k) for k in (1, 2)])
    data = json.dumps(report, indent=2, sort_keys=True)+"\n"
    if args.write:
        DEST.write_text(data)
    else:
        assert DEST.read_text() == data
    print("PASS: both rectangular hyperplane obstructions (ranks 61, 66).")


if __name__ == "__main__":
    main()
