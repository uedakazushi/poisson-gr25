#!/usr/bin/env python3
"""Independent check for SL2 with a single standard summand on Gr(2,5).

The proof in the paper works in arbitrary dimension. Here we check the
two linear restrictions independently by exact ranks in the chart of the
other two rows. Indices 0,4 carry the standard summand.
"""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement as cw, product
import json
from pathlib import Path

from verify_sixfold_sl2 import P, combo, matrix, model
from verify_sixfold_torus_nonroot import br

DEST = Path(__file__).resolve().parents[1] / "certificates/sixfold_sl2_root.json"
V = [1, 2, 3]
INDEX = list(cw(V, 2))


def block(i, j, opposite):
    def term(i, j):
        if opposite:
            return P.wedge(P.vf(0, i), P.vf(4, j))
        return P.wedge(P.vf(i, 0), P.vf(j, 4))
    return term(i, i) if i == j else P.badd(term(i, j), term(j, i))


def span(basis):
    return matrix([P.sparse_column(q) for q in basis]).to_DM().rank()


def stabilize(k):
    # Lie algebra of the stabilizer of diag(1,...,1,0,...,0).
    skew = [[P.add(x, y, -1) for x, y in zip(P.vf(i, j), P.vf(j, i))]
            for i, j in combinations(V[:k], 2)]
    return skew + [P.vf(i, j) for i, j in product(V[k:], V)]


def wedge2(basis):
    return [P.wedge(u, v) for u, v in combinations(basis, 2)]


def run():
    _, _, fixed, jac = model(9, ((4, 0),))
    C = [block(i, j, False) for i, j in INDEX]
    H = [block(i, j, True) for i, j in INDEX]
    R = wedge2(stabilize(0))
    assert len(fixed) == span(fixed) == span(R+C+H) == span(fixed+R+C+H) == 48
    assert len(jac) == 146
    assert all(not br(q, r) for layer in (C, H) for q, r in cw(layer, 2))
    rows = []
    for k in (1, 2, 3):
        h = combo([int(i == j and i <= k) for i, j in INDEX], H)
        dim = 36-matrix([br(h, r) for r in R]).to_DM().rank()
        K = wedge2(stabilize(k))
        assert len(K) == dim == span(K)
        assert all(not br(h, q) for q in K)
        cols = [br(q, r) for q, r in cw(K, 2)]
        extra = [br(h, c) for c in C]
        rank = matrix(cols).to_DM().rank()
        rank2 = matrix(cols+extra).to_DM().rank()
        included = [j for j, (i, l) in enumerate(INDEX) if i > k]
        assert rank + 6 - len(included) == rank2
        assert matrix(cols+[extra[j] for j in included]).to_DM().rank() == rank
        rows.append(dict(rank_form=k, kernel=dim, bracket_rank=rank,
                         augmented_rank=rank2, pairs_in_kernel=[list(INDEX[j]) for j in included]))
    return dict(fixed=len(fixed), jacobi=len(jac), ranks=rows)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--certificate", type=Path, default=DEST)
    assert __debug__
    args = parser.parse_args()
    data = json.dumps(run(), indent=2) + "\n"
    if args.write:
        args.certificate.write_text(data)
    assert args.certificate.read_text() == data
    print("PASS", args.certificate)
