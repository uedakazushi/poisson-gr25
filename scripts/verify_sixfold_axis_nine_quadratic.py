#!/usr/bin/env python3
"""Quadratic factors on axis 9 of Gr(2,5)."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement as cwr, product
from math import lcm
from pathlib import Path
import json

import sympy as S
from flint import fmpq_mat
from polyvectors import add, mul, bivector_pfaffian, sparse_column, linearized
from verify_sixfold_axis_nine import H, E, P, choices, order, tor, weights
from verify_sixfold_torus_multiroot import (
    base,
    div,
    ham,
    lin,
    null,
    rank,
    terms,
    terms2,
    w,
)

DEST = (
    Path(__file__).resolve().parents[1]
    / "certificates"
    / "sixfold_axis_nine_quadratic.json"
)


def mod(p, f, d=2):
    return sparse_column(
        [add(mul(f, add({}, x, d)), y, -5) for x, y in zip(div(p), ham(p, f))]
    )


def leading(o, f):
    b = [order(o)] + tor
    h = sparse_column([mul(f, x) for x in H])
    U = S.Matrix(terms2([mod(p, f) for p in b] + [{k: -v for k, v in h.items()}]))

    def ok(r, piv):
        return 7 not in piv and not (r[0, 0] and not any(r[0, 1:]))

    K = {}
    for name, q in choices():
        D = S.Matrix(terms([linearized(t, q) for t in b]))
        R = U.col_join(D.row_join(S.zeros(D.rows, 1))).rref()
        if ok(*R):
            (alpha,) = weights(q)
            K[name] = (alpha, R[0][:8, :])

    independent = 0
    degenerate = 0
    for ix in combinations(K, 3):
        if not S.Matrix([K[i][0] for i in ix]).det():
            continue
        independent += 1
        R, piv = S.Matrix.vstack(*[K[i][1] for i in ix]).rref()
        if not ok(R, piv):
            continue
        assert len(piv) == 7
        (v,) = R.nullspace()
        d = lcm(*(int(y.q) for y in v))
        p = lin(b, [int(x * d) for x in v[:-1]])
        assert not bivector_pfaffian(p)
        degenerate += 1
    return [len(K), independent, degenerate]


def cases():
    for o in ["01234", "02134"]:
        O = ["".join(sorted(k)) for k in zip(o, o[1:] + o[:1])]
        for a, b in combinations(O, 2):
            if (a + b).count("0") != (a + b).count("1"):
                continue
            yield o, a, b


def single_weight(p):
    (x,) = weights(p)
    return x


def rank_one(i):
    """M = E_(i,4). Eliminate the N block supported on the same indices."""
    m = w(i, 0, 4, 1)
    V = base(True)
    K = null(V, [sparse_column(linearized(m, p)) for p in V])

    def degree(p):
        return sum(single_weight(p)[i - 2 :])

    assert all(degree(p) >= 0 for p in K)
    L = [p for p in K if degree(p) == 0]
    J = [linearized(p, q) for p, q in cwr(L, 2)]
    N = [linearized(m, w(0, j, 1, k)) for j, k in product(range(i, 5), repeat=2)]
    r = rank(J)
    assert rank(J + N) == r + len(N)
    return [len(K), len(L), r, r + len(N)]


def compute():
    result = {o + "_" + a + b: leading(o, mul(P[a], P[b])) for o, a, b in cases()}
    assert list(result.values()) == [
        [8, 42, 6],
        [8, 42, 6],
        [8, 28, 5],
        [8, 28, 7],
        [6, 0, 0],
        [1, 0, 0],
        [1, 0, 0],
        [6, 0, 0],
    ]
    K = [rank_one(i) for i in (4, 3)]
    assert K == [[31, 16, 34, 35], [20, 9, 25, 29]]
    return dict(leading=result, rank_one=K)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    data = json.dumps(compute(), indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(data)
    assert DEST.read_text() == data
    print("Verified leading-term and rank-one exclusions on axis 9.")
