#!/usr/bin/env python3
"""One-sided weight reduction and rank-two linear factors on axis 9."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, product
import json
from math import lcm
from pathlib import Path

import sympy as S
from flint import fmpq_mat
from polyvectors import (
    B,
    add,
    mul,
    badd,
    bivector_pfaffian,
    lie_derivative,
    linearized,
    pairs,
    rank_columns,
    sparse_column,
    vectors,
    vf,
)
from verify_sixfold_torus_multiroot import (
    P,
    QJ,
    base,
    divL,
    lin,
    null,
    qspace,
    rank,
    terms,
    terms2,
    w,
)

DEST = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_axis_nine.json"
E = range(2, 5)
tor = [w(i, i, j, j) for i, j in combinations(range(4), 2)]
H = [add(x, y, -1) for x, y in zip(vf(1, 1), vf(0, 0))]


def order(s):
    return lin(
        [w(int(i), int(j), int(j), int(i)) for i, j in combinations(s, 2)], [1] * 10
    )


def weights(p):
    return {
        tuple(
            sum(k // 2 == i for k in pairs[j]) - sum(m[2 * i : 2 * i + 2])
            for i in range(3)
        )
        for j, m in sparse_column(p)
    }


def root_test(j):
    a = [order("01234")] + tor
    rest = [k for k in range(5) if k not in (0, j)]
    c = [w(0, j, k, k) for k in rest] + [w(0, k, k, j) for k in rest]
    assert rank(c) == 6
    R, r = fmpq_mat(terms([linearized(u, p) for u in a for p in c])).rref()
    assert r == 14 and all(
        R[i, k] == int(i == k % 6 and k < 6)
        for i in range(5)
        for k in range(42)
        if k % 6 != 5
    )
    return r


def mod_basis(v, f):
    h = sparse_column([mul(P[f], x) for x in H])
    return null(v, [divL(p, P[f]) for p in v] + [h])


def split():
    m = [w(i, 0, j, 1) for i, j in product(E, repeat=2)]
    n = [w(0, i, 1, j) for i, j in product(E, repeat=2)]
    u = m[-1]
    assert rank(m + base(True) + n) == 72
    dims = [[len(mod_basis(v, f)) for v in (m, base(True), n)] for f in ("01", "23")]
    assert dims == [[9, 38, 0], [1, 29, 9]]
    assert not divL(u, P["23"])
    V = mod_basis(base(True), "23")
    V = null(V, [sparse_column(linearized(u, p)) for p in V])
    degrees = Counter(next(iter(weights(p)))[-1] for p in V)
    assert all(len(weights(p)) == 1 for p in V)
    assert degrees == {0: 10, 1: 12, 2: 1}
    W = [p for p in V if all(x[-1] == 0 for x in weights(p))]
    cols = [linearized(p, q) for i, p in enumerate(W) for q in W[i:]]
    r = rank(cols)
    assert rank(cols + [linearized(u, n[-1])]) == r + 1
    beta = lin(qspace(P["01"], QJ), [9, 0, 1, 0, 0])
    assert weights(beta) == {(0, 0, 0), (1, 1, -2), (2, -1, -1), (-1, 2, -1)}
    return {"blocks": dims, "weight_zero_jacobi_ranks": [r, r + 1]}


def choices():
    for i in E:
        j, k = [l for l in E if l != i]
        for a, b in [(j, k), (0, 1)]:
            yield f"+{i}{a}{b}", w(i, a, i, b)
            yield f"-{i}{a}{b}", w(a, i, b, i)
        for m, n in [(1, 0), (0, 1), (1, -1), (1, -2), (2, -1)]:
            yield f"+{j}{k}d{m}{n}", lin([w(j, 0, k, 1), w(j, 1, k, 0)], [m, n])
            yield f"-{j}{k}d{m}{n}", lin([w(0, j, 1, k), w(0, k, 1, j)], [m, n])


def leading(o, f):
    b = [order(o)] + tor
    h = sparse_column([mul(P[f], x) for x in H])
    U = S.Matrix(terms2([divL(p, P[f]) for p in b] + [{k: -v for k, v in h.items()}]))

    def ok(r, piv):
        return 7 not in piv and not (r[0, 0] and not any(r[0, 1:]))

    K = {}
    for name, q in choices():
        D = S.Matrix(terms([linearized(t, q) for t in b]))
        R = U.col_join(D.row_join(S.zeros(D.rows, 1))).rref()
        if ok(*R):
            (alpha,) = weights(q)
            K[name] = (alpha, R[0][:8, :], q)
    survive = []
    independent = 0
    degenerate = 0
    for ix in combinations(K, 3):
        if not S.Matrix([K[i][0] for i in ix]).det():
            continue
        independent += 1
        R, piv = S.Matrix.vstack(*[K[i][1] for i in ix]).rref()
        if not ok(R, piv):
            continue
        (v,) = R.nullspace()
        d = lcm(*(int(y.q) for y in v))
        p = lin(b, [int(x * d) for x in v])
        if not bivector_pfaffian(p):
            degenerate += 1
            continue
        assert list(2 * v) == (
            [-2, 0, 1, 1, 1, 1, 1, 2] if "+201" in ix else [-1, 1, -1, 3, -1, 1, 5, 2]
        )
        assert bivector_pfaffian(p)
        assert tuple(i for i in K if not any(linearized(p, K[i][2]))) == ix
        survive.append(ix)
    assert sorted(survive) == (
        [("+201", "+301", "+401"), ("+34d1-1", "+24d01", "+23d1-1")]
        if f == "01" else []
    ), survive
    return {
        "order": o,
        "edge": f,
        "single_directions": list(K),
        "zero_pfaffian": degenerate,
        "independent_triples": independent,
        "solutions": survive,
    }


def example(j):
    coeff = [[-2, 0, 1, 1, 1, 1, 1], [-1, 1, -1, 3, -1, 1, 5]][j]
    p = lin([order("01234")] + tor, coeff)
    r = lin(
        [order("10432")] + [w(i, i, j, j) for i, j in combinations([1, 0, 4, 3], 2)],
        coeff,
    )
    assert not any(badd(p, r))
    indices = [[(i, i) for i in E], [(3, 4), (4, 3), (4, 2), (2, 3), (3, 2)]][j]
    q = lin([p] + [w(a, 0, b, 1) for a, b in indices], [1] * (len(indices) + 1))
    assert sorted(indices) == sorted((6 - b, 6 - a) for a, b in indices)
    assert not any(linearized(q, q))
    assert divL(q, P["01"]) == {k: 2 * v for k, v in sparse_column(H).items()}
    G = [sparse_column(lie_derivative(v, q)) for v in vectors]
    ranks = [
        rank_columns(G),
        rank_columns(G + [sparse_column(q)]),
        rank_columns([sparse_column(linearized(v, q)) for v in B]),
    ]
    assert ranks == [23, 24, 228]
    return {"ranks_mod_65521": ranks}


def main():
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    value = dict(
        roots=[root_test(j) for j in [1, 2]],
        split=split(),
        leading=[
            leading(o, f)
            for o, f in [("01234", "01"), ("01234", "23"), ("23041", "23")]
        ],
        examples=[example(j) for j in range(2)],
    )
    content = json.dumps(value, indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(content)
    assert DEST.read_text() == content
    print("Verified axis 9 and one-sided root elimination.")


if __name__ == "__main__":
    main()
