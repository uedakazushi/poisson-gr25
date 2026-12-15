#!/usr/bin/env python3
"""Two branches at the homogeneous solution of pivot 1773."""

from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
from verify_sixfold_projective_four_local import (
    SOURCE,
    models,
    make,
    P,
    Y,
    transverse,
    column,
    bracket,
    rank,
    kernel,
    W,
    encode,
    generic_rank,
    Cut,
)

DEST = SOURCE.with_name("sixfold_projective_1773.json")


def lie(v):
    A = S.zeros(5)
    for c, (i, j) in zip(v, P.labels):
        A[i, j] += c
        if i == j:
            A[4, 4] -= c
    return A


def compute(source):
    q, d = make(dict(models(source))["1773"])
    x, y = [transverse(q, w) for w in [0, 2]]
    assert not bracket(x, x) and not bracket(y, y) and not bracket(q, q)
    F = bracket(x, y)
    B = [bracket(q, v) for v in W[1]]
    z = next(a / a[-1] for a in kernel(B + [F]) if a[-1])
    u = Cut.combine(zip(z, W[1]))
    assert F and not bracket(y, u)
    assert bracket(q, u) == {k: -c for k, c in F.items()}
    ob = []
    for a, w in [(x, 0), (y, 2)]:
        F = bracket(a, u)
        den = S.ilcm(1, 1, *[S.Rational(c).q for c in F.values()])
        C = {k: int(den * c) for k, c in F.items()}
        J = [bracket(q, v) for v in W[w]]
        ob.append([rank(J), rank(J + [C])])
    assert ob[0][1] - ob[0][0] == 1 and ob[1][1] == ob[1][0]
    stats = []
    for j, r in enumerate([q, P.badd(q, x), P.badd(q, y)]):
        L = [column(P.lie_derivative(v, r)) for v in P.vectors]
        g = rank(L)
        h = rank(L + [column(r)])
        K = kernel(L)
        assert all(
            v[i] == 0
            for i in range(len(P.labels))
            for v in K
            if P.labels[i][0] <= P.labels[i][1]
        )
        assert all(lie(v) * lie(w) == lie(w) * lie(v) for v in K for w in K)
        deg = generic_rank(r)
        tan = 252 - rank([bracket(r, v) for v in P.B])
        assert (g, h, tan, deg) == [(22, 22, 24, 6), (23, 23, 23, 6), (22, 23, 24, 6)][
            j
        ]
        stats.append([g, h, tan, deg])
        if j == 1:
            A = next(lie(v / v[-1]) for v in kernel(L + [column(r)]) if v[-1])
            assert A.is_diagonalizable()
            assert sorted(
                [v for v, m in (5 * A).eigenvals().items() for _ in range(m)]
            ) == [-8, -3, 2, 2, 7]
    return dict(
        denominator=d,
        x=encode(x),
        y=encode(y),
        xy=[
            [j, "".join(map(str, m)), str(c)] for (j, m), c in sorted(column(u).items())
        ],
        projective_generator=[[str(c) for c in row] for row in A.tolist()],
        stats=stats,
        obstructions=ob,
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--write", action="store_true")
    p.add_argument("--source", type=Path, default=SOURCE)
    p.add_argument("--certificate", type=Path, default=DEST)
    a = p.parse_args()
    assert __debug__
    data = json.dumps(compute(a.source), indent=2, sort_keys=True) + "\n"
    if a.write:
        a.certificate.write_text(data)
    assert a.certificate.read_text() == data
    print("PASS", a.certificate.name)
