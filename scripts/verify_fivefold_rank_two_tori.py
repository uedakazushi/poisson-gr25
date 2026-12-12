#!/usr/bin/env python3
"""Three further rank-two torus components of the fivefold, v0.65.

Regenerate the full Euler/Jacobi witnesses over Q. The component and
normalizer arguments are given in fivefold-rank-two-tori.tex.
"""

from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_ab_component as AB

PATH = Path(__file__).resolve().parents[1] / "certificates/fivefold_rank_two_tori.json"


def characters():
    v = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0)]
    pairs = [(0, 1), (0, 2), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
    return [
        tuple(
            sum(v[i][k] + v[j][k] for i, j in (pairs[d] for d in I)) - 2 * (k == 2)
            for k in range(3)
        )
        for I in combinations(range(9), 4)
    ]


def families():
    return [
        (
            "a3rho",
            [
                {19: 1, 52: -1, 62: -1, 77: -2, 82: 2},
                {19: 1, 52: 3, 62: -1, 95: 2},
                {122: 1},
            ],
            [5, 11, 42],
            (3, 0, 1),
        ),
        (
            "Sp3",
            [{45: 3, 52: -2, 82: -2, 93: 1}, {52: -1, 77: 1, 82: -1, 95: 1}, {78: 1}],
            [11, 21, 5],
            (0, 0, 1),
        ),
        (
            "ab2",
            [
                {7: 1},
                {10: 1, 13: -1, 15: 1, 23: 1, 41: -1},
                {19: 1, 45: -1, 52: -2, 62: -1, 77: -2, 93: 1},
                {52: 1, 77: 1, 82: -1, 95: 1},
            ],
            [1, 2, 5, -1],
            (1, 1, 0),
        ),
    ]


def as_dict(v):
    return {i: c for i, c in enumerate(v) if c}


def sample(name, cols, params, weight, weights, lie):
    print(name, flush=True)
    V = S.Matrix.hstack(*(AB.vector(c) for c in cols))
    for c in cols:
        for i in c:
            assert S.Matrix(weights[i]).cross(S.Matrix(weight)).is_zero_matrix
        for d in cols:
            assert not AB.bracket(c, d)
    x = V * S.Matrix(params)
    q = as_dict(x)
    jacobi = AB.jacobi_ranks(q, False)
    G = S.Matrix.hstack(*(M * x for M in lie))
    H = G.row_join(x)
    A = H.row_join(V)
    ranks = [G.rank(), H.rank(), A.rank()]
    assert ranks == [13, 14, 15], ranks
    F = AB.evaluation() * A
    J = list(F.rref()[1])
    assert len(J) == 10
    det = F[:, J].det()
    assert det
    return dict(
        name=name,
        basis=[AB.serial(v) for v in cols],
        point=AB.serial(q),
        params=params,
        kernel_character_line=weight,
        full_tangent_dimension=15,
        **jacobi,
        G_H_family_ranks=ranks,
        evaluation_pivots=J,
        evaluation_determinant=str(det)
    )


def compute():
    weights = characters()
    lie = AB.A.lie_actions(5)
    data = [sample(*fam, weights, lie) for fam in families()]
    # E29 and E78 have distinct characters even after a Weyl operation.
    assert weights[29] == (0, 0, -2) and weights[78] == (0, 0, 2)
    I = [i for i, w in enumerate(weights) if w[0] == w[1] and w[2] == 0]
    assert AB.A.lie_basis(5)[1].todok() == {(0, 4): 1, (1, 3): 1}
    assert len(I) == 22 and [i for i in I if weights[i][0] == -2] == [125]
    D = lie[1][I, I]
    assert D**5 == S.zeros(len(I))
    assert all(weights[I[i]][0] == weights[I[j]][0] - 1 for i, j in D.todok())
    assert D[I.index(10), I.index(7)] == 1
    z, u, v, h, k, l = S.symbols("z u v h k l")
    quartic = sum(((D * z) ** i / S.factorial(i) for i in range(5)), S.zeros(len(I)))
    old = AB.vector(AB.X) + u * AB.vector(AB.Y)
    col = families()[2][1]
    new = S.Matrix.hstack(*(AB.vector(c) for c in col)) * S.Matrix([l, v, h, k])

    def polynomial(x):
        return S.factor((quartic * x[I, :])[I.index(125)])

    a, b = polynomial(old), polynomial(new)
    assert S.expand(a - (AB.t + 1) ** 2 * z**3) == 0, a
    assert S.expand(b - z**2 * (l * z**2 + 4 * v * z - 2 * k)) == 0, b
    return dict(
        version="v0.65",
        data=data,
        evaluation_point=[1, 2, 3, 4, 4, 5],
        old_quartic=str(a),
        new_quartic=str(b),
        scope="Full rank and family identities. Separation uses the manuscript.",
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    assert __debug__
    out = json.loads(json.dumps(compute()))
    if args.write:
        PATH.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert out == json.loads(PATH.read_text())
    print("PASS: three 15-dimensional components fixed by rank-two tori")
