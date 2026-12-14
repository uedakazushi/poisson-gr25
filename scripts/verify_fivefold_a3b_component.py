#!/usr/bin/env python3
"""A rank-four Poisson component avoiding both common semisimple constant points.

The full tangent and the fixed slice are calculated over QQ. The manuscript
uses equivariance to pass from this exact slice to the full completed ring.
"""

from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_qstar_boundary_p1 as T
import verify_fivefold_rank_two_tori as F

CERTIFICATE = (
    Path(__file__).resolve().parents[1] / "certificates/fivefold_a3b_component.json"
)
P, V, B = T.P, T.V, T.B


def slice_algebra(E, inds):
    x = {i: S.Symbol("x%d" % i) for i in inds}
    tens = V.combine(x, E)
    fs = list(
        dict.fromkeys(
            S.expand(h) for h in P.sparse_column(P.linearized(tens, tens)).values() if h
        )
    )
    u, v, w = S.symbols("u v w")
    sub = {x[0]: 1, x[95]: 2, x[77]: u - 4, x[82]: v + 2, x[93]: w + 1}
    X, Y, Z, D = x[19], x[45], x[52], x[62]
    vars = (x[124], X, Y, Z, D, u, v, w)
    G = S.groebner([h.subs(sub) for h in fs], *vars, order="lex", domain=S.QQ)
    eq = [
        x[124],
        3 * (X - 3) + u - 3 * v - w,
        Y + 1 - w,
        3 * (Z + 4) - 2 * u + 3 * v + 2 * w,
        D + 3 - u + w,
        u * u - 9 * w * w,
        3 * u * v + 14 * w * w,
        u * w - 2 * w * w,
        3 * v * v - 8 * w * w,
        3 * v * w + 2 * w * w,
        w**3,
    ]
    assert G == S.groebner(eq, *vars, order="lex", domain=S.QQ)
    leads = [pol.LM(order="lex").exponents for pol in G.polys]
    exps = [
        tuple(a if j == i else 0 for j in range(8))
        for i, a in enumerate([1] * 5 + [2, 2, 3])
    ]
    assert all(m in leads for m in exps)
    assert sum(g.total_degree() == 1 for g in G.polys) == 5
    assert len(leads) == 11
    assert G.reduce(w * w)[1] == w * w
    gram = S.Matrix([[27, -14, 6], [-14, 8, -2], [6, -2, 3]])
    assert gram.rank() == 2
    for i, t in enumerate((u, v, w)):
        for j, h in enumerate((u, v, w)):
            assert G.reduce(3 * t * h - gram[i, j] * w * w)[1] == 0
    return dict(
        number_fixed_equations=len(fs),
        fixed_equation_rank=S.Matrix(
            [
                [p.coeff_monomial(x[i] * x[j]) for i in inds for j in inds if i <= j]
                for p in map(lambda h: S.Poly(h, *x.values()), fs)
            ]
        ).rank(),
        basis=[str(g) for g in G],
        standard=["1", "u", "v", "w", "w**2"],
        gram_times_three=gram.tolist(),
        gram_rank=2,
    )


def evaluate(tensor, lie):
    chart = S.symbols("a b c d e")
    a, b, c, d, e = chart
    M = T.GEO.chart_matrix(tensor, chart)
    assert S.expand(M[0, 1] - a * a * (a * c - b * b)) == 0
    assert S.expand(M[0, 2] - 2 * a * b * (a * c - b * b)) == 0
    assert S.expand(M[1, 2] - b * b * (a * c - b * b)) == 0
    point = [2, 3, 5, 7, 11]
    val = dict(zip(chart, point))
    q = M.subs(val)
    assert q.rank() == 4

    def poly(f):
        return sum(
            S.Rational(str(k)) * S.prod(x**n for x, n in zip(chart, m[:5]))
            for m, k in f.items()
        )

    linear = [
        S.Matrix([poly(f) for f in lie[i][:5]]).jacobian(chart)
        for i in T.CAP.C.K.LINEAR_LIE_INDICES
    ]

    def upper(m):
        return S.Matrix([m[i, j] for i, j in combinations(range(5), 2)])

    J = S.Matrix.hstack(
        *[upper(L * q + q * L.T) for L in linear], upper(M).jacobian(chart).subs(val)
    )
    rows = [0, 1, 2, 3, 5, 6, 7, 8, 9]
    assert J.rank() == 9 and J.extract(rows, list(range(9))).det() == 431438561280
    for R in (T.CAP.normal(0, 0, 0, 0, 1), T.CAP.normal(0, 1, 1, 0, 0)):
        assert R[0, 2] ** 2 - 4 * R[0, 1] * R[1, 2] == 1
    return dict(
        evaluation=list(map(str, upper(M))),
        point=point,
        rank=4,
        differential=J.tolist(),
        minor_rows=rows,
        minor_columns=list(range(9)),
        minor=431438561280,
    )


def compute():
    E, _, _, lie = T.B.O.G.C.C.chart_model()
    row = B.ratrow({0: 1, 19: 3, 45: -1, 52: -4, 62: -3, 77: -4, 82: 2, 93: 1, 95: 2})
    weights = F.characters()
    ids = [i for i, (a, b, r) in enumerate(weights) if a == 3 * b and r == 0]
    assert ids == [0, 19, 45, 52, 62, 77, 82, 93, 95, 124]
    assert weights[0] == (3, 1, 0) and weights[124] == (-3, -1, 0)
    tensor, _, _, _, normals, report = B.linear_data(row, E, lie)
    assert report["T_G_H_dimensions"] == [17, 13, 14]
    assert len(normals) == 3 and all(set(v) <= set(ids) for v in normals)
    assert set(row) <= set(ids)
    return json.loads(
        json.dumps(
            dict(
                point=B.O.G.encode(row),
                full=report,
                fixed_indices=ids,
                slice=slice_algebra(E, ids),
                constant=evaluate(tensor, lie),
            ),
            default=str,
        )
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    assert __debug__
    out = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert out == json.loads(CERTIFICATE.read_text())
    print("PASS: rank-four 14-dimensional component, length 5, discriminant zero")
