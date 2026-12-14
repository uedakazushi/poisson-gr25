#!/usr/bin/env python3
"""Full local isomorphism of the two H-orbits at the cubic C9/E9 crossing.

Rebuild all 128 Jacobi quadrics.  Five ordinary orders suffice here because
the calculation needs only t and b coefficients of small weight, and the
closed t=b=0 slice in weights up to five.  The passage to all orders uses
flatness, the smooth E branch and the grading, as proved in the paper.
"""

from argparse import ArgumentParser
from pathlib import Path
import json

from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx
import sympy as S

import verify_fourfold_cubic_nine_local_moduli as M

CERTIFICATE = (
    Path(__file__).resolve().parents[1] / "certificates/fourfold_nine_e_local_iso.json"
)
CUT = [0, 2, 5, 7, 9, 10, 22, 42]
FREE = [45, 16, 40, 38, 48]
COLS = [i for i in range(56) if i not in CUT + FREE]
CTX = fmpq_mpoly_ctx.get(list("txyzvb"))
ZERO = CTX.constant(0)
t, x, y, z, v, b = CTX.gens()


def slice_frame(actions):
    parameter = S.Symbol("b")
    point = M.R.cubic(0, 1, -S.Rational(1, 2), parameter)
    directions = [M.O.action(point, actions[j]) for j in [0, 1, 2, 4, 5, 6]]
    directions.extend([point, {42: 1}])
    block = S.Matrix([[q.get(j, 0) for j in CUT] for q in directions])
    assert block.det() == S.Rational(9, 4)
    return {i: fmpq(str(S.sympify(c).subs(parameter, 0))) for i, c in point.items()}


def residuals(rows, point, weights, row_weights):
    jac = M.D.jacobian(rows, point)
    image = fmpq_mat([[row[j] for j in COLS] for row in jac])
    assert image.rank() == fmpq_mat(jac).rank() == 43
    pivots = M.D.pivots(image.transpose())
    minor = fmpq_mat([image.tolist()[i] for i in pivots])
    inverse = minor.inv().tolist()
    # Replacing point[42] by b adds only blocks one weight above the diagonal.
    for j in pivots:
        for i, k in rows[j]:
            if i == 42 or k == 42:
                assert weights[k if i == 42 else i] == row_weights[j] + 1
    linear = [{i: c for i, c in enumerate(row) if c} for row in jac]
    terms = [[ZERO] * 56 for _ in range(6)]
    for i, g in zip(FREE + [42], CTX.gens()):
        terms[1][i] = g
    residual = [ZERO] * 128
    for degree in range(1, 6):
        products = {}
        rhs = []
        for j, eq in enumerate(rows):
            value = sum((terms[degree][i] * c for i, c in linear[j].items()), ZERO)
            for (i, k), c in eq.items():
                if (i, k) not in products:
                    products[i, k] = sum(
                        (terms[d][i] * terms[degree - d][k] for d in range(1, degree)),
                        ZERO,
                    )
                value += products[i, k] * c
            rhs.append(value)
        for i, line in zip(COLS, inverse):
            terms[degree][i] = -sum(
                (c * rhs[j] for j, c in zip(pivots, line) if c), ZERO
            )
        for j, row in enumerate(linear):
            residual[j] += rhs[j] + sum(
                (terms[degree][i] * c for i, c in row.items() if i in COLS), ZERO
            )
        assert not any(residual[i] for i in pivots)
        if degree == 1:
            assert not any(residual)
    for j, g in enumerate(residual):
        for e, c in g.terms():
            assert e[1] + e[2] + 2 * (e[3] + e[4]) - e[5] == row_weights[j]
    return residual, dict(pivots=pivots, determinant=str(minor.det()))


def weight_two(rows, weights, row_weights, pivots):
    """At b=0 eliminate at once over Q(t) through weight two."""
    a = S.Symbol("t")
    point = M.R.cubic(0, 1, 2 * a - S.Rational(1, 2), 0)
    field = S.QQ.frac_field(a)
    ring = field.poly_ring(*S.symbols("x y z v"))
    coords = [ring.convert(point.get(i, 0)) for i in range(56)]
    for i, c in zip(FREE[1:], ring.gens):
        coords[i] = c
    jac = S.Matrix(M.D.jacobian(rows, point))

    def evaluate(j):
        return sum(
            (ring.convert(c) * coords[i] * coords[k] for (i, k), c in rows[j].items()),
            ring.zero,
        )

    assert all(not evaluate(j) for j, w in enumerate(row_weights) if w == 0)
    dets = {}
    for m in [1, 2]:
        js = [i for i in COLS if weights[i] == m]
        sel = [i for i in pivots if row_weights[i] == m]
        H = jac[sel, js].to_DM().convert_to(field)
        det = S.factor(field.to_sympy(H.det()))
        assert det.subs(a, 0)
        dets[str(m)] = str(det)
        rhs = [evaluate(j) for j in sel]
        for i, line in zip(js, H.inv().to_list()):
            coords[i] = -sum(
                (g.mul_ground(c) for c, g in zip(line, rhs) if c), ring.zero
            )
        rem = {j: p for j, w in enumerate(row_weights) if w == m and (p := evaluate(j))}
        if m == 1:
            assert not rem
    assert list(rem) == [73, 96, 104, 107, 114]
    p = rem[73]
    v_power = (0, 0, 0, 1)
    c = p[v_power]
    assert c == field.convert(8 * a / (26 * a + 1))
    for g in rem.values():
        assert g.mul_ground(c) == p.mul_ground(g.get(v_power, field.zero))
        assert all(field.to_sympy(k).subs(a, 0) == 0 for k in g.values())
    return dict(
        determinants=dets,
        rows=list(rem),
        coefficient_of_v="8*t/(26*t+1)",
        V=str(S.cancel(ring.to_sympy(p) / a)),
    )


def piece(poly, t_degree=0, b_degree=0):
    return CTX.from_dict(
        {
            (0,) + e[1:5] + (0,): c
            for e, c in poly.terms()
            if e[0] == t_degree and e[5] == b_degree
        }
    )


def rank(polys, weight):
    monomials = [
        (0, i, weight - i - 2 * (j + k), j, k, 0)
        for j in range(weight // 2 + 1)
        for k in range(weight // 2 - j + 1)
        for i in range(weight - 2 * (j + k) + 1)
    ]
    assert all(e in monomials for p in polys for e, c in p.terms())
    matrix = fmpq_mat([[p[m] for m in monomials] for p in polys])
    return [matrix.rank(), len(monomials)]


def first_divisor(rows):
    """Embedding dimensions on all six H-orbits with w=0."""
    result = []
    for orbit, parameters in [
        (1, (1, 1, 0, -4)),
        (2, (0, 1, 0, 0)),
        (5, (1, 0, 0, 1)),
        (6, (1, 0, 0, 0)),
        (7, (0, 0, 0, 1)),
        (8, (0, 0, 0, 0)),
    ]:
        point = {i: fmpq(str(c)) for i, c in M.R.cubic(*parameters).items()}
        assert all(
            not sum(c * point.get(i, 0) * point.get(j, 0) for (i, j), c in row.items())
            for row in rows
        )
        jac = fmpq_mat(M.D.jacobian(rows, point))
        result.append(
            dict(
                orbit=orbit,
                parameters=list(parameters),
                embedding_dimension=56 - jac.rank(),
            )
        )
    assert [r["embedding_dimension"] for r in result] == [14, 18, 17, 20, 17, 23]
    return result


def compute():
    equations, weights, row_weights, _, _, actions = M.model()
    assert [weights[i] for i in FREE + [42]] == [0, 1, 1, 2, 2, -1]
    point = slice_frame(actions)
    rows = [{ij: fmpq(str(c)) for ij, c in row.items()} for row in equations]
    res, minor = residuals(rows, point, weights, row_weights)
    by_weight = {
        w: {i: piece(g) for i, g in enumerate(res) if row_weights[i] == w and piece(g)}
        for w in range(2, 6)
    }
    assert not by_weight[2] and row_weights[73] == 2
    V = piece(res[73], t_degree=1)
    G = piece(res[73], b_degree=1)
    assert V == 8 * v + 2 * z + fmpq(133, 16) * x * x + fmpq(81, 2) * x * y + 40 * y * y
    tangent, _ = M.U.arc(actions, rows)
    limit = {i: c for i, c in tangent.items() if weights[i] == 2}
    assert max(weights[i] for i in tangent) == 2 and not set(CUT).intersection(limit)
    assert limit[48] == fmpq(3, 8) and limit[38] == -fmpq(1, 2)
    assert 8 * limit[48] + 2 * limit[38] == 2
    B3 = list(by_weight[3].values())
    B4 = list(by_weight[4].values()) + [f * g for f in B3 for g in (x, y)]
    B5 = (
        list(by_weight[5].values())
        + [f * g for f in B4 for g in (x, y)]
        + [f * g for f in B3 for g in (z, v)]
    )
    # Mixed columns are invertible, so the embedded generator has order three.
    mixed = [next(g.terms())[0] for g in (x * z, y * z, x * v, y * v)]
    assert fmpq_mat([[p[e] for e in mixed] for p in B3]).rank() == 4
    cubic = 14205 * x**3 + 74984 * x * x * y + 125088 * x * y * y + 66816 * y**3
    assert rank(B3 + [(5 * x + 6 * y) * V, 36 * y * V - cubic], 3) == [4, 8]
    correction = G + fmpq(47, 20) * y * V
    ranks = {
        "B3": rank(B3, 3),
        "B3_plus_yV": rank(B3 + [y * V], 3),
        "B3_plus_corrected": rank(B3 + [correction], 3),
        "B4": rank(B4, 4),
        "B5": rank(B5, 5),
    }
    assert list(ranks.values()) == [[4, 8], [5, 8], [4, 8], [13, 14], [20, 20]]
    return dict(
        point="Psi(0,1,-1/2,b)",
        cut=CUT,
        free=FREE,
        frame_determinant="9/4",
        minor=minor,
        weight_two=weight_two(equations, weights, row_weights, minor["pivots"]),
        residual_row=73,
        V_at_t_zero=str(V),
        G_at_t_zero=str(G),
        E_tangent={"v": "3/8", "z": "-1/2", "V": "2"},
        correction="G + (47/20)*y*V",
        first_divisor=first_divisor(rows),
        rows={str(w): [i for i in equiv] for w, equiv in by_weight.items()},
        cubic_relations={str(i): str(p) for i, p in by_weight[3].items()},
        ranks_and_columns=ranks,
        embedded=dict(
            mixed_rank=4, annihilator="5*x+6*y", theta="y*V", residue_36theta=str(cubic)
        ),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    else:
        assert result == json.loads(CERTIFICATE.read_text()), "certificate mismatch"
    print(
        "PASS: cubic C9/E9, two H-orbits, coefficient 47/20, weighted ranks 4,5,4,13,20. First divisor: 14,18,17,20,17,23."
    )
