#!/usr/bin/env python3
"""Cubic C9 off the two incidence divisors: local equations and intrinsic moduli.

Rebuild the intrinsic Jacobi quadrics. Work over Q[a,1/(a^2+2)] and
certify every rank lower bound by two minors with relatively prime
numerators. Recover the parameter over the fraction field. At the second
divisor also compute the exact jets of the closed transverse slice.
"""

from argparse import ArgumentParser
from pathlib import Path
import json

import sympy as S
from sympy.polys.matrices import DomainMatrix
import verify_fourfold_cubic_nine_orbits as O

from flint import fmpq_mat, fmpq_mpoly_ctx
from itertools import combinations_with_replacement
import verify_fourfold_intersection_thickness as U
import verify_fourfold_ten_boundary as D

R, F = O.R, O.F
CERTIFICATE = (
    Path(__file__).resolve().parents[1]
    / "certificates/fourfold_cubic_nine_local_moduli.json"
)
a = S.Symbol("a")
K = S.QQ.frac_field(a)
T = K.poly_ring(*S.symbols("x y z"))
x, y, z = T.gens
CUT = [0, 2, 5, 7, 9, 10, 17, 22, 42]
FREE = {16: x, 40: y, 38: z}
V2 = [x * x, x * y, y * y, z]
V3 = [x * z, y * z, x**3, x * x * y, x * y * y, y**3]
V4 = [
    x**4,
    x**3 * y,
    x * x * y**2,
    x * y**3,
    y**4,
    x**2 * z,
    x * y * z,
    y**2 * z,
    z * z,
]


def model():
    basis, span, fields = F.model()
    actions = R.euler_actions(basis, span, fields)
    rows = [
        {ij: R.rational(v) for ij, v in eq.items()}
        for eq in O.L.reduced_rows(F.coefficient_equations(basis))
    ]
    assert len(basis) == 56 and len(rows) == 128
    weights = []
    for i, b in enumerate(basis):
        assert set(actions[6][i]) <= {i}
        wt = R.V.degree(b) + 2 - actions[6][i].get(i, 0)
        assert wt % 2 == 0
        weights.append(int(wt // 2))
    assert [weights[i] for i in FREE] == [1, 1, 2]
    assert min(weights[i] for i in range(56) if i not in CUT) == 0
    assert max(weights) == 5
    row_weights = []
    for eq in rows:
        (wt,) = {weights[i] + weights[j] for i, j in eq}
        row_weights.append(wt)
    u, w, b = S.symbols("u w b")
    family = R.cubic(u, a, w, b)
    assert not any(R.Z.G7.equations_in_coordinates(rows, family))
    assert all(weights[i] == (-1 if i in [10, 42] else 0) for i in family)
    directions = [O.action(family, actions[j]) for j in [0, 1, 2, 4]] + [family]
    directions.extend(
        [{i: S.diff(c, t) for i, c in family.items()} for t in [u, a, w, b]]
    )
    frame = S.Matrix([[q.get(i, 0) for q in directions] for i in CUT])
    assert frame.det() == -S.Rational(3, 2)

    point = R.cubic(0, a, 1, 0)
    M = S.zeros(128, 56)
    for k, eq in enumerate(rows):
        for (i, j), c in eq.items():
            M[k, i] += c * point.get(j, 0)
            M[k, j] += c * point.get(i, 0)
    return rows, weights, row_weights, point, M, actions


def eliminate():
    rows, weights, row_weights, point, M, actions = model()
    coords = [T.convert(point.get(i, 0)) for i in range(56)]
    for i, c in FREE.items():
        coords[i] = c

    def evaluate(j):
        return sum(
            (T.convert(c) * coords[i] * coords[k] for (i, k), c in rows[j].items()),
            T.zero,
        )

    blocks = []
    residual = {}
    for wt in range(6):
        cols = [
            i
            for i, v in enumerate(weights)
            if v == wt and i not in CUT and i not in FREE
        ]
        all_rows = [j for j, v in enumerate(row_weights) if v == wt]
        selected = [all_rows[k] for k in M[all_rows, cols].T.subs(a, 0).rref()[1]]
        assert len(cols) == len(selected)
        E = M[selected, cols]
        data = dict(weight=wt, cols=cols, rows=selected)
        # The weight-five block only serves the implicit function theorem.
        if wt < 5:
            rhs = [evaluate(j) for j in selected]
        if wt in (2, 3):
            old, new = (59, 67) if wt == 2 else (66, 58)
            assert new in all_rows
            i = selected.index(old)
            alt = E.copy()
            alt[i, :] = M[new, cols]
            g, h, _ = S.gcdex(E.det(method="domain-ge"), alt.det(method="domain-ge"), a)
            assert g.is_polynomial(a) and h.is_polynomial(a)
            E[i, :] = g * E[i, :] + h * alt[i, :]
            rhs[i] = T.convert(g) * rhs[i] + T.convert(h) * evaluate(new)
            data.update(replace=old, combination=[[old, g], [new, h]])
        E = E.to_DM().convert_to(K)
        det = K.to_sympy(E.det())
        assert det == [-4, -2160, a**2 + 2, 1, 225, 5][wt]
        data["determinant"] = det
        blocks.append(data)
        if wt == 5:
            break
        for i, line in zip(cols, E.inv().to_list()):
            coords[i] -= sum((b.mul_ground(c) for b, c in zip(rhs, line)), T.zero)
        residual[wt] = {j: t for j in all_rows if (t := evaluate(j))}
    assert [len(t) for t in residual.values()] == [0, 0, 0, 11, 21]
    assert sum(len(d["cols"]) for d in blocks) == 44
    return (
        weights,
        blocks,
        residual,
        crossing(
            actions, [{k: U.Q(str(v)) for k, v in row.items()} for row in rows], weights
        ),
    )


def matrix(polys, monomials):
    data = [[p.get(m.LM, K.zero) for m in monomials] for p in polys]
    assert all(set(p.keys()) <= {m.LM for m in monomials} for p in polys)
    return DomainMatrix(data, (len(data), len(monomials)), K)


def minors(matrix, rank):
    """The sample values choose rows and columns. Determinants stay symbolic."""
    W = matrix.to_Matrix()
    gcd = S.Integer(0)
    witnesses = []
    for j, seed in enumerate([0, 2]):
        D = W.subs(a, seed)
        rows = [(i + j) % D.rows for i in range(D.rows)]
        if rank == 10:
            rows = [(i + j) % 11 + 11 * k for k in (0, 1) for i in range(11)] + list(
                range(22, 26)
            )
        cols = [(i + j) % D.cols for i in range(D.cols)]
        I = [rows[k] for k in D[rows, :].T.rref()[1]]
        J = [cols[k] for k in D[I, cols].rref()[1]]
        assert len(I) == len(J) == rank
        det = S.cancel(W[I, J].det(method="domain-ge"))
        gcd = S.gcd(gcd, det.as_numer_denom()[0])
        witnesses.append(dict(rows=I, columns=J, determinant=det))
    assert gcd and not gcd.has(a)
    return dict(rank=rank, minors=witnesses)


def intrinsic_invariants(B):
    """Take the unordered projective triple at the roots of the binary cubic."""
    H, pivots = B.rref()
    assert tuple(pivots) == (0, 1, 2)
    t, U, b = S.symbols("t U b")
    P, Q, F0 = [
        sum(K.to_sympy(c) * t ** (3 - i) for i, c in enumerate(line[2:]))
        for line in H.to_list()[:3]
    ]
    f = S.together(F0).as_numer_denom()[0]
    g = S.together(t * Q - P).as_numer_denom()[0]
    assert S.degree(f, t) == 3 and S.discriminant(f, t)
    h, i, j, k = S.Poly(S.resultant(f, S.diff(f, t) ** 4 * U - g, t), U).all_coeffs()
    assert h and i
    values = [S.cancel(h * j / i**2), S.cancel(h**2 * k / i**3)]
    gcd = S.Integer(0)
    for deg, value in zip((28, 42), values):
        p, q = value.as_numer_denom()
        assert max(S.degree(p, a), S.degree(q, a)) == deg
        assert S.cancel(value.subs(a, -a) - value) == 0
        gcd = S.gcd(gcd, S.expand(p * q.subs(a, b) - q * p.subs(a, b)))
    assert S.Poly(gcd, a, b).monic().as_expr() == a * a - b * b
    return dict(
        cubic=S.expand(f), quartic=S.expand(g), ratios=values, cross_gcd=a * a - b * b
    )


def crossing(actions, equations, weights):
    """Exact lengths on a transverse slice at Psi(0,1,-1/2,0)."""
    Q = U.Q
    point = {i: c for i, c in U.point(-Q(1, 2)).items() if i not in (10, 42)}
    cut = [0, 2, 5, 7, 9, 10, 17, 42]
    free = [44, 45, 48, 53, 54]
    cols = [j for j in range(56) if j not in cut + free]

    def mat(table, C):
        return fmpq_mat([[row[i] for i in C] for row in table])

    tangent = D.frame(actions, point, [{10: 1}, {42: 1}])
    assert mat(tangent, cut).rank() == fmpq_mat(tangent).rank() == 8
    assert all(not c or weights[j] < 2 for row in tangent for j, c in enumerate(row))
    gamma, _ = U.arc(actions, equations)
    high = max(weights[i] for i in gamma)
    assert high == 2
    limit = {i: c for i, c in gamma.items() if weights[i] == high}
    assert not set(cut).intersection(limit)
    assert sum((k + 1) * limit.get(i, 0) for k, i in enumerate(free)) == Q(5, 8)
    jac = D.jacobian(equations, point)
    M = mat(jac, cols)
    assert M.rank() == fmpq_mat(jac).rank() == 43
    sel = D.pivots(M.transpose())
    inv = fmpq_mat([M.tolist()[i] for i in sel]).inv()
    ctx = fmpq_mpoly_ctx.get(list("abcde"))
    zero = ctx.constant(0)
    X = ctx.gens()

    def mul(A, v):
        return [
            sum((a * v[j] for j, a in enumerate(row) if a), zero) for row in A.tolist()
        ]

    terms = [[zero] * 56 for _ in range(6)]
    for i, g in zip(free, X):
        terms[1][i] = g
    residual = [zero] * 128
    for degree in range(1, 6):
        if degree == 1:
            rhs = mul(mat(jac, free), X)
        else:
            prods = {}
            rhs = []
            for eq in equations:
                result = zero
                for (i, j), c in eq.items():
                    if (i, j) not in prods:
                        prods[i, j] = sum(
                            (
                                terms[k][i] * terms[degree - k][j]
                                for k in range(1, degree)
                            ),
                            zero,
                        )
                    result += c * prods[i, j]
                rhs.append(result)
        correction = mul(inv, [rhs[i] for i in sel])
        for j, c in zip(cols, correction):
            terms[degree][j] = -c
        residual = [r + s - t for r, s, t in zip(residual, rhs, mul(M, correction))]
        if degree == 1:
            assert not any(residual)
    ell = sum((k + 1) * g for k, g in enumerate(X))
    values = []
    for d in range(2, 6):
        mons = [
            m for e in range(d + 1) for m in combinations_with_replacement(range(5), e)
        ]

        def multiples(polys):
            data = []
            for poly in polys:
                coeffs = {D.variable_indices(v): c for v, c in poly.terms()}
                for m in mons:
                    row = {
                        tuple(sorted(m + n)): c
                        for n, c in coeffs.items()
                        if len(m) + len(n) <= d
                    }
                    if not row:
                        break
                    data.append([row.get(n, 0) for n in mons])
            return data

        basic = multiples(residual)
        values.append(
            [
                len(mons) - fmpq_mat(basic + multiples(extra)).rank()
                for extra in ([], [ell], [ell**2])
            ]
        )
    assert values == [[14, 8, 13], [26, 12, 20], [37, 12, 23], [48, 12, 23]]
    return dict(
        point="Psi(0,1,-1/2,0)",
        cut=cut,
        free=free,
        pivots=sel,
        limit_tangent={str(i): str(v) for i, v in limit.items()},
        jet_lengths=values,
    )


def compute():
    weights, blocks, residual, special = eliminate()
    cubic = list(residual[3].values())
    quartic = list(residual[4].values())
    B = matrix(cubic, V3)
    Z = DomainMatrix.zeros(B.shape, K).to_dense()
    socle = B.hstack(Z).vstack(
        Z.hstack(B),
        matrix([x * m for m in V2], V3).hstack(matrix([y * m for m in V2], V3)),
    )
    degree4 = matrix(quartic + [x * p for p in cubic] + [y * p for p in cubic], V4)
    return dict(
        ring="Q[a,1/(a^2+2)]",
        point="Psi(0,a,1,0)",
        cut=CUT,
        frame_det="-3/2",
        free=list(FREE),
        weights=weights,
        blocks=blocks,
        weight_three={j: T.to_sympy(t) for j, t in residual[3].items()},
        weight_four_indices=list(residual[4]),
        tests=dict(
            cubic=minors(B, 3),
            mixed=minors(B.extract(range(B.shape[0]), [0, 1]), 2),
            quartic=minors(degree4, 9),
            socle=minors(socle, 10),
        ),
        invariants=intrinsic_invariants(B),
        second_divisor=special,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = O.encode(compute())
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    else:
        assert result == json.loads(CERTIFICATE.read_text()), "certificate mismatch"
    print(
        "PASS: cubic C9 off both divisors; uniform weighted presentation, length 10, type 3, intrinsic recovery of s^2/w. E9 boundary jets 12,23."
    )
