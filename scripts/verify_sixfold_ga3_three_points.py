#!/usr/bin/env python3
"""Two full-dimensional components with a rank-one locus of three points."""

from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
from flint import fmpq
import polyvectors as P
import verify_sixfold_q30_completion as C
from verify_sixfold_q30_new_component import rank_lower

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / "certificates/sixfold_ga3_three_points.json"
a, w, h, r, k, A, B, D, L, M, N = S.symbols("a w h r k A B D L M N")
parameters = [a, w, h, r, k, A, B, D, L, M, N]
z = S.symbols("z0:3")
y = S.symbols("y0:3")
coords = [z[0], y[0], z[1], y[1], z[2], y[2]]
tau = (0, 1, -1)
X = S.symbols("x0:6")
F = S.eye(6)
for i in range(3):
    F[2 * i, 2 * i + 1] = tau[i]
Span = C.L.Span


def model(second):
    p, t = (0, k) if second else (k, 0)
    u = 2 * a - (w * p + h * r) / (2 * a)
    v = 2 * a + (w * p - h * r) / (2 * a)
    if second:
        H00 = (
            a * w * A / (h * t)
            + (h * r - 4 * a**2) * B / (2 * h * t)
            + (4 * a**2 + h * r) * D / (2 * h**2)
        )
        H01 = 2 * a**2 * A / (4 * a**2 - h * r)
        H10 = A
    else:
        H00, H01, H10 = A, a * B / w, v * B / w
    R = S.Matrix([[H00, H01, a * D / h], [H10, B, 0], [(4 * a - v) * D / h, 0, D]])
    linear = S.Matrix(
        [
            [u * z[0] + p * z[1] + r * z[2], a * z[1], a * z[2]],
            [v * z[1], -h * t * z[0] / a + w * z[1] + t * z[2], 0],
            [(4 * a - v) * z[2], 0, h * z[2]],
        ]
    )
    U = S.zeros(6)
    for i in range(3):
        for j in range(3):
            U[2 * i, 2 * j + 1] = linear[i, j] + R[i, j]
    U[1, 3] = L + (v / 2 - a) * z[1]
    U[1, 5] = M + (v / 2 - a) * z[2]
    U[3, 5] = N
    Q = U - U.T
    for i, j, b in P.triples:
        J = sum(
            Q[m, l] * Q[n, o].diff(coords[l])
            for m, n, o in [(i, j, b), (j, b, i), (b, i, j)]
            for l in range(6)
        )
        assert S.cancel(J) == 0
    std = (F * Q * F.T).xreplace(dict(zip(coords, F.inv() * S.Matrix(X))))
    return std


def chart(Y):
    return [
        {m: fmpq(str(c)) for m, c in S.Poly(Y[i, j], *X, domain=S.QQ).terms() if c}
        for i, j in P.pairs
    ]


def certify(second, model_matrix, space, basis):
    vals = [1, 13, 11, 7, 3, 17, 19, 23, 29, 31, 37]
    args = dict(zip(parameters, vals))
    q = chart(model_matrix.subs(args))
    point = C.Bivector.from_chart(q)
    assert not point.bracket(point)
    assert not space.solve(point.column())[0]
    for i, c in enumerate(tau):
        action = P.vectors[P.labels.index((2 + i, 1))]
        term = P.vectors[P.labels.index((2 + i, 0))]
        vf = P.badd(action, term, c)
        assert not any(P.lie_derivative(vf, q))
    deriv = [
        P.sparse_column(chart(model_matrix.diff(p).subs(args))) for p in parameters
    ]
    G = [P.sparse_column(P.lie_derivative(g, q)) for g in P.vectors]

    def rank(rows):
        W = Span()
        for j, y0 in enumerate(rows):
            W.add(y0, j)
        return len(W)

    ranks = [rank(arr) for arr in [deriv, G, G + [point.column()], G + deriv]]
    print("ranks", ranks, flush=True)
    assert ranks == [11, 21, 22, 26]
    det = model_matrix.subs(args).subs(dict.fromkeys(X, 0)).det()
    assert det
    upper = rank_lower(point, basis)
    return dict(
        sample=vals,
        parameters=[str(p) for p in parameters],
        ranks=ranks,
        det_origin=str(det),
        jacobi_minor=upper,
    )


def degeneration():
    """Specialize the second family on the opposite affine cell [X;I_2]."""
    R = S.Rational
    e = S.symbols("e")
    b = R(5, 7)
    rho, bb, zz = S.symbols("rho bb zz")
    d = 2 * b / rho
    f = R(14, 25)
    P0 = S.Matrix([[1, 1, 1], [0, b, 0], [0, 0, (b + d) / f]])
    P1 = S.diag(1, 1, e) * P0
    vals = [-b, 0, d]
    c = rho + 1
    g = b * (rho + 2)
    assert all(
        S.cancel((g - b * c) * x - b - l * (c * x + 1)) == 0 for x, l in zip(tau, vals)
    )
    U = e * P1 * S.diag(*[g - b * c - l * c for l in vals])
    V = P1 * S.diag(*[1 + c * x for x in tau])
    W = c * P1
    T = e * P1 * S.diag(*vals) * P1.inv()
    T = T.applyfunc(S.cancel)
    assert T == S.Matrix([[-b * e, e, f], [0, 0, 0], [0, 0, d * e]])
    a0 = -250 * zz * e / (7 * rho**2 * (rho + 2))
    U2 = S.factor(U[2, 2] / e**2)
    V2 = S.factor(V[2, 2] / e)
    v0 = 4 - rho**2 + 2 * rho * V2 * e / 175
    point = {
        a: a0,
        h: rho * a0,
        k: 1225 / rho,
        w: -1225 / (rho + 2),
        r: a0 * (4 - 2 * v0) / rho,
        A: (rho - 2) * bb / e,
        B: bb / e,
        D: 175 / (U2 * V2 * e**3),
        L: 0,
        M: 0,
        N: 0,
    }
    order = [0, 2, 4, 1, 3, 5]
    standard = model(True)
    adapted = F.inv() * standard * F.inv().T
    adapted = adapted[order, order].xreplace(dict(zip(X, F * S.Matrix(coords))))
    Q = adapted.applyfunc(S.cancel).xreplace(point).applyfunc(S.factor)
    H = U.row_join(S.zeros(3)).col_join(W.row_join(V))
    initial = H * Q.xreplace(dict(zip(z, U.inv() * S.Matrix(z)))) * H.T
    origin = dict.fromkeys(z, 0)
    WW = initial[3:, 3:].subs(origin)
    target = S.Matrix([[0, 120050, 75], [-120050, 0, -250], [-75, 250, 0]])
    initial[3:, 3:] = initial[3:, 3:] - WW + target
    # The adjustment amounts to arbitrary L,M,N, since V is invertible.
    transformed = initial.applyfunc(S.cancel)
    lim = transformed.subs(e, 0)
    assert not lim.has(S.zoo, S.nan)
    H0 = S.eye(3).row_join(T.subs(e, 0)).col_join(S.zeros(3).row_join(S.eye(3)))
    limit = H0 * lim * H0.T
    xx = S.Matrix(X)[order, :]
    limit = limit.xreplace(dict(zip(z, (H0.inv() * xx)[:3, :])))
    undo = [order.index(i) for i in range(6)]
    limit = limit[undo, undo].applyfunc(S.cancel)
    q = C.L.QROW.copy()
    C.L.accumulate(q, C.Q.ADDITIONS, 1)
    x0, y0 = 2 * rho * b**2 * bb, (rho + 2) * b**3 * bb
    assert S.factor(x0.subs({rho: R(558, 113), bb: R(5537, 100)})) == 279
    assert S.factor(y0.subs({rho: R(558, 113), bb: R(5537, 100)})) == 140
    q = {i: S.Rational(str(m)) for i, m in q.items()}
    for i, m in [
        (68, 279 - x0),
        (123, y0 - 140),
        (77, 25 * (zz - 5)),
        (24, 14 * (zz - 5)),
    ]:
        q[i] = q.get(i, 0) + m
    Z = S.Matrix(3, 2, X).col_join(S.eye(2))
    vectors = []
    for i, j in P.labels:
        A0 = S.zeros(5)
        A0[i, j] = 1
        if i == j:
            A0[4, 4] = -1
        Y = A0 * Z
        vectors.append((Y[:3, :] - Z[:3, :] * Y[3:, :]).reshape(6, 1))
    expected = S.zeros(6)
    for n, m in q.items():
        i, j = P.gpairs[n]
        expected += m * (vectors[i] * vectors[j].T - vectors[j] * vectors[i].T)
    assert (limit - expected).applyfunc(S.cancel) == S.zeros(6), (
        limit - expected
    ).applyfunc(S.factor)
    return dict(
        limit_upper_triangle=[str(limit[i, j]) for i, j in P.pairs],
        regular_at_zero=True,
    )


def compute():
    space = Span()
    for i, v in enumerate(P.B):
        space.add(P.sparse_column(v), i)
    assert len(space) == 252
    basis = [C.Bivector.from_chart(v) for v in P.B]
    models = []
    for second in (False, True):
        matrix = model(second)
        # Clearing the parameter denominators, verify every chart coefficient globally.
        denom = a * h * h * w * k * (4 * a * a - h * r)
        rows = {}
        for j, (l, m) in enumerate(P.pairs):
            for mon, c in S.Poly(
                S.cancel(denom * matrix[l, m]), *parameters, domain=S.QQ.poly_ring(*X)
            ).terms():
                for word, v in S.Poly(c, *X, domain=S.QQ).terms():
                    if v:
                        rows.setdefault(mon, {})[j, word] = fmpq(str(v))
        for y0 in rows.values():
            assert not space.solve(y0)[0]
        record = certify(second, matrix, space, basis)
        record["global_columns"] = len(rows)
        models.append(record)
    return dict(
        q30=degeneration(),
        models=models,
        root_lines=list(tau),
        field="QQ, rank lower bounds modulo 65521",
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write-certificate", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print(
        "PASS: two distinct 26-dimensional families with three isolated rank-one points"
    )
