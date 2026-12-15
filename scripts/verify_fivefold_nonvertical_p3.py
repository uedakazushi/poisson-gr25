#!/usr/bin/env python3
"""A maximal torus degeneration, vertical slice and orbit test along P3."""

from argparse import ArgumentParser
import json
import flint
import sympy as S
import verify_intrinsic_orbit_action as action
from verify_fivefold_omega8_p3 import (
    curve, field, stabilizers, E, F, L, P, Q, V, lie, pfaffian, ranks
)
from verify_fivefold_omega8_tori import OMEGA, exact_pullback
from verify_fivefold_qstar_open_fourteen import matrix_from_lie

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_nonvertical_p3.json")
N, X, Y = (matrix_from_lie({i: 1}) for i in (0, 10, 11))


def family(a, d, p, h, j):
    return {
        44: (d-a)/2, 49: (a-d)/2, 81: (a-d)/2, 92: -a,
        74: -(3*a+d)/2, 112: -(3*a+d)/2, 51: p, 53: -p,
        83: 2*p, 94: -p, 101: 3*p-h, 50: j,
    }


def encode(m):
    return {str(i): str(v) for i, v in sorted(m.items()) if v}


def tensor(params):
    return V.combine(family(*params), E)


def pf(v):
    return {(j, m): p for j in (3, 4) for m, p in pfaffian(v, 0, 1, 2, j).items()}


def transport():
    g = S.Matrix([
        [-448, 320, 0, 21, 21],
        [-896, 256, 0, 0, -42],
        [1568, 1808, 672, 0, -S.Rational(189, 2)],
        [-7168, -4096, 0, 0, 672],
        [-3584, 5632, 0, -336, -336],
    ]) / 672
    co = curve()
    pi = V.combine({j: b for j, b in enumerate(co) if b}, E)
    beta = P.wedge(*(field(w) for w in stabilizers(pi)))
    span = L.Span()
    for i, v in enumerate(E):
        span.add(P.sparse_column(v), i)
    results = []
    for v, params in [
        (pi, (-48, 240, F(-2, 3), F(-8, 3), F(-63, 4))),
        (beta, (0, 0, F(-7, 8), 0, F(-3, 2))),
    ]:
        z, e = span.solve({k: w(2) for k, w in P.sparse_column(v).items() if w(2)})
        assert not z
        pulled = exact_pullback(g, e)
        assert pulled == {i: c for i, c in family(*map(lambda u: S.Rational(str(u)), params)).items() if c}
        results.append(encode(pulled))
    pencil = P.badd(pi, beta)
    derivs = [P.lie_derivative(z, pencil) for z in lie] + [pencil, beta]
    derivs.append([{m: p.derivative(0) for m, p in col.items()} for col in pencil])
    constants = [{k: c(2) for k, c in P.sparse_column(z).items() if not any(k[1]) and c(2)}
                 for z in derivs]
    ev = ranks(constants)
    assert ev["rank"] == 10
    return dict(evaluation=ev, frame=[[str(t) for t in row] for row in g.tolist()], moved=results)


def degeneration():
    a, b, d, u, j, t = S.symbols("a b d u j t")
    c = b - (a+d)/2
    z = {77: a+b-c, 82: -a+b+c, 52: -a+b-c, 95: a+b+c,
         45: b, 93: -b, 19: c+d, 62: -c}
    w = {i: t*r for i, r in z.items()}
    w[19] += j*t**2/u
    g = S.eye(5) + (N + u*X)/t
    assert g.det() == 1 and g.T*OMEGA*g == OMEGA
    pulled = action.pullback(5, g, w)
    diff = family(a, d, u*b, u*d, j)
    for i, r in w.items():
        diff[i] = diff.get(i, 0) + r
    diff[44] += t*j/u
    diff[53] -= t*j
    assert all(S.cancel(pulled.get(i, 0)-diff.get(i, 0)) == 0 for i in set(diff) | set(pulled))
    return encode(pulled)


def sample_checks():
    col = P.sparse_column
    p = list(map(F, [-48, 240, F(-2, 3), F(-8, 3), F(-63, 4)]))
    v = tensor(p)
    D = [col(P.linearized(v, z)) for z in E]
    J = L.Span()
    for i, z in enumerate(D):
        J.add(z, i)
    assert not pf(v)
    pv = []
    for rel in J.relations:
        n = V.combine(rel, E)
        f = pf(P.badd(v, n))
        L.accumulate(f, pf(n), F(-1))
        pv.append(f)
    C = [col(P.lie_derivative(z, v)) for z in lie]
    B = [tensor([F(int(i == k)) for i in range(5)]) for k in range(5)]
    sub = [B[0], B[1], P.badd(B[2], B[3], 4), B[4]]
    vertical = C + list(map(col, sub))
    full = C + list(map(col, B))
    lifted = [lie[0], lie[10], field([0]*12 + [5, 5, 1])]
    span = L.Span()
    for i, z in enumerate(B):
        span.add(col(z), i)
    wedges = []
    for j, z in enumerate(lifted):
        for w in lifted[:j]:
            rem, coeff = span.solve(col(P.wedge(w, z)))
            assert not rem
            wedges.append(encode(coeff))
    checks = dict(jacobi=ranks(D), vertical_normal=ranks(pv), G=ranks(C),
                  vertical=ranks(vertical), full=ranks(full))
    assert [i["rank"] for i in checks.values()] == [110, 2, 12, 14, 15]
    return dict(ranks=checks, wedges=wedges)


def orbits():
    a, p, j, q = S.symbols("a p j q")
    w = family(a, S.Integer(1), p, S.Integer(1), j)
    v = S.SparseMatrix(126, 1, {(i, 0): b for i, b in w.items()})
    A = S.Matrix.hstack(*[
        action.lie_action(5, matrix_from_lie({i: 1}))*v for i in range(15)
    ])
    assert A[:, 0] == A[:, 10] == S.zeros(126, 1)
    assert A[:, 14] + 5*A[:, 12] + 5*A[:, 13] == S.zeros(126, 1)
    active = list(range(1, 10)) + [11, 12, 13]
    pairs = [
        (1, 55, 119), (2, 116, 118), (4, 19, 62), (6, 12, 38), (7, 10, 13),
        (8, 42, 47), (3, 115, 122), (5, 37, 46), (9, 39, 48), (11, 103, 103),
        (12, 51, 101), (13, 44, 74),
    ]
    report = []
    for i, k, l in pairs:
        active.remove(i)
        assert all(A[r, c] == 0 for r in (k, l) for c in active)
        f, g = A[k, i], A[l, i]
        if i in (3, 5, 9):
            x, y = {3: (-S.Rational(1, 2), S.Rational(1, 4)),
                    5: (S.Rational(1, 2), S.Rational(1, 4)), 9: (0, 0)}[i]
            assert not any(A[:, i].subs({a: x, p: y}))
            assert S.Matrix([f, g]).jacobian([a, p]).det() != 0
        else:
            assert S.groebner([f, g], a, p, j).contains(S.Integer(1))
        report.append([i, k, l, str(f), str(g)])
    moved = action.pullback(5, S.eye(5) + q*Y, w)
    assert S.expand(moved[83]-2*moved[51]) == 2*q
    return report


def compute():
    ctx = flint.fmpq_mpoly_ctx.get(("a", "d", "p", "h", "j"))
    args = ctx.gens()
    a, d, p, h, j = args
    v = tensor(args)
    assert not P.sparse_column(P.linearized(v, v))
    f = 2*d*(4*p-h)
    assert pf(v) == {(3, (1, 0, 2, 0, 0, 0)): f, (3, (0, 2, 1, 0, 0, 0)): -f}
    return dict(pfaffian_factor=str(f), degeneration=degeneration(),
                samples=sample_checks(), pivots=orbits(), transport=transport())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print("PASS: P3 lies only in Z1, with a five-dimensional linear family and exact orbit test.")
