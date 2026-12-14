#!/usr/bin/env python3
"""Recover all coefficients over Q(kappa) in the vertical Omega_8 section.

Pick rows at 2, invert symbolically and retain necessary equations of
weights two and three. Check the residual symmetries on weight one.
"""

from argparse import ArgumentParser
from functools import lru_cache
import json
import flint
import sympy as sp
import verify_fivefold_qstar_positive as Q
from verify_fivefold_qstar_omega18 import pfaffian

P, V, F, L = Q.P, Q.V, Q.F, Q.L
CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_model.json")
ctx = flint.fmpq_mpoly_ctx.get(Q.NAMES)
X = list(ctx.gens())
Z = ctx.constant(0)
E, weights, _, lie = Q.C.C.chart_model()
IDS = [0, 1, 2, 3, 8, 5, 17, 9, 20, 11, 19, 15, 16, 18, 12, 22]
a, c, d, u, v, A, B, n, t, h, s, e, f, q, z, y = (X[i] for i in IDS)
k = X[28]
one = ctx.constant(1)
constant = {125: one, 103: -k, 109: one, 122: one}
Q0 = V.combine(constant, E)
gauge = [107, 119, 121]
free = [29, 53, 54, 55, 88, 67, 113, 89, 118, 94, 116, 101, 102, 115, 97, 52]
values = [
    a - u + v,
    c + 2 * h + e + n,
    -d - 2 * s - f - t,
    u,
    u - v,
    A + u - v,
    B,
    -n,
    t,
    e + h,
    s,
    e,
    f,
    q,
    2 * f - s - t - z,
    y,
]


def prescribed():
    return {
        **constant,
        **dict.fromkeys(gauge, Z),
        **dict(zip(free, values, strict=True)),
    }


def vec(u, v, pf=True):
    R = {(0, r): p for r, p in P.sparse_column(P.linearized(u, v)).items()}
    if pf:
        for i in (3, 4):

            def pair(u, v):
                a, b = P.entry, P.mul
                return P.add(
                    P.add(b(a(u, 0, 1), a(v, 2, i)), b(a(u, 0, 2), a(v, 1, i)), -1),
                    b(a(u, 0, i), a(v, 1, 2)),
                )

            R.update({(i, m): p for m, p in P.add(pair(u, v), pair(v, u)).items()})
    return R


def inv(j, U):
    K = sp.Symbol("y6")
    row = {}
    for l, i in enumerate(U):
        for r, p in vec(Q0, E[i], j <= 2).items():
            if p:
                row.setdefault(r, {})[l] = p
    D = L.Span()
    for r in sorted(row):
        D.add({l: v.subs({28: 2}).leading_coefficient() for l, v in row[r].items()}, r)
    assert len(D) == len(U) == [0, 17, 44, 31, 5][j]
    mat = sp.Matrix(
        [
            [sp.sympify(str(row[r].get(l, 0)), locals={"y6": K}) for l in range(len(U))]
            for r in D.selected
        ]
    )
    M = mat.to_DM()
    num, den = M.inv_den()
    num, den = num.cancel_denom(den)
    assert (mat * num.to_Matrix()).applyfunc(sp.expand) == sp.eye(
        len(U)
    ) * M.domain.to_sympy(den)
    poly = lambda p: flint.fmpq_mpoly(str(p).replace("**", "^"), ctx)
    return (
        D.selected,
        [[poly(p) for p in a] for a in num.to_Matrix().tolist()],
        poly(M.domain.to_sympy(den)),
    )


@lru_cache(maxsize=1)
def model():
    """Return jet equations, 126 Euler numerators and a common denominator."""
    co = prescribed()

    def pos(j):
        return V.combine({i: v for i, v in co.items() if weights[i] == j and v}, E)

    den = [one]
    eq = []
    for j in (1, 2, 3, 4):
        U = [i for i in range(126) if weights[i] == j and i not in co]
        rows, adj, b = inv(j, U)
        d = one
        for i in range(1, j // 2 + 1):
            dd = den[i] * den[j - i]
            d = d * dd // d.gcd(dd)
        # R/d contains all contributions from already assigned coefficients.
        R = {}
        for i in range(1, j // 2 + 1):
            L.accumulate(
                R,
                vec(pos(i), pos(j - i), j < 4),
                (d // (den[i] * den[j - i])) * (F(1, 2) if 2 * i == j else F(1)),
            )
        L.accumulate(R, vec(pos(0), pos(j), j < 4), d)
        sols = {
            i: -sum((t * R.get(row, Z) for row, t in zip(rows, l) if t), Z)
            for i, l in zip(U, adj)
        }
        # Divide out factors common to the new column and its denominator.
        g = b * d
        for p in sols.values():
            g = g.gcd(p)
        d1 = b * d // g
        co = {i: (p * d1 if weights[i] == j else p) for i, p in co.items()}
        co.update({i: p // g for i, p in sols.items()})
        den.append(d1)
        if j < 4:
            R = {r: p * d1 for r, p in R.items()}
            L.accumulate(R, vec(pos(0), V.combine({i: co[i] for i in U}, E)), d)
            assert not any(R.get(r) for r in rows)
            factors = (d1 * d).factor()[1]
            for p in R.values():
                if not p:
                    continue
                for b1, _ in factors:
                    while not p % b1:
                        p = p // b1
                p = p / p.leading_coefficient()
                if p not in eq:
                    eq.append(p)
        assert len(eq) == [0, 0, 10, 168, 168][j]
    d = one
    for dd in den:
        d = d * dd // d.gcd(dd)
    nums = [co.get(i, Z) * (d // den[weights[i]]) for i in range(126)]
    assert d.subs({28: 2}) and all(nums[i] == p * d for i, p in prescribed().items())
    return eq, nums, d


def mirror(q):
    Pm = [2, 1, 0, 4, 3, 5]
    out = []
    for i, j in P.pairs:
        d = {}
        for m, c in P.entry(q, Pm[i], Pm[j]).items():
            d[tuple(m[z] for z in Pm)] = (-1) ** (
                1 + (i >= 3) + (j >= 3) + m[3] + m[4]
            ) * c
        out.append(d)
    return out


def diagonal(T, l):
    # Character l for the residual cube root, including the scalar.
    wt = [2, 1, 0, 0, 2, 0]
    return [
        {
            m: b
            for m, b in comp.items()
            if (1 + wt[i] + wt[j] - sum(w * r for w, r in zip(wt, m, strict=True))) % 3
            == l
        }
        for (i, j), comp in zip(P.pairs, T, strict=True)
    ]


def check_actions(nums, den):
    assert not vec(Q0, Q0)
    assert {ij: P.entry(Q0, *ij) for ij in P.pairs if P.entry(Q0, *ij)} == {
        (0, 2): {P.Z: 1},
        (0, 3): {P.Z: 1},
        (2, 4): {P.Z: 1},
        (3, 4): {P.Z: k},
    }
    D = L.Span()
    for i, T in enumerate(E):
        assert D.add(P.sparse_column(T), i)[0]
        assert all(sum(m) == weights[i] for comp in T for m in comp)

    def euler(T):
        r = P.sparse_column(T)
        lift = {}
        for row, (p, b) in sorted(D.pivots.items()):
            l = r.get(row, Z)
            if l:
                L.accumulate(r, p, -l)
                L.accumulate(lift, b, l)
        assert not r
        return lift

    orbit = [P.lie_derivative(lie[i], Q0) for i in [5, 6, 7]]
    cols = [euler(T) for T in orbit]
    assert [[o.get(i, Z) for i in gauge] for o in cols] == [
        [0, 0, 1],
        [0, 1, 0],
        [-1, 0, 0],
    ]
    first = {i: p // den for i, p in enumerate(nums) if weights[i] == 1 and p}
    assert all(p * den == nums[i] for i, p in first.items())
    U = V.combine(first, E)
    assert mirror(Q0) == Q0 == diagonal(Q0, 0)
    w = X.copy()
    w[0] = a + (k - 2) * (u - v)
    for i, j in [(1, 2), (3, 8), (5, 17), (9, 20), (11, 19), (15, 16), (18, 12)]:
        w[i], w[j] = w[j], w[i]
    assert P.badd(mirror(U), orbit[1], u - v) == V.combine(
        {i: p.compose(*w) for i, p in first.items()}, E
    )
    for l, indices in enumerate(
        [[2, 20, 19, 16, 12], [1, 9, 11, 15, 18], [0, 3, 8, 5, 17]]
    ):
        w = [x if i in indices or i == 28 else Z for i, x in enumerate(X)]
        assert diagonal(U, l) == V.combine(
            {i: p.compose(*w) for i, p in first.items()}, E
        )


def compute():
    eq, nums, den = model()
    check_actions(nums, den)
    assert 2 * (k - 1) * (n * s - h * t) == 3 * (k - 1) * eq[1] - 3 * eq[4] - 6 * eq[9]
    assert eq[0] == v * q and eq[2] == u * z and eq[5] == c * q and eq[8] == d * z
    return dict(
        free=free,
        prescribed=list(map(str, values)),
        gauge=gauge,
        pivot_counts=[17, 44, 31, 5],
        jet_counts=[10, 158],
        denominator=str(den),
        jet_sha256=Q.digest_polynomials(eq),
        tensor_sha256=Q.digest_polynomials(nums),
        symmetry=["mirror", "diagonal of order 3"],
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: generic Omega_8 recovery, vertical jets and residual symmetries")
