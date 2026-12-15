#!/usr/bin/env python3
"""Cauchy projection, Heisenberg character tensors and cyclic lift fibers."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations, combinations_with_replacement as cwr, product
from random import Random
import json
import subprocess

from flint import fmpq_mat, fmpq_poly
import sympy as S

import polyvectors as P
import verify_heisenberg_families as H
import verify_elliptic_component as E

DEST = H.CERTIFICATE.with_name("sixfold_mixed_projection.json")
prime = 65521


def add(*terms):
    a = [{} for _ in P.pairs]
    for q, c in terms:
        a = P.badd(a, q, c)
    return a


def pure(q, s):
    return P.badd(q, H.reflection(q), s)


def independent(basis):
    return P.rank_columns([P.sparse_column(q) for q in basis], keep_certificate=True)[1]


def shift(i, j):
    v = P.vf((i + 1) % 5, (j + 1) % 5)
    return v if i != j else [P.add(t, u, -1) for t, u in zip(v, P.vf(0, 0))]


def cyclic(s):
    # D-invariants and their augmentation subspace for the shift.
    v = []
    aug = []
    weights = []
    for b, (i, j) in zip(P.B, P.gpairs):
        a, c = P.labels[i]
        d, f = P.labels[j]
        if (a + d - c - f) % 5:
            continue
        weights.append(tuple([a, d].count(h) - [c, f].count(h) for h in range(5)))
        y = pure(b, s)
        v.append(y)
        aug.append(P.badd(y, pure(P.wedge(shift(a, c), shift(d, f)), s), -1))
    order = sorted(independent(v), key=lambda i: weights[i])
    I = independent(aug)
    assert len(order) == 26 and len(I) == 20
    return [(weights[i], v[i]) for i in order], [aug[i] for i in I]


def brackets(U, V=None):
    return [
        P.sparse_column(P.linearized(u, v))
        for u, v in (product(U, V) if V else cwr(U, 2))
    ]


def projected(basis, doc):
    labels, lifts, H0, _ = H.invariant_basis()
    ij = list(combinations(range(4), 2))
    B = []
    for i in doc["selected_invariant_basis_indices"]:
        q = E.projective_projection(lifts[i])
        B.append([q[ij.index(k)] if k in ij else {} for k in P.pairs])
    B = [add(*zip(B, c)) for c in zip(*doc["veronese_coordinate_matrix"])]
    pairs, rows = H.jacobi_quadrics(B)
    x = S.symbols("x0:6")
    a, b, c, d, e, f = x
    eq = [
        a * e + b * d - 2 * c * c,
        a * d - b * c - d * f + e * e,
        a * c - b * b + c * f - d * e,
        b * f + c * e - 2 * d * d,
    ]
    assert eq == [
        S.expand(sum(x[pairs[k][0]] * x[pairs[k][1]] * v for k, v in r.items()))
        for r in rows
    ]
    gb = S.groebner(eq + [a, f], x, order="grevlex")
    assert gb.is_zero_dimensional
    T = S.symbols("T")
    for x0 in [Fp, Gp, Tp]:
        vec = [sum(v * T**i for i, v in enumerate(c)) for c in zip(*x0)]
        assert not any(S.expand(g.xreplace(dict(zip(x, vec)))) for g in eq)
    for i, q in enumerate(H.gaussian_curve()):
        assert add((pure(q, 1), 10)) == add(*zip(basis, Gp[i]))
    return [str(g) for g in eq]


def fixed_torus(F, J):
    x = S.symbols("x0:6")
    y = S.symbols("y0:6")
    p, R = H.jacobi_quadrics(F + J)
    pol = [
        S.expand(sum((x + y)[p[k][0]] * (x + y)[p[k][1]] * v for k, v in r.items()))
        for r in R
    ]
    t = S.symbols("t")
    out = []
    for a, b in [(1, t), (0, 1)]:
        u, v = y[0], y[5]
        spec = dict(zip(x, [a, 0, 0, 0, 0, b]))
        actual = [g.xreplace(spec) for g in pol]
        wanted = [
            y[2],
            y[3],
            (u + a) * (v + b),
            y[1] ** 2,
            y[4] ** 2,
            (a - b) * y[1],
            (a + b) * y[4],
            (u + a) * y[1],
            (v - 3 * a) * y[1],
            (u - 3 * a) * y[4],
            (v - a) * y[4],
            y[1] * y[4],
        ]

        def gb(vs):
            return list(S.groebner(vs, *y, t, order="grevlex", domain=S.QQ))

        assert gb(actual) == gb(wanted)
        out.append(list(map(str, gb(wanted))))
    return out


Fp = [[int(i == j) for i in range(6)] for j in range(6)]
Gp = [
    [-1, 0, 0, 0, 0, -1],
    [0, 0, 0, -1, 0, 0],
    [0, -2, 0, 0, 0, 0],
    [0, 0, 0, 0, 2, 0],
    [0, 0, -1, 0, 0, 0],
    [1, 0, 0, 0, 0, -1],
]
Tp = [[1, 0, 1, -1, 2, -3], [0, 1, -1, 2, -3, 5]]


def coefficient_matrix(cols):
    keys = sorted(set().union(*cols))
    return fmpq_mat([[c.get(k, 0) for c in cols] for k in keys])


def obstruction(J, D, F):
    raw = brackets(J + D)
    assert coefficient_matrix(raw).rank() == 163
    M, r = coefficient_matrix(raw + brackets(D, F)).rref()
    assert r == 195
    return [[M[i, j] for j in range(len(raw), M.ncols())] for i in range(163, r)]


def determinant_test(M):
    out = []
    for T, expected in [(Fp, 28), (Gp, 20), (Tp, 0)]:
        B = [
            fmpq_mat(
                [
                    [
                        sum(v * y for v, y in zip(c, row[6 * j : 6 * j + 6]))
                        for j in range(20)
                    ]
                    for row in M
                ]
            )
            for c in T
        ]
        rng = Random(76)
        h = fmpq_poly([])
        dets = []
        for j in range(2):
            q = fmpq_mat([[rng.randrange(5) for _ in M] for i in range(20)])
            C = [q * b for b in B]
            f = fmpq_poly([])
            g = fmpq_poly([1])
            for x in range(20 * (len(T) - 1) + 1):
                z = C[-1]
                for y in reversed(C[:-1]):
                    z = z * x + y
                f = f + g * ((z.det() - f(x)) / g(x))
                g = g * fmpq_poly([-x, 1])
            h = h.gcd(f)
            dets.append(list(map(str, f.coeffs())))
        assert h == fmpq_poly([0, 1]) ** expected
        assert B[-1].rank() == (20 if T == Tp else 0)
        out.append(dict(seed=76, determinants=dets, gcd=str(h)))
    return out


def toric_fibers(F, J, weights):
    V = [v for _, v in weights]
    assert [q for q in V[12:18]] == [
        pure(P.wedge(P.vf(i, j), P.vf(j, i)), -1) for i, j in combinations(range(4), 2)
    ]
    for k in (1, 2):
        assert V[23 + k] == pure(P.wedge(P.vf(0, k), P.vf(0, 5 - k)), -1)
    reps = [
        i
        for i, (w, _) in enumerate(weights)
        if any(w) and w == max(w[j:] + w[:j] for j in range(5))
    ]
    assert reps == [22, 23, 24, 25]
    A = [F[0], F[5]] + V
    cols = brackets(A)
    names = ["a", "b"] + [f"z{i}" for i in range(26)]
    rows = defaultdict(list)
    for c, (i, j) in zip(cols, cwr(range(28), 2)):
        for k, v in c.items():
            rows[k].append(f"({v if i==j else 2*v})*{names[i]}*{names[j]}")
    eq = ",".join("+".join(r) for r in rows.values())
    cmd = [f'ring r=0,({",".join(names)}),dp;', f"ideal J={eq};", "ideal K=std(J);"]

    def test(fields):
        cmd.append(f'if(size(reduce(ideal({",".join(fields)}),K))!=0){{"FAIL";}}')

    test([f"{v}^3*z{i}" for i in (22, 23) for v in "ab"])
    for u in "ab":
        cmd.append(f"K=std(J+ideal({u}-1));")
        test(["z24*(a-b)*(a+3*b)", "z25*(a+b)*(3*a-b)"])
    cases = [
        (1, 1, 24, [10, -20, 10, -20, -20, 10], [10, 11]),
        (3, -1, 24, [10, 0, -30, -40, -40, -30], []),
        (1, -1, 25, [20, 10, 20, 10, 10, 20], [8, 19]),
        (1, 3, 25, [0, 30, 0, 30, 30, -40], []),
    ]
    for a, b, i, z, free in cases:
        cmd.append(f"K=std(J+ideal(a-({a}),b-({b})));")
        test(
            [f"z{i}*(z{j}-({c}))" for j, c in enumerate(z, 12)]
            + [
                f"z{i}*z{j}"
                for j in range(26)
                if j not in [i] + free and not 12 <= j < 18
            ]
            + ([f"z{i}*z{free[0]}*z{free[1]}"] if free else [])
        )
        pt = add((F[0], a), (F[5], b), *zip(V[12:18], z))
        for j in free or [i]:
            assert not any(brackets([pt, V[i], V[j]]))
    cmd.extend(['"DONE";', "quit;"])
    proc = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(cmd),
        text=True,
        capture_output=True,
        check=True,
    )
    log = proc.stdout + proc.stderr
    assert "DONE" in log and not any(
        s in log for s in ["FAIL", "?", "error", "halt"]
    ), log[-500:]
    return dict(weights=[w for w, _ in weights], special=cases)


def compute():
    basis = H.invariant_basis()[2]
    F, doc = H.pure_family(basis, 1)
    J, _ = H.pure_family(basis, -1)
    W, D = cyclic(-1)
    _, E1 = cyclic(1)
    for B, C in [(D, F), (E1, J)]:
        assert P.rank_columns(brackets(B, C), prime) == 120
    return dict(
        projective=projected(F, doc),
        toric_fixed=fixed_torus(F, J),
        mixed_ranks=[120, 120],
        prime=prime,
        cyclic_ranks=[163, 195],
        minor_tests=determinant_test(obstruction(J, D, F)),
        toric_cyclic=toric_fibers(F, J, W),
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    assert __debug__
    payload = json.dumps(compute(), indent=2) + "\n"
    if args.write:
        DEST.write_text(payload)
    assert DEST.read_text() == payload
    print(
        "Verified projected Heisenberg scheme, mixed injections and all nonzero cyclic lift fibers."
    )
