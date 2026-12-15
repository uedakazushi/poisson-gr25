#!/usr/bin/env python3
"""Seven extension fibers and the hyperplanes of their five lifts."""

from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S

import verify_sixfold_cut_criterion as C
from verify_sixfold_cut_criterion import P

DEST = C.DEST.with_name("sixfold_plane_lower.json")
SOURCE = C.DEST.with_name("fivefold_plane_lower.json")
CASES = [
    (86, "1_0", 0),
    (86, "1_2", 8),
    (86, "1_3", 0),
    (86, "1_3", 4),
    (87, "1_0", 4),
    (87, "1_2", 1),
    (87, "1_2", 2),
]
EXPECT = [
    [-5],
    [-1],
    [],
    [],
    [],
    [5],
    [2, 6],
]  # Four times the first correction coordinate.


def matrix(cols):
    return S.Matrix([[c.get(k, 0) for c in cols] for k in sorted(set().union(*cols))])


def hyperplanes(q, n):
    """All reduced hyperplane points. The scalar on the cone is fixed by volume."""
    W = matrix([P.sparse_column(P.lie_derivative(F, q)) for F in P.vectors])
    H = W.nullspace()
    t, s = S.symbols("t s")
    if n == 0:
        v, w = H
        assert [P.labels[i] for i, a in enumerate(v) if a] == [(3, 1)]
        assert [P.labels[i] for i, a in enumerate(w) if a] == [(4, 0)]
        V = t * v + s * w
    else:
        (v,) = H
        V = t * v
    N = [P.linear_combination(V, c) for c in zip(*P.vectors)]
    cols = []
    for L in P.plucker:
        col = []
        for j in range(6):
            d = P.add({}, P.mul(L, N[j]), -1)
            for i in range(6):
                p = P.entry(q, i, j)
                d = P.add(d, P.mul(P.diff(L, i), p), 5)
                d = P.add(d, P.mul(L, P.diff(p, i)), -1)
            col.append(d)
        cols.append(P.sparse_column(col))
    M = matrix(cols)
    parts = []
    if n == 0:
        J = [0, 1, 2, 3, 4, 5, 11, 25, 27, 30]
        minor = S.factor(M[J, :].det())
        assert minor == -625000 * (t - 5) ** 2 * (t + 10)
        parts = [(str(u), M.subs(t, u), s) for u in (5, -10)]
    else:
        parts = [("variable", M, t)]
    divisors = []
    for a, A, z in parts:
        factors = C.invariant_factors(A, domain=S.QQ[z])
        f = S.Poly(factors[-1], z)
        roots = S.roots(f, z)
        assert not f.is_zero and sum(roots.values()) == f.degree()
        for r in sorted(roots):
            vs = A.subs(z, r).nullspace()
            # Check normality on the affine cone even at the chart complement.
            T = S.zeros(5)
            for (i, j), c in zip(P.labels, V):
                if c:
                    assert i != j
                    T[i, j] = c.subs({t: r, s: r})
            if n == 0:
                assert str(r) == a
            for vector in vs:
                L = S.zeros(5)
                for (i, j), c in zip(P.plucker_pairs, vector):
                    L[i, j] = c
                    L[j, i] = -c
                assert T.T*L + L*T == S.zeros(5)
            divisors.append(
                dict(
                    fixed=a,
                    root=str(r),
                    smith=list(map(str, factors)),
                    vectors=[
                        {
                            "".join(map(str, i)): str(c)
                            for i, c in zip(P.plucker_pairs, v)
                            if c
                        }
                        for v in vs
                    ],
                )
            )
    return dict(
        stabilizer=[
            {str(P.labels[i]): str(c) for i, c in enumerate(v) if c} for v in H
        ],
        systems=divisors,
    )


def compute():
    strata = {
        (r["n"], r["key"]): r["graphs"]
        for r in json.loads(SOURCE.read_text())["strata"]
    }
    doc = []
    for n, (plane, key, index) in enumerate(CASES):
        g = strata[plane, key][index]["group"]
        h = {int(i): S.Rational(c) for i, c in g["point"].items()}
        a, b = C.action_matrix(h).nullspace()
        assert b == S.eye(15)[:, -1] and not a[-1] and a[C.NAMES.index((3, 4))] == 1
        Q = S.zeros(5)
        for (i, j), c in zip(C.NAMES, a):
            Q[i, j] = Q[j, i] = c
        assert Q * C.OMEGA == -S.Matrix(g["generator"]).applyfunc(S.Rational)
        (u, v), eq = C.residual(h, [a, b])
        F = S.prod(u - S.Rational(k, 4) for k in EXPECT[n])
        gb = list(S.groebner(eq, u, v, domain=S.QQ, order="lex"))
        assert gb == ([S.expand(F), v] if EXPECT[n] else [1])
        lifts = []
        for k in EXPECT[n]:
            t = S.Rational(k, 4)
            q = C.combine(
                [(c, C.euler(i)) for i, c in h.items()] + list(zip(t * a, C.KERNEL))
            )
            assert not any(P.linearized(q, q))
            pf = P.bivector_pfaffian(q)
            assert pf == (P.add({}, P.mul(C.ELL, C.ELL), -2) if k == 6 else {})
            lifts.append(dict(u=str(t), rank=6 if pf else 4, **hyperplanes(q, n)))
        doc.append(
            dict(
                plane=plane,
                graph=[key, index],
                point=C.row_string(h),
                basis=C.encode_basis([a, b]),
                ideal=list(map(str, gb)),
                lifts=lifts,
            )
        )
    return doc


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--certificate", type=Path, default=DEST)
    args = ap.parse_args()
    assert __debug__
    payload = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if args.write:
        args.certificate.write_text(payload)
    assert payload == args.certificate.read_text()
    print("PASS", args.certificate.name)
