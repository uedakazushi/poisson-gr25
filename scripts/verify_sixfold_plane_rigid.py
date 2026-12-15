#!/usr/bin/env python3
"""Eight components in the null cone from the open orbits of plane 90."""

from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import json
from flint import fmpq_mat
import sympy as S
from verify_sixfold_plane_open import C, P, square_matrix

SOURCE = C.DEST.with_name("sixfold_plane_open.json")
DEST = C.DEST.with_name("sixfold_plane_rigid.json")
KEYS = ["s0_2.2", "s0_2.3", "s0_3_6.0", "s0_3_6.2", "s1_1.2", "f0_1.0", "f1_16.0"]
CONSTANTS = [
    {0: -972, 2: 27, 3: 27, 5: 54, 12: 7},
    {6: 27, 7: 27, 12: 2},
    {2: -1, 3: -1, 12: 2},
    {0: -9, 1: -9, 2: 11, 3: 11, 5: 9, 12: 8},
]


def lifts(source):
    doc = json.loads(source.read_text())
    i = 0
    for k in KEYS:
        d = doc[k]
        h = {int(j): S.Rational(c) for j, c in d["point"].items()}
        a, b = C.action_matrix(h).nullspace()
        assert d["basis"] == C.encode_basis([a, b])
        for l in d["lifts"]:
            i += 1
            u, v = S.Rational(l["u"]), S.Rational(l["v"])
            q = C.combine(
                [(c, C.euler(j)) for j, c in h.items()]
                + list(zip(u * a + v * b, C.KERNEL))
            )
            den = S.ilcm(1, *[S.Rational(v).q for c in q for v in c.values()])
            q = [{m: int(den * v) for m, v in c.items()} for c in q]
            assert all(sum(m) == 1 for c in q for m in c)
            yield i, k, den, q
    assert i == 8


def direction(i):
    if i <= 4:
        return [
            {P.Z: CONSTANTS[i - 1][j]} if j in CONSTANTS[i - 1] else {}
            for j in range(15)
        ]
    X = S.symbols("X:6")
    a, b, c, d, e, f = X
    p = a - 18 * e
    h = b + c - 18 * f
    expr = {
        6: {6: -c, 7: c, 8: d - e},
        7: {2: -18 * p, 6: -18 * h, 8: p, 12: p, 13: h},
    }.get(i, {})
    return [
        {m: int(v) for m, v in S.Poly(expr.get(j, 0), *X).terms() if v}
        for j in range(15)
    ]


def rank(cols):
    if not cols:
        return 0
    return fmpq_mat(
        [[x.get(k, 0) for x in cols] for k in sorted(set().union(*cols))]
    ).rank()


def wt(l):
    i, j = P.labels[l]
    return int(i >= 2) - int(j >= 2)


def bases():
    spaces = defaultdict(list)
    for j, (a, b) in enumerate(P.gpairs):
        spaces[wt(a) + wt(b)].append(P.B[j])
    assert (
        sum(rank([P.sparse_column(v) for v in block]) for block in spaces.values())
        == 252
    )
    return spaces


def kernel(cols):
    allkeys = sorted(set().union(*cols))
    M = S.Matrix([[v.get(a, 0) for v in cols] for a in allkeys])
    return M.nullspace()


def checks(i, q, r, spaces):
    assert (
        not any(P.linearized(q, q))
        and not any(P.linearized(q, r))
        and not any(P.linearized(r, r))
    )
    stats = []
    for w in range(-2, 3):
        Q = spaces[w]
        col = [P.sparse_column(F) for F in Q]
        J = [P.sparse_column(P.linearized(q, F)) for F in Q]
        g = [
            P.sparse_column(P.lie_derivative(F, q))
            for l, F in enumerate(P.vectors)
            if wt(l) == w - 1
        ]
        B = rank(col)
        tangent = B - rank(J)
        orbit = rank(g)
        if w == (2 if i <= 4 else 1):
            v = P.sparse_column(r)
            assert rank(col + [v]) == B
            assert rank(g + [v]) == tangent
        else:
            assert orbit == tangent
        stats.append([w, B, tangent, orbit])
    assert sum(v[2] for v in stats) == (24 if i in (6, 7) else 23)
    assert sum(v[3] for v in stats) == (22 if i <= 4 else 23)
    stab = kernel([P.sparse_column(P.lie_derivative(F, q)) for F in P.vectors])
    assert len(stab) == (2 if i <= 4 else 1)
    for v in stab:
        N = square_matrix(v)
        assert N[:2, :] == S.zeros(2, 5) and N[:, 2:] == S.zeros(5, 3)
        F = [P.linear_combination(v, c) for c in zip(*P.vectors)]
        assert not any(P.lie_derivative(F, r))
    assert S.Matrix.vstack(*(square_matrix(v) for v in stab)).rank() == 2
    return stats


def polynomial(i, q, r):
    t = S.Symbol("t")
    y = P.badd(q, r, t)
    X = S.symbols("x:6")
    F = S.expand(
        sum(
            c * S.prod(x**k for x, k in zip(X, m))
            for m, c in P.bivector_pfaffian(y).items()
        )
    )
    if i == 6:
        assert F == 3780 * t * X[2] ** 3
    elif i == 7:
        assert F == S.expand(28 * t * (t + 6) * (X[0] - 18 * X[4]) ** 3)
    elif i == 8:
        assert F
    else:
        assert not F
    data = dict(pfaffian=str(S.factor(F)))
    if i in (6, 7):
        A = [
            S.Matrix(
                6,
                6,
                lambda a, b: P.entry(y, k, b).get(
                    tuple(int(m == a) for m in range(6)), 0
                ),
            )
            for k in range(6)
        ]
        L = S.Matrix([a.trace() for a in A])
        K = S.Matrix(6, 6, lambda a, b: S.expand((A[a] * A[b]).trace()))
        ratio = S.Rational(11, 45) if i == 6 else S.Rational(17, 72)
        assert L != S.zeros(6, 1) and K == ratio * L * L.T
        data.update(trace=list(map(str, L)), killing_ratio=str(ratio))
    return data


def compute(source):
    spaces = bases()
    rows = []
    for i, k, den, q in lifts(source):
        r = direction(i)
        stats = checks(i, q, r, spaces)
        rows.append(
            dict(
                index=i,
                graph=k,
                scale=int(den),
                blocks=stats,
                direction={
                    str(j): {"".join(map(str, m)): c for m, c in p.items()}
                    for j, p in enumerate(r)
                    if p
                },
                **polynomial(i, q, r)
            )
        )
    return rows


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--certificate", type=Path, default=DEST)
    ap.add_argument("--source", type=Path, default=SOURCE)
    args = ap.parse_args()
    assert __debug__
    payload = json.dumps(compute(args.source), sort_keys=True, indent=2) + "\n"
    if args.write:
        args.certificate.write_text(payload)
    assert args.certificate.read_text() == payload
    print("PASS", args.certificate.name)
