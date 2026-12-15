#!/usr/bin/env python3
"""The seven ambient components and full completed local rings on lifts
of planes 86 and 87. Calculations over Q and Q(t).
"""

from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import json
import sympy as S
from verify_sixfold_plane_rigid import C, P, rank, kernel, square_matrix
from verify_sixfold_plane_lower import matrix
from verify_sixfold_torus_multiroot import null

DEST = C.DEST.with_name("sixfold_plane_seven.json")


def reps():
    i = 0
    for name in ("lower", "upper"):
        source = C.DEST.with_name("sixfold_plane_" + name + ".json")
        for row in json.loads(source.read_text()):
            if not row["lifts"]:
                continue
            h = {int(j): S.Rational(c) for j, c in row["point"].items()}
            a, b = C.action_matrix(h).nullspace()
            assert C.encode_basis([a, b]) == row["basis"]
            for l in row["lifts"]:
                u = S.Rational(l["u"])
                q = C.combine(
                    [(c, C.euler(j)) for j, c in h.items()] + list(zip(u * a, C.KERNEL))
                )
                assert all(S.Rational(v).q == 1 for c in q for v in c.values())
                q = [{m: int(v) for m, v in c.items()} for c in q]
                assert not any(P.linearized(q, q))
                i += 1
                yield i, row["plane"], u, q
    assert i == 7


def spaces(plane):
    h = [-1, 0, int(plane == 86), 1, 0]
    W, G = defaultdict(list), defaultdict(list)
    for j, (a, b) in enumerate(P.labels):
        G[h[a] - h[b]].append(P.vectors[j])
    for l, (u, v) in enumerate(P.gpairs):
        a, b = P.labels[u]
        c, d = P.labels[v]
        W[h[a] - h[b] + h[c] - h[d]].append(P.B[l])
    return h, W, G


def directions(i):
    if i in [2, 5, 7]:
        return []
    X = S.symbols("x:6")
    a = X[0] - 6 * X[4]
    b = X[1] - 6 * X[5]
    out = {
        1: [{12: 1}],
        3: [{6: 1}],
        4: [{6: 1}],
        6: [{6: -2, 13: 1}, {2: -6 * a, 6: -1 - 6 * b, 12: a, 13: b}],
    }[i]
    return [
        [
            {m: int(c) for m, c in S.Poly(p.get(j, 0), *X).terms() if c}
            for j in range(15)
        ]
        for p in out
    ]


def wt_check(h, q, w):
    x = [h[a] - h[b] for a in range(2, 5) for b in range(2)]
    assert all(
        x[i] + x[j] - sum(a * b for a, b in zip(x, m)) == w
        for (i, j), v in zip(P.pairs, q)
        for m in v
    )


def bracket(p, q):
    return P.sparse_column(P.linearized(p, q))


def jacobi(i, plane, q, R):
    h, W, G = spaces(plane)
    wt_check(h, q, 1)
    rwt = 2 if i == 1 else 1
    for u in R:
        wt_check(h, u, rwt)
        assert not bracket(q, u) and all(not bracket(u, v) for v in R)
    stats = []
    for w in sorted(W):
        cols = [P.sparse_column(v) for v in W[w]]
        J = [bracket(q, v) for v in W[w]]
        g = [P.sparse_column(P.lie_derivative(y, q)) for y in G[w - 1]]
        d = rank(cols)
        r = rank(J)
        o = rank(g)
        if rwt == w:
            bs = list(map(P.sparse_column, R))
            assert rank(cols + bs) == d and rank(g + bs) == o + len(bs)
        if w == 0 and i in (4, 5):
            U = null(W[w], J)
            js = P.rank_columns(
                g + list(map(P.sparse_column, U)), keep_certificate=True
            )[1]
            B = [U[j - len(g)] for j in js if j >= len(g)]
            assert len(B) == d - r - o == (2 if i == 4 else 1)
            assert rank(g + list(map(P.sparse_column, B))) == d - r
            assert all(not bracket(q, b) for b in B)
        else:
            assert d - r == o + (len(R) if w == rwt else 0)
        stats.append([w, d, r, d - r, o])
    assert sum(a[1] for a in stats) == 252
    assert sum(a[3] for a in stats) == [23, 23, 24, 26, 24, 25, 23][i - 1]
    assert sum(a[4] for a in stats) == (22 if i == 1 else 23)
    data = dict(blocks=stats)
    if i in (4, 5):
        J = [bracket(q, v) for v in W[-1]]
        D = [bracket(x, y) for j, x in enumerate(B) for y in B[j:]]
        r = rank(J)
        assert rank(J + D) == r + len(D)
        data["obstruction"] = [r, r + len(D)]
    if i == 4:
        J = [bracket(q, v) for v in W[0]]
        T = [bracket(R[0], b) for b in B]
        assert rank(J) == 64 and rank(J + T) == 65
        t = S.Symbol("t")
        M = matrix([bracket(P.badd(q, R[0], t), v) for v in W[0]])
        assert M.to_DM().rank() == 65
        data["moving"] = [rank(J), rank(J + T), 65]
    return data


def check_stabilizers(i, q, R):
    g = [P.sparse_column(P.lie_derivative(y, q)) for y in P.vectors]
    H = kernel(g)
    for v in H:
        N = square_matrix(v)
        assert N**3 == S.zeros(5)
        F = [P.linear_combination(v, c) for c in zip(*P.vectors)]
        for a in R:
            assert not any(P.lie_derivative(F, a))
    assert len(H) == (2 if i == 1 else 1)
    if i == 1:
        assert S.Matrix.vstack(*(square_matrix(v) for v in H)) == S.Matrix.vstack(
            *[S.eye(5)[:, a] * S.eye(5)[b, :] for a, b in [(3, 1), (4, 0)]]
        )
        assert all(sum(m) <= 1 for p in q for m in p)
        p = [{m: c for m, c in v.items() if sum(m) == 1} for v in q]
        levi = [
            P.sparse_column(P.lie_derivative(y, p))
            for y, (a, b) in zip(P.vectors, P.labels)
            if (a >= 2) == (b >= 2)
        ]
        assert rank(levi) == 11
    return [{str(a): str(c) for a, c in zip(P.labels, v) if c} for v in H]


def pfaffian(i, q, R):
    t, s = S.symbols("t s")
    X = S.symbols("x:6")
    y = q
    for z, v in zip((t, s), R):
        y = P.badd(y, v, z)
    F = S.factor(
        sum(
            c * S.prod(a**n for a, n in zip(X, m))
            for m, c in P.bivector_pfaffian(y).items()
        )
    )
    expected = {
        3: -5 * t * X[2],
        4: -3 * t * X[2],
        5: -2 * (X[3] - X[4]) ** 2,
        6: 8 * (4 * t - s) * ((X[0] - 6 * X[4]) ** 2 - 2 * X[2]),
    }
    assert not S.expand(F - expected.get(i, 0))
    return str(F)


def compute():
    rows = []
    for i, plane, u, q in reps():
        R = directions(i)
        rows.append(
            dict(
                index=i,
                plane=plane,
                u=str(u),
                lie=check_stabilizers(i, q, R),
                pfaffian=pfaffian(i, q, R),
                **jacobi(i, plane, q, R)
            )
        )
    return rows


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--certificate", type=Path, default=DEST)
    args = ap.parse_args()
    assert __debug__
    payload = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if args.write:
        args.certificate.write_text(payload)
    assert args.certificate.read_text() == payload
    print("PASS", args.certificate.name)
