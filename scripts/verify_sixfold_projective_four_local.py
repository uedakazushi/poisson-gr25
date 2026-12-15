#!/usr/bin/env python3
"""Ambient orbits of the four-root normal forms on Gr(2,5)."""

import json
from argparse import ArgumentParser
from pathlib import Path
from functools import cache
from itertools import combinations
import sympy as S
from verify_sixfold_projective_four import C, Q, TARGET as SOURCE, models, CURVES, t
from verify_sixfold_plane_regular import (
    P,
    C as Cut,
    rank,
    kernel,
    null,
    wtmat,
    column,
    bracket,
    encode,
)

TARGET = SOURCE.with_name("sixfold_projective_four_local.json")
Y = [Q.basisw(w)[j] for w, j in C]
H = S.Matrix(range(5))
W, G = wtmat(H)
OLD = {
    19: "6593",
    20: "2447",
    21: "1262",
    22: "873_1",
    23: "834",
    24: "2057_0",
    25: "837",
    26: "2455",
    27: "5781_0",
    28: "4946",
    29: "3013",
    30: "66",
}
OPEN = {
    "66",
    "834",
    "837",
    "873_0",
    "873_1",
    "1262",
    "2057_0",
    "2417",
    "2447",
    "2455",
    "2613",
    "4946",
    "5781_0",
    "11805",
}
OTHERS = {
    "47": -3,
    "1083": 0,
    "1641": -3,
    "1773": 2,
    "2057_1": 2,
    "2406": -5,
    "2425": -5,
    "2746": 5,
    "4227": -3,
    "4995": -2,
    "5781_1": 2,
}


def make(r):
    q = Cut.combine(zip(r, Y))
    den = S.ilcm(1, *[S.Rational(v).q for c in q for v in c.values()])
    return [{m: int(den * v) for m, v in c.items()} for c in q], int(den)


def old_orbits(path, table):
    old = json.loads(path.read_text())["rows"]
    ans = {}
    for i, key in OLD.items():
        d = old[i - 1]
        assert d["index"] == i
        q = [{} for _ in range(15)]
        for j, m, c in d["sorted_coordinates"]:
            q[j][tuple(map(int, m))] = c
        (r,) = kernel([column(y) for y in Y] + [column(q)])
        r = -r / r[-1]
        ref = tuple(v.subs(t, -2) for v in table[key])
        A = [j for j, c in enumerate(ref) if c]
        assert A == [j for j, c in enumerate(r[:-1]) if c]
        M = S.Matrix([C[j][0][:4] for j in A])
        I = next(
            I for I in combinations(range(len(A)), 4) if abs(M[list(I), :].det()) == 1
        )
        E = M * M[list(I), :].inv()
        v = [r[j] / ref[j] for j in A]
        assert all(
            x == S.prod(v[j] ** y for j, y in zip(I, E.row(l))) for l, x in enumerate(v)
        )
        ans[str(i)] = [key, [A[j] for j in I], list(map(str, [v[j] for j in I]))]
    return ans


def generic_rank(q):
    if P.bivector_pfaffian(q):
        return 6
    for i, j, k, l in combinations(range(6), 4):

        def pair(i, j, k, l):
            return P.mul(P.entry(q, i, j), P.entry(q, k, l))

        if P.add(P.add(pair(i, j, k, l), pair(i, k, j, l), -1), pair(i, l, j, k)):
            return 4
    assert any(q)
    return 2


@cache
def dim(w):
    return rank(list(map(column, W[w])))


def transverse(q, w):
    V = W[w]
    g = [column(P.lie_derivative(y, q)) for y in G[w - 1]]
    r = rank(g)
    B = next(
        b for b in null(V, [bracket(q, v) for v in V]) if rank(g + [column(b)]) > r
    )
    assert rank(list(map(column, V + [B]))) == dim(w)
    assert not bracket(q, B)
    return B


def second_order(q, v):
    D = W[-7]
    F = {k: S.Rational(c, 2) for k, c in bracket(v, v).items()}
    K = kernel([bracket(q, y) for y in D] + [F])
    r = next(r / r[-1] for r in K if r[-1])
    b = Cut.combine(zip(r, D))
    assert bracket(q, b) == {k: -c for k, c in F.items()}
    assert not bracket(v, b) and not bracket(b, b)
    return [
        [j, "".join(map(str, m)), str(c)] for (j, m), c in sorted(column(b).items())
    ]


def moving(k, q, v):
    if k == "2057_1":
        basis = [[(1, 0), (2, 1)], [(4, 3)]]
    else:
        assert k == "5781_1"
        basis = [[(3, 2), (4, 3)], [(1, 0)]]
    for terms in basis:
        u = [
            P.linear_combination([1] * len(terms), c)
            for c in zip(*(P.vf(*x) for x in terms))
        ]
        for y in [q, v]:
            assert not any(P.lie_derivative(u, y))
    a, b, c, d, e, f = X = S.symbols("X:6")
    Z = P.badd(q, v, t)
    pf = sum(
        k * S.prod(x**n for x, n in zip(X, m))
        for m, k in P.bivector_pfaffian(Z).items()
    )
    expect = (
        -48 * d**3 * (c * f - d * e)
        if k == "2057_1"
        else -16
        * b
        * b
        * (a * d - b * c)
        * (a * b * f - a * d * d - b * b * e + b * c * d)
    )
    assert not S.expand(pf - expect)
    return str(S.factor(expect))


def large(k, q, tangent):
    from verify_heisenberg_families import reflection

    assert tangent == 26 and generic_rank(q) == (2 if k == "2425" else 6)
    if k in ("47", "4227"):
        sign = -1 if k == "47" else 1
        assert not any(P.badd(q, reflection(q), -sign))
        return "C-" if sign == -1 else "C+"
    f = P.plucker
    sign = -1 if k == "2406" else 1
    V = [
        f[0],
        P.add(f[2], f[4], sign),
        P.add(f[3], f[5], sign),
        P.add(f[6], f[7]),
        f[8],
    ]
    y = P.gaussian(V)
    assert not any(P.badd(q if sign == 1 else reflection(q), y))
    return "Crat" if sign == 1 else "Cref"


def inspect(k, r):
    q, den = make(tuple(c.subs(t, 13) for c in r))
    assert not bracket(q, q)
    lie = kernel([column(P.lie_derivative(y, q)) for y in P.vectors])
    orbit = 24 - len(lie)
    stats = []
    for w, V in sorted(W.items()):
        a = dim(w) - rank([bracket(q, v) for v in V])
        b = rank([column(P.lie_derivative(y, q)) for y in G[w - 1]])
        assert a >= b
        if a:
            stats.append([int(w), a, b])
    tangent = sum(a for w, a, b in stats)
    assert sum(b for w, a, b in stats) == orbit
    out = dict(
        index=k,
        denominator=den,
        rank=generic_rank(q),
        orbit=orbit,
        tangent=tangent,
        blocks=stats,
    )
    if k in ["47", "2406", "2425", "4227"]:
        out["known"] = large(k, q, tangent)
    if k in OPEN:
        assert orbit == 23
        assert len(lie) == 1
        N = S.zeros(5)
        for (i, j), a in zip(P.labels, lie[0]):
            if a:
                assert i != j
                N[i, j] = a
        assert N**5 == S.zeros(5)
        out["generator"] = [[i, j, str(v)] for (i, j), v in sorted(N.todok().items())]
        if k in ["873_0", "2455"]:
            assert tangent == 24
            b = transverse(q, 0)
            J = [bracket(q, v) for v in W[-1]]
            assert rank(J + [bracket(b, b)]) == rank(J) + 1
            out["obstruction"] = [rank(J), rank(J) + 1]
            out["normal"] = encode(b)
        else:
            assert tangent == 23
    elif k in OTHERS:
        w = OTHERS[k]
        v = transverse(q, w)
        out["normal"] = encode(v)
        if k == "4227":
            out["quadratic"] = second_order(q, v)
        else:
            assert not bracket(v, v)
        if k in ["2057_1", "5781_1"]:
            assert (orbit, tangent) == (22, 23)
            out["moving_pfaffian"] = moving(k, q, v)
        if k in ["2406", "2425"]:
            u = transverse(q, -3)
            assert not bracket(u, u) and not bracket(v, u)
            assert (orbit, tangent) == (24, 26)
            out["second_normal"] = encode(u)
    else:
        assert int(k) in sum(CURVES.values(), [])
        assert (orbit, tangent) == (23, 24)
        if any(a.has(t) for a in r):
            assert out["rank"] == 6
    return out


from verify_sixfold_projective_four import formula
from flint import fmpq, fmpq_mat


def basispol(i):
    def get(u):
        V = {
            "A": (1, u, 1, 1, 1),
            "B": (1, u, 1 - u, 1, 1, 1),
            "C": (1, u, 1, 1, 1),
            "D": (1, u, 1, 1, 1, 1 + u),
        }[i]
        return Cut.combine(zip(formula(i, V), Y))

    p = get(0)
    q = P.badd(get(1), p, -1)
    den = S.ilcm(1, *[S.Rational(c).q for v in [p, q] for c in column(v).values()])
    return [[{m: int(den * c) for m, c in s.items()} for s in v] for v in [p, q]]


def pivots(M):
    R, r = M.rref()
    return [next(j for j in range(M.ncols()) if R[i, j]) for i in range(r)]


def minor(A, B, v0):
    M = A + v0 * B
    I = pivots(M)
    if not I:
        return 0, S.Poly(1, t)
    J = pivots(M.transpose())
    r = len(I)
    x = fmpq_mat([[A[j, i] for i in I] for j in J])
    y = fmpq_mat([[B[j, i] for i in I] for j in J])
    vals = [int((x + k * y).det()) for k in range(r + 1)]
    poly = S.Poly(0, t)
    b = S.Poly(1, t)
    for k in range(r + 1):
        assert vals[0] % int(S.factorial(k)) == 0
        poly += S.Poly(vals[0] // int(S.factorial(k)), t) * b
        vals = [y - x for x, y in zip(vals, vals[1:])]
        b = b * S.Poly(t - k, t)
    assert poly.eval(S.Rational(str(v0))) == S.Rational(str((x + v0 * y).det())) != 0
    return r, poly.monic()


def family(i):
    p, q = basispol(i)
    assert not bracket(p, q) and not bracket(p, p) and not bracket(q, q)
    assert generic_rank(p) == 4
    x = S.symbols("x:6")
    z = P.badd(p, q, t)
    pf = S.factor(
        sum(
            v * S.prod(a**b for a, b in zip(x, m))
            for m, v in P.bivector_pfaffian(z).items()
        )
    )
    assert (
        S.gcd_list([S.expand(c) for c in P.bivector_pfaffian(z).values()])
        .as_poly(t)
        .monic()
        .as_expr()
        == t
    )
    ranks = []
    cert = {}

    for w, V in sorted(W.items()):
        ab = [[bracket(z, v) for v in V] for z in [p, q]]
        rows = sorted(set().union(*(set(c) for g in ab for c in g)))
        if not rows:
            continue
        A, B = [fmpq_mat([[c.get(k, 0) for c in g] for k in rows]) for g in ab]
        r, F = minor(A, B, 13)
        G = F
        minors = [str(F.as_expr())]
        for turn in range(3):
            if G.degree() == 0:
                break
            AA = fmpq_mat([row[::-1] for row in A.tolist()[::-1]])
            BB = fmpq_mat([row[::-1] for row in B.tolist()[::-1]])
            if turn == 1:
                AA = fmpq_mat(A.tolist()[::-1])
                BB = fmpq_mat(B.tolist()[::-1])
            if turn == 2:
                AA = fmpq_mat([row[::-1] for row in A.tolist()])
                BB = fmpq_mat([row[::-1] for row in B.tolist()])
            rr, v = minor(AA, BB, 13)
            assert rr == r
            G = S.gcd(G, v)
            minors.append(str(v.as_expr()))
            for s in G.ground_roots():
                j, p1 = minor(A, B, fmpq(int(s.p), int(s.q)))
                if j == r:
                    G = S.gcd(G, p1)
                    minors.append(str(p1.as_expr()))
        assert G.degree() == 0
        ranks.append(r)
        cert[str(w)] = minors
    assert (
        ranks == [2, 4, 10, 14, 21, 24, 29, 28, 27, 23, 19, 12, 9, 4, 2]
        and sum(ranks) == 228
    )
    return dict(pfaffian=str(pf), ranks=ranks, minors=cert)


def compute(source, old):
    table = dict(models(source))
    assert set(table) == OPEN | set(OTHERS) | set(map(str, sum(CURVES.values(), [])))
    ids = old_orbits(old, table)
    rows = [inspect(k, r) for k, r in table.items()]
    return dict(identified=ids, rows=rows, families={i: family(i) for i in "ABCD"})


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument(
        "--regular", type=Path, default=SOURCE.with_name("sixfold_plane_regular.json")
    )
    parser.add_argument("--certificate", type=Path, default=TARGET)
    args = parser.parse_args()
    assert __debug__
    data = (
        json.dumps(compute(args.source, args.regular), sort_keys=True, indent=2) + "\n"
    )
    if args.write:
        args.certificate.write_text(data)
    assert args.certificate.read_text() == data
    print("PASS", args.certificate.name)
