#!/usr/bin/env python3
"""Nine fixed-plane orbits, the extension pencil and its transverse multiplicity."""

from argparse import ArgumentParser
from pathlib import Path
from fractions import Fraction
from itertools import product, combinations_with_replacement
import json
import sympy as S
from flint import fmpq, fmpq_mat

import polyvectors as P
import verify_sixfold_q30_completion as L
from verify_sixfold_cut_criterion import exact, KERNEL, NAMES, combine, euler
from verify_sixfold_cut_fixed import canonical, change, smith, characters, dot, colmatrix, torweight

DEST = Path(__file__).resolve().parents[1] / "certificates/sixfold_cut_line.json"


def more():
    def fac(d):
        return {k: S.Rational(v) for k, v in d.items() if v}

    yield fac(
        {19: 1, 29: 1, 35: 1, 39: 1, 45: 1, 46: 4, 52: -1, 62: -1, 67: 4, 77: -1, 82: 1, 95: 1}
    )
    for den, data in [
        (5, [8, 2, 32, 1, -11, -2, 0, 1, 1, -1, 0]),
        (3, [0, 2, 0, -1, -5, -6, -4, -1, -1, 1, -4]),
        (9, [0, -2, 32, -3, -15, -2, 0, -3, -3, 3, -4]),
        (1, [-8, -6, 0, -3, 1, 6, 4, -3, -3, 3, 0]),
    ]:
        yield fac(
            {
                1: 1,
                31: 1,
                95: 1,
                **dict(
                    zip(
                        (12, 19, 40, 45, 52, 62, 69, 77, 82, 93, 107),
                        [S.Rational(v, den) for v in data],
                    )
                ),
            }
        )
    yield fac(
        {
            19: 1,
            29: 1,
            33: 1,
            45: 1,
            52: -2,
            60: 1,
            62: -1,
            63: 1,
            65: 1,
            66: 2,
            77: 2,
            93: 3,
            95: 4,
            96: 5,
        }
    )
    yield fac(
        {
            19: "3/2",
            29: 1,
            33: -1,
            45: "3/2",
            49: -1,
            60: -1,
            62: "1/2",
            63: -1,
            65: 1,
            66: -2,
            74: 1,
            81: 1,
            82: 1,
            92: -1,
            93: "1/2",
            95: 1,
            96: 1,
            111: 2,
            112: -1,
        }
    )
    yield fac({20: -3, 33: -5, 60: 1, 63: 2, 65: 1, 66: 1, 90: 1, 96: -5})
    yield fac(
        {
            5: 1,
            31: 1,
            39: 1,
            46: 1,
            19: "1/2",
            45: "-1/2",
            62: "-1/2",
            77: "-1/2",
            82: "-1/2",
            93: "1/2",
            95: "1/2",
        }
    )


def newpts():
    params = {
        5: [(0, 3, -1), (1, 4, -1), (2, 2, -1)],
        6: [(0, 3, "-3/2"), (1, 4, "-3/2")],
        7: [(1, 3, -3)],
    }
    for i, x in enumerate(more()):
        if i not in params:
            continue
        y = combine((c, euler(j)) for j, c in x.items())
        for a, b, c in params[i]:
            y = P.badd(y, KERNEL[NAMES.index((a, b))], S.Rational(c))
        yield i, y


FRAMES = {
    5: S.Matrix(
        [
            [0, 0, 0, 0, 2],
            [0, 0, 1, 0, 1],
            [0, 1, 0, 0, 0],
            [-S.Rational(1, 2), 0, 0, 1, 0],
            [1, 0, 0, 0, 0],
        ]
    ),
    6: S.Matrix(
        [[0, 0, 1, 0, -1], [0, 0, 1, 0, 1], [0, 1, 0, 0, 0], [-1, 0, 0, 1, 0], [1, 0, 0, 1, 0]]
    ),
}


def standard(i, x):
    lam = 2 if i == 5 else 4
    V = FRAMES[i]
    A = change(canonical(x), V).applyfunc(lambda c: S.cancel(c / lam))
    L = [6 * k for k in range(5)]
    C = A.extract(L, L)
    D = A.as_mutable()
    for k in L:
        D[k, :] = S.zeros(1, 25)
        D[:, k] = S.zeros(25, 1)
    assert all(not A[k, s] and not A[s, k] for k in L for s in range(25) if s not in L)
    for s in range(25):
        a, b = divmod(s, 5)
        if a != b:
            assert D[s, s] == S.Rational(5 - 2 * ((b - a) % 5), 5)
    ws = characters(A)
    positive = next(w for w in product(range(6), repeat=4) if all(dot(w, v) > 0 for v in ws))
    snf = smith(ws)
    assert all(c == 1 for c in snf) and len(snf) == 8 - i
    l = S.Symbol("l")
    q = C.charpoly(l).as_expr()
    a, b = q.coeff(l, 3), q.coeff(l, 1)
    assert S.expand(q - l**5 - a * l**3 - b * l) == 0
    assert all(q.subs(l, S.Rational(j, 5)) for j in [-3, -1, 1, 3])
    assert max(d for _, d in S.Poly(q, l).sqf_list()[1]) < 5
    changes = []
    for e, k in product((1, -1), range(5)):
        perm = [(e * t + k) % 5 for t in range(5)]
        if e * C.extract(perm, perm) == C and sorted(tuple(v[z] for z in perm) for v in ws) == ws:
            changes.append([e, k])
    assert changes[0] == [1, 0] and len(changes) == 1 + int(i == 6)
    return dict(
        frame=str(V),
        scale=str(lam),
        quartic=[str(a), str(b)],
        characters=ws,
        positive=list(positive) + [0],
        smith=snf,
        permutations=changes,
    )


I = [
    3,
    14,
    18,
    19,
    20,
    21,
    22,
    23,
    24,
    27,
    28,
    29,
    30,
    47,
    54,
    55,
    58,
    59,
    67,
    74,
    75,
    96,
    100,
    101,
    102,
    103,
    107,
    108,
    128,
    129,
    132,
    133,
    145,
    159,
    160,
    163,
    164,
    173,
    174,
    177,
    178,
    188,
    192,
    200,
    244,
    245,
    266,
    267,
    268,
    270,
    271,
    272,
    273,
]


def conv(x):
    return L.Bivector.from_chart([{m: Fraction(c) for m, c in p.items()} for p in x])


def table(cols):
    keys = {j: i for i, j in enumerate(sorted(set().union(*(d.keys() for d in cols))))}
    M = fmpq_mat(len(keys), len(cols))
    for j, d in enumerate(cols):
        for k, c in d.items():
            M[keys[k], j] = c
    return M, keys


def ker(cols):
    M, keys = table(cols)
    A = fmpq_mat(M.nrows(), M.nrows() + M.ncols())
    for i in range(M.nrows()):
        for j in range(M.ncols()):
            A[i, j] = M[i, j]
        A[i, M.ncols() + i] = 1
    B, n = A.rref()
    piv = [next((j for j in range(M.ncols()) if B[i, j]), None) for i in range(n)]
    piv = [j for j in piv if j is not None]
    Q = [i for i in range(M.ncols()) if i not in piv]
    V = [{p: -B[i, q] for i, p in enumerate(piv) if B[i, q]} | {q: fmpq(1)} for q in Q]
    assert Q == [21, 44, 45, 51]
    C = fmpq_mat(n, n)
    for i in range(n):
        for j in range(n):
            C[i, j] = B[i, j + M.ncols()]

    def solve(x):
        a = fmpq_mat(n, 1)
        z = {}
        for k, c in x.items():
            if k in keys:
                a[keys[k], 0] = c
            else:
                z[k] = c
        b = C * a
        for i in range(len(piv), n):
            if b[i, 0]:
                z[i] = b[i, 0]
        return {p: -b[i, 0] for i, p in enumerate(piv) if b[i, 0]}, z

    return V, solve


def jets(x, v):
    p = conv(x)
    b = [conv(P.B[i]) for i in I]
    km, solve = ker([p.bracket(q) for q in b])
    terms = {(j,): L.combine(b, v) for j, v in enumerate(km)}
    normal = {}
    assert terms[0,].column() == conv(v).column()
    for degree in [2, 3]:
        parts = {}
        for a, m in list(terms.items()):
            for c, n in list(terms.items()):
                if a > c or len(a) + len(c) != degree:
                    continue
                r = tuple(sorted(a + c))
                F = parts.setdefault(r, {})
                for i, d in m.bracket(n).items():
                    F[i] = F.get(i, 0) + d * (1 if a != c else fmpq(1, 2))
        for r, part in parts.items():
            v, z = solve({i: c for i, c in part.items() if c})
            if v:
                terms[r] = L.combine(b, v)
            for k, c in z.items():
                normal.setdefault(k, {})[r] = c
    a, b, c, d = S.symbols("a b c d")

    def expand(r):
        return sum(S.Rational(str(v)) * S.prod([a, b, c, d][j] for j in k) for k, v in r.items())

    rows = [expand(r) for r in L.row_basis(normal.values())]
    quad = [
        a * (2 * b + c),
        15360 * b**2 - 3072 * c**2 - 2560 * c * d - 225 * d**2,
        7680 * b * c + 4608 * c**2 + 3200 * c * d - 225 * d**2,
        d * (160 * b + 32 * c + 25 * d),
    ]
    initials = [
        sum(t for t in S.Add.make_args(S.expand(p)) if S.total_degree(t) == 2) for p in rows
    ]
    assert [S.expand(f) for f in initials if f] == [
        S.expand(f / g) for f, g in zip(quad, [2, 15360, 7680, 160])
    ]
    triples = [S.prod(z) for z in combinations_with_replacement([b, c, d], 3)]
    cubics = [b**3 + c**3 / 5, b**2 * c - c**3 / 5, b * c**2 + 3 * c**3 / 5] + [
        m for m in triples if m.has(d)
    ]
    mixed = [a * S.prod(z) for z in combinations_with_replacement([b, c, d], 2)]
    assert set(rows[4:]) == set(mixed + cubics)
    assert all(S.expand(p - f) == 0 for p, f in zip(rows[1:4], initials[1:4]))
    assert S.expand(rows[0] - a * (64 * a * b + 32 * a * c + 5 * a * d + 32 * b + 16 * c) / 32) == 0

    def coeffs(polys, monomials):
        return S.Matrix([[S.Poly(f, b, c, d).coeff_monomial(m) for m in monomials] for f in polys])

    assert coeffs(cubics + [p * z for p in quad[1:] for z in (b, c, d)], triples).rank() == 10
    assert (
        coeffs(
            [p * z for p in cubics for z in (b, c, d)],
            [S.prod(z) for z in combinations_with_replacement([b, c, d], 4)],
        ).rank()
        == 15
    )
    matrix = S.Matrix(
        [[S.expand(f.subs(c, -2 * b)).coeff(t) for t in (b**2, b * d, d**2)] for f in quad[1:]]
    )
    assert matrix.det() == -884736000
    return dict(
        quadrics=list(map(str, quad)),
        cubics=list(map(str, cubics + mixed)),
        jet_rank=len(rows),
        det=int(matrix.det()),
    )


def pencil(x):
    v = combine((a, P.B[i]) for i, a in [(96, 1), (28, -1), (67, -1)])
    z = S.Symbol("z")
    assert not any(
        S.expand(c) for c in P.bivector_pfaffian(P.badd(x, KERNEL[NAMES.index((1, 3))], z)).values()
    )
    y = P.badd(x, v, z)
    assert not any(S.expand(c) for c in P.sparse_column(P.linearized(y, y)).values())
    u = S.symbols("x:6")
    p24 = u[0] * u[5] - u[1] * u[4]
    p34 = u[2] * u[5] - u[3] * u[4]
    pf = sum(
        S.expand(c) * S.prod(t**n for t, n in zip(u, m)) for m, c in P.bivector_pfaffian(y).items()
    )
    assert S.expand(pf + 4 * z * p24**3 * (u[5] ** 2 + 2 * (z - 1) * p24 * p34)) == 0
    A = canonical(y)
    ws = characters(A)
    k = (0, 0, -1, 1, 1)
    assert all(dot(k, w) == 0 and dot((0, 1, -1, 1, 0), w) > 0 for w in ws)
    N = S.zeros(5)
    N[1, 0] = -1
    N[3, 4] = 1
    assert change(A, S.eye(5) + N).applyfunc(S.expand) == A
    terms = {}
    for (i, j), value in sorted(A.todok().items()):
        r, s = divmod(i, 5)
        t, u = divmod(j, 5)
        if (r, s) < (u, t):
            terms[f"{r}{s},{u}{t}"] = str(value)
    orbit = [P.lie_derivative(w, x) for w in P.vectors] + [x]
    assert colmatrix(orbit).rank() == 23
    assert colmatrix(orbit + [P.B[i] for i in I]).rank() == 76
    assert all(dot(k, torweight(i)) == 0 for i in I)
    assert colmatrix([P.B[i] for i in range(len(P.B)) if not dot(k, torweight(i))]).rank() == 60
    p, q = conv(x), conv(v)
    b = [conv(P.B[i]) for i in I]
    M, _ = table([p.bracket(r) for r in b] + [q.bracket(r) for r in b])
    A0, A1 = [
        fmpq_mat([[M[i, j + r] for j in range(53)] for i in range(M.nrows())]) for r in (0, 53)
    ]
    ranks = [(A0 + A1 * i).rank() for i in range(52)]
    assert ranks == [49, 49] + [50] * 50
    return dict(slice=I, canonical=terms, characters=ws, ranks=ranks, jets=jets(x, v))


def compute():
    out = [exact(x) for x in more()]
    common = {"22": "1"}
    assert [w["basis"] for w in out] == [
        [{"03": "2", "14": "1"}, common],
        *([[common]] * 4),
        *([[{"03": "1", "14": "1"}, common]] * 2),
        [{"13": "1"}, common],
        [common],
    ]
    assert [i for i, w in enumerate(out) if not w["empty"]] == [5, 6, 7]
    assert [w["ideal"] for w in out[5:8]] == [
        ["z0 + 1", "z1 + 1"],
        ["z0 + 3/2", "z1"],
        ["z0**2 + 6*z0 + 9", "z1"],
    ]
    for i, x in newpts():
        assert not P.sparse_column(P.linearized(x, x))
        assert not any(P.bivector_pfaffian(x).values())
        p = conv(x)
        rank = table([p.bracket(conv(t)) for t in P.B])[0].rank()
        assert rank == (225 if i == 7 else 228)
        out[i]["linear_rank"] = rank
        out[i]["result"] = pencil(x) if i == 7 else standard(i, x)
    return out


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = compute()
    txt = json.dumps(data, sort_keys=True, indent=2) + "\n"
    if args.write:
        DEST.write_text(txt)
    assert DEST.read_text() == txt
    print("OK: 9 fibers, 3 lifts, multiplicity 3")
