#!/usr/bin/env python3
"""The polar family over Omega_8 is a common divisor of Z_0 and Z_1."""

from argparse import ArgumentParser
from itertools import combinations
import json
import flint
import sympy as S

import verify_fivefold_s_fixed_decomposition as fixed
from verify_fivefold_omega8_model import (
    E,
    L,
    P,
    Q,
    V,
    lie,
    model,
    pfaffian,
    weights,
)

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_p1.json")
R = flint.fmpq_mpoly_ctx.get(("k", "B", "t", "w"))
ZERO, ONE = R.constant(0), R.constant(1)
AT = (2, 3, 1, 2)


def restore(co, den):
    """Set e=(k-1)w and clear 1/t by Euler dilation of ratio t."""
    k, B, t, w = R.gens()
    e = w * (k - 1)
    n = t**3 + 2 * w * (2 * t**3 + B * t - 1)
    A = -n * (t**3 + B * t + 1)
    a = (
        -k * A / 2
        - ((k - 1) * n + 4 * e + 1) * B * t / 2
        - ((k - 1) * (n + 3) + 12 * e) * t**3 / 2
    )
    # A and a already include the Euler factor.
    ids = [0, 1, 2, 3, 8, 5, 17, 9, 20, 11, 19, 15, 16, 18, 12, 22, 28]
    scaled = [
        a,
        ZERO,
        ZERO,
        ZERO,
        ZERO,
        A,
        B * t,
        n * t,
        t**2,
        -n * t / 2,
        -(t**2) / 2,
        e * t,
        e * t**2,
        t,
        n * t**2,
        5 * n * t**3 / 4,
        k,
    ]
    row = [ZERO] * 29
    for j, p in zip(ids, scaled, strict=True):
        row[j] = p
    divisor = den.compose(*row)
    assert divisor(*AT)
    values = [p.compose(*row) for p in co]
    assert all(not v % divisor for v in values)
    coeff = [v // divisor for v in values]
    assert len(coeff) == 126
    assert {j: p for j, p in enumerate(coeff) if p and not weights[j]} == {
        125: 1,
        103: -k,
        109: 1,
        122: 1,
    }
    tensor = V.combine({i: p for i, p in enumerate(coeff) if p}, E)
    assert not P.sparse_column(P.linearized(tensor, tensor))
    assert all(not pfaffian(tensor, 0, 1, 2, i) for i in (3, 4))
    return (
        coeff,
        tensor,
        dict(
            variables=list(map(str, R.gens())),
            scaled_coordinates=dict(
                zip(
                    "a c d u v A B n t h s e f q z y k".split(),
                    map(str, scaled),
                    strict=True,
                )
            ),
            euler_coefficients_sha256=Q.digest_polynomials(coeff),
            euler_terms=sum(map(len, coeff)),
        ),
    )


def rank_certificate(columns):
    span = L.Span()
    for j, column in enumerate(columns):
        span.add(column, j)
    rows = list(span.pivots)
    det = flint.fmpq_mat(
        [[columns[j].get(r, 0) for j in span.selected] for r in rows]
    ).det()
    assert det
    return dict(
        rank=len(span),
        rows=[[i, *m] for i, m in rows],
        cols=span.selected,
        minor=str(det),
    )


def primitive(line):
    g = ZERO
    for p in line:
        if p:
            g = g.gcd(p)
    if not g:
        return line
    r = [p // g for p in line]
    c = next(p.leading_coefficient() for p in r if p)
    return [p / c for p in r]


def syzygies(columns):
    """Find three candidate syzygies, then check all chart rows over Q[k,B,t,w]."""
    rows = sorted(set().union(*columns), key=lambda r: (sum(r[1]), r))
    table = [[col.get(i, ZERO) for col in columns] for i in rows]
    transpose = flint.fmpq_mat([[p(*AT) for p in line] for line in table]).transpose()
    reduced, rank = transpose.rref()
    assert rank == 12
    pivots = [
        next(j for j, x in enumerate(line) if x) for line in reduced.tolist()[:rank]
    ]
    rows12 = [primitive(table[j]) for j in pivots]
    order = list(range(15))
    for j in range(12):
        _, i, k = min(
            (len(rows12[i][k]), i, k)
            for i in range(j, 12)
            for k in order[j:]
            if rows12[i][k](*AT)
        )
        rows12[i], rows12[j] = rows12[j], rows12[i]
        pos = order.index(k)
        order[j], order[pos] = order[pos], order[j]
        for i in range(12):
            if i != j and rows12[i][k]:
                rows12[i] = primitive(
                    [
                        a * rows12[j][k] - b * rows12[i][k]
                        for a, b in zip(rows12[i], rows12[j], strict=True)
                    ]
                )
    assert order[12:] == [11, 3, 14]
    solutions = []
    for k in order[12:]:
        g = ONE
        for i, r in enumerate(rows12):
            if r[k]:
                a = r[order[i]]
                g = g * a // g.gcd(a)
        v = [ZERO] * 15
        v[k] = g
        for i, r in enumerate(rows12):
            v[order[i]] = -g * r[k] // r[order[i]]
        v = primitive(v)
        v = [p / v[k].leading_coefficient() for p in v]
        assert v[k](*AT)
        assert all(not v[j] for j in order[12:] if j != k)
        assert all(
            not sum((x * y for x, y in zip(v, r, strict=True)), ZERO) for r in table
        )
        solutions.append(v)
    return solutions


def lie_matrix(coeff):
    basis = V.POSITIVE_ROOTS + [
        {(j, i): a for (i, j), a in m.items()} for m in V.POSITIVE_ROOTS
    ]
    basis += [{(2, j): 1} for j in [0, 1, 3, 4]]
    basis += [{(i, i): a for i, a in enumerate(row)} for row in V.DIAGONALS]
    return [
        [
            sum((x * m.get((i, j), 0) for x, m in zip(coeff, basis, strict=True)), ZERO)
            for j in range(5)
        ]
        for i in range(5)
    ]


def multiply(A, B):
    return [
        [sum((x * y for x, y in zip(row, col, strict=True)), ZERO) for col in zip(*B)]
        for row in A
    ]


def stabilizer(coeff, tensor):
    cols = [P.sparse_column(P.lie_derivative(v, tensor)) for v in lie]
    evaluated = [
        {j: p(*AT) for j, p in col.items() if p(*AT)}
        for col in cols + [P.sparse_column(tensor)]
    ]
    param = [
        P.sparse_column(
            V.combine(
                {
                    j: p.derivative(i)(*AT)
                    for j, p in enumerate(coeff)
                    if p.derivative(i)(*AT)
                },
                E,
            )
        )
        for i in range(4)
    ]
    samples = [
        rank_certificate(z) for z in (evaluated[:15], evaluated, evaluated + param)
    ]
    assert [x["rank"] for x in samples] == [12, 13, 15]
    vectors = syzygies(cols)
    M = [lie_matrix(v) for v in vectors]
    assert all(
        not x for i, r in enumerate(M[0]) for j, x in enumerate(r) if i != 2 or j == 2
    )
    assert M[0][2][3] == 1
    for A, B in combinations(M, 2):
        assert multiply(A, B) == multiply(B, A)

    def trace(A):
        return sum((A[i][i] for i in range(5)), ZERO)

    gram = flint.fmpq_mat([[trace(multiply(A, B))(*AT) for A in M[1:]] for B in M[1:]])
    assert gram.det() == 609280
    return dict(
        point=list(AT),
        G=samples[0],
        H=samples[1],
        family=samples[2],
        basis=[list(map(str, v)) for v in vectors],
        shear_row=list(map(str, M[0][2])),
        trace_minor=str(gram.det()),
    )


def simultaneous_fixed_locus():
    """Restrict the old S-fixed model to the shear, Jacobi and both Pfaffians."""
    ids = fixed.FIXED
    assert ids == [19, 34, 43, 45, 52, 54, 62, 64, 73, 75, 77, 82, 93, 95, 97, 102]
    columns = [P.sparse_column(P.lie_derivative(lie[11], E[i])) for i in ids]
    assert L.rank(columns) == 8
    variables = S.symbols("b d f h m n o p")
    b, d, f, h, m, n, o, p = variables
    vector = [0, b, 0, d, -d, f, 0, h, 0, 0, n, m, m, n, o, p]
    ring = flint.fmpq_mpoly_ctx.get(tuple(map(str, variables)))
    components = [flint.fmpq_mpoly(str(x), ring) for x in vector]
    val = V.combine(dict(zip(ids, components, strict=True)), E)
    assert not P.sparse_column(P.lie_derivative(lie[11], val))
    polys = P.sparse_column(P.linearized(val, val))
    relations = list(polys.values())
    for i in [3, 4]:
        relations.extend(pfaffian(val, 0, 1, 2, i).values())
    syms = dict(zip(map(str, variables), variables, strict=True))
    equations = [S.sympify(str(x), locals=syms) for x in relations]
    G = S.groebner(equations, *variables, order="grlex", domain=S.QQ)
    tests = [
        (3 * d - n) ** 2,
        (3 * m + n) ** 2,
        n * (b - h),
        n**2 * (2 * h + o),
        (b - h) * (f - o - p),
        (2 * h + o) * (2 * b + f - p),
    ]
    assert all(not G.reduce(x)[1] for x in tests)
    for u in [b - h, f - o - p]:
        for v in [2 * h + o, 2 * b + f - p]:
            assert S.Matrix([u, v]).jacobian(variables).rank() == 2
    sub = {d: n / 3, m: -n / 3, b: -o / 2, h: -o / 2}
    assert all(not S.expand(x.xreplace(sub)) for x in equations)
    linear = [S.sympify(x).xreplace(sub) for x in vector]
    assert S.Matrix(linear).jacobian(variables).rank() == 4
    fixed_sub = dict(zip(fixed.X, linear, strict=True))
    primes = [6, 7, 8, 9]
    for j in primes:
        assert all(
            not S.expand(fixed.sym(x).xreplace(fixed_sub))
            for x in fixed.PRIME_DATA[j - 1]
        )
    return dict(
        indices=ids,
        shear_rank=8,
        kernel=list(map(str, vector)),
        groebner_size=len(G),
        members=list(map(str, tests)),
        four_plane=list(map(str, linear)),
        containing_primes=primes,
    )


def compute():
    _, co, den = model()
    coeff, tensor, source = restore(co, den)
    return dict(
        family=source,
        stabilizer=stabilizer(coeff, tensor),
        fixed_locus=simultaneous_fixed_locus(),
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
    print("PASS: the polar family is a common divisor of Z_0 and Z_1")
