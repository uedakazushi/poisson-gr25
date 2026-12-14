#!/usr/bin/env python3
"""Vertical positive solutions on q=z=0, h=1 over Q(kappa).

Combine rows by exact elimination with coefficients in Q[kappa].
The four standard-basis tests give two containments and two ideal
quotients, including all small residual pieces in this chart.
"""

from argparse import ArgumentParser
import json

import flint

from verify_fivefold_omega8_model import (
    model,
    Q,
    P,
    V,
    ctx,
    X,
    Z,
    E,
    pfaffian,
    lie,
    L as Lin,
)
from verify_fivefold_qstar_pf_bound import run_singular

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_rankone.json")
IDS = (0, 1, 2, 3, 8, 5, 17, 9, 20, 11, 19, 15, 16, 18, 12, 22)
a, c, d, u, v, A, B, n, t, h, s, e, f, q, z, y = (X[j] for j in IDS)
k = X[28]
L = k - 1


def matrow(p):
    """Separate each coefficient in kappa (the last variable)."""
    out = {}
    for m, c in p.to_dict().items():
        out.setdefault(m[:-1], {})[m[-1]] = c
    return {
        m: flint.fmpq_poly([d.get(i, 0) for i in range(max(d) + 1)])
        for m, d in out.items()
    }


def poly(row):
    return ctx.from_dict(
        {m + (j,): c for m, p in row.items() for j, c in enumerate(p.coeffs()) if c}
    )


def red(row, x, pivot):
    c = row[x]
    w = pivot[x]
    g = w.gcd(c)
    c = c // g
    w = w // g
    new = {m: r * w for m, r in row.items()}
    for m, p in pivot.items():
        if m in new:
            new[m] -= c * p
        else:
            new[m] = -c * p
        if not new[m]:
            del new[m]
    assert x not in new
    return new


def norm(row):
    if not row:
        return row
    d = None
    for p in row.values():
        d = p if d is None else d.gcd(p)
        if d.is_one():
            break
    c = row[max(row)].leading_coefficient() / d.leading_coefficient()
    return {m: (r // d) / c for m, r in row.items()}


def rref(g, order=lambda m: m):
    """Eliminate over Q(kappa), cancelling the content of nonzero rows."""
    rows = [matrow(p) for p in g if p]
    pivot = {}
    for row in sorted(rows, key=len):
        while row:
            x = max(row, key=order)
            if x not in pivot:
                pivot[x] = norm(row)
                break
            row = red(row, x, pivot[x])
    out = {}
    for x, row in sorted(pivot.items(), key=lambda t: order(t[0])):
        for y, p in out.items():
            if y in row:
                row = red(row, y, p)
        out[x] = norm(row)
    return [poly(row) for row in out.values()]


def wt(m):
    return sum(m[:28]) + sum(m[22:28])


def grade(equations):
    # Replace the cubic equations by relations modulo the quadrics.
    assert all(
        {wt(m) for m in p.to_dict()} == {2 if j < 10 else 3}
        for j, p in enumerate(equations)
    )
    quadrics = rref(equations[:10])
    products = [p * X[i] for p in quadrics for i in IDS if i < 22]

    def pivot(p):
        return max(m[:-1] for m in p.to_dict())

    skip = {pivot(p) for p in rref(products)}
    cubics = [p for p in rref(products + equations[10:]) if pivot(p) not in skip]
    assert (len(quadrics), len(cubics)) == (10, 43)
    return quadrics + cubics


def subst(equations, values):
    target = X.copy()
    for j, p in values.items():
        target[j] = Z + p
    return [r for p in equations if (r := p.compose(*target))]


def rescale(p):
    # u=s²U, v=V/s, A=alpha/s, B=s² beta, d=s d', f=s F.
    terms = {}
    for m, r in p.to_dict().items():
        j = list(m)
        j[19] += 2 * m[3] - m[8] - m[5] + m[16] + 2 * m[17] + m[2]
        terms[tuple(j)] = r
    wt = min(j[19] for j in terms)
    return ctx.from_dict({j[:19] + (j[19] - wt,) + j[20:]: r for j, r in terms.items()})


def membership(equations, relations):
    basis = rref(equations)
    assert len(rref(basis + relations)) == len(basis)
    return dict(
        rank=len(basis),
        relations=list(map(str, relations)),
        sha256=Q.digest_polynomials(basis),
    )


def nonzero_s(equations):
    eq = [rescale(p) for p in equations]
    C = 2 * n * e - 3 * v * B / 2
    D = 2 * n * f - 3 * u * A / 2
    aux = v * (n + 4) * (B + 2)
    relation = u * A - v * B + 2 * n * (e - f)
    first = membership(eq, [c - C, d - D, relation, aux])
    eq = subst(eq, {1: C, 2: D})
    Y = (
        -(u**2) * s**4
        + u * v * s
        - v * B * (n + 1) * s
        + (n + 1) * (2 * n * e + n + 1) * s
    )
    second = membership(eq, [y - Y - s * aux])
    eq = subst(eq, {22: Y})
    N = (n + 2) * (n + 4)
    third = membership(eq, [N * (A + 2), N * (B + 2)])
    return eq, [first, second, third]


def standard(equations, relations, variables, expected, cover=None):
    polys = rref(equations)

    def fmt(seq):
        return ",".join(map(str, seq))

    script = f"""
    ring R=(0,{k}),({fmt(variables)}),dp;
    option(redSB);
    ideal G=std(ideal({fmt(polys)}));
    "basis",size(G),dim(G);
    ideal K={fmt(relations)};
    """
    if cover is None:
        script += '"remainders",size(reduce(K,G));\n'
    else:
        script += """
        ideal H=std(quotient(G,K));
        "quotient",size(H),dim(H),size(reduce(H*K,G));
        """
        for j, gen in enumerate(cover):
            script += f"ideal C{j}=ideal({fmt(gen)});\n"
        target = (
            "C0"
            if len(cover) == 1
            else "intersect(" + fmt(f"C{i}" for i in range(len(cover))) + ")"
        )
        script += f"ideal J=std({target});\n"
        script += '"cover",size(reduce(J,H)),size(reduce(H,J));\n'
    lines = run_singular(script + '"END";\nquit;\n')
    assert lines == [p.split() for p in expected + ["END"]], lines
    return dict(
        variables=list(map(str, variables)),
        equations=len(polys),
        equations_sha256=Q.digest_polynomials(polys),
        relations=list(map(str, relations)),
        cover=[list(map(str, r)) for r in cover or []],
        singular=lines,
    )


def zero_s(equations):
    graph = [
        n + 4,
        v,
        c + 2 * e,
        d - 4 * f,
        y + u * u,
        8 * f + u * A,
        32 * e - 32 * L + u * A * A,
        64 * a - u * A**3 - 32 * (3 - k) * u + 32 * k * A + 32 * B,
    ]
    common = [u, d, y, 2 * a - (k - 2) * v + (e + 1) * A + B, c - (n + 2) * e]
    pieces = [
        [n + 4, e - L, B, f],
        [n + 2, 2 * e - L, v, f],
        [n, e, v, B, A * f - 2 * L],
        [n - 4, e, v, B, f],
        [n + 1, e, v, B, f],
    ]
    return standard(
        subst(equations, {19: 0}),
        graph,
        [a, c, d, u, v, A, B, n, e, f, y],
        ["basis 53 3", "quotient 31 2 0", "cover 0 0"],
        [common + gen for gen in pieces],
    )


def ordinary(eq):
    # The two alternatives R1 and R2 at alpha=beta=-2.
    eq = subst(eq, {5: -2, 17: -2, 3: v + n * (e - f)})
    g = L * n + 2 * (e + f)
    p = (
        2 * a * s
        + (k - 2) * ((v + n * (e - f)) * s**3 - v)
        - 2 * (2 * e + 1)
        - 2 * s**3 * (2 * f + 1)
        + (v + n * (e - f)) * s**3
        + v
    )
    return standard(
        eq,
        [(n - 2) * g, (n - 2) * p],
        [a, v, n, e, f, s],
        ["basis 2 5", "remainders 0"],
    )


def minus_two(eq):
    eq = subst(eq, {9: -2, 15: f + (u * A - v * B) / 4})
    return standard(
        eq,
        [A + 2, B + 2],
        [a, u, v, A, B, f, s],
        ["basis 7 3", "quotient 6 1 0", "cover 0 0"],
        [[u, v, f, A - 6, B - 6, 3 * s**3 + a * s + 3]],
    )


def minus_four(eq):
    eq = rref(subst(eq, {9: -4, 15: f + (u * A - v * B) / 8}))
    eq = [p // s ** min(m[19] for m in p.to_dict()) for p in eq]
    D = A * A * B * B - 24 * A * B - 32 * (A + B) - 48
    graph = [
        D * f + 4 * L * (B + 2) * (A * B + 4 * A + 4),
        D * v - 32 * L * (A + 2) ** 2,
        D * u - 32 * L * (B + 2) ** 2,
        D * (2 * a * s + A + B * s**3 - (k - 2) * (v - u * s**3))
        - 16 * L * (A + 2) * (B + 2) * (A + B * s**3),
    ]
    return standard(eq, graph, [a, u, v, A, B, f, s], ["basis 26 3", "remainders 0"])


def small_graphs():
    # At n=0 dilate by A. In the last graph dilate by s.
    for N, ee, vv, BB, AA, ff, hh in (
        (-4, L, v, 0, A, 0, 1),
        (-2, L / 2, 0, B, A, 0, 1),
        (0, 0, 0, 0, A * A, 2 * L, A),
        (4, 0, 0, 0, A, 0, 1),
        (-1, 0, 0, 0, A, 0, 1),
    ):
        yield [
            ((k - 2) * vv - (ee + 1) * AA - BB) / 2,
            (N + 2) * ee,
            0,
            0,
            vv,
            AA,
            BB,
            N * hh,
            0,
            hh,
            0,
            ee,
            ff,
            0,
            0,
            0,
        ]
    yield [
        -3 * (s**3 + 1),
        0,
        0,
        0,
        0,
        6,
        6 * s**3,
        -2 * s,
        -2 * s * s,
        s,
        s * s,
        0,
        0,
        0,
        0,
        s**3,
    ]


def orbit_minor(tensor, index):
    """Choose at kappa=2 and parameter 1, then compute the full determinant."""
    cols = [P.sparse_column(P.lie_derivative(field, tensor)) for field in lie] + [
        P.sparse_column(tensor)
    ]
    val = [1] * len(X)
    val[28] = 2
    span = Lin.Span()
    for i, col in enumerate(cols):
        span.add({j: p(*val) for j, p in col.items()}, i)
    assert len(span) >= 14
    columns = span.selected[:14]
    keys = list(span.pivots)[:14]
    matrix = [[cols[j].get(key, Z) for j in columns] for key in keys]
    previous = ctx.constant(1)
    for i in range(13):
        pivot = matrix[i][i]
        assert pivot
        for l in range(i + 1, 14):
            for j in range(i + 1, 14):
                num = pivot * matrix[l][j] - matrix[l][i] * matrix[i][j]
                assert not num % previous
                matrix[l][j] = num // previous
        previous = pivot
    value = matrix[-1][-1]
    factor = {2: A**7, 3: ctx.constant(1), 4: ctx.constant(1), 5: s**44}[index]
    scalar = value // factor
    assert scalar and value == scalar * factor
    assert all(not any(m[:-1]) for m in scalar.to_dict())
    return dict(
        rows=[[p, list(m)] for p, m in keys],
        columns=columns,
        monomial=str(factor),
        scalar=str(scalar),
    )


def verify_graphs(equations, coeff):
    data = []
    for values in small_graphs():
        target = X.copy()
        for j, p in zip(IDS, values, strict=True):
            target[j] = Z + p
        assert all(not p.compose(*target) for p in equations)
        restore = [p.compose(*target) for p in coeff]
        tensor = V.combine({j: p for j, p in enumerate(restore) if p}, E)
        assert not P.sparse_column(P.linearized(tensor, tensor))
        for j in (3, 4):
            assert not any(pfaffian(tensor, 0, 1, 2, j).values())
        data.append(
            dict(
                parameters=[str(target[j]) for j in IDS],
                restoration_sha256=Q.digest_polynomials(restore),
            )
        )
        if len(data) > 2:
            data[-1]["orbit_minor"] = orbit_minor(tensor, len(data) - 1)
    return data


def compute():
    equations, coeff, _ = model()
    eq = subst(grade(equations), {18: 0, 12: 0, 11: 1, 20: n * s})
    data = dict(s_zero=zero_s(eq))
    eq, data["elimination"] = nonzero_s(eq)
    data.update(
        ordinary=ordinary(eq),
        minus_two=minus_two(eq),
        minus_four=minus_four(eq),
        small_graphs=verify_graphs(equations, coeff),
    )
    return data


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
    print("PASS: vertical chart h=1, four main loci and six residual graphs")
