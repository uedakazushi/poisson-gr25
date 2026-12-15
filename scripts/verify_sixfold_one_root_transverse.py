#!/usr/bin/env python3
"""Escape curves for all thirteen remaining one-root axis families in Gr(2,5)."""
from argparse import ArgumentParser
from functools import cache
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as S

import polyvectors as P
import verify_sixfold_one_root_axes as axes
from verify_sixfold_t2_pair import br, combo, matrix

HERE = Path(__file__).resolve().parent
DEST = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "sixfold_one_root_transverse.json"
SOURCE = axes.DEST
a, b, c, d, e, f = variables = S.symbols("a b c d e f")
# Polyvectors P.B[k] are exterior products of the 24 sl5 fields.
# Each row is a list of their indices followed by the corresponding coefficients.
DIRECTIONS = {
    18: ([154, 110, 152, 14, 76, 75, 131, 66, 36],
         [3*c, 12*c, 6*c, -6*a, 10*b, 6*a, -3*c, 3*c, 10*b]),
    19: ([146, 88], [2*a, c-2*b]),
    21: ([114, 88], [a, c]),
    26: ([210], [1]),
    27: ([210], [1]),
    28: ([210], [1]),
    30: ([34, 13], [2*(c-d), b+c+d]),
    31: ([34, 13], [-2*d, c+d]),
    35: ([156, 89], [-3*(b-c+d), a]),
    36: ([156, 89], [-3*(b-c), a]),
    37: ([156, 89], [-3*b+3*c-2*d, a]),
    38: ([180, 156, 89, 100],
         [6*e*(c+d), -3*(c+d)*(2*b-5*c+3*d), -2*a*(3*c-d), 8*a*e]),
    39: ([180, 156, 89, 100],
         [6*e*(b-c+d), 3*(b-c+d)*(3*b+c-3*d), -2*a*(3*b+c-d), 8*a*e]),
}
SECOND = {18: ([77, 143], [100*b, 90*c])}


@cache
def basis(n):
    return axes.space(n)[0]


def terms(spec, weight, axis):
    indices, coefs = spec
    assert len(indices) == len(coefs)
    out, info = [], []
    for k, c0 in zip(indices, coefs):
        u, v = P.gpairs[k]
        (i, j), (r, s) = P.labels[u], P.labels[v]
        assert axis[i]-axis[j]+axis[r]-axis[s] == weight
        out.append((S.sympify(c0), P.B[k]))
        info.append([k, str(c0), u, v])
    return out, info


def check_curve(terms_by_degree, relations):
    # q itself was verified by verify_sixfold_one_root_axes.py.
    cert = []
    for degree in range(1, 2*(len(terms_by_degree)-1)+1):
        rows = {}
        for i, j in combinations_with_replacement(range(len(terms_by_degree)), 2):
            if i + j != degree:
                continue
            for u, g in terms_by_degree[i]:
                for v, h in terms_by_degree[j]:
                    rows = P.add(rows, br(g, h), u*v*(1 if i == j else 2))
        distinct = {S.expand(w) for w in rows.values()} - {S.Integer(0)}
        for w in distinct:
            assert relations and S.reduced(w, relations, *variables, domain="QQ")[1] == 0
        cert.append(len(distinct))
    return cert


def verify(n, axis, indices, i, row):
    x = S.symbols(f"x:{len(indices)}")
    equations = S.sympify("[" + row["ideal"].replace("^", "**") + "]")
    linear = [u for u in equations if S.Poly(u, *x).total_degree() == 1]
    mat = S.Matrix(linear).jacobian(x)
    base = S.Matrix.hstack(*mat.nullspace())
    free = [j for j in range(len(x)) if j not in mat.rref()[1]]
    assert base[free, :] == S.eye(len(free))
    names = variables[:len(free)]
    values = base * S.Matrix(names)
    sub = dict(zip(x, values))
    rel = [S.expand(u.xreplace(sub)) for u in equations if u not in linear]
    assert len(rel) <= 1
    sample = row["sample"]
    test = {t: sample[j] for t, j in zip(names, free)}
    assert list(values.xreplace(test)) == sample
    assert not any(u.xreplace(test) for u in rel)
    fields = [basis(n)[k] for k in indices]
    p = combo(sample, fields)
    q = [(v, combo(r, fields)) for v, r in zip(names, base.columnspace())]
    weight = {18: -3, 19: -2, 21: -2, 30: -1, 31: -1}.get(i, 3)
    direction, info = terms(DIRECTIONS[i], weight, axis)
    assert all(c0.free_symbols <= set(names) for c0, _ in direction)
    blocks = [q, direction]
    corr = []
    if i in SECOND:
        correction, corr = terms(SECOND[i], 2*weight, axis)
        assert all(c0.free_symbols <= set(names) for c0, _ in correction)
        blocks.append(correction)
    checks = check_curve(blocks, rel)
    tangent = combo([int(c0.xreplace(test)) for c0, _ in direction],
                    [g for _, g in direction])
    assert not br(p, tangent)
    orbit = [P.sparse_column(P.lie_derivative(v, p)) for v in P.vectors]
    ranks = [matrix(orbit).rank(), matrix(orbit + [P.sparse_column(tangent)]).rank()]
    assert ranks == [22, 23]
    print(n, i, weight, free, ranks, checks, flush=True)
    extra = dict(component=component18(p, tangent, blocks, test)) if i == 18 else {}
    return dict(**extra, axis=n, free=free, relation=list(map(str, rel)), weight=weight,
                linear=info, quadratic=corr, ranks=ranks, residues_before_reduction=checks)


def component18(p, tangent, blocks, test):
    ht = combo([int(c0.xreplace(test)) for c0, _ in blocks[2]],
               [g for _, g in blocks[2]])
    r = P.badd(P.badd(p, tangent), ht)
    assert not br(r, r)
    orbit = [P.sparse_column(P.lie_derivative(v, r)) for v in P.vectors]
    assert matrix(orbit).rank() == 23
    assert matrix(orbit + [P.sparse_column(r)]).rank() == 24
    assert not P.add(orbit[P.labels.index((1, 2))], orbit[P.labels.index((1, 4))], 6)
    prime = 65521
    assert S.isprime(prime)
    jac = P.rank_columns([br(r, v) for v in P.B], p=prime)
    assert jac == 228
    a0, a1, a4, a5 = P.variable(0), P.variable(1), P.variable(4), P.variable(5)
    line = P.add(a0, a4, 6)
    minor = P.add(P.mul(a0, a5), P.mul(a1, a4), -1)
    product = {P.Z: -1395264}
    for g in [line]*3 + [minor]*2:
        product = P.mul(product, g)
    assert P.bivector_pfaffian(r) == product
    return dict(orbit=23, scaled=24, stabilizer="E12+6E14", prime=prime,
                jacobian_rank=jac, pfaffian="-1395264*(x0+6*x4)^3*(x0*x5-x1*x4)^2")



def certificate():
    rows = {}
    data = json.loads(SOURCE.read_text())
    for key, record in data["axes"].items():
        for chart in record["charts"]:
            for i, row in chart["pieces"].items():
                if "transverse" in row:
                    continue
                assert int(i) not in rows
                rows[int(i)] = verify(int(key), record["axis"], chart["indices"], int(i), row)
    assert set(rows) == set(DIRECTIONS) == set(axes.SAMPLE)
    return rows


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(certificate(), sort_keys=True, indent=2) + "\n"
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text() == result
    print("All thirteen families have transverse Poisson curves.")
