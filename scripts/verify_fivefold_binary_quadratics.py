#!/usr/bin/env python3
"""Quadrics on line zero with vanishing binary quartic.

Check equality of row spans of quadrics, generic lengths in this
linear section, and the residual Weyl tests on the two weight spaces.
"""

from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json
import sympy as S

from verify_fivefold_projective_roots import binary, L, W, lines, direc, CERTIFICATE

DEST = CERTIFICATE.with_name("fivefold_binary_quadratics.json")
x = S.symbols("a0:3 b0:3 c0:3 s t")
A, B, C = (S.Matrix(x[i:i+3]) for i in (0, 3, 6))
s, t = x[-2:]
D = B-C
H = S.Matrix([B[0]*C[1]-B[1]*C[0], 2*(B[0]*C[2]-B[2]*C[0]),
              B[1]*C[2]-B[2]*C[1]])


def source():
    line, indices = lines()[0]
    d = direc(*line[:2])
    _, info = binary(0, d, indices)
    jac = L.jacobi(indices)
    old = json.loads(CERTIFICATE.read_text())["0"]
    assert old["indices"] == indices and old["binary_forms"] == info["binary_forms"]
    assert old["jacobi"] == list(map(str, jac))
    assert [f["degree"] for f in info["binary_forms"]] == [4, 2, 2, 2, 0, 0]
    row = {i:S.Integer(0) for i in indices}
    cols = [v for f in info["binary_forms"][1:] for v in f["columns"]]
    for k, terms in zip(x, cols, strict=True):
        for i, value in terms:
            row[i] += S.Rational(value)*k
    sub = {S.Symbol(f"x{i}"):v for i, v in row.items()}
    return row, [S.expand(g.xreplace(sub)) for g in jac]


def span(rows, variables=x):
    mons = [u*v for u, v in combinations_with_replacement(variables, 2)]
    polys = [S.Poly(f, *variables, domain=S.QQ) for f in rows]
    assert all(p.is_zero or p.is_homogeneous and p.total_degree() == 2 for p in polys)
    return S.Matrix([[p.coeff_monomial(m) for m in mons] for p in polys])


def compare(left, right, ranks, variables=x):
    src, dst = span(left, variables), span(right, variables)
    both = src.col_join(dst)
    assert [src.rank(), dst.rank(), both.rank()] == ranks
    return dict(ranks=ranks, columns=list(both.rref()[1]))


def identities(eq):
    z = S.Symbol("z")
    vec = S.Matrix([1, z, z**2])
    product = S.Poly((A-B).dot(vec)*(A-2*B+C).dot(vec), z).all_coeffs()
    dsc = D[1]**2-4*D[0]*D[2]
    cases = [
        (B, [*(t*D), *((s-t)*D), t*(s+t), *(H+2*(s-t)*B)], 10),
        (2*B-C, [*((s-t)*D), *(H+(s-t)*B), dsc-2*t*(s+t)], 7),
    ]
    result = [compare(eq, product, [15, 5, 15])]
    for a, rhs, dim in cases:
        left = [f.xreplace(dict(zip(A, a))) for f in eq]
        result.append(compare(left, rhs, [dim]*3))
    return result


def lengths(eq):
    z = [1, 1, 0]
    points = [z+z+[2, 2, 0]+[0, 0],
              [2, 2, 0]+z+[0, 0, 0]+[S.Rational(1, 2)]*2,
              [0]*9+[1, 0], [0]*9+[1, -1]]
    ranks = []
    for pt in points:
        sub = dict(zip(x, pt))
        assert not any(S.Matrix(eq).subs(sub))
        jac = S.Matrix(eq).jacobian(x).subs(sub)
        ranks.append(jac.rank())
    assert ranks == [7, 7, 10, 7]
    assert jac[:, 3:6].is_zero_matrix and jac[:, 9] == jac[:, 10]
    obstruction = S.Matrix.hstack(*jac.T.nullspace()).T*S.Matrix(eq)
    restricted = obstruction.subs({v:0 for v in x if v not in B})
    u, v, w = B
    target = [u*u, u*v, v*v+2*u*w, v*w, w*w]
    report = compare(list(restricted), target, [5, 5, 5], tuple(B))
    gb = S.groebner(target, *B)
    assert all(not gb.reduce(i*j*k)[1] for i, j, k in combinations_with_replacement(B, 3))
    return dict(ranks=ranks, witnesses=[list(map(str, p)) for p in points],
                obstruction=report, lengths=[1, 1, 1, 5])


def normal_forms(row):
    a, b, c = S.symbols("a b c")
    output = []
    for k, w in enumerate([(2, 0, 0), (1, 1, 0)]):
        indices = [i for i in row if W[i] == w]
        subst = {**dict.fromkeys(x[:9], 0), A[k]:a, B[k]:b, C[k]:c}
        if k == 0:
            subst.update({s:0, t:0})
        assert all(not f.subs(subst) for i, f in row.items() if i not in indices)
        f = [row[i].subs(subst) for i in indices]
        if k == 0:
            assert f == [a-b, a, b, c]
            # The nonidentity signed permutation can land in the
            # hyperplane f0=f1-f2 only when a=c.
            assert S.expand(f[0]-f[3]+f[2]) == a-c
        else:
            assert f == [s, t-a/2, -t+a/2-b, -t-a/2, t+a/2-b, -c/2]
            assert [-f[0], f[3], f[4], f[1], f[2], f[5]] == [
                z.subs({s:-s, t:-t}) for z in f]
        output.append(dict(indices=indices, entries=list(map(str, f))))
    return output


def compute():
    row, eq = source()
    return dict(row={str(k):str(v) for k, v in row.items()},
                comparisons=identities(eq), section=lengths(eq), forms=normal_forms(row))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        DEST.write_text(json.dumps(data, indent=2)+"\n")
    else:
        assert data == json.loads(DEST.read_text())
    print("PASS: four components and only single weights in the zero-quartic section")
