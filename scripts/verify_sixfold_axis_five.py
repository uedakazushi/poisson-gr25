#!/usr/bin/env python3
"""Gr(2,5), no two-component lc degeneration for weights (-1,-1,1,1,0)."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement as cwr, product
import json
from math import lcm
from pathlib import Path
import subprocess
import sympy as S

from polyvectors import badd, bivector_pfaffian, linearized, sparse_column
from verify_sixfold_torus_multiroot import act, base, lin, null, rank, raw, terms, w
from verify_sixfold_torus_221 import polynomials
import verify_sixfold_torus_nonroot as nr

HERE = Path(__file__).resolve().parent
DEST = (
    (HERE.parent / "certificates") if HERE.name == "scripts" else HERE
) / "sixfold_axis_five.json"
POS = [w(i, 4, j, 4) for i, j in product((0, 1), (2, 3))]
NEG = [w(4, i, 4, j) for i, j in product((0, 1), (2, 3))]
E = (1, 0, 0, 0)
I = (1, 0, 0, 1)
N = (0, 1, 0, 0)
CASES = [
    (E, E),
    (E, I),
    (E, N),
    (E, (0, 0, 1, 0)),
    (E, (0, 1, 1, 0)),
    (E, (0, 0, 0, 1)),
    (I, E),
    (I, I),
    (I, N),
    (I, (1, 1, 0, 1)),
]


def common(p, q):
    v = base(False)
    return null(v, [sparse_column([*linearized(y, p), *linearized(y, q)]) for y in v])


def jacobi(v):
    # Last coordinate is one.
    M, r = raw(v).rref()
    z = S.symbols("a0:" + str(len(v) - 1)) + (S.Integer(1),)
    mon = [z[i] * z[j] * (1 if i == j else 2) for i, j in cwr(range(len(v)), 2)]
    return z[:-1], [
        sum(S.Rational(str(M[i, j])) * mon[j] for j in range(len(mon)) if M[i, j])
        for i in range(r)
    ]


def orbit(i, v):
    if i == 5:
        a = act(0, 1, v)
        b = act(2, 3, v)
        c = badd(act(0, 0, v), act(2, 2, v), -1)
        d = badd(badd(act(0, 0, v), act(1, 1, v), -1), v, -1)
        return [a, b, c, d]
    assert i == 7
    a = badd(act(0, 1, v), act(3, 2, v), -1)
    b = badd(act(1, 0, v), act(2, 3, v), -1)
    c = badd(badd(act(0, 0, v), act(1, 1, v), -1), badd(act(3, 3, v), act(2, 2, v), -1))
    return [a, b, c]


def minors(i, v, b):
    # Column independence is necessary for a one-dimensional projective stabilizer.
    z, eq = jacobi(v + [b])
    ob = orbit(i, b)
    assert all(not sparse_column(t) for t in ob)
    n = len(ob)
    R = S.Matrix(terms([q for y in v for q in orbit(i, y)]))
    # Select rows spanning the coefficient matrix over Q.
    rows = R.T.rref()[1]
    R = R[list(rows), :]
    X = S.Matrix(
        len(rows), n, lambda j, k: sum(z[l] * R[j, n * l + k] for l in range(len(z)))
    )
    cmd = "\n".join(
        [
            f"ring r=0,({polynomials(z)}),dp;",
            "option(redSB);",
            f"ideal j={polynomials(eq)};",
            "ideal g=std(j);",
            f"matrix A[{X.rows}][{X.cols}]={polynomials(list(X))};",
            f"ideal M=minor(A,{n},g);",
            '"DATA";size(g);dim(g);size(M);"DONE";quit;',
        ]
    )
    t = subprocess.run(
        ["Singular", "-q"], input=cmd, text=True, capture_output=True, check=True
    )
    log = t.stdout + t.stderr
    assert "DONE" in log and not any(
        x in log for x in ("?", "error", "halt", "FAIL")
    ), log
    result = [int(x) for x in log.split("DATA")[1].split("DONE")[0].split()]
    assert result == ([112, 4, 0] if i == 5 else [103, 3, 0])
    return dict(
        coefficients=len(eq),
        orbit_matrix=[X.rows, n],
        standard_basis=result[0],
        dimension=result[1],
        remaining_minors=result[2],
    )


def constant_cases():
    checks = []
    for i, (x, y) in enumerate(CASES):
        p, q = lin(POS, x), lin(NEG, y)
        v = common(p, q)
        H = [linearized(k, l) for k, l in cwr(v, 2)]
        r = rank(H)
        r2 = rank(H + [linearized(p, q)])
        row = dict(positive=x, negative=y, kernel=len(v), ranks=[r, r2])
        if i in (5, 7):
            assert r2 == r
            row.update(minors(i, v, badd(p, q)))
        else:
            assert r2 == r + 1
        checks.append(row)
        print("Checked pair", i + 1, row, flush=True)
    return checks


def pencil():
    p = lin(POS, I)
    v = base(False)
    v = null(v, [sparse_column(linearized(y, p)) for y in v])
    assert len(v) == 19
    R = S.Matrix(terms([linearized(q, y) for q in (NEG[0], NEG[3]) for y in v]))
    M = R[:, :19]
    N0 = R[:, 19:]
    t = S.symbols("t")
    A = M + t * N0
    assert S.Matrix.vstack(M, N0).rank() == 12
    L = A.subs(t, -1)
    rows, cols = L.T.rref()[1], L.rref()[1]
    D = A.extract(rows, cols).det(method="domain-ge")
    assert not S.expand(D + 200 * t * (t - 1) ** 8)
    a = common(p, lin(NEG, (1, 0, 0, -1)))
    assert len(a) == 7
    H = [linearized(k, l) for k, l in cwr(a, 2)]
    ranks = [rank(H), rank(H + [linearized(p, NEG[j]) for j in [0, 3]])]
    assert ranks == [16, 18]
    return dict(rows=rows, cols=cols, minor=str(S.factor(D)), kernel=7, ranks=ranks)


def compatibility(v, groups, positive):
    lookup = {}
    for i, j in set().union(*map(set, groups)):
        q = w(i, 4, j, 4) if positive else w(4, i, 4, j)
        lookup[(i, j)] = S.Matrix(terms([linearized(y, q) for y in v]))
    out = []
    for idx in groups:
        M = S.Matrix.vstack(*(lookup[k] for k in idx))
        ns = M.nullspace()
        if ns and any(r[0] for r in ns):
            assert len(ns) <= 2
            al = [lin(v, [int(y * lcm(*(t.q for t in x))) for y in x]) for x in ns]
            # On a pencil, four values suffice for the homogeneous cubic Pfaffian.
            if len(al) == 2:
                al.extend([badd(al[0], al[1], s) for s in (1, -1)])
            assert all(not bivector_pfaffian(a) for a in al)
            out.append(dict(indices=idx, dimension=len(ns)))
    return out


def limits():
    out = []
    for perm in nr.orders:
        v = [lin(nr.root, nr.sign(perm)), *nr.tor]
        groups = list(combinations([(0, 1), (0, 3), (1, 2), (2, 3)], 3))
        for pos in (True, False):
            for row in compatibility(v, groups, pos):
                out.append(dict(order=perm, positive=pos, **row))
    assert len(out) == 16 and all(
        not x["positive"] and x["dimension"] == 1 for x in out
    )
    count = len(out)
    for i, (perm, p, q, s, _) in enumerate(nr.representatives("D", nr.strata("D")[0])):
        if i == 3:
            continue
        v = [
            nr.point("D", perm, p, q, s, val)
            for val in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
        ]
        v = [v[0]] + [badd(y, v[0], -1) for y in v[1:]]
        groups = [(k,) for k in product((0, 1), (2, 3))]
        for pos in (True, False):
            for row in compatibility(v, groups, pos):
                out.append(dict(family=f"D{i}", positive=pos, **row))
    assert len(out) == count + 2 and all(
        not x["positive"] and x["family"] == "D1" and x["dimension"] == 2
        for x in out[count:]
    )
    return out


def compute():
    assert rank([*POS, *NEG, *base(False)]) == 52
    for W in (POS, NEG):
        assert all(not sparse_column(linearized(y, z)) for y, z in cwr(W, 2))
    return dict(pairs=constant_cases(), pencil=pencil(), noncartan_kernels=limits())


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    opts = ap.parse_args()
    assert __debug__
    text = json.dumps(compute(), indent=2, sort_keys=True) + "\n"
    if opts.write:
        DEST.write_text(text)
    assert DEST.read_text() == text
    print("Verified axis five obstruction, degrees 1 and 2.")
