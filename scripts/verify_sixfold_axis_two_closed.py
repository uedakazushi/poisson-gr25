#!/usr/bin/env python3
"""Closed orbits for axis 2 on Gr(2,5): nilpotent pencils and seven exceptions."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
from itertools import product
import json
from math import lcm
from pathlib import Path
import subprocess

from flint import fmpq_mat, fmpq_poly, fmpz_mat
import sympy as S

from polyvectors import add, badd, linearized, sparse_column, vf, wedge
from verify_sixfold_torus_multiroot import act, base, lin, rank, w

HERE = Path(__file__).resolve().parent
DEST = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "sixfold_axis_two_closed.json"

I, Z = S.eye(3), S.zeros(3)


def unit(i, j):
    return I[:, i] * I[j, :]


R, E, F, T = unit(0, 1), unit(1, 2), unit(0, 2), unit(2, 2)
J = R + E
MATS = [unit(i, j) for i, j in product(range(3), repeat=2)]
TR = [x for x in MATS if x.trace() == 0] + [S.diag(1, 1, -2), S.diag(1, 0, -1)]
b = S.Symbol("b")
H, H2, H3 = (1, 0), (0, -1), (1, 1)


def lowest(A, D, s, rev):
    """Twice P(A,D,s), with opposite columns when rev is true."""
    i, j = int(rev), 1 - int(rev)
    V = [add({}, u, -1) for u in vf(i, j)]
    K = [add(u, v, -1) for u, v in zip(vf(j, j), vf(i, i))]
    rows = [wedge(vf(k+2, l+2), V) for k, l in product(range(3), repeat=2)]
    other = [w(k+2, j, i, l+2) for k, l in product(range(3), repeat=2)]
    return badd(badd(lin(rows, 2*A + s*I), wedge(K, V), -s), lin(other, 2*D))


def side(rev):
    return ([lowest(A, Z, 0, rev) for A in MATS] +
            [lowest(Z, D, 0, rev) for D in TR] + [lowest(Z, Z, 1, rev)])


def coefficient(A, D):
    m = S.SparseMatrix(S.Matrix(list(A) +
        [D[i, j] for i, j in product(range(3), repeat=2) if i != j] +
        [D[1, 1], D[0, 0]-D[1, 1], 0]))
    assert D == sum([x*y for x, y in zip(m[9:17, :], TR)], Z)
    return m


def weight(v, h):
    return v[0]*h[0] + v[1]*h[1]


def grades(x):
    out = []
    for i in [2, 3]:
        u = act(i, i, x)
        value, = [a for a in range(-2, 3) if not sparse_column(badd(u, x, -a))]
        out.append(value)
    return tuple(out)


def project(groups):
    """Discard only constant linear combinations of earlier Jacobi equations."""
    rows = defaultdict(dict)
    k = 0
    for B, C in groups:
        for x in B:
            for y in C:
                for r, v in sparse_column(linearized(x, y)).items():
                    rows[r][k] = v
                k += 1
    M = S.SparseMatrix(len(rows), k, {(i, j): v for i, d in enumerate(rows.values())
                                      for j, v in d.items()})
    idx = M.T.to_DM().rref()[1]
    return M[list(idx), :]


@cache
def data():
    B, P, Q = base(True), side(False), side(True)
    assert rank(B + P + Q) == 90
    W = [[grades(x) for x in g] for g in (B, P, Q)]
    M = project([(P, B)])
    N = project([(P, Q), (B, B)])
    L = project([(Q, B)])
    U = project([(Q, Q)])
    assert [x.rows for x in (M, N, L, U)] == [98, 172, 98, 8]
    return W, M, N, L, U


def partial(M, p, width):
    """First tensor factor contracted with p."""
    rows = defaultdict(int)
    for (i, j), x in M.todok().items():
        q, r = divmod(j, width)
        if p[q]:
            rows[i, r] += x * p[q]
    return S.SparseMatrix(M.rows, width, dict(rows))


def pivots(M):
    F, r = fmpq_mat(M).rref()
    return [next(j for j in range(M.ncols()) if F[i, j]) for i in range(r)]


def choose(A, R0, C):
    return fmpz_mat([[A[i, j] for j in C] for i in R0])


def determinant(u, v):
    """Interpolate det(u+bv) from consecutive integer values, exactly over Q."""
    N = u.ncols()
    d = [int((u+w*v).det()) for w in range(N+1)]
    x, z, out = fmpq_poly([0, 1]), fmpq_poly([1]), fmpq_poly()
    for j in range(N+1):
        out += d[0]*z
        z = (x-j)*z / (j+1)
        d = [y-x for x, y in zip(d, d[1:])]
    return S.Poly.from_list([S.Rational(str(x)) for x in out.coeffs()[::-1]], b)


def pencil(B, off):
    """Maximum rank gain from off columns, except at listed roots."""
    u, w0 = [fmpz_mat([list(map(int, row)) for row in B.subs(b, j).tolist()]) for j in (0, 1)]
    v = w0-u
    assert all(B[i, j] == int(u[i, j]) + b*int(v[i, j]) for i, j in B.todok())
    m = u+7*v
    low = sorted(set(range(m.ncols())) - set(off))
    r = m.rank()-len(off)
    assert r >= 0
    if low:
        sub, subv = (choose(T0, range(m.nrows()), low) for T0 in (u, v))
        assert max((sub+j*subv).rank() for j in range(r+2)) == r
    else:
        assert r == 0
    g, ds = S.Poly(0, b), []
    for i in [0, 1]:
        rows = list(range(m.nrows()))[::1-2*i]
        cols = list(range(m.ncols()))[::1-2*i]
        M = choose(m, rows, cols)
        a = [rows[j] for j in pivots(M.transpose())]
        c = [cols[j] for j in pivots(M)]
        assert len(a) == len(c) == r + len(off)
        d = determinant(choose(u, a, c), choose(v, a, c))
        assert d.eval(7)
        g = g.gcd(d)
        ds.append(str(S.factor(d.as_expr())))
    return dict(off=len(off), other_rank=r, minors=ds), g.sqf_part().as_expr()


def matrices(A, D, h):
    W, M, N, _, _ = data()
    p = coefficient(A, D)
    K = partial(M, p, 54)
    bad = [i for i, x in enumerate(W[0]) if weight(x, h) < 0]
    d = min(weight(W[1][i], h) for i, j in p.todok())
    assert d >= 0
    for i in range(18):
        if weight(W[1][i], h) > d:
            p[i] = 0
    cols = [i for i, w0 in enumerate(W[2]) if weight(w0, h) < -d]
    L = partial(N[:, :324], p, 18)[:, cols]
    return K, bad, L, d


def describe(A, D, h):
    return dict(A=list(map(str, A)), D=list(map(str, D)), grade=h)


def trial(A, D, h):
    K, bad, L, d = matrices(A, D, h)
    assert L.rank() == L.cols
    clean = sorted(set(range(K.cols))-set(bad))
    assert K.to_DM().rank() == K[:, clean].to_DM().rank() + len(bad), (A, D, h)
    return dict(**describe(A, D, h), d=d, ranks=[K.to_DM().rank(), len(bad), L.cols])


def family(A, D, h=H, diagonal=False):
    K, bad, L, d = matrices(A, D, h)
    if diagonal:
        K, bad = K[:, bad], list(range(len(bad)))
    k, u = pencil(K, bad)
    if L.cols:
        l, v = pencil(L, list(range(L.cols)))
    else:
        l, v = {}, S.Integer(1)
    g = S.Poly(u*v, b).sqf_part()
    roots = g.ground_roots()
    assert len(roots) == g.degree()
    checked = []
    for x in sorted(roots):
        pair = A.subs(b, x), D
        if any(pair == spec for spec in exceptions()):
            checked.append(dict(special=str(x)))
        else:
            checked.append(trial(*pair, h))
    return dict(**describe(A, D, h), d=d, K=k, L=l, exceptional=str(S.factor(g.as_expr())),
                checked=checked)


def matker(M):
    red, piv = M.to_DM().to_field().rref()
    R0 = red.to_Matrix()
    cols = []
    for j in range(M.cols):
        if j in piv:
            continue
        v = S.SparseMatrix(M.cols, 1, {(k, 0): -R0[i, j] for i, k in enumerate(piv) if R0[i, j]})
        v[j] = 1
        cols.append(v*lcm(*(int(x.q) for x in v.todok().values())))
    return S.SparseMatrix(S.Matrix.hstack(*cols))


def equations(Y, V, u):
    _, _, n, z, t = data()

    def expand(B, c):
        out = [[] for i in range(B.rows)]
        for (i, j), x in B.todok().items():
            if c[j]:
                out[i].append(str(x)+"*"+c[j])
        return ["+".join(r) for r in out if r]

    def multiply(Y, V):
        return ["("+str(y)+")*("+str(v)+")" if y and v else "" for y in Y for v in V]

    return (expand((2*u).row_join(n[:, 324:]), ["("+str(v)+")" for v in V]+multiply(Y, Y))
            + expand(z, multiply(V, Y)) + expand(t, multiply(V, V)))


def exceptions():
    return [(R, J), (I+R, J), (I, R), (I+R, R), (R, R), (R+J, J), (I+R+J, J)]


def exceptional(A, D):
    W, M, N, _, _ = data()
    p = coefficient(A, D)
    ker = matker(partial(M, p, 54))
    X = S.symbols("x0:"+str(ker.cols+18))
    Y = ker * S.Matrix(X[:ker.cols])
    V = S.Matrix(X[ker.cols:])
    tests, grades_used = [], []
    for h in ([H, H2] if D == R else [H]):
        _, bad, L, d = matrices(A, D, h)
        assert L.rank() == L.cols
        lines = {S.cancel(Y[i]/S.Poly(Y[i], *X).LC()) for i in bad if Y[i]}
        assert lines
        tests.append(lines)
        grades_used.append([h, d, L.cols])
    common = set.intersection(*tests)
    products = common | {S.prod(f) for f in product(*(q-common for q in tests))}
    eq = equations(Y, V, partial(N[:, :324], p, 18))
    for test in sorted(products, key=str):
        code = ('ring r=0,(' + ','.join(map(str, X)) + '),dp;\noption(redSB);\nideal J=(' +
                str(test) + ')-1,' + ','.join(eq) + ';\nideal B=std(J);\nsize(B);dim(B);B[1];\n')
        res = subprocess.run(["Singular", "-q"], input=code, text=True, capture_output=True, check=True)
        lines = [s.strip() for s in res.stdout.splitlines() if s and not s.startswith("//")]
        assert lines == ["1", "-1", "1"], (A, D, res.stdout[:2000])
    return dict(**describe(A, D, grades_used), kernel=ker.cols, tests=sorted(map(str, products)), basis=[1])


def compute():
    data()
    print("Checked all coefficient spaces.", flush=True)
    families = [family(I+b*R, R), family(b*R, R), family(R+b*J, J),
                family(I+R+b*J, J), family(b*I+F+E.T, R),
                family(b*I+T, Z, H3, diagonal=True)]
    isolated = [trial(a*I+matrix, R, h) for a in (0, 1) for matrix, h in [(F, H), (E.T, H2)]]
    print("Checked six pencils.", flush=True)
    checks = [exceptional(A, D) for A, D in exceptions()]
    return dict(families=families, isolated=isolated, special=checks)


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(compute(), indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text() == result
    print("Verified closed orbit reduction for axis 2.")
