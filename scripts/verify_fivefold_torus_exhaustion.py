#!/usr/bin/env python3
"""Exhaust the reduced rank-two torus locus on the fivefold.

Polynomial graph ideals and Jacobi coefficient ideals are constructed here.
The Singular calls over QQ use elimination, intersection and normal forms.
They do not require a primary decomposition or a primality test.
"""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
from hashlib import sha256
from math import gcd
from pathlib import Path
import subprocess
import json
import sympy as s
import verify_fivefold_rank_two_tori as F
import verify_intrinsic_fivefold as A
import verify_fivefold_e_zero_components as EC
import verify_fivefold_qstar_open_fourteen as O

B = F.AB
CERTIFICATE = (
    Path(__file__).resolve().parents[1] / "certificates/fivefold_torus_exhaustion.json"
)
W = F.characters()
m, n, p, q, U, V = s.symbols("m n p q u v")


def primitive(x):
    return tuple(t // (gcd(*x) or 1) for t in x)


def orbit(x):
    i, j, k = map(abs, primitive(x))
    return (max(i, j), min(i, j), k)


def ids(name):
    d = tuple(map(int, name))
    return [
        i
        for i, w in enumerate(W)
        if not any(w) or primitive(w) in [d, tuple(-k for k in d)]
    ]


def jacobi(I):
    mons = list(combinations_with_replacement(I, 2))
    rows = defaultdict(dict)
    for r, (i, j) in enumerate(mons):
        for h, c in B.pair(i, j).items():
            rows[h][r] = (1 if i == j else 2) * s.Rational(str(c))
    M = s.SparseMatrix(
        len(rows),
        len(mons),
        dict(((i, j), c) for i, a in enumerate(rows.values()) for j, c in a.items()),
    )
    piv = M.T.rref()[1]
    L = s.Matrix([s.Symbol("x%d" % i) * s.Symbol("x%d" % j) for i, j in mons])
    return list(M[list(piv), :] * L)


@lru_cache(None)
def zero():
    I = ids("000")
    assert I == [19, 45, 52, 62, 77, 82, 93, 95]
    K = (
        s.Matrix(
            [
                [1, 2, 1],
                [0, -2, 0],
                [0, -4, -2],
                [-1, -2, -1],
                [-2, -4, 0],
                [2, 0, 0],
                [0, 2, 0],
                [0, 0, 2],
            ]
        )
        / 2
    )
    # The common radical of the polarizations in the maximal torus space.
    M = s.Matrix.vstack(
        *[s.hessian(f, [s.Symbol("x%d" % i) for i in I]) for f in jacobi(I)]
    )
    assert M * K == s.zeros(M.rows, 3) and M.rank() == 5 and K.rank() == 3
    return [K * s.Matrix([m, n, p]) + q * s.Matrix(a + [0] * 3) for a in A.RAYS]


def planes(I):
    return [
        s.Matrix([X[ids("000").index(i)] if i in ids("000") else 0 for i in I])
        for X in zero()
    ]


@lru_cache(None)
def roots(name):
    I = ids(name)
    Ds = [M[I, I] for M in B.A.lie_actions(5)]
    plus = [
        M for M in Ds if any(M) and all(W[I[i]][0] > W[I[j]][0] for i, j in M.todok())
    ]
    minus = [
        M for M in Ds if any(M) and all(W[I[i]][0] < W[I[j]][0] for i, j in M.todok())
    ]
    assert len(plus) == len(minus) == 1
    E, D = plus[0], minus[0]
    assert E**5 == D**5 == s.zeros(len(I))
    return E, D


def exp(M, u):
    return sum((u**k * M**k / s.factorial(k) for k in range(1, 5)), s.eye(M.rows))


def root_data(label):
    name = "100" if label == "long" else "110"
    I = ids(name)
    E, D = roots(name)
    forms = planes(I)
    if name == "100":
        return [
            (j, (exp(D, V) * exp(E, U) * a).applyfunc(s.expand))
            for j, a in enumerate(forms)
        ], []
    assert I[0] == 7 and I[1] == 10 and I[-1] == 125 and D[1, 0] == 1
    Q = (exp(D, U) * s.Matrix([s.Symbol("x%d" % i) for i in I]))[-1]
    quartic = [s.expand(Q).coeff(U, k) for k in range(5)]
    assert quartic[4] == s.Symbol("x7")
    closed = [j for j, y in enumerate(forms) if not (exp(E, U) * y)[0].expand()]
    assert closed == [3, 4, 5, 6]
    if label == "closed":
        return [
            (j, (exp(D, V) * exp(E, U) * forms[j]).applyfunc(s.expand)) for j in closed
        ], quartic
    assert label == "open"
    forms.append((m * B.vector(B.value(B.X, q)) + n * B.vector(B.Y))[I, :])
    forms.append(
        s.Matrix.hstack(*[B.vector(k) for k in F.families()[2][1]])[I, :]
        * s.Matrix([m, n, p, q])
    )
    data = []
    for j, y in enumerate(forms):
        if j in closed:
            continue
        z = (exp(E, U) * y).applyfunc(s.expand)
        k = q if j < 8 else m
        assert z[0].diff(k) != 0 and not z[0].diff(k, 2)
        x = z.subs(k, (1 - z[0].subs(k, 0)) / z[0].diff(k)).applyfunc(s.cancel)
        val = -x[1] / D[1, 0]
        X = (exp(D, val) * x).applyfunc(s.cancel)
        if j == 8:
            X = X.applyfunc(lambda a: s.cancel(a.subs(U, 1 / U / (q + 1) ** 2)))
        elif j == 9:
            X = X.subs(U, 0)
        else:
            X = X.applyfunc(
                lambda a: s.cancel(a.subs({m: m / U, p: p / U}).subs(U, 1 / U))
            )
        assert X[0] == 1 and X[1] == 0 and all(a.is_polynomial() for a in X)
        data.append((j, X))
    P = {
        7: 1,
        15: m,
        41: n,
        19: q,
        45: -q,
        52: m * n - 2 * q,
        62: -q,
        77: p - 2 * q,
        88: m * p,
        93: q,
        119: n * p,
        125: m * n * p,
    }
    X = s.Matrix([P.get(i, 0) for i in I])
    assert s.expand((exp(D, U) * X)[-1] - (m + U) * (U - n) * (U**2 - p)) == 0
    data.append((10, X))
    return data, [s.Symbol("x7") - 1, s.Symbol("x10")]


def linear_data(name):
    I = ids(name)
    L = planes(I)

    def vec(d):
        return B.vector(d)[I, :]

    w = s.eye(5)[[0, 4, 2, 3, 1], :]
    w[4, 1] = -1
    a = s.eye(5)[[1, 0, 2, 4, 3], :]
    f = s.eye(5)[[3, 4, 2, 0, 1], :]
    f[3, 0] = f[4, 1] = -1
    if name == "301":
        X = s.Matrix.hstack(*[vec(d) for d in F.families()[0][1]]) * s.Matrix([m, n, p])
        L.extend([X, B.A.pullback_matrix(5, w)[I, I] * X])
    elif name == "310":
        X = vec(
            {
                0: m,
                19: 3 * n,
                45: -n,
                52: -4 * n,
                62: -3 * n,
                77: -4 * n,
                82: 2 * n,
                93: n,
                95: 2 * n,
            }
        )
        L.extend([X, B.A.pullback_matrix(5, f)[I, I] * X])
    elif name == "112":
        matrix = s.Matrix([[0, -1, -1, -3], [1, 1, 3, 11], [0, 0, 0, -2], [1, 1, 1, 7]])
        for b, d, h, g in matrix.columnspace():
            X = vec(
                {
                    19: m,
                    45: -m + n * (-2 * b - d + g),
                    52: 2 * m + n * b,
                    62: -m - n * h,
                    77: -6 * m + n * d,
                    82: 4 * m - n * g,
                    93: m + n * h,
                    95: -4 * m + n * g,
                    103: p,
                }
            )
            L.append(X)
    elif name == "001":
        X = s.Matrix.hstack(*[vec(d) for d in F.families()[1][1]]) * s.Matrix([m, n, p])
        M = B.A.pullback_matrix(5, w)[I, I]
        N = B.A.pullback_matrix(5, a)[I, I]
        for y in [
            X,
            vec(
                {
                    19: -m,
                    29: p,
                    45: -m,
                    52: 2 * m - n,
                    62: m,
                    77: n - 2 * m,
                    82: -n,
                    93: m,
                    95: 4 * m + n,
                }
            ),
            vec(
                {
                    19: m,
                    29: p,
                    45: m,
                    52: -2 * m - n,
                    62: -m,
                    77: 2 * m + n,
                    82: -n,
                    93: 3 * m,
                    95: 4 * m + n,
                }
            ),
        ]:
            for j in range(4):
                L.extend([y, M * y])
                y = N * M * y
    else:
        raise ValueError(name)
    return list(enumerate(L)), []


def old_kernel():
    K = []
    for row in EC.PLANE_KERNELS:
        K.append(
            sum(
                (O.matrix_from_lie({i: 1}) * s.sympify(a) for i, a in row.items()),
                s.zeros(5),
            )
        )
    t, z = s.symbols("t z")
    X, Y = K
    I = [0, 1, 3, 4]
    M = X[I, I]
    a = 192 * z * (z - 72) * (z - 36) * (3 * t + 128 * z - 9216)
    b = 64 * z * (z - 36)
    assert not any((X * Y - Y * X).applyfunc(s.expand))
    assert X[2, 2] == M.trace() == 0 and not any(
        (M * M - a * a * s.eye(4)).applyfunc(s.expand)
    )
    assert Y[I, I] == b * s.eye(4) and s.expand(Y[2, 2] + 4 * b) == 0
    return [str(a), str(b)]


def polynomial(f):
    a, b = s.together(f).as_numer_denom()
    assert b.is_Integer
    return "(" + str(a.expand()).replace("**", "^") + ")/" + str(b)


def program(I, data, eq):
    vars = ",".join("x%d" % i for i in I)
    code = ["ring r=0,(m,n,p,q,u,v," + vars + "),(dp(6),dp);option(redSB);"]
    names = []
    for j, X in data:
        poly = ",".join("x%d-" % i + polynomial(f) for i, f in zip(I, X))
        h = "a" + str(j)
        names.append(h)
        code.append("ideal " + h + "=std(eliminate(ideal(" + poly + "),m*n*p*q*u*v));")
    code.append("ring b=0,(" + vars + "),dp;")
    code += ["ideal " + h + "=std(imap(r," + h + "));" for h in names]
    code += ["ideal R=std(ideal(" + ",".join(map(polynomial, eq)) + "));"]
    code.append("int failures=0;")
    for h in names:
        code.append("if(size(reduce(R," + h + "))!=0){failures++;}")
        code.append('"DIM",dim(' + h + ");")
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            if i != j:
                code.append(
                    "if(size(reduce("
                    + a
                    + ","
                    + b
                    + '))==0){"INC",'
                    + str(i)
                    + ","
                    + str(j)
                    + ";}"
                )
    j = names[0]
    for h in names[1:]:
        j = "intersect(" + j + "," + h + ")"
    code.append("ideal J=std(" + j + '); "COMMON",size(J),dim(J);')
    code.append("""int idx;int k0; int high=0; poly z0;
 for(idx=1;idx<=size(J);idx++){
  z0=J[idx];
  for(k0=1;k0<=6;k0++){
   z0=reduce(z0,R);
   if(z0==0){break;}
   z0=z0*J[idx];
  }
  if(k0>high){high=k0;}
  if(k0>6){failures++;}
 }
 "POWER",high;
 if(failures==0){"PASS-IDEALS";}
 quit;""")
    return "\n".join(code) + "\n"


def result(name, singular):
    typ = {"long": "100", "closed": "110", "open": "110"}.get(name, name)
    I = ids(typ)
    forms, cut = root_data(name) if name != typ else linear_data(name)
    fs = jacobi(I)
    prog = program(I, forms, cut + fs)
    proc = subprocess.run(
        [singular, "-q"], input=prog, text=True, capture_output=True, check=True
    )
    s0 = proc.stdout + proc.stderr
    assert "PASS-IDEALS" in s0 and "?" not in s0 and "error" not in s0.lower(), s0[
        :2000
    ]
    rows = s0.splitlines()
    dimensions = [int(l.split()[1]) for l in rows if l.startswith("DIM ")]
    assert len(dimensions) == len(forms)
    inc = {tuple(map(int, l.split()[1:])) for l in rows if l.startswith("INC ")}
    assert all((b, a) in inc for a, b in inc), inc
    unique = [i for i in range(len(forms)) if all((i, j) not in inc for j in range(i))]
    groups = [
        [forms[j][0] for j in range(len(forms)) if i == j or (i, j) in inc]
        for i in unique
    ]
    assert sorted(sum(groups, [])) == sorted(j for j, _ in forms)
    common, dim = map(int, next(l for l in rows if l.startswith("COMMON ")).split()[1:])
    power = int(next(l for l in rows if l.startswith("POWER ")).split()[1])
    print(name, len(I), len(fs), groups, common, dim, power, flush=True)
    return dict(
        indices=I,
        number_quadrics=len(fs),
        cut=list(map(str, cut)),
        family_numbers=[j for j, Y in forms],
        equal_kernels=groups,
        dimensions=dimensions,
        intersection_basis_size=common,
        dimension=dim,
        max_power=power,
        program_sha256=sha256(prog.encode()).hexdigest(),
    )


def compute(singular):
    orbits = sorted({orbit(w) for w in W if any(w)})
    assert orbits == [
        tuple(map(int, c))
        for c in ["001", "100", "101", "110", "112", "211", "301", "310"]
    ]
    assert len(ids("101")) == 16 and len(ids("211")) == 11
    return dict(
        directions=orbits,
        kernel_parameters=old_kernel(),
        calculations={
            name: result(name, singular)
            for name in ["001", "112", "301", "310", "long", "closed", "open"]
        },
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--singular", default="Singular")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    out = json.loads(json.dumps(compute(args.singular)))
    if args.write:
        CERTIFICATE.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert out == json.loads(CERTIFICATE.read_text())
    print("PASS: reduced rank-two torus locus")
