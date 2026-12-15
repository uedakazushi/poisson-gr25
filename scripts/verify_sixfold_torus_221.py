#!/usr/bin/env python3
"""Gr(2,5): orbit-dimension obstruction with two pairs of repeated weights."""

from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
import subprocess

from flint import fmpq_mat
import sympy as S

from polyvectors import mul
from verify_sixfold_torus_multiroot import (
    P,
    cas,
    equations,
    null,
    pf,
    raw,
    space,
    terms2,
)

HERE = Path(__file__).resolve().parent
DEST = (
    (HERE.parent / "certificates") if HERE.name == "scripts" else HERE
) / "sixfold_torus_221.json"
A, B, C, E, T, U, W = S.symbols("A B C E T U W")
PENCILS = [
    ([A, B, C, 0], [U, T, -T, 1]),
    ([A, 0, C, E], [U, 1, T, 0]),
    ([A, B, 0, E], [0, 0, 1, 0]),
    ([0, B, C, E], [1, 0, 0, 0]),
    ([U, T, -T, 1], [0] * 4),
    ([U, 1, T, 0], [0] * 4),
]
CUBIC = ([T + U, B, C, E], [1, T, U, W])
# L, section chart, loss of group dimension, exact saturated dimension.
CASES = [
    ("24", 0, 2, 3),
    ("24", 4, 1, 3),
    ("02", 0, 2, -1),
    ("02", 1, 1, 3),
    ("02", 2, 2, 2),
    ("02", 3, 1, 2),
    ("02", 4, 1, 2),
    ("02", 5, 0, 4),
    ("0213", 6, 1, 2),
]
STAB = {"24": 5, "02": 4, "0213": 3}
SECTIONS = [mul(P[i + "4"], P[j + k]) for i, j, k in product("01", "01", "23")]


@lru_cache(None)
def data(label):
    basis = space(False, label)
    n = len(basis)
    assert n == {"24": 25, "02": 23, "0213": 22}[label]
    cols = [cas(q, P[label], d, 2) for d in SECTIONS for q in basis]
    R, r = fmpq_mat(terms2(cols)).rref()
    rows = []
    for i in range(r):
        rows.append(
            [
                (S.Rational(str(R[i, j])), j // n, j % n)
                for j in range(R.ncols())
                if R[i, j]
            ]
        )
    # 2*Jacobi on beta_i beta_j. An echelon basis of the coefficient equations suffices.
    z = S.symbols("a0:" + str(n))
    R, r = raw(basis).rref()
    mon = [
        (1 if i == j else 2) * z[i] * z[j]
        for i, j in combinations_with_replacement(range(n), 2)
    ]
    jac = [
        sum(S.Rational(str(R[i, j])) * mon[j] for j in range(R.ncols()) if R[i, j])
        for i in range(r)
    ]
    return basis, rows, z, jac, pf(False, basis)


def equations_in_beta(label, matrices):
    _, rows, z, _, _ = data(label)
    coeffs = [v for pair in zip(*matrices) for v in pair]
    R = [[S.Integer(0)] * len(z) for _ in rows]
    for row, entries in zip(R, rows):
        for c, j, k in entries:
            row[k] += c * coeffs[j]
    return R


def eliminate(R, z):
    # Only nonzero rational constants serve as pivots. This keeps every specialization.
    piv = {}
    while True:
        choices = []
        for i, r in enumerate(R):
            if i in piv:
                continue
            for j, c in enumerate(r):
                if c and not c.free_symbols:
                    choices.append((sum(1 for t in r if t), i, j))
        if not choices:
            break
        _, i, j = min(choices)
        piv[i] = j
        rr = [S.expand(v / R[i][j]) for v in R[i]]
        R[i] = rr
        for h, r in enumerate(R):
            if h != i and r[j]:
                v = r[j]
                for m, w in enumerate(rr):
                    if w:
                        r[m] = S.expand(r[m] - v * w)
    sub = {
        z[j]: -sum(x * y for h, (x, y) in enumerate(zip(R[i], z)) if h != j and x)
        for i, j in piv.items()
    }
    free = [x for x in z if x not in sub]
    assert all(
        not set(sub).intersection(S.sympify(q).free_symbols) for q in sub.values()
    )
    res = [
        sum(x * y for x, y in zip(r, z) if x)
        for i, r in enumerate(R)
        if i not in piv and any(r)
    ]
    return free, sub, res


def singular(e):
    e = S.sympify(e)
    if e.is_Add or e.is_Mul:
        op = "+" if e.is_Add else "*"
        return "(" + op.join(map(singular, e.args)) + ")"
    if e.is_Pow:
        assert e.exp.is_Integer and e.exp > 0
        return "(" + singular(e.base) + "^" + str(e.exp) + ")"
    assert e.is_Rational or e.is_Symbol
    return str(e) if e.is_Symbol else "(" + str(e) + ")"


def polynomials(expr):
    return ",".join(map(singular, expr)) or "0"


def chart(label, number, lost, expected):
    matrices = PENCILS[number] if number < 6 else CUBIC
    _, rows, z, jac, pfaff = data(label)
    free, sub, res = eliminate(equations_in_beta(label, matrices), z)
    parameters = sorted(
        set().union(*(S.sympify(v).free_symbols for m in matrices for v in m)), key=str
    )
    F, G = (S.Matrix(2, 2, m) for m in matrices)
    pencil = F.row_join(G)
    minors = [pencil[:, js].det() for js in combinations(range(4), 2)]
    commands = [
        'LIB "elim.lib";',
        f"ring rg=0,({polynomials(free+parameters)}),dp;",
        "option(redSB);",
        *(f"poly {v}={singular(w)};" for v, w in sub.items()),
        f"ideal I={polynomials(res)};",
        "ideal K=std(I);",
        f"ideal P={polynomials(pfaff)};",
        f"ideal Q={polynomials(minors)};",
        f"ideal J={polynomials(jac)};",
        "ideal R=simplify(reduce(J,K),2);",
        "ideal L=std(I+R);",
        "ideal Z=sat(L,Q);",
        "ideal Y=sat(Z,P);",
        '"DIMS";dim(L);dim(std(Z));dim(std(Y));"DONE";quit;',
    ]
    proc = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(commands),
        text=True,
        capture_output=True,
        check=True,
    )
    log = proc.stdout + proc.stderr
    assert "DONE" in log and not any(
        m in log for m in ("FAIL", "?", "error", "halt")
    ), log[-1500:]
    dims = [int(s) for s in log.split("DIMS")[1].split("DONE")[0].split()]
    lower = STAB[label] + 1 - lost
    assert len(dims) == 3 and dims[-1] == expected and dims[-1] < lower
    return dict(
        label=label,
        chart=number + 1,
        section_matrices=[list(map(str, m)) for m in matrices],
        casimir_rank=len(rows),
        jacobi_rank=len(jac),
        free_beta=list(map(str, free)),
        dimensions=dims,
        required=lower,
    )


def fixed_section(label, F, G):
    R = equations_in_beta(label, (F, G))
    return kernel(label, R)


def kernel(label, R):
    M = S.Matrix(R)
    den = S.ilcm(*(x.q for x in M))
    C = M * den
    return null(
        data(label)[0],
        [{i: int(C[i, j]) for i in range(C.rows) if C[i, j]} for j in range(C.cols)],
    )


def other_cases():
    # L=p24, G alternating. Remove the skew part of F and diagonalize it.
    dims = [len(fixed_section("24", [1, 0, 0, k], [0, 1, -1, 0])) for k in (0, 1)]
    assert dims == [2, 1]
    # L=p02+p13, vanishing binary cubic, independent vectors.
    b = fixed_section("0213", [1, 1, 0, 0], [0, 1, 0, 1])
    assert len(b) == 1 and not pf(False, b)
    # Proportional vectors, m=T*n, n=(1,0).
    R = S.Matrix(equations_in_beta("0213", ([T + 1, 0, 0, 0], [0, T, 1, 0])))
    M = R.subs(T, 0)
    N = R.diff(T)
    both = M.col_join(N)
    assert both.rank() == 21
    common = kernel("0213", both)
    assert len(common) == 1 and not pf(False, common)
    tests = []
    determinants = []
    for t in (1, -2):
        U0 = M + N * t
        cols, rows = U0.rref()[1], U0.T.rref()[1]
        assert len(cols) == len(rows) == 21
        f = S.Poly(R.extract(rows, cols).det(method="domain-ge"), T, domain=S.QQ)
        determinants.append(f)
        tests.append(dict(rows=rows, cols=cols, determinant=str(S.factor(f.as_expr()))))
    assert determinants[0].gcd(determinants[1]).monic().as_expr() == S.expand(
        T**2 * (T + 1) ** 8
    )
    b = kernel("0213", M)
    assert len(b) == 3
    a, eq = equations(b)
    quad = 2 * a[0] * (a[1] + 2 * a[2])
    quad2 = (a[1] + 2 * a[2]) * (3 * a[1] + a[2]) / 3
    assert len(eq) == 2 and all(not S.expand(x - y) for x, y in zip(eq, [quad, quad2]))
    return dict(
        alternating_dimensions=dims,
        independent_dimension=1,
        common_kernel=1,
        minors=tests,
        exceptional_jacobi=list(map(str, eq)),
    )


def compute():
    results = []
    for args in CASES:
        results.append(chart(*args))
        print("checked", args, flush=True)
    return dict(charts=results, exceptional=other_cases())


if __name__ == "__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("--write", action="store_true")
    opts = args.parse_args()
    assert __debug__
    payload = json.dumps(compute(), indent=2, sort_keys=True) + "\n"
    if opts.write:
        DEST.write_text(payload)
    assert DEST.read_text() == payload
    print("Verified the (1,2,2) obstruction for the (2,2,1) torus.")
