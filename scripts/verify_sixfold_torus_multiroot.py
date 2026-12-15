#!/usr/bin/env python3
"""The (1,1,3) reduced log-canonical case for two nonregular tori on Gr(2,5)."""

from argparse import ArgumentParser
from pathlib import Path
import json
import subprocess
from polyvectors import (
    B,
    vectors,
    gpairs,
    vf,
    labels,
    wedge,
    badd,
    lie_derivative,
    sparse_column,
    linearized,
    pairs,
    add,
    mul,
    diff,
    entry,
    bivector_pfaffian,
    plucker_pairs,
    plucker,
    rank_columns,
)
from itertools import combinations
from itertools import combinations_with_replacement as cwr, product
import sympy as S, collections
from flint import fmpq_mat


def w(i, j, k, l):
    return wedge(vf(i, j), vf(k, l))


def act(i, j, p):
    return badd([{} for _ in pairs], lie_derivative(vf(i, j), p), -1)


def terms(cols):
    d = collections.defaultdict(lambda: [0] * len(cols))
    for j, p in enumerate(cols):
        for i, c in sparse_column(p).items():
            d[i][j] = c
    return list(d.values())


def raw(v):
    inds = list(cwr(range(len(v)), 2))
    mat = terms([linearized(v[i], v[j]) for i, j in inds])
    return fmpq_mat(mat) if mat else fmpq_mat(0, len(inds))


def un(M, var):
    R, r = M.rref()
    inds = list(cwr(range(len(var)), 2))
    return [
        S.factor(
            sum(
                (1 if i == j else 2) * var[i] * var[j] * S.Rational(str(R[k, t]))
                for t, (i, j) in enumerate(inds)
                if R[k, t]
            )
        )
        for k in range(r)
    ]


def rank(v):
    return fmpq_mat(terms(v)).rank()


from functools import lru_cache


@lru_cache(None)
def base(t):
    b = [w(i, i, j, j) for i, j in combinations(range(4), 2)]

    for p, (i, j) in zip(B, gpairs):
        s = collections.Counter([labels[i][0], labels[j][0]])
        s.subtract([labels[i][1], labels[j][1]])
        if t and (s[0] or s[1]) or not t and (s[4] or s[0] + s[1]):
            continue
        b.append(p)
    indices = rank_columns(list(map(sparse_column, b)), keep_certificate=True)[1]
    assert rank(b) == len(indices) == (54 if t else 44)
    return [b[i] for i in indices]


def lin(b, coeff):
    out = [{} for _ in pairs]
    for c, p in zip(coeff, b):
        if c:
            out = badd(out, p, int(c))
    return out


def null(b, cols):
    if not cols:
        return b
    M = fmpq_mat(terms2(cols))
    R, r = M.rref()
    pivot = [next(j for j in range(M.ncols()) if R[i, j]) for i in range(r)]
    bs = []
    from math import lcm

    for j in range(len(cols)):
        if j in pivot:
            continue
        x = [0] * len(cols)
        f = lcm(*(int(R[i, j].denominator) for i in range(r)))
        x[j] = f
        for i, v in enumerate(pivot):
            x[v] = -int(R[i, j] * f)
        bs.append(lin(b, x))
    return bs


def terms2(cols):
    data = collections.defaultdict(lambda: [0] * len(cols))
    for j, Q in enumerate(cols):
        for i, v in Q.items():
            data[i][j] = v
    y = list(data.values())
    return y or [[0] * len(cols)]


def ham(p, f):
    y = []
    for i in range(6):
        z = {}
        for j in range(6):
            z = add(z, mul(entry(p, i, j), diff(f, j)))
        y.append(z)
    return y


def div(p):
    y = []
    for i in range(6):
        z = {}
        for j in range(6):
            z = add(z, diff(entry(p, i, j), j))
        y.append(z)
    return y


def divL(p, L):
    return sparse_column([add(mul(L, r), s, -5) for r, s in zip(div(p), ham(p, L))])


def cas(p, L, f, d):
    return sparse_column(
        [add(mul(L, r), mul(f, s), -d) for r, s in zip(ham(p, f), ham(p, L))]
    )


P = {"".join(map(str, k)): q for k, q in zip(plucker_pairs, plucker)}
P["0213"] = add(P["02"], P["13"])


def space(t, l, m=None):
    L = P[l]
    b = base(t)
    b = null(b, [divL(q, L) for q in b])
    if m:
        b = null(b, [cas(q, L, P[m], 1) for q in b])
    return b


cases = {
    True: [
        ("23", "12"),
        ("23", "14"),
        ("12", "02"),
        ("12", "03"),
        ("12", "01"),
        ("23",),
        ("12",),
        ("01",),
    ],
    False: [
        ("24", "04"),
        ("24", "02"),
        ("24", "03"),
        ("24", "0213"),
        ("24", "01"),
        ("23", "02"),
        ("23", "0213"),
        ("23", "01"),
        ("24",),
        ("23",),
        ("02",),
        ("0213",),
    ],
}


def sing(x):
    return (
        "*".join(sing(y) for y in x.args)
        if x.is_Mul
        else (
            "(" + "+".join(sing(y) for y in x.args) + ")"
            if x.is_Add
            else str(x).replace("**", "^")
        )
    )


def equations(b):
    z = S.symbols("a0:" + str(len(b)))
    return z, un(raw(b), z)


def gens(t):
    return [
        (i, j)
        for sl in ([(2, 3, 4)] if t else [(0, 1), (2, 3)])
        for i in sl
        for j in sl
        if i != j
    ]


def preserve(t, case):
    g = gens(t)
    T = [(i, i, j, j) for i, j in ([(2, 3), (3, 4)] if t else [(0, 1), (2, 3)])]
    G = [vf(i, j) for i, j in g] + [
        [add(x, y, -1) for x, y in zip(vf(i, j), vf(k, l))] for i, j, k, l in T
    ]

    mats = []
    for i in range(len(G)):
        d = (
            [(g[i], 1)]
            if i < len(g)
            else [(T[i - len(g)][:2], 1), (T[i - len(g)][2:], -1)]
        )
        expr = []
        for u in case:
            r = {}
            p = P[u]
            A = [(j, k) for j, k in zip(u[::2], u[1::2])]
            for j, k in A:
                for (a, b), h in d:
                    for aa, bb in [(str(b), k)] * (str(a) == j) + [(j, str(b))] * (
                        str(a) == k
                    ):
                        if aa != bb:
                            r = add(
                                r,
                                P[min(aa, bb) + max(aa, bb)],
                                (1 if aa < bb else -1) * h,
                            )
            y = next(iter(p))
            expr.append(add(r, p, -r.get(y, 0) * p[y]))
        mats.append(sparse_column(expr))
    return null(G, mats)


def actmat(b, G):
    z = S.symbols("a0:" + str(len(b)))
    cols = [sparse_column(lie_derivative(g, q)) for g in G for q in b]
    rows = S.Matrix(terms2(cols))
    p = rows.T.rref()[1]
    return [
        [
            sum(z[k] * rows[i, j * len(b) + k] for k in range(len(b)))
            for j in range(len(G))
        ]
        for i in p
    ]


def tor2(t):
    return w(0, 0, 1, 1) if t else badd(w(0, 0, 4, 4), w(1, 1, 4, 4))


def pf(t, b):
    z = S.symbols("a0:" + str(len(b)))

    def f(p):
        tau = tor2(t)
        return add(
            bivector_pfaffian(badd(p, tau)), bivector_pfaffian(badd(p, tau, -1)), -1
        )

    cols = [f(p) for p in b]
    eq = []
    for i, j in cwr(range(len(b)), 2):
        p = (
            cols[i]
            if i == j
            else add(add(f(badd(b[i], b[j])), cols[i], -1), cols[j], -1)
        )
        eq.append(p)
    M = terms2(eq)
    piv = S.Matrix(M).T.rref()[1]
    return [
        sum(z[i] * z[j] * v for v, (i, j) in zip(M[u], cwr(range(len(b)), 2)))
        for u in piv
    ]


def wt(v):
    cols = sparse_column(v)

    def t(i):
        return (1 if i == 3 else -1 if i == 4 else 0, i == 2)

    def u(h, m):
        p, q = pairs[h]
        return tuple(
            t(p // 2 + 2)[r]
            + t(q // 2 + 2)[r]
            - sum(a * t(i // 2 + 2)[r] for i, a in enumerate(m))
            for r in [0, 1]
        )

    vals = set(u(h, m) for h, m in cols)
    assert len(vals) == 1
    return vals.pop()


def qspace(L, Q):
    b = base(True)
    b = null(b, [divL(q, L) for q in b])
    return null(b, [cas(q, L, Q, 2) for q in b])


x = [P["1" + str(i)] for i in range(2, 5)]
y = [P["0" + str(i)] for i in range(2, 5)]
z = [P["34"], add({}, P["24"], -1), P["23"]]
QJ = add(mul(z[0], y[1]), mul(z[1], y[2]))
QM = add(mul(z[0], x[2]), mul(z[1], x[0]))
QH = add(mul(z[0], y[1]), mul(z[2], y[2]))
QC = add(mul(y[0], y[2]), mul(y[1], y[1]), -1)


def vanishing(L, Q):
    b = qspace(L, Q)
    F = pf(True, b)
    if F:
        z0, eq = equations(b)
        G = S.groebner(eq, *z0, domain=S.QQ)
        assert all(not G.reduce(f * f)[1] for f in F)
    return len(b)


def semisimple(L):
    b = base(True)
    b = null(b, [divL(q, L) for q in b])
    cols0 = [cas(q, L, mul(z[1], y[1]), 2) for q in b]
    cols1 = [cas(q, L, mul(z[2], y[2]), 2) for q in b]
    C = fmpq_mat(terms2(cols0 + cols1)).rref()[0]
    N = len(b)
    D = S.Matrix(
        [
            [S.Rational(str(C[i, j])) for j in range(2 * N)]
            for i in range(C.nrows())
            if any(C[i, j] for j in range(2 * N))
        ]
    )
    A, B = D[:, :N], D[:, N:]
    p = A + B * 3
    u, v = p.rref()[1], p.T.rref()[1]
    assert len(u) == A.col_join(B).rank()
    T = S.Symbol("T")
    h = S.factor((A + B * T).extract(v, u).det(method="domain-ge"))
    assert h != 0
    assert all(
        S.expand(r) == T or S.expand(r) == T - 1 for r, k in S.factor_list(h, T)[1]
    )
    assert vanishing(L, add(mul(z[1], y[1]), mul(z[2], y[2]), 3)) == N - len(u)
    return dict(n=N, rows=list(v), cols=list(u), minor=str(h))


def swap(b):
    tr = [3, 2, 1, 0, 5, 4]
    out = []
    for i, j in pairs:
        p = entry(b, tr[i], tr[j])
        out.append({tuple(m[k] for k in tr): v for m, v in p.items()})
    return out


def cubic_pf_test(b):
    # Four variables on the hyperplane branch.
    def specialized(a):
        p = lin(b, a[:3] + [-3 * a[3], 17 * a[3]])
        return bivector_pfaffian(badd(p, tor2(True)))

    def expected(a):
        r, s, t, u = a
        M = [
            [-28350 * t * u, -4961250 * u * u, 18 * r * t],
            [162 * t * t, 28350 * t * u, -810 * s * t - 4961250 * u * u],
            [0, 0, 0],
        ]
        Q = {}
        for i, j in product(range(3), repeat=2):
            Q = add(Q, mul(z[i], x[j]), M[i][j])
        return add({}, mul(QJ, Q), -1)

    for indices in cwr(range(5), 3):
        a = [indices.count(i) for i in range(4)]
        assert specialized(a) == expected(a)


def remaining():
    C = [vanishing(v, QC) for v in [x[0], x[1], z[0], z[1]]]
    D = [
        semisimple(v)
        for v in [P["01"], x[0], add(x[0], x[1]), add(add(x[0], x[1]), x[2])]
    ]
    H = [vanishing(v, QH) for v in [P["01"], *x, add(x[0], x[2]), add(x[1], x[2])]]
    J = [vanishing(v, QJ) for v in x[1:]]
    b = qspace(x[0], QJ)
    assert len(b) == 2
    z0, E = equations(b)
    assert E == [2 * z0[0] * z0[1], z0[1] ** 2]
    assert bivector_pfaffian(badd(b[0], tor2(True))) == {
        m: 8 * c for m, c in mul(QJ, mul(x[0], P["24"])).items()
    }
    b = qspace(P["01"], QJ)
    assert len(b) == 5
    a, E = equations(b)
    g = 17 * a[3] + 3 * a[4]
    assert len(E) == 3 and all(
        S.expand(u - v) == 0
        for u, v in zip(
            E, [2 * a[1] * g / 17, 2 * a[2] * g / 17, (16 * a[3] + 9 * a[4]) * g / 272]
        )
    )
    for j in range(4):
        p = lin(b, [j, 0, 0, -9, 16])
        assert not bivector_pfaffian(badd(p, tor2(True)))
    cubic_pf_test(b)
    beta = lin(b, [9, 0, 1, 0, 0])
    assert beta[0][(0, 0, 1, 0, 0, 1)] == -9
    assert swap(beta) == lin([beta], [-1])
    tau = tor2(True)
    assert swap(tau) == lin([tau], [-1])
    assert len(null(b, [cas(q, P["01"], QM, 2) for q in b])) == 1
    assert not cas(beta, P["01"], QM, 2)
    pi = badd(beta, tau, 7)
    assert not any(linearized(pi, pi))
    cols = [sparse_column(lie_derivative(v, pi)) for v in vectors]
    assert rank_columns(cols) == 22
    assert rank_columns(cols + [sparse_column(t) for t in (beta, tau)]) == 24
    assert rank_columns([sparse_column(linearized(pi, p)) for p in B]) == 228
    return dict(
        conic=C,
        diagonal=D,
        double_eigenvalue=H,
        nilpotent=J,
        exceptional=[str(q) for q in E],
        orbit=22,
        family=24,
        jacobi=228,
        prime=65521,
    )


DEST = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_torus_multiroot.json"


def special(b):
    # The second weight is for coordinate 2, the first for diag(0,0,0,1,-1).
    assert all(wt(q)[1] <= 0 for q in b)
    top = [q for q in b if wt(q) == (2, 0)]
    m = [act(4, 3, q) for q in top]
    lo = [act(4, 3, q) for q in m]
    s = [q for q in b if wt(q) == (0, 0)]
    u = null(s, [sparse_column(act(3, 4, q)) for q in s])
    assert len([q for q in b if wt(q)[1] == 0]) == 7 == rank(top + m + lo + u)
    assert len(top) == 2 and len(u) == 1 and not any(act(4, 3, u[0]))
    z, eq = equations(top + m + lo + u)
    minors = [z[i] * z[j + 1] - z[i + 1] * z[j] for i, j in combinations([0, 2, 4], 2)]
    assert len(eq) == 4 and all(
        any(S.expand(2 * x - y) == 0 for y in eq) for x in minors
    )
    assert any(linearized(u[0], u[0]))
    return list(map(str, eq))


def attempt(t, c, b, mode):
    G = preserve(t, c)
    if mode:
        b = [q for q in b if wt(q)[1] != 0 or wt(q)[0] == (2 if mode == "nil" else 0)]
        G = [vf(3, 2), vf(4, 2), vf(3, 3), vf(4, 4)]
        if mode == "nil":
            G.append(vf(3, 4))
    T = (
        [vf(0, 0), vf(1, 1)]
        if t
        else [[add(x, y) for x, y in zip(vf(0, 0), vf(1, 1))], vf(4, 4)]
    )
    assert fmpq_mat(terms(G + T)).rank() == len(G) + 2
    z, eq = equations(b)
    dimonly = not t and c == ("23", "01")
    txt = f"""ring r=0,({','.join(map(str,z))}),dp;
option(redSB);
ideal J={','.join(map(sing,eq))};
ideal K=std(J);
"Jdim";dim(K);
"""
    rec = dict(linear_dimension=len(z), jacobi_rank=len(eq), lie_columns=len(G))
    if not dimonly:
        M = actmat(b, G)
        f = pf(t, b)
        rec.update(lie_rows=len(M), pfaffian_coefficients=len(f))
        txt += f"""
ideal F={','.join(map(sing,f))};
matrix M[{len(M)}][{len(G)}]={','.join(sing(e)for row in M for e in row)};
ideal A=minor(M,{len(G)},K);
ideal C=simplify(reduce(A*F,K),2);
if(size(C)!=0){{"FAIL";}}
"""
    proc = subprocess.run(
        ["Singular", "-q"],
        input=txt + '"DONE";quit;',
        text=True,
        capture_output=True,
        check=True,
    )
    log = proc.stdout + proc.stderr
    assert "DONE" in log and not any(
        k in log for k in ["FAIL", "?", "error", "halt"]
    ), log[-800:]
    rec["jacobi_dimension"] = int(log.split("Jdim")[1].split("DONE")[0].strip())
    if dimonly:
        assert rec["jacobi_dimension"] <= len(G)
    return rec


def compute():
    result = {}
    for t in [False, True]:
        for c in cases[t]:
            if len(c) != 2:
                continue
            b = space(t, *c)
            rec = {}
            if t and c in [("12", "02"), ("12", "01")]:
                rec["degree_zero"] = special(b)
                for mode in ["nil", "ss"]:
                    rec[mode] = attempt(t, c, b, mode)
            else:
                rec["test"] = attempt(t, c, b, None)
            result[("311" if t else "221") + "_" + "_".join(c)] = rec
    result["quadratics"] = remaining()
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if args.write:
        DEST.write_text(data)
    assert DEST.read_text() == data
    print(
        "PASS: two linear factors for both tori and all three-component cases for the triple block."
    )
