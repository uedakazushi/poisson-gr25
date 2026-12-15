#!/usr/bin/env python3
"""Two lc boundary components on Gr(2,5), distinct torus weights and a linear factor."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
import json
import subprocess

import sympy as S
from flint import fmpq_mat
from polyvectors import (
    B,
    add,
    badd,
    gpairs,
    labels,
    lie_derivative,
    linearized,
    mul,
    pairs,
    rank_columns,
    sparse_column,
    vectors,
    vf,
    wedge,
)
from verify_sixfold_torus_multiroot import (
    P,
    div,
    divL,
    equations,
    ham,
    lin,
    null,
    rank,
    sing,
    terms,
    terms2,
)
from verify_sixfold_torus_weights import lines

DEST = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_axis_linear.json"
ROWS = [
    (20, "04", 6, [5, 0, 0, 5, 5, 0, 5, -5, 1, -1, 2, -2, 1, -2, 5]),
    (20, "13", 0, [1, 1, 1, -1, 0, 0, 1, 1, 0, 0, -1, 0, 0, 0, 1]),
    (20, "13", 0, [10, 10, 10, 10, -10, 0, 0, -5, -3, 3, -1, 1, -3, 1, 10]),
    (20, "13", 2, [5, 5, 0, -5, 0, 0, 5, -5, 0, -1, -5, -1, 0, 1, 5]),
    (20, "13", 2, [5, 5, 0, 5, -10, 0, 5, -5, -2, -3, 1, -1, -2, -1, 5]),
    (20, "13", 11, [0, 1, 1, -1, 1, 0, 1, 1, -1, 0, 0, 0, 0, 0, 1]),
    (20, "13", 13, [0, 5, 0, -5, 5, 0, 5, 5, -4, -3, 1, 1, 0, -1, 5]),
    (
        13,
        "04",
        0,
        [10, 10, 10, 0, -10, -10, 10, 10, 10, -5, -10, 10, 3, 1, -1, 3, 1, 3, 10],
    ),
    (
        13,
        "04",
        43,
        [0, 10, 0, 0, -10, 10, 10, 0, 10, 5, -10, 0, 1, 1, 1, -5, 5, -5, 10],
    ),
    (
        13,
        "13",
        18,
        [10, 0, 0, 0, 10, 10, 0, -10, 10, -5, 10, 10, -3, -1, 1, -3, -1, -3, 10],
    ),
    (13, "0413", 7, [0, 20, 0, 0, 20, 60, -20, -5, -10, 40, 0, 7, -1, 1, 7, -1, 7, 20]),
]


def known_limit(j):
    """Pull Bring or reflected Gaussian representatives to their diagonal limits."""
    from fractions import Fraction
    import polyvectors as pv
    from verify_heisenberg_families import reflection, invariant_basis
    from verify_genus4_component import coefficients

    # Push forward first by the permutation, then by diag(c_i z^h_i).
    h, c, perm, source_type = {
        0: ((0, -2, -1, -2, 0), (1, 1, 1, -1, 1), "01342", 4),
        9: ((0, 1, -2, 1, 0), (1, -1, -1, 1, 1), "01234", 0),
        10: ((0, 1, -2, 1, 0), (1, 1, -2, 2, 2), "01234", 2),
        "1_1": ((0, -3, -4, -3, 0), (1, 1, 1, 1, 1), "01234", 4),
        "259_2": ((0, -1, 2, -1, 0), (1, -1, 1, 1, 1), "02413", 0),
        "259_3": ((0, -1, 2, -1, 0), (1, 2, -2, 4, 4), "02413", 2),
    }[j]
    perm = tuple(map(int, perm))
    if source_type == 0:
        from verify_heisenberg_families import plucker
        from itertools import product

        source = []
        for bits in product((0, 1), repeat=5):
            fs = []
            for i, b in enumerate(bits):
                a, r = (i + 2, i + 4) if b else (i, i + 1)
                fs.append(plucker(perm[a % 5], perm[r % 5]))
            source.append((2 * sum(bits), reflection(pv.gaussian(fs))))
    else:
        n, w, v = (4, 4, 2) if source_type == 4 else (2, 2, 4)
        assert 20 - 2 * n > 2 * (max(h) - min(h))
        source = []
        for terms, pol in zip(invariant_basis()[1], coefficients(), strict=True):
            row = [{} for _ in pv.pairs]
            for i, k, a, b, s in terms:
                left = pv.vf(perm[i], perm[k])
                right = pv.vf(perm[a], perm[b])
                row = pv.badd(row, pv.wedge(left, right), s)
            # t=z^n, w(z)=w+v*z^10+O(z^20). Divide by t^2.
            for (e, r), f in pol.items():
                degree = n * (e - 2)
                source.append((degree, pv.badd([{} for _ in pv.pairs], row, f * w**r)))
                if r:
                    source.append(
                        (
                            degree + 10,
                            pv.badd(
                                [{} for _ in pv.pairs], row, f * r * w ** (r - 1) * v
                            ),
                        )
                    )

    a = [h[i] - h[k] for i in range(2, 5) for k in range(2)]
    b = [Fraction(c[i], c[k]) for i in range(2, 5) for k in range(2)]
    out = {}
    for degree, row in source:
        for k, (u, v) in enumerate(pv.pairs):
            for m, value in row[k].items():
                t = degree + a[u] + a[v] - sum(i * x for i, x in zip(m, a))
                if t > 0:
                    continue
                coeff = b[u] * b[v] * value
                for i, x in zip(m, b):
                    coeff /= x**i
                key = (t, k, m)
                out[key] = out.get(key, 0) + coeff
    limit = [{} for _ in pv.pairs]
    for (t, k, m), value in out.items():
        if value:
            assert t == 0
            limit[k][m] = value
    assert any(limit)
    return limit


def check_known(j, p):
    import polyvectors as pv
    from verify_heisenberg_families import reflection

    if j in (2, 7):
        sign = 1 if j == 2 else -1
        assert not any(pv.badd(p, reflection(p), -sign))
        return {"component": "pure+" if j == 2 else "pure-"}
    if j in (0, 9, 10, "1_1", "259_2", "259_3"):
        q = known_limit(j)
        k, m = next(iter(pv.sparse_column(q)))
        ratio = p[k][m] / q[k][m]
        assert ratio and not any(pv.badd(p, q, -ratio))
        return {
            "component": "reflected" if j in (9, "259_2") else "Bring",
            "scale": str(ratio),
        }
    return None


# Order follows solutions(i, s) within each of (20,04),(20,13),(13,04),(13,13),(13,0413).
LC_TESTS = [
    ((-1, -1, -1), "03214"),
    ((2, 1, 1), "01342"),
    ((1, 1, 1), "01342"),
    ((1, 0, 0), "01324"),
    ((1, 0, 1), "01342"),
    ((0, 1, 3), "01342"),
    ((0, 0, 1), "02134"),
    ((-2, -3, -2), "01234"),
    ((-1, -2, 0), "03214"),
    ((0, -2, 1), "02413"),
    ((0, -2, 1), "01234"),
]


def check_lc(j, p):
    """The pullback of the anticanonical section has cyclic initial form."""
    from polyvectors import add, mul, bivector_pfaffian, plucker_pairs, plucker

    (a, b, c), cycle = LC_TESTS[j]
    weights = (b, b - a, c, c - a, 0, -a)
    initial = {}
    for monomial, coefficient in bivector_pfaffian(p).items():
        weight = sum(e * w for e, w in zip(monomial, weights)) - sum(weights)
        assert weight >= 0
        if weight == 0:
            initial[monomial] = coefficient
    assert sorted(cycle) == list("01234")
    expected = {(0,) * 6: 1}
    for u, v in zip(cycle, cycle[1:] + cycle[:1]):
        i = plucker_pairs.index(tuple(sorted((int(u), int(v)))))
        expected = mul(expected, plucker[i])
    m = next(iter(expected))
    assert initial.get(m)
    assert not add(add({}, initial, expected[m]), expected, -initial[m])
    return dict(weights=[0, a, b, c, 0], cycle=cycle)


axes = {
    i: [a - sum(line["axis"]) // 5 for a in line["axis"]]
    for i, line in enumerate(lines, 1)
    if i in [13, 20]
}
forms = {13: ["04", "13", "0413"], 20: ["04", "13", "0413"]}


@lru_cache(None)
def invariant(i):
    a = axes[i]
    V = [
        p
        for p, (k, l) in zip(B, gpairs)
        if sum(a[labels[z][0]] - a[labels[z][1]] for z in (k, l)) == 0
    ]
    _, ind, _ = rank_columns(list(map(sparse_column, V)), keep_certificate=True)
    assert rank(V) == len(ind) == lines[i - 1]["dimension"]
    return [V[j] for j in ind]


def tiny(a, c):
    return [add({}, x, c) for x in a]


def modular(i, F, d=1):
    v = invariant(i)
    H = [{} for _ in range(6)]
    for j, a in enumerate(axes[i]):
        H = [add(r, x, a) for r, x in zip(H, vf(j, j))]
    T = sparse_column([mul(F, x) for x in H])
    assert T
    C = [
        sparse_column(
            [add(mul(F, r), s, -5) for r, s in zip(tiny(div(p), d), ham(p, F))]
        )
        for p in v
    ]
    R = fmpq_mat(terms2(C + [T]))
    assert R.rank() == fmpq_mat(terms2(C)).rank()
    vv = null(v, C + [T])
    return vv


def form(s):
    return add(P[s[:2]], P[s[2:]]) if len(s) > 2 else P[s]


def wt(v, h):
    q = sparse_column(v)
    w = defaultdict(int)
    for j, c in enumerate(h):
        if c:
            for k, e in sparse_column(lie_derivative(vf(j, j), v)).items():
                w[k] += e * c
    k = next(iter(q))
    t = S.Rational(w[k], q[k])
    assert all(w[k] == t * q.get(k, 0) for k in set(w) | set(q))
    return t


def index_basis(i):
    a = axes[i]
    indices = [
        j
        for j, (k, l) in enumerate(gpairs)
        if sum(a[labels[z][0]] - a[labels[z][1]] for z in (k, l)) == 0
    ]
    V = [B[j] for j in indices]
    ids = rank_columns(list(map(sparse_column, V)), keep_certificate=True)[1]
    return [indices[j] for j in ids]


def swap(z):
    a, b = labels[z]
    e = lambda j: 4 - j
    return (
        vf(e(a), e(b))
        if a != b
        else [add(x, y, -1) for x, y in zip(vf(e(a), e(a)), vf(0, 0))]
    )


def wt2(t):
    return tuple(
        sum((labels[a][0] == j) - (labels[a][1] == j) for a in gpairs[t])
        for j in range(5)
    )


def pr(i, p):
    js = index_basis(i)
    V = invariant(i)
    M = fmpq_mat(terms(V + [p]))
    R, r = M.rref()
    assert r == len(V)
    val = [S.Rational(str(R[j, r])) for j in range(r)]
    w = defaultdict(list)
    for j, c in zip(js, val):
        if c:
            w[wt2(j)].append((j, c))
    return dict(w)


def ratio(d, g):
    if d.keys() != g.keys():
        return
    out = []
    for a in sorted(d):
        x, y = map(dict, [d[a], g[a]])
        if set(x) != set(y):
            return
        r = next(iter(x.values())) / next(iter(y.values()))
        if any(x[j] != r * y[j] for j in y):
            return
        out.append(r)
    return out


def weight(a, k):
    i, j = labels[k]
    return a[i] - a[j]


@lru_cache(None)
def wtparts(i):
    a = axes[i]
    gb = defaultdict(list)
    for k in range(len(vectors)):
        gb[weight(a, k)].append(vectors[k])
    bb = defaultdict(list)
    for j, t in enumerate(gpairs):
        bb[sum(weight(a, k) for k in t)].append(B[j])
    for b in bb:
        V = bb[b]
        J = rank_columns(list(map(sparse_column, V)), keep_certificate=True)[1]
        assert rank(V) == len(J)
        bb[b] = [V[j] for j in J]
    return gb, bb


def normals(i, p):
    gb, bb = wtparts(i)
    for b, V in sorted(bb.items()):
        C = [sparse_column(linearized(p, x)) for x in V]
        M = fmpq_mat(terms2(C))
        r = M.rank()
        U = [lie_derivative(g, p) for g in gb[b]]
        if b == 0:
            U += [p]
        if len(V) - r > rank(U):
            n = null(V, C)
            inds = rank_columns(list(map(sparse_column, U + n)), keep_certificate=True)[
                1
            ]
            Q = [n[j - len(U)] for j in inds if j >= len(U)]
            assert len(Q) + rank(U) == len(n)
            yield b, Q


def classify(i, s):
    """Each chart fixes the lexicographically first basis in the active support."""
    v = modular(i, form(s))
    D = divL(v[-1], form(s))
    H = [{} for _ in range(6)]
    for j, a in enumerate(axes[i]):
        H = [add(r, x, -a) for r, x in zip(H, vf(j, j))]
    assert D == sparse_column([mul(form(s), x) for x in H])
    assert all(not divL(w, form(s)) for w in v[:-1])
    A = [S.ones(1, 5)]
    if len(s) == 4:
        A.append(S.Matrix([[1, -1, 0, -1, 1]]))
    hs = S.Matrix.vstack(*A).nullspace()
    char = S.Matrix([[wt(q, h) for h in hs] for q in v])
    n = len(hs) - 1
    assert char.rank() == n and not any(char[-1, :])
    z, eq = equations(v)
    I = ",".join(sing(q.subs(z[-1], 1)) for q in eq)
    cmd = [f'ring rg=0,({",".join(map(str,z[:-1]))}),dp;', f"ideal I={I};", "ideal g;"]
    data = []
    for t in combinations(range(len(v) - 1), n):
        if char[list(t), :].rank() < n:
            continue
        zero = []
        for j in range(max(t)):
            if j in t:
                continue
            pm = [k for k in t if k < j] + [j]
            if char[pm, :].rank() == len(pm):
                zero.append(j)
        constraints = [f"a{k}-1" for k in t] + [f"a{k}" for k in zero]
        cmd += [f'g=std(I+ideal({",".join(constraints)}));', '"chart";vdim(g);']
        data.append(dict(basis=t, zero=zero))
    cmd += ['"done";quit;']
    proc = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(cmd),
        text=True,
        capture_output=True,
        check=True,
    )
    log = proc.stdout + proc.stderr
    assert "done" in log and not any(
        e in log for e in ("?", "error", "halt", "FAIL")
    ), log[-1200:]
    dims = [int(t.strip()) for t in log.split("done")[0].split("chart")[1:]]
    assert len(dims) == len(data)
    for pos, (k, d) in enumerate(zip(dims, data)):
        samples = [a for u, b, c, a in ROWS if (u, b, c) == (i, s, pos)]
        assert (
            k
            == len(samples)
            == len(set(tuple(S.Rational(e, a[-1]) for e in a) for a in samples))
        )
        for a in samples:
            assert (
                len(a) == len(v)
                and a[-1] > 0
                and all(a[j] == a[-1] for j in d["basis"])
            )
            assert all(not a[j] for j in d["zero"])
            assert not any(linearized(lin(v, a), lin(v, a)))
        d["length"] = k
    print(i, s, len(v), len(eq), len(data), sum(dims), flush=True)
    return dict(axis=i, f=s, parameters=len(v) - 1, equations=len(eq), charts=data)


def point(j):
    i, s, _, a = ROWS[j]
    return lin(modular(i, form(s)), a)


def scaled(i, p, m, reverse=False):
    """Weight coordinates of p/m, or of its normalized reversal."""
    d = pr(i, p)
    if reverse:
        v = [{} for _ in pairs]
        for coords in d.values():
            for k, c in coords:
                assert c.q == 1
                v = badd(v, wedge(*(swap(z) for z in gpairs[k])), -int(c))
        d = pr(i, v)
    return {w: [(k, c / m) for k, c in L] for w, L in d.items()}


def compare():
    ds = [scaled(i, point(j), a[-1]) for j, (i, s, t, a) in enumerate(ROWS)]
    rev = [scaled(i, point(j), a[-1], True) for j, (i, s, t, a) in enumerate(ROWS)]
    action = [0, 5, 2, 6, 4, 1, 3, 7, 8, 9, 10]
    diag = {
        0: [1, -1, 1, -1, 1],
        2: [1, -1, 1, -1, 1],
        4: [S.Rational(-1, 2), 1, 1, 1, -2],
        10: [2, 1, 1, 1, S.Rational(1, 2)],
    }
    for j, d in enumerate(ds):
        M = S.Matrix(sorted(d))
        assert (
            M.rank() == 3
            and gcd(
                *(
                    int(M[list(t), list(c)].det())
                    for t in combinations(range(M.rows), 3)
                    for c in combinations(range(4), 3)
                )
            )
            == 1
        )
        for k, g in enumerate(ds):
            if j != k:
                assert not ratio(d, g)
            if k != action[j]:
                assert not ratio(d, rev[k])
        x = diag.get(j, [1] * 5)
        assert ratio(d, rev[action[j]]) == [
            S.prod(S.Rational(t) ** e for t, e in zip(x, w)) for w in sorted(d)
        ]
    return dict(
        reversal=action, diagonals={str(j): list(map(str, t)) for j, t in diag.items()}
    )


def normal_line(p, i, weight):
    """An actual Poisson line transverse to the scaled orbit."""
    q = dict(normals(i, p))[weight][0]
    assert not any(linearized(q, q)) and not any(linearized(p, q))
    assert rank([lie_derivative(g, p) for g in vectors] + [p, q]) == 25
    v = badd(p, q)
    assert rank([lie_derivative(g, v) for g in vectors] + [v]) == 25
    return q


def certify(j):
    i, s, t, a = ROWS[j]
    p = point(j)
    orbit = [lie_derivative(g, p) for g in vectors]
    assert rank(orbit) == 23 and rank(orbit + [p]) == 24
    assert sum(len(V) for V in wtparts(i)[1].values()) == 252
    normal = dict(normals(i, p))
    dims = [26, 25, 26, 24, 24, 25, 24, 26, 24, 26, 26]
    assert all(len(U) == 1 for U in normal.values()) and len(normal) + 24 == dims[j]
    if j in [1, 5]:
        b = -5 if j == 1 else 5
        q = normal_line(p, i, b)
        extra = [[k, list(w), c] for (k, w), c in sorted(sparse_column(q).items())]
    else:
        extra = None
    return dict(
        number=j,
        axis=i,
        section=s,
        chart=t,
        coefficients=a,
        tangent=dims[j],
        normal_weights=sorted(normal),
        extra=extra,
        lc=check_lc(j, p),
        previous=check_known(j, p),
    )


def compute():
    charts = [classify(i, s) for i in (20, 13) for s in forms[i]]
    assert sum(len(c["charts"]) for c in charts) == 281
    assert len(ROWS) == 11
    return dict(
        charts=charts,
        comparison=compare(),
        representatives=[certify(j) for j in range(11)],
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    data = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if args.write:
        DEST.write_text(data)
    assert DEST.read_text() == data
    print(
        "Verified 11 representatives, 9 divisor orbits and all first-order normal weights."
    )
