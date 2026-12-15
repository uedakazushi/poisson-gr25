#!/usr/bin/env python3
"""Log canonical quadratic/cubic divisors on the two regular simple axes of Gr(2,5)."""

from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, combinations_with_replacement as cwr, product
import json
from math import gcd, lcm
from pathlib import Path
import subprocess

import sympy as S
from flint import fmpq_mat
import polyvectors as P
from verify_sixfold_torus_multiroot import (
    B,
    gpairs,
    labels,
    vf,
    rank_columns,
    add,
    mul,
    rank,
    sparse_column,
    lin,
    linearized,
    ham,
    div,
    terms2,
    P as PL,
)
from verify_sixfold_torus_weights import lines
from verify_borel_reduction import reflection
from verify_sixfold_axis_linear import check_known, wtparts
from verify_sixfold_torus_multiroot import null

DEST = (
    Path(__file__).resolve().parents[1] / "certificates" / "sixfold_axis_quadratic.json"
)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def axis(i):
    return [a - sum(lines[i - 1]["axis"]) // 5 for a in lines[i - 1]["axis"]]


def pairweight(k):
    j, l = gpairs[k]
    a, b = labels[j]
    c, d = labels[l]
    return tuple((a == i) + (c == i) - (b == i) - (d == i) for i in range(5))


@lru_cache(None)
def invariant(i):
    js = [k for k in range(len(B)) if dot(pairweight(k), axis(i)) == 0]
    v = [B[k] for k in js]
    _, ind, _ = rank_columns(list(map(sparse_column, v)), keep_certificate=True)
    assert rank(v) == len(ind) == lines[i - 1]["dimension"]
    return tuple(js[j] for j in ind)


def quadrics(i):
    h = axis(i)
    Q = {
        a + b: mul(PL[a], PL[b])
        for a, b in cwr(sorted(k for k in PL if len(k) == 2), 2)
        if sum(h[int(j)] for j in a + b) == 0
    }
    inds = rank_columns(list(Q.values()), keep_certificate=True)[1]
    kept = {k: Q[k] for j, k in enumerate(Q) if j in inds}
    assert set(Q) - set(kept) == {"0413"}
    return kept


def charts(ww, order):
    """Choose the first independent normalized entries of a weight support."""
    assert sorted(order) == [j for j, w in enumerate(ww) if any(w)]

    @lru_cache(None)
    def independent(T, k):
        return fmpq_mat([ww[j] for j in T + (k,)]).rank() == len(T) + 1

    def rec(m, T, Z):
        if len(T) == 3:
            yield T, Z
            return
        if m == len(order):
            return
        k = order[m]
        if independent(T, k):
            yield from rec(m + 1, T + (k,), Z)
            yield from rec(m + 1, T, Z + (k,))
        else:
            yield from rec(m + 1, T, Z)

    return list(rec(0, (), ()))


def rows(mat, mon):
    R, r = mat.rref()
    out = []
    for j in range(r):
        cols = [k for k in range(len(mon)) if R[j, k]]
        scale = lcm(*(int(R[j, k].denominator) for k in cols))
        out.append(
            "+".join(str(int(R[j, k] * scale)) + "*" + mon[k] for k in cols).replace(
                "+-", "-"
            )
        )
    return out


def ideals(i, v, Q):
    """Row-reduce the modular identity with c=-1 and polarized Jacobi."""
    H = [{} for _ in range(6)]
    for j, a in enumerate(axis(i)):
        H = [add(r, x, a) for r, x in zip(H, vf(j, j))]

    def mod(p, f):
        return sparse_column(
            [add(mul(f, add({}, r, 2)), s, -5) for r, s in zip(div(p), ham(p, f))]
        )

    D = [mod(p, f) for p in v for f in Q.values()]
    D.extend(sparse_column([mul(f, x) for x in H]) for f in Q.values())
    m, n = len(v), len(Q)
    DM = rows(
        fmpq_mat(terms2(D)),
        [f"a{j}*x{k}" for j in range(m) for k in range(n)]
        + [f"x{k}" for k in range(n)],
    )
    pairs = list(cwr(range(m), 2))
    J = [sparse_column(linearized(v[j], v[k])) for j, k in pairs]
    JM = rows(
        fmpq_mat(terms2(J)), [("2*" if j != k else "") + f"a{j}*a{k}" for j, k in pairs]
    )
    return DM, JM


def search(i, V, Q, chart):
    """Solve every chart over Q. The two length-two charts split linearly."""
    m, n = len(V), len(Q)
    D, J = ideals(i, V, Q)
    symbols = S.symbols("a:" + str(m)) + S.symbols("x:" + str(n))
    txt = [
        f'ring rg=0,({",".join(map(str,symbols))}),dp;',
        "option(redSB);",
        f'ideal D={",".join(D)};',
        f'ideal J={",".join(J)};',
        "ideal G,K;",
        f"""proc solveChart (int m, ideal G){{
           int j; ideal B; ideal X=0;
           for(j=1;j<={n};j++){{
            B=std(G+X+ideal(var({m}+j)-1));
            if(B[1]!=1){{"hit",m,j;dim(B);vdim(B);size(B);print(B);}}
            X=X+ideal(var({m}+j));
           }}
       }}""",
    ]
    for k, (T, Z) in enumerate(chart):
        cc = ",".join([f"a{j}-1" for j in T] + [f"a{j}" for j in Z])
        txt.append(
            f"K=std(J+ideal({cc})); if(K[1]!=1){{G=std(K+reduce(D,K));solveChart({k},G);}}"
        )
    txt += ['"done";', "quit;"]
    run = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(txt),
        text=True,
        capture_output=True,
        check=True,
    )
    assert "error" not in (run.stdout + run.stderr).lower()
    assert "?" not in run.stdout + run.stderr and run.stdout.strip().endswith("done")

    points = []
    for r in run.stdout.split("hit ")[1:]:
        q = r.splitlines()
        length = int(q[2])
        assert list(map(int, q[1:4])) == [0, length, m + n] and length in [1, 2]
        eq = [S.sympify(a.strip().rstrip(",")) for a in q[4 : 4 + m + n]]
        systems = [eq]
        if length == 2:
            c, factors = S.factor_list(eq[-1])
            assert len(factors) == 2 and all(d == 1 for g, d in factors)
            systems = [eq[:-1] + [g] for g, d in factors]
        for system in systems:
            sol = next(iter(S.linsolve(system, symbols)))
            assert len(sol) == m + n and all(x.is_Rational for x in sol)
            points.append((q[0].strip().replace(" ", "_"), sol))
    return points, (len(D), len(J))


def prepare(i):
    indices = invariant(i)
    V = [B[k] for k in indices]
    weights = [pairweight(k) for k in indices]
    Q = quadrics(i)
    order = (
        [15, 24, 1, 9, 23, 25, 13, 20, 6, 19, 2, 14, 10, 21, 3, 8, 11, 18, 5, 17]
        if i == 13
        else [j for j, w in enumerate(weights) if any(w)]
    )
    chart = charts(weights, order)
    return V, weights, Q, order, chart


def reducible(i, Q, v):
    """Products of opposite-weight Pluecker sections via 0413 = 0314 - 0134."""
    a, b, c, d, e, f, g, h = [
        dict(zip(Q, v)).get(x, 0)
        for x in ["0134", "0224", "0314", "0323", "0404", "1214", "1223", "1313"]
    ]
    if sum(bool(x) for x in v) == 1:
        return True
    return not any([b, d, f, g, a + c]) or (
        i == 13 and not any([a, b, e, h]) and c * g == d * f
    )


def cyclic_limit(V, a, ww):
    weights = sorted({w for w, c in zip(ww, a) if c and any(w)})
    u = next(
        (0,) + z + (0,)
        for z in product(range(-4, 5), repeat=3)
        if all(dot((0,) + z + (0,), w) > 0 for w in weights)
    )
    p = lin(V, [0 if any(w) else c for w, c in zip(ww, a)])
    pf = P.bivector_pfaffian(p)
    assert pf
    from itertools import permutations

    for perm in permutations("1234"):
        cycle = "0" + "".join(perm)
        r = {(0,) * 6: 1}
        for i, j in zip(cycle, cycle[1:] + cycle[:1]):
            r = mul(r, PL["".join(sorted([i, j]))])
        m = next(iter(r))
        if m in pf and not add(add({}, r, pf[m]), pf, -r[m]):
            return u, cycle
    raise AssertionError("not cyclic")


def extra_direction(p, gb, bb):
    """The unique weight-5 tangent direction, recorded in affine chart coordinates."""
    L = bb[5]
    cols = [sparse_column(linearized(p, v)) for v in L]
    assert not gb[5] and fmpq_mat(terms2(cols)).rank() == len(L) - 1
    (q,) = null(L, cols)
    assert not any(linearized(p, q)) and not any(linearized(q, q))
    z = P.badd(p, q)
    orbit = [P.lie_derivative(g, z) for g in P.vectors]
    assert rank(orbit) == 24 and rank(orbit + [z]) == 25
    # Compare the two different splittings of the degree at the open orbit.
    from verify_sixfold_axis_linear import point, normal_line

    x = point(1)
    expected = P.badd(x, normal_line(x, 20, -5), 4)
    coeff = {
        3: -1, 18: -2, 29: 1, 39: 2, 54: -1, 59: 2, 86: 2, 108: 1,
        124: 2, 129: 1, 134: 4, 171: 1, 188: -1, 272: 1, 164: -2,
        215: -2, 224: -1, 232: 2, 255: 4,
    }
    assert not any(P.badd(z, lin([B[j] for j in coeff], list(coeff.values())), -1))
    d, perm = (-2, -2, 2, -2, 1), (4, 1, 2, 3, 0)

    def move(k):
        a, b = labels[k]
        i, l = perm[a], perm[b]
        if a == b:
            return [add(v, w, -1) for v, w in zip(vf(i, i), vf(perm[4], perm[4]))]
        return [add({}, v, S.Rational(d[i], d[l])) for v in vf(i, l)]

    moved = [{} for _ in P.pairs]
    for j, c in coeff.items():
        moved = P.badd(moved, P.wedge(*(move(k) for k in gpairs[j])), c)
    assert not any(P.badd(moved, expected, -1))
    return [[k, list(m), x] for (k, m), x in sorted(sparse_column(q).items())]


def examine(i, tag, V, ww, Q, sol):
    m = len(V)
    scale = lcm(*(r.q for r in sol))
    a = [int(x * scale) for x in sol[:m]]
    p = lin(V, a)
    assert not any(linearized(p, p))
    orbit = [P.lie_derivative(g, p) for g in P.vectors]
    assert rank(orbit) == 23 and rank(orbit + [p]) == 24
    limit = cyclic_limit(V, a, ww)
    R = reflection(p)
    sign = next((s for s in [1, -1] if not any(P.badd(p, R, -s))), 0)
    gb, bb = wtparts(i)
    assert sum(map(len, bb.values())) == 252
    tangent = {}
    for j, L in sorted(bb.items()):
        cols = [sparse_column(linearized(p, v)) for v in L]
        tangent[str(j)] = len(L) - fmpq_mat(terms2(cols)).rank()
    dim = sum(tangent.values())
    weights = sorted({w for w, c in zip(ww, a) if c and any(w)})
    minors = [
        int(S.Matrix(W)[:, J].det())
        for W in combinations(weights, 3)
        for J in combinations(range(5), 3)
    ]
    idx = gcd(*minors)
    known = check_known(tag, p) if i == 13 else None
    if sign:
        known = {"component": "pure+" if sign == 1 else "pure-"}
    assert bool(known) == (dim == 26)
    assert dim in (24, 25, 26)
    assert idx == 1
    F = {}
    H = [{} for _ in range(6)]
    for j, t in enumerate(axis(i)):
        H = [add(r, x, t) for r, x in zip(H, vf(j, j))]
    for f, t in zip(Q.values(), sol[m:]):
        F = add(F, f, int(t * scale))
    assert not any(
        add(mul(F, add(add({}, d, 2), h, scale)), x, -5)
        for d, x, h in zip(div(p), ham(p, F), H)
    )
    return dict(
        tag=tag,
        solution=list(map(str, sol)),
        integer_multiplier=scale,
        form_support=sorted(k for k, t in zip(Q, sol[m:]) if t),
        support=weights,
        diagonal_index=idx,
        cyclic_limit=limit,
        reflection_eigenvalue=sign,
        tangent_weight_dimensions=tangent,
        dimension=dim,
        known=known,
        extra=extra_direction(p, gb, bb) if tag == "23_1" else None,
    )


def classify(i):
    V, ww, Q, order, chart = prepare(i)
    points, ranks = search(i, V, Q, chart)
    out = []
    excluded = []
    for tag, s in points:
        if reducible(i, Q, s[len(V) :]):
            excluded.append([tag, list(map(str, s[len(V) :]))])
        else:
            out.append(examine(i, tag, V, ww, Q, s))
    for p in out:
        # The support of the unique smaller prime factor in our Pluecker basis
        # is T-invariant. Reversal just exchanges 0323 and 1214 on axis 13.
        f = p["form_support"]
        frev = sorted({"0323": "1214", "1214": "0323"}.get(x, x) for x in f)
        rev = sorted(w[::-1] for w in p["support"])
        p["reversal"] = [
            q["tag"]
            for q in out
            if q["form_support"] == frev
            and q["support"] == rev
            and q["dimension"] == p["dimension"]
        ]
        p["equal_support"] = [
            q["tag"]
            for q in out
            if q["form_support"] == f
            and q["support"] == p["support"]
            and q["dimension"] == p["dimension"]
        ]
        assert p["equal_support"] == [p["tag"]]
        assert p["reversal"] == [
            {"23_1": "111_1", "111_1": "23_1"}.get(p["tag"], p["tag"])
        ]
    assert (len(points), len(out)) == ((13, 9) if i == 13 else (9, 2))
    return dict(
        axis=axis(i),
        basis=invariant(i),
        quadrics=list(Q),
        order=order,
        charts=len(chart),
        equations=ranks,
        excluded=excluded,
        solutions=out,
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = {str(i): classify(i) for i in [13, 20]}
    encoded = json.dumps(data, indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(encoded)
    assert DEST.read_text() == encoded
    print(
        "Verified 11 quadratic representatives, 10 projective orbits on axes 13 and 20."
    )


if __name__ == "__main__":
    main()
