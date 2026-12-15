#!/usr/bin/env python3
"""Two nonroot codimension-one tori in Gr(2,5), including four components."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from pathlib import Path

import sympy as S

import polyvectors as P
from verify_components import jacobi_certificate, minor_certificate, PRIME
from verify_sixfold_q30_dimension import schouten, add_wedge

DEST = Path(__file__).resolve().parents[1]/"certificates"/"sixfold_torus_nonroot.json"
DEFS = {
    "A": [(0, 1, 0, 2)],
    "B": [(1, 0, 2, 0)],
    "D": [(0, 2, 1, 3), (0, 3, 1, 2)],
}
u, v = S.symbols("u v")
a, b, c, d, e, f = S.symbols("a b c d e f")
tor = [P.wedge(P.vectors[i], P.vectors[j]) for i, j in combinations(range(20, 24), 2)]
root = [P.wedge(P.vf(i, j), P.vf(j, i)) for i, j in combinations(range(4), 2)]
orders = [p for p in permutations(range(4)) if p[0] < p[-1]]
X = S.symbols("x:6")
x0, x1, x2, x3, x4, x5 = X
U, V, W = x0*x3-x1*x2, x0*x5-x1*x4, x2*x5-x3*x4
PFS = {
    "A0": x0*U*(x0*x4+x5)*W*(5*d+5*e+5*f+1),
    "A1": -x0*x2*V*(x0*W-x3*x5)*(5*d-5*e-5*f+1),
    "A2": x4*(x0**2-2*x1)*U*W*(5*d+5*e+5*f-1),
    "B0": -x1*(5*d+3)*W*(2*U*x4+x3*x5),
    "D0": (5*f-1)*U*W*(U-2)*(U*V-2*x0*x5),
    "D1": -2*x1*x2*U*(5*d+5*e-5*f-1)*(V*W+2*x4*x5),
    "D2": 2*(5*f-3)*V*W*(U-2)*(U**2+2*x1*x2),
    "D3": S.Integer(0),
}


def sign(perm):
    return [1 if perm.index(i) < perm.index(j) else -1 for i, j in combinations(range(4), 2)]


def label(perm):
    return "".join(map(str, perm))


def basis(kind, transpose=False):
    return [P.wedge(P.vf(j, i), P.vf(l, k)) if transpose
            else P.wedge(P.vf(i, j), P.vf(k, l)) for i, j, k, l in DEFS[kind]]


def matrix(cols):
    keys = sorted(set().union(*cols))
    return S.SparseMatrix(len(keys), len(cols),
                          {(i, j): r[k] for i, k in enumerate(keys)
                           for j, r in enumerate(cols) if k in r})


def br(y, z):
    return P.sparse_column(P.linearized(y, z))


def opposite(kind):
    L, M = basis(kind), basis(kind, True)
    assert all(not br(y, z) for y in L for z in L)
    assert all(not br(y, z) for y in M for z in M)
    columns = [br(y, z) for y, z in combinations_with_replacement(root, 2)]
    mixed = [br(y, z) for y in L for z in M]
    assert matrix(columns).rank() == 9
    mat = matrix(columns+mixed)
    ns = [r[-len(mixed):, :] for r in mat.nullspace()]
    assert mat.rank() == (12 if kind == "D" else 10)
    if kind == "D":
        assert S.Matrix.hstack(*ns, S.Matrix([0, 1, 1, 0])).rank() == 1
    else:
        assert all(r.is_zero_matrix for r in ns)
    return mat.rank()


def strata(kind):
    L = basis(kind)
    columns = [br(t, w) for w in L for t in tor[:3]]
    columns += [br(t, w) for w in L for t in root+tor[3:]]
    rows, piv = matrix(columns).rref()
    assert piv[:3*len(L)] == tuple(range(3*len(L)))
    rows = rows[:len(piv), :]
    assert len(piv) == {"A": 4, "B": 6, "D": 10}[kind]
    solutions, checks = [], {}
    for perm in orders:
        n = 3*len(L)
        base = S.Matrix(sign(perm)+[d, e, f])
        rhs = -rows[:, n:n+9]*base
        if kind == "D":
            rhs = rhs*u-rows[:, n+9:]*base*v
            equations = list(rhs[6:, :])+list(v*rhs[:3, :]-u*rhs[3:6, :])
            equations = [S.expand(y) for y in equations]
            assert all(r.free_symbols <= {u, v} for r in equations)
            gcd = S.factor(S.gcd_list(equations))
            assert gcd != 0
            points = [(1, z) for z in S.solve(gcd.subs(u, 1), v)]
            if not gcd.subs(u, 0):
                points.append((0, 1))
            checks[label(perm)] = str(gcd)
        else:
            assert all(not S.expand(y).free_symbols for y in rhs[3:, :])
            points = [] if any(S.expand(y) for y in rhs[3:, :]) else [(1, 0)]
            checks[label(perm)] = bool(points)
        for p, q in points:
            start = 0 if p else 3
            abc = rhs[start:start+3, :].subs({u: p, v: q}).applyfunc(S.expand)
            solutions.append((perm, p, q, tuple(abc)+(d, e, f)))
    assert len(solutions) == {"A": 8, "B": 2, "D": 10}[kind]
    return solutions, checks


def representatives(kind, sols):
    all_keys = {(perm, p, q) for perm, p, q, _ in sols}
    seen = set()
    for perm, p, q, s in sols:
        if (perm, p, q) in seen:
            continue
        orbit = set()
        for j, k in product((0, 1), repeat=2):
            tr = [0, 1, 2, 3, 4]
            pairs = [(0, 1), (2, 3)] if kind == "D" else [(1, 2), (3, 4)]
            for (i0, i1), swap in zip(pairs, (j, k)):
                if swap:
                    tr[i0], tr[i1] = tr[i1], tr[i0]
            w = tuple(tr[i] for i in perm+(4,))
            w = w[w.index(4)+1:]+w[:w.index(4)]
            w = min(w, w[::-1])
            p1, q1 = (q, p) if kind == "D" and j != k else (p, q)
            if p1:
                p1, q1 = 1, S.cancel(S.sympify(q1)/p1)
            orbit.add((w, p1, q1))
        assert orbit <= all_keys and not orbit & seen
        seen.update(orbit)
        yield perm, p, q, s, sorted(orbit)
    assert seen == all_keys


def cuts(kind, perm, p, q, s):
    extra = {}
    for (i, j, k, l), r in zip(DEFS[kind], [p, q]):
        if r:
            add_wedge(extra, P.labels.index((i, j)), P.labels.index((k, l)), S.Rational(r))
    order = perm+(4,)
    out = []
    for k in range(5):
        row = {}
        for i, j in combinations(order[k:]+order[:k], 2):
            add_wedge(row, P.labels.index((i, j)), P.labels.index((j, i)), S.Integer(1))
        for (i, j), r in zip(combinations(range(20, 24), 2), s):
            add_wedge(row, i, j, r)
        vals = [S.expand(w) for w in schouten(row, extra).values()]
        assert all(not v.free_symbols for v in vals)
        if not any(vals):
            out.append(k)
    return out


def point(kind, perm, p, q, s, vals):
    sub = dict(zip((d, e, f), vals))
    coefficients = (sign(perm) if perm else [0]*6)+[r.subs(sub) for r in s]+[p, q]
    row = [{} for _ in range(15)]
    for r, w in zip(coefficients, root+tor+basis(kind)):
        assert 10*r == int(10*r)
        row = P.badd(row, w, int(10*r))
    return row


def check_pfaffian(kind, perm, p, q, s, formula):
    for vals in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        row = point(kind, perm, p, q, s, vals)
        pf = S.Poly(1000*formula.subs(dict(zip((d, e, f), vals))), *X).as_dict()
        assert P.bivector_pfaffian(row) == pf


def compute():
    report = dict(prime=PRIME, opposite_ranks=[opposite(k) for k in "AD"], cases={})
    for kind in "ABD":
        sols, checks = strata(kind)
        reps = []
        for j, (perm, p, q, s, orbit) in enumerate(representatives(kind, sols)):
            key = kind+str(j)
            check_pfaffian(kind, perm, p, q, s, PFS[key])
            lift = cuts(kind, perm, p, q, s)
            assert lift == {"A2": [0, 3, 4], "B0": [0, 3, 4],
                            "D1": [0, 2, 4], "D3": [0, 2, 4]}.get(key, [])
            rec = dict(key=key, order=label(perm), pair=[str(p), str(q)],
                       cartan=list(map(str, s)), pfaffian=str(PFS[key]), cuts=lift,
                       orbit=[[label(w), str(i), str(k)] for w, i, k in orbit])
            val = point(kind, perm, p, q, s, (3, 11, 17))
            orbitcols = [P.sparse_column(P.lie_derivative(VF, val)) for VF in P.vectors]
            rec["jacobi"] = jacobi_certificate(val)
            rec["orbit_rank"] = P.rank_columns(orbitcols, p=PRIME)
            familycols = [P.sparse_column(point(kind, perm, p, q, s, vals))
                          for vals in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]]
            rec["family"] = minor_certificate(orbitcols+familycols)
            assert rec["orbit_rank"] == 21 and rec["jacobi"]["rank_mod_prime"] == 227
            assert rec["family"]["rank_mod_prime"] == 25
            reps.append(rec)
        s0 = [r-r.subs({d: 0, e: 0, f: 0}) for r in sols[0][-1]]
        for t0 in [-1, 0, 1]:
            pf = -5*f*t0*U**3*V*W if kind == "D" else S.Integer(0)
            check_pfaffian(kind, None, 1, t0, s0, pf)
        report["cases"][kind] = dict(compatibility=checks, reps=reps)
    return report


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(compute(), ensure_ascii=False, sort_keys=True, indent=2)+"\n"
    if args.write:
        DEST.write_text(data)
    assert data == DEST.read_text()
    print("Verified eight nonroot torus families and their 25-dimensional components.")
