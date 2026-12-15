#!/usr/bin/env python3
"""Two double components from mixed weight lines, over Q and Q[t]."""

from argparse import ArgumentParser
import json

import flint
import sympy as S

import verify_fivefold_projective_lines as C
from verify_fivefold_nonvertical_e5 import (
    A, E, F, P, V, bracket, col, evaluate, orbit, rank,
)
from verify_fivefold_quintic_local import (
    convert, determinant_up_to_sign, sample, span,
)
from verify_fivefold_qstar_open_fourteen import matrix_from_lie

DEST = C.DEST.with_name("fivefold_mixed_double.json")
K = flint.fmpq_mpoly_ctx.get(("t",))
(t,) = K.gens()
one = K.constant(1)
GENERIC = [13, 14, 15, 111, 112]
NAMES = ["G", "family", "thickening", "Jacobi", "augmented"]


def M9(z, u, v):
    return {12: -u*z/2, 40: -(u+v)*z, 71: (u-v)*z, 34: -u/2,
            54: v, 64: -u/2, 97: u, 102: v}


def M17(z, u, v):
    return {36: z, 41: u, 56: v, 10: -2*v/3, 13: u+4*v/3,
            15: u+4*v/3, 23: u}


def R9(z, u, v):
    return {i: (1 if i != 45 else -1)+z*0 for i in [95, 52, 77, 82, 93, 45]}


def R17(z, u, v):
    return {93: 6*u-v, 62: v-6*u, 46: -9*z, 39: -6*z, 77: 2*(3*u-2*v),
            19: -(3*u-2*v), 52: 2*(3*u-2*v), 45: 3*u-2*v}


def source(j, k, M):
    z, u, v = S.symbols("z u v")
    data = json.loads(C.DEST.read_text())["cases"][j]
    piece = data["pieces"][k]
    assert data["case"] == j and piece["index"] == [k, 0] and piece["dim"] == 3
    row = M(z, u, v)
    assert set(row) <= set(data["indices"])
    sub = {x: row.get(i, 0) for i, x in enumerate(C.x)}
    ideal = C.IDEALS[str(j)][k]
    for g in ideal.split(","):
        assert S.expand(S.sympify(g).xreplace(sub)) == 0
    weights = sorted({C.W[i] for i in row})
    assert [list(w) for w in weights] == piece["support"]
    assert len(C.orbit(tuple(weights))) == (4 if j == 9 else 8)
    if j == 9:
        g = S.eye(5)
        g[0, 3], g[3, 0] = 1, -1
        g[0, 0] = g[3, 3] = 0
        assert A.pullback(5, g, M(S.Integer(1), u, v)) == M(S.Integer(1), u, -v)
    else:
        basis = {i: matrix_from_lie({i: 1}) for i in range(5, 10)}
        assert basis[6].todok() == {(4, 0): 1, (3, 1): 1}
        for i, pos in [(5, (4, 1)), (7, (3, 0)), (8, (2, 0)), (9, (2, 1))]:
            assert basis[i].todok() == {pos: 1}
        for a in basis.values():
            for b in basis.values():
                assert a*b == S.zeros(5)
    return dict(piece=[j, k], weights=piece["support"], ideal=ideal)


def identities(j, M, R):
    z, u, v, *chart = flint.fmpq_mpoly_ctx.get(tuple("zuvabcde")).gens()
    p = V.combine(M(z, u, v), E)
    n = V.combine(R(z, u, v), E)
    assert not bracket(p, p) and not bracket(p, n)
    if j == 17:
        assert not orbit(p)[6]
    else:
        assert matrix_from_lie({11: 1, 5: -1}).todok() == {(2, 4): 1, (4, 1): -1}
        acts = orbit(V.combine(M(z*0+1, u, v), E))
        assert acts[11] == acts[5]
    q = {}
    for (i, l), poly in zip(P.pairs, p):
        if l < 5:
            q[i, l] = sum(c*S.prod(x**a for x, a in zip(chart, mon))
                          for mon, c in poly.items())
    pf = []
    for k in range(5):
        a, b, c, d = (i for i in range(5) if i != k)
        pf.append((-1)**k * (q[a, b]*q[c, d]-q[a, c]*q[b, d]+q[a, d]*q[b, c]))
    assert any(pf) == (j == 17)
    if j == 17:
        a, b, c, d, e = chart
        delta = a*c-b*b
        assert pf[0] == 2*z*(u+v/3)*c*c*delta*(b*e-c*d)
        assert pf[3] == z*(u-5*v/3)*c*c*delta**2
    assert not (pf[0]*pf[4]**2-pf[1]*pf[3]*pf[4]+pf[2]*pf[3]**2)
    return dict(signed_pfaffians=list(map(str, pf)), psi="0")


def matrices(M, R, u=t, v=one):
    row = M(one, u, v)
    p = V.combine(row, E)
    n = V.combine(R(one, u, v), E)
    d = V.combine({i: x.derivative(0) for i, x in row.items()}, E)
    J = convert([bracket(p, e) for e in E]+[bracket(n, n)])
    O = convert(orbit(p)+[col(d), col(n)])
    return [O[:-2], O[:-1], O, J[:-1], J]


def minor(columns, expected, j, roots):
    report = rank(sample(columns, F(3)), expected)
    rows = list(span(sample(columns, F(3))).pivots)
    sub = [{i: columns[l][k] for i, k in enumerate(rows) if k in columns[l]}
           for l in report["cols"]]
    det = determinant_up_to_sign(sub)
    assert abs(det(F(3))) == abs(F(report["det"]))
    factors = []
    for f, k in det.factor()[1]:
        if f.degree() == 1:
            roots.add(-f[0]/f[1])
        else:
            assert j == 9 and f.degree() == 2
            assert f[0] == f[1] and 4*f[2] == 5*f[0]
        factors.append(([str(f[i]) for i in range(f.degree()+1)], k))
    report["factors_low_to_high"] = sorted(factors)
    return report


def compute(j, k, M, R):
    out = source(j, k, M) | identities(j, M, R)
    arrays = matrices(M, R)
    roots = set()
    out["minors_at_3"] = {name: minor(c, d, j, roots)
                          for name, c, d in zip(NAMES, arrays, GENERIC)}
    out["evaluation_at_3"] = rank(evaluate(sample(arrays[1], F(3))),
                                  7 if j == 9 else 9)
    checks = {}
    for a in sorted(roots):
        checks[str(a)] = [len(span(sample(c, a))) for c in arrays]
    checks["inf"] = [len(span(sample(c, F(0)))) for c in matrices(M, R, one, t)]
    for r in checks.values():
        assert r == GENERIC or r[3] < 111
    if j == 9:
        jumps = {
            104: ["0"], 107: ["2", "-2"], 108: ["2/3", "-2/3"],
            109: ["1", "-1", "inf"], 110: ["2/5", "-2/5", "2/7", "-2/7"],
        }
    else:
        jumps = {
            104: ["-1"], 106: ["1/3", "inf"], 108: ["-5/9"],
            109: ["-7/3", "-5/3", "-1/3", "-1/9"],
            110: ["-11/3", "-13/9", "1", "5/3"],
        }
        extra = {"-1": [5, 9], "5/3": [7], "-7/3": [8]}
        assert set(extra) <= set(checks)
        for a, r in checks.items():
            assert r[0] == 13-len(extra.get(a, []))
        for a, indices in extra.items():
            cols = sample(arrays[0], F(a))
            assert all(not cols[i] for i in indices)
        out["extra_lie"] = extra
    out["checks"] = checks
    out["jumps"] = {a: 126-r[3] for a, r in checks.items() if r[3] < 111}
    assert out["jumps"] == {a: 126-r for r, xs in jumps.items() for a in xs}
    return out


def main():
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = dict(ranks=NAMES, generic=GENERIC,
                D9_1=compute(9, 1, M9, R9), D17_5=compute(17, 5, M17, R17))
    raw = json.dumps(data, sort_keys=True, indent=2)+"\n"
    if args.write:
        DEST.write_text(raw)
    else:
        assert DEST.read_text() == raw
    print("D9_1, D17_5: two double components, 12+12 exceptional parameters")


if __name__ == "__main__":
    main()
