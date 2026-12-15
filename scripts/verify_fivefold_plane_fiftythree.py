#!/usr/bin/env python3
"""The six remaining saturations on plane 53, and their three deformations."""
from argparse import ArgumentParser
from pathlib import Path
import json
import subprocess

import sympy as S
import verify_fivefold_plane_axis as A
import verify_intrinsic_orbit_action as AA
from verify_fivefold_plane_negative import (
    E, V, F, W, dot, jacobian, span, col, bracket, orbit, weighted_equations,
)
from verify_fivefold_nonvertical_e5 import evaluate
from verify_fivefold_jump_sextics import FRAME
from verify_fivefold_jump_smooth import pfaffians
from verify_fivefold_b_geometry import chart

DEST = A.DEST.with_name("fivefold_plane_fiftythree.json")
u, v = S.symbols("u v")

ARC={
0: [{32: -1, 39: u, 46: 1 - v, 51: -u - 1, 53: -v, 83: -2, 94: 1 - u, 106: u, 108: 1}, {91: -2*(2*u + 1), 97: 4*u - 1, 14: -u - 1, 27: 2*u + v, 34: -2*u - v - 1, 36: -(2*u + 1)*(v - 1), 42: 2*u*v - 2*u + v, 47: -2*(u*v + u + 1), 54: -2*u*(v + 1), 64: -u}, {61: 4*u, 11: -2*u*(v - 1), 17: 2*u*(v + 1), 21: -2*u*v + 3*u - v + 1, 25: -2*u*v + 2*u - v - 1, 28: u*(2*v - 1), 30: -4*u - 2*v - 1, 35: -2*u*v}, {1: u*(2*v - 3), 5: 2*u*v, 22: 4*u*v + 2*v + 1, 31: -4*u*v}, {2: -4*u*v}],
2: [{32: -1, 39: -u*v*(v - 2), 46: v*(v - 2), 51: u*v - 2*u - 1, 53: -2, 83: -2, 94: -u*v + 1, 106: u, 108: 1}, {91: -2*v*(2*u + 1), 97: 4*u - v, 14: -v*(u*v + 1), 27: v*(2*u - v + 3), 34: -2*u - 3, 36: v**2*(2*u + 1)*(v - 2), 42: 2*v*(u*v + 1), 47: 2*v*(u*v - 4*u - 1), 54: -2*u*(v + 2), 64: u*(v - 2)}, {61: 4*u*v, 11: 2*u*v**2*(v - 2), 17: 2*u*v*(v + 2), 21: v**2*(u + 1)*(v - 2), 25: -v*(2*u + 3), 28: -u*v*(v - 4), 30: -v*(4*u - v + 6), 35: -4*u}, {1: -u*v**2*(v - 2), 5: 4*u*v, 22: v**2*(8*u - v + 6), 31: -8*u*v}, {2: -8*u*v**2}],
4: [{32: -1, 46: 1, 51: v, 53: 2*v, 83: -2, 94: -v, 108: u}, {61: v + 1, 17: v + 1, 30: -2*v}, {2: (v+1)/2}],
}

# index: (normal column to omit, length at the sample)
CASES = {(0, 0): (None, 28), (0, 2): (None, 27), (1, 1): (None, 30),
         (1, 0): (97, 13), (1, 2): (97, 13), (1, 4): (61, 22)}


def graphs():
    assert A.cases[53][2] == (1, 0, -2, 3)
    for s, _, p, _, _ in A.prep(53):
        for (m, a, k), sub, section, label in A.read_graphs():
            if (m, a) != (53, s) or label != "?":
                continue
            assert not section
            z = {i: y for i, f in p.items() if (y := S.cancel(f.xreplace(sub)))}
            yield (s, k), AA.pullback(5, FRAME, z)


def encode(q):
    return {str(i): str(S.factor(f)) for i, f in sorted(q.items())}


def arc(k, h):
    x = A.X
    vals = {x[30]: 2, x[61]: 0, x[67] if k == 4 else x[11]: 1,
            x[17]: v, x[21]: u, x[28]: v if k == 4 else u*v-1}
    if k == 4:
        vals[x[11]] = u
    seq = [{i: S.sympify(f) for i, f in row.items()} for row in ARC[k]]
    assert seq[0] == {i: y for i, f in h.items() if (y := S.factor(f.xreplace(vals)))}
    # Check every coefficient of the Schouten bracket.
    for n in range(2*len(seq)-1):
        eqs = {}
        for i, a in enumerate(seq):
            if 0 <= n-i < len(seq):
                A.M.A.add(eqs, A.M.A.pair(a, seq[n-i]))
        assert not A.M.A.tidy(eqs)
    shifts = [3+z[0]+2*z[2] for z in W]
    assert all(shifts[i] == j*(2 if k == 4 else 1)
               for j, row in enumerate(seq) for i in row)
    assert A.M.U.rank(seq[0], seq[1]) == [14, 16, 17]

    # For a nonzero curve parameter the grading and scalar bring it to 1.
    q = {i: f for row in seq for i, f in row.items()}
    assert {W[i][2] for i in q} == {-2, -1}
    p = S.SparseMatrix(126, 1, {(i, 0): f for i, f in q.items() if W[i][2] == -1})
    cols = [AA.lie_action(5, a)*p for a in AA.lie_basis(5) if not any(a.row(2))]
    assert len(cols) == 10
    ranks = [S.Matrix.hstack(*m).to_DM().rank() for m in (cols, cols+[p])]
    assert ranks == {0: [10, 11], 2: [10, 10], 4: [9, 10]}[k]
    return seq, ranks


def point(row, vals):
    return {i: F(str(f.subs(vals))) for i, f in row.items() if f.subs(vals)}


def tangent(q, h, vals):
    return orbit(q)+[col(V.combine(point({i: f.diff(x) for i, f in h.items()}, vals), E))
                     for x in vals]


def verify_constant(q, h, vals, expected):
    m = V.combine(q, E)
    r = len(span(evaluate(tangent(m, h, vals))))
    assert r == expected
    pf = pfaffians(m)
    return dict(evaluation=r, pfaffians=[str(f) for f in pf])


def normal(key, h, vals, data):
    omit, bound = CASES[key]
    c = point(h, vals)
    q = V.combine(c, E)
    assert not bracket(q, q)
    T = span(tangent(q, h, vals))
    assert len(T) == 16 and len(span(orbit(q))) == 14
    shifts = [3+z[0]+2*z[2] for z in W]
    assert all(shifts[j] == 0 for j in h)
    D = jacobian(c)
    basis, degrees = [], []
    for a in D.relations:
        if not T.add(col(V.combine(a, E)), 100+max(a))[0]:
            continue
        if max(a) == omit:
            continue
        degree = shifts[max(a)]
        assert degree > 0 and all(shifts[i] == degree for i in a)
        basis.append(a)
        degrees.append(degree)
    assert len(T) == 126-len(D) == 16+len(basis)+int(omit is not None)
    cutoff = 6 if key == (1, 4) else 4
    zs, eqs, counts = weighted_equations(D, basis, degrees, cutoff, shifts, 1)
    code = (
        f"ring R=0,({','.join(map(str,zs))}),wp({','.join(map(str,degrees))});\n"
        f"ideal I=std(ideal({','.join(eqs)}));\n"
        f'if(dim(I)==0 && vdim(I)=={bound}){{print("DONE");}}\nquit;\n'
    )
    run = subprocess.run(["Singular", "-q"], input=code, text=True,
                         capture_output=True, check=True)
    assert "DONE" in run.stdout and "?" not in run.stdout+run.stderr, run.stdout[:800]
    data.update(point=encode(c), tangent=len(T), free=[max(a) for a in basis],
                omitted=omit, weights=degrees, counts=counts, bound=bound)


def compute():
    rows = dict(graphs())
    assert set(rows) == set(CASES)
    out = {}
    for key, h in rows.items():
        s, k = key
        params = sorted(set().union(*(f.free_symbols for f in h.values())), key=str)
        vals = {x: S.Integer(2*i+3) for i, x in enumerate(params)}
        data = dict(graph=encode(h))
        if s == 0:
            mat = chart(h)
            assert mat[0, 1] == 1 and mat[0, 2] == mat[1, 2] == mat[2, 4] == 0
        if key == (1, 1):
            assert all(W[i][2] < 0 for i in h)
        if CASES[key][0] is not None:
            seq, ranks = arc(k, h)
            data.update(arc=[encode(z) for z in seq], projection_ranks=ranks)
            h = seq[0]
            if k == 4:
                vals = {u: S.Integer(7), v: S.Integer(10)}
            elif k == 0:
                vals = {v: S.Integer(7), u: S.Integer(10)}
            else:
                vals = {u: S.Integer(7), v: S.Rational(11, 7)}
            full = {i: f for z in seq for i, f in z.items()}
            data["constants"] = verify_constant(point(full, vals), full, vals, 7)
        else:
            p = S.SparseMatrix(126, 1, {(i, 0): f.subs(vals) for i, f in h.items()})
            y = S.diag(-1, 0, -2, 1, 0)
            cols = [AA.lie_action(5, m)*p for m in AA.lie_basis(5) if m*y == y*m]
            assert len(cols) == 5 and S.Matrix.hstack(*cols).rank() == 5
            data["constants"] = verify_constant(point(h, vals), h, vals, 7 if s else 8)
        normal(key, h, vals, data)
        out[f"{s}_{k}"] = data
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--certificate", type=Path, default=DEST)
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        args.certificate.write_text(json.dumps(result, indent=2)+"\n")
    else:
        assert result == json.loads(args.certificate.read_text())
    print("PASS: six components from plane 53, three each in dimensions 16 and 17.")
