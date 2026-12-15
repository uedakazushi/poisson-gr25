#!/usr/bin/env python3
"""One repeated pair of weights on a one-dimensional torus, Gr(2,5)."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import gcd, lcm
from pathlib import Path
import subprocess

import sympy as S

import polyvectors as P
from verify_sixfold_regular_axes import ZERO, flats, jacobi, neg
from verify_sixfold_t2_pair import basis, br, combo, field, matrix, root, tor

HERE = Path(__file__).resolve().parent
DEST = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "sixfold_one_root_axes.json"
AXES = (7, 8, 11, 12)


def space(n):
    data = flats.lines[n-1]
    cols = tor + root
    weights = [ZERO]*12
    layers = defaultdict(list)
    roots = [w for w in data["weights"] if sum(map(abs, w)) == 2]
    beta, = roots
    i, j = beta.index(1), beta.index(-1)
    for w in data["weights"]:
        for b in (w, neg(w)):
            if sum(map(abs, b)) == 2:
                s, t = b.index(1), b.index(-1)
                cols.extend(P.wedge(P.vf(s, t), P.vf(k, k)) for k in range(4))
                other = [x for x in range(5) if x not in (s, t)]
                cols.extend(P.wedge(P.vf(s, k), P.vf(k, t)) for k in other[:2])
            else:
                tail = tuple(h for k, h in enumerate(b) if k not in (i, j))
                for pair in basis(b):
                    layers[tail].append(len(cols))
                    cols.append(field(pair))
            weights.extend([b]*(len(cols)-len(weights)))
    assert len(cols) == len(weights) == data["dimension"]
    assert matrix([P.sparse_column(q) for q in cols]).rank() == len(cols)
    u, v, p, q = layers.keys()
    assert neg(u) == v and neg(p) == q and S.Matrix([u, p]).rank() == 2
    plus = [k for k, w in enumerate(weights) if w == beta]
    minus = [k for k, w in enumerate(weights) if w == neg(beta)]
    return cols, weights, list(layers.values()), plus, minus, [u, p]


def scale(vec):
    m = lcm(*(x.q for x in vec))
    return [int(x*m) for x in vec]


def axis12(cols, weights, layers, plus, minus):
    u, v, p, q = layers
    assert layers == [[24, 26], [25, 27], [28, 30, 31, 34], [29, 32, 33, 35]]
    assert plus == list(range(12, 18)) and minus == list(range(18, 24))

    def kernel(active, indices):
        return S.Matrix.vstack(*(matrix([br(cols[i], cols[j]) for j in indices])
                                 for i in active)).nullspace()

    def support(active, indices):
        k = kernel(active, indices)
        return [i for t, i in enumerate(indices) if any(c[t] for c in k)]

    out = []
    for r, a, b in [(25, 31, 33), (27, 28, 35)]:
        assert support([24, r], p) == [a] and support([24, r], q) == [b]
        for both in (False, True):
            active = [24, r] + ([a, b] if both else [])
            k = kernel(active, range(24))
            zero = [combo(scale(c), cols[:24]) for c in k]
            span = [br(f, g) for f, g in combinations_with_replacement(zero, 2)]
            if both:
                span.append(br(cols[a], cols[b]))
            rank = matrix(span).rank()
            assert matrix(span+[br(cols[24], cols[r])]).rank() == rank + 1
            out.append([active, len(k), rank])
    for c, tail, block in [(24, [28, 31, 33, 35], minus),
                           (25, [31, 34, 29, 33], plus)]:
        assert support([c], p) + support([c], q) == tail
        if c == 24:
            assert set(support([c], range(24))) <= set(range(12)) | set(block)
        assert S.Matrix([weights[k] for k in [c, block[0], 31]]).rank() == 3
        assert weights[33] == neg(weights[31])
        for k, a in [(tail[0 if c == 24 else 1], 31), (tail[3 if c == 24 else 2], 33)]:
            assert weights[k] == tuple(x+y for x, y in zip(weights[block[0]], weights[a]))
    span = [br(f, g) for f, g in combinations_with_replacement(cols[:12], 2)]
    assert matrix(span).rank() == 9 and matrix(span+[br(cols[31], cols[33])]).rank() == 10
    return out


# Reduced covers, in the order of the charts of each axis.
# The last list specifies a transverse Poisson line in the matrix-unit basis.
COVER = [
    (7, 0, 'x9,x7,x6,x3-2*x5,x2-2*x4+x5,x0', [(24, 1)]),
    (7, 0, 'x9,x7,2*x4-3*x5,x3-2*x5,x2-2*x5+x6,x0', [(24, 1)]),
    (7, 0, 'x9,x6-x7,2*x4-3*x5-x7,x3-2*x5-x7,x2-2*x5,x0', [(24, 1)]),
    (7, 0, 'x9,x6,2*x4-3*x5,x3-2*x5-x7,x2-2*x5,x0', [(24, 1)]),
    (7, 0, 'x7,x6,x5,x4,x3,x2', [(13, 1)]),
    (7, 1, 'x8,x6-x7,x5,2*x4+x7,x3,x2+x7', [(248, 1)]),
    (7, 1, 'x8,x6,x5,x4,x3,x2+x7', [(8, 1)]),
    (7, 1, 'x8,x7,2*x4-3*x5,x3-2*x5-x6,x2-2*x5,x1', [(45, 1)]),
    (7, 1, 'x8,x7,x6,x3-2*x4+x5,x2-2*x5,x1', [(45, 1)]),
    (7, 1, 'x8,x6-x7,2*x4-3*x5+x7,x3-2*x5,x2-2*x5+x7,x1', [(45, 1)]),
    (7, 1, 'x8,x6,2*x4-3*x5,x3-2*x5,x2-2*x5+x7,x1', [(45, 1)]),
    (7, 1, 'x7,x6,x5,x4,x3,x2', [(59, 1)]),
    (8, 0, 'x8,x6,x5,x3-2*x4,x2-4*x4', [(45, 1)]),
    (8, 0, 'x6,x5,x4,x3,x2,x1', [(8, 1)]),
    (8, 1, 'x7,x5,x3-2*x4-x6,x2-4*x4-3*x6,x1-4*x4-2*x6', [(24, 1)]),
    (8, 1, 'x7,x6,x5,x3-2*x4,x1-4*x4', [(24, 1)]),
    (8, 1, 'x6,x5,x4,x3,x2,x1', [(0, 1)]),
    (11, 0, 'x9,x8,x7,x6,x5,x4', [(77, 1)]),
    (11, 0, 'x9,x8,2*x6-3*x7,2*x5-3*x7,x4-2*x7,x1+x2,x0', []),
    (11, 0, 'x9,x8,2*x6-3*x7,x4-2*x7,x2,x1,x0', []),
    (11, 0, 'x9,x8,x5+x6-3*x7,x4-2*x7,x3,x1+x2,x0', [(66, 4), (110, 1), (131, -4), (152, 1), (154, 1), (155, 1)]),
    (11, 0, 'x8,2*x6-3*x7-2*x9,2*x5-3*x7,x4-2*x7-x9,x2,x1,x0', []),
    (11, 1, 'x9,x8,x7,x6,x5,x4,x1+x2', [(49, 1)]),
    (11, 1, 'x9,x8,x7,x5+3*x6,x4,x3,x1+x2', [(250, 1)]),
    (11, 1, 'x9,x8,x4-2*x7,x3,x2,x1', [(109, 5), (136, 1), (137, -4), (138, 1), (139, 1)]),
    (12, 0, 'x10,x9,x6,x5,x4,x3,x2,x1', [(0, 1)]),
    (12, 0, 'x9,x8,x7,x6,x3-x4-x5,x1-2*x2+x4', []),
    (12, 0, 'x9,x8,x7,x5-x6,x3-x4-x6,x1-2*x2+x4+x6', []),
    (12, 0, 'x9,x8,x7,x5,x3-x4-x6,x1-2*x2+x4+x6', []),
    (12, 0, 'x9,x8,x7,x6,x5,x1-2*x2+x4', [(175, 5), (227, -1), (228, -1), (229, -1), (230, 4)]),
    (12, 0, 'x9,x8,x3-x4-x5,2*x2-3*x4-x5-x6,x1-2*x4-x5,x5*x6-x6^2+x7*x10', []),
    (12, 0, 'x9,x8,x5,2*x2-2*x3-x4-x6,x1-2*x3,x3*x6-x4*x6-x6^2+x7*x10', []),
    (12, 0, 'x8,x7,x6,x5,x4,x3,x2,x1', [(73, 1)]),
    (12, 1, 'x10,x9,x6,x5,x4,x3,x2,x1', [(26, 1)]),
    (12, 1, 'x10,x8,x7,x6,x5,x1-2*x2+x4', [(167, 1), (168, 1), (169, -4), (170, 1), (186, 5)]),
    (12, 1, 'x10,x8,x7,x5,x3-x4+x6,x1-2*x2+x4-x6', []),
    (12, 1, 'x10,x8,x7,x6,x3-x4+x5,x1-2*x2+x4', []),
    (12, 1, 'x10,x8,x7,x5-x6,x3-x4+x6,x1-2*x2+x4-x6', []),
    (12, 1, 'x10,x7,x5,2*x2-3*x4+x6,x1-2*x4,x3*x6-x4*x6+x6^2-x8*x9', []),
    (12, 1, 'x10,x7,x3-x4+x5,2*x2-3*x4+x5+x6,x1-2*x4+x5,x5*x6-x6^2+x8*x9', []),
    (12, 1, 'x8,x7,x5-x6,x4-x6,x3,x2,x1', [(101, 1)]),
    (12, 2, "x1+x2", [(93, 1)]),
]


def verify_cover(cols, weights, first, middle, last, ideals):
    indices = first + middle + last
    eq = jacobi([cols[i] for i in indices], [weights[i] for i in indices])
    var = [f"x{i}" for i in range(len(indices))]
    cmds = ["ring r=0,(" + ",".join(var) + "),dp;",
            "option(redSB); option(redTail);",
            "ideal I=std(ideal(" + ",".join(eq) + "));",
            "ideal C=intersect(ideal(" + ",".join(var[:len(first)]) +
            "),ideal(" + ",".join(var[-len(last):]) + "));",
            "ideal H;"]
    for ideal in ideals:
        cmds.extend(["H=std(ideal(" + ideal + "));",
                     'if(size(reduce(I,H))!=0){print("FAILED");quit;}',
                     "C=intersect(C,H);"])
    cmds.append("""
    C=std(C);
    int i,j; poly p;
    for(i=1;i<=size(C);i++){
        p=reduce(C[i],I);
        for(j=0;j<5 && p!=0;j++){p=reduce(p^2,I);}
        if(p!=0){print("FAILED");quit;}
    }
    print("DONE");
    quit;
    """)
    run(cmds)


def extra_check(cols, wt):
    # With the first layer along column 25, kill 29 whenever 33 is present.
    e = P.vf(2, 3)
    assert all(not any(P.lie_derivative(e, cols[k])) for k in [25, 29])
    assert P.lie_derivative(e, cols[33]) == cols[29]
    ids = list(range(24)) + [25, 31, 34, 29, 33]
    eqs = jacobi([cols[i] for i in ids], [wt[i] for i in ids])
    cmds = ["ring r=0,(" + ",".join(f"x{i}" for i in range(29)) + ",y),dp;",
            "option(redSB);option(redTail);",
            "ideal I=std(ideal(" + ",".join(eqs) + ",x24-1));",
            "ideal A=std(I+ideal(x28));",
            "ideal B=std(I+ideal(x27,x28-1));",
            "ideal C=std(B+ideal(y*x22-1));",
            "ideal D=std(B+ideal(x22));",
            "int i,j;"]
    vanish = ",".join([f"x{i}" for i in range(21)] + ["x21+x22", "x23", "x25", "x26"])
    cmds.append("if(size(reduce(ideal(" + vanish + '),C))!=0){print("FAILED");quit;}')
    cmds.append("""
    for(i=19;i<=24;i++){
        for(j=26;j<=28;j++){
            if(reduce((var(i)*var(j))^4,A)!=0){print("FAILED");quit;}
        }
        if(reduce(var(i)^4,D)!=0){print("FAILED");quit;}
    }
    print("DONE");
    quit;
    """)
    run(cmds)


def run(cmds):
    proc = subprocess.run(["Singular", "-q"], input="\n".join(cmds)+"\n",
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
    assert [s for s in proc.stdout.splitlines() if not s.startswith("//")] == ["DONE"], proc.stdout[-1200:]



def piece(axis, fields, ideal, direction):
    x = S.symbols(f"x:{len(fields)}")
    eq = S.sympify("[" + ideal.replace("^", "**") + "]")
    parts = defaultdict(list)
    for f in eq:
        p = S.Poly(f, *x)
        assert p.is_homogeneous and p.total_degree() in [1, 2]
        parts[p.total_degree()].append(f)
    k = S.Matrix(parts[1]).jacobian(x).nullspace()
    assert len(parts[2]) <= 1
    rank = 0
    if parts[2]:
        rank = (S.Matrix.hstack(*k).T * S.hessian(parts[2][0], x) * S.Matrix.hstack(*k)).rank()
        assert rank >= 3
    result = dict(ideal=ideal, dimension=len(k)-len(parts[2]), quad_rank=rank)
    if not direction:
        return result
    z = combo([m for _, m in direction], [P.B[d] for d, _ in direction])
    pairs = [(a, P.labels[P.gpairs[d][0]], P.labels[P.gpairs[d][1]]) for d, a in direction]
    deg, = {axis[i]-axis[j]+axis[r]-axis[s] for _, (i, j), (r, s) in pairs}
    assert deg != 0 and not br(z, z)
    q = [combo(scale(c), fields) for c in k]
    assert not any(br(z, f) for f in q)
    cols = [P.sparse_column(P.lie_derivative(P.vf(i, j), f))
            for i, j in permutations(range(5), 2) if axis[i]-axis[j] == deg for f in q]
    r = matrix(cols).rank()
    assert matrix(cols+[P.sparse_column(z)]).rank() == r+1
    return dict(**result, transverse=pairs, degree=deg, orbit_bound=r)


SAMPLE = {
    18: [0, -104, 104, 38, 172, 129, 129, 86, 0, 0, 144],
    19: [0, 0, 0, 66, 20, 2, 15, 10, 0, 0, 28],
    21: [0, 0, 0, 63, 56, 39, 43, 26, 0, 4, 82],
    26: [23, -45, 9, 76, 63, 13, 0, 0, 0, 0, 78],
    27: [55, 53, 66, 79, 34, 45, 45, 0, 0, 0, 80],
    28: [59, 155, 82, 9, 6, 0, 3, 0, 0, 0, 15],
    30: [6572, 24850, 21291, 14806, 10044, 4762, 7688, 2356, 0, 0, 9548],
    31: [1044, 1834, 1448, 917, 90, 0, 972, 270, 0, 0, 522],
    35: [15, 45, 40, 35, 38, 0, 3, 0, 0, 41, 0],
    36: [68, 95, 82, 47, 69, 22, 0, 0, 0, 8, 0],
    37: [20, 43, 31, 19, 56, 37, 37, 0, 0, 60, 0],
    38: [195, 440, 255, 188, 220, 0, 150, 0, 60, 295, 0],
    39: [3550, 5494, 3247, 3244, 2250, -994, 1250, 0, 1700, 1650, 0],
}


def candidate(i, fields, weights, root_weight, rows):
    t = SAMPLE[i]
    x = S.symbols(f"x:{len(fields)}")
    for j, f, _ in rows:
        eq = S.sympify("[" + f.replace("^", "**") + "]")
        assert (not any(g.subs(dict(zip(x, t))) for g in eq)) == (i == j)
        if i == j:
            forms = [g for g in eq if S.Poly(g, *x).total_degree() == 1]
    e = P.vf(root_weight.index(1), root_weight.index(-1))
    for k in S.Matrix(forms).jacobian(x).nullspace():
        assert not any(P.lie_derivative(e, combo(scale(k), fields)))
    q = combo(t, fields)
    assert not br(q, q)
    assert matrix([P.sparse_column(P.lie_derivative(g, q)) for g in P.vectors]).rank() == 22
    active = S.Matrix([w[:4] for c, w in zip(t, weights) if c])
    assert active.rank() == 3
    assert gcd(*(int(active[list(r), list(c)].det()) for r in combinations(range(active.rows), 3)
                 for c in combinations(range(4), 3))) == 1
    return t


def axis_record(n):
    cols, wt, layers, plus, minus, chars = space(n)
    axis = flats.lines[n-1]["axis"]
    u, v, p, q = layers
    if n == 12:
        checks = axis12(cols, wt, layers, plus, minus)
        extra_check(cols, wt)
        charts = [([24], minus, [28, 31, 33, 35]), ([25], plus, [31, 34, 29, 33]),
                  ([25], [21, 22], [33])]
    else:
        checks = []
        for a, b in [(u, p), (v, q)]:
            r = matrix([br(cols[i], cols[j]) for i in a for j in b]).rank()
            assert r == len(a)*len(b)
            checks.append(r)
        charts = [(u, plus, q), (v, plus, p)]
    records = []
    for h, (a, b, c) in enumerate(charts):
        J = a + b + c
        rows = [(i, f, d) for i, (k, m, f, d) in enumerate(COVER) if (k, m) == (n, h)]
        verify_cover(cols, wt, a, b, c, [f for _, f, _ in rows])
        pieces = {i: piece(axis, [cols[j] for j in J], f, d) for i, f, d in rows}
        for i, _, d in rows:
            if not d:
                pieces[i]["sample"] = candidate(i, [cols[j] for j in J], [wt[j] for j in J],
                                                 wt[b[0]], rows)
        records.append(dict(indices=J, pieces=pieces))
        print(n, h, len(rows), [(i, s["dimension"]) for i, s in pieces.items()
                                if "transverse" not in s], flush=True)
    return dict(axis=axis, weights=wt, chars=chars, layers=layers,
                checks=checks, charts=records)


def cyclic():
    data = json.loads((Path(flats.__file__).resolve().parents[1] /
                       "certificates" / "sixfold_cyclic_all.json").read_text())
    output = []
    for row in data["classes"]:
        if row["rank"] != 3:
            continue
        weights = [data["rays"][i][1] for i in row["indices"]]
        a = next(a for t in combinations(weights, 3) if any(a := flats.axis(*t)))
        assert all(sum(b*c for b, c in zip(a, w)) == 0 for w in weights)
        n = next(j for j, r in enumerate(flats.lines, 1) if r["axis"] == flats.canon(a))
        if n in AXES:
            assert not row["maximal"]
            output.append((n, row["indices"]))
    assert output == [(11, [0, 10, 23])]
    return output


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    cert = {"cyclic": cyclic(), "axes": {n: axis_record(n) for n in AXES}}
    result = json.dumps(cert, indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text() == result
    print("Verified the four one-root axes and their null covers.")
