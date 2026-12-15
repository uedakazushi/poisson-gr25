#!/usr/bin/env python3
"""Rank one semisimple subgroups of PGL5 on Poisson Gr(2,5)."""
from argparse import ArgumentParser
from pathlib import Path
import json
import subprocess

import sympy as S

import polyvectors as P
import verify_sixfold_torus_weights as flats
from verify_sixfold_t2_pair import basis, combo, field, matrix, root, tor
from verify_sixfold_regular_axes import ZERO, jacobi, neg

DEST = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_sl2.json"


def columns(n):
    cols = tor + root
    weights = [ZERO] * 12
    for w in flats.lines[n - 1]["weights"]:
        for b in (w, neg(w)):
            if sum(map(abs, b)) == 2:
                i, j = b.index(1), b.index(-1)
                cols.extend(P.wedge(P.vf(i, j), P.vf(k, k)) for k in range(4))
                rest = [k for k in range(5) if k not in (i, j)]
                cols.extend(P.wedge(P.vf(i, k), P.vf(k, j)) for k in rest[:2])
            else:
                cols.extend(field(pair) for pair in basis(b))
            weights.extend([b] * (len(cols) - len(weights)))
    assert len(cols) == matrix([P.sparse_column(q) for q in cols]).rank()
    assert len(cols) == flats.lines[n - 1]["dimension"]
    return cols, weights


def vector(E):
    vf = [{} for _ in range(6)]
    for i, j in E:
        vf = [P.add(y, z, 1) for y, z in zip(vf, P.vf(i, j))]
    return vf


def model(n, E):
    cols, _ = columns(n)
    vf = vector(E)
    kernel = matrix([P.sparse_column(P.lie_derivative(vf, q)) for q in cols]).nullspace()
    fixed = [combo(list(c), cols) for c in kernel]
    eq = jacobi(fixed, [ZERO] * len(kernel))
    return cols, kernel, fixed, eq


def grade(n, kernel, cochar):
    _, weights = columns(n)
    ans = []
    for v in kernel:
        g, = {sum(a*b for a, b in zip(w, cochar)) for w, c in zip(weights, v) if c}
        ans.append(g)
    return ans


def checks(eq, k, substitutions, targets, power):
    """Test explicit radical consequences over Q by ideal membership."""
    program = [
        "ring r=0,(" + ",".join(f"x{i}" for i in range(k)) + "),dp;",
        "ideal I=" + ",".join(eq + substitutions) + ";",
        "option(redSB);ideal J=std(I);",
        "ideal L=" + ",".join(targets) + ";",
        'print("basis="+string(size(J)));',
        "for(int i=1; i<=size(L); i++){",
        f' if(reduce(L[i]^{power},J)!=0){{print("FAIL");}}',
        "}",
        'print("count="+string(size(L)));'
    ]
    proc = subprocess.run(["Singular", "-q"], input="\n".join(program) + "\n",
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
    lines = [l for l in proc.stdout.splitlines() if l and not l.startswith("//")]
    assert len(lines) == 2 and lines[0].startswith("basis="), proc.stdout
    assert lines[1] == f"count={len(targets)}", proc.stdout
    return dict(chart=substitutions, power=power, targets=targets, basis_size=int(lines[0][6:]))


def record(n, E, dims, center):
    cols, kernel, fixed, eq = model(n, E)
    assert (len(cols), len(kernel), len(eq)) == dims
    w = grade(n, kernel, center)
    vf = [{} for _ in range(6)]
    for i, t in enumerate(center):
        vf = [P.add(y, z, t) for y, z in zip(vf, P.vf(i, i))]
    for b, d in zip(fixed, w):
        assert not P.sparse_column(P.badd(P.lie_derivative(vf, b), b, d))
    data = dict(axis=n, raising=E, weights=w, center=center,
                kernel=[[[i, str(x)] for i, x in enumerate(v) if x] for v in kernel],
                jacobi=eq)
    if n == 9:
        assert w == [0]*6 + [-1, 1, -1, 1, -2, 2]
        mixed = [f"x{i}*x{j}" for i, u in enumerate(w) for j, v in enumerate(w) if u < 0 < v]
        data["test"] = checks(eq, len(kernel), [], mixed, 2)
    else:
        assert w == [0, 0, 2, -2] + [0]*10 + [2, -2, 2, -2]
        c = [-1, 1, 0, -1, 1]
        d = grade(n, kernel, c)
        assert d == [0, 0, 2, -2, 0, 0] + [-2]*4 + [2]*4 + [0, 0, -2, 2]
        data["second"] = dict(cocharacter=c, weights=d)
        # A positive binary quadratic can be diagonalized with x2=1.
        # If x16=0 the remaining support is strictly positive for c.
        # If x16!=0 only x2 and x16 survive, positive for the center.
        targets = [f"x{i}" for i in (0, 1, 3, 4, 5, 6, 7, 8, 9, 15)]
        targets += [f"x{i}*x16" for i in (10, 11, 12, 13, 17)]
        data["test"] = checks(eq, len(kernel), ["x2-1", "x14"], targets, 4)
    return data


def certificate():
    return {
        "311": record(9, [(4, 1), (1, 0)], (72, 12, 34), [0, 0, 1, 1, 0]),
        "221": record(5, [(3, 0), (4, 1)], (52, 18, 53), [1, 1, 0, 1, 1]),
    }


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(certificate(), indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text() == result
    print("Verified both SL2 models, the nine mixed products and the binary quadratic chart.")
