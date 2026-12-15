#!/usr/bin/env python3
"""Row zero, nonzero quartics with at most two distinct roots.

Over QQ check the graph cover by ideal membership. Compute ranks over
rational function fields and verify all extensions on entire graphs.
"""
from argparse import ArgumentParser
from itertools import combinations
import json
import subprocess

import sympy as S

import verify_fivefold_projective_roots as R
from verify_fivefold_nonvertical_e5 import E, bracket, symtensor

DEST = R.CERTIFICATE.with_name("fivefold_binary_repeated.json")
u, v = S.symbols("u v")
Y = S.symbols("y5:16")
# Entries are the eleven coefficients after the quartic, Euler extension
# (None for single-weight graphs), and generic saturation dimension.
r = S.Rational
GRAPHS = {
    "31": [
        ((2*u-v-1, 0, 0, u, 0, 0, v, 0, 0, 0, 0), None, 14),
        ((u+r(1, 2), v, 0, u+r(3, 4), v, 0, u, v, 0, 0, 0), 0, 13),
        ((u-r(1, 2), 0, v, u+r(1, 4), 0, v, u, 0, v, 0, 0), 7, 13),
        ((u+r(1, 4), 0, 0, u, 0, 0, v, 0, 0, 0, 0), None, 14),
        ((u+r(1, 2), v, 0, u+r(1, 4), v, 0, u, v, 0, 0, 0), 0, 13),
        ((u-r(1, 2), 0, v, u-r(3, 4), 0, v, u, 0, v, 0, 0), 7, 13),
    ],
    "22": [
        ((u, 0, v, u, r(1, 2), v, u, 0, v, 0, r(1, 6)), 0, 13),
        ((u, 0, 0, u, -r(1, 2), 0, v, 0, 0, 0, r(1, 6)), 4, 14),
        ((u, 0, v, u, -r(1, 2), v, u, 0, v, 0, r(1, 6)), 0, 13),
        ((0, 0, u, 0, r(1, 2), u, 0, 0, v, 0, r(1, 6)), 8, 14),
        ((0, u-1, v, 0, u-r(1, 2), v, 0, u, v, r(1, 2), r(1, 6)), 6, 13),
        ((u, v+1, 0, u, v+r(1, 2), 0, u, v, 0, r(1, 2), r(1, 6)), 0, 13),
        ((0, u-1, v, 0, u-1, v, 0, u, v, r(1, 4), -r(1, 12)), 6, 13),
        ((0, u-1, v, 0, u-r(1, 2), v, 0, u, v, 0, -r(1, 3)), 6, 13),
        ((u, v+1, 0, u, v+r(1, 2), 0, u, v, 0, 0, -r(1, 3)), 0, 13),
        ((u, v+1, 0, u, v+1, 0, u, v, 0, r(1, 4), -r(1, 12)), 0, 13),
        ((0, u, 0, 0, u, 0, 0, v, 0, r(1, 4), -r(1, 12)), None, 14),
        ((0, u+4*v+r(1, 3), 0, 0, u+2*v+r(1, 6), 0, 0, u, 0, v+r(1, 3), v), None, 14),
        ((0, u-4*v-r(1, 3), 0, 0, u-2*v-r(1, 6), 0, 0, u, 0, v+r(1, 3), v), None, 14),
        ((0, 0, 0, 0, u, 0, 0, 0, 0, r(1, 4)-u**2, u**2-r(1, 12)), None, 14),
    ],
    "4": [
        ((u, v, 0, u, v, 0, u, v, 0, 0, 0), 6, 12),
        ((u, 0, 0, u, 0, 0, v, 0, 0, 0, 0), 9, 13),
        ((2*u-v, 0, 0, u, 0, 0, v, 0, 0, 0, 0), 3, 13),
        ((0, 0, 0, u, 0, 0, 0, 0, 0, -u**2, u**2), 26, 13),
    ],
}


def source():
    line, indices = R.lines()[0]
    direction = R.direc(*line[:2])
    forms = R.binary(0, direction, indices)[1]["binary_forms"]
    eq = R.L.jacobi(indices)
    saved = json.loads(R.CERTIFICATE.read_text())["0"]
    assert saved["indices"] == indices and forms == saved["binary_forms"]
    assert list(map(str, eq)) == saved["jacobi"]
    assert [f["degree"] for f in forms] == [4, 2, 2, 2, 0, 0]
    return indices, [col for f in forms for col in f["columns"]], eq


def singular(exprs):
    return ",".join(str(S.expand(f)).replace("**", "^") for f in exprs if f)


def coverage(jac, graphs):
    # The graph ideals are prime by direct recovery of each parameter.
    cmd = ["ring r=0,("+",".join(map(str, Y))+"),dp;",
           "ideal J=std(ideal("+singular(jac)+"));", "ideal K=1;"]
    for i, polys in enumerate(graphs):
        cmd.extend([f"ideal A{i}=std(ideal({singular(polys)}));",
                    f'if(size(reduce(J,A{i}))){{"FAIL";}}',
                    f"K=intersect(K,A{i});"])
    for i, j in combinations(range(len(graphs)), 2):
        cmd.append(f'if(size(reduce(A{i},A{j}))==0||size(reduce(A{j},A{i}))==0){{"FAIL";}}')
    cmd += ["K=std(K);", "int i; int n; int m=0; poly h;",
            "for(i=1;i<=size(K);i++){",
            " h=reduce(K[i],J); n=0;",
            " while(h!=0 && n<6){ h=reduce(h^2,J); n=n+1; }",
            ' if(h!=0){"FAIL";} if(n>m){m=n;}',
            "}", 'print("OK "+string(m));', "quit;"]
    result = subprocess.run(["Singular", "-q"], input="\n".join(cmd)+"\n",
                            capture_output=True, text=True, check=True)
    log = result.stdout+result.stderr
    assert not any(msg in log for msg in ("FAIL", "?", "error", "ERROR", "halt")), log
    out, = [line for line in result.stdout.splitlines() if line.startswith("OK ")]
    return 2**int(out.split()[1])


def check_graph(row, terms, index, dim, lie):
    values = tuple(S.sympify(f) for f in terms)
    variables = sorted(set().union(*(f.free_symbols for f in values)), key=str)
    assert all(x in values for x in variables)
    back = {x: Y[values.index(x)] for x in variables}
    equations = [y-f.xreplace(back) for y, f in zip(Y, values)]
    sub = dict(zip(Y, values))
    point = {i: c for i, f in row.items() if (c := S.expand(f.xreplace(sub)))}
    weights = sorted({R.W[i] for i in point})
    assert (len(weights) == 1) == (index is None)
    z = symtensor(point)
    assert all(S.expand(f) == 0 for f in bracket(z, z).values())
    vec = S.SparseMatrix(126, 1, {(i, 0): c for i, c in point.items()})
    cols = [m*vec for m in lie]
    orbit = S.Matrix.hstack(*cols).to_DM().rank()
    cols.extend(vec.diff(x) for x in variables)
    assert S.Matrix.hstack(*cols).to_DM().rank() == dim
    if index is not None:
        assert not bracket(E[index], E[index])
        assert all(S.expand(f) == 0 for f in bracket(z, E[index]).values())
        cols.append(S.eye(126)[:, index])
        assert S.Matrix.hstack(*cols).to_DM().rank() == dim+1
    return equations, dict(binary=list(map(str, terms)), extension=index,
                           weights=[list(w) for w in weights], orbit=orbit, dimension=dim)


def compute():
    indices, cols, jacobi = source()
    lie = R.A.lie_actions(5)
    result = {}
    for key, pos in [("31", 1), ("22", 2), ("4", 0)]:
        form = [int(i == pos) for i in range(5)]
        row = dict.fromkeys(indices, S.Integer(0))
        for coeff, col in zip(form+list(Y), cols, strict=True):
            for i, c in col:
                row[i] += S.Rational(c)*coeff
        sub = {S.Symbol(f"x{i}"): value for i, value in row.items()}
        jac = [S.expand(f.xreplace(sub)) for f in jacobi]
        ideals, records = [], []
        for item in GRAPHS[key]:
            equations, record = check_graph(row, *item, lie)
            ideals.append(equations)
            records.append(record)
        power = coverage(jac, ideals)
        result[key] = dict(quartic=form, radical_power=power, graphs=records)
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        DEST.write_text(json.dumps(data, indent=2)+"\n")
    else:
        assert data == json.loads(DEST.read_text())
    print("PASS: row zero, repeated quartics with one or two distinct roots, 24 graphs")
