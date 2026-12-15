#!/usr/bin/env python3
"""The four-root regular projective grading on Gr(2,5).

Rational standard bases on 12061 charts; all nonempty pivots are unimodular.
"""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json
import re
import subprocess

import sympy as S
import verify_sixfold_projective_short as Q

TARGET = Q.TARGET.with_name("sixfold_projective_four.json")
ORDER = [
    2,
    9,
    28,
    29,
    0,
    1,
    30,
    31,
    7,
    8,
    14,
    15,
    20,
    21,
    26,
    27,
    3,
    4,
    5,
    6,
    10,
    11,
    12,
    13,
    16,
    17,
    18,
    19,
    22,
    23,
    24,
    25,
]
C = Q.cols([w for w in Q.W if Q.dot(w, range(5)) == 1])
X = S.symbols("x:32")
t = S.Symbol("t")
CURVES = {
    "A": [933, 1161],
    "B": [2797, 2829, 3013, 8269],
    "C": [5097, 5277],
    "D": [6593, 6773, 10053],
}


def charts():
    assert len(C) == 32 and sorted(ORDER) == list(range(32))
    ordered = [C[i] for i in ORDER]
    for p, z in Q.greedy(ordered):
        yield [ORDER[i] for i in p], [ORDER[i] for i in z]


def run(jobs, eqs):
    body = [
        "ring r=0,("
        + ",".join(map(str, X))
        + "),dp;option(redSB);ideal I="
        + ",".join(eqs)
        + ";ideal J;\n"
    ]
    for i, (p, z) in enumerate(jobs):
        xs = ",".join([f"x{j}-1" for j in p] + [f"x{j}" for j in z])
        body.append(
            f'J=slimgb(I+ideal({xs}));if(dim(J)>=0){{print("@{i}:"+string(dim(J))+":"+string(J));}};\n'
        )
    body.append('print("DONE");quit;\n')
    out = subprocess.run(
        ["Singular", "-q"],
        input="".join(body),
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=True,
    ).stdout
    assert (
        out.strip().endswith("DONE") and "?" not in out and "error" not in out.lower()
    )
    return out


def solutions(i, F, d):
    # Eliminate the linear span and check the complete residual equations.
    terms = [S.Poly(f, *X) for f in F]
    lin = [f.as_expr() for f in terms if f.total_degree() <= 1]
    V = next(iter(S.linsolve(lin, X)))
    U = sorted(set().union(*(v.free_symbols for v in V)), key=str)
    sub = dict(zip(X, V))
    res = [S.expand(f.xreplace(sub)) for f in F]
    if not U:
        assert not d and not any(res)
        return [V]
    if d == 1:
        if i == 2797:
            assert set(U) == {X[1], X[19]}
            assert list(S.groebner(res, *U, domain=S.QQ)) == [
                X[1] * X[19] - X[19] + S.Rational(2, 5)
            ]
            sub = {X[1]: 1 + t, X[19]: -2 / (5 * t)}
        else:
            assert i in (933, 5097, 6593) and len(U) == 1 and not any(res)
            sub = {U[0]: t}
        return [tuple(v.xreplace(sub) for v in V)]
    assert not d and U == [X[25]]
    (g,) = S.groebner(res, *U, domain=S.QQ)
    roots = sorted(S.roots(g, X[25]))
    assert len(roots) == S.degree(g, X[25]) == 2
    assert all(v.is_Rational for v in roots)
    return [tuple(v.xreplace({X[25]: s}) for v in V) for s in roots]


def pack(r):
    return {str(i): str(c) for i, c in enumerate(r) if c}


def unpack(d):
    return tuple(S.sympify(d.get(str(i), "0"), locals={"t": t}) for i in range(32))


def formula(letter, values):
    r = [S.Integer(0)] * 32

    def put(j, a):
        ys = {
            "A": [6, 5, 4, 2],
            "B": [5, 4, 3, 2],
            "C": [6, 4, 2, 1],
            "D": [5, 3, 2, 1],
        }[letter]
        for k, v in enumerate(ys):
            r[j + k] = a * S.Rational(v, ys[0])

    if letter in "AB":
        r[0], r[1] = values[:2]
        if letter == "A":
            r[2] = values[2]
            put(3, values[3])
            put(10, values[4])
        else:
            r[9] = values[2]
            put(3, values[3])
            put(10, values[4])
            put(16, values[5])
    else:
        r[30], r[31] = values[:2]
        if letter == "C":
            r[28] = values[2]
            put(16, values[3])
            put(22, values[4])
        else:
            r[29] = values[2]
            put(10, values[3])
            put(16, values[4])
            put(22, values[5])
    return tuple(r)


def curve_models():
    return {
        933: formula("A", (1, t, 1, 1, 1)),
        1161: formula("A", (0, 1, 1, 1, 1)),
        2797: formula("B", (1, 1 + t, 1, 1, 1, -1 / t)),
        2829: formula("B", (1, 1, 1, 0, 1, 1)),
        3013: formula("B", (0, 1, 1, 1, 1, -1)),
        8269: formula("B", (1, 1, 0, 1, 1, 1)),
        5097: formula("C", (1, t, 1, 1, 1)),
        5277: formula("C", (0, 1, 1, 1, 1)),
        6593: formula("D", (1, t, 1, 1, 1, 1 + t)),
        6773: formula("D", (0, 1, 1, 1, 1, 1)),
        10053: formula("D", (1, -1, 0, 1, 1, 1)),
    }


def compute():
    jobs = list(charts())
    assert len(jobs) == 12061
    eqs = Q.eqs(C)
    assert len(eqs) == 117
    out = run(jobs, eqs)
    symbols = {str(x): x for x in X}

    def parse(v):
        assert re.fullmatch(r"[x0-9+*/ ()^\-]+", v)
        return S.sympify(v.replace("^", "**"), locals=symbols)

    E = [parse(f) for f in eqs]
    records = []
    hist = Counter()
    models = curve_models()
    for line in out.splitlines():
        if not line or line.startswith("//") or line == "DONE":
            continue
        assert line.startswith("@")
        k, n, v = line[1:].split(":")
        i, d = int(k), int(n)
        p, z = jobs[i]
        assert abs(S.Matrix([C[j][0][:4] for j in p]).det()) == 1
        F = [parse(f) for f in v.split(",")]
        rows = solutions(i, F, d)
        hist[d, len(rows)] += 1
        for r in rows:
            assert all(r[j] == 1 for j in p) and not any(r[j] for j in z)
            sub = dict(zip(X, r))
            assert not any(S.cancel(f.xreplace(sub)) for f in E + F)
            if i in models:
                assert len(rows) == 1 and all(
                    S.cancel(a - b) == 0 for a, b in zip(models.pop(i), r)
                )
        records.append(
            dict(
                index=i, pivots=p, zeros=z, dimension=d, solutions=list(map(pack, rows))
            )
        )
    assert not models and hist == {(0, 1): 26, (0, 2): 3, (1, 1): 4}
    assert len(set(d["index"] for d in records)) == len(records) == 33
    return dict(order=ORDER, charts=len(jobs), curves=CURVES, nonempty=records)


def models(path=TARGET):
    for d in json.loads(path.read_text())["nonempty"]:
        for n, r in enumerate(d["solutions"]):
            key = str(d["index"]) + ("_" + str(n) if len(d["solutions"]) > 1 else "")
            yield key, unpack(r)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--certificate", type=Path, default=TARGET)
    args = parser.parse_args()
    assert __debug__
    data = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if args.write:
        args.certificate.write_text(data)
    assert args.certificate.read_text() == data
    print("PASS", args.certificate.name)
