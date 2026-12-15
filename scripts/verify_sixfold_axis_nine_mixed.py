#!/usr/bin/env python3
"""Axis 9, exclusion of the linear factor of rank four."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement as cwr
from math import gcd, lcm
from pathlib import Path
import json
import subprocess

import sympy as S
from verify_sixfold_torus_multiroot import (
    P,
    act,
    add,
    bivector_pfaffian,
    divL,
    lin,
    linearized,
    raw,
    rank,
    sing,
    sparse_column,
    equations,
)
from verify_sixfold_axis_nine import weights
from polyvectors import B, gpairs, labels, rank_columns, mul
from verify_sixfold_torus_multiroot import null
from verify_sixfold_axis_nine import H

DEST = (
    Path(__file__).resolve().parents[1]
    / "certificates"
    / "sixfold_axis_nine_mixed.json"
)
F = add(P["01"], P["23"])


def simple(v):
    g = gcd(*sparse_column(v).values())
    return [{k: v // g for k, v in a.items()} for a in v]


def weight(v):
    (a,) = {(i - j, k) for i, j, k in weights(v)}
    return a


def basis():
    h = (-1, 1, 0, 0, 0)
    v = [
        p
        for p, (i, j) in zip(B, gpairs)
        if not sum(h[labels[k][0]] - h[labels[k][1]] for k in [i, j])
    ]
    _, ii, _ = rank_columns([sparse_column(p) for p in v], keep_certificate=True)
    v = [v[k] for k in ii]
    assert len(v) == 72
    T = null(v, [divL(p, F) for p in v] + [sparse_column([mul(F, y) for y in H])])
    T.sort(key=lambda p: weight(p)[1])
    assert len(T) == 38
    T[7:] = [simple(p) for p in T[7:]]
    assert [weight(p)[1] for p in T] == [-2] + [-1] * 6 + [0] * 17 + [1] * 12 + [2] * 2
    assert [weight(p)[0] for p in T[1:7]] == [1] * 3 + [-1] * 3
    assert [i for i, p in enumerate(T) if divL(p, F)] == [23]
    assert [i for i, p in enumerate(T) if sum(weight(p)) < 0] == [
        0,
        4,
        5,
        6,
        13,
        14,
        15,
        16,
        28,
    ]
    assert [i for i, p in enumerate(T) if weight(p)[0] < 0] == [
        4,
        5,
        6,
        13,
        14,
        15,
        16,
        *range(27, 33),
    ]
    A = [act(4, i, T[0]) for i in [2, 3]]
    assert rank(A + T[1:3] + T[4:6]) == 6
    for i in [1, 2, 3]:
        assert act(3, 2, T[i]) == T[i + 3]
    return T


def low(T):
    z, eq = equations(T[1:7])
    G = S.groebner(eq, *z, domain=S.QQ)
    for i, j in combinations(range(3), 2):
        assert not G.reduce(S.expand((z[i] * z[j + 3] - z[j] * z[i + 3]) ** 2))[1]
    a, b, c = z[:3]
    assert not G.reduce(S.expand((a + b - 2 * c) * (2 * a + 2 * b + c)))[1]


def calc(T):
    R, r = raw(T).rref()
    z = S.symbols("x:38")
    eq = []
    for i in range(r):
        v = [
            (R[i, j], a, b) for j, (a, b) in enumerate(cwr(range(len(T)), 2)) if R[i, j]
        ]
        d = lcm(*(int(x.denominator) for x, a, b in v))
        eq.append(sum(int(x * d) * z[a] * z[b] * (1 if a == b else 2) for x, a, b in v))
    ring = (
        "ring R=0,("
        + ",".join(map(str, z))
        + ",u,t),dp;\nideal I="
        + ",".join(sing(x) for x in eq)
        + ";\n"
    )
    out = []
    for i, W in enumerate(
        [
            ["0", "x1", "2-x1", "1", "0", "0", "0"],
            ["0", "x1", "-1/2-x1", "1", "0", "0", "0"],
            ["0", "1", "-1", "0", "0", "0", "0"],
            ["1", "1", "x2", "0", "0", "0", "0"],
            ["1", "0", "1", "0", "0", "0", "0"],
            ["1", "0", "0", "0", "0", "0", "0"],
            ["1", "1", "0", "0", "0", "1", "0"],
        ]
    ):
        for j in ([13, 14, 15, 16, 28] if i < 3 else [None]):
            extra = [f"x{k}-({c})" for k, c in enumerate(W)] + ["u"]
            extra += ["x23-1", "t"] if i < 6 else ["x23*t-1"]
            if j:
                extra.append(f"x{j}-1")
            pr = (
                [13, 14, 15, 16, *range(27, 33), 36, 37]
                if i != 5
                else list(range(24, 38))
            )
            tail = (
                "dim(J);"
                if j
                else (
                    "vdim(J);"
                    if i == 6
                    else "size(reduce(ideal(" + ",".join(f"x{k}" for k in pr) + "),J));"
                )
            )
            code = (
                ring
                + "option(redSB);ideal A=std(ideal("
                + ",".join(extra)
                + "));ideal J=std(reduce(I,A)+A);"
                + tail
                + "\nquit;\n"
            )
            p = subprocess.run(
                ["Singular", "-q"],
                input=code,
                text=True,
                capture_output=True,
                check=True,
            )
            result = [
                x.strip()
                for x in p.stdout.splitlines()
                if x.strip() and not x.startswith("//")
            ]
            assert result == (["-1"] if i < 3 else ["7"] if i == 6 else ["0"]), (
                i,
                j,
                result,
            )
            out.append([i, j, int(result[0])])
    return r, out


def main():
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    T = basis()
    low(T)
    assert len({tuple(S.Rational(x, a[0]) for x in a) for a in POINTS}) == 7
    for a in POINTS:
        assert len(a) == 38 and a[:7] == [a[0], a[0], 0, 0, 0, a[0], 0] and a[23]
        p = lin(T, a)
        assert not any(linearized(p, p)) and not bivector_pfaffian(p)
    r, charts = calc(T)
    data = {"jacobi_rank": r, "normalization_charts": charts, "points": POINTS}
    s = json.dumps(data, indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(s)
    assert DEST.read_text() == s
    print("Checked 19 charts on axis 9.")


POINTS = [
    [
        90,
        90,
        0,
        0,
        0,
        90,
        0,
        0,
        155,
        68,
        -112,
        68,
        -92,
        112,
        -68,
        92,
        -68,
        45,
        -23,
        23,
        -23,
        23,
        21,
        -300,
        0,
        92,
        -40,
        0,
        -40,
        92,
        92,
        -88,
        -48,
        -88,
        92,
        -48,
        0,
        0,
    ],
    [
        20,
        20,
        0,
        0,
        0,
        20,
        0,
        0,
        65,
        104,
        -96,
        24,
        -56,
        -84,
        86,
        36,
        -19,
        25,
        91,
        -101,
        -89,
        99,
        23,
        -150,
        0,
        -124,
        80,
        0,
        30,
        -84,
        36,
        -44,
        46,
        -44,
        56,
        56,
        0,
        0,
    ],
    [
        20,
        20,
        0,
        0,
        0,
        20,
        0,
        0,
        65,
        -86,
        84,
        19,
        -36,
        96,
        -104,
        56,
        -24,
        25,
        -99,
        89,
        101,
        -91,
        23,
        -150,
        0,
        -84,
        30,
        0,
        80,
        -124,
        56,
        -44,
        56,
        -44,
        36,
        46,
        0,
        0,
    ],
    [
        10,
        10,
        0,
        0,
        0,
        10,
        0,
        0,
        15,
        8,
        -12,
        8,
        -12,
        12,
        -8,
        12,
        -8,
        35,
        -13,
        -7,
        7,
        13,
        1,
        -200,
        0,
        12,
        0,
        0,
        0,
        12,
        12,
        -8,
        -8,
        -8,
        12,
        -8,
        0,
        0,
    ],
    [
        90,
        90,
        0,
        0,
        0,
        90,
        0,
        0,
        155,
        68,
        -112,
        68,
        -92,
        112,
        -68,
        92,
        -68,
        -45,
        7,
        53,
        -53,
        -7,
        21,
        300,
        0,
        92,
        -40,
        0,
        -40,
        92,
        92,
        -88,
        -48,
        -88,
        92,
        -48,
        0,
        0,
    ],
    [
        20,
        20,
        0,
        0,
        0,
        20,
        0,
        0,
        65,
        104,
        -96,
        24,
        -56,
        -84,
        86,
        36,
        -19,
        -5,
        101,
        -91,
        -99,
        89,
        23,
        50,
        0,
        -124,
        80,
        0,
        30,
        -84,
        36,
        -44,
        46,
        -44,
        56,
        56,
        0,
        0,
    ],
    [
        20,
        20,
        0,
        0,
        0,
        20,
        0,
        0,
        65,
        -86,
        84,
        19,
        -36,
        96,
        -104,
        56,
        -24,
        -5,
        -89,
        99,
        91,
        -101,
        23,
        50,
        0,
        -84,
        30,
        0,
        80,
        -124,
        56,
        -44,
        56,
        -44,
        36,
        46,
        0,
        0,
    ],
]
if __name__ == "__main__":
    main()
