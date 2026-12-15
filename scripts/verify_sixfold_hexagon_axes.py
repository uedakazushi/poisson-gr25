#!/usr/bin/env python3
"""One repeated pair and a hexagon of central weights, Gr(2,5)."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from math import gcd
from itertools import combinations, product
import json
from pathlib import Path
import re

import sympy as S

import polyvectors as P
from verify_sixfold_regular_axes import ZERO, flats, jacobi, neg
from verify_sixfold_t2_pair import basis, br, combo, field, matrix, root, tor
from verify_sixfold_one_root_axes import run, scale

HERE = Path(__file__).resolve().parent
DEST = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "sixfold_hexagon_axes.json"
X = S.symbols("x:44")


@cache
def space(n):
    data = flats.lines[n-1]
    cols = tor + root
    weights = [ZERO]*12
    layers = defaultdict(list)
    beta, = [w for w in data["weights"] if sum(map(abs, w)) == 2]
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
    u, v, p, q, z, t = layers.keys()
    assert neg(u) == v and neg(p) == q and neg(z) == t and S.Matrix([u, p]).rank() == 2
    assert z == tuple(a+b for a, b in zip(u, p))
    minus = [k for k, w in enumerate(weights) if w == neg(beta)]
    return cols, weights, list(layers.values()), minus, [u, p, z]


def ring(indices):
    return ["ring r=0,(" + ",".join(f"x{i}" for i in indices) + ",y),dp;",
            "option(redSB);option(redTail);"]


def closed_test():
    cols, wt, layers, minus, chars = space(6)
    for u, v in [(2, 5), (3, 4)]:
        assert matrix([br(cols[i], cols[j]) for i, j in product(layers[u], layers[v])]).rank() == 8
    for n in (6, 10):
        cols, wt, layers, minus, chars = space(n)
        eq = jacobi(cols, wt)
        linear = [S.Poly(S.sympify(g), *X).as_dict() for g in eq]
        if n == 6:
            goals = ["x12*x13"]
        else:
            goals = ["x12*x13+x26*x27", "x28*x29+x30*x32-x31*x33+x38*x39",
                     "x34*x36+x40*x42", "x34*x37+x35*x36+x40*x43+x41*x42", "x35*x37+x41*x43"]
        matrix0 = matrix(linear+[S.Poly(S.sympify(g), *X).as_dict() for g in goals])
        assert all(j < len(eq) for j in matrix0.rref()[1])

    assert layers == [[12, 26], [13, 27], [28, 30, 31, 38], [29, 32, 33, 39],
                      [34, 35, 40, 41], [36, 37, 42, 43]]
    for u, v, tests in [(2, 5, [("x36-1,x42", [28, 30, 31, 38]), ("x36,x42,x37,x43-1", [30, 31, 38])]),
                        (3, 4, [("x34-1,x40", [29, 32, 33, 39]), ("x34,x40,x35-1,x41", [29, 32, 33])])]:
        pairs = list(product(layers[u], layers[v]))
        r = matrix([br(cols[i], cols[j]) for i, j in pairs]).rref()[0]
        pol = [str(g) for g in r*S.Matrix([X[i]*X[j] for i, j in pairs]) if g != 0]
        cmds = ring(layers[u]+layers[v]) + ["ideal J=" + ",".join(pol) + ";ideal H;"]
        for sub, ids in tests:
            cmds.append("H=std(J+ideal(" + sub + "));")
            for k in ids:
                cmds.append(f'if(reduce(x{k}^4,H)!=0){{print("FAIL");quit;}}')
        run(cmds + ['print("DONE");quit;'])

    both = "x12-1,x26,x13,x27-1"
    z = "x38,x29,x40,x41,x36,x37"
    subs = [both + "," + x for x in ("x38-1,x30+x31", "x29-1,x32-x33",
                                      "x40-1,x34", "x41-1,x35",
                                      "x36-1,x42", "x37-1,x43", z)]
    subs += ["x12-1,x26,x13,x27,x37-1,x43", "x27-1,x12,x26,x13,x41-1,x35",
             "x12-1,x26,x13,x27," + z + ",x42,x43-1,x28*y-1,x30,x31",
             "x27-1,x12,x26,x13," + z + ",x34,x35-1,x39*y-1,x32,x33",
             "x12,x13,x26,x27," + z + ",x34,x35-1,x42,x43-1,x30,x31,x32,x33"]
    cmds = ring(range(len(cols))) + ["ideal I=" + ",\n".join(eq) + ";"]
    for sub in subs:
        cmds.append('if(reduce(1,std(I+ideal(' + sub + ')))!=0){print("FAIL");quit;}')
    run(cmds + ['print("DONE");quit;'])
    return dict(unit_checks=subs, relations=goals)


# Proposed affine pieces. The coordinates not listed in a row vanish.
# Each row includes a rational sample, and some have an escape direction.
COVER = [
    (6, [14, 16, 17, 26, 27, 28, 29, 30, 31], 'x16+x17,x26-3*x29-4*x31,x27-3*x29-3*x31,x28-2*x29-2*x31,x30-x31', [2, -21, 21, 20, 18, 12, 4, 2, 2], 88),
    (6, [14, 16, 17, 26, 27, 28, 29, 30, 31], 'x16-x17,x26-3*x29,x27-3*x29+x31,x28-2*x29,x30-x31', [6, 3, 3, 48, 32, 32, 16, 16, 16], 105),
    (6, [14, 16, 17, 26, 27, 28, 29, 31], 'x16+2*x17,x26-3*x29-3*x31,x27-3*x29-2*x31,x28-2*x29-x31', [9, -44, 22, 39, 27, 14, 1, 12], 88),
    (6, [14, 17, 26, 27, 28, 29, 31], 'x26-3*x29+x31,x27-3*x29+2*x31,x28-2*x29+x31', [8, 10, 34, 11, 15, 19, 23], 88),
    (6, [14, 16, 26, 27, 28, 29, 30], 'x26-3*x29,x27-3*x29+x30,x28-2*x29', [17, 8, 48, 35, 32, 16, 13], 88),
    (6, [14, 16, 17, 26, 27, 28, 29, 30], '2*x16+x17,x26-3*x29-4*x30,x27-3*x29-3*x30,x28-2*x29-2*x30', [4, -1, 2, 78, 72, 48, 18, 6], 88),
    (6, [14, 16, 17, 26, 27, 28, 29], 'x27-3*x29,x28-2*x29', [15, 7, 4, 4, 69, 46, 23], 88),
    (6, [14, 16, 17, 26, 27, 28, 29, 30, 31, 34, 35], 'x16+x17,x26+2*x31,x27+3*x31,x28+2*x31,x29+2*x31,x30-x31,x34+x35', [3, -19, 19, -18, -27, -18, -18, 9, 9, -8, 8], 105),
    (6, [12, 16, 17, 26, 27, 28, 29], 'x27-3*x29,x28-2*x29', [9, 17, 9, 11, 30, 20, 10], 105),
    (6, [12, 16, 17, 34, 35], '', [23, 8, 9, 5, 2], 23),
    (6, [14, 16, 17, 32, 34, 35], '-x14*x34-x14*x35+x16*x32+x17*x32', [153, 397, 45, 81, 36, 198], 23),
    (6, [26, 27, 28, 29, 30, 31, 33, 36, 37], 'x26-3*x29-x31,x27-3*x29,x28-2*x29,x30-x31,x36+x37', [74, 51, 34, 17, 23, 23, 17, -23, 23], None),
    (6, [26, 27, 28, 29, 31, 33, 37], 'x26-3*x29-2*x31,x27-3*x29-x31,x28-2*x29-x31', [68, 46, 38, 8, 22, 17, 21], None),
    (6, [26, 27, 28, 29, 30, 33, 36], 'x26-3*x29-x30,x27-3*x29,x28-2*x29', [55, 39, 26, 13, 16, 23, 18], 123),
    (6, [26, 27, 28, 29, 33, 36, 37], 'x26-3*x29,x28-2*x29', [63, 1, 42, 21, 4, 18, 2], None),
    (6, [13, 26, 27, 28, 29, 31, 37], 'x26-3*x29-2*x31,x27-3*x29-x31,x28-2*x29-x31', [4, 109, 89, 66, 23, 20, 7], 106),
    (6, [13, 26, 27, 28, 29, 36, 37], 'x26-3*x29,x28-2*x29', [12, 3, 11, 2, 1, 23, 5], None),
    (6, [18, 19, 26, 30, 31, 33, 36, 37], 'x18+x19,x26-x31,x30-x31,x36+x37', [-19, 19, 13, 13, 13, 9, -22, 22], 143),
    (6, [13, 18, 19, 36, 37], '', [5, 19, 19, 8, 13], 73),
    (6, [15, 18, 19, 33, 36, 37], '', [20, 11, 23, 1, 20, 10], 73),
    (6, [12, 26, 27, 28, 29, 33], 'x26-3*x29,x28-2*x29', [7, 24, 3, 16, 8, 16], 123),
    (6, [12, 15, 33], '', [10, 20, 15], 8),
    (6, [12, 16, 26, 27, 28, 29, 30, 33], 'x12*x30+x16*x33,x26-3*x29+x30,x27-3*x29+2*x30,x28-2*x29+x30', [-16, 16, 47, 34, 27, 20, 13, 13], 123),
    (6, [12, 16, 17, 26, 27, 28, 29, 30, 31, 33], 'x12*x31+x17*x33,x16+x17,x26-3*x29-3*x31,x27-3*x29-2*x31,x28-2*x29-x31,x30-x31', [-27, -126, 126, 1386, 1190, 728, 266, 196, 196, 42], 123),
    (6, [12, 16, 17, 26, 27, 28, 29, 31, 33], 'x12*x31+x17*x33,x16+2*x17,x26-3*x29-4*x31,x27-3*x29-3*x31,x28-2*x29-2*x31', [-78, -180, 90, 330, 255, 170, 10, 75, 65], 123),
    (6, [12, 15, 26, 28, 29, 33, 36, 37], '2*x36-x37,x12*x37+2*x15*x29,x26-3*x29,x28-2*x29', [-56, 24, 189, 126, 63, 42, 27, 54], None),
    (6, [13, 14, 26, 27, 28, 29, 31], 'x26-3*x29-3*x31,x27-3*x29-2*x31,x28-2*x29-x31', [16, 16, 42, 36, 22, 8, 6], 106),
    (6, [13, 14, 26, 27, 28, 29], 'x27-3*x29,x28-2*x29', [23, 21, 1, 48, 32, 16], 106),
    (6, [13, 14, 32], '', [14, 14, 5], 0),
    (6, [13, 14, 26, 27, 28, 29, 30, 36], 'x13*x30-x14*x36,x26-3*x29-2*x30,x27-3*x29-x30,x28-2*x29-x30', [38, 247, 416, 247, 221, 26, 169, 26], None),
    (6, [13, 14, 26, 27, 28, 29, 30, 31, 36, 37], 'x13*x31+3*x14*x37,x26-3*x29-2*x31,x27-3*x29-x31,x28-2*x29-x31,x30-x31,x36+x37', [-361, 57, 72, 45, 39, 6, 27, 27, -57, 57], None),
    (6, [13, 14, 26, 27, 28, 29, 36, 37], 'x13*x28-2*x13*x29-3*x14*x37,x26-x28-x29,x27-2*x28+x29,x36-2*x37', [3, 4, 17, 25, 14, 3, 4, 2], None),
    (10, [20, 21, 22, 23, 24, 28, 34], 'x20-3*x23+x24,x21-2*x23,x22-2*x23+x24', [-11, 4, -13, 2, 17, 5, 4], None),
    (10, [12, 20, 21, 22, 23, 24, 25, 28, 34], 'x12*x28-x25*x34,x20-3*x23+2*x25,x21-2*x23,x22-2*x23+x25,x24-x25', [21, -66, 12, -30, 6, 42, 42, 12, 6], None),
    (10, [12, 20, 21, 22, 23, 25, 28, 34], 'x12*x28-x25*x34,x20-3*x23+x25,x21-2*x23,x22-2*x23+x25', [132, 867, 646, 544, 323, 102, 289, 374], None),
    (10, [12, 20, 21, 22, 23, 24, 34], 'x20-3*x23,x21-2*x23-x24,x22-2*x23', [12, 66, 53, 44, 22, 9, 2], 185),
    (10, [20, 21, 22, 23, 24, 25, 28, 35], 'x20-3*x23-2*x25,x21-2*x23-2*x25,x22-2*x23-x25,x24-x25', [56, 40, 36, 16, 4, 4, 9, 6], None),
    (10, [20, 21, 22, 23, 25, 28, 34, 35], 'x20-3*x23-x25,x21-2*x23-x25,x22-2*x23,x34+x35', [53, 42, 22, 11, 20, 22, -10, 10], None),
    (10, [20, 21, 22, 23, 28, 34, 35], 'x20-3*x23,x21-2*x23', [9, 6, 4, 3, 17, 20, 1], None),
    (10, [12, 20, 21, 22, 23, 24, 25, 35], 'x20-3*x23,x21-2*x23,x22-2*x23+x25,x24-x25', [23, 12, 8, 2, 4, 6, 6, 2], None),
    (10, [12, 20, 21, 22, 23, 25, 34, 35], 'x20-3*x23,x21-2*x23,x22-2*x23+x25,x34+x35', [3, 24, 16, -1, 8, 17, -5, 5], None),
    (10, [12, 20, 21, 22, 23, 24, 28, 34, 35], 'x12*x28+x24*x35,x20-3*x23-x24,x21-2*x23-x24,x22-2*x23,x34-x35', [-38, 88, 65, 46, 23, 19, 3, 6, 6], None),
    (10, [12, 20, 21, 22, 23, 34, 35], 'x20-x21-x23,x22-2*x23', [2, 20, 16, 8, 4, 21, 15], None),
    (10, [20, 21, 22, 23, 28, 30, 31, 34, 35], 'x20-3*x23,x21-2*x23,x22-2*x23,x30+x31,x34+2*x35', [21, 14, 14, 7, 19, -8, 8, -10, 5], None),
    (10, [20, 21, 22, 23, 30, 31, 34, 35], 'x20-x21-x23,x22-2*x23,x30+x31,x34+2*x35', [7, 1, 12, 6, -12, 12, -6, 3], None),
    (10, [12, 22, 25, 34, 35, 40, 41], 'x22+x25,x34+x35,x40+x41', [7, -18, 18, -19, 19, -13, 13], 1),
    (10, [12, 26, 34, 35, 40, 41], '', [2, 15, 12, 6, 4, 8], 1),
    (10, [28, 30, 31, 34, 35, 38, 40, 41], '-x28*x40-x30*x35+x31*x34+x31*x35,-x30*x40-x30*x41+x31*x41+x34*x38,x28*x38*x40-x30*x31*x40-x30*x31*x41+x30*x35*x38+x31^2*x41-x31*x35*x38', [4142, 4624, 3808, 5321, 1360, 4352, 4624, 2176], 1),
    (10, [20, 21, 22, 23, 24, 25, 39, 43], 'x20-x22-x23,x21-x22-x25,x24-x25', [24, 30, 9, 15, 21, 21, 11, 17], 158),
    (10, [20, 21, 22, 23, 24, 25, 39, 42, 43], 'x20-x22-x23-2*x25,x21-x22-x25,x24-x25,x42+2*x43', [80, 40, 17, 17, 23, 23, 15, -32, 16], 158),
    (10, [20, 21, 22, 23, 25, 39, 42, 43], 'x20-x22-x23-2*x25,x21-x22-x25,x42+x43', [31, 15, 9, 10, 6, 22, -22, 22], 71),
    (10, [20, 21, 22, 23, 25, 39, 42, 43], 'x20-x22-x23,x21-x22-x25,x42-x43', [10, 6, 2, 8, 4, 15, 4, 4], 158),
    (10, [20, 21, 22, 23, 24, 39, 42], 'x20-x22-x23-x24,x21-x22-x24', [45, 28, 14, 17, 14, 12, 23], 8),
    (10, [20, 21, 22, 23, 24, 39, 42, 43], '2*x42+x43,x20-x22-x23+x24,x21-x22-x24', [21, 20, 14, 13, 6, 8, -7, 14], 158),
    (10, [20, 21, 22, 23, 39, 42, 43], 'x20-x22-x23', [24, 11, 11, 13, 9, 7, 9], 158),
    (10, [20, 21, 22, 23, 24, 27, 39, 42, 43], 'x20*x42-3*x23*x42-x24*x43,x20*x43-3*x23*x43+2*x24*x43+x27*x39,x21-2*x23,x22-2*x23+x24', [184, 42, 20, 21, 22, -242, 15, 4, 22], 158),
    (10, [20, 21, 22, 23, 27, 39, 43], 'x20*x43-x22*x43-x23*x43+x27*x39,x21-2*x23', [22, 78, 3, 39, 15, 60, 45], 158),
    (10, [20, 21, 22, 23, 27, 42, 43], 'x20-x22-x23,x21-2*x23', [2, 2, 1, 1, 16, 5, 8], None),
    (10, [20, 21, 22, 23, 24, 25, 27, 39, 43], 'x20*x43-3*x23*x43+x27*x39,x21-2*x23-x25,x22-2*x23,x24-x25', [129, 116, 88, 44, 28, 28, 2, 24, 16], 158),
    (10, [20, 21, 22, 23, 24, 25, 27, 39, 42, 43], 'x20-3*x23-2*x25,x21-2*x23-x25,x22-2*x23,x24-x25,x25*x42+2*x25*x43+x27*x39', [1156, 697, 476, 238, 221, 221, -377, 289, 85, 204], 158),
    (10, [20, 21, 22, 23, 25, 27, 39, 42, 43], 'x20*x42-3*x23*x42-x25*x42+x25*x43,x20*x43-3*x23*x43+x25*x42-x25*x43+x27*x39,x21-2*x23-x25,x22-2*x23', [15, 150, 60, 30, 90, 85, 90, 36, 66], 158),
    (10, [13, 21, 24, 25, 27, 43], 'x21-x25,x24-x25', [17, 6, 6, 6, 17, 11], 10),
    (10, [22, 24, 33, 39, 42], 'x22+x24', [-8, 8, 14, 8, 13], 89),
    (10, [20, 21, 22, 23, 32, 33, 39, 42, 43], 'x20-x22-x23,x21-2*x23,x32-x33,x42-2*x43', [45, 44, 23, 22, 10, 10, 1, 26, 13], 158),
    (10, [13, 27, 36, 37, 42, 43], '', [6, 13, 15, 15, 9, 21], 77),
    (10, [29, 32, 33, 36, 37, 39, 42, 43], '-x29*x39*x42-x32*x33*x42+x32*x33*x43+x32*x37*x39+x33^2*x43+x33*x37*x39,-x32*x42+x32*x43+x33*x43+x36*x39,x29*x42-x32*x37+x33*x36-x33*x37', [683, 420, -820, 460, 260, 400, 400, 40], 88),
    (10, [12, 20, 21, 22, 23, 24, 25, 39], 'x21-2*x23,x22-2*x23+x25,x24-x25', [3, 20, 46, 38, 23, 8, 8, 7], 158),
    (10, [12, 20, 21, 22, 23, 25, 39], 'x21-2*x23,x22-2*x23+x25', [5, 18, 2, -9, 1, 11, 22], 158),
    (10, [12, 22, 25, 32, 39], 'x22+x25', [16, -11, 11, 22, 18], 9),
    (10, [12, 20, 21, 22, 23, 24, 39], 'x21-2*x23-x24,x22-2*x23', [19, 8, 48, 40, 20, 8, 14], 158),
    (10, [12, 20, 21, 22, 23, 39], 'x22-2*x23', [22, 10, 18, 28, 14, 18], 158),
    (10, [12, 20, 21, 22, 23, 32, 33, 39], 'x20-x21-x23,x22-2*x23,x32-x33', [21, 28, 7, 42, 21, 19, 19, 10], 158),
    (10, [20, 21, 22, 23, 24, 25, 35, 39], 'x20-x22-x23-x25,x21-x22-x25,x24-x25', [53, 30, 20, 23, 10, 10, 9, 15], None),
    (10, [12, 20, 21, 22, 23, 24, 25, 35, 39], 'x20-3*x23,x21-2*x23,x22-2*x23+x25,x24-x25', [14, 9, 6, 4, 3, 2, 2, 11, 14], None),
    (10, [12, 26, 29, 32, 33, 39], '', [10, 9, 16, 1, 14, 19], 48),
    (10, [12, 20, 21, 22, 23, 24, 34, 39], 'x12*x22-2*x12*x23+x34*x39,x20-x22-x23,x21-x22-x24', [18, 5, 26, -37, 42, 63, 33, 66], 185),
    (10, [12, 20, 21, 22, 23, 25, 34, 35, 39], 'x12*x22-2*x12*x23+x12*x25-x35*x39,x20-x22-x23-x25,x21-x22-x25,x34+x35', [25, 359, 244, 199, 115, 45, -35, 35, 10], None),
    (10, [12, 20, 21, 22, 23, 34, 35, 39], 'x12*x22-2*x12*x23+x34*x39,x20-x21-x23', [2, 27, 14, -25, 13, 6, 18, 17], None),
    (10, [12, 26, 29, 32, 33, 35, 39, 41], '-x29*x39+x33^2,x29*x35-x33*x41,x32+x33,x33*x35-x39*x41', [65, 65, 441, -105, 105, 25, 25, 105], 48),
    (10, [20, 21, 22, 23, 24, 27, 28], 'x20-3*x23+x24,x21-2*x23,x22-2*x23+x24', [3, 14, -4, 7, 18, 10, 16], None),
    (10, [20, 21, 22, 23, 27, 28, 30, 31], 'x20-3*x23,x21-2*x23,x22-2*x23,x30+x31', [54, 36, 36, 18, 22, 19, -17, 17], None),
    (10, [20, 21, 22, 23, 27, 30, 31], 'x20-x22-x23,x21-2*x23,x30+x31', [23, 42, 2, 21, 7, -2, 2], None),
    (10, [20, 21, 22, 23, 27, 28], 'x20-3*x23,x21-2*x23', [3, 2, 14, 1, 18, 4], None),
    (10, [20, 21, 22, 23, 24, 25, 27, 28], 'x20-3*x23,x21-2*x23-x25,x22-2*x23,x24-x25', [48, 38, 32, 16, 6, 6, 23, 11], None),
    (10, [20, 21, 22, 23, 25, 27, 28], 'x20-3*x23-x25,x21-2*x23-x25,x22-2*x23', [76, 53, 46, 23, 7, 17, 10], None),
    (10, [13, 21, 24, 25, 27, 28], 'x21-x25,x24-x25', [4, 9, 9, 9, 1, 8], 2),
    (10, [13, 27, 28, 30, 31, 38], '', [17, 4, 9, 12, 22, 5], 0),
    (10, [20, 21, 22, 23, 24, 25, 27, 28, 43], 'x20-3*x23,x21-2*x23-x25,x22-2*x23,x24-x25', [66, 52, 44, 22, 8, 8, 20, 17, 21], None),
    (10, [13, 21, 24, 25, 27, 28, 43], 'x21-x25,x24-x25', [18, 1, 1, 1, 12, 5, 21], 10),
    (10, [13, 27, 28, 30, 31, 37, 38, 43], '-x28*x38+x31^2,x28*x37+x31*x43,x30-x31,x31*x37+x38*x43', [891, 1053, 224, -504, -504, 729, 1134, 324], 77),
    (10, [20, 21, 22, 23, 24, 25, 27, 42, 43], 'x20-3*x23-2*x25,x21-2*x23-x25,x22-2*x23,x24-x25,x42+2*x43', [85, 52, 38, 19, 14, 14, 2, -28, 14], 158),
    (10, [20, 21, 22, 23, 24, 25, 27, 28, 42, 43], 'x20-3*x23-4*x25,x21-2*x23-3*x25,x22-2*x23-2*x25,x24-x25,x25*x27-x28*x43,x42+2*x43', [139, 100, 78, 17, 22, 22, 289, 187, -68, 34], None),
    (10, [20, 21, 22, 23, 25, 27, 42, 43], 'x20-3*x23-2*x25,x21-2*x23-x25,x22-2*x23,x42+x43', [46, 28, 20, 10, 8, 9, -2, 2], 158),
    (10, [20, 21, 22, 23, 25, 27, 42, 43], 'x20-3*x23,x21-2*x23-x25,x22-2*x23,x42-x43', [15, 22, 10, 5, 12, 12, 9, 9], 158),
    (10, [20, 21, 22, 23, 25, 27, 28, 42, 43], 'x20-3*x23-3*x25,x21-2*x23-2*x25,x22-2*x23-x25,x25*x27-x28*x43,x42+x43', [618, 412, 230, 24, 182, 9, 42, -39, 39], None),
    (10, [20, 21, 22, 23, 25, 27, 28, 42, 43], 'x20-3*x23+x25,x21-2*x23,x22-2*x23+x25,x25*x27-x28*x43,x42-x43', [62, 84, 20, 42, 64, 36, 48, 48, 48], None),
    (10, [20, 21, 22, 23, 24, 27, 42], 'x20-3*x23,x21-2*x23,x22-2*x23+x24', [39, 26, 17, 13, 9, 14, 18], 158),
    (10, [20, 21, 22, 23, 24, 27, 42, 43], '2*x42+x43,x20-3*x23+2*x24,x21-2*x23,x22-2*x23+x24', [40, 44, 31, 22, 13, 20, -3, 6], 158),
    (10, [20, 21, 22, 23, 24, 27, 28, 42], 'x20-3*x23-x24,x21-2*x23-x24,x22-2*x23,x24*x27+x28*x42', [-39, -49, 20, 10, -69, 4, 6, 46], None),
    (10, [20, 21, 22, 23, 24, 27, 28, 42, 43], '2*x24*x27+x28*x43,2*x42+x43,x20-3*x23+3*x24,x21-2*x23+x24,x22-2*x23+2*x24', [27, 28, 18, 19, 10, 10, -20, -5, 10], None),
    (10, [20, 21, 22, 23, 27, 28, 42, 43], '2*x21-x22-2*x23,x20-x22-x23,x22*x27-2*x23*x27+2*x28*x42', [-6, 7, -26, 20, 100, 60, 55, 100], None),
    (10, [13, 20, 21, 23, 27, 30, 31, 42, 43], 'x13*x23-x31*x43,x20-x23,x21-2*x23,x30+x31,x42+2*x43', [38, 9, 18, 9, 48, -57, 57, -12, 6], None),
    (10, [12, 20, 21, 22, 23, 24, 25, 28, 34, 39], 'x12*x24-x34*x39,x12*x28-x25*x34,x20-3*x23+x24+x25,x21-2*x23,x22-2*x23+x24+x25,x24*x25-x28*x39', [147, -12, 168, -96, 84, 68, 196, 56, 42, 238], None),
    (10, [12, 20, 21, 22, 23, 24, 25, 28, 34, 39], 'x12*x22-2*x12*x23+x12*x25+x34*x39,x12*x28-x25*x34,x20-3*x23+2*x25,x21-2*x23,x22*x25-2*x23*x25+x25^2+x28*x39,x24-x25', [21, 108, 80, 18, 40, 6, 6, 12, 42, 28], None),
    (10, [12, 20, 21, 22, 23, 24, 25, 28, 34, 35, 39], 'x12*x25+x34*x39,x12*x28+x24*x35-x25*x34-x25*x35,x20-3*x23-x24-x25,x21-2*x23-x24-x25,x22-2*x23,x24*x25-x28*x39,x24*x34-x24*x35+x25*x34+x25*x35,x25^2*x34+x25^2*x35+x28*x34*x39-x28*x35*x39', [-126, 845, 530, 630, 315, -275, 175, -1375, 630, 140, 35], None),
    (10, [20, 21, 22, 23, 24, 25, 28, 35, 39], 'x20-3*x23-2*x25,x21-2*x23-2*x25,x22*x25-2*x23*x25-x25^2+x28*x39,x24-x25', [40, 34, 15, 6, 11, 11, 8, 22, 11], None),
    (10, [20, 21, 22, 23, 24, 25, 27, 28, 39, 42], 'x20-3*x23-x24-x25,x21-2*x23-x24-x25,x22-2*x23,x24*x25-x28*x39,x24*x27+x28*x42,x25*x42+x27*x39', [-25, -39, 28, 14, -40, -27, 24, 30, 36, 32], None),
    (10, [20, 21, 22, 23, 24, 25, 27, 28, 39, 42, 43], '2*x24*x42+x24*x43-x25*x42-x25*x43,x20-3*x23+3*x24-3*x25,x21-2*x23+x24-2*x25,x22-2*x23+2*x24-x25,x24*x25-x28*x39,x24*x27+x28*x42+x28*x43,x25^2*x42+x25^2*x43-2*x28*x39*x42-x28*x39*x43,x25*x27+2*x28*x42+x28*x43,x25*x42+x25*x43+x27*x39', [-780, -91, -611, 78, 429, 91, 33, 143, 273, 78, -177], None),
    (10, [20, 21, 22, 23, 24, 25, 27, 28, 39, 42, 43], 'x20-3*x23+x24+x25,x21-2*x23,x22-2*x23+x24+x25,x24*x25-x28*x39,x24*x42+x24*x43+x25*x42-x25*x43,x24*x43+x25*x42-x25*x43+x27*x39,x25^2*x42-x25^2*x43+x28*x39*x42+x28*x39*x43,x25*x27-x28*x42', [-4767, 432, -4983, 216, -7581, 12996, 324, 2052, -48013, 2052, 540], None),
    (10, [20, 21, 22, 23, 24, 25, 28, 39, 43], '2*x21-x22-2*x23-2*x25,x20-x22-x23,x22*x25-2*x23*x25+2*x28*x39,x24-x25', [-54, -20, -56, 2, 6, 6, 12, 15, 5], 171),
    (10, [20, 21, 22, 23, 24, 25, 27, 28, 39, 42, 43], '2*x21-x22-2*x23-4*x25,x20-x22-x23-2*x25,x22*x25-2*x23*x25-2*x25^2+2*x28*x39,x22*x27-2*x23*x27-2*x28*x43,x22*x42+x22*x43-2*x23*x42-2*x23*x43+2*x25*x43,x24-x25,x25^2*x42+2*x25^2*x43-x28*x39*x42-x28*x39*x43,x25*x27+x28*x42+x28*x43,x25*x42+2*x25*x43+x27*x39', [-173, -427, 508, 23, -352, -352, 1, 11, 18656, 11, 21], None),
    (10, [20, 21, 22, 23, 24, 25, 27, 28, 39, 43], '-x22*x43+2*x23*x43+x27*x39,x20-3*x23,x21-2*x23-x25,x22*x25-2*x23*x25+x28*x39,x24-x25,x25*x27+x28*x43', [39, 40, 21, 13, 14, 14, -23, 14, 5, 23], None),
]


def check_chart(n, h):
    cols, wt, layers, minus, _ = space(n)
    if h < 6:
        signs = [(0, 2, 4), (1, 3, 5), (0, 3, 4), (0, 3, 5), (1, 2, 4), (1, 2, 5)]
        indices = minus + sum((layers[k] for k in signs[h]), [])
    else:
        assert n == 10
        indices = minus + [28, 39] + layers[h-6] + layers[h-2]
    eq = jacobi([cols[i] for i in indices], [wt[i] for i in indices])
    eq = [re.sub(r"x(\d+)", lambda m: "x"+str(indices[int(m[1])]), f) for f in eq]
    cmds = ring(indices) + ["ideal I=std(ideal(" + ",\n".join(eq) + "));",
                            "ideal C=1;ideal J;int i,j;poly p;"]
    chosen = []
    for i, (k, active, poly, sample, test) in enumerate(COVER):
        if k != n or not set(active) <= set(indices):
            continue
        chosen.append(i)
        rel = [f"x{j}" for j in indices if j not in active] + ([poly] if poly else [])
        cmds.append("J=std(ideal("+",".join(rel)+"));")
        cmds.append('if(size(reduce(I,J))!=0){print("FAIL");quit;}')
        cmds.append("C=intersect(C,J);")
    # Extra loci where support has rank <= 2, or a chosen opposite term vanishes.
    cuts = set()
    for a, b in combinations(set(wt[i] for i in indices), 2):
        if a == neg(b):
            continue
        cut = tuple(j for j in indices if any(flats.axis(a, b, wt[j])))
        assert cut
        cuts.add(cut)
    if h >= 6:
        cuts.update({(28,), (39,)})
    for cut in sorted(cuts):
        cmds.append("C=intersect(C,ideal(" + ",".join(f"x{j}" for j in cut) + "));")
    cmds.append("""
    C=std(C);
    for(i=1;i<=size(C);i++){
        p=reduce(C[i],I);
        for(j=0;j<6 && p!=0;j++){p=reduce(p^2,I);}
        if(p!=0){print("BAD");quit;}
    }
    print("DONE");
    quit;
    """)
    run(cmds)
    return dict(indices=indices, rows=chosen)


def rational(eq, active):
    """Successive linear elimination on an open set."""
    pos, den = [], S.Integer(1)
    while eq:
        choices = []
        for f in eq:
            for x in sorted(f.free_symbols, key=str):
                g = S.diff(f, x)
                if not g.has(x):
                    choices.append((int(bool(g.free_symbols)), S.count_ops(g), S.count_ops(f), f, x, g))
        _, _, _, f, x, g = min(choices, key=lambda t: t[:3])
        pos.append(x)
        den *= g
        v = S.cancel(x-f/g)
        eq = [S.expand(S.cancel(h.subs(x, v)).as_numer_denom()[0]) for h in eq if h != f]
        eq = [h for h in eq if h != 0]
    assert all(x in active for x in pos)
    return pos, S.factor(den)


@cache
def action(n, j, i, k):
    return P.sparse_column(P.lie_derivative(P.vf(i, k), space(n)[0][j]))


def transverse(n, active, fields, eq, sample, d):
    axis = flats.lines[n-1]["axis"]
    z = P.B[d]
    m = sum(axis[P.labels[u][0]]-axis[P.labels[u][1]] for u in P.gpairs[d])
    assert m and not br(z, z)
    linear = [g for g in eq if S.Poly(g, *active).total_degree() == 1]
    basis0 = S.Matrix(linear).jacobian(active).nullspace() if linear else S.eye(len(active)).columnspace()
    assert all(not br(z, combo(scale(c), fields)) for c in basis0)
    pos = [int(str(j)[1:]) for j in active]
    cols = []
    generic = []
    for i, k in P.labels[:20]:
        if axis[i]-axis[k] != m:
            continue
        v = w = {}
        for j, a0 in zip(pos, sample):
            col = action(n, j, i, k)
            v = P.add(v, col, a0)
            w = P.add(w, col, X[j])
        cols.append(v)
        generic.append(w)
    r = matrix(cols).rank()
    assert matrix(cols+[P.sparse_column(z)]).rank() == r+1
    if r < len(cols) and len(matrix(generic).rref()[1]) != r:
        print("skipping", n, pos, r, flush=True)
        return None
    return dict(index=d, degree=m, orbit_projection=r)


def check_piece(i):
    n, indices, poly, sample, d = COVER[i]
    cols, wt, layers, minus, _ = space(n)
    active = [X[j] for j in indices]
    eq = S.sympify("["+poly.replace("^", "**")+"]")
    assert S.Matrix([wt[j] for j in indices]).rank() == 3
    pos, den = rational(eq, active)
    sub = dict(zip(active, sample))
    assert all(sample) and den.xreplace(sub) != 0 and all(g.xreplace(sub) == 0 for g in eq)
    if den.free_symbols:
        cmds = ring(indices) + ["ideal I=std(ideal("+poly+"));",
                               "ideal J=eliminate(std(I+ideal(y*("+str(den).replace("**","^")+")-1)),y);",
                               'if(size(reduce(J,I))!=0){print("BAD");quit;}',
                               'print("DONE");quit;']
        run(cmds)
    fields = [cols[j] for j in indices]
    info = dict(n=n, indices=indices, ideal=poly, sample=sample,
                solved=list(map(str, pos)), denominator=str(den),
                dimension=len(indices)-len(pos), root=bool(set(indices)&set(minus)))
    if d is not None:
        info["line"] = transverse(n, active, fields, eq, sample, d)
    return info



CONTAINED = {32: 102, 33: 103, 34: 102, 36: 105, 37: 104, 39: 73, 40: 76, 41: 104, 42: 77, 79: 108, 82: 111, 83: 87, 84: 106, 91: 110, 94: 107, 95: 108, 98: 106, 99: 107}


def polys(text):
    return S.sympify("[" + text.replace("^", "**") + "]")


def remaining(records):
    counts = Counter()
    for i, record in records.items():
        if record.get("line"):
            continue
        n, indices, poly, sample, _ = COVER[i]
        if i in CONTAINED:
            j = CONTAINED[i]
            target = records[j]
            assert n == target["n"] and set(indices) <= set(target["indices"])
            eq = polys(poly)
            zeros = {X[k]: S.Integer(0) for k in target["indices"] if k not in indices}
            for g in polys(target["ideal"]):
                h = g.xreplace(zeros)
                assert h == 0 or S.reduced(h, eq, *[X[t] for t in indices], domain="QQ")[1] == 0
            record["contained"] = j
            continue
        counts[n, record["dimension"]] += 1
        active = [X[j] for j in indices]
        test = dict(zip(active, sample))
        for j, (k, other, pol, _, _) in enumerate(COVER):
            if i != j and n == k and set(indices) <= set(other):
                sub = {X[l]: test.get(X[l], S.Integer(0)) for l in other}
                assert any(g.xreplace(sub) for g in polys(pol))
        cols, wt, layers, minus, _ = space(n)
        assert record["root"]
        beta = wt[minus[0]]
        v = P.vf(beta.index(1), beta.index(-1))
        fields = [cols[j] for j in indices]
        pi = combo(sample, fields)
        rk = matrix([P.sparse_column(P.lie_derivative(f, pi)) for f in P.vectors]).rank()
        record["orbit"] = rk
        free = {25: (15, 33), 101: (13, 27)}.get(i)
        assert rk == (23 if free else 22)
        eq = polys(poly)
        for g in eq:
            wts = {tuple(sum(t*u for t, u in zip(mon, c)) for c in zip(*(wt[j] for j in indices)))
                   for mon in S.Poly(g, *active).monoms()}
            assert len(wts) == 1
        linear = [g for g in eq if S.Poly(g, *active).total_degree() == 1]
        for l in S.Matrix(linear).jacobian(active).nullspace():
            c = scale(l)
            deriv = P.lie_derivative(v, combo(c, fields))
            if free:
                assert all(not g.has(X[free[1]]) for g in eq)
                deriv = P.badd(deriv, cols[free[1]], -c[indices.index(free[0])])
            assert not any(deriv)
        chars = sorted(set(wt[j][:4] for j in indices if not free or j != free[1]))
        assert gcd(*(int(S.Matrix(t)[:, list(h)].det()) for t in combinations(chars, 3)
                     for h in combinations(range(4), 3))) == 1
    print("Remaining by (axis, chart dimension)", counts, flush=True)
    return sorted((n, d, k) for (n, d), k in counts.items())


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
        if n in (6, 10):
            assert not row["maximal"]
            output.append((n, row["indices"]))
    return output


def certificate():
    checks = closed_test()
    families = {}
    for n in (6, 10):
        cols, wt, layers, minus, chars = space(n)
        charts = [check_chart(n, h) for h in range(6 if n == 6 else 8)]
        families[n] = dict(weights=wt, layers=layers, chars=chars, charts=charts)
        print("Chart covers verified", n, flush=True)
    assert set(range(len(COVER))) == {i for a in families.values() for ch in a["charts"] for i in ch["rows"]}
    pieces = {i: check_piece(i) for i in range(len(COVER))}
    assert all(row.get("line") for i, row in pieces.items() if COVER[i][-1] is not None)
    return dict(closed=checks, cyclic=cyclic(), families=families, pieces=pieces,
                remaining=remaining(pieces))


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(certificate(), sort_keys=True, indent=2) + "\n"
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text() == result
    print("Verified closed orbits and the two hexagon-axis covers.")
