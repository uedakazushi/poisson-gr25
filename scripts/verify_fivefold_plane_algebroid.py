#!/usr/bin/env python3
"""Plane 89 with vanishing cubic anchor term and nonzero quadratic term."""

from argparse import ArgumentParser
from pathlib import Path
import json, subprocess
from functools import lru_cache
import sympy as S
from verify_fivefold_plane_ninety import X, CASES, check89, DEST as OLD
from verify_fivefold_plane_diagonal import system
from verify_intrinsic_orbit_action import lie_actions
from verify_fivefold_plane_pivots import point, raw, span, lift, bracket2

DEST = OLD.with_name("fivefold_plane_algebroid.json")
I = CASES[89][3]
r = X[18]
m = S.Rational(-1, 2)
CUB = [(0, 1, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0), (0, 0, 0, 0)]
PARAM = [
    (0, 0, 0, 0, 0),
    (0, 0, 0, 0, 1),
    (0, m, m, 1, 1),
    (0, m, 1, 1, -1),
    (0, 1, m, -1, 1),
    (0, 0, 0, 1, 0),
    (1, r, 0, -r, 0),
    (1, r, 0, 1, 0),
    (2, 1, 0, -1, 0),
    (2, 1, 0, 0, 0),
    (2, 0, 0, 0, 0),
    (3, 1, 0, -1, 0),
    (3, 1, 0, 0, 0),
]


def layer(i):
    k, q, t, u, v = PARAM[i]
    a, b, c, d = CUB[k]
    z = {78: 0, 59: a, 72: d, 76: b - u, 75: c - v, 43: t, 58: u, 73: v}
    if q != r:
        z[18] = q
    if i == 6:
        z.update({16: 0, 41: X[13]})
    if i == 7:
        z.update({3: X[16], 56: 0})
    if i in (8, 9, 10):
        z.update({4: 0, 24: 0})
    if i == 11:
        z.update({57: 0, 13: 0})
    if i == 12:
        z.update({3: 0, 13: 0})
    return {X[k]: S.sympify(v) for k, v in z.items()}


GRAPHS = """
0.0 2=x16*x24 - x16*x57 + x24**2 - x24*x57;11=x16*x71 + x24*x71;15=x16 + x24;16=x16;22=-x24*x71 - x57*x71;24=x24;36=-x71**2;40=-x71;41=-x71;57=x57;71=x71;75=1;76=1
0.1 2=x24*x57 - x57**2;11=-2*x24*x40 - 2*x24*x71 + x40*x57 + 2*x57*x71;12=-x40 - x71;15=x57;16=-x24 + x57;22=2*x24*x40 + x24*x71 - x57*x71;24=x24;36=x40*x71;40=x40;41=-x71;57=x57;71=x71;75=1;76=1
0.2 2=x24**2 - x57**2;11=-x24*x41 - x41*x57;12=x41 + x71;15=x24 + x57;16=x57;22=x24*x41 + x41*x57;24=x24;36=x41**2 + 2*x41*x71;40=-x71;41=x41;57=x57;71=x71;75=1;76=1
0.3 2=-x57**2;11=x40*x57 - x41*x57 + x57*x71;12=-x40 + x41;15=x57;16=x57;22=x41*x57;36=-x40*x41 + x41**2 + x41*x71;40=x40;41=x41;57=x57;71=x71;75=1;76=1
0.4 2=-x16*x57;11=x16*x71;15=x16;16=x16;22=x41*x57;36=x41*x71;40=x41;41=x41;57=x57;71=x71;75=1;76=1
1.0 1=x40**2/3 - x40*x41/3 - 2*x40*x57/3 + x40*x71/3 + x41*x57 - x57**2 - x57*x71;2=x40**2/3 - x40*x41/3 - 2*x40*x57/3 + x40*x71/3 + x41*x57 - x57**2 - x57*x71;11=x40**2/3 - x40*x41/3 + x40*x57/3 + 4*x40*x71/3 - x41*x71 + x57*x71 + x71**2;12=-x40/3;13=2*x40/3 - x41 + x57 + x71;15=-x40/3;16=2*x40/3 - x41 + x57 + x71;21=x40**2/3 - x40*x41/3 - x40*x57/3 + 2*x40*x71/3 + x41*x57;22=x40**2/3 - x40*x41/3 - x40*x57/3 + 2*x40*x71/3 + x41*x57;23=x40/3;24=x40/3;36=-x40**2/3 + x40*x41/3 - 2*x40*x57/3 - 5*x40*x71/3 + x41*x71;37=2*x40/3;38=-x40/3 + x41;40=x40;41=x41;56=x57;57=x57;71=x71;73=1;76=1
1.1 1=x41*x57/3 - x57**2 - x57*x71/3;2=x41*x57/3 - x57**2 - x57*x71/3;11=-2*x40*x41/3 + x40*x57 + 2*x40*x71/3 + 2*x41**2/3 - 2*x41*x57/3 - 4*x41*x71/3 + 5*x57*x71/3 + 2*x71**2/3;12=-x40 + 2*x41/3 - 2*x71/3;13=-x41/3 + x57 + x71/3;15=-x41/3 + x71/3;16=-x41/3 + x57 + x71/3;21=-2*x40*x41/3 + 2*x40*x71/3 + 2*x41**2/3 + 2*x41*x57/3 - x41*x71 + x57*x71/3 + x71**2/3;22=-2*x40*x41/3 + 2*x40*x71/3 + 2*x41**2/3 + 2*x41*x57/3 - x41*x71 + x57*x71/3 + x71**2/3;23=x41/3 - x71/3;24=x41/3 - x71/3;36=4*x40*x41/3 - 2*x40*x57 - 7*x40*x71/3 - 4*x41**2/3 + 4*x41*x57/3 + 10*x41*x71/3 - 4*x57*x71/3 - x71**2;37=2*x40 - 4*x41/3 + 4*x71/3;38=2*x41/3 + x71/3;40=x40;41=x41;56=x57;57=x57;71=x71;73=1;76=1
1.2 1=-x57**2;2=-x57**2;11=x40*x57 + x57*x71;12=-x40;13=x57;16=x57;21=x41*x57;22=x41*x57;36=-x40*x41 - 2*x40*x57 + x41*x71;37=2*x40;38=x41;40=x40;41=x41;56=x57;57=x57;71=x71;73=1;76=1
1.3 1=x40**2 - 2*x40*x41 + 2*x40*x71 + x41**2 - 2*x41*x71 - x57**2 + x71**2;2=x40**2 - 2*x40*x41 + 2*x40*x71 + x41**2 - 2*x41*x71 - x57**2 + x71**2;11=-x40**2 + 3*x40*x41 - x40*x57 - 2*x40*x71 - 2*x41**2 + 2*x41*x57 + 3*x41*x71 - x57*x71 - x71**2;12=x40 - 2*x41 + 2*x71;13=x57;15=-x40 + x41 - x71;16=x57;21=-x40**2 + 3*x40*x41 - x40*x57 - 2*x40*x71 - 2*x41**2 + 2*x41*x57 + 3*x41*x71 - x57*x71 - x71**2;22=-x40**2 + 3*x40*x41 - x40*x57 - 2*x40*x71 - 2*x41**2 + 2*x41*x57 + 3*x41*x71 - x57*x71 - x71**2;23=x40 - x41 + x71;24=x40 - x41 + x71;36=-x40**2 + 4*x40*x41 + 2*x40*x57 - 6*x40*x71 - 4*x41**2 - 4*x41*x57 + 10*x41*x71 + 4*x57*x71 - 5*x71**2;37=-2*x40 + 4*x41 - 4*x71;38=-x40 + 2*x41 - x71;40=x40;41=x41;56=x57;57=x57;71=x71;73=1;76=1
1.4 1=-x16*x57;2=-x16*x57;11=x16*x71;13=x16;16=x16;21=x41*x57;22=x41*x57;36=x41*x71;38=x41;41=x41;56=x57;57=x57;71=x71;73=1;76=1
2.0 1=3*x56**2/2 + 7*x56*x57/2 - 5*x56*x71/2 + x57**2 - 5*x57*x71/2 + x71**2;2=-x56**2/2 - x56*x57 + x56*x71 + x57*x71 - x71**2/2;3=x56/2 + x57 - x71/2;11=-x56**2/2 - x56*x57 + x56*x71 - x57**2/2 - x71**2;13=-x56/2 - 3*x57/2;15=-x56/2 - x57/2 + x71;16=-x56/2 - x57 + x71/2;18=-1/2;21=-3*x56**2/2 - 5*x56*x57/2 + 7*x56*x71/2 - x57**2 + 5*x57*x71/2 - x71**2;22=x56**2/2 + x56*x57 - x56*x71 + x57**2 + x71**2/2;23=-x56/2 + 3*x71/2;36=-x56**2/2 - x56*x57 + x56*x71 - x57**2/2 + x57*x71;38=-x56/2 - x57/2 + x71;40=-x56/2 - x57/2 + x71;41=-x56/2 - x57 + x71/2;43=-1/2;56=x56;57=x57;58=1;71=x71;73=1
3.0 1=-15*x56**2 + 32*x56*x57 - 19*x56*x71/2 - 16*x57**2 + 10*x57*x71 - 3*x71**2/2;2=-9*x56**2/2 + 9*x56*x57 - 3*x56*x71 - 4*x57**2 + 3*x57*x71 - x71**2/2;3=-3*x56/2 + 2*x57 - x71/2;11=-32*x56**2 + 64*x56*x57 - 21*x56*x71 - 32*x57**2 + 20*x57*x71 - 7*x71**2/2;13=x56 + x71/2;15=2*x56 - 4*x57 + x71/2;16=3*x56/2 - 2*x57 + x71/2;18=-1/2;21=-32*x56**2 + 64*x56*x57 - 20*x56*x71 - 32*x57**2 + 20*x57*x71 - 3*x71**2;22=-9*x56**2 + 16*x56*x57 - 6*x56*x71 - 8*x57**2 + 5*x57*x71 - x71**2;23=-5*x56 + 4*x57 - 2*x71;36=64*x56**2 - 128*x56*x57 + 40*x56*x71 + 64*x57**2 - 40*x57*x71 + 6*x71**2;40=-8*x56 + 8*x57 - 3*x71;41=-3*x56 + 4*x57 - x71;43=1;56=x56;57=x57;58=1;71=x71;73=-1;75=2
4.0 1=32*x56**2 - 20*x56*x57 + 64*x56*x71 + 3*x57**2 - 20*x57*x71 + 32*x71**2;2=64*x56**2 - 40*x56*x57 + 128*x56*x71 + 6*x57**2 - 40*x57*x71 + 64*x71**2;11=9*x56**2 - 6*x56*x57 + 16*x56*x71 + x57**2 - 5*x57*x71 + 8*x71**2;13=-5*x56 + 2*x57 - 4*x71;15=-3*x56 + x57 - 4*x71;16=-8*x56 + 3*x57 - 8*x71;18=1;21=15*x56**2 - 19*x56*x57/2 + 32*x56*x71 + 3*x57**2/2 - 10*x57*x71 + 16*x71**2;22=32*x56**2 - 21*x56*x57 + 64*x56*x71 + 7*x57**2/2 - 20*x57*x71 + 32*x71**2;23=x56 - x57/2;36=-9*x56**2/2 + 3*x56*x57 - 9*x56*x71 - x57**2/2 + 3*x57*x71 - 4*x71**2;38=3*x56/2 - x57/2 + 2*x71;40=3*x56/2 - x57/2 + 2*x71;41=2*x56 - x57/2 + 4*x71;43=-1/2;56=x56;57=x57;58=-1;71=x71;73=1;76=2
5.0 1=2*x24*x41 - 2*x41**2 - x41*x57 - 2*x41*x71 - x57*x71;2=4*x24*x41 - x24*x57 - 2*x24*x71 - 4*x41**2 + x57**2;3=2*x41 + x57;4=2*x24;11=2*x24*x41 - 2*x41**2 - x41*x57 - 2*x41*x71 - x57*x71;12=-x41;13=-x41;15=-3*x41 - x57;16=-x24 - 2*x41;21=-x41*x71 + x71**2;22=2*x24*x41 - x24*x71 - 2*x41**2 - x57*x71;23=x41 - x71;24=x24;36=x41*x71 - x71**2;40=x41 - x71;41=x41;56=-x71;57=x57;58=1;71=x71;75=1
5.1 1=x40*x41 - x40*x71 - x41**2 - x41*x57 - x57*x71 - x71**2;2=x40*x41 + x40*x57 - x41**2 - 2*x41*x57 - x41*x71 + x57**2 + x57*x71;3=x40 + x41 + x57 + x71;4=2*x41;11=x40*x41 - x40*x71 - x41**2 - x41*x57 - x57*x71 - x71**2;12=-x41;13=-x41;15=-x40 - 2*x41 - x57 - x71;16=-3*x41;21=x40*x41 - x40*x71 - x41**2 + x41*x71;22=x40*x41 + x40*x57 - x41**2 - x41*x57;23=x40;24=x41;36=-x40*x41 + x40*x71 + x41**2 - x41*x71;40=x40;41=x41;56=-x71;57=x57;58=1;71=x71;75=1
5.2 1=-x24*x41 - x24*x71 - x41*x57 - x57*x71;2=-x24**2 - 2*x24*x71 - 2*x41*x57 + x57**2;3=x24 + x57;4=2*x24;11=-x24*x41 - x24*x71 - x41*x57 - x57*x71;12=-x41;13=-x41;15=-x24 - x41 - x57;16=-x24 - 2*x41;21=-x41**2 + x71**2;22=-x24*x41 - x24*x71 - x41*x57 - x57*x71;23=-x71;24=x24;36=x41**2 - x71**2;40=-x71;41=x41;56=-x71;57=x57;58=1;71=x71;75=1
5.3 1=x15*x71;2=x15*x24 - x15*x57 - 2*x24*x71;3=-x15;4=2*x24;11=x15*x71;15=x15;16=-x24;21=x71**2;22=-x24*x71 - x57*x71;23=-x71;24=x24;36=-x71**2;40=-x71;56=-x71;57=x57;58=1;71=x71;75=1
5.4 1=x15*x71;2=-x15*x57;3=-x15;11=x15*x71;15=x15;21=-x40*x71;22=x40*x57;23=x40;36=x40*x71;40=x40;56=-x71;57=x57;58=1;71=x71;75=1
6.0 2=x2;3=x3;4=x4;18=-1;58=1
6.1 2=x2;4=x4;11=-x21;18=-1/2;21=x21;58=1/2;76=1/2
6.2 2=-4*x4*x56/5;4=x4;10=2*x56/5;11=-8*x56**2/25;13=-x56/5;15=-x56;18=-1/2;21=-24*x56**2/25;23=-x56/5;41=-x56/5;56=x56;58=1/2;76=1/2
6.3 2=x2;10=2*x56;11=-8*x56**2;13=-x56;15=-5*x56;18=-1/2;21=-8*x56**2;23=-x56;41=-x56;56=x56;58=1/2;76=1/2
6.4 10=-3*x56/2;11=-3*x56**2;13=x56/2;15=5*x56/2;18=-1/3;21=3*x56**2/4;23=x56/4;41=x56/2;56=x56;58=1/3;76=2/3
6.5 10=-2*x23;11=-8*x23**2;13=x23;15=5*x23;18=-1/2;21=-4*x23**2 + 4*x23*x56;23=x23;41=x23;56=x56;58=1/2;76=1/2
6.6 10=-2*x56/3;11=-x21;13=x56/3;15=5*x56/3;18=-1/2;21=x21;23=x56/3;41=x56/3;56=x56;58=1/2;76=1/2
6.7 12=-x40;22=x22;40=x40;76=1
6.8 2=x2;4=x4;18=x18;57=x57;58=-x18;76=x18 + 1
6.9 2=x2;4=x4;22=x22;24=x24;57=x57;76=1
6.10 18=-1/2;56=x56;57=x57;58=1/2;76=1/2
6.11 2=x2;12=x71;24=x24;40=-x71;71=x71;76=1
6.12 12=-x40;40=x40;71=x71;76=1
6.13 2=3*x57**2;4=x4;11=-3*x57*x71;12=-x71;18=-1/3;21=3*x57*x71;22=-3*x4*x71;38=-2*x71;40=-x71;57=x57;58=1/3;71=x71;76=2/3
6.14 57=x57;71=x71;76=1
7.0 2=2*x23*x4;4=x4;15=-x23;18=1/2;21=-2*x23**2;23=x23;37=-x23**2/x4;58=1
7.1 1=x4*x40;4=x4;12=-x40;18=1;22=x4*x40;40=x40;58=1
7.2 2=-7*x4*x41;4=x4;10=2*x41;13=-3*x41;15=-3*x41;21=-7*x41**2;23=-6*x41;41=x41;58=1
7.3 2=x2;3=x16;4=x4;16=x16;18=(x16**2 + x16*x57 - x2)/x2;57=x57;58=1
7.4 22=x23*x57;23=x23;57=x57;58=1
7.5 1=-3*x41*x57;2=x4*x41 + 2*x57**2;3=x57;4=x4;10=2*x41;13=-3*x41;15=-3*x41;16=x57;21=-3*x41**2;22=-3*x41*x57;23=-2*x41;41=x41;57=x57;58=1
7.6 10=2*x41;13=-3*x41;15=-3*x41;21=x23*x41 - x41**2;23=x23;41=x41;58=1
7.7 1=-57*x57**3/(686*x4);2=135*x57**2/98;3=5*x57/7;4=x4;10=3*x57**2/(49*x4);13=-9*x57**2/(98*x4);15=-9*x57**2/(98*x4);16=5*x57/7;21=-9*x57**4/(9604*x4**2);22=-15*x57**3/(686*x4);41=3*x57**2/(98*x4);57=x57;58=1
7.8 1=2*x4*x71;2=(x23**6 + 9*x23**3*x4*x71**2 + 12*x4**2*x71**4)/(x23**2*x71**2);3=(-x23**3 - 4*x4*x71**2)/(x23*x71);4=x4;11=(2*x23**3 + 6*x4*x71**2)/x23;12=-x71;15=-2*x23;16=(-x23**3 - 4*x4*x71**2)/(x23*x71);18=1;21=2*x4*x71**2/x23;22=(-x23**3 - x4*x71**2)/x71;23=x23;40=x71;57=(-x23**3 - 2*x4*x71**2)/(x23*x71);58=1;71=x71
7.9 2=x57**2;3=x57;12=x71;16=x57;18=1;40=-x71;57=x57;58=1;71=x71
7.10 12=-x40;18=1;40=x40;58=1;71=x71
7.11 18=1;57=x57;58=1;71=x71
8.0 2=x2;16=x16;18=1;57=x57;58=-1;59=1;76=1
9.0 1=x15*x3;2=x15*x3 + x16*x3;3=x3;11=-x15**2;13=x15;15=x15;16=x16;18=1;22=-x15**2;59=1
9.1 2=x16*x3 + x3*x57;3=x3;16=x16;18=1;57=x57;59=1
10.0 1=-x16*x3 - x3*x57;2=x2;3=x3;16=x16;22=-x16**2 - 3*x16*x57 - 2*x57**2;57=x57;59=1
10.1 2=x2;16=x16;22=x22;41=x41;57=x57;59=1
10.2 1=12*x57**2;2=x2;3=-6*x57;10=-24*x57**3/x2;11=-150*x57**4/x2;16=x57;21=-24*x57**4/x2;22=-2*x57**2;23=12*x57**3/x2;36=-300*x57**6/x2**2;41=2*x57**3/x2;56=6*x57**3/x2;57=x57;59=1
10.3 2=x2;10=2*x56;13=-x56;15=-x56;16=x16;22=x22;23=-x56;41=3*x56;56=x56;59=1
10.4 1=x16*x57 + x57**2;2=x2;3=-x57;10=(-4*x16**3 + 21*x16*x57**2 - 10*x57**3)/(27*x2);13=(4*x16**3 + 24*x16**2*x57 + 27*x16*x57**2 - 20*x57**3)/(54*x2);15=(4*x16**3 + 24*x16**2*x57 + 27*x16*x57**2 - 20*x57**3)/(54*x2);16=x16;21=(4*x16**3*x57 - 12*x16**2*x57**2 - 45*x16*x57**3 + 25*x57**4)/(27*x2);22=x16**2/3 - x16*x57/3 - 11*x57**2/3;23=(4*x16**3 - 21*x16*x57**2 + 10*x57**3)/(54*x2);41=(-4*x16**3 + 8*x16**2*x57 + 37*x16*x57**2 - 20*x57**3)/(18*x2);56=(-4*x16**3 + 24*x16**2*x57 + 69*x16*x57**2 - 40*x57**3)/(54*x2);57=x57;59=1
10.5 1=x16**2 - x57**2;2=x2;3=-x16 + x57;13=(x16**2*x57 - x57**3)/x2;15=(x16**2*x57 - x57**3)/x2;16=x16;21=(-x16**3*x57 + x16**2*x57**2 + x16*x57**3 - x57**4)/x2;22=-x16**2 + x57**2;41=(x16**2*x57 - x57**3)/x2;56=(x16**2*x57 - x57**3)/x2;57=x57;59=1
10.6 1=-x16*x57 - x57**2;2=x2;3=x57;10=2*x56;13=-5*x56;15=-5*x56;16=x16;22=(-x16**2*x57 - 3*x16*x57**2 + 4*x2*x56 - 2*x57**3)/x57;23=-x56;41=-x56;56=x56;57=x57;59=1
10.7 1=2*x16**2/7 + 2*x16*x57/7;2=x2;3=-2*x16/7;10=(-24*x16**3 - 28*x16**2*x57)/(343*x2);13=(60*x16**3 + 70*x16**2*x57)/(343*x2);15=(60*x16**3 + 70*x16**2*x57)/(343*x2);16=x16;21=(-24*x16**4 - 112*x16**3*x57 - 98*x16**2*x57**2)/(2401*x2);22=-x16**2/49 - x16*x57/7;23=(12*x16**3 + 14*x16**2*x57)/(343*x2);41=(12*x16**3 + 14*x16**2*x57)/(343*x2);56=(12*x16**3 + 98*x16**2*x57 + 98*x16*x57**2)/(343*x2);57=x57;59=1
10.8 1=3*x57**2/8;2=x2;3=x57/2;10=2*x56/3;13=-5*x56/3;15=-5*x56/3;16=-7*x57/4;21=x56*x57/6;22=3*x57**2/16;23=-x56/3;41=-x56/3;56=x56;57=x57;59=1
11.0 2=x2;4=x4;16=x16;18=1;58=-1;76=1
12.0 1=x15**3/(27*x12);2=(9*x12*x15**2*x57 + x15**4)/(27*x12**2);4=(-9*x12*x15*x57 - x15**3)/(27*x12**2);11=x15**2/3;12=x12;15=x15;16=(3*x12*x57 + x15**2)/(3*x12);18=1;22=-x15*x57/3;57=x57
12.1 4=x4;16=x16;18=1;57=x57
12.2 1=-x12*x4;2=-x15*x4;4=x4;11=x12*x16;12=x12;15=x15;16=x16;18=1
"""


def graphs():
    out = {}
    for line in GRAPHS.splitlines():
        if line:
            k, b = line.split(" ", 1)
            out[k] = {
                int(i): S.sympify(x) for i, x in (m.split("=") for m in b.split(";"))
            }
    return out


def fmt(expr):
    return (
        ",".join(str(S.expand(f.as_numer_denom()[0])).replace("**", "^") for f in expr)
        or "0"
    )


def prove(vv, eq, covers):
    code = [
        f"ring r=0,({fmt(vv)},w),dp;",
        "option(redSB);",
        f"ideal J=std(ideal({fmt(eq)}));",
        "ideal K=1;",
    ]
    for j, row in enumerate(covers):
        cuts, den = [], set()
        sy = set(vv) - set(row)
        for x, g in row.items():
            assert x in vv and g.free_symbols <= sy
            f, d = S.cancel(x - g).as_numer_denom()
            cuts.append(f)
            if d.free_symbols:
                den.add(d)
        c = fmt(cuts)
        y = (
            f"eliminate(ideal({c},w*({fmt([S.prod(den)])})-1),w)"
            if den
            else f"ideal({c})"
        )
        code.extend(
            [
                f"ideal H{j}=std({y});",
                f'if(size(reduce(J,H{j}))){{"FAIL";}}',
                f"K=intersect(K,H{j});",
            ]
        )
    code += [
        "K=std(K);int i;int b;poly t;",
        "for(i=1;i<=size(K);i++){",
        "t=reduce(K[i],J);",
        "for(b=0;b<=8;b++){if(t==0){break;}t=reduce(t^2,J);}",
        '"SQUARE",b;',
        '}"DONE";quit;',
    ]
    p = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(code) + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    out = [
        line.split()
        for line in (p.stdout + p.stderr).splitlines()
        if line and not line.startswith("//")
    ]
    assert out[-1] == ["DONE"] and all(
        v[0] == "SQUARE" and int(v[1]) <= 8 for v in out[:-1]
    ), out[:10]
    return max([int(v[1]) for v in out[:-1]] + [0])


@lru_cache(None)
def equations():
    return system(89)


import flint


def sf(x):
    return S.sympify(str(x).replace("^", "**"))


def fast(fix):
    from verify_fivefold_projective_planes import W

    dd = {}
    vv = {X[j]: W[j][2] for j in I}
    for f in equations():
        m = f.as_ordered_terms()[0]
        k = sum(vv[t] * e for t, e in m.as_powers_dict().items() if t in vv)
        dd.setdefault(k, []).append(f)
    C = flint.fmpq_mpoly_ctx.get(tuple(str(X[i]) for i in I))
    vars = list(C.gens())
    idx = dict(zip([X[i] for i in I], range(len(I))))

    def poly(f):
        f = S.sympify(f)
        v = 0 * vars[0]
        for term in S.Add.make_args(S.expand(f)):
            m, *ts = S.Mul.make_args(term) if term.is_Mul else [term]
            if not m.is_number:
                ts = [m] + ts
                m = 1
            h = flint.fmpq(str(m))
            for t in ts:
                if t.is_Pow:
                    y, p = t.args
                    h *= vars[idx[y]] ** int(p)
                else:
                    h *= vars[idx[t]]
            v = v + h
        return v

    sub = {idx[i]: poly(v) for i, v in fix.items()}
    values = [sub.get(j, x) for j, x in enumerate(vars)]
    eq = [
        p
        for w in sorted(dd, reverse=True)
        for f in dd[w]
        if (p := poly(f).compose(*values))
    ]
    while True:
        piv = []
        for i, f in enumerate(eq):
            occ = [0] * len(vars)
            for mon in f.monoms():
                for j, z in enumerate(mon):
                    occ[j] += z
            for mon, c in f.terms():
                if sum(mon) == 1:
                    j = mon.index(1)
                    if occ[j] == 1:
                        piv.append((len(f), i, j, c))
        if not piv:
            break
        _, i, j, c = min(piv)
        v = vars[j] - eq[i] / c
        d = vars.copy()
        d[j] = v
        values = [x.compose(*d) for x in values]
        eq = [y for x in eq if (y := x.compose(*d))]
    vv = [X[i] for i, x, v in zip(I, vars, values) if x == v]
    return (
        vv,
        list(map(sf, eq)),
        {X[i]: sf(v) for i, x, v in zip(I, vars, values) if x != v},
    )


def cover(i, gs):
    z = layer(i)
    vv, eq, z = fast(z)
    rows = []
    for k, g in gs.items():
        if not k.startswith(str(i) + "."):
            continue
        sub = {X[j]: g.get(j, S.S.Zero) for j in I}
        assert all(not S.cancel(sub[x] - v.xreplace(sub)) for x, v in z.items())
        rows.append({x: v for x, v in sub.items() if x not in z and x != v})
    return prove(vv, eq, rows)


@lru_cache(None)
def operators():
    return [B.extract(I, I) for B in lie_actions(5)]


def rk(B):
    return len(B.to_DM().rref_den(method="FF")[2])


@lru_cache(None)
def diff():
    T = S.Matrix([[S.sympify(v) for v in row] for row in check89()["differential"]])
    A = lie_actions(5)
    C = S.Matrix([X[i] for i in I])
    B = S.Matrix.hstack(*(F.extract([0, 6, 7, 8, 9], I) * C for F in A))
    assert (T * B).shape == (3, 15)
    return B, T


def ranks(k, g):
    i = int(k.split(".")[0])
    z = S.Matrix([g.get(j, 0) for j in I])
    sub = dict(zip([X[j] for j in I], z))
    b, t = [rk(V.xreplace(sub)) for V in diff()]
    assert b + t <= 5
    if b + t < 5:
        return dict(status="top", ranks=[b, t])
    if i >= 6:
        ops = operators()
        us = [3, 4] + ([10] if i >= 8 else [])
        n = S.Matrix.hstack(*(ops[j] * z for j in us))
        m = S.Matrix.hstack(z, n, *(ops[j] * z for j in (5, 9, 14)))
        u, v = rk(n), rk(m)
        tau = 4 + u - v
        if tau > 1:
            return dict(status="torus", tau=tau, ranks=[u, v])
    return dict(status="candidate")


def high(k):
    a, b, c, d = CUB[k]
    q, t, u, v = [X[i] for i in (18, 43, 58, 73)]
    sub = {X[78]: 0, X[59]: a, X[72]: d, X[76]: b - u, X[75]: c - v}
    eq = [S.expand(f.xreplace(sub)) for f in equations()]
    eq = [f for f in eq if f and f.free_symbols <= {q, t, u, v}]
    assert len(eq) == 4
    cov = []
    if k == 3:
        cov = [{u: -q, v: -t}, {u: S.S.Zero, v: S.S.Zero}]
    elif k == 2:
        cov = [
            {u: -q, v: S.S.Zero, t: S.S.Zero},
            {u: S.S.Zero, v: S.S.Zero, t: S.S.Zero},
        ]
    else:
        for i, p in enumerate(PARAM):
            if p[0] == k:
                cov.append({x: f for x, f in layer(i).items() if x in (q, t, u, v)})
    return prove([q, t, u, v], eq, cov)


def known(P):
    from verify_fivefold_quartic_jumps import source, FRAME, plane, A, DEST as FILE

    old = source()
    data = json.loads(FILE.read_text())["7"]["open"]["point"]
    from verify_fivefold_quartic_jumps import chart, canonical
    from verify_fivefold_plane_ninety import field

    expected = {
        "J5": S.sympify("{10: -2, 13: 3, 15: 3, 23: 1, 41: -1, 56: 1, 58: 1, 59: 1}"),
        "J9": S.sympify(
            "{10: 2, 13: 7, 15: -1, 23: 3, 36: 1, 37: -1/8, 41: 3, 56: 1, 73: 1}"
        ),
        "J14": S.sympify(
            "{10: -2/3, 13: -1/3, 15: -1/3, 23: -5/3, 36: 1, 41: -5/3, 56: 1, 72: 1}"
        ),
        "7": S.sympify(
            "{4: 1/4, 10: -1/4, 13: 3/8, 15: 3/8, 18: -1, 23: -1/8, 41: -1/8, 56: -7/8, 58: 1, 76: 1}"
        ),
    }
    M = field(I)
    out = {}
    for k, l in [("J5", "7.7"), ("J9", "7.2"), ("J14", "10.8"), ("7", "6.2")]:
        if k == "7":
            h = {int(i): S.Rational(x) for i, x in data.items()}
            Q = canonical(h)
        else:
            p = old[k]
            h = p if plane(p)[0][0] > 0 else A.pullback(5, FRAME, p)

            Q = chart(h)
        h = expected[k]
        assert not any(
            (Q - M.xreplace({X[i]: h.get(i, 0) for i in I})).applyfunc(S.expand)
        )
        if k == "J5":
            h = transform(h, 10, -1)
        elif k in ("J9", "J14"):
            for i, t in [(10, 1), (13, -1), (10, 1)]:
                h = transform(h, i, t)
        elif k != "7":
            continue
        n = {"J5": 7, "J9": 7, "7": 6, "J14": 10}[k]
        norm = h.get(58) if n == 7 else h.get(59) if n == 10 else h[58] + h[76]
        assert norm, (k, h)
        h = {i: f / norm for i, f in h.items()}
        if n == 6:
            a, b = -h.get(16, 0), h.get(13, 0) - h.get(41, 0)
        if n == 7:
            a, b = h.get(3, 0) - h.get(16, 0), -h.get(56, 0)
        if n == 10:
            a, b = h.get(4, 0), -h.get(24, 0)
        h = transform(transform(h, 3, a), 4, b)

        g = P[l]
        Y = {X[i]: h.get(i, 0) for i in g}
        assert set(h) <= set(g) and all(
            f.xreplace(Y) == h.get(i, 0) for i, f in g.items()
        ), (l, h)
        free = sorted(set().union(*(v.free_symbols for v in g.values())), key=str)
        z = S.Matrix([g.get(i, 0) for i in I])
        assert rk(S.Matrix.hstack(*(B * z for B in operators()), z.jacobian(free))) == 7
        out[l] = dict(status="known", name=k, values={str(x): str(Y[x]) for x in free})
    return out


def transform(h, j, c):
    v = S.zeros(126, 1)
    for i, f in h.items():
        v[i] = f
    w = v
    for n in range(1, 9):
        w = (S.sympify(c) / n) * lie_actions(5)[j] * w
        v += w
    assert not any(w)
    return {i: f for i, f in enumerate(v) if f}


def compute():
    from verify_fivefold_plane_negative import pair
    from collections import Counter

    gs = graphs()
    data = known(gs)
    for k, h in gs.items():
        check = ranks(k, h)
        if k in data:
            assert check["status"] == "candidate"
        else:
            data[k] = check
        if k in ("6.14", "7.4"):
            j = 77 if k == "6.14" else 95
            assert not pair(j, j)
            out = {}
            for i, x in h.items():
                for t, a in pair(*sorted((i, j))).items():
                    out[t] = out.get(t, 0) + S.Rational(str(a)) * x
            assert not any(S.cancel(v) for v in out.values())
            M = S.SparseMatrix(126, 1, {(i, 0): z for i, z in h.items()})
            A = S.Matrix.hstack(*(L * M for L in lie_actions(5)))
            assert rk(A.row_join(S.eye(126)[:, j])) > rk(A)
            data[k] = dict(status="line", index=j)
    totals = Counter(v["status"] for v in data.values())
    assert totals == dict(candidate=16, known=4, top=32, line=2, torus=7)
    return dict(
        high=[high(i) for i in range(4)],
        powers=[cover(i, gs) for i in range(13)],
        records=data,
        totals=totals,
    )


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--certificate", type=Path, default=DEST)
    a = cli.parse_args()
    assert __debug__
    s = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if a.write:
        a.certificate.write_text(s)
    assert a.certificate.read_text() == s
    print("PASS plane 89, 61 graphs")
