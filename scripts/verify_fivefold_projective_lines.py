#!/usr/bin/env python3
"""Fivefold lines fixed projectively by a two-torus.

The ideals below are proposed decompositions over Q. They are independently
verified over C, including a conjugate pair of planes.
"""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import subprocess

import sympy as S

import verify_fivefold_torus_exhaustion as L
import verify_intrinsic_orbit_test as T

DEST = (
    Path(__file__).resolve().parents[1] / "certificates/fivefold_projective_lines.json"
)
x = S.symbols("x0:126")
zeta = S.sqrt(-3)

W = L.W


def direc(x, y):
    d = L.primitive(tuple(i - j for i, j in zip(x, y)))
    return max(d, tuple(-i for i in d))


def orbit(l):
    return {
        tuple(sorted((a * i, b * j, k) if s else (b * j, a * i, k) for i, j, k in l))
        for a, b, s in product([1, -1], [1, -1], [0, 1])
    }


def lines():
    weights = sorted(set(W) - {(0, 0, 0)})
    lines = set()
    for x, y in combinations(weights, 2):
        u = direc(x, y)
        if u == direc(x, (0, 0, 0)):
            continue
        l = tuple(z for z in weights if z == x or direc(z, x) == u)
        lines.add(l)
    LL = sorted(
        {max(orbit(l)) for l in lines},
        key=lambda l: (-len([1 for w in W if w in l]), l),
    )
    assert sum(len(orbit(l)) for l in LL) == len(lines)
    return [(l, [i for i, w in enumerate(W) if w in l]) for l in LL]


IDEALS = {
    "5": [
        "2*x63+x65+x96,2*x60+x65-x96,2*x42-x47,x33-x96,2*x27+x47,2*x20+x65-x96,2*x14-x47,3*x47*x65-2*x65*x91+x47*x96+2*x91*x96",
        "2*x63+x65+x96,x60-x65,4*x42+x47+2*x91,x33-x96,2*x27+x47,x20+2*x65-x96,2*x14-x47,3*x47*x65-2*x65*x91+x47*x96+2*x91*x96",
        "2*x63+x65+x96,x60-x65,x42+x47+x91,3*x33-3*x65-2*x96,3*x27+3*x47+x91,2*x20+x65-x96,2*x14-x47,3*x47*x65+x65*x91+x47*x96+x91*x96",
        "2*x63+x65+x96,x60-x65,x42-2*x47-x91,2*x33-3*x65-x96,x27-x47-x91,2*x20+x65-x96,x14+x47+x91,6*x47*x65+5*x65*x91+2*x47*x96+x91*x96",
        "3*x65-x96,3*x63+2*x96,3*x60-x96,3*x47+2*x91,3*x42+x91,x33-x96,3*x27-x91,3*x20*x91+6*x14*x96+x91*x96",
        "x65+3*x96,x63-x96,3*x60-x96,x47-x91,x42+2*x91,x33-x96,2*x27+x91,x20-2*x96,x14+7*x91",
        "x65,x63,x60,2*x42-x47,x33,2*x27+x47,x20,2*x14-x47",
        "x91,2*x63+x65+x96,x47,x42,x33-x96,x27,2*x20+x65-x96,x14",
        "x91,2*x63+x65+x96,x60-x65,x47,x42,x27,2*x20+x65-x96,x14",
        "x91,2*x63+x65+x96,x60-x65,x47,x42,x33-x96,x27,x14",
        "x91,x60+x63,x47,x42,x33+x63,x27,x20,x14,x63^2-x65*x96",
        "x96,x65,x63,x60,x33,2*x27+x47,x20,2*x14-x47",
        "x96,x65,x63,x60,x33,2*x27-x42-x91,x20,2*x14+x42+x91",
        "x96,x65,x63,x60,x42+x47+x91,x33,2*x27+x47,x20",
        "x96,x65,x63,x60,x42+x47+x91,x33,x20,2*x14-x47",
        "x96,x91,x65,x60,x47,x42,x33,x27,x20,x14",
        "x96,x91,x65,x63,x60,x47,x42,x20,x14",
    ],
    "8": [
        "2*x63+x65+x96,x60-x65,x38,x33-x96,x20+x65,3*x12-2*x40+x71,3*x40*x65+x40*x96-2*x71*x96",
        "x71,2*x63+x65+x96,x40,x38,x33-x96,2*x20+x65-x96,x12",
        "x71,2*x63+x65+x96,x60-x65,x40,x38,2*x20+x65-x96,x12",
        "x71,2*x63+x65+x96,x60-x65,x40,x38,x33-x96,x12",
        "x71,x60+x63,x40,x38,x33+x63,x20,x12,x63^2-x65*x96",
        "x96,x65,x63,x60,x33,x20,2*x12-x40+x71",
        "x96,x65,x63,x60,x38,x33,x20",
        "x96,x71,x65,x60,x40,x38,x33,x20,x12",
    ],
    "9": [
        "2*x64+x97,x54+x97-x102,x38-x40+x71,2*x34+x97,2*x12-x40+x71,x40*x97-x40*x102+x71*x102",
        "2*x64+x97,x54-x102,x38,2*x34+x97,4*x12-x40+x71,x40*x97+x71*x97-x40*x102+x71*x102",
        "x102,x97,x64,x54,x34,2*x12-x40+x71",
        "x102,x97,x64,x54,x38,x34",
        "x64,x54-x102,x38,x34,x12,x40*x97+x71*x97-x40*x102+x71*x102",
        "x71,2*x64+x97,x40,x38,2*x34+x97,x12",
        "x71,2*x64+x97,x54-x97-x102,x40,x38,x12",
        "x71,x54+2*x64-x102,x40,x38,x34-x64,x12",
        "x71,x54-x97-x102,x40,x38,2*x34+x97,x12",
        "x97-4*x102,x64-x102,x54+x102,x40+x71,3*x38+2*x71,x34-x102,x12+x71",
    ],
    "11": [
        "x73+2*x75,4*x65-x96,2*x63+x96,2*x60-x96,x43-2*x75,2*x33-x96,x20",
        "x73+x75,x65-x96,x63+x96,x60-2*x96,x43-x75,x33-x96,x20",
        "x75,x73,2*x63+x65+x96,x43,x33-x96,2*x20+x65-x96",
        "x75,x73,2*x63+x65+x96,x60-x65,x43,2*x20+x65-x96",
        "x75,x73,2*x63+x65+x96,x60-x65,x43,x33-x96",
        "x75,x73,x60+x63,x43,x33+x63,x20,x63^2-x65*x96",
        "x96,x65,x63,x60,x43+x73,x33,x20",
        "x96,x73,x63,x60,x43,x33,x20",
        "x96,x75,x65,x60,x43,x33,x20",
        "x96,x75,x65,x63,x60,x33,x20",
        "x96,x75,x73,x65,x63,x60,x20",
    ],
    "12": [
        "4*x38-x40+3*x71,2*x28+x30,x25+x61,x17-x30+x61,2*x12-x40+x71,x40*x61-2*x30*x71+x61*x71",
        "8*x38-x40+3*x71,4*x28+3*x30-2*x61,2*x25+x30,x17-x30+x61,2*x12-x40+x71,x40*x61-2*x30*x71+x61*x71",
        "x38,2*x28+x30,2*x25+x30,2*x17-x30,3*x12-x40,2*x40*x61-3*x30*x71",
        "x38,2*x28+x30,2*x25+x30,x17-x61,x12-x71",
        "x38,x28+x61,x25+x61,x17-x61,x12-x71",
        "x40-3*x71,x30-2*x61,x25+x61,x17-x61,x12-x71,x38*x61+x28*x71+x61*x71",
        "x61,x30,x28,x25,x17,2*x12-x40+x71",
        "x61,x38,x30,x28,x25,x17",
        "x71,x40,x38,2*x25+x30,x17-x30+x61,x12",
        "x71,x40,x38,2*x28+x30,2*x25+x30,x12",
        "x71,x40,x38,2*x28+x30,x17-x30+x61,x12",
        "x71,x40,x38,x25-x28,x17+2*x28+x61,x12",
    ],
    "14": [
        "2*x63+x65+x96,x46,x39,x33-x96,2*x20+x65-x96",
        "2*x63+x65+x96,x60-x65,x46,x39,2*x20+x65-x96",
        "2*x63+x65+x96,x60-x65,x46,x39,x33-x96",
        "3*x65+x96,3*x63+x96,3*x60+x96,x39-x46,x33,3*x20-2*x96",
        "x60+x63,x46,x39,x33+x63,x20,x63^2-x65*x96",
        "x96,x65,x60,x46,x39,x33,x20",
        "x96,x65,x63,x60,x33,x20",
    ],
    "16": [
        "x61,x43+x73,x30,x28,x25,x17",
        "x73-x75,x43+x75,x30,x28+x61,x25+x61,x17-x61",
        "x75,x61,x30,x28,x25,x17",
        "x75,x73,x43,2*x25+x30,x17-x30+x61",
        "x75,x73,x43,2*x28+x30,2*x25+x30",
        "x75,x73,x43,2*x28+x30,x17-x30+x61",
        "x75,x73,x43,x25-x28,x17+2*x28+x61",
    ],
    "17": [
        "3*x41-x56,x23-2*x56,x15,x13,x10+4*x56,25*x56^2+3*x36*x59",
        "x36,2*x23+x41-x56,x15+x41-2*x56,x13+x41-2*x56,x10-x41+x56",
        "x36,x23-x41,x15-5*x41,x13-5*x41,x10+2*x41",
        "x56,x36,x23,x15,x13,x10",
        "x59,x23+2*x41-x56,x15+x41-2*x56,x13+x41-2*x56,x10-x41+x56",
        "x59,x23-x41,3*x15-3*x41-4*x56,3*x13-3*x41-4*x56,3*x10+2*x56",
        "x59,x23-x41,x15+x41-2*x56,x13-2*x41-x56,x10-x41+x56",
        "x59,x36,x15+x41-2*x56,x13+x41-2*x56,x10-x41+x56",
        "x59,x36,x23-x41,x13-x15,2*x10+x15-x41",
        "x59,x36,x23-x41,x15+x41-2*x56,x10-x41+x56",
        "x59,x56,x23,x15,x13,x10",
        "x59,x56,x36,x13+x23,x10-x23,x23^2+x15*x41",
        "x59,x56,x41,x23,x13,x10",
        "x59,x56,x41,x36,x23,x15,x13",
    ],
    "18": [
        "2*x63+x65+x96,x33-x96,x21,2*x20+x65-x96,x11",
        "2*x63+x65+x96,x60-x65,x21,2*x20+x65-x96,x11",
        "2*x63+x65+x96,x60-x65,x33-x96,x21,x11",
        "3*x65+x96,3*x63+x96,3*x60+x96,3*x33-x96,3*x20-2*x96,x11+2*x21",
        "x60+x63,x33+x63,x21,x20,x11,x63^2-x65*x96",
        "x96,x65,x60,x33,x21,x20,x11",
        "x96,x65,x63,x60,x33,x20",
    ],
    "19": [
        "x30,x28,x25,x18+x58,x17*x58+x58*x61-x17*x76+x61*x76",
        "x76,x58,2*x25+x30,x18,x17-x30+x61",
        "x76,x58,2*x28+x30,2*x25+x30,x18",
        "x76,x58,2*x28+x30,x18,x17-x30+x61",
        "x76,x58,x25-x28,x18,x17+2*x28+x61",
        "x76,x61,x30,x28,x25,x17",
    ],
    "20": [
        "x23-7*x41+10*x56,x15+x41-2*x56,x13+x41-2*x56,x10-x41+x56,2*x5-x31",
        "x23-x41,2*x15-x41+x56,2*x13-x41+x56,4*x10-x41-x56,2*x5-x31",
        "x31,x15+x41-2*x56,x13+x41-2*x56,x10-x41+x56,x5",
        "x31,x23-x41,x13-x15,2*x10+x15-x41,x5",
        "x31,x23-x41,x15+x41-2*x56,x10-x41+x56,x5",
        "x56,x23+2*x41,x15+4*x41,x13-2*x41,x10+2*x41,x5-2*x31",
        "x56,x23+x41,x15+x41,x13-x41,x10+x41,2*x5-3*x31",
        "x56,x23,x15,x13,x10,x5",
        "x56,x23-x41,x15+x41,x13-2*x41,x10-x41,x5+x31",
        "x56,x31,x13+x23,x10-x23,x5,x23^2+x15*x41",
        "x56,x41,x23,x15,x13,x10",
        "x56,x41,x31,x23,x15,x13",
    ],
    "21": [
        "x112,x81,x74,x49,x44",
        "x74-x92,x49+x92,x44,x32,x92^2+x81*x112",
        "x81+2*x92-x112,x49+2*x92-x112,x44+x92-x112,x32",
        "x81+2*x92-x112,x74-x112,x44+x92-x112,x32",
        "x81+2*x92-x112,x74-x112,x49+2*x92-x112,x32",
        "x92+x112,x81+x112,x74+x112,x49-x112,x44",
    ],
    "22": [
        "x72,2*x63+x65+x96,x33-x96,2*x20+x65-x96",
        "x72,2*x63+x65+x96,x60-x65,2*x20+x65-x96",
        "x72,2*x63+x65+x96,x60-x65,x33-x96",
        "x72,x60+x63,x33+x63,x20,x63^2-x65*x96",
        "x96,x65,x63,x60,x33,x20",
        "x96,x72,x65,x60,x33,x20",
    ],
    "23": [
        "2*x27-x42-x91,x14-2*x42+x47-x91,2*x32*x37+5*x42^2+3*x42*x47-2*x47^2+8*x42*x91+x47*x91+3*x91^2",
        "4*x42-3*x47+2*x91,2*x14-x47,8*x32*x37+14*x27*x47+7*x47^2+4*x27*x91+2*x47*x91",
        "x37,2*x27+x47,2*x14-x47",
        "x37,2*x27-x42-x91,2*x14+x42+x91",
        "x42+x47+x91,x37,2*x14-x47",
        "x42+x47+x91,x37,2*x27+x47",
    ],
    "24": [
        "2*x63+x65+x96,x37,x33-x96,2*x20+x65-x96",
        "2*x63+x65+x96,x60-x65,x37,2*x20+x65-x96",
        "2*x63+x65+x96,x60-x65,x37,x33-x96",
        "x60+x63,x37,x33+x63,x20,x63^2-x65*x96",
        "x96,x65,x60,x37,x33,x20",
        "x96,x65,x63,x60,x33,x20",
    ],
    "25": [
        "x80+x98,x71,x40,x38,x12",
        "x87,x40-x71,x12,x80^2+x80*x98+x98^2,2*x71*x80+3*x38*x98+x71*x98,2*x38*x80+x38*x98-x71*x98,3*x38^2+x71^2",
        "x87,x71,x40,x38,x12",
        "x98,x87,x80,2*x12-x40+x71",
        "x98,x87,x80,x38",
    ],
    "26": [
        "x29,x15+x41-2*x56,x13+x41-2*x56,x10-x41+x56",
        "x29,x23-x41,x13-x15,2*x10+x15-x41",
        "x29,x23-x41,x15+x41-2*x56,x10-x41+x56",
        "x56,x23,x15,x13,x10",
        "x56,x29,x13+x23,x10-x23,x23^2+x15*x41",
        "x56,x41,x23,x13,x10",
        "x56,x41,x29,x23,x15,x13",
    ],
    "27": [
        "x23-x41,3*x15+3*x41+2*x56,3*x13+3*x41+2*x56,3*x10-3*x41-x56",
        "x78,x15+x41-2*x56,x13+x41-2*x56,x10-x41+x56",
        "x78,x23-x41,x13-x15,2*x10+x15-x41",
        "x78,x23-x41,x15+x41-2*x56,x10-x41+x56",
        "x78,x56,x13+x23,x10-x23,x23^2+x15*x41",
        "x78,x56,x41,x23,x15,x13",
    ],
    "28": [
        "2*x42-5*x47,x35+x67,2*x27+x47,2*x14-x47",
        "2*x47+x91,2*x42+x91,2*x35+3*x67,x27,4*x14+x91",
        "2*x47+x91,2*x42+x91,2*x35-x67,x27+2*x91,4*x14+x91",
        "5*x47-8*x91,x42-x91,5*x35-x67,x27-x91,x14+x91",
        "x47-x91,x42+2*x91,2*x35-7*x67,2*x27+x91,7*x14+10*x91",
        "x47-x91,x42-x91,2*x35-x67,2*x27+x91,2*x14-x91",
        "x67,x35,2*x27+x47,2*x14-x47",
        "x67,x35,2*x27-x42-x91,2*x14+x42+x91",
        "x67,x42+x47+x91,x35,2*x14-x47",
        "x67,x42+x47+x91,x35,2*x27+x47",
        "x91,x47,x42,x27,x14",
        "x91,x47,x42,x35,x27",
        "x91,x67,x42,x27,x14",
    ],
    "29": [
        "2*x58-x76,x40+x71,x38+2*x71,2*x18+x76,x12+x71",
        "x58,x38,x18,x12+x40",
        "x71,x40,x38,x18+x58,x12",
        "x76,x38,x18-x58,x12+x40",
        "x76,x58,x18,2*x12-x40+x71",
        "x76,x58,x38,x18",
        "x76,x71,x40,x38,x12",
        "x76,x71,x58,x40,x38",
    ],
    "30": [
        "2*x63+x65+x96,x36,x33-x96,2*x20+x65-x96",
        "2*x63+x65+x96,x60-x65,x36,2*x20+x65-x96",
        "2*x63+x65+x96,x60-x65,x36,x33-x96",
        "x60+x63,x36,x33+x63,x20,x63^2-x65*x96",
        "x96,x65,x60,x36,x33,x20",
        "x96,x65,x63,x60,x33,x20",
    ],
    "31": [
        "2*x63+x65+x96,x33-x96,2*x20+x65-x96,x8",
        "2*x63+x65+x96,x60-x65,2*x20+x65-x96,x8",
        "2*x63+x65+x96,x60-x65,x33-x96,x8",
        "x60+x63,x33+x63,x20,x8,x63^2-x65*x96",
        "x96,x65,x60,x33,x20,x8",
        "x96,x65,x63,x60,x33,x20",
    ],
    "32": [
        "x23-x41+4*x56,x15+x41-2*x56,x13+x41-2*x56,x10-x41+x56",
        "x23-x41,x15+x41+2*x56,x13+x41+2*x56,x10-x41-x56",
        "x23-x41,x15+x41-2*x56,x13+x41+2*x56,x10-x41+x56",
        "x26,x15+x41-2*x56,x13+x41-2*x56,x10-x41+x56",
        "x26,x23-x41,x13-x15,2*x10+x15-x41",
        "x26,x23-x41,x15+x41-2*x56,x10-x41+x56",
        "x56,x13+x23,x10-x23,x23^2+x15*x41",
        "x56,x41,x23,x15,x13",
    ],
    "33": [
        "x56,x23,x15,x13,x10",
        "x66,x15+x41-2*x56,x13+x41-2*x56,x10-x41+x56",
        "x66,x23-x41,x13-x15,2*x10+x15-x41",
        "x66,x23-x41,x15+x41-2*x56,x10-x41+x56",
        "x66,x56,x13+x23,x10-x23,x23^2+x15*x41",
        "x66,x56,x41,x23,x15,x13",
    ],
    "36": [
        "x61,x30,x28,x25,x17",
        "x78,2*x25+x30,x17-x30+x61",
        "x78,2*x28+x30,2*x25+x30",
        "x78,2*x28+x30,x17-x30+x61",
        "x78,x25-x28,x17+2*x28+x61",
    ],
    "37": [
        "x70,2*x27+x47,2*x14-x47",
        "x70,2*x27-x42-x91,2*x14+x42+x91",
        "x70,x42+x47+x91,2*x14-x47",
        "x70,x42+x47+x91,2*x27+x47",
        "x91,x47,x42,x27,x14",
    ],
    "38": [
        "x68,2*x27+x47,2*x14-x47",
        "x68,2*x27-x42-x91,2*x14+x42+x91",
        "x68,x42+x47+x91,2*x14-x47",
        "x68,x42+x47+x91,2*x27+x47",
        "x91,x47,x42,x27,x14",
    ],
    "39": [
        "x66,2*x27+x47,2*x14-x47",
        "x66,2*x27-x42-x91,2*x14+x42+x91",
        "x66,x42+x47+x91,2*x14-x47",
        "x66,x42+x47+x91,2*x27+x47",
        "x91,x47,x42,x27,x14",
    ],
    "40": [
        "x59,2*x27+x47,2*x14-x47",
        "x59,2*x27-x42-x91,2*x14+x42+x91",
        "x59,x42+x47+x91,2*x14-x47",
        "x59,x42+x47+x91,2*x27+x47",
        "x91,x47,x42,x27,x14",
    ],
    "41": [
        "2*x27+x47,2*x14-x47,x4",
        "2*x27-x42-x91,2*x14+x42+x91,x4",
        "x42+x47+x91,2*x14-x47,x4",
        "x42+x47+x91,2*x27+x47,x4",
        "x91,x47,x42,x27,x14",
    ],
    "42": ["x67,x35,2*x12-x40+x71", "x67,x38,x35", "x71,x40,x38,x12"],
    "43": ["x31,2*x12-x40+x71,x5", "x38,x31,x5", "x71,x40,x38,x12"],
    "44": [
        "2*x28+x30,2*x25+x30,2*x17+3*x30-4*x61",
        "3*x28-x30+3*x61,3*x25-x30+3*x61,3*x17+2*x30-3*x61",
        "5*x30-6*x61,5*x28+3*x61,5*x17-x61",
        "x28-2*x30+3*x61,2*x25+x30,x17-x30+x61",
        "x36,2*x25+x30,x17-x30+x61",
        "x36,2*x28+x30,2*x25+x30",
        "x36,2*x28+x30,x17-x30+x61",
        "x36,x25-x28,x17+2*x28+x61",
    ],
    "46": [
        "2*x25+x30,x17-x30+x61,x6",
        "2*x28+x30,2*x25+x30,2*x17-x30-4*x61",
        "2*x28+x30,2*x25+x30,x6",
        "2*x28+x30,x17-x30+x61,x6",
        "x25-x28,x17+2*x28+x61,x6",
        "x28+x30-3*x61,2*x25+x30,x17-x30+x61",
    ],
    "47": [
        "2*x25+x30,x17-x30+x61,x9",
        "2*x28+x30,2*x25+x30,x9",
        "2*x28+x30,x17-x30+x61,x9",
        "x25-x28,x17+2*x28+x61,x9",
        "x61,x30,x28,x25,x17",
    ],
    "48": [
        "2*x25+x30,x17-x30+x61,x7",
        "2*x28+x30,2*x25+x30,x7",
        "2*x28+x30,x17-x30+x61,x7",
        "x25-x28,x17+2*x28+x61,x7",
        "x30+2*x61,x25-x28,x17+2*x28+x61",
        "x30+2*x61,x28-x61,x25-x61",
    ],
    "49": [
        "x16-2*x24+x57,x11,x3-2*x57",
        "x21,x11,x3",
        "x21,x16-2*x24+x57,x11",
        "x21,x16-2*x24+x57,x3+2*x57",
        "x57,x3",
    ],
    "51": ["2*x69-x89-x107,x36", "x100,x36", "x107,x100,x89,x69"],
    "52": ["x67,x43+x73,x35", "x75,x67,x35", "x75,x73,x43"],
    "53": ["x43+x73,x31,x5", "x75,x31,x5", "x75,x73,x43"],
    "54": ["x70,2*x12-x40+x71", "x70,x38", "x71,x40,x38,x12"],
    "55": ["x68,2*x12-x40+x71", "x68,x38", "x71,x40,x38,x12"],
    "56": ["x32,2*x12-x40+x71", "x38,x32", "x71,x40,x38,x12"],
    "57": ["x66,2*x12-x40+x71", "x66,x38", "x71,x40,x38,x12"],
    "58": ["x59,2*x12-x40+x71", "x59,x38", "x71,x40,x38,x12"],
    "59": ["x16-x24-2*x57,x3", "x36,x16-2*x24+x57", "x36,x3"],
    "61": ["x22,x18+x58,x1", "x58,x18,x1", "x76,x22,x1", "x76,x58,x18"],
    "62": [
        "x16+x24+2*x57,x3",
        "x16-2*x24+x57,x3+3*x24+x57",
        "x26,x16-2*x24+x57",
        "x26,x3",
    ],
    "63": ["2*x24-x57,x16", "x16+2*x24-x57,x3", "x16-2*x24+x57,x8", "x8,x3"],
    "64": [
        "x16+x24-2*x57,x3",
        "x16-2*x24+x57,x3+3*x24-3*x57",
        "x16-2*x24+x57,x6",
        "x6,x3",
    ],
    "65": ["x46,x39", "x67,x35"],
    "66": ["x80+x98,x36", "x87,x36", "x98,x87,x80"],
    "67": ["x29,x18+x58", "x76,x29", "x76,x58,x18"],
    "68": ["x70,x43+x73", "x75,x70", "x75,x73,x43"],
    "69": ["x68,x43+x73", "x75,x68", "x75,x73,x43"],
    "70": ["x43+x73,x32", "x75,x32", "x75,x73,x43"],
    "71": ["x66,x43+x73", "x75,x66", "x75,x73,x43"],
    "72": ["x43+x73,x4", "x75,2*x43-x73", "x75,x4"],
    "73": ["x36,x18+x58", "x76,x36", "x76,x58,x18"],
    "74": ["x26,x18+x58", "x76,x26", "x76,x58,x18"],
    "75": ["3*x58-x76,3*x18+x76", "x18+x58,x6", "x76,2*x18-x58", "x76,x6"],
    "76": ["x18+x58,x7", "x58,x18", "x76,x18-x58", "x76,x7"],
    "77": ["x18+x58", "x76"],
    "79": ["2*x5*x21+x11*x31-x21*x31"],
    "82": ["0"],
    "83": ["x46,x39", "x66"],
    "84": ["x31,x5", "x72"],
    "85": ["x37", "x67,x35"],
    "86": ["x31,x5", "x37"],
    "87": ["0"],
    "88": ["x22,x1", "x78"],
    "89": ["x36", "x67,x35"],
    "90": ["x36", "x5"],
    "91": ["x6", "x67,x35"],
    "92": ["x21,x11", "x68"],
    "93": ["0"],
    "94": ["0"],
    "95": ["x21,x11", "x66"],
    "96": ["x21,x11", "x59"],
    "97": ["x11+x21", "x4"],
    "98": ["x31,x5", "x8"],
    "99": ["x1-x22", "x8"],
    "100": ["x31,x5", "x6"],
    "101": ["0"],
    "103": ["x5", "x7"],
    "104": ["0"],
    "106": ["0"],
    "107": ["x48", "x66"],
    "108": ["x68", "x72"],
    "109": ["x32", "x72"],
    "110": ["x66", "x72"],
    "111": ["x37", "x68"],
    "112": ["x37", "x66"],
    "113": ["x37", "x59"],
    "114": ["x29", "x9"],
    "115": ["0"],
    "116": ["0"],
    "117": ["x0", "x29"],
    "118": ["x26", "x78"],
    "119": ["0"],
    "120": ["0"],
    "121": ["0"],
    "122": ["x36", "x70"],
    "123": ["x36", "x68"],
    "124": ["0"],
    "125": ["x36", "x66"],
    "126": ["x36", "x4"],
    "127": ["x6", "x68"],
    "129": ["x32", "x6"],
    "130": ["x26", "x66"],
    "131": ["x26", "x59"],
    "132": ["x26", "x9"],
    "133": ["0"],
    "134": ["0"],
    "135": ["0"],
    "136": ["x66", "x8"],
    "137": ["0"],
    "139": ["0"],
    "140": ["0"],
    "141": ["x6", "x66"],
    "142": ["x59", "x6"],
    "143": ["0"],
    "144": ["0"],
    "145": ["0"],
    "147": ["0"],
    "149": ["0"],
    "150": ["0"],
    "152": ["0"],
    "153": ["0"],
}


def actions():
    result = []
    for g in T.normalizer(5):
        cols = T.action._columns(T.action.pullback_matrix(5, g))
        assert all(len(z) == 1 and abs(z[0][1]) == 1 for z in cols)
        result.append([int((z[0][0] + 1) * z[0][1]) for z in cols])
    assert len(result) == 8
    return result


def split(n, raw):
    q = [S.sympify(f.replace("^", "**")) for f in raw.split(",") if f != "0"]
    if n == 25 and "3*x38^2+x71^2" in raw:
        x38, x40, x71, x80, x87, x98, x12 = X = S.symbols("x38 x40 x71 x80 x87 x98 x12")
        ps = [
            [x87, x40 - x71, x12, 3 * x38 - v * x71, 2 * x80 + (1 + v) * x98]
            for v in [zeta, -zeta]
        ]
        for p in ps:
            G = S.groebner(p, *X, extension=zeta)
            assert all(G.reduce(f)[1] == 0 for f in q)
        t = S.Symbol("s")
        J = S.groebner(
            [t * f for f in ps[0]] + [(1 - t) * f for f in ps[1]], t, *X, extension=zeta
        )
        H = S.groebner(q, *X, extension=zeta)
        assert all(H.reduce(f)[1] == 0 for f in J if not f.has(t))
        return ps
    return [q]


def piece(I, p):
    X = [x[i] for i in I]
    lin = [f for f in p if S.total_degree(f, *X) == 1]
    other = [f for f in p if f not in lin]
    assert len(other) <= 1
    M = S.Matrix(lin).jacobian(X) if lin else S.zeros(0, len(I))
    if lin:
        assert M * S.Matrix(X) == S.Matrix(lin)
    ker = S.Matrix.hstack(*M.nullspace())
    support = sorted(set(W[i] for i, v in zip(I, ker.tolist()) if any(v)))
    rank = 0
    if other:
        H = S.hessian(other[0], X)
        assert S.expand((S.Matrix(X).T * H * S.Matrix(X))[0] - 2 * other[0]) == 0
        rank = (ker.T * H * ker).rank()
        assert rank >= 3
    return dict(dim=ker.cols - len(other), rank=rank, support=support)


def checkcover(n, I, ps):
    names = ",".join(str(x[i]) for i in I)
    eq = ",".join(str(f).replace("**", "^") for f in L.jacobi(I)) or "0"
    sing = [
        f"ring r{n}=0,({names}),dp;",
        f"ideal J=std(ideal({eq}));",
        "ideal K=1;",
        "ideal P;",
        "int i;",
    ]
    for raw in ps:
        sing.extend(
            [
                f"P=std(ideal({raw}));",
                'if(size(reduce(J,P))>0){"FAIL";}',
                "K=intersect(K,P);",
            ]
        )
    sing.extend(
        [
            "K=std(K);",
            'for(i=1;i<=size(K);i++){if(reduce(K[i]^4,J)!=0){"FAIL";}}',
            f'"DONE{n}.";',
        ]
    )
    return "\n".join(sing)


def classify(n, l, I, weyl, ps):
    rep = []
    pp = []
    for j, raw in enumerate(ps):
        for k, p in enumerate(split(n, raw)):
            d = piece(I, p)
            rep.append(dict(index=[j, k], **d))
            pp.append(p)
    X = [x[i] for i in I]
    kw = dict(extension=zeta) if n == 25 else dict(domain=S.QQ)
    bases = [S.groebner(p, *X, **kw) for p in pp]
    maps = []
    for g in weyl:
        seq = [g[i] for i in I]
        if sorted(abs(v) - 1 for v in seq) != I:
            continue
        sub = {x[i]: x[abs(v) - 1] * (1 if v > 0 else -1) for i, v in zip(I, seq)}
        perm = []
        for p in pp:
            q = [f.xreplace(sub) for f in p]
            js = [j for j, G in enumerate(bases) if all(not G.reduce(f)[1] for f in q)]
            assert len(js) == 1, (n, p, js)
            perm.append(js[0])
        assert sorted(perm) == list(range(len(pp)))
        maps.append(dict(transport=seq, permutation=perm))
    assert len(maps) * len(orbit(l)) == 8
    mixed = [j for j, d in enumerate(rep) if len(d["support"]) > 1]
    orbs = [sorted(set(m["permutation"][j] for m in maps)) for j in mixed]
    reps = [p for j, p in zip(mixed, orbs) if j == p[0]]
    assert sorted(sum(reps, [])) == mixed
    return dict(pieces=rep, weyl=maps, mixed=mixed, mixed_orbits=reps)


def verify():
    ls = lines()
    assert len(ls) == 156 and sum(len(orbit(l)) for l, I in ls) == 1090
    weyl = actions()
    result = []
    sing = []
    for n, (l, I) in enumerate(ls):
        row = dict(
            case=n, weights=l, indices=I, direction=direc(*l[:2]), size=len(orbit(l))
        )
        if L.orbit(row["direction"]) in [(1, 0, 0), (1, 1, 0), (1, 0, 1)]:
            assert str(n) not in IDEALS
        else:
            ps = IDEALS[str(n)]
            sing.append(checkcover(n, I, ps))
            row.update(ideals=ps, **classify(n, l, I, weyl, ps))
        result.append(row)
    assert len(IDEALS) == len(sing) == 129
    out = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(sing) + "\nquit;\n",
        capture_output=True,
        text=True,
        check=True,
    )
    log = out.stdout + out.stderr
    assert not any(
        t in log for t in ["FAIL", "?", "error", "ERROR", "halt"]
    ) and log.count("DONE") == len(sing), log[:1800]
    counts = {}
    for typ in ["all", "mixed", "orbits"]:
        A = Counter()
        for d in result:
            if "pieces" not in d:
                continue
            if typ == "all":
                indices = range(len(d["pieces"]))
            if typ == "mixed":
                indices = d["mixed"]
            if typ == "orbits":
                indices = [g[0] for g in d["mixed_orbits"]]
            for j in indices:
                p = d["pieces"][j]
                A[(p["dim"], p["rank"])] += 1
        counts[typ] = {str(k): v for k, v in sorted(A.items())}
    rows = [r for r in result if r.get("mixed")]
    counts.update(
        cases=len(rows),
        lines=sum(r["size"] for r in rows),
        directions=sorted(set(L.orbit(r["direction"]) for r in rows)),
    )
    print(counts)
    return dict(counts=counts, cases=result)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    doc = json.loads(json.dumps(verify()))
    if args.write:
        DEST.write_text(json.dumps(doc, indent=2) + "\n")
    else:
        assert json.loads(DEST.read_text()) == doc
    print("PASS: affine weight lines and all 129 non-root restrictions.")
