#!/usr/bin/env python3
"""Exhaust the quadratic-anchor stratum on plane 89 by transverse families."""

from argparse import ArgumentParser
from functools import lru_cache
import json
from pathlib import Path
import sympy as S
import flint
from verify_fivefold_plane_algebroid import (
    DEST as OLD,
    graphs,
    I,
    X,
    operators,
    equations,
)
from verify_fivefold_projective_planes import W

DEST = OLD.with_name("fivefold_plane_quadratic.json")
s, t, v = S.symbols("s t v")
SECTIONS = {
    "0.1": {24: t, 40: 1, 57: 0, 71: 0},
    "0.4": {16: t, 41: 1, 57: 0, 71: 0},
    "2.0": {56: 1, 57: 0, 71: 0},
    "6.10": {56: 1, 57: 1},
    "6.13": {4: t, 57: 1, 71: 1},
    "7.8": {23: 1, 71: 1, 4: t},
    "7.11": {57: 1, 71: 1},
    "10.5": {16: 0, 2: -1, 57: 1},
    "12.0": {12: 1, 15: 3, 57: 5},
    "12.2": {12: t, 15: 1, 16: 0, 4: 1},
}

LINES = {
    "0.1": {
        2: "2*t**2",
        11: "16*t/3",
        12: "4/3",
        13: "t",
        15: "-t",
        16: "8*t/3",
        22: "-8*t/3",
        23: "t",
        24: "-8*t/3",
        36: "-2*t",
        40: "-4/3",
        41: "-t",
        59: "-t",
        72: "1",
        75: "-8/3",
        76: "-4/3",
        78: "1",
    },
    "0.4": {18: "t", 43: "1", 78: "1"},
    "2.0": {
        1: "-2",
        15: "2",
        16: "2",
        21: "2",
        40: "2",
        41: "2",
        56: "-1",
        57: "-1",
        58: "-1",
        71: "1",
        73: "-1",
        75: "-1",
        76: "-1",
        78: "1",
    },
    "7.8": {
        1: "t*(4*t*v - 4*t - v - 3)/4",
        2: "-4*t**3 - 5*t**2*v/4 - 53*t**2/4 - 9*t*v/8 - 43*t/8 + v/8 - 1/8",
        3: "4*t**2 + 3*t*v/4 + 15*t/4 - v/8 + 1/8",
        4: "-t*(t*v - t + v + 1)/2",
        11: "-8*t**2 - t*v/4 - 23*t/4 + v/4 - 1/4",
        12: "t/2 + v/8 - 1/8",
        13: "t*(v - 1)/4",
        15: "-(5*t + 1)*(v - 1)/4",
        16: "t*(v + 3)/4",
        21: "-t*(16*t + v + 3)/4",
        22: "-t**2/2 - 9*t*v/8 + 5*t/8 - v/8 + 1/8",
        23: "3*t*v/4 - 5*t/4 + v/8 - 1/8",
        24: "t*(v - 1)/4",
        36: "(5*t + 1)*(v + 1)/2",
        37: "-v/2 - 1/2",
        38: "t",
        40: "-7*t/2 - 5*v/8 - 11/8",
        41: "-(2*t + 1)*(v + 3)/4",
        43: "v/4 + 3/4",
        56: "-t*(v + 3)/4",
        57: "-t*(4*t - v + 1)/4",
        58: "-t",
        59: "t*(v - 1)/2",
        71: "-t/2 + 3*v/8 + 5/8",
        72: "-1",
        75: "-v/2 - 3/2",
        76: "-3*t - 1",
        78: "1",
    },
    "7.11": {
        18: "-1/4",
        57: "-1/2",
        58: "-3/4",
        71: "-1/2",
        72: "-1/2",
        76: "1/2",
        78: "1",
    },
    "10.5": {
        1: "-1",
        2: "-3",
        3: "-1",
        11: "-1",
        12: "1",
        15: "-2",
        16: "2",
        21: "1",
        22: "3",
        23: "1",
        24: "2",
        36: "-1",
        37: "-1",
        56: "1",
        57: "3",
        59: "-1",
        71: "-1",
        73: "1",
        76: "2",
    },
    "12.0": {
        1: "-13/12",
        2: "-39/2",
        4: "13/2",
        11: "7/4",
        12: "-13/12",
        13: "-5",
        15: "7/4",
        16: "-26/3",
        18: "47/12",
        21: "-4",
        22: "281/12",
        23: "5",
        24: "-6",
        36: "-3",
        37: "-1",
        40: "-3",
        41: "-13",
        43: "-1",
        56: "4",
        57: "-281/12",
        58: "-5",
        59: "6",
        71: "3",
        72: "1",
        75: "3",
        76: "13",
        78: "1",
    },
    "12.2": {56: "t", 57: "1", 59: "-1", 72: "t", 75: "1", 78: "1"},
}
FAMILY = {
    18: (9 * s - 4)
    * (9 * s + 4)
    * (45 * s + 4)
    * (729 * s**3 * t**2 + 324 * s**2 + 144 * s + 16)
    / 3072,
    43: 81
    * s**2
    * t
    * (9 * s - 4)
    * (45 * s + 4)
    * (729 * s**3 * t**2 + 324 * s**2 + 144 * s + 16)
    / 1024,
    58: -(9 * s - 4)
    * (27 * s + 4)
    * (45 * s + 4)
    * (729 * s**3 * t**2 + 324 * s**2 + 144 * s + 16)
    / 3072,
    72: 3
    * s
    * (9 * s - 4) ** 2
    * (45 * s + 4)
    * (729 * s**3 * t**2 + 324 * s**2 + 144 * s + 16)
    / 1024,
    73: 27
    * s**2
    * t
    * (9 * s - 4)
    * (45 * s + 4)
    * (729 * s**3 * t**2 + 324 * s**2 + 144 * s + 16)
    / 512,
    76: -(9 * s - 4)
    * (45 * s + 4)
    * (729 * s**3 * t**2 + 324 * s**2 + 144 * s + 16)
    / 384,
    78: -s
    * (9 * s - 4)
    * (45 * s + 4)
    * (729 * s**3 * t**2 + 324 * s**2 + 144 * s + 16)
    / 256,
    56: 9
    * s
    * t
    * (9 * s - 4)
    * (45 * s + 4)
    * (45 * s + 8)
    * (729 * s**3 * t**2 + 324 * s**2 + 144 * s + 16)
    / 2048,
    57: -(9 * s - 4)
    * (9 * s + 4)
    * (45 * s + 4)
    * (729 * s**3 * t**2 + 324 * s**2 + 144 * s + 16)
    / 1024,
    71: (9 * s - 4)
    * (45 * s + 4)
    * (2187 * s**3 * t**2 + 81 * s**2 - 16)
    * (729 * s**3 * t**2 + 324 * s**2 + 144 * s + 16)
    / 4096,
    1: 27
    * s
    * t
    * (45 * s + 4)
    * (45 * s + 8)
    * (
        45927 * s**4 * t**2
        + 26244 * s**3 * t**2
        + 5832 * s**3
        + 2592 * s**2 * t**2
        - 864 * s
        - 128
    )
    / 8192,
    2: -3
    * (45 * s + 4)
    * (
        885735 * s**5 * t**2
        + 1345005 * s**4 * t**2
        + 492804 * s**3 * t**2
        + 23328 * s**3
        + 62208 * s**2 * t**2
        + 2304 * s * t**2
        - 3456 * s
        - 512
    )
    / 2048,
    3: -9
    * s
    * (45 * s + 4)
    * (
        150903 * s**4 * t**2
        + 72900 * s**3 * t**2
        + 23328 * s**3
        + 7776 * s**2 * t**2
        - 3456 * s
        - 512
    )
    / 4096,
    4: t * (9 * s + 2) ** 2 * (9 * s + 8) * (45 * s + 4) ** 2 / 512,
    11: -3
    * (45 * s + 4)
    * (
        23914845 * s**7 * t**4
        + 5314410 * s**6 * t**4
        + 5314410 * s**6 * t**2
        + 531441 * s**5 * t**2
        - 656100 * s**4 * t**2
        + 52488 * s**4
        - 233280 * s**3 * t**2
        - 23328 * s**3
        - 20736 * s**2 * t**2
        - 7776 * s**2
        + 2304 * s
        + 512
    )
    / 2048,
    12: (45 * s + 4)
    * (
        33480783 * s**7 * t**4
        - 2125764 * s**6 * t**4
        + 6377292 * s**6 * t**2
        - 1889568 * s**5 * t**2
        - 236196 * s**5
        - 209952 * s**4 * t**2
        - 93312 * s**3 * t**2
        + 81648 * s**3
        + 5184 * s**2
        - 6912 * s
        - 1024
    )
    / 4096,
    13: -81
    * s**2
    * t
    * (45 * s + 4)
    * (
        45927 * s**4 * t**2
        + 26244 * s**3 * t**2
        + 5832 * s**3
        + 2592 * s**2 * t**2
        - 864 * s
        - 128
    )
    / 2048,
    15: -6561
    * s**3
    * t
    * (9 * s + 2)
    * (45 * s + 4)
    * (54 * s**2 * t**2 + 9 * s - 4)
    / 1024,
    16: 9
    * s
    * (45 * s + 4)
    * (
        72171 * s**4 * t**2
        + 75816 * s**3 * t**2
        + 2916 * s**3
        + 19440 * s**2 * t**2
        + 1152 * s * t**2
        - 432 * s
        - 64
    )
    / 1024,
    21: -3
    * (
        6500054871 * s**8 * t**4
        + 1607077584 * s**7 * t**4
        + 1712302902 * s**7 * t**2
        + 127545840 * s**6 * t**4
        + 223205220 * s**6 * t**2
        + 8503056 * s**6
        + 7558272 * s**5 * t**4
        - 233361648 * s**5 * t**2
        - 5668704 * s**5
        - 73483200 * s**4 * t**2
        - 1259712 * s**4
        - 7278336 * s**3 * t**2
        + 1026432 * s**3
        - 165888 * s**2 * t**2
        + 124416 * s**2
        - 55296 * s
        - 8192
    )
    / 8192,
    22: 3
    * t
    * (9 * s + 8)
    * (45 * s + 4)
    * (
        531441 * s**5 * t**2
        + 111537 * s**4 * t**2
        + 39366 * s**4
        + 2916 * s**3 * t**2
        - 1458 * s**3
        - 4860 * s**2
        - 864 * s
        - 64
    )
    / 2048,
    23: 9
    * s
    * t
    * (45 * s + 4)
    * (
        1121931 * s**5 * t**2
        + 26244 * s**4 * t**2
        + 301806 * s**4
        - 23328 * s**3 * t**2
        - 2916 * s**3
        - 38880 * s**2
        - 7488 * s
        - 512
    )
    / 4096,
    24: -81 * s**2 * t**2 * (9 * s + 2) * (9 * s + 8) * (45 * s + 4) ** 2 / 1024,
    36: -27
    * s
    * t
    * (
        1506635235 * s**8 * t**4
        - 95659380 * s**7 * t**4
        + 454382055 * s**7 * t**2
        - 20194758 * s**6 * t**2
        + 10628820 * s**6
        - 56687040 * s**5 * t**2
        + 1653372 * s**5
        - 10287648 * s**4 * t**2
        - 4461480 * s**4
        - 186624 * s**3 * t**2
        - 349920 * s**3
        + 321408 * s**2
        + 59904 * s
        + 4096
    )
    / 4096,
    37: 81
    * s**2
    * t
    * (
        66961566 * s**7 * t**4
        - 4251528 * s**6 * t**4
        - 1594323 * s**6 * t**2
        + 4251528 * s**5 * t**2
        - 5078214 * s**5
        - 944784 * s**4 * t**2
        + 2073276 * s**4
        - 279936 * s**3 * t**2
        + 781488 * s**3
        - 160704 * s**2
        - 57600 * s
        - 4096
    )
    / 4096,
    38: -(
        1162261467 * s**8 * t**4
        + 114791256 * s**7 * t**4
        + 267846264 * s**7 * t**2
        + 25509168 * s**6 * t**4
        - 17006112 * s**6 * t**2
        - 4251528 * s**6
        - 39680928 * s**5 * t**2
        + 2834352 * s**5
        - 3359232 * s**4 * t**2
        + 629856 * s**4
        + 373248 * s**3 * t**2
        - 513216 * s**3
        - 62208 * s**2
        + 27648 * s
        + 4096
    )
    / 2048,
    40: -(45 * s + 4)
    * (
        52612659 * s**7 * t**4
        + 2125764 * s**6 * t**4
        + 6908733 * s**6 * t**2
        - 3542940 * s**5 * t**2
        - 236196 * s**5
        + 209952 * s**4
        + 93312 * s**3 * t**2
        - 11664 * s**3
        - 25920 * s**2
        + 2304 * s
        + 1024
    )
    / 4096,
    41: 6561 * s**4 * t**3 * (9 * s + 8) * (45 * s + 4) ** 2 / 1024,
}


def vec(g):
    return S.Matrix([S.sympify(g.get(i, 0)) for i in I])


def cent(z):
    return S.Matrix.hstack(*(operators()[j] * z for j in (3, 4, 5, 9, 10, 13, 14)))


def density(g):
    z = vec(g)
    free = [i for i in I if g.get(i) == X[i]]
    D = z.jacobian([X[i] for i in free])
    C = cent(z)
    return (
        len(free)
        + (C - D * C[[I.index(i) for i in free], :]).applyfunc(S.cancel).to_DM().rank()
    )


def check(q):
    ctx = flint.fmpq_mpoly_ctx.get(("s", "t", "v"))
    z = [
        ctx.from_dict({u: flint.fmpq(str(a)) for u, a in S.Poly(f, s, t, v).terms()})
        for f in q
    ]
    for f in equations():
        h = ctx.constant(0)
        for powers, a in S.Poly(f, *[X[i] for i in I]).terms():
            i, j = [i for i, p in enumerate(powers) for _ in range(p)]
            h += flint.fmpq(str(a)) * z[i] * z[j]
        assert not h, (f, h)


def arc(k, z):
    if k == "6.13":
        return vec(FAMILY)
    if k == "6.10":
        d = (4 * s + 1) * (8 * s + 1)
        h = {
            18: -(4 * s + 1) / 2,
            43: 4 * s * (4 * s + 1) / (3 * (8 * s + 1)),
            58: (8 * s + 1) / 2,
            71: -4 * s * (8 * s + 3) / (9 * d),
            72: -8 * s**2 / (9 * d),
            73: -2 * s * (16 * s + 1) / (3 * (8 * s + 1)),
            78: s,
            56: 1,
            57: 1,
            76: S.Rational(1, 2),
        }
        return (d * vec(h)).applyfunc(S.cancel)
    return z + s * vec(LINES[k])


def symmetries(gs):
    def exp(i, a):
        B = operators()[i]
        assert not any(B**6)
        return sum([(B * a) ** m / S.factorial(m) for m in range(6)], S.zeros(len(I)))

    D = S.diag(*[S.S.NegativeOne ** W[i][1] for i in I])
    U = exp(10, 1)
    out = {}
    for A, pairs in [
        (-D * U * exp(13, -1) * U, [("5.0", "1.1"), ("5.4", "1.4"), ("4.0", "3.0")]),
        (-U * D, [("0.1", "5.0"), ("0.4", "5.4"), ("2.0", "4.0")]),
    ]:
        assert A * A == S.eye(len(I))
        for i, j in pairs:
            for k, l in [(i, j), (j, i)]:
                w = A * vec(gs[k])
                assert not any(
                    (
                        vec(gs[l]).xreplace(dict(zip([X[i] for i in I], w))) - w
                    ).applyfunc(S.expand)
                ), (i, j)
            out[j] = i
    return out


def compute():
    gs = graphs()
    out = symmetries(gs)
    old = json.loads(OLD.read_text())["records"]
    assert set(SECTIONS) | set(out) == {
        k for k, r in old.items() if r["status"] == "candidate"
    }
    for k in ["7.7", "7.2", "10.8", "6.2"]:
        g = gs[k]
        assert cent(vec(g)).to_DM().rank() == 7, k
    for k, sec in SECTIONS.items():
        print(k, flush=True)
        g = gs[k]
        z = vec(g).xreplace({X[i]: S.sympify(x) for i, x in sec.items()})
        assert z.free_symbols <= {t}
        rank = density(g)
        assert rank == cent(z).row_join(z.diff(t)).subs(t, 3).rank(), (
            k,
            rank,
            cent(z).row_join(z.diff(t)).subs(t, 3).rank(),
        )
        w = arc(k, z)
        assert not any((w.subs(s, 0) - z).applyfunc(S.expand)), (k, w.subs(s, 0) - z)
        if k == "7.8":
            w = w.subs(t, (1 - v**2) / 8)
        check(w)
        y = dict(zip(I, w))
        if k == "10.5":
            a, b, c, d = y[59], y[58] + y[76], y[73] + y[75], y[72]
            f = S.factor(
                b * b * c * c
                - 4 * a * c**3
                - 4 * b**3 * d
                + 18 * a * b * c * d
                - 27 * a * a * d * d
            )
        else:
            f = y[78]
        assert f and not f.subs(s, 0)
        out[k] = dict(
            rank=rank, section={i: str(q) for i, q in sec.items()}, escape=str(f)
        )
    return out


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--certificate", type=Path, default=DEST)
    a = cli.parse_args()
    assert __debug__
    body = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if a.write:
        a.certificate.write_text(body)
    assert a.certificate.read_text() == body
    print("PASS plane 89, quadratic anchors")
