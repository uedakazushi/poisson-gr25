#!/usr/bin/env python3
"""Match the regular-plane 14-dimensional orbits to earlier open orbits."""
from argparse import ArgumentParser
import json

import flint
import sympy as S

import verify_fivefold_plane_regular as P
import verify_fivefold_jump_smooth as J
import verify_fivefold_jump_double as D
import verify_fivefold_b_local as B
from verify_fivefold_nonvertical_e5 import A, t
from verify_fivefold_projective_lines import W
from verify_intrinsic_orbit_test import normalizer

DEST = P.CERTIFICATE.with_name("fivefold_plane_comparison.json")
MATCH = {
    "J11": (23, 7), "J13": (23, 8), "J2": (33, 10), "Z6": (36, 9),
    "J3": (37, 16), "E2": (38, 13), "B4": (39, 7), "J8": (39, 8),
    "J1": (39, 15),
}
WITNESSES = {"J8": 1, "B4": 3, "Z6": 4, "E2": 4}


def clean(p):
    return {i: S.Rational(str(v)) for i, v in p.items() if v}


def source():
    z = {"J"+str(i): J.point(str(i)) for i in range(1, 10)}
    for name, j, slope, *_ in D.CASES[:-1]:
        z[name] = D.row(j, slope) | D.EXTRA[name]
    for name, slope, ii in [("J13", "-5/3", 26), ("J14", "-5/3", 72), ("J15", "-1/9", 9)]:
        z[name] = D.row(17, slope) | {ii: 1}
    for key, ss in [(-64, ["B1", "B2"]), ("-128/7", ["B3"]),
                    ("-144/11", ["B4"]), ("-48/7", ["B5"]), (-8, ["E2"])]:
        slope = S.Rational(key)
        for name, extra in zip(ss, B.EXTRA[slope], strict=True):
            z[name] = {k: S.sympify(v).subs(t, slope) for k, v in B.B.items()} | extra
    z["E4"] = J.point("E4")
    z["q3"] = J.point("q3")
    raw = {k: S.sympify(v).subs(t, -24) for k, v in B.B.items()}
    raw.update({120: 1, 49: "7/2", 36: "147/50", 81: "7/5", 44: "7/10",
                74: "7/5", 92: "-14/5", 114: "21/100", 37: "147/200"})
    z["B6"] = A.pullback(5, S.eye(5)+S.Rational(7, 25)*J.e(4, 1), clean(raw))
    return {name: clean(p) for name, p in z.items()}


def plane(p):
    mat = S.Matrix([W[i] for i in p])
    assert mat.rank() == 3
    x, = S.linsolve((mat, -S.ones(len(p), 1)))
    a, b, c = x
    return tuple(x), (max(abs(a), abs(b)), min(abs(a), abs(b)), c)


def diagonal(left, right):
    keys = sorted(left)
    assert set(left) == set(right)
    H = flint.fmpz_mat([list(map(int, W[i])) for i in keys])
    C, U = H.hnf(transform=True)
    assert abs(U.det()) == 1 and C == U*H and C.rank() == 3
    rels = [[int(v) for v in col] for col in U.tolist()[3:]]
    assert all(not any(row) for row in C.tolist()[3:])
    ratios = [right[i]/left[i] for i in keys]
    assert all(S.prod(x**n for x, n in zip(ratios, rel)) == 1 for rel in rels)
    return dict(keys=keys, ratios=list(map(str, ratios)), relations=rels)


def compute():
    points = {}
    planes = P.planes()
    for key, graph, info in P.graphs():
        if not info.startswith("M"):
            continue
        p = P.section(graph)
        if any(v.free_symbols for v in p.values()):
            continue
        if P.U.rank(p, {})[0] != 14:
            continue
        points[key] = clean(p)
        a, b, c, m = planes[key[0]][1]
        assert plane(p)[0] == tuple(-S.Rational(x, m) for x in [a, b, c])
    assert len(points) == 22 and set(MATCH.values()) <= set(points)
    actions = list(normalizer(5))
    data = {}
    for name, p in source().items():
        Y, (a, b, c) = plane(p)
        regular = a > b > 0 and abs(c) not in (a, b)
        assert regular == (name in MATCH), (name, Y)
        report = dict(Y=list(map(str, Y)), regular=bool(regular))
        if regular:
            key = MATCH[name]
            g = actions[WITNESSES.get(name, 0)]
            x = A.pullback(5, g, p)
            report.update(key=list(key), frame=[[int(v) for v in row] for row in g.tolist()],
                          **diagonal(x, points[key]))
        data[name] = report
    return dict(earlier=data, new=[list(k) for k in sorted(set(points)-set(MATCH.values()))])


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        DEST.write_text(json.dumps(result, indent=2)+"\n")
    else:
        assert json.loads(DEST.read_text()) == result
    print("PASS: nine earlier orbits and thirteen new 14-dimensional components.")
