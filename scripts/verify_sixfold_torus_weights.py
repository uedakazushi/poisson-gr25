#!/usr/bin/env python3
"""Saturated character flats for stabilizers of bivectors on Gr(2,5)."""

from argparse import ArgumentParser
from pathlib import Path
import json
from itertools import combinations, permutations
from math import gcd


def normalize(v):
    g = gcd(*v)
    if not g:
        return tuple(v)
    if next(x for x in v if x) < 0:
        g = -g
    return tuple(x // g for x in v)


def prod(x, y):
    return normalize([x[i] * y[j] - x[j] * y[i] for i, j in combinations(range(5), 2)])


def perm(x, p):
    return normalize([x[i] for i in p])


types = [(1, -1, 0, 0, 0), (2, -1, -1, 0, 0), (1, 1, -1, -1, 0)]
S = {normalize(v): k for k, t in enumerate(types) for v in permutations(t)}
planes = {}
for a, b in combinations(S, 2):
    planes.setdefault(prod(a, b), set()).update([a, b])
assert len(S) == 55 and len(planes) == 670
rows = []
rest = dict(planes)
for k, P in sorted(planes.items()):
    if k not in rest:
        continue
    a, b = sorted(P, key=lambda v: (S[v], v))[:2]
    orb = {prod(perm(a, p), perm(b, p)) for p in permutations(range(5))}
    for r in orb:
        rest.pop(r)
    c = tuple(sum(S[v] == i for v in P) for i in range(3))
    dim = 12 + sum(m * n for m, n in zip((12, 2, 4), c))

    rows.append(
        dict(
            index=len(rows) + 1,
            first=a,
            second=b,
            plucker=k,
            size=len(orb),
            counts=c,
            dimension=dim,
            weights=sorted(P),
        )
    )
assert not rest and len(rows) == 14


def axis(a, b, c):
    m = []
    for i in range(4):
        j, k, l = [s for s in range(4) if s != i]
        m.append(
            (-1) ** i
            * (
                a[j] * (b[k] * c[l] - b[l] * c[k])
                + a[k] * (b[l] * c[j] - b[j] * c[l])
                + a[l] * (b[j] * c[k] - b[k] * c[j])
            )
        )
    return normalize(m + [0])


def canon(v):
    q = sorted(v)
    return min(tuple(x - q[0] for x in q), tuple(q[-1] - x for x in q[::-1]))


U = {canon(axis(a, b, c)) for a, b, c in combinations(S, 3)} - {(0, 0, 0, 0, 0)}
lines = []
for w in sorted(U):
    P = [v for v in S if not sum(a * b for a, b in zip(v, w))]
    c = tuple(sum(S[v] == i for v in P) for i in range(3))

    assert any(canon(axis(*t)) == w for t in combinations(P, 3))
    lines.append(
        dict(
            axis=w,
            counts=c,
            dimension=12 + sum(m * n for m, n in zip((12, 2, 4), c)),
            weights=sorted(P),
        )
    )
assert len(lines) == 23 and sum(not r["counts"][0] for r in lines) == 11
if __name__ == "__main__":
    dest = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_torus_weights.json"
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = json.dumps(dict(planes=rows, lines=lines), sort_keys=True, indent=2) + chr(10)
    if parser.parse_args().write:
        dest.write_text(data)
    assert dest.read_text() == data
    print("14 rank-two and 23 rank-one torus types verified.")
