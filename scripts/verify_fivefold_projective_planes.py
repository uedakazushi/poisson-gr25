#!/usr/bin/env python3
"""Eliminate projective torus supports by exact Jacobi and action columns."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from verify_fivefold_projective_lines import lines
from verify_fivefold_torus_exhaustion import W, primitive, B
from verify_intrinsic_orbit_action import lie_actions
from verify_mixed_pj_seventh_local import Span

CERTIFICATE = Path(__file__).resolve().parents[1] / "certificates/fivefold_projective_planes.json"


def dot(n, w):
    return sum(a * b for a, b in zip(n, w))


def diff(x, y):
    return tuple(a - b for a, b in zip(x, y))


def normal(a, b, c):
    u, v, w = diff(b, a)
    x, y, z = diff(c, a)
    return primitive((v * z - w * y, w * x - u * z, u * y - v * x))


def planes():
    result = set()
    for a, b, c in combinations(sorted(set(W)), 3):
        n = normal(a, b, c)
        m = dot(n, a)
        if not m:  # Includes collinear triples.
            continue
        i, j = sorted((abs(n[0]), abs(n[1])), reverse=True)
        result.add((i, j, n[2] if m > 0 else -n[2], abs(m)))
    return sorted(result)


@lru_cache(None)
def compatible(i, j):
    return not B.pair(min(i, j), max(i, j))


@lru_cache(None)
def action():
    data = defaultdict(set)
    matrices = lie_actions(5)
    assert len(matrices) == 15
    for k, g in enumerate(matrices):
        for i, j in g.todok():
            data[i, j].add(k)
    return data


def extension(indices):
    """Return a set of transverse Euler targets with too few Lie columns."""
    targets = [
        j for j in range(len(W))
        if j not in indices and compatible(j, j)
        and all(compatible(i, j) for i in indices)
    ]
    links = {
        j: sorted(set().union(*(action()[j, i] for i in indices)))
        for j in targets
    }
    owners = {}

    def match(j, seen):
        for k in links[j]:
            if k in seen:
                continue
            seen.add(k)
            if k not in owners or match(owners[k], seen):
                owners[k] = j
                return True
        return False

    for j in sorted(targets, key=lambda t: len(links[t])):
        seen = set()
        if not match(j, seen):
            witness = sorted({j} | {owners[k] for k in seen})
            assert len(set().union(*(links[t] for t in witness))) < len(witness)
            return witness
    return []


def forced_products(indices):
    """A column absent in every kernel vector forces a vanishing product."""
    linear = Span()
    pairs = list(combinations_with_replacement(indices, 2))
    for k, (i, j) in enumerate(pairs):
        linear.add(B.pair(i, j), k)
    assert len(linear) + len(linear.relations) == len(pairs)
    dependent = set().union(*linear.relations)
    return [p for k, p in enumerate(pairs) if k not in dependent]


def spans_plane(indices):
    weights = sorted({W[i] for i in indices})
    if len(weights) < 3:
        return False
    a, b, *others = weights
    return any(any(normal(a, b, c)) for c in others)


@lru_cache(None)
def tree(indices):
    if not spans_plane(indices):
        return "L"
    witness = extension(indices)
    if witness:
        return ["E", witness]
    pairs = forced_products(indices)
    if not pairs:
        return "U"
    counts = Counter(i for p in pairs for i in p)
    i, j = max(pairs, key=lambda p: (p[0] == p[1], counts[p[0]] + counts[p[1]]))
    children = [tree(tuple(i for i in indices if i != t)) for t in sorted({i, j})]
    return ["S", i, j, *children]


def excluded(node):
    return node != "U" and (node[0] != "S" or all(excluded(x) for x in node[3:]))


def compute():
    assert len(W) == 126 and len(set(W)) == 55
    rows = lines()
    binary = {}
    for j in (0, 1, 2, 4, 13, 15, 45, 50, 60, 80):
        weights, indices = rows[j]
        binary[str(j)] = extension(indices)
        if j in (0, 2):
            assert all(r == 0 and (a + b if j == 0 else a) == (2 if j == 0 else 1)
                       for a, b, r in weights)
    assert binary == {"0": [], "1": [103], "2": [], "4": [26, 32], "13": [48],
                      "15": [78], "45": [0], "50": [9], "60": [0], "80": [0]}
    records = []
    for i, j, k, m in planes():
        indices = tuple(t for t, w in enumerate(W) if dot((i, j, k), w) == m)
        assert spans_plane(indices)
        proof = tree(indices)
        records.append(dict(plane=[i, j, k, m], indices=indices,
                            excluded=excluded(proof), tree=proof))
    counts = Counter((r["tree"][0], r["excluded"]) for r in records)
    assert counts == {("E", True): 220, ("S", True): 281,
                      ("S", False): 30, ("U", False): 61}
    return dict(binary=binary, remaining=[r["plane"] for r in records if not r["excluded"]],
                planes=records)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    obj = compute()
    encoded = json.dumps(obj, separators=(",", ":")).replace('},{"plane"', '},\n{"plane"') + "\n"
    if args.write:
        CERTIFICATE.write_text(encoded)
    assert CERTIFICATE.read_text() == encoded
    print("Verified 8 of 10 binary lines and 501 of 592 affine planes excluded.")
