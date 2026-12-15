#!/usr/bin/env python3
"""Exact numerical checks for thm:low-five and cor:low-repeat-two.

This enumerates numerical types. Existence, and especially the exceptional
unstable double blocks, are proved in the manuscript.
"""
import argparse
from itertools import combinations, combinations_with_replacement
import json
from math import gcd
from pathlib import Path

DEST = Path(__file__).resolve().parents[1] / "certificates/sixfold_elliptic_leaves.json"


def strata(N, k, d):
    """Yield all admissible Harder--Narasimhan types, in slope order."""
    assert 2 <= k <= N - 2 and gcd(N, d) == 1

    def rec(rank, degree, upper):
        if rank == 0:
            if degree == 0:
                yield ()
            return
        if not (d * rank < N * degree and degree * upper[0] < rank * upper[1]):
            return
        for a in range(1, rank + 1):
            for e in range(d * a // N + 1, (upper[1] * a - 1) // upper[0] + 1):
                # A proper initial block must have above-average slope.
                if a < rank and e * rank <= degree * a:
                    continue
                for rest in rec(rank - a, degree - e, (a, e)):
                    yield ((a, e),) + rest

    for seq in rec(N, d + k, (N, d + N)):
        c = sum(b * e - a * f for (a, e), (b, f) in combinations(seq, 2))
        t = [gcd(a, e) for a, e in seq]
        dim = k * (N - k) - c
        rank = dim + 1 - sum(t)
        assert rank >= 0 and rank % 2 == 0
        yield dict(hn=seq, dimension=dim, lengths=t, regular_rank=rank)


def partitions(g, bound):
    if g == 0:
        yield ()
    for part in range(1, min(g, bound) + 1):
        for tail in partitions(g - part, part):
            yield (part,) + tail


def test_two_planes(blocks, n):
    """Closed inequality for an unordered list of Jordan partitions."""
    eps = any(len(p) >= n and (len(p) == n or p[n-1] > p[n]) for p in blocks)
    g = sum(map(sum, blocks))
    assert g % 2
    return (all(len(p) <= 2 * n for p in blocks)
            and 2 * (sum(sum(p[n:]) for p in blocks) + eps) < g)


def check():
    result = {}
    for d in range(1, 5):
        rows = sorted(strata(5, 2, d), key=lambda z: -z["dimension"])
        assert [z["dimension"] for z in rows] == {
            1: [6, 5, 4, 2], 2: [6, 5, 4, 3], 3: [6, 1], 4: [6, 5, 4, 3]
        }[d]
        assert [z["regular_rank"] for z in rows] == ([2, 0] if d == 3 else [6, 4, 2, 0])
        result[str(5-d)] = rows

    # g=5, n=1. Count each unordered block pattern exactly once.
    labels = [p for j in range(1, 6) for p in partitions(j, j)]
    patterns = []
    for count in range(1, 6):
        for blocks in combinations_with_replacement(labels, count):
            if sum(map(sum, blocks)) != 5:
                continue
            h = sum(min(v, w) for p in blocks for v in p for w in p)
            ok = test_two_planes(blocks, 1)
            assert ok == (h <= 7)
            patterns.append(dict(blocks=blocks, end_dimension=h, occurs=ok))
    return dict(by_q=result, semistable_q2=patterns)


if __name__ == "__main__":
    assert __debug__
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = check()
    output = json.dumps(data, indent=2) + "\n"
    if args.write:
        DEST.write_text(output)
    assert DEST.read_text() == output
    print("Verified 14 slope types and", len(data["semistable_q2"]), "semistable block patterns.")
