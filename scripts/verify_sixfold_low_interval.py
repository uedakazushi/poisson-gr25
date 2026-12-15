"""Cyclic-support sieve for Gr(2,N), arbitrary N, arbitrary base rank.

A minimal monomial of degree <= LIMIT has support in a cyclic interval I
of k <= 2*LIMIT vertices. In the case N > k+4 test N = k+4, with one
unused row, and use restriction as in the proof. Arithmetic is exact.
"""
import json
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from verify_sixfold_cyclic_two import (
    ray_data, dot, append_pivot, monoid_weights, test, bracket, field, project, derivative,
)

LIMIT = 8
TARGET = Path(__file__).resolve().parents[1] / 'certificates/sixfold_low_interval.json'


def rank(rows):
    pivots = []
    for row in rows:
        pivots = append_pivot(pivots, row) or pivots
    return len(pivots)


def candidates(n, k, data, neighbors, o, stats, limit=LIMIT):
    tags, x, h, e = data
    unrestricted = limit is None
    if unrestricted:
        limit = len(tags) + 1  # strict upper bound on the support size
    interval = set(range(k))

    def visible(J):
        active = {e[i][0] for i in J}
        while active:
            kept = {e[i][0] for i in J if o[i] <= active}
            if kept == active:
                return False
            active = kept
        return True

    # Rotate so that 0 and k-1 are both active. A missing vertex of I
    # must be a D or E centre, hence isolated between active vertices.
    def gap_sets(a, left):
        if a >= k-1:
            if left <= 0:
                yield set()
        elif 2*left <= k-a:
            for g in gap_sets(a+2, left-1):
                yield {a} | g
            yield from gap_sets(a+1, left)

    for gaps in gap_sets(1, k-limit):
        active = interval-gaps
        if len(active) == n:
            continue
        choices = defaultdict(set)
        allowed = set()
        for i, ((u, v, w), (kind, a, b)) in enumerate(zip(e, tags)):
            if u not in active or v not in active:
                continue
            if kind in ('D', 'A') and b not in interval:
                continue
            if kind in ('D', 'E') and a not in interval:
                continue
            if (u-1 in gaps or v+1 in gaps) and kind not in ('D', 'E'):
                continue
            if len(active) == limit and kind in ('A', 'E'):
                continue
            choices[u].add(i)
            allowed.add(i)

        def perm(J, allowed, sources, targets):
            if not sources:
                if not visible(J):
                    return
                arrows = {e[i][:2] for i in J}
                extra = sorted(i for i in allowed if e[i][:2] in arrows)
                if not active <= set().union(*(o[i] for i in J+extra)):
                    return
                if all(tags[i][0] == 'M' for i in J+extra):
                    return
                # Every gap supplies an arrow and all chosen sources
                # lie in active. O includes the active set by hypothesis.
                yield from extend(J, extra)
                return
            if len(active) == limit:
                uncovered = active.difference(*(o[i] for i in J))
                if len(uncovered) > len(sources)+sum(u-1 not in gaps for u in sources):
                    return
                if uncovered:
                    for z in sources:
                        for i in allowed & choices[z]:
                            uncovered.difference_update(o[i])
                            if not uncovered:
                                break
                        if not uncovered:
                            break
                    if uncovered:
                        return
            u = min(sources, key=lambda z: len(allowed & choices[z]))
            for i in allowed & choices[u]:
                v = e[i][1]
                if v in targets:
                    yield from perm(J+[i], allowed & neighbors[i], sources-{u}, targets-{v})

        def extend(J, extra):
            if (any(tags[i][0] != 'M' for i in J)
                    and active <= set().union(*(o[i] for i in J))):
                yield tuple(sorted(J))
            if len(J) < limit:
                for i in extra:
                    if visible(J+[i]):
                        yield from extend(J+[i], [j for j in extra if j > i and j in neighbors[i]])

        for J in set(perm([], allowed, active, active)):
            if rank([x[i] for i in J]) != rank(
                    [x[i]+[n*z-sum(h[i]) for z in h[i]] for i in J]):
                continue
            stats['supports'] += 1
            if unrestricted:
                yield J, None
                continue
            # Enumerate every positive multiplicity with bounded sum.
            for cuts in combinations(range(1, limit+1), len(J)):
                b = tuple(t-s for t, s in zip(cuts, (0,)+cuts))
                flow = [0]*n
                for i, m in zip(J, b):
                    u, v, w = e[i]
                    flow[u] += m*w
                    flow[v] -= m*w
                if any(flow):
                    continue
                gamma = [dot(b, c) for c in zip(*(x[i] for i in J))]
                if max(gamma) <= 2 and sum(map(abs, gamma)) <= 6:
                    yield J, b


def setup(n):
    data = list(zip(*ray_data(n)))
    tags, x, h, e = data
    neighbors = [set() for _ in tags]
    for i, j in combinations(range(len(tags)), 2):
        if (dot(x[i], h[j])+dot(x[j], h[i]) == 0 and x[i] != x[j]
                and any(a+b for a, b in zip(x[i], x[j]))):
            neighbors[i].add(j)
            neighbors[j].add(i)
    o = [{'M': {i, j}, 'D': {i, j}, 'A': {j},
          'E': {(i-1) % n, i, (i+1) % n}}[kind] for kind, i, j in tags]
    return data, neighbors, o


def check(n):
    data, neighbors, o = setup(n)
    tags, x, h, e = data
    stats = Counter()
    results = []
    for k in range(max(3, n-4), min(n, 2*LIMIT)+1):
        for J, b in sorted(candidates(n, k, data, neighbors, o, stats)):
            assert rank([x[i] for i in J]) == len(J)
            terms = monoid_weights(n, [x[i] for i in J])
            sol = test(n, tags, h, J, terms)
            results.append([k, [tags[i] for i in J], b, len(terms), len(sol)])
    for f in (bracket, field, project, derivative):
        f.cache_clear()
    return dict(N=n, supports=stats['supports'], solutions=results)


def main():
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    rows = []
    for n in range(5, 2*LIMIT+5):
        row = check(n)
        rows.append(row)
        print(n, row['supports'], len(row['solutions']), flush=True)
    payload = json.dumps(dict(limit=LIMIT, checks=rows), indent=2)+'\n'
    if args.write:
        TARGET.write_text(payload)
    else:
        assert TARGET.read_text() == payload


if __name__ == '__main__':
    main()
