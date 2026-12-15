"""Exact weight-three test after deleting repeated zeros and oscillating rows."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import prod
from pathlib import Path

from verify_sixfold_cyclic_two import field, signed, add, increment

TARGET = Path(__file__).resolve().parents[1] / 'certificates/sixfold_low_restriction.json'


def pos(a):
    return max(a, 0)


def statistics(A):
    n = len(A)
    g = [-A[i - 1] - A[i] for i in range(n)]
    m = sum(map(pos, g))
    safe = {i for i in range(n) if not g[i] and A[i] and (g[i - 1] <= 0) and (g[(i + 1) % n] <= 0)}
    good = any((all(((i + 1) % n not in c for i in c)) for c in combinations(safe, 4 - m)))
    return (g, m, safe, good)


def gen(m):

    def rec(A, p, n, l):
        if not p and (not n) and (not A[-1]):
            B = A[:-1]
            if B[-1] == 0:
                return
            if any((B > D[i:] + D[:i] for D in (B, B[::-1]) for i in range(len(B)) if D[i] == 0)):
                return
            g, M, safe, good = statistics(B)
            if not good:
                yield B
            return
        if not l:
            return
        for d in range(-n, p + 1):
            if not A[-1] and (not d):
                continue
            yield from rec(A + [-d - A[-1]], p - pos(d), n - pos(-d), l - 1)
    yield from rec([0], m, m, 4 * m + 6)


def basis(g, k):
    n = len(g)
    X = [i for i in range(n) for _ in range(g[i])]
    Y = [i for i in range(n) for _ in range(-g[i])]
    Bs = set()
    if len(X) > k:
        return ()
    for w in combinations_with_replacement(range(n), k - len(X)):
        for t in permutations(Y + list(w)):
            f = tuple(zip(X + list(w), t))
            if len(set(f)) == k:
                Bs.add(tuple(sorted(f)))
    return sorted(Bs)


def deriv(n, key, h):
    ans = {}
    for j, t in enumerate(key):
        xx, yy = t
        for a, b in combinations(range(n), 2):
            for q, r in [(a, b), (b, a)]:
                for uv, sgn in [((q, yy), int(r == xx)), ((xx, r), -int(q == yy))]:
                    if not sgn:
                        continue
                    y, s = signed(((r, q),) + key[:j] + (uv,) + key[j + 1:])
                    increment(ans, y, s * sgn * (1 if q == b else -1))
    for j, l in enumerate(h):
        y, s = signed(((j, j),) + key)
        increment(ans, y, -s * l)
    return ans


def projection(n, z):
    out = {}
    for key, t in z.items():
        for terms in product(*(field(n, *p) for p in key)):
            a, i, f = zip(*terms)
            rows, s = signed(i)
            if s:
                increment(out, (rows, tuple(sorted(sum(f, ())))), t * s * prod(a))
    return out


def rank(cols):
    pivots = {}
    for v in cols:
        w = v.copy()
        while w:
            j = min(w)
            if j not in pivots:
                pivots[j] = w
                break
            add(w, pivots[j], -Fraction(w[j], pivots[j][j]))
    return len(pivots)


def check(A):
    g, m, *_ = statistics(A)
    n = len(A)
    h = tuple((v - sum(g[:i]) for i, v in enumerate(A)))
    assert max(g) <= 2
    B = basis(g, 3)
    H3 = rank((projection(n, {x: 1}) for x in B))
    d3 = rank((projection(n, deriv(n, x, h)) for x in B))
    d2 = rank((projection(n, deriv(n, x, h)) for x in basis(g, 2)))
    assert H3 == d3 + d2, (H3, d3, d2, A)
    return [A, H3, d3, d2]


def useful(A):
    g, m, *_ = statistics(A)
    if max(g) > 2:
        return False
    n = len(A)
    neg = {i for i, x in enumerate(A) if x < 0}
    pos = {i for i, x in enumerate(A) if x > 0}
    if len(neg) == 1:
        a = next(iter(neg))
        if A[a - 1] != A[(a + 1) % n] or pos <= {(a - 1) % n, (a + 1) % n}:
            return False
    return True


def copies(B, n):
    if n == len(B):
        yield B
        return
    for i, t in enumerate(B):
        if not t:
            yield from copies(B[:i] + [0] + B[i:], n)


def main():
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    results = []
    for m in (3, 2, 1):
        cases = []
        for B in gen(m):
            if not useful(B):
                continue
            row = []
            for n in range(max(6, len(B)), max(6, len(B))+4-m):
                for A in sorted(set(map(tuple, copies(B, n)))):
                    row.append(check(A))
            cases.append([B, row])
        print(m, len(cases), sum(len(row) for B, row in cases), flush=True)
        results.append([m, cases])
    payload = json.dumps(results, separators=(',', ':'))+'\n'
    if args.write:
        TARGET.write_text(payload)
    else:
        assert TARGET.read_text() == payload


if __name__ == '__main__':
    main()
