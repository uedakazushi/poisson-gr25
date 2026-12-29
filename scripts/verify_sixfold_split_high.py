"""Exact orientation and intersection test for a=4 on the direction surface.

The smooth elliptic case is excluded geometrically. For a rational cycle
a record is a cyclic word of (degree, marks, cost of next edge); the second
coordinate of an output row is the product of the transition signs if all vertices
split, and zero otherwise. Marks I_m denote case II(m), H_mn case IV(k=1).
"""
from fractions import Fraction as Q
from functools import lru_cache
import sympy as sp


@lru_cache(None)
def points(d, budget, first=(0, 0, 0)):
    choices = [(0, m, 0) for m in range(1, 9)] + [
        (1, m, n) for m in range(7) for n in range(m, 7 - m)]
    ans = [((), 0, 0)]
    if d:
        for h, m, n in choices:
            key = (h, m, n)
            cost = 2 * h + m + n
            if key < first or budget < cost:
                continue
            coeff = (Q((m+3)*(n+3), (m+2)*(n+2)-1) if h else 2+Q(4, m))
            tag = f'H{m}{n}' if h else f'I{m}'
            ans += [((tag,) + tags, cost + c, coeff + e)
                    for tags, c, e in points(d-1, budget-cost, key)]
    return ans


def words(ds, budget=8):
    if not ds:
        if budget == 0:
            yield ()
        return
    for edge in range(1, budget - len(ds) + 2):
        for marks, cost, q in points(ds[0], budget-edge):
            for rest in words(ds[1:], budget-edge-cost):
                yield ((ds[0], marks, edge, q),) + rest


def canonical(word):
    n = len(word)
    return min(tuple((word[i % n][0], word[i % n][1],
                      word[(i - (s < 0)) % n][2])
                     for i in range(o, o+s*n, s))
               for o in range(n) for s in [1, -1])


def check():
    kept, seen = set(), set()
    for ds in [(4,), (1, 3), (2, 2), (1, 2, 1), (1, 1, 2), (1, 1, 1, 1)]:
        n = len(ds)
        for word in words(ds):
            J = [i for i, (d, tags, e, q) in enumerate(word) if len(tags) == d]
            if not J:
                continue
            key = canonical(word)
            if key in seen:
                continue
            if key != tuple(record[:3] for record in word):
                continue
            seen.add(key)
            for twist in ([1, -1] if len(J) == n else [0]):
                M = sp.diag(*[sp.Rational(q-5*d) for d, tags, e, q in word])
                for i, (d, tags, e, q) in enumerate(word):
                    v = sp.zeros(n, 1)
                    v[i] = 1
                    v[(i+1) % n] -= (twist or 1) if i == n-1 else 1
                    M += (1+Q(1, e))*v*v.T
                M = M.extract(J, J)
                if M.det() == 0 and M.is_positive_semidefinite:
                    v, = M.nullspace()
                    assert set(map(abs, v)) <= {0, 1}
                    kept.add((key, twist, tuple(i+1 for i, a in zip(J, v) if a)))
    assert len(seen) == 614
    assert len(kept) == 15
    print(len(seen), "unoriented decorated cycles")
    for i, row in enumerate(sorted(kept), 1):
        print(i, row)
    return kept


if __name__ == "__main__":
    cases = sorted(check())
    assert [row[1] for row in cases] == [0]*10 + [-1, 0, 1, 1, 1]
    assert [row[2] for row in cases] == [
        (3,4), (2,), (2,), (1,2), (1,3), (1,), (2,), (2,),
        (2,), (2,), (1,), (1,), (1,2), (1,), (1,)]
    print("All directions checked.")
