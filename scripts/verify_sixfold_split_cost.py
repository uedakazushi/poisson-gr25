"""Exact Schubert, integrality and pencil tests for a single split line."""
from fractions import Fraction
from itertools import combinations_with_replacement


def models():
    # Local type, contribution to the Chern identity, Schubert matrix entry
    yield ("nodal",), 5, Fraction(3)
    for m in range(1, 36):
        yield ("II", m), m + 3, 2 + Fraction(4, m)
        yield ("LC", m), m + 5, 3 - Fraction(3*m, 2*m + 3)
        for n in range(m, 36 - m):
            yield ("T", m, n), m + n + 5, Fraction((m+3)*(n+3), (m+2)*(n+2)-1)


def triples():
    rows = [row for row in models() if row[1] <= 35]
    lookup = {}
    for name, cost, value in rows:
        lookup.setdefault((cost, value), []).append(name)
    answers = set()
    for (a, c, u), (b, d, v) in combinations_with_replacement(rows, 2):
        for e in lookup.get((35-c-d, 5-u-v), ()):
            answers.add(tuple(sorted((a, b, e))))
    return sorted(answers)


def slopes(name):
    # Currents on the two sides of the horizontal component, for unit weight.
    if name[0] == 'II':
        return (Fraction(2, name[1]),)
    m, n = ((0, 0) if name[0] == 'nodal' else
            (0, name[1]) if name[0] == 'LC' else name[1:])
    det = (m + 2) * (n + 2) - 1
    return Fraction(n + 3, det), Fraction(m + 3, det)


def check_second_slice(triple, u, b):
    from functools import lru_cache
    by_name = {t: (w, int(l*u)) for t, w, l in models()
               if all((u*x).denominator == 1 for x in slopes(t))}
    assert all((l*u).denominator == 1 for t, w, l in models() if t in by_name)
    rows = sorted((w, l) for w, l in by_name.values())

    @lru_cache(None)
    def possible(k, cost, matrix):
        # Relax the c=0 strata to k independent entries (one per intersection).
        if k == 0:
            return cost == matrix == 0
        if cost < 4*k or not k*u < matrix <= 6*k*u:
            return False
        return any(possible(k-1, cost-w, matrix-l)
                   for w, l in rows if w <= cost-4*(k-1))

    single, = (t for t in set(triple) if triple.count(t) == 1)
    double, = set(triple) - {single}
    w, l = by_name[single]
    v, r = by_name[double]
    total = 4 + 2*b
    answers = []
    for i in range(1, total):
        for j in range(2 if b == 1 else 1, total-i+1):
            if possible(total-i-j, 80-5*b-w*i-v*j, 5*u*(b+1)-l*i-r*j):
                answers.append((i, j))
    return answers


if __name__ == "__main__":
    assert __debug__
    results = triples()
    assert results == [
        (("LC", 2), ("T", 2, 7), ("T", 2, 7)),
        (("LC", 6), ("LC", 6), ("T", 4, 4)),
        (("LC", 12), ("T", 2, 2), ("T", 2, 2)),
        (("T", 1, 2), ("T", 1, 2), ("T", 2, 12)),
    ]
    from math import lcm
    from itertools import product
    for triple, expected in zip(results, [7, 5, 9, 11]):
        pairs = [slopes(t) for t in triple]
        u = lcm(*(x.denominator for pair in pairs for x in pair))
        assert u == expected
        horizontal = [int(u * abs(x-y)) for x, y in pairs]
        balanced = any(sum(s*v for s, v in zip(signs, horizontal)) == 0
                       for signs in product([-1, 1], repeat=3))
        assert balanced == (u != 9)
        print(triple, "u =", u, "horizontal =", horizontal)
        if balanced:
            for b in (1, 2, 3):
                assert check_second_slice(triple, u, b) == []
    print("No compatible second slice.")
