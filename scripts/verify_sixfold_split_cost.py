"""Enumerate local triples for a=1, conditional on the two numerical identities."""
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


if __name__ == "__main__":
    assert __debug__
    results = triples()
    assert results == [
        (("LC", 2), ("T", 2, 7), ("T", 2, 7)),
        (("LC", 6), ("LC", 6), ("T", 4, 4)),
        (("LC", 12), ("T", 2, 2), ("T", 2, 2)),
        (("T", 1, 2), ("T", 1, 2), ("T", 2, 12)),
    ]
    for entry in results:
        print(entry)
