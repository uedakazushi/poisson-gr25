"""Chern/Schubert and line-intersection tests for a smooth double conic."""
from fractions import Fraction
from itertools import combinations_with_replacement
from verify_sixfold_split_cost import models, slopes


def candidates():
    rows = [(t, w, l) for t, w, l in models() if w <= 30 - 3*4]
    pairs = {}
    for (a, c, u), (b, d, v) in combinations_with_replacement(rows, 2):
        if c + d <= 30 - 2*4:
            pairs.setdefault((c+d, u+v), []).append((a, b))
    result = set()
    for (c, u), left in pairs.items():
        for a in left:
            for b in pairs.get((30-c, 10-u), ()):
                result.add(tuple(sorted(a+b)))
    return sorted(result)


def heights(quad):
    return [abs(x-y) for t in quad if t[0] != "II"
            for x, y in [slopes(t)]]


if __name__ == "__main__":
    assert __debug__
    rows = candidates()
    assert len(rows) == 7
    for q in rows:
        print(q, [str(x) for x in heights(q)])
    assert all(2 <= len(heights(q)) <= 3 for q in rows)
    result = [q for q in rows if len(heights(q)) == 2
              and heights(q)[0] == heights(q)[1]]
    assert result == [
        (("II", 3), ("II", 3), ("T", 2, 2), ("T", 2, 2)),
        (("II", 4), ("II", 4), ("LC", 3), ("LC", 3)),
    ]
    assert list(map(heights, result)) == [[0, 0], [Fraction(1, 3)] * 2]
    print("Two admissible quadruples before imposing the moving quintic equation.")
