"""Exact filters for the two lines on a quintic direction surface."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from verify_sixfold_split_cost import models, slopes


def pairs(bound):
    rows = [(t, w, l) for t, w, l in models() if w <= bound-4]
    table = {}
    for (x, w, l), (y, v, k) in combinations_with_replacement(rows, 2):
        if w+v <= bound:
            table.setdefault((w+v, l+k), []).append(tuple(sorted((x, y))))
    return table


def skew():
    # Even a single line of nonzero weight cannot fit in the budget 30-9.
    costs = {w+v for (w, l) in pairs(26) for _, v, k in models()
             if w+v <= 30 and l+k == 5}
    return min(costs)


def crossing():
    table = pairs(23)
    for w in range(1, 17):  # 1 = III, w >= 2 = IV with exponent w-2
        d = 1 + F(1, w)
        for (v, l), left in table.items():
            r = 30-w-v
            if r < 6:
                continue
            t = (d+l-5)/d
            if not t:
                right = [(('I',),)*4] if r == 6 else []
                right.extend((('I',), ('I',), n) for n, c, _ in models() if c == r-3)
                for (c, _), row in table.items():
                    if c == r:
                        right.extend(row)
                for x, y in product(left, right):
                    yield w, x, y, t
            elif t > 0:
                for x, y in product(left, table.get((r, 5-d+d/t), [])):
                    if x <= y:
                        yield w, x, y, t


def triple(row):
    return [t for t in row if t[0] not in ('I', 'II')]


def height(t):
    j, k = slopes(t)
    return abs(j-k)


def sieve():
    rows = list(crossing())
    assert len(rows) == len(set(rows)) == 71
    assert sum(bool(t) for _, _, _, t in rows) == 35
    assert all(len(triple(x))+len(triple(y)) >= 2 for _, x, y, t in rows if t)
    # For t=0 a shared IV point has nonzero total contribution on line two.
    # At III the two triples on line one are both triangles.
    assert [(x, y) for w, x, y, t in rows if not t and w == 1] == [
        ((('T', 3, 3),)*2, (('I',), ('I',), ('II', 1)))]
    for w, x, y, t in rows:
        if not t:
            continue
        a, b = triple(x), triple(y)
        if len(a) == len(b) == 1:
            need = abs(1-t)*(1-F(1, w))
            if height(a[0]) == t*height(b[0]) == need:
                yield w, x, y, t
        elif sorted([len(a), len(b)]) == [0, 2]:
            if a:
                x, y, t = y, x, 1/t
            if any(z[0] == 'T' for z in y):
                continue
            if w > 1 and t+(1-t)/w == 2:
                yield w, x, y, t


if __name__ == "__main__":
    assert __debug__
    print("Minimum on an isolated line:", skew())
    assert skew() > 21
    final = list(sieve())
    for row in final:
        print(row)
    assert set(final) == {
        (1, (("II", 3), ("T", 2, 2)), (("II", 4), ("T", 1, 1)), F(1)),
        (2, (("II", 4), ("T", 1, 1)), (("II", 4), ("T", 1, 1)), F(1)),
        (4, (("II", 3),)*2, (("LC", 2),)*2, F(7, 3)),
    }
