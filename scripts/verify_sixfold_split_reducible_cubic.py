"""All necessary local types for a reducible cubic direction curve."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets, product

from verify_sixfold_split_cost import models, slopes

I = ('I',)                  # two pinches
N = ('nodal',)
T = ('T', 1, 1)


@lru_cache(None)
def rows(k, cap, pinches=False):
    # A singleton is a local model with one curve branch or a pair of pinches.
    local = [(t, w, l) for t, w, l in models() if w <= cap - 3*(k-1)]
    if pinches:
        local.append((I, 3, 0))
    out = []
    for q in multisets(local, k):
        cost = sum(w for t, w, l in q)
        if cost <= cap:
            out.append((tuple(t for t, w, l in q), cost, sum(l for t, w, l in q)))
    return out


def separate():
    assert min(c for x, c, l in rows(3, 27) if l == 5) == 27
    assert min(c for x, c, l in rows(2, 22) if l == 3) == 22
    assert not any(l == 10 for x, c, l in rows(4, 16))
    # Cost of the two singletons and crossing on a nonzero outer line
    # when its neighbour has weight zero.
    for w in range(1, 8):
        assert not any(l + 1 + F(1, w) == 5 for x, c, l in rows(2, 15-w))


def conic():
    for w in range(1, 11):
        d = 1 + F(1, w)
        for x, c, l in rows(2, 16-w, True):
            for y, b, k in rows(3, 25-w-c, True):
                if w + b + c != 25:
                    continue
                if w == 1 and I not in y and k+d == 10:
                    yield w, x, y, (0, 1)
                if w == 1 and I not in x and l+d == 5:
                    yield w, x, y, (1, 0)
                if I not in x+y and l+d > 5 and (l+d-5)*(k+d-10) == d*d:
                    yield w, x, y, (1, (l+d-5)/d)


def outer():
    for w in range(1, 7):
        d = 1 + F(1, w)
        for x, c, l in rows(2, 14-w, True):
            if w == 1:
                yield w, d, x, c, 0
            if I not in x and l+d > 5:
                yield w, d, x, c, d/(l+d-5)


def chain():
    for (w, d, x, c, r), (v, e, y, a, s) in multisets(list(outer()), 2):
        b = 25-w-v-c-a
        for z, i, k in rows(1, b):
            if i == b and k+d+e-5 == d*r + e*s:
                yield w, v, x, z, y, r, s


def integral(row, crossings):
    total = 5 - sum(4 if t[0] == 'II' else 3 for t in row)
    total -= sum(2 if w == 1 else 3 for w, t in crossings)
    values = [x-y for x, y in (slopes(t) for t in row if t[0] != 'II')]
    values.extend(t+(1-t)/w for w, t in crossings if w > 1)
    return any((total + sum(a*b for a, b in zip(signs, values))) % 2 == 0
               for signs in product([-1, 1], repeat=len(values)))


def sieve():
    for w, v, x, z, y, r, s in chain():
        if r and not integral(x, [(w, 1/r)]):
            continue
        if s and not integral(y, [(v, 1/s)]):
            continue
        if integral(z, [(w, r), (v, s)]):
            yield w, v, x, z, y, r, s


if __name__ == "__main__":
    assert __debug__
    separate()
    assert all(l > 5 for x, c, l in rows(2, 10))
    assert all(l > 3 for x, c, l in rows(2, 12))
    c = list(conic())
    assert c == [(1, (('II', 1), I), (N, N, T), (0, 1)),
                 (1, (I, I), (N, N, ('LC', 3)), (0, 1))]
    s = list(chain())
    assert s == [
        (1, 1, (N, T), (N,), (I, I), 1, 0),
        (1, 1, (N, ('II', 2)), (T,), (I, I), F(1, 2), 0),
        (1, 2, (I, I), (('LC', 1),), (N, N), 0, F(3, 5)),
    ]
    result = list(sieve())
    assert result == [(1, 1, (N, ('II', 2)), (T,), (I, I), F(1, 2), 0)]
    print("Line and conic:", c)
    print("Chain before intersection parity:", s)
    print("Chain after intersection parity:", result)
