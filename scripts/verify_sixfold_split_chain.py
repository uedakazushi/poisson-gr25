"""Lower bound on the second Schubert cost for the three-line chain."""
from functools import lru_cache
from itertools import product
from fractions import Fraction

# One point of type T(0,0) on Z1 and one of type T(1,1) on Z2
# are counted separately.  Other single-branch points on these
# components contribute (row of Q times (1,2,0), cost).
SINGLE1 = ((3, 5), (4, 5), (6, 4))
SINGLE2 = ((4, 7), (6, 5), (6, 7), (8, 5), (12, 4))


def local_types(v):
    for m in range(1, 2*v+1):
        if (2*v) % m == 0:
            yield 2*v + 4*v//m, m+3
    # For m <= n we must have (m+1)(m+3) <= v(m+3)
    # and 2*n+3 <= v(m+3).
    for m in range(v):
        for n in range(m, v*(m+3)+1):
            d = (m+2)*(n+2)-1
            if not ((v*(m+3)) % d or (v*(n+3)) % d):
                yield (v*(m+3)*(n+3))//d, m+n+5


def two_branches(a, b):
    for sign in (-1, 1):
        diff = a-sign*b
        for w in range(1, abs(diff)+1):
            if diff % w == 0:
                value = Fraction(w+1, w)*diff
                yield int(value), -sign*int(value) if b else 0, w


@lru_cache(None)
def rows(n, terms):
    """Smallest cost for each attainable pair of row sums."""
    if n == 0:
        return {(0, 0): 0}
    totals = {}
    for (x, y), cost in rows(n-1, terms).items():
        for a, b, w in terms:
            key = (x+a, y+b)
            totals[key] = min(cost+w, totals.get(key, cost+w))
    return totals


def pair_bound(i, j):
    # At least one coefficient is < 3, by sum b_i <= 6.
    caps = []
    for x, y in [(i, j), (j, i)]:
        if y == 1:
            caps.append(x)
        if y == 2:
            caps.append(x+1)
    return min(caps)


def allowed(i, j, disjoint=False):
    cap = pair_bound(i, j)
    if disjoint and i == j == 2:
        cap = 2
    return range(0, cap+1, 2 if 3 in (i, j) else 1)


def bounds(b1, b2, b3):
    pairs = (allowed(b1, b2), allowed(b1, b3, True), allowed(b2, b3))
    for e12, e13, e23 in product(*pairs):
        for t in range(min(e12, e13, e23)+1):
            # A triple point is counted in each of the three e_ij.
            n1 = 4+2*b1-e12-e13+t-1
            n2 = 4+2*b2-e12-e23+t-1
            n3 = 4+2*b3-e13-e23+t
            if min(n1, n2, n3) < 0:
                continue
            # All single-branch points on Z3 cost at least three
            # per unit of adjunction, including pairs of pinches.
            base = 5+7+3*n3
            need1 = 5*(1+b1)-3
            need2 = 10*(1+b2)-4
            common = {(0, 0): 0}
            for count, terms in [
                (t, ((3, 3, -1), (-1, 1, -1))),
                (e12-t, ((-2, 2, 1), (6, 6, 1), (4, 4, 3))),
                (e13-t, ((2, 0, 1),)),
                (e23-t, ((0, 4, 1), (0, 3, 2))),
            ]:
                after = {}
                for (x, y), w in common.items():
                    for (a, b), v in rows(count, terms).items():
                        key = (x+a, y+b)
                        after[key] = min(w+v, after.get(key, w+v))
                common = after
            first = rows(n1, tuple((a, 0, w) for a, w in SINGLE1))
            second = rows(n2, tuple((0, b, w) for b, w in SINGLE2))
            for (x, y), w in common.items():
                u = first.get((need1-x, 0))
                v = second.get((0, need2-y))
                if u is not None and v is not None:
                    yield base+w+u+v


if __name__ == "__main__":
    assert __debug__
    assert set(local_types(1)) == set(SINGLE1)
    assert set(local_types(2)) == set(SINGLE2)
    assert set(two_branches(1, 2)) == {(-2, 2, 1), (6, 6, 1), (4, 4, 3)}
    assert set(two_branches(1, 0)) == {(2, 0, 1)}
    assert set(two_branches(2, 0)) == {(4, 0, 1), (3, 0, 2)}
    totals = []
    for b in product(range(1, 4), repeat=3):
        if sum(b) > 6:
            continue
        target = 70-5*sum(b)
        lower = min(bounds(*b), default=None)
        assert lower is None or lower > target
        print(b, "target", target, "minimum", lower)
        totals.append(lower)
    assert totals == [None, None, None, 54, 51, 52, 66, 54, 54, 51,
                      53, 49, 46, 52, 65, 47, 45]
    print("No compatible three-line chain.")
