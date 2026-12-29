"""Check the small binary Wronskians and the Chern class identities over ZZ."""

from itertools import combinations
from math import comb

from sympy import Matrix, Poly, expand, symbols


def check_wronski(m):
    z = symbols("z")
    a = symbols(f"a0:{m + 1}")
    b = symbols(f"b0:{m + 1}")
    u = sum(t * z**i for i, t in enumerate(a))
    v = sum(t * z**i for i, t in enumerate(b))
    wr = Poly(u * v.diff(z) - v * u.diff(z), z)
    c = [wr.nth(i) for i in range(2 * m - 1)]
    ij = list(combinations(range(m + 1), 2))
    p = {(i, j): a[i] * b[j] - a[j] * b[i] for i, j in ij}
    linear = Matrix([[j - i if i + j - 1 == k else 0 for i, j in ij]
                     for k in range(2 * m - 1)])
    assert (linear * Matrix(list(p.values())) - Matrix(c)).applyfunc(expand).is_zero_matrix
    assert linear.rank() == 2 * m - 1
    if m == 2:
        assert abs(linear.det()) == 2
        for t in (a, b):
            assert expand(2 * t[0] * c[2] - t[1] * c[1] + 2 * t[2] * c[0]) == 0
    if m == 3:
        inv = c[2]**2 + 12 * c[0] * c[4] - 3 * c[1] * c[3]
        assert expand(inv - (3 * p[0, 3] - p[1, 2])**2) == 0


def check_classes():
    x, y, e, m, l = symbols("x y e m l")
    H = x + y
    roots = [2 * x, x + y, 2 * y]
    assert sum(roots) == 3 * H
    assert expand(sum(a * b for a, b in combinations(roots, 2)) - 2 * H**2 - 4*x*y) == 0
    assert expand((l + 2 * H)*(H - l + 2 * H) - l*(H-l) - 6*H**2) == 0
    assert expand(e*x*y - m*H*x + m**2*x**2 - (e-m)*x*y - m*(m-1)*x**2) == 0


if __name__ == "__main__":
    for m in range(1, 7):
        check_wronski(m)
    check_classes()
    assert [comb(2*m-2, m-1)//m for m in range(1, 7)] == [1, 1, 2, 5, 14, 42]
    print("Wronski linear maps through degree 6, polarity, square, Chern classes verified")
