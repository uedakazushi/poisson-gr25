"""Arithmetic only for the proposed effective bound in notes/rank_two_degree.md."""
from fractions import Fraction
from math import comb
import sympy as S

i, j, x, h, c = S.symbols("i j x h c")
triple = S.Poly((i*x+j*h)*((i-2)*x+j*h)*(x+2*h), x, h)
degree = -c*triple.coeff_monomial(x**3) + 5*triple.coeff_monomial(x*h**2)
assert S.expand(degree + i*(i-2)*c - 5*(4*(i-1)*j+j**2)) == 0
u = S.symbols("u")
# For j >= 1 and i >= 21j+1 the negated degree is strictly positive.
p = S.Poly((-degree).subs({c: 1, i: 21*j+1+u}).subs(j, j+1), u, j)
assert all(v > 0 for v in p.coeffs()) and p.coeff_monomial(1) == 15
for n, expected in [(5, 16934), (6, 17368)]:
    total = comb(n+2, 2)*2**(n+2)*21**2
    series = sum(comb(n+2, k) for k in range(3, n))
    ratio = Fraction(total, series)
    assert int(ratio) == expected
    print(n, ratio, int(ratio))
