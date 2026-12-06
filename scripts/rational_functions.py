"""Small exact rational-function field backed by FLINT multivariate polynomials.

Only the arithmetic needed by the Poisson verifiers is implemented.  Fractions
are reduced by polynomial gcd, with a positive leading denominator coefficient.
No floating-point or modular specialization is used here.
"""

from fractions import Fraction

from flint import fmpz_mpoly, fmpz_mpoly_ctx


def rational_function_field(names):
    """Return ``(K, *generators)`` for the field Q(names)."""
    context = fmpz_mpoly_ctx.get(tuple(names))
    zero, one = context.constant(0), context.constant(1)

    class RationalFunction:
        __slots__ = ('numer', 'denom')

        def __init__(self, numerator=0, denominator=None):
            if isinstance(numerator, RationalFunction) and denominator is None:
                self.numer, self.denom = numerator.numer, numerator.denom
                return
            if denominator is None:
                denominator = one
            if not isinstance(numerator, fmpz_mpoly):
                scalar = Fraction(numerator)
                numerator = context.constant(scalar.numerator)
                denominator *= scalar.denominator
            if not isinstance(denominator, fmpz_mpoly):
                scalar = Fraction(denominator)
                numerator *= scalar.denominator
                denominator = context.constant(scalar.numerator)
            if not denominator:
                raise ZeroDivisionError
            if not numerator:
                self.numer, self.denom = zero, one
                return
            common = numerator.gcd(denominator)
            numerator, denominator = numerator // common, denominator // common
            if denominator.leading_coefficient() < 0:
                numerator, denominator = -numerator, -denominator
            self.numer, self.denom = numerator, denominator

        @classmethod
        def _reduced(cls, numerator, denominator):
            result = object.__new__(cls)
            result.numer, result.denom = numerator, denominator
            return result

        def __bool__(self):
            return bool(self.numer)

        def __neg__(self):
            return self._reduced(-self.numer, self.denom)

        def __add__(self, other):
            other = RationalFunction(other)
            if not self:
                return other
            if not other:
                return self
            common = self.denom.gcd(other.denom)
            left, right = self.denom // common, other.denom // common
            return RationalFunction(self.numer * right + other.numer * left,
                                    self.denom * right)

        __radd__ = __add__

        def __sub__(self, other):
            return self + -RationalFunction(other)

        def __rsub__(self, other):
            return RationalFunction(other) + -self

        def __mul__(self, other):
            other = RationalFunction(other)
            if not self or not other:
                return self._reduced(zero, one)
            common_left = self.numer.gcd(other.denom)
            common_right = other.numer.gcd(self.denom)
            return self._reduced(
                (self.numer // common_left) * (other.numer // common_right),
                (self.denom // common_right) * (other.denom // common_left))

        __rmul__ = __mul__

        def __truediv__(self, other):
            other = RationalFunction(other)
            if not other:
                raise ZeroDivisionError
            return self * RationalFunction(other.denom, other.numer)

        def __rtruediv__(self, other):
            return RationalFunction(other) / self

        def __pow__(self, exponent):
            if exponent >= 0:
                return self._reduced(self.numer ** exponent,
                                     self.denom ** exponent)
            return RationalFunction(self.denom ** (-exponent),
                                    self.numer ** (-exponent))

        def __eq__(self, other):
            try:
                other = RationalFunction(other)
            except (TypeError, ValueError):
                return False
            return self.numer * other.denom == other.numer * self.denom

        def __repr__(self):
            return '(%s)/(%s)' % (self.numer, self.denom)

        def value_at_origin(self):
            monomial = (0,) * len(names)
            numerator = int(self.numer.to_dict().get(monomial, 0))
            denominator = int(self.denom.to_dict().get(monomial, 0))
            if not denominator:
                raise ZeroDivisionError('denominator vanishes at the origin')
            return Fraction(numerator, denominator)

    return (RationalFunction, *map(RationalFunction, context.gens()))
