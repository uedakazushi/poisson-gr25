#!/usr/bin/env python3
"""Euler supports <= 5 on Y4: graded Jacobians and the flag scheme.

Only the displayed determinant identities, no full Poisson classification.
"""
from itertools import combinations
import sympy as S

import verify_fourfold_component_slices as C

a, b, c, d = chart = S.symbols('a b c d')
p, q, r = a*c-b*b, a*d-b*c, b*d-c*c
quad = (p, q, r)
lin = (a, b, -d, c)


def jacobian(rows):
    mat = S.Matrix(rows)
    return mat.row_join(mat.jacobian(chart)).det(method='domain-ge').expand()


def graded():
    basis = quad+lin+(1,)
    zero = [I for I in combinations(range(8), 5)
            if not jacobian([basis[i] for i in I])]
    assert zero == [(0, 3, 4, 6, 7), (2, 4, 5, 6, 7)]
    expected = [
        [a*a, -a*c-2*b*b, 2*a*b, -a*d-b*c, a*c, 2*b*d-c*c],
        [a*b, a*d-4*b*c, 2*b*b, -2*c*c, b*c, c*d],
        [-p*p, q*q-p*r, -p*q, q*r, -p*r, -r*r],
    ]
    for i, leading in enumerate(((p, q), (p, r), quad)):
        for pair, exp in zip(combinations(lin, 2), expected[i]):
            rows = leading + pair + ((1,) if i != 2 else ())
            assert not S.expand(jacobian(rows)-exp)
    x, y, z, w = S.symbols('x y z w')
    rows = (p+x*c+y*d, q+z*c+w*d, a, b, 1)
    assert not S.expand(jacobian(rows)-(a+x)*(a+w)-y*(b-z))
    assert jacobian((p+x*d, a, b, c, 1)) == -x
    assert jacobian((a, b, c, d, 1)) == 1


def flag():
    x, y, z, w, v, s, k, l, m, t, n = S.symbols('x y z w v s k l m t n')
    rows = (p+x*c+y*d+k, q+z*c+w*d+l, r+v*c+s*d+m, a-2*n*c, b)
    section = rows[0]+n*rows[2]+t*b
    residual = S.Poly(jacobian(rows)+section**2, *chart)
    for mon, expected in [(a*a*c, v), (a*a*d, s), (a*a, m), (a*b*c, 2*t-z),
                          (a*b*d, -w), (a*b, -l), (a*c*c, 2*n*v-w+3*x),
                          (a*c*d, 2*n*s+4*y), (a*c, 4*k+4*m*n-s*z+v*w),
                          (b*b*d, 2*n*t-3*y), (b*b, -3*k-2*m*n+s*z+t*t-v*w)]:
        assert residual.coeff_monomial(mon) == expected
    values = {x: 0, y: 0, z: 2*t, w: 0, v: 0, s: 0, k: 0, l: 0, m: 0}
    for f in residual.coeffs():
        g = S.Poly(f.xreplace(values), n, t)
        assert all(not c0 or sum(mon) >= 2 for mon, c0 in g.terms())


def translates():
    A, B, C = S.symbols('A B C')
    shift = {a: a+A, b: b+B, c: c+C}
    p0, q0, r0 = [x.xreplace(shift) for x in quad]
    assert S.expand(p0-C*(a+A)+2*B*(b+B)) == p+A*c+B*B
    assert S.expand(q0+C*(b+B)) == q+A*d-B*c
    assert S.expand(r0) == r+B*d-2*C*c-C*C


def restriction():
    """Rank of C10 quadrics on the Weyl-conjugate ten-plane in C11."""
    data = C.representations(C.Model())
    seeds = [C.unit(i) for i in (0, 1, 2, 6, 7, 11)]
    span = C.cyclic(data, seeds, 2, False)
    assert len(span) == 1213
    extra = [(i, j) for i, j in C.multisets(range(46, 56), 2)
             if span.insert({(i, j): 1})]
    assert extra == [(46, 51), (46, 54)] and len(span) == 1215


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    graded()
    flag()
    translates()
    restriction()
    print('PASS: 56 graded determinants, three Plucker maps, lower corrections, '
          'square-zero transverse flag algebra of length 3, translations, rank-two restriction.')
