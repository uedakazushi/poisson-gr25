#!/usr/bin/env python3
"""Exact quartic Poisson chart and its first equivariant obstruction.

The coefficient of Theta1 is nonzero.  A scalar normalization and four
actual translations leave an exact 21-variable model, with all 56 Euler
directions retained before elimination.  Its first 14 equations are two
binary transvectant identities.  The pure-sextic and zero-sextic strata
are solved completely; the latter gives a new smooth seven-dimensional
rank-four component.  The remaining strata and reduced exhaustiveness
are verified by verify_fourfold_quartic_nonzero.py and its geometric proof.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import sympy as S

import verify_fourfold_rank_two_degree as V

F, L, P = V.F, V.L, V.P
CUBIC_FREE = [0, 2, 11, 13, 21, 26, 27, 28]
TRANSLATION_PIVOTS = [12, 3, 4, 6]
GAUSSIAN_QUADRATIC = [5, 14, 29]
NEW_QUARTIC_POINT = {
    1: Q(1), 5: Q(19, 27), 8: Q(-8, 27), 11: Q(1), 16: Q(-56, 27),
    17: Q(7, 9), 21: Q(1), 24: Q(16, 27), 25: Q(1, 9),
    36: Q(5, 27), 41: Q(8, 27), 42: Q(-5, 27),
}


def rational(a):
    return S.Rational(str(a))


def polynomial(row, coordinates):
    return S.expand(sum(rational(a)*coordinates.get(i, 0)*coordinates.get(j, 0)
                        for (i, j), a in row.items()))


def polynomial_row(f, variables):
    return {m: Q(str(a)) for m, a in S.Poly(f, *variables).terms() if a}


def model():
    basis, coordinates, fields = F.model()
    degrees = [V.degree(b) for b in basis]
    rows = L.reduced_rows(F.coefficient_equations(basis))
    assert len(rows) == 128
    blocks = {d: [] for d in range(6)}
    for row in rows:
        weights = {degrees[i]+degrees[j]-1 for i, j in row}
        assert len(weights) == 1
        blocks[weights.pop()].append(row)
    assert [len(blocks[d]) for d in range(6)] == [4, 16, 30, 40, 30, 8]

    images = {}
    for d in range(4):
        image = L.Span()
        for i, b in enumerate(basis):
            if degrees[i] == d:
                image.add(P.sparse_column(P.linearized(basis[1], b)), i)
        images[d] = image
    assert [len(images[d]) for d in range(4)] == [6, 16, 8, 0]
    kernel = images[2].relations
    assert len(kernel) == 13
    k_rows = [r for r in kernel if not set(r) <= set(GAUSSIAN_QUADRATIC)]
    assert len(k_rows) == 10

    translation = []
    for field in fields[:4]:
        remainder, row = coordinates.solve(P.sparse_column(P.lie_derivative(field, basis[1])))
        assert not remainder
        translation.append(row)
    assert translation == [
        {12: 1, 28: 1}, {3: -1, 26: -2, 13: 1},
        {4: -2, 21: -1, 11: 1}, {6: 1, 2: 1}]
    for i in [0, 7, 11]:
        assert not any(P.lie_derivative(fields[3], basis[i]))
    for i in [2, 6]:
        assert P.lie_derivative(fields[3], basis[i]) == basis[7]

    x = S.symbols('x0:8')
    c = S.symbols('c0:3')
    y = S.symbols('y0:10')
    variables = x+c+y
    cubic = dict(zip(CUBIC_FREE, x))
    # Gamma of the wedge of the three rows is the Gaussian reference.
    # Every possible cubic coefficient occurs before the four translations.
    quadratic_sections = [0, 1, 3]
    linear_sections = [2, 4, 5, 6]
    graph = S.zeros(3, 8)
    for i, j in enumerate(quadratic_sections):
        graph[i, j] = 1
        graph[i, 7] = c[i]
    for i in range(3):
        for j in linear_sections:
            order = quadratic_sections[:]
            order[i] = j
            sign = (-1)**sum(a > b for k, a in enumerate(order) for b in order[k+1:])
            index = F.CHOICES.index(tuple(sorted(order)))
            graph[i, j] = sign*cubic.get(index, 0)
    gaussian = {i: S.expand(graph[:, list(triple)].det())
                for i, triple in enumerate(F.CHOICES)}
    assert gaussian[1] == 1
    assert {i: gaussian[i] for i in range(56) if degrees[i] == 3 and gaussian[i]} == cubic
    assert all(polynomial(row, gaussian) == 0 for row in rows)
    coefficients = dict(gaussian)
    for variable, row in zip(y, k_rows):
        for i, a in row.items():
            coefficients[i] = S.expand(coefficients[i]+rational(a)*variable)
    assert all(polynomial(row, coefficients) == 0 for row in blocks[5])

    residual = {}
    eliminated_rows = {}
    for degree, source_degree in [(4, 1), (3, 0)]:
        unknown = [i for i, d in enumerate(degrees) if d == source_degree]
        matrix = S.zeros(len(blocks[degree]), len(unknown))
        for rno, row in enumerate(blocks[degree]):
            for (i, j), a in row.items():
                if i == 1 and j in unknown:
                    matrix[rno, unknown.index(j)] += rational(a)
                if j == 1 and i in unknown:
                    matrix[rno, unknown.index(i)] += rational(a)
        pivots = list(matrix.T.rref()[1])
        assert len(pivots) == len(unknown)
        values = S.Matrix([polynomial(row, coefficients) for row in blocks[degree]])
        correction = -matrix[pivots, :].inv()*values[pivots, :]
        for i, a in zip(unknown, correction):
            coefficients[i] = S.expand(coefficients[i]+a)
        actual = [polynomial(row, coefficients) for row in blocks[degree]]
        assert all(actual[i] == 0 for i in pivots)
        residual[degree] = [actual[i] for i in range(len(actual)) if i not in pivots]
        eliminated_rows[degree] = pivots
    for degree in [2, 1, 0]:
        residual[degree] = [polynomial(row, coefficients) for row in blocks[degree]]
    assert [len(residual[d]) for d in [4, 3, 2, 1, 0]] == [14, 34, 30, 16, 4]
    assert all(len(polynomial_row(f, variables)) for fs in residual.values() for f in fs)
    assert all(not f.subs(dict.fromkeys(y, 0)) for fs in residual.values() for f in fs)
    for d in [4, 3, 2, 1, 0]:
        for f in residual[d]:
            assert all(sum(m[:8])+2*sum(m[8:]) == 7-d
                       for m in polynomial_row(f, variables))
    # The previously certified C10 family is a literal subfamily of this
    # full model, not the source of its equations.
    s = S.Symbol('s')
    sample = dict.fromkeys(variables, 0)
    sample.update({x[0]: 1, x[2]: 1, y[0]: s-1})
    assert {i: S.expand(f.subs(sample)) for i, f in coefficients.items()
            if S.expand(f.subs(sample))} == {0: 1, 1: 1, 7: s, 11: 1}
    # For 1*Theta1+B*Theta0+C*Theta2+D*Theta6+E*Theta11+F*Theta7,
    # translation by -D*d removes Theta6 and changes F to F-C*D.
    # The Gaussian quadratic contribution is B*E*Theta7.
    B, C, D, E = S.symbols('B C D E')
    l6 = dict.fromkeys(x+c, 0)
    l6.update({x[0]: B, x[1]: C-D, x[2]: E})
    actual = {i: S.expand(f.subs(l6)) for i, f in gaussian.items()}
    assert {i: f for i, f in actual.items() if f} == {0: B, 1: 1, 2: C-D, 7: B*E, 11: E}
    return {'basis': basis, 'coordinates': coordinates, 'fields': fields,
            'degrees': degrees, 'rows': rows, 'blocks': blocks,
            'translation': translation, 'K': k_rows, 'variables': variables,
            'x': x, 'c': c, 'y': y, 'gaussian': gaussian,
            'coefficients': coefficients, 'residual': residual,
            'eliminated_rows': eliminated_rows}


def transvectant(f, g, r, u, v):
    return S.expand(sum((-1)**i*S.binomial(r, i)*
                        S.diff(f, u, r-i, v, i)*S.diff(g, u, i, v, r-i)
                        for i in range(r+1)))


def equivariant_obstruction(data):
    basis, coordinates, fields = data['basis'], data['coordinates'], data['fields']
    x, y = data['x'], data['y']
    p, z = S.symbols('p0:6'), S.symbols('z0:2')
    a, t = S.symbols('a0:7'), S.symbols('t0:3')
    x_values = [p[0], p[1], 3*p[2]/4+z[0], p[3]/2+2*z[1],
                -p[2]/4+z[0], p[3]/2-2*z[1], -p[5], p[4]]
    y_values = [a[0], a[1]/6, 2*a[2]/15+t[0]/2, 3*a[3]/20-t[1]/8,
                -a[2]/15+t[0], a[4]/15+t[2]/4, -a[3]/10+t[1]/2,
                -a[5]/3, a[4]/5-7*t[2]/4, a[6]]

    def quotient(row):
        result = dict(row)
        for direction, pivot in zip(data['translation'], TRANSLATION_PIVOTS):
            multiple = result.get(pivot, 0)/direction[pivot]
            L.accumulate(result, direction, -multiple)
        assert not any(result.get(i, 0) for i in TRANSLATION_PIVOTS)
        assert set(result) <= set(CUBIC_FREE)
        return result

    k_span = L.Span()
    for i, row in enumerate(data['K']):
        k_span.add(row, i)

    def k_coordinates(row):
        remainder, result = k_span.solve(row)
        assert not remainder
        return result

    for values, symbols, source_rows, indices, projection, dimensions in [
        (x_values, p+z, [{i: 1} for i in CUBIC_FREE], CUBIC_FREE, quotient, [5, 1]),
        (y_values, a+t, data['K'], list(range(10)), k_coordinates, [6, 2])]:
        change = S.Matrix(values).jacobian(symbols)
        assert change.det() != 0
        for field_index in [4, 5, 6]:
            actual = S.zeros(len(symbols))
            for j, row in enumerate(source_rows):
                remainder, image = coordinates.solve(P.sparse_column(P.lie_derivative(
                    fields[field_index], F.linear_combination(basis, row))))
                assert not remainder
                image = projection(image)
                for i, value in image.items():
                    actual[indices.index(i), j] = rational(value)
            expected = S.zeros(len(symbols))
            start = 0
            for n in dimensions:
                for j in range(n+1):
                    if field_index == 4 and j < n:
                        expected[start+j+1, start+j] = n-j
                    if field_index == 5 and j > 0:
                        expected[start+j-1, start+j] = j
                    if field_index == 6:
                        expected[start+j, start+j] = n-2*j
                start += n+1
            assert actual*change == change*expected

    u, v = S.symbols('u v')
    binary = lambda co: sum(co[i]*u**(len(co)-1-i)*v**i for i in range(len(co)))
    sextic, quintic, linear, quadratic = map(binary, [a, p, z, t])
    degree_seven = transvectant(sextic, quintic, 2, u, v)-240*sextic*linear-450*quadratic*quintic
    degree_five = (transvectant(sextic, quintic, 3, u, v)
                   -160*transvectant(sextic, linear, 1, u, v)
                   -60*transvectant(quadratic, quintic, 1, u, v))
    predicted = S.Poly(degree_seven, u, v).coeffs()+S.Poly(degree_five, u, v).coeffs()
    variables = p+z+a+t
    span = L.Span()
    for i, f in enumerate(predicted):
        span.add(polynomial_row(f, variables), i)
    assert len(predicted) == len(span) == 14
    substitution = dict(zip(x, x_values))
    substitution.update(zip(y, y_values))
    actual = [S.expand(f.subs(substitution, simultaneous=True)) for f in data['residual'][4]]
    assert L.rank([polynomial_row(f, variables) for f in actual]) == 14
    assert all(not span.solve(polynomial_row(f, variables))[0] for f in actual)
    return {'X': 'Sym5 + Sym1', 'K': 'Sym6 + Sym2',
            'first_obstruction': 'Sym7 + Sym5', 'equation_count': 14}


def pure_sextic_fiber(data):
    """The entire fixed-K fiber at Theta7 is A3 times the dual numbers."""
    x, c, y = data['x'], data['c'], data['y']
    fixed = dict.fromkeys(y, 0)
    fixed[y[0]] = 1
    top = [S.expand(f.subs(fixed)) for f in data['residual'][4]]
    top_span = L.Span()
    for i, f in enumerate(top):
        top_span.add(polynomial_row(f, x), i)
    assert len(top_span) == 4
    assert all(not top_span.solve(polynomial_row(f, x))[0]
               for f in [x[4], x[6], x[7], x[3]+2*x[5]])
    substitution = dict(fixed)
    substitution.update({x[4]: 0, x[6]: 0, x[7]: 0, x[3]: -2*x[5]})
    variables = c+(x[0], x[1], x[2], x[5])
    residual = {d: [S.expand(f.subs(substitution, simultaneous=True)) for f in fs]
                for d, fs in data['residual'].items()}
    assert not any(residual[4])
    middle = L.Span()
    for i, f in enumerate(residual[3]):
        middle.add(polynomial_row(f, variables), i)
    assert len(middle) == 4
    assert all(not middle.solve(polynomial_row(f, variables))[0]
               for f in list(c)+[x[5]**2])
    # Every remaining monomial lies in (c0,c1,c2,x5^2).  Conversely those
    # four generators are constant rational combinations of degree-3 rows.
    assert all(any(m[:3]) or m[-1] >= 2
               for fs in residual.values() for f in fs
               for m in polynomial_row(f, variables))
    reduced = dict(substitution)
    reduced.update(dict.fromkeys(c, 0))
    reduced[x[5]] = 0
    reduced[x[3]] = 0
    actual = {i: S.expand(f.subs(reduced, simultaneous=True))
              for i, f in data['coefficients'].items()}
    actual = {i: f for i, f in actual.items() if f}
    assert actual == {0: x[0], 1: 1, 2: x[1], 7: 1+x[0]*x[2], 11: x[2]}
    return 'C[x0,x1,x2,epsilon]/(epsilon^2)'


def zero_sextic_fibers(data):
    """All A=0, T!=0 fibers: one semisimple point and three nilpotent points."""
    x, c, y = data['x'], data['c'], data['y']
    ell, m = S.symbols('ell m')
    cases = [
        ('semisimple', {y[3]: -S.Rational(1, 8), y[6]: S.Rational(1, 2)},
         [c[0], c[1]+S.Rational(7, 8), c[2], ell, m]),
        ('nilpotent', {y[2]: S.Rational(1, 2), y[4]: 1},
         [c[0], c[1], m, c[2]-S.Rational(7, 8)+ell**2/3,
          ell*(ell**2-S.Rational(27, 32))]),
    ]
    result = {}
    for name, fixed_K, expected in cases:
        fixed = dict.fromkeys(y, 0)
        fixed.update(fixed_K)
        top_span = L.Span()
        for i, f in enumerate(data['residual'][4]):
            top_span.add(polynomial_row(S.expand(f.subs(fixed)), x), i)
        assert len(top_span) == 6
        assert all(not top_span.solve(polynomial_row(f, x))[0]
                   for f in [x[0], x[1], x[2]-x[4], x[3]+x[5], x[6], x[7]])
        substitution = dict.fromkeys(x+y, 0)
        substitution.update(fixed_K)
        substitution.update({x[2]: ell, x[4]: ell, x[3]: 2*m, x[5]: -2*m})
        equations = [S.expand(f.subs(substitution, simultaneous=True))
                     for fs in data['residual'].values() for f in fs]
        equations = list(dict.fromkeys(f for f in equations if f))
        variables = c+(ell, m)
        actual = S.groebner(equations, *variables, order='grevlex', domain=S.QQ)
        target = S.groebner(expected, *variables, order='grevlex', domain=S.QQ)
        assert all(not actual.reduce(f)[1] for f in expected)
        assert all(not target.reduce(f)[1] for f in equations)
        result[name] = [str(f) for f in expected]
    assert S.gcd(ell*(ell**2-S.Rational(27, 32)), 3*ell**2-S.Rational(27, 32)) == 1
    # The semisimple point is (-27/64)*beta4(-32/27).
    sample = dict.fromkeys(data['variables'], 0)
    sample.update({y[3]: -S.Rational(1, 8), y[6]: S.Rational(1, 2), c[1]: -S.Rational(7, 8)})
    actual = {i: S.expand(f.subs(sample)) for i, f in data['coefficients'].items()}
    expected = {1: 1, 14: S.Rational(7, 8), 15: S.Rational(1, 2),
                23: -S.Rational(3, 8), 31: -S.Rational(1, 8), 38: S.Rational(1, 2),
                44: -S.Rational(27, 64), 54: -S.Rational(81, 64)}
    assert {i: f for i, f in actual.items() if f} == expected
    # Rational representative of the two conjugate extra nilpotent points.
    sample = dict.fromkeys(data['variables'], 0)
    sample.update({x[2]: 1, x[4]: 1, c[2]: S.Rational(19, 27),
                   y[2]: S.Rational(16, 27), y[4]: S.Rational(32, 27)})
    actual = {i: S.expand(f.subs(sample)) for i, f in data['coefficients'].items()}
    assert {i: Q(str(f)) for i, f in actual.items() if f} == NEW_QUARTIC_POINT
    return result


def new_quartic_component(data):
    basis, fields = data['basis'], data['fields']
    q = F.linear_combination(basis, NEW_QUARTIC_POINT)
    assert not any(P.linearized(q, q))
    image, orbit = L.Span(), L.Span()
    for i, b in enumerate(basis):
        image.add(P.sparse_column(P.linearized(q, b)), i)
    for i, field in enumerate(fields):
        orbit.add(P.sparse_column(P.lie_derivative(field, q)), i)
    assert len(image) == 49 and len(orbit) == 7
    assert orbit.relations == [{5: 1, 3: -1}]
    assert not orbit.add(P.sparse_column(q), 8)[0]
    assert P.badd(P.lie_derivative(fields[6], q),
                  P.lie_derivative(fields[7], q), Q(1, 5)) == P.badd(F.zero(), q, 2)
    assert P.evaluate(V.R.pfaffian(q), [1, 0, 0, 0, 0, 0]) == Q(-32, 243)
    return {'full_Jacobi_rank': 49, 'full_tangent_dimension': 7,
            'G_orbit_dimension': 7, 'H_orbit_dimension': 7,
            'stabilizer_Lie_generator': 'f - partial_d',
            'full_stabilizer': 'Ga', 'new_full_component_dimension': 7}


def export_singular(data, destination):
    variables = data['variables']
    def fmt(poly):
        return '+'.join('('+str(a)+')'+''.join('*'+str(v)+'^'+str(e)
                        for v, e in zip(variables, m) if e)
                        for m, a in S.Poly(poly, *variables).terms()) or '0'
    equations = [f for d in [4, 3, 2, 1, 0] for f in data['residual'][d]]
    source = '// Exact full quartic chart after scalar and translation factors.\n'
    source += 'ring r=0,('+','.join(map(str, variables))+'),dp;\n'
    source += 'ideal J='+','.join(map(fmt, equations))+';\n'
    source += '// The rank-four open is the union of y0 != 0, ..., y9 != 0.\n'
    Path(destination).write_text(source)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--export-singular', help='Write the exact 98 equations to an untracked work file')
    args = parser.parse_args()
    data = model()
    equivariant_obstruction(data)
    pure_sextic_fiber(data)
    zero_sextic_fibers(data)
    new_quartic_component(data)
    if args.export_singular:
        export_singular(data, args.export_singular)
    print('PASS: exact full quartic chart = Gm x A4 x X21; 98 equations; '
          'first 14 equations = two transvectant identities; '
          'pure-sextic fiber A3 x dual numbers; all zero-sextic fibers; '
          'new smooth quartic component of dimension seven; full exhaustion remains open.')
