#!/usr/bin/env python3
"""Exact lower corrections over the non-Gaussian cubic highest strata.

The full 43 lower directions and all parameter values are retained.
Smith forms, exact fiber ideals, a boundary radical certificate, and
positive full normal models certify three new components and all
non-Gaussian cubic highest fibers.  Gaussian highest fibers are separate.
"""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import json
import re
import shutil
import subprocess
import tempfile
import sympy as S
from sympy.matrices.normalforms import smith_normal_form

import verify_fourfold_cubic_classification as C
import verify_fourfold_rank_two_local as W

F, L, P, V = C.F, C.L, C.P, C.V
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fourfold_cubic_boundary.json'
NEW_POINTS = {
    'C3_8_a': {2: 1, 6: 2, 17: S.Rational(-1, 2), 25: S.Rational(3, 4), 41: 1},
    'C3_8_b': {2: 1, 6: S.Rational(1, 4), 14: S.Rational(-1, 4),
               31: 1, 51: S.Rational(-1, 2), 52: -2},
    'C3_7_ng': {2: 1, 6: 1, 5: -4, 8: 3, 16: 11, 24: 1,
                20: -6, 32: -9, 39: 1, 40: 8, 44: -5, 54: 1},
}


def rational(value):
    return S.Rational(str(value))


def polynomial(row, coefficients):
    return S.expand(sum(rational(a)*coefficients.get(i, 0)*coefficients.get(j, 0)
                        for (i, j), a in row.items()))


def base_model():
    basis, coordinates, fields = F.model()
    degrees = [V.degree(b) for b in basis]
    indices = {d: [i for i, e in enumerate(degrees) if d == e] for d in range(5)}
    rows = L.reduced_rows(F.coefficient_equations(basis))
    assert len(rows) == 128
    blocks = {d: [] for d in range(6)}
    for row in rows:
        weights = {degrees[i]+degrees[j]-1 for i, j in row}
        assert len(weights) == 1
        blocks[weights.pop()].append(row)
    assert [len(blocks[d]) for d in range(6)] == [4, 16, 30, 40, 30, 8]
    assert [len(indices[d]) for d in range(4)] == [6, 16, 21, 12]
    return dict(basis=basis, coordinates=coordinates, fields=fields,
                degrees=degrees, indices=indices, rows=rows, blocks=blocks)


def jacobi_matrix(data, highest, degree):
    variables = S.symbols('w0:'+str(len(data['indices'][degree])))
    coefficients = highest | dict(zip(data['indices'][degree], variables))
    equations = [polynomial(row, coefficients) for row in data['blocks'][degree+2]]
    return S.Matrix(equations).jacobian(variables)


def translation_matrix(data, highest):
    columns = []
    for field in data['fields'][:4]:
        result = {}
        for i, coefficient in highest.items():
            remainder, row = data['coordinates'].solve(P.sparse_column(
                P.lie_derivative(field, data['basis'][i])))
            assert not remainder
            for j, value in row.items():
                result[j] = result.get(j, 0)+coefficient*rational(value)
        columns.append(S.Matrix([result.get(i, 0) for i in data['indices'][2]]))
    return S.Matrix.hstack(*columns)


def fixed_fiber(data, highest, parameters=()):
    """Use all 43 lower coefficients before exact linear elimination.

    The product factor consists of an explicitly selected subgroup of
    actual translations, rather than formal coordinate changes.
    """
    top = jacobi_matrix(data, highest, 2)
    kernel = top.nullspace()
    translations = translation_matrix(data, highest)
    translation_columns = list(translations.rref()[1])
    span = translations[:, translation_columns]
    assert top*span == S.zeros(top.rows, span.cols)
    normal = []
    for column in kernel:
        candidate = span.row_join(column)
        if candidate.rank() > span.cols:
            normal.append(column)
            span = candidate
    assert span.cols == len(kernel)
    z = list(S.symbols('z0:'+str(len(normal))))
    quadratic = sum((coordinate*column for coordinate, column in zip(z, normal)),
                    S.zeros(21, 1))
    coefficients = highest | dict(zip(data['indices'][2], quadratic))
    elimination = []
    for degree in [1, 0]:
        matrix = jacobi_matrix(data, highest, degree)
        pivot_columns = list(matrix.rref()[1])
        pivot_rows = list(matrix[:, pivot_columns].T.rref()[1])
        free_columns = [i for i in range(matrix.cols) if i not in pivot_columns]
        free_variables = list(S.symbols('w'+str(degree)+'_0:'+str(len(free_columns))))
        z += free_variables
        rhs = S.Matrix([polynomial(row, coefficients) for row in data['blocks'][degree+2]])
        values = S.zeros(matrix.cols, 1)
        for i, variable in zip(free_columns, free_variables):
            values[i] = variable
        solved = -matrix[pivot_rows, pivot_columns].inv()*(
            rhs[pivot_rows, :]+matrix[pivot_rows, :]*values)
        for i, value in zip(pivot_columns, solved):
            values[i] = S.factor(value)
        coefficients.update(zip(data['indices'][degree], values))
        assert all(S.cancel(polynomial(data['blocks'][degree+2][i], coefficients)) == 0
                   for i in pivot_rows)
        elimination.append({'degree': degree, 'rank': len(pivot_columns),
                            'pivot_rows': pivot_rows, 'pivot_columns': pivot_columns,
                            'pivot_determinant': S.factor(
                                matrix[pivot_rows, pivot_columns].det(method='domain-ge'))})
    equations = list(dict.fromkeys(S.factor(polynomial(row, coefficients))
                                  for row in data['rows']))
    equations = [f for f in equations if f]
    domain = S.QQ.frac_field(*parameters) if parameters else S.QQ
    gb = S.groebner(equations, *z, order='grevlex', domain=domain)
    return dict(translation_columns=translation_columns,
                translation_dimension=len(translation_columns),
                quadratic_normal=[{i: column[j] for j, i in enumerate(data['indices'][2])
                                   if column[j]} for column in normal],
                variables=z, equations=equations, groebner=gb,
                coefficients={i: f for i, f in coefficients.items() if f},
                elimination=elimination)


def b4_boundary(singular):
    data = C.model()
    x = list(data['x'])
    fmt = C.singular_polynomial
    source = []
    for dimension in [4, 5]:
        parameters = data['parameters'+str(dimension)]
        variables = parameters+x
        source += ['ring r'+str(dimension)+'=0,('+','.join(map(str, variables))+'),dp;',
                   'ideal Gr='+','.join(fmt(a-b, variables) for a, b in
                                       zip(x, data['map'+str(dimension)]))+';',
                   'ideal K=eliminate(Gr,'+'*'.join(map(str, parameters))+');']
    source += ['ring r=0,('+','.join(map(str, x))+'),dp;',
               'ideal I=std(imap(r4,K));ideal B=std(imap(r5,K));']
    matrix = S.zeros(12, 4)
    for column, field in enumerate(data['fields'][4:]):
        for j, i in enumerate(C.CUBIC):
            remainder, row = data['coordinates'].solve(P.sparse_column(
                P.lie_derivative(field, data['basis'][i])))
            assert not remainder
            for k, value in row.items():
                matrix[C.CUBIC.index(k), column] += rational(value)*x[j]
    source += ['matrix OM[12][4]='+','.join(fmt(matrix[i, j], x)
                                          for i in range(12) for j in range(4))+';',
               'ideal O=minor(OM,4);ideal J=std(I+O);',
               'print("BOUNDARYDIM="+string(dim(J)));print("BOUNDARYGB="+string(size(J)));',
               'ideal N=reduce(B,J);print("B5REMAINDER="+string(size(N)));',
               'int i;int sq=0;int cu=0;for(i=1;i<=size(N);i++){',
               'if(reduce(N[i]^2,J)!=0){sq++;}if(reduce(N[i]^3,J)!=0){cu++;}}',
               'print("B5SQUAREFAIL="+string(sq));print("B5CUBEFAIL="+string(cu));',
               'ideal T=I;']
    for j, i in enumerate(C.CUBIC):
        if i not in [0, 2, 6, 11]:
            source += ['T=subst(T,'+str(x[j])+',0);']
    source += ['T=std(T);ideal E=std(ideal(x5,(x1+x4)*(x1+2*x4)));',
               'if(size(reduce(T,E))!=0 || size(reduce(E,T))!=0){ERROR("wrong intersection");}',
               'print("PASS_CUBIC_BOUNDARY");quit;']
    with tempfile.TemporaryDirectory(prefix='cubic-boundary-') as temporary:
        path = Path(temporary)/'verify.sing'
        path.write_text('\n'.join(source))
        result = subprocess.run([singular, '-q', str(path)], capture_output=True,
                                text=True, timeout=120)
    output = result.stdout+result.stderr
    assert result.returncode == 0 and 'PASS_CUBIC_BOUNDARY' in output, output
    assert not re.search(r'^\s*\?|\berror\b', output, re.I | re.M), output
    values = {a: int(b) for a, b in re.findall(r'^(\w+)=(-?\d+)$', output, re.M)}
    assert values == {'BOUNDARYDIM': 3, 'BOUNDARYGB': 79, 'B5REMAINDER': 40,
                      'B5SQUAREFAIL': 0, 'B5CUBEFAIL': 0}, values
    return dict(computation=values, intersection_with_L4='(E,(C+D)*(C+2D))',
                non_Gaussian_boundary_ratios=['-1', '-1/2'],
                Gaussian_boundary='Levi orbit of Theta0, and zero')


def full_weighted_slice(data, point, active_normal_indices=None):
    """Exact positive normal model, retaining the full 56-dimensional space."""
    point = {i: V.Q(str(v)) for i, v in point.items() if v}
    basis, coordinates, fields = data['basis'], data['coordinates'], data['fields']
    q = F.linear_combination(basis, point)
    assert not any(P.linearized(q, q))
    image, orbit = L.Span(), L.Span()
    orbit_rows = []
    for i, b in enumerate(basis):
        image.add(P.sparse_column(P.linearized(q, b)), i)
    for i, field in enumerate(fields):
        remainder, row = coordinates.solve(P.sparse_column(P.lie_derivative(field, q)))
        assert not remainder
        if orbit.add(row, i)[0]:
            orbit_rows.append(row)
    g_dimension = len(orbit)
    if orbit.add(point, 8)[0]:
        orbit_rows.append(point)
    h_dimension = len(orbit)
    normals = []
    for row in image.relations:
        if orbit.add(row, 20+len(normals))[0]:
            normals.append(row)
    assert L.rank([{i: V.Q(1)} for i in image.selected]+orbit_rows+normals) == 56
    diagonal = []
    for field in fields[6:8]:
        values = []
        for i, b in enumerate(basis):
            remainder, row = coordinates.solve(P.sparse_column(P.lie_derivative(field, b)))
            assert not remainder and set(row) <= {i}
            values.append(rational(row.get(i, 0)))
        diagonal.append(values)
    possibilities = S.Matrix([[1, diagonal[0][i], diagonal[1][i]] for i in point]).nullspace()
    assert len(possibilities) == 1
    action = possibilities[0]
    weights = [action[0]+action[1]*diagonal[0][i]+action[2]*diagonal[1][i]
               for i in range(56)]
    normal_weights = []
    for row in normals:
        ws = {weights[i] for i in row}
        assert len(ws) == 1
        normal_weights.append(ws.pop())
    all_normals = normals
    all_normal_weights = normal_weights
    if active_normal_indices is not None:
        normals = [normals[i] for i in active_normal_indices]
        normal_weights = [normal_weights[i] for i in active_normal_indices]
    assert all(w > 0 for w in normal_weights) or all(w < 0 for w in normal_weights)
    scale = normal_weights[0]
    weights = [Fraction(str(w/scale)) for w in weights]
    normal_weights = [Fraction(str(w/scale)) for w in normal_weights]
    positive = [i for i in image.selected if weights[i] > 0]
    rows = [{i: V.Q(1)} for i in positive]+normals
    ws = [weights[i] for i in positive]+normal_weights
    polys = [q]+[F.linear_combination(basis, row) for row in rows]
    equations = []
    for row in L.reduced_rows(F.coefficient_equations(polys)):
        restricted = {}
        for monomial, coefficient in row.items():
            key = tuple(i-1 for i in monomial if i)
            L.accumulate(restricted, {key: V.Q(coefficient)}, 1)
        if restricted:
            equations.append(restricted)
    images = list(range(len(positive)))
    pivots, residual = {}, []
    for equation in equations:
        row = equation.copy()
        while True:
            i = next((i for i in images if row.get((i,), 0)), None)
            if i is None:
                if row:
                    residual.append(row)
                break
            value = row[i,]
            if i not in pivots:
                pivots[i] = {m: a/value for m, a in row.items()}
                break
            L.accumulate(row, pivots[i], -value)
    assert len(pivots) == len(images)
    for i in reversed(images):
        for j in images:
            if i != j and pivots[j].get((i,), 0):
                L.accumulate(pivots[j], pivots[i], -pivots[j][i,])
    for row in list(pivots.values())+residual:
        assert len({sum(ws[i] for i in monomial) for monomial in row}) == 1
    substitutions = {i: {(j,): V.Q(1)}
                     for j, i in enumerate(range(len(images), len(rows)))}
    cache = {}
    for i in sorted(images, key=lambda i: (ws[i], i)):
        row = pivots[i].copy()
        del row[i,]
        assert all(ws[j] < ws[i] for monomial in row for j in monomial)
        substitutions[i] = {m: -a for m, a in W.evaluate_quadratic(row, substitutions, cache).items()}
    assert all(not W.evaluate_quadratic(row, substitutions, cache) for row in pivots.values())
    remaining = L.reduced_rows([W.evaluate_quadratic(row, substitutions, cache) for row in residual])
    variables = S.symbols('n0:'+str(len(normals)))
    expression = lambda row: S.expand(sum(rational(a)*S.prod(variables[i] for i in monomial)
                                           for monomial, a in row.items()))
    actual = [expression(row) for row in remaining]
    gb = S.groebner(actual, *variables, order='grevlex', domain=S.QQ)
    graph = {i: {(): V.Q(a)} for i, a in point.items()}
    for j, row in enumerate(rows):
        for i, coefficient in row.items():
            L.accumulate(graph.setdefault(i, {}), substitutions[j], coefficient)
    coordinate_map = {i: expression(row) for i, row in graph.items() if row}
    full = [polynomial(row, coordinate_map) for row in data['rows']]
    assert all(not gb.reduce(f)[1] for f in full)
    check_gb = S.groebner(full, *variables, order='grevlex', domain=S.QQ)
    assert all(not check_gb.reduce(f)[1] for f in actual)
    reduced_graph = {i: S.expand(gb.reduce(value)[1]) for i, value in coordinate_map.items()}
    reduced_graph = {i: value for i, value in reduced_graph.items() if value}
    return dict(tangent=56-len(image), G=g_dimension, H=h_dimension,
                normals=normals, weights=normal_weights,
                all_normals=all_normals, all_normal_weights=all_normal_weights,
                groebner=[p.as_expr() for p in gb.polys],
                coordinates=reduced_graph, variables=variables,
                full_image_Euler_indices=image.selected,
                positive_image_Euler_indices=positive)


def normalize_quartic(quartic_data, point):
    """Recover the exact (X,C,K) coordinates using actual translations."""
    import verify_fourfold_quartic_classification as Q
    q = F.linear_combination(quartic_data['basis'],
                             {i: Fraction(str(S.sympify(a)/S.sympify(point[1])))
                              for i, a in point.items() if a})
    _, row = quartic_data['coordinates'].solve(P.sparse_column(q))
    translations = [-row.get(12, 0), row.get(3, 0), row.get(4, 0)/2, -row.get(6, 0)]
    for field, value in zip(quartic_data['fields'][:4], translations):
        q = F.exp_action(field, q, Fraction(str(value)))
    remainder, row = quartic_data['coordinates'].solve(P.sparse_column(q))
    assert not remainder and row.get(1, 0) == 1
    assert all(not row.get(i, 0) for i in Q.TRANSLATION_PIVOTS)
    x, c, y = quartic_data['x'], quartic_data['c'], quartic_data['y']
    x_values = {variable: rational(row.get(i, 0)) for variable, i in zip(x, Q.CUBIC_FREE)}
    quadratic_indices = [i for i, degree in enumerate(quartic_data['degrees']) if degree == 2]
    expressions = [S.expand(quartic_data['coefficients'][i].subs(x_values))
                   for i in quadratic_indices]
    matrix = S.Matrix(expressions).jacobian(c+y)
    constant = S.Matrix([f.subs(dict.fromkeys(c+y, 0)) for f in expressions])
    target = S.Matrix([rational(row.get(i, 0)) for i in quadratic_indices])-constant
    solution = matrix.gauss_jordan_solve(target)[0]
    substitution = x_values | dict(zip(c+y, solution))
    assert all(S.expand(f.subs(substitution))-rational(row.get(i, 0)) == 0
               for i, f in quartic_data['coefficients'].items())
    u, v = S.symbols('u v')
    a = S.symbols('a0:7'); t = S.symbols('t0:3')
    y_values = [a[0], a[1]/6, 2*a[2]/15+t[0]/2, 3*a[3]/20-t[1]/8,
                -a[2]/15+t[0], a[4]/15+t[2]/4, -a[3]/10+t[1]/2,
                -a[5]/3, a[4]/5-7*t[2]/4, a[6]]
    values = S.Matrix(y_values).jacobian(a+t).inv()*S.Matrix([substitution[w] for w in y])
    av, tv = list(values[:7]), list(values[7:])
    xv = [substitution[w] for w in x]
    pv = [xv[0], xv[1], xv[2]-xv[4], xv[3]+xv[5], xv[7], -xv[6]]
    lv = [(xv[2]+3*xv[4])/4, (xv[3]-xv[5])/4]
    binary = lambda co: S.expand(sum(co[i]*u**(len(co)-1-i)*v**i for i in range(len(co))))
    return dict(A=binary(av), T=binary(tv), P=binary(pv), L=binary(lv),
                coordinates=substitution, translations=translations)


def smith_profile(matrix, parameter, expected_rank, expected_factors):
    diagonal = smith_normal_form(matrix, domain=S.QQ.poly_ring(parameter))
    entries = [diagonal[i, i] for i in range(min(diagonal.shape)) if diagonal[i, i]]
    factors = [S.Poly(f, parameter, domain=S.QQ).monic().as_expr()
               for f in entries if S.degree(f, parameter) > 0]
    expected = [S.Poly(f, parameter, domain=S.QQ).monic().as_expr()
                for f in expected_factors]
    assert len(entries) == expected_rank
    assert factors == expected, (factors, expected)
    return dict(rank=expected_rank, nonunit_invariant_factors=list(map(S.factor, factors)))


def highest_cover(data):
    b, c, d, e, s = S.symbols('B C D E s')
    indices = [0, 2, 6, 11]
    highest = dict(zip(indices, [b, c, d, e]))
    assert all(polynomial(row, highest) == 0 for row in data['rows'])
    f_action = S.zeros(4)
    for j, i in enumerate(indices):
        remainder, row = data['coordinates'].solve(P.sparse_column(
            P.lie_derivative(data['fields'][5], data['basis'][i])))
        assert not remainder and set(row) <= set(indices)
        for k, value in row.items():
            f_action[indices.index(k), j] = rational(value)
        remainder, row = data['coordinates'].solve(P.sparse_column(
            P.lie_derivative(data['fields'][6], data['basis'][i])))
        assert not remainder and row == {i: [5, 3, 3, 1][j]}
    assert f_action**3 == S.zeros(4)
    transformed = (S.eye(4)+s*f_action+s*s*f_action*f_action/2)*S.Matrix([b, c, d, e])
    assert all(S.expand(actual-expected) == 0 for actual, expected in zip(
        transformed, [b+s*(c-d)+s*s*e, c+s*e, d-s*e, e]))
    q = F.linear_combination(data['basis'], highest)
    pf = V.R.pfaffian(q)
    a0, b0, c0, d0, e0, f0 = S.symbols('a b c d e f')
    coordinates = [a0, b0, c0, d0, e0, f0]
    actual = S.expand(sum(value*S.prod(z**power for z, power in zip(coordinates, monomial))
                          for monomial, value in pf.items()))
    assert S.expand(actual-(b*e+c*d)*(a0*c0-b0*b0)**3) == 0
    return dict(Borel_generator=f_action.tolist(),
                highest_Pfaffian='(B*E+C*D)*(a*c-b^2)^3',
                non_Gaussian_condition='B*E+C*D != 0',
                cover=['qt, 1+t^2 != 0', 'qE', 'qr, r != 0,1', 'qB', 'qS'],
                Gaussian_intersection_representatives=[
                    {0: -1, 2: 1, 6: 1, 11: 1}, {11: 1}, {2: 1}, {6: 1}, {0: 1}, {}])


def uniform_smith(data):
    t, r = S.symbols('t r')
    qt, qr = {0: 1, 2: t, 6: t, 11: 1}, {2: 1, 6: r}
    result = {'qt': {}, 'qr': {}}
    delta = t*t+1
    for degree, rank, factors in [(0, 6, []), (1, 16, [delta, delta]),
                                  (2, 16, [delta, delta])]:
        result['qt'][degree] = smith_profile(jacobi_matrix(data, qt, degree), t, rank, factors)
    result['qt']['translations'] = smith_profile(translation_matrix(data, qt), t, 4, [t])
    normal = {5: -t, 8: t, 9: 3, 14: -1, 15: -1, 16: 3*t}
    column = S.Matrix([normal.get(i, 0) for i in data['indices'][2]])
    assert (jacobi_matrix(data, qt, 2)*column).applyfunc(S.expand) == S.zeros(30, 1)
    result['qt']['whole_quadratic_kernel'] = smith_profile(
        translation_matrix(data, qt).row_join(column), t, 5, [t])
    square = S.Matrix([polynomial(row, normal) for row in data['blocks'][3]])
    result['qt']['square_obstruction'] = smith_profile(
        jacobi_matrix(data, qt, 1).row_join(square), t, 17, [delta, delta, t*delta])
    result['qt']['full_fixed_fiber'] = 'A4 times dual numbers, t*(1+t^2) != 0'
    for degree, rank, factors in [
        (0, 6, [r+2]),
        (1, 16, [r, r*(r-2)*(r+1)*(8*r-3)]),
        (2, 15, [r-1, r*(r-1)*(7*r-4)])]:
        result['qr'][degree] = smith_profile(jacobi_matrix(data, qr, degree), r, rank, factors)
    result['qr']['translations'] = smith_profile(translation_matrix(data, qr), r, 4, [r+1])
    first = {5: -S.Rational(1, 3), 8: r/3, 16: 1}
    second = {14: -r, 31: 1}
    normal_matrix = S.Matrix([[first.get(i, 0), second.get(i, 0)]
                             for i in data['indices'][2]])
    assert (jacobi_matrix(data, qr, 2)*normal_matrix).applyfunc(S.expand) == S.zeros(30, 2)
    result['qr']['whole_quadratic_kernel'] = smith_profile(
        translation_matrix(data, qr).row_join(normal_matrix), r, 6, [r+1])
    return result


def uniform_qr_ideal(data):
    r = S.Symbol('r')
    result = fixed_fiber(data, {2: 1, 6: r}, (r,))
    u, v = result['variables']
    exceptional = r*(r-1)*(r+1)*(r-2)*(r+2)*(8*r-3)*(7*r-4)*(3*r-1)*(29*r-12)
    expected = {(3, 0): S.Integer(1), (2, 1): S.Integer(1),
                (1, 1): r*r+7*r-4, (0, 2): 4*r-1}

    def remove_units(poly):
        _, factors = S.factor_list(S.Poly(poly, r, domain=S.QQ).as_expr(), r)
        product = S.prod(f**power for f, power in factors
                         if S.rem(exceptional, f, r) != 0)
        return S.Poly(product, r, domain=S.QQ).monic().as_expr()

    coefficients = {}
    for equation in result['equations']:
        terms = S.Poly(equation, u, v).terms()
        assert len(terms) == 1
        monomial, coefficient = terms[0]
        numerator, denominator = S.fraction(S.factor(coefficient))
        assert remove_units(denominator) == 1
        coefficients.setdefault(monomial, []).append(numerator)
    actual = {monomial: remove_units(S.gcd_list(values))
              for monomial, values in coefficients.items()}

    def contains(monomial, coefficient, ideal):
        divisors = [value for powers, value in ideal.items()
                    if all(a <= b for a, b in zip(powers, monomial))]
        if not divisors:
            return False
        return S.rem(remove_units(coefficient), remove_units(S.gcd_list(divisors)), r) == 0

    assert all(contains(m, c, expected) for m, c in actual.items())
    assert all(contains(m, c, actual) for m, c in expected.items())
    assert S.gcd(r*r+7*r-4, exceptional) == 1
    assert S.gcd(4*r-1, exceptional) == 1
    assert S.gcd(r*r+7*r-4, 4*r-1) == 1
    expected_pivots = [
        1500000*r**8*(r-2)*(r+1)*(r+2)*(3*r-1)*(8*r-3),
        -1440*r**3*(r-1)*(r+2)*(29*r-12)]
    assert all(S.expand(item['pivot_determinant']-expected_pivots[i]) == 0
               for i, item in enumerate(result['elimination']))
    return dict(localization_polynomial=S.factor(exceptional),
                ideal=[u**3, u*u*v, (r*r+7*r-4)*u*v, (4*r-1)*v*v],
                monomial_coefficient_gcds={str(m): S.factor(c) for m, c in actual.items()},
                elimination=result['elimination'], quadratic_normal=result['quadratic_normal'],
                coordinates=result['coefficients'],
                extra_geometric_parameter='r=1/4',
                extra_nilpotent_parameters='r^2+7*r-4=0',
                generic_length=4, exceptional_Artin_length=5)


def same_ideal(actual, expected, variables):
    first = S.groebner(actual, *variables, order='grevlex', domain=S.QQ)
    second = S.groebner(expected, *variables, order='grevlex', domain=S.QQ)
    assert all(not first.reduce(S.expand(f))[1] for f in expected)
    assert all(not second.reduce(S.expand(f))[1] for f in actual)


def special_fibers(data):
    cases = {
        'q0': {0: 1, 11: 1}, 'qE': {2: 1, 6: 1, 11: 1},
        'qB': {0: 1, 2: 1, 6: 1}, 'qS': {2: 1, 6: 1},
        'qminus1': {2: 1, 6: -1}, 'q2': {2: 1, 6: 2},
        'q3over8': {2: 1, 6: S.Rational(3, 8)},
        'q4over7': {2: 1, 6: S.Rational(4, 7)},
        'qminus2': {2: 1, 6: -2},
        'q1over3': {2: 1, 6: S.Rational(1, 3)},
        'q12over29': {2: 1, 6: S.Rational(12, 29)},
        'q1over4': {2: 1, 6: S.Rational(1, 4)},
    }
    output, raw = {}, {}
    for name, highest in cases.items():
        result = fixed_fiber(data, highest)
        z = result['variables']
        if name == 'q0':
            expected = [z[1]**3]
        elif name == 'qE':
            expected = [z[0]**2]
        elif name == 'qB':
            u, v = z
            expected = [32*u**3-21*u*u*v-1056*u*v*v+725*v**3,
                        995*u*u*v*v-3107*v**4, 995*u*v**3-1549*v**4, v**5]
        elif name == 'qS':
            u, v, w, eta = z
            expected = [(u-11*v)*(u-2*v)*(4*u+v)*(4*u+37*v),
                        (u-2*v)*w, u*eta, v*eta, w*eta, eta**2]
        elif name == 'qminus1':
            a, u, v, b = z
            expected = [u**3, a*v, u*v, v*v, b*u]
        elif name == 'q2':
            u, v, w = z
            expected = [u*v, v*v, w*u, u**3+S.Rational(1053, 256)*w*v]
        elif name == 'q3over8':
            expected = [a*b for i, a in enumerate(z) for b in z[i:]]
        elif name == 'q4over7':
            u, v, w = z
            expected = [u**3, u*v, v*v, u*w, v*w, w*w]
        elif name == 'qminus2':
            u, v, w = z
            expected = [u**3, u*v, v*v, w*v]
        elif name == 'q1over4':
            u, v = z
            expected = [u**3, u*v]
        else:
            u, v = z
            expected = [u**3, u*v, v*v]
        same_ideal(result['equations'], expected, z)
        expected_translation = 3 if name in ['q0', 'qminus1'] else 4
        assert result['translation_dimension'] == expected_translation
        gb = result['groebner']
        reduced = {i: S.expand(gb.reduce(S.sympify(f))[1])
                   for i, f in result['coefficients'].items()}
        reduced = {i: f for i, f in reduced.items() if f}
        assert all(not gb.reduce(polynomial(row, reduced))[1] for row in data['rows'])
        raw[name] = result
        output[name] = dict(highest=highest, translation_dimension=expected_translation,
                            quadratic_normal=result['quadratic_normal'], variables=z,
                            ideal=expected, groebner=[p.as_expr() for p in gb.polys],
                            coordinates=reduced, elimination=result['elimination'])
    return output, raw


def point_certificate(data, point):
    point = {i: V.Q(str(value)) for i, value in point.items() if value}
    q = F.linear_combination(data['basis'], point)
    assert all(polynomial(row, point) == 0 for row in data['rows'])
    image, orbit = L.Span(), L.Span()
    for i, b in enumerate(data['basis']):
        image.add(P.sparse_column(P.linearized(q, b)), i)
    for i, field in enumerate(data['fields']):
        remainder, row = data['coordinates'].solve(P.sparse_column(P.lie_derivative(field, q)))
        assert not remainder
        orbit.add(row, i)
    g = len(orbit)
    stabilizer = list(orbit.relations)
    orbit.add(point, 8)
    return dict(point=point, full_tangent_dimension=56-len(image), G_orbit_dimension=g,
                H_orbit_dimension=len(orbit), Lie_stabilizer=stabilizer,
                independent_Jacobi_directions=image.selected,
                Pfaffian_nonzero=bool(V.R.pfaffian(q)))


def new_components(data, fibers):
    output = {}
    for name, expected in [('C3_8_a', (8, 8, 8)), ('C3_8_b', (8, 7, 8)),
                           ('C3_7_ng', (7, 7, 7))]:
        info = point_certificate(data, NEW_POINTS[name])
        assert (info['full_tangent_dimension'], info['G_orbit_dimension'],
                info['H_orbit_dimension']) == expected
        assert info['Pfaffian_nonzero']
        output[name] = info
    assert output['C3_8_a']['Lie_stabilizer'] == []
    assert output['C3_8_b']['Lie_stabilizer'] == [{7: 1, 6: V.Q(-5, 3)}]
    assert output['C3_7_ng']['Lie_stabilizer'] == [{5: 1, 2: 2}]
    for name, weights in [('C3_8_a', {3: 3, 1: 3}),
                          ('C3_8_b', {3: 3, 2: 0, 1: -3}),
                          ('C3_7_ng', {3: 3, 2: 2, 1: 1, 0: 0})]:
        for i in NEW_POINTS[name]:
            remainder, row = data['coordinates'].solve(P.sparse_column(
                P.lie_derivative(data['fields'][6], data['basis'][i])))
            assert not remainder and row == ({i: weights[data['degrees'][i]]}
                                            if weights[data['degrees'][i]] else {})
    for name, stabilizer, scalar_condition in [
        ('C3_8_a', 'mu3', 'all nonzero scalar multiples are G-isomorphic'),
        ('C3_8_b', 'Gm', 'lambda*p_b is G-isomorphic to mu*p_b iff lambda=mu'),
        ('C3_7_ng', 'Ga generated by f+2*partial_c', 'all nonzero scalar multiples are G-isomorphic')]:
        output[name]['full_general_stabilizer'] = stabilizer
        output[name]['general_isomorphism'] = scalar_condition
    # Match the new points to the complete fixed-highest models.
    for fiber, values, name in [('q2', [0, 0, 1], 'C3_8_a'),
                                ('q1over4', [0, 1], 'C3_8_b'),
                                ('qS', [11, 1, 0, 0], 'C3_7_ng')]:
        result = fibers[fiber]
        substitution = dict(zip(result['variables'], values))
        actual = {i: S.expand(S.sympify(f).subs(substitution))
                  for i, f in result['coefficients'].items()}
        assert {i: f for i, f in actual.items() if f} == NEW_POINTS[name]
    return output


def boundary_connections(data, fibers):
    import verify_fourfold_quartic_classification as Q
    quartic_data = Q.model()
    symmetric = fibers['qS']
    z = symmetric['variables']
    points = {}
    for name, values in [('Squarter', [-S.Rational(1, 4), 1, 0, 0]),
                         ('S37quarter', [-S.Rational(37, 4), 1, 0, 0]),
                         ('Splane', [2, 1, 0, 0])]:
        substitution = dict(zip(z, values))
        points[name] = {i: S.expand(S.sympify(f).subs(substitution))
                        for i, f in symmetric['coefficients'].items()}
    points['rminus2'] = {2: 1, 6: -2, 42: 1}
    sample_values = {'rminus2': [S.Rational(3, 4), 1],
                     'Squarter': [-S.Rational(35, 256)],
                     'S37quarter': [-S.Rational(26195, 256)], 'Splane': [0, 4]}
    output = {}
    u, v = S.symbols('u v')
    expected_forms = {
        'rminus2': (2*u**6+3*u**4*v*v+12*u*u*v**4-v**6,
                     -4*(u*u-v*v)/5, v*(u-v)*(u+v)*(3*u*u+v*v)),
        'Squarter': (-(2*u*u-3*v*v)**3/8, 2*(2*u*u-3*v*v)/5, 0),
        'S37quarter': (-(2*u*u+9*v*v)**3/8, 14*(2*u*u+9*v*v)/5, 0),
        'Splane': (-u*u*(2*u*u-9*v*v)**2/4, -(2*u*u+3*v*v)/5, 0),
    }
    for name, point in points.items():
        result = full_weighted_slice(data, point)
        variables = result['variables']
        if name == 'rminus2':
            x, y = variables
            h = x*x-S.Rational(9, 16)*y
            k = x*x+S.Rational(3393, 656)*y
            same_ideal(result['groebner'], [h*k, x*y*h, y*y*h], variables)
            quotient = S.groebner([k, x*y, y*y], x, y, order='grevlex', domain=S.QQ)
            assert quotient.reduce(h)[1] != 0
            assert quotient.reduce(h*h)[1] == 0
            assert not quotient.reduce(x**3)[1] and quotient.reduce(x*x)[1] != 0
            assert result['tangent'] == 10 and result['G'] == 8
            result['embedded_nilradical_length'] = 3
            result['nilradical_exponent'] = 3
        else:
            assert result['groebner'] == []
            assert result['tangent'] == (9 if name == 'Splane' else 8)
        substitution = dict(zip(variables, sample_values[name]))
        sample = {i: S.expand(S.sympify(f).subs(substitution))
                  for i, f in result['coordinates'].items()}
        assert sample[1] == 1
        normalized = normalize_quartic(quartic_data, sample)
        assert normalized['L'] == 0
        for key, expected in zip(['A', 'T', 'P'], expected_forms[name]):
            assert S.expand(normalized[key]-expected) == 0
        result['quartic_sample_parameters'] = sample_values[name]
        result['normalized_quartic_forms'] = {k: normalized[k] for k in ['A', 'T', 'P', 'L']}
        result['component'] = {'rminus2': 'E9', 'Squarter': 'DA',
                               'S37quarter': 'DB', 'Splane': 'DC'}[name]
        output[name] = result
    # Check the even-family identities, including the complex square in DC.
    qa, qb = -(2*u*u-3*v*v)/2, -(2*u*u+9*v*v)/2
    trans = lambda f, g, order: Q.transvectant(f, g, order, u, v)
    assert S.expand(qa**3-expected_forms['Squarter'][0]) == 0
    assert S.expand(trans(qa, qa, 2)*qa/15-expected_forms['Squarter'][1]) == 0
    assert S.expand(qb**3-expected_forms['S37quarter'][0]) == 0
    assert S.expand(-7*trans(qb, qb, 2)*qb/45-expected_forms['S37quarter'][1]) == 0
    cubic = u*(2*u*u-9*v*v)/2
    assert S.expand(-cubic*cubic-expected_forms['Splane'][0]) == 0
    assert S.expand(trans(cubic, cubic, 2)/270-expected_forms['Splane'][1]) == 0
    sextic, quadratic, quintic = expected_forms['rminus2']
    assert quadratic != 0 and S.discriminant(quintic.subs(v, 1), u) != 0
    assert S.degree(quintic, u) == 4  # the fifth root at v=0 is simple
    # One exact curve connects qplus corrections to the open B4 highest orbit.
    n = S.Symbol('n')
    curve = {2: 1, 6: -1, 17: 1, 41: 1, 14: n, 31: n,
             12: -n*n/4, 28: n*n/4, 51: -n*n/4, 52: n*n/4}
    assert all(polynomial(row, curve) == 0 for row in data['rows'])
    base = {2: 1, 6: -1, 17: 1, 41: 1}
    info = point_certificate(data, base)
    assert info['full_tangent_dimension'] == 9
    output['qplus_to_B4'] = dict(curve=curve, highest='qplus-n^2*qminus/4',
                                  base_point_data=info, component='E9')
    return output


def encode(value):
    if isinstance(value, dict):
        return {str(key): encode(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [encode(item) for item in value]
    if isinstance(value, (str, int, bool)) or value is None:
        return value
    return str(value)


def compute(singular):
    data = base_model()
    result = dict(date='2026-12-07', version='v0.22',
                  full_Euler_dimension=56, full_Jacobi_equations=128,
                  all_lower_direction_counts=[21, 16, 6])
    result['highest_cover'] = highest_cover(data)
    result['uniform_Smith_profiles'] = uniform_smith(data)
    result['uniform_qr_ideal'] = uniform_qr_ideal(data)
    result['special_fibers'], raw = special_fibers(data)
    result['B4_boundary'] = b4_boundary(singular)
    result['new_full_components'] = new_components(data, raw)
    result['full_boundary_connections'] = boundary_connections(data, raw)
    result['scope'] = ('All fixed lower fibers over non-Gaussian cubic highest terms; '
                       'three new full components and complete reduced membership. '
                       'Gaussian cubic highest terms and degree at most two are separate.')
    return encode(result)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--singular', default=shutil.which('Singular'))
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    if not args.singular:
        parser.error('Use --singular /path/to/Singular')
    result = compute(args.singular)
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: all non-Gaussian cubic highest fibers; B4 full boundary; '
          'three new full components; all boundary memberships; '
          'exact E9 embedded normal ring.')


if __name__ == '__main__':
    main()
