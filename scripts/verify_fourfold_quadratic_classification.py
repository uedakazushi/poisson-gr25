#!/usr/bin/env python3
"""Pure quadratic classification, semisimple leading fibers, and three components.

The full 21-dimensional quadratic and 16+6 lower spaces are retained.
Three normalized slices exhaust the SL2-covariant Lambda^2 Q summand.
Their geometric radical certificates use ideal equality or a fifth-power
containment; no numerical or finite-field inference is used.  All lower
fibers over the semisimple slice are determined uniformly.  Three new full
components are certified by actual group/scalar orbits and all 56 Jacobi
directions.  Lower fibers over the nilpotent and zero slices remain separate.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
import re
import shutil
import subprocess
import tempfile

import sympy as S
import verify_intrinsic_fourfold as F
import verify_fourfold_residual as V
import verify_fourfold_quadratic_rank_two as R2

L, P = F.L, F.P
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'fourfold_quadratic_classification.json'
QUADRATIC = [5, 7, 8, 9, 14, 15, 16, 18, 22, 23, 24,
             29, 30, 31, 33, 36, 37, 38, 46, 47, 49]
LINEAR = [10, 17, 19, 20, 25, 32, 34, 35, 39, 40, 41, 43, 48, 50, 51, 52]
CONSTANT = [42, 44, 45, 53, 54, 55]
RESONANCES = {
    (0, Q(3, 2)): {54: Q(1), 44: Q(1, 6)},
    (1, Q(9, 5)): {54: Q(1), 44: Q(1, 3)},
    (1, Q(3)): {54: Q(1)},
    (2, Q(9, 2)): {54: Q(1), 44: Q(2, 3)},
}


def degree(q):
    return max((sum(m) for row in q for m in row), default=-1)


def scalar(a):
    return S.Rational(str(a))


def polynomial(row, variables):
    return S.expand(sum(scalar(a) * variables[i] * variables[j]
                        for (i, j), a in row.items()))


def encoded_polynomial(p, variables):
    return [[list(i for i, exponent in enumerate(m) for _ in range(exponent)), str(a)]
            for m, a in S.Poly(p, *variables).terms() if a]


def affine_line(point, direction, variables):
    pivot = next(v for v in variables if direction.get(v, 0))
    return [S.expand(v - point.get(v, 0) -
                     scalar(direction.get(v, 0)) / scalar(direction[pivot]) *
                     (pivot - point.get(pivot, 0))) for v in variables if v != pivot]


def linear_space(columns, variables):
    matrix = S.Matrix([[column.get(v, 0) for column in columns] for v in variables])
    return [S.expand(sum(a * v for a, v in zip(row, variables)))
            for row in matrix.T.nullspace()]


def torus_models(basis):
    cartan = F.linear_combination(basis, dict(zip(F.TORUS_INDICES, F.CARTAN_DIRECTION)))
    rays = [F.linear_combination(basis, dict(zip(F.TORUS_INDICES, ray)))
            for ray in F.TORUS_RAYS]
    return cartan, rays


def pure_slices(basis):
    x = S.symbols('x0:21')
    equations = [polynomial(row, x) for row in
                 L.reduced_rows(F.coefficient_equations([basis[i] for i in QUADRATIC]))]
    assert len(equations) == 40
    _, _, rank_two_primes, _ = R2.symbolic_ideals()
    data = []
    substitutions = [
        ('semisimple', {x[0]: 0, x[4]: 1, x[11]: 0}),
        ('nilpotent', {x[0]: 1, x[4]: 0, x[11]: 0}),
        ('zero', {x[0]: 0, x[4]: 0, x[11]: 0}),
    ]
    for name, substitution in substitutions:
        variables = [v for v in x if v not in substitution]
        jacobi = [S.expand(p.subs(substitution)) for p in equations]
        jacobi = [p for p in jacobi if p]
        if name == 'semisimple':
            point = {x[QUADRATIC.index(k)]: a for k, a in
                     zip(F.TORUS_INDICES, F.CARTAN_DIRECTION) if k != 14}
            primes = [affine_line(point, {x[QUADRATIC.index(k)]: a for k, a in
                      zip(F.TORUS_INDICES, ray) if a}, variables) for ray in F.TORUS_RAYS]
        elif name == 'nilpotent':
            primes = [
                affine_line({x[2]: -2, x[6]: -2, x[10]: -2, x[15]: -4},
                            {x[1]: 1}, variables),
                affine_line({}, {x[2]: Q(1, 2), x[6]: Q(1, 2),
                                 x[10]: Q(1, 2), x[15]: 1}, variables),
                affine_line({x[2]: Q(-2, 3), x[6]: -2},
                            {x[2]: Q(1, 3), x[10]: Q(1, 2), x[15]: 1}, variables),
            ]
        else:
            linear_three = [
                {x[2]: Q(1, 2), x[6]: Q(1, 2), x[10]: Q(1, 2), x[15]: 1},
                {x[5]: 1, x[13]: 2, x[17]: 1},
                {x[7]: -2, x[12]: -1, x[16]: -1, x[19]: 1},
            ]
            triangular = [
                {x[2]: Q(1, 3), x[10]: Q(1, 2), x[15]: 1},
                {x[7]: 3, x[12]: Q(3, 2), x[16]: 1},
                {x[5]: 1, x[9]: Q(-1, 6), x[13]: Q(3, 2), x[17]: 1},
            ]
            gaussian = [S.expand(p.subs(substitution)) for p in rank_two_primes[1]
                        if S.expand(p.subs(substitution))]
            primes = [gaussian, linear_space(linear_three, variables),
                      linear_space(triangular, variables) + [3*x[15]*x[16] + x[17]**2]]
        data.append((name, variables, jacobi, primes))
    return data


def radical_certificate(singular, name, variables, jacobi, primes):
    def fmt(p):
        return '+'.join('(' + str(a) + ')' + ''.join('*' + str(v) + '^' + str(e)
                        for v, e in zip(variables, m) if e)
                        for m, a in S.Poly(p, *variables).terms()) or '0'
    source = 'ring r=0,(' + ','.join(map(str, variables)) + '),dp;option(redSB);\n'
    source += 'ideal J=' + ','.join(fmt(p) for p in jacobi) + ';ideal G=std(J);\n'
    source += 'print("JGB="+string(size(G)));\n'
    for i, prime in enumerate(primes):
        source += 'ideal P' + str(i) + '=' + ','.join(fmt(p) for p in prime) + ';\n'
        source += f'print("P{i}DIM="+string(dim(std(P{i}))));\n'
    source += 'ideal R=P0;\n'
    for i in range(1, len(primes)):
        source += f'R=intersect(R,P{i});\n'
    source += 'R=std(R);print("RGB="+string(size(R)));\n'
    source += 'print("JINR="+string(size(reduce(G,R))));\n'
    source += 'ideal N=reduce(R,G);print("RINJ="+string(size(N)));\n'
    source += 'ideal A=N;int k;for(k=2;k<=5;k++){A=reduce(A*N,G);'
    source += 'print("POWER"+string(k)+"="+string(size(A)));}\n'
    compact_nilpotent = []
    if name == 'nilpotent':
        x = {int(str(v)[1:]): v for v in variables}
        a, b, c, d, e = [x[i] for i in [1, 3, 6, 8, 15]]
        compact_nilpotent = [x[i] for i in [20, 19, 18, 17, 16, 14, 13, 12, 9, 7, 5]]
        compact_nilpotent += [2*x[10]-x[15], 3*x[2]-x[6]-x[15],
                              d*e+2*b+6*d, b*e+2*b-2*d, c*d-2*b,
                              2*b*d-a*e-4*a, (c+2)*(2*c-e),
                              b*c+4*b+2*d, b*b+d*d+a*e+4*a]
        source += 'ideal K=' + ','.join(fmt(p) for p in compact_nilpotent) + ';K=std(K);\n'
        source += 'print("COMPACTJ="+string(size(reduce(K,G))+size(reduce(G,K))));\n'
    source += 'print("QUADRATIC_RADICAL_PASS");quit;\n'
    with tempfile.TemporaryDirectory(prefix='fourfold-quadratic-') as temporary:
        path = Path(temporary) / 'certificate.sing'
        path.write_text(source)
        run = subprocess.run([singular, '-q', str(path)], text=True,
                             capture_output=True, timeout=60)
    output = run.stdout + '\n' + run.stderr
    assert run.returncode == 0 and 'QUADRATIC_RADICAL_PASS' in output, output
    assert not re.search(r'\?\s|error|undefined', output, re.I), output
    values = {}
    for line in output.splitlines():
        if '=' in line:
            key, value = line.strip().split('=', 1)
            values[key] = int(value)
    expected = {
        'semisimple': (20, 20, [1, 1, 1, 1, 1], 0),
        'nilpotent': (23, 18, [1, 1, 1], 4),
        'zero': (113, 113, [7, 3, 2], 0),
    }[name]
    assert (values['JGB'], values['RGB'],
            [values[f'P{i}DIM'] for i in range(len(primes))], values['RINJ']) == expected
    assert values['JINR'] == values['POWER5'] == 0
    if name == 'nilpotent':
        assert [values[f'POWER{i}'] for i in range(2, 6)] == [10, 14, 2, 0]
        assert values['COMPACTJ'] == 0
    return {'name': name, 'variables': list(map(str, variables)),
            'Jacobi_standard_basis_size': values['JGB'],
            'radical_standard_basis_size': values['RGB'],
            'geometric_prime_dimensions': expected[2],
            'ideal_is_reduced': name != 'nilpotent',
            'radical_fifth_power_contained_in_Jacobi': True,
            'compact_nilpotent_Jacobi_generators': [encoded_polynomial(p, variables)
                                                   for p in compact_nilpotent],
            'geometric_prime_generators': [[encoded_polynomial(p, variables) for p in prime]
                                          for prime in primes]}


def pure_geometric_checks(basis, coordinates, fields):
    cartan, rays = torus_models(basis)
    f = fields[5]
    fcartan = P.lie_derivative(f, cartan)
    base = F.linear_combination(basis, {5: 1, 8: -2, 16: -2, 24: -2, 36: -4})
    assert fcartan == base
    assert not any(P.lie_derivative(f, fcartan))
    third = []
    for i, ray in enumerate(rays):
        q = ray
        for _ in range(3):
            q = P.lie_derivative(f, q)
        _, row = coordinates.solve(P.sparse_column(q))
        assert set(row) <= {7}
        third.append(str(row.get(7, 0)))
        assert not any(P.lie_derivative(f, q))
    assert third == ['-36', '0', '12', '-12', '-12']
    assert P.lie_derivative(f, basis[14]) == basis[5]
    assert not any(P.lie_derivative(f, basis[5]))
    assert P.lie_derivative(f, rays[1]) == F.linear_combination(
        basis, {8: 1, 16: 1, 24: 1, 36: 2})
    assert not any(P.lie_derivative(f, P.lie_derivative(f, rays[1])))
    s2 = L.Span()
    for v in [rays[1], P.lie_derivative(fields[4], rays[1]),
              P.lie_derivative(fields[5], rays[1])]:
        s2.add(P.sparse_column(v), len(s2))
    assert len(s2) == 3
    linear_three = [F.linear_combination(basis, row) for row in [
        {8: Q(1, 2), 16: Q(1, 2), 24: Q(1, 2), 36: 1},
        {15: 1, 31: 2, 38: 1}, {18: -2, 30: -1, 37: -1, 47: 1}]]
    assert all(not s2.solve(P.sparse_column(q))[0] for q in linear_three)
    assert all(not s2.solve(P.sparse_column(P.lie_derivative(field, q)))[0]
               for q in linear_three for field in fields[4:7])
    special = P.badd(P.wedge(fields[4], fields[6]),
                     P.wedge(fields[4], fields[7]), Q(-7, 5))
    assert special == F.linear_combination(basis, {18: 12, 30: 6, 37: 4})
    assert not V.pfaffian(special)
    assert L.rank([P.sparse_column(P.lie_derivative(field, special))
                   for field in fields[4:7]]) == 2
    triangular_basis = [F.linear_combination(basis, row) for row in [
        {8: Q(1, 3), 24: Q(1, 2), 36: 1},
        {18: 3, 30: Q(3, 2), 37: 1},
        {15: 1, 23: Q(-1, 6), 31: Q(3, 2), 38: 1}]]
    triangular_span = L.Span()
    for i, q in enumerate(triangular_basis):
        triangular_span.add(P.sparse_column(q), i)
    triangular_actions = []
    u, v, w = S.symbols('u v w')
    for field, expected in zip(fields[4:7],
            [S.Matrix([[0, 0, 0], [0, 0, S.Rational(-2, 3)], [1, 0, 0]]),
             S.Matrix([[0, 0, 2], [0, 0, 0], [0, -3, 0]]),
             S.diag(2, -2, 0)]):
        columns = []
        for q in triangular_basis:
            remainder, row = triangular_span.solve(P.sparse_column(P.lie_derivative(field, q)))
            assert not remainder
            columns.append(S.Matrix([scalar(row.get(i, 0)) for i in range(3)]))
        action = S.Matrix.hstack(*columns)
        assert action == expected
        du, dv, dw = action*S.Matrix([u, v, w])
        assert S.expand(3*du*v+3*u*dv+2*w*dw) == 0
        triangular_actions.append([[str(a) for a in row] for row in action.tolist()])
    nil_third_base = F.linear_combination(basis, {5: 1, 8: Q(-2, 3), 16: -2})
    nil_third_direction = F.linear_combination(basis, {8: Q(1, 3), 24: Q(1, 2), 36: 1})
    assert nil_third_base == P.badd(P.badd(F.zero(), P.wedge(fields[5], fields[6]), Q(-1, 3)),
                                    P.wedge(fields[5], fields[7]), Q(2, 15))
    assert nil_third_direction == P.badd(P.badd(F.zero(), P.wedge(fields[5], fields[6]), Q(-1, 12)),
                                         P.wedge(fields[5], fields[7]), Q(-7, 60))
    covariant = {5, 14, 29}
    for i in QUADRATIC:
        for field in fields[4:7]:
            remainder, row = coordinates.solve(P.sparse_column(P.lie_derivative(field, basis[i])))
            assert not remainder
            assert set(row) <= (covariant if i in covariant else set(QUADRATIC)-covariant)
    return {'nilpotent_rank_four_first_line_base': F.encode({5: 1, 8: -2, 16: -2, 24: -2, 36: -4}),
            'third_f_derivative_torus_rays_Theta7_coefficients': third,
            'zero_covariant_linear_component_is_Sym2': True,
            'zero_covariant_triangular_parameter': '-7/5',
            'zero_covariant_triangular_Lie_action_matrices': triangular_actions,
            'pure_reduced_component_dimensions': [7, 4, 4, 4, 4, 3]}


def derivative_span(q, basis, indices):
    span = L.Span()
    for i in indices:
        span.add(P.sparse_column(P.linearized(q, basis[i])), i)
    return span


def projected_minor(first, second, indices, t):
    span = L.Span()
    for i in indices:
        column = dict(first[i])
        for target, a in second[i].items():
            column[target] = column.get(target, 0) + 5*a
        span.add(column, i)
    selected = list(span.selected)
    matrix = S.zeros(len(selected))
    for j, i in enumerate(selected):
        for coefficient, column in [(1, first[i]), (t, second[i])]:
            _, row = span.solve(column)
            for target, a in row.items():
                matrix[selected.index(target), j] += coefficient*scalar(a)
    return len(span), selected, S.factor(matrix.det())


def gaussian_eight_fiber(basis):
    """The entire fiber over Theta14 is the Gaussian A8."""
    linear_sections = [2, 4, 5, 6]

    def euler(order):
        if len(set(order)) < 3:
            return F.zero()
        sign = (-1)**sum(a > b for i, a in enumerate(order) for b in order[i+1:])
        return P.badd(F.zero(), basis[F.CHOICES.index(tuple(sorted(order)))], sign)

    family = {(): basis[14]}
    for i, section in enumerate(linear_sections):
        family[(i,)] = euler([section, 3, 7])
        family[(4+i,)] = euler([0, section, 7])
    for i, first in enumerate(linear_sections):
        for j, second in enumerate(linear_sections):
            q = euler([first, second, 7])
            if any(q):
                family[(i, 4+j)] = q
    equations = {}
    keys = list(family)
    for i, first in enumerate(keys):
        for j in range(i, len(keys)):
            second = keys[j]
            key = tuple(sorted(first + second))
            equations[key] = P.badd(equations.get(key, [{} for _ in P.triples]),
                                   P.linearized(family[first], family[second]),
                                   1 if i == j else 2)
    assert not any(row for q in equations.values() for row in q)
    assert L.rank([P.sparse_column(family[(i,)]) for i in range(8)]) == 8
    assert len(derivative_span(basis[14], basis, LINEAR)) == 8
    assert len(derivative_span(basis[14], basis, CONSTANT)) == 6
    return {'fiber': 'Gaussian A8', 'linear_parameter_rank': 8,
            'constant_Jacobi_map_injective': True,
            'full_eight_parameter_Jacobi_identity': True}


def semisimple_lower_fibers(basis, fields):
    cartan, rays = torus_models(basis)
    t = S.Symbol('t')
    output = []
    observed_resonances = set()
    for i, ray in enumerate(rays):
        matrices = []
        for indices in [CONSTANT, LINEAR]:
            first = {j: P.sparse_column(P.linearized(cartan, basis[j])) for j in indices}
            second = {j: P.sparse_column(P.linearized(ray, basis[j])) for j in indices}
            matrices.append(projected_minor(first, second, indices, t))
        first = {j: P.sparse_column(P.lie_derivative(fields[j], cartan)) for j in range(4)}
        second = {j: P.sparse_column(P.lie_derivative(fields[j], ray)) for j in range(4)}
        matrices.append(projected_minor(first, second, range(4), t))
        assert [rank for rank, _, _ in matrices] == [6, 12, 4]
        roots = set()
        for _, _, determinant in matrices:
            polynomial_roots = S.roots(determinant, t)
            assert sum(polynomial_roots.values()) == S.degree(determinant, t)
            assert all(root.is_Rational for root in polynomial_roots)
            roots.update(polynomial_roots)
        checks = []
        for root in sorted(roots):
            value = Q(str(root))
            q = P.badd(cartan, ray, value)
            constant = derivative_span(q, basis, CONSTANT)
            linear = derivative_span(q, basis, LINEAR)
            translations = [P.lie_derivative(field, q) for field in fields[:4]]
            translation_rank = L.rank([P.sparse_column(v) for v in translations])
            assert translation_rank == 4
            assert all(not any(P.linearized(q, v)) for v in translations)
            exceptional_gaussian = (i, value) == (1, Q(2))
            assert len(linear) == (8 if exceptional_gaussian else 12)
            constant_direction = RESONANCES.get((i, value))
            assert len(constant) == (5 if constant_direction else 6)
            if constant_direction:
                observed_resonances.add((i, value))
                v = F.linear_combination(basis, constant_direction)
                assert not any(P.linearized(q, v))
                assert not any(P.linearized(v, v))
            checks.append({'parameter': str(value), 'constant_map_rank': len(constant),
                           'linear_map_rank': len(linear), 'translation_rank': 4})
        output.append({'torus_plane': i,
                       'minor_columns': [selected for _, selected, _ in matrices],
                       'minors_constant_linear_translation': [str(det) for _, _, det in matrices],
                       'all_minor_root_checks': checks})
    assert observed_resonances == set(RESONANCES)
    return {'generic_fiber': 'translation A4',
            'resonant_affine_five_fibers': [
                {'torus_plane': i, 'parameter': str(t),
                 'constant_direction': F.encode(row)} for (i, t), row in RESONANCES.items()],
            'Gaussian_exception': gaussian_eight_fiber(basis),
            'uniformity_certificates': output,
            'all_semisimple_covariant_leading_fibers_classified': True}


def component_data(basis, coordinates, fields):
    cartan, rays = torus_models(basis)
    data = []
    normalized_leading_rows = []
    for (i, value), constant_row in RESONANCES.items():
        leading = P.badd(cartan, rays[i], value)
        constant = F.linear_combination(basis, constant_row)
        q = P.badd(leading, constant)
        assert not any(P.linearized(leading, leading))
        assert not any(P.linearized(leading, constant))
        assert not any(P.linearized(q, q))
        assert degree(q) == 2 and V.pfaffian(q)
        derivative = derivative_span(q, basis, range(56))
        orbit = L.Span()
        for j, field in enumerate(fields):
            orbit.add(P.sparse_column(P.lie_derivative(field, q)), j)
        assert len(derivative) == 48 and len(orbit) == 7
        assert [L.primitive(row) for row in orbit.relations] == [{6: 1}]
        orbit_columns = list(orbit.selected)
        orbit.add(P.sparse_column(q), 8)
        assert len(orbit) == 8
        reflection = lambda v: F.exp_action(fields[4], F.exp_action(fields[5],
                                   F.exp_action(fields[4], v), -1))
        assert reflection(leading) == P.badd(F.zero(), leading, -1)
        assert reflection(constant) == constant
        assert P.lie_derivative(fields[7], constant) == P.badd(F.zero(), constant, -10)
        assert not any(P.lie_derivative(fields[7], leading))
        _, row = coordinates.solve(P.sparse_column(q))
        normalized = [Q(a) + value*Q(b) for a, b in zip(F.CARTAN_DIRECTION, F.TORUS_RAYS[i])]
        assert normalized[0] == 1 and normalized[1] == normalized[4]
        assert normalized not in normalized_leading_rows
        normalized_leading_rows.append(normalized)
        data.append({'torus_plane': i, 'parameter': str(value),
                     'previously_known_C2': (i, value) == (1, Q(9, 5)),
                     'Euler_coordinates': F.encode(row),
                     'normalized_highest_T_coordinates': list(map(str, normalized)),
                     'full_Jacobi_rank': len(derivative),
                     'full_Poisson_tangent_dimension': 8,
                     'G_orbit_dimension': 7, 'G_and_scalar_orbit_dimension': 8,
                     'G_stabilizer_Lie_basis': [[6, '1']],
                     'G_orbit_independent_columns': orbit_columns,
                     'G_and_scalar_independent_columns': list(orbit.selected),
                     'Pfaffian_at_chart_origin': str(V.pfaffian(q).get(P.Z, 0)),
                     'full_Pfaffian': F.encode(V.pfaffian(q)),
                     'generic_Poisson_rank': 4,
                     'generic_scalar_equivalence': ['1', '-1'],
                     'general_stabilizer_identity_component': 'Gm'})
    return data


def compute(singular, components_only=False):
    basis, coordinates, fields = F.model()
    assert [i for i, q in enumerate(basis) if degree(q) == 2] == QUADRATIC
    assert [i for i, q in enumerate(basis) if degree(q) == 1] == LINEAR
    assert [i for i, q in enumerate(basis) if degree(q) == 0] == CONSTANT
    components = component_data(basis, coordinates, fields)
    if components_only:
        return components
    assert len(L.reduced_rows(F.coefficient_equations(
        [basis[i] for i in CONSTANT + LINEAR + QUADRATIC]))) == 90
    slices = [radical_certificate(singular, *data) for data in pure_slices(basis)]
    return {'date': '2026-12-07', 'version': 'v0.19', 'field': 'Q',
            'polynomial_encoding': 'variable indices with repetition, rational coefficient',
            'quadratic_Euler_indices': QUADRATIC,
            'linear_Euler_indices': LINEAR, 'constant_Euler_indices': CONSTANT,
            'pure_quadratic_Jacobi_quadratic_count': 40,
            'degree_at_most_two_full_variable_count': 43,
            'degree_at_most_two_Jacobi_quadratic_count': 90,
            'three_SL2_covariant_slices': slices,
            'pure_geometry': pure_geometric_checks(basis, coordinates, fields),
            'semisimple_lower_fibers': semisimple_lower_fibers(basis, fields),
            'four_resonant_components': components,
            'new_full_component_dimensions': [8, 8, 8],
            'all_degree_at_most_two_Poisson_structures_classified': False,
            'remaining_lower_fibers': ['nilpotent covariant', 'zero covariant']}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--singular', default=shutil.which('Singular'))
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--components-only', action='store_true')
    args = parser.parse_args()
    if not args.singular and not args.components_only:
        parser.error('Use --singular /path/to/Singular')
    result = compute(args.singular, args.components_only)
    if args.components_only:
        print('PASS: four resonant full components, including three new components; tangent 8, orbit 7+1.')
    elif args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
        print('PASS: pure quadratic six components; all semisimple lower fibers; three new full components.')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
        print('PASS: pure quadratic six components; all semisimple lower fibers; three new full components.')
