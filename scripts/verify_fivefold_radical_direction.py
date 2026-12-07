#!/usr/bin/env python3
"""The exceptional three-space: two full components and the radical curve.

Reconstruct all 126 Euler directions at Q_000, then impose the explicitly
declared closed restriction z=0, u in K, keeping all three weight-two
normal parameters.  Its full six-variable ideal yields two polynomial
three-parameter families.  Full tangent/orbit/differential ranks certify
new full Poisson components of dimensions 17 and 16.  The first-obstruction
radical curve lies in both.  All Jacobi weights through eight are checked.
The full 28-normal scheme and all its components remain unclassified.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import shutil
import subprocess
from flint import fmpq as F
import sympy as S
import verify_fivefold_first_obstructions as W

L, P, V = W.L, W.P, W.V
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'fivefold_radical_direction.json'
RHO = {0: F(2), 3: F(-1, 2), 11: F(1, 2), 12: F(2),
       13: F(-1, 2), 15: F(1)}
K_BASIS = [{0: F(-4), 2: F(-2), 3: F(1)},
           {0: F(4), 1: F(-2), 11: F(1)},
           {0: F(-2), 1: F(1), 2: F(-1), 12: F(2),
            13: F(-1, 2), 15: F(1)}]


def digest(value):
    return sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def add_parameter_polyvectors(target, source, scalar=1):
    for monomial, polyvector in source.items():
        # A bracket has 20 components, a bivector 15: preserve that length.
        value = P.badd(target.get(monomial, [{} for _ in polyvector]),
                       polyvector, scalar)
        if any(value):
            target[monomial] = value
        elif monomial in target:
            del target[monomial]


def parameter_bracket(left, right):
    result = {}
    for m, p in left.items():
        for n, q in right.items():
            add_parameter_polyvectors(result, {
                tuple(sorted(m + n)): P.linearized(p, q)})
    return result


def source_at_weight(pieces, weight):
    source = {}
    for a in range(1, weight):
        add_parameter_polyvectors(source, parameter_bracket(
            pieces.get(a, {}), pieces.get(weight-a, {})), F(1, 2))
    return source


def residual_and_lift(derivative, source):
    coefficients, lifts = {}, {}
    for monomial, polyvector in source.items():
        remainder, lift = derivative.solve(P.sparse_column(polyvector))
        for key, coefficient in remainder.items():
            coefficients.setdefault(key, {})[monomial] = coefficient
        if lift:
            lifts[monomial] = lift
    return coefficients, lifts


def exact_ideal_check(singular, actual, expected, variables):
    encode = lambda p: W.singular_polynomial(p, variables)
    source = ('ring R=0,(' + ','.join(map(str, variables)) + '),dp;\n'
              'ideal I=' + ','.join(map(encode, actual)) + ';\n'
              'ideal J=' + ','.join(map(encode, expected)) + ';\n'
              'ideal GI=std(I); ideal GJ=std(J);\n'
              'ideal A=reduce(I,GJ); ideal B=reduce(J,GI);\n'
              'print("IDEAL_CHECK="+string(size(A))+";"+string(size(B)));\n'
              'quit;\n')
    result = subprocess.run([singular, '-q'], input=source,
                            capture_output=True, text=True, check=True)
    assert '?' not in result.stdout and 'error' not in result.stderr.lower(), (
        result.stdout, result.stderr)
    assert 'IDEAL_CHECK=0;0' in result.stdout, result.stdout


def scalar_monomial(monomial, values):
    result = F(1)
    for i in monomial:
        result *= values[i]
    return result


def multiply_parameter_polynomials(left, right):
    result = {}
    for m, a in left.items():
        for n, b in right.items():
            L.accumulate(result, {tuple(sorted(m+n)): a*b}, 1)
    return result


def full_kernel_restriction(E, weights, Q, lie, derivative, N1, N2,
                            euler_coordinates, curve_rows, singular):
    kernel_rows = []
    for basis in K_BASIS:
        row = {}
        for i, coefficient in basis.items():
            L.accumulate(row, N1[i], coefficient)
        kernel_rows.append(row)
    pieces = {0: {(): Q[0]}, 1: {
        (i,): V.combine(row, E) for i, row in enumerate(kernel_rows)}}
    rows = {}
    for weight in range(2, 5):
        source = source_at_weight(pieces, weight)
        rows[weight], lifts = residual_and_lift(derivative, source)
        pieces[weight] = ({(j+3,): V.combine(row, E)
                           for j, row in enumerate(N2)} if weight == 2 else {})
        for monomial, row in lifts.items():
            assert all(weights[i] == weight for i in row)
            add_parameter_polyvectors(pieces[weight], {
                monomial: V.combine(row, E)}, -1)
        actual = dict(source)
        add_parameter_polyvectors(actual, parameter_bracket(
            {(): Q[0]}, pieces[weight]))
        actual_rows, actual_lifts = residual_and_lift(derivative, actual)
        assert not actual_lifts and actual_rows == rows[weight]
    for weight in range(5, 9):
        rows[weight], lifts = residual_and_lift(
            derivative, source_at_weight(pieces, weight))
        assert not lifts
    assert not rows[2] and not rows[8]
    a, b, c, v0, v1, v2 = S.symbols('a b c v0 v1 v2')
    parameters = [a, b, c, v0, v1, v2]
    parameter_weights = [1, 1, 1, 2, 2, 2]
    by_weight = {}
    for weight, coefficients in rows.items():
        independent = L.reduced_rows(list(coefficients.values()))
        assert all(sum(parameter_weights[i] for i in m) == weight
                   for row in independent for m in row)
        by_weight[weight] = [S.expand(sum(
            S.Rational(str(value))*S.prod(parameters[i] for i in monomial)
            for monomial, value in row.items())) for row in independent]
    assert [len(by_weight[s]) for s in range(2, 9)] == [0, 6, 18, 31, 39, 3, 0]
    factor0 = 2*v0+c*c
    factor1 = 32*v0+17*c*c-4*a*b+2*a*c-2*b*c
    assert S.expand(factor1-16*factor0) == S.expand((c+2*a)*(c-2*b))
    expected = [factor0*factor1]+[
        u*v for u in (a, b, c, v0) for v in (v1, v2)]+[v1*v1, v1*v2, v2*v2]
    actual = [p for s in range(2, 9) for p in by_weight[s]]
    order = [v0, v1, v2, a, b, c]
    expected_gb = list(S.groebner(expected, *order))
    assert list(S.groebner(actual, *order)) == expected_gb
    assert list(S.groebner(by_weight[3]+by_weight[4], *order)) == expected_gb
    exact_ideal_check(singular, actual, expected, order)
    r, s, h = S.symbols('r s h')
    changed = [S.expand(p.subs({a: (r-c)/2, b: (c-s)/2,
                                v0: (h-16*c*c)/32})) for p in expected]
    new_ideal = [h*(h+r*s)]+[
        u*v for u in (r, s, c, h) for v in (v1, v2)]+[v1*v1, v1*v2, v2*v2]
    assert list(S.groebner(changed, v1, v2, h, r, s, c)) == list(
        S.groebner(new_ideal, v1, v2, h, r, s, c))

    # Substitute both global polynomial branches and retain their complete
    # Euler coefficients.  This gives small standalone reproduction data.
    corrections = [{(2, 2): F(-1, 2)},
                   {(2, 2): F(-17, 32), (0, 1): F(1, 8),
                    (0, 2): F(-1, 16), (1, 2): F(1, 16)}]
    parameter_rows = {m: euler_coordinates(coefficient)
                      for parts in pieces.values() for m, coefficient in parts.items()}
    family_data = []
    for branch, correction in enumerate(corrections):
        family_rows = {}
        for monomial, row in parameter_rows.items():
            if 4 in monomial or 5 in monomial:
                continue
            polynomial = {(): F(1)}
            for i in monomial:
                polynomial = multiply_parameter_polynomials(
                    polynomial, correction if i == 3 else {(i,): F(1)})
            for m, coefficient in polynomial.items():
                L.accumulate(family_rows.setdefault(m, {}), row, coefficient)
        family_rows = {m: row for m, row in family_rows.items() if row}
        assert all(all(weights[i] == len(m) for i in row)
                   for m, row in family_rows.items())
        family = {m: V.combine(row, E) for m, row in family_rows.items()}
        assert not parameter_bracket(family, family)
        samples = []
        for point in ([F(0), F(0), F(1)], [F(1), F(2), F(3)]):
            q_row = {}
            for m, row in family_rows.items():
                L.accumulate(q_row, row, scalar_monomial(m, point))
            q = V.combine(q_row, E)
            assert not P.sparse_column(P.linearized(q, q))
            tangent = 126-L.rank([P.sparse_column(P.linearized(q, e)) for e in E])
            columns = [P.sparse_column(P.lie_derivative(field, q)) for field in lie]
            G_orbit = L.rank(columns)
            columns.append(P.sparse_column(q))
            H_orbit = L.rank(columns)
            tangent_rows = []
            for j in range(3):
                tangent_row = {}
                for m, row in family_rows.items():
                    coefficient = sum((scalar_monomial(m[:i]+m[i+1:], point)
                                       for i, k in enumerate(m) if k == j), F(0))
                    L.accumulate(tangent_row, row, coefficient)
                tangent_rows.append(tangent_row)
                columns.append(P.sparse_column(V.combine(tangent_row, E)))
            differential = L.rank(columns)
            dimension = 17 if branch == 0 else 16
            assert (tangent, G_orbit, H_orbit, differential) == (
                dimension, 15, 16, dimension)
            samples.append({
                'parameters_a_b_c': list(map(str, point)),
                'Euler_coordinates': W.C.C.encode(q_row),
                'parameter_derivative_Euler_coordinates': [
                    W.C.C.encode(row) for row in tangent_rows],
                'full_Jacobi_zero': True,
                'full_126_direction_tangent_dimension': tangent,
                'G_orbit_dimension': G_orbit, 'H_orbit_dimension': H_orbit,
                'family_plus_H_differential_rank': differential,
            })
        specialized = [{} for _ in range(5)]
        for m, row in family_rows.items():
            L.accumulate(specialized[len(m)], row,
                         scalar_monomial(m, [F(-1, 2), F(1, 2), F(1)]))
        assert specialized == curve_rows
        family_data.append({
            'name': 'C^K_17' if branch == 0 else 'C^K_16',
            'weight_two_normal_substitution':
                'v0=-c^2/2, v1=v2=0' if branch == 0 else
                'v0=-(17*c^2-4*a*b+2*a*c-2*b*c)/32, v1=v2=0',
            'family_Euler_coefficients_by_parameter_monomial': [
                [list(m), W.C.C.encode(row)] for m, row in sorted(family_rows.items())],
            'full_polynomial_Jacobi_identity_checked': True,
            'samples': samples,
            'full_component_dimension_from_family_and_tangent': dimension,
            'all_family_points_Poisson_rank': 4,
            'generic_G_orbit_dimension': 15,
            'generic_H_orbit_dimension': 16,
            'generic_G_and_H_stabilizers_finite': True,
            'component_is_generically_reduced': True,
            'contains_radical_curve_under_a_b_c_equals': ['-t/2', 't/2', 't'],
        })
    return {
        'weight_one_kernel_basis': [W.C.C.encode(row) for row in K_BASIS],
        'kernel_basis_Euler_coordinates': [W.C.C.encode(row) for row in kernel_rows],
        'closed_restriction': 'z=0; u=a*k0+b*k1+c*k2; all three weight-two normals retained',
        'parameter_weights': {'a': 1, 'b': 1, 'c': 1, 'v0': 2, 'v1': 2, 'v2': 2},
        'residual_coefficient_ranks_by_weight': {
            str(s): len(by_weight[s]) for s in range(2, 9)},
        'full_ideal_lex_Groebner_basis': list(map(str, expected_gb)),
        'ideal_equality_checked_in_SymPy_and_Singular': True,
        'weight_four_factors': [str(factor0), str(factor1)],
        'coordinates': {'r': 'c+2*a', 's': 'c-2*b', 'h': '32*v0+16*c^2'},
        'full_ideal_in_new_coordinates':
            '(h*(h+r*s), (r,s,c,h)*(v1,v2), (v1,v2)^2)',
        'reduced_scheme': 'V(h*(h+r*s)): two smooth affine three-spaces',
        'nilradical': 'C_origin*v1 + C_origin*v2; square-zero',
        'intersection_of_the_two_embedded_families': 'h=0, r*s=0: union of two affine planes',
        'rho_in_K_coordinates': ['-1/2', '1/2', '1'],
        'families_and_full_components': family_data,
        'known_two_torus_components_all_point_G_orbit_upper_bound': 12,
        'new_16_component_separated_from_old_16s_by_G_orbit_dimension': True,
        'two_new_components_separated_from_each_other_and_Gaussian_by_dimension': True,
        'certified_fivefold_component_dimensions_after_adding_these': [21, 17, 16, 16, 16],
        'component_certification_uses_manuscript_dimension_and_orbit_proofs': True,
        'full_component_intersections_or_exhaustiveness_not_classified': True,
    }


def compute(singular):
    E, weights, Q, lie = W.C.chart_model()
    derivative, coordinates = L.Span(), L.Span()
    for i, bivector in enumerate(E):
        derivative.add(P.sparse_column(P.linearized(Q[0], bivector)), i)
        coordinates.add(P.sparse_column(bivector), i)

    def euler_coordinates(bivector):
        remainder, row = coordinates.solve(P.sparse_column(bivector))
        assert not remainder
        return row

    orbit_span, orbit, normal = L.Span(), [], []
    for field in lie:
        row = euler_coordinates(P.lie_derivative(field, Q[0]))
        if orbit_span.add(row, len(orbit))[0]:
            orbit.append(row)
    for bivector in Q[1:]:
        row = euler_coordinates(bivector)
        assert orbit_span.add(row, len(orbit)+len(normal))[0]
        normal.append(row)
    for row in derivative.relations:
        if orbit_span.add(row, len(orbit)+len(normal))[0]:
            normal.append(row)
    N1 = [row for row in normal if W.C.C.degree(row, weights) == 1]
    N2 = [row for row in normal if W.C.C.degree(row, weights) == 2]
    assert (len(E), len(derivative), len(orbit), len(normal), len(N1), len(N2)
            ) == (126, 88, 10, 28, 22, 3)
    assert Counter(W.C.C.degree(row, weights) for row in normal) == {
        0: 3, 1: 22, 2: 3}
    first_normals, quadrics = W.reconstruct_quadrics()
    assert N1 == first_normals
    eta_row = {}
    for j, coefficient in RHO.items():
        L.accumulate(eta_row, N1[j], coefficient)
    eta = V.combine(eta_row, E)
    assert not P.sparse_column(P.linearized(Q[0], eta))
    self_bracket = P.sparse_column(P.linearized(eta, eta))
    assert self_bracket
    self_remainder, self_lift = derivative.solve(self_bracket)
    assert not self_remainder
    for row in N1:
        remainder, _ = derivative.solve(P.sparse_column(
            P.linearized(eta, V.combine(row, E))))
        assert not remainder

    polarizations = []
    for row in N2:
        remainder, _ = derivative.solve(P.sparse_column(
            P.linearized(eta, V.combine(row, E))))
        polarizations.append(remainder)
    assert not polarizations[0]
    assert L.rank(polarizations) == 2
    keys = sorted(set().union(*polarizations))
    polarization_matrix = S.Matrix([
        [S.Rational(str(column.get(key, 0))) for column in polarizations]
        for key in keys])
    independent_rows = list(polarization_matrix.T.rref()[1])
    assert len(independent_rows) == 2
    witness = polarization_matrix.extract(independent_rows, [1, 2])
    assert witness.det()

    # Work at t=1 first.  At each fixed weight, weighted homogenization
    # uniquely recovers t, including its zero fiber; no saturation is taken.
    pieces = {0: {(): Q[0]}, 1: {(): eta}}
    rows = {}
    for weight in range(2, 5):
        source = source_at_weight(pieces, weight)
        rows[weight], lifts = residual_and_lift(derivative, source)
        pieces[weight] = ({(j,): V.combine(row, E)
                           for j, row in enumerate(N2)} if weight == 2 else {})
        for monomial, row in lifts.items():
            assert all(weights[i] == weight for i in row)
            add_parameter_polyvectors(pieces[weight], {
                monomial: V.combine(row, E)}, -1)
        # Check the actual Jacobi coefficient after the image correction.
        actual = dict(source)
        add_parameter_polyvectors(actual, parameter_bracket(
            {(): Q[0]}, pieces[weight]))
        actual_rows, actual_lifts = residual_and_lift(derivative, actual)
        assert not actual_lifts and actual_rows == rows[weight]
    for weight in range(5, 9):
        rows[weight], lifts = residual_and_lift(
            derivative, source_at_weight(pieces, weight))
        assert not lifts
    assert not rows[2] and not rows[8]

    t, v0, v1, v2 = S.symbols('t v0 v1 v2')
    variables = [v0, v1, v2, t]
    v = [v0, v1, v2]
    homogeneous, by_weight = [], {}
    for weight, coefficients in rows.items():
        independent = L.reduced_rows(list(coefficients.values()))
        polynomials = []
        for row in independent:
            assert all(weight >= 2*len(m) for m in row)
            polynomial = S.expand(sum(
                S.Rational(str(a))*t**(weight-2*len(m))*S.prod(v[i] for i in m)
                for m, a in row.items()))
            polynomials.append(polynomial)
        homogeneous.extend(polynomials)
        by_weight[weight] = polynomials
    assert [len(by_weight[s]) for s in range(2, 9)] == [0, 2, 8, 7, 16, 3, 0]
    expected = [(2*v0+t*t)**2, v0*v1, v0*v2,
                v1*v1, v1*v2, v2*v2, t*v1, t*v2]
    expected_gb = list(S.groebner(expected, *variables))
    actual_gb = list(S.groebner(homogeneous, *variables))
    assert actual_gb == expected_gb
    assert list(S.groebner(by_weight[3]+by_weight[4], *variables)) == expected_gb
    exact_ideal_check(singular, homogeneous, expected, variables)
    w = S.Symbol('w')
    transformed = [S.expand(p.subs(v0, w-t*t/2)) for p in expected]
    square_zero = [w*w, w*v1, w*v2, v1*v1, v1*v2, v2*v2, t*v1, t*v2]
    assert list(S.groebner(transformed, w, v1, v2, t)) == list(
        S.groebner(square_zero, w, v1, v2, t))

    # The reduced line is v0=-t^2/2, v1=v2=0.  Verify every coefficient
    # of its full Jacobi identity, independently of the ideal computation.
    values, curve = [F(-1, 2), F(0), F(0)], []
    for weight in range(5):
        bivector = [{} for _ in P.pairs]
        for monomial, coefficient in pieces[weight].items():
            scale = F(1)
            for i in monomial:
                scale *= values[i]
            bivector = P.badd(bivector, coefficient, scale)
        assert all(sum(m) == weight for component in bivector for m in component)
        curve.append(bivector)
    for weight in range(9):
        coefficient = [{} for _ in P.triples]
        for i in range(5):
            j = weight-i
            if 0 <= j <= 4:
                coefficient = P.badd(
                    coefficient, P.linearized(curve[i], curve[j]), F(1, 2))
        assert not P.sparse_column(coefficient)
    curve_rows = [euler_coordinates(bivector) for bivector in curve]
    assert curve_rows[1] == eta_row
    assert curve_rows[4] == {7: F(-3, 16)}
    q = [{} for _ in P.pairs]
    for bivector in curve:
        q = P.badd(q, bivector)
    tangent = L.rank([P.sparse_column(P.linearized(q, b)) for b in E])
    orbit_columns = [P.sparse_column(P.lie_derivative(field, q)) for field in lie]
    G_orbit, H_orbit = L.rank(orbit_columns), L.rank(orbit_columns+[P.sparse_column(q)])
    assert (126-tangent, G_orbit, H_orbit) == (28, 12, 12)
    rank_at_chart_origin = S.zeros(5)
    for (i, j), coefficient in zip(P.pairs, Q[0]):
        if j < 5:
            rank_at_chart_origin[i, j] = S.Rational(str(coefficient.get(P.Z, 0)))
            rank_at_chart_origin[j, i] = -rank_at_chart_origin[i, j]
    assert rank_at_chart_origin.rank() == 4

    kernel_data = full_kernel_restriction(
        E, weights, Q, lie, derivative, N1, N2, euler_coordinates, curve_rows, singular)

    return {
        'version': 'v0.24', 'date': '2026-12-07', 'field': 'Q',
        'all_intrinsic_directions': 126, 'base_parameters': [0, 0, 0],
        'image_dimension': 88, 'orbit_dimension_at_base': 10,
        'normal_weight_multiplicities': {'0': 3, '1': 22, '2': 3},
        'normal_weight_one_sha256': digest([W.C.C.encode(row) for row in N1]),
        'first_quadrics_sha256': digest([W.C.C.encode(row) for row in quadrics]),
        'normal_weight_two_Euler_coordinates': [W.C.C.encode(row) for row in N2],
        'rho': W.C.C.encode(RHO), 'eta_Euler_coordinates': W.C.C.encode(eta_row),
        'eta_is_cocycle': True, 'eta_self_bracket_is_nonzero': True,
        'eta_self_bracket_image_lift': W.C.C.encode(self_lift),
        'polarization_with_weight_one_normals_is_zero_mod_image': True,
        'polarization_with_weight_two_normals_rank': 2,
        'polarization_kernel_weight_two_coordinates': ['1', '0', '0'],
        'polarization_witness_coefficient_keys': [
            [keys[i][0], list(keys[i][1])] for i in independent_rows],
        'polarization_witness_columns': [1, 2],
        'polarization_witness_matrix': [[str(a) for a in row] for row in witness.tolist()],
        'polarization_witness_determinant': str(witness.det()),
        'closed_restriction': 'weight-zero normals=0; weight-one normals=t*rho',
        'remaining_normal_weights': {'t': 1, 'v0': 2, 'v1': 2, 'v2': 2},
        'residual_coefficient_ranks_by_weight': {
            str(s): len(by_weight[s]) for s in range(2, 9)},
        'full_restricted_ideal_lex_Groebner_basis': list(map(str, actual_gb)),
        'full_restricted_ideal_generated_in_weights_three_and_four': True,
        'full_ideal_equality_checked_in_SymPy_and_Singular': True,
        'new_coordinate': 'w=v0+t^2/2',
        'new_ideal': '(w,v1,v2)^2 + (t*v1,t*v2)',
        'nilradical_Ct_module': 'C[t]*w + C[t]/(t)*v1 + C[t]/(t)*v2',
        'nilradical_square_zero': True,
        'reduced_scheme': 'A1_t', 'nonzero_t_fiber_length': 2, 'zero_t_fiber_length': 4,
        'polynomial_Poisson_curve_Euler_coefficients': [W.C.C.encode(row) for row in curve_rows],
        'all_curve_Jacobi_coefficients_through_degree_eight_zero': True,
        'curve_Poisson_rank': 4,
        'nonzero_curve_point_full_tangent_dimension': 28,
        'nonzero_curve_point_G_orbit_dimension': 12,
        'nonzero_curve_point_H_orbit_dimension': 12,
        'no_formal_smooth_A1_factor_with_tangent_rho': True,
        'full_28_normal_scheme_not_classified': True,
        'restricted_nilpotent_lengths_not_claimed_as_ambient_generic_multiplicity': True,
        'full_kernel_restriction_and_new_components': kernel_data,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--singular', default=shutil.which('Singular'))
    args = parser.parse_args()
    if not args.singular:
        parser.error('Singular is required; use --singular /path/to/Singular')
    result = compute(args.singular)
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: full K six-normal restriction; new full components 17/16; '
          'radical curve and four-normal restriction; rank-two polarization obstruction.')
