#!/usr/bin/env python3
"""A seventeen-dimensional fivefold family with dense generic symplectic leaves.

Reconstruct every displayed coefficient in the full 126-dimensional Euler
space, check all parameter Jacobi identities and the common additive
stabilizer, and compute the exact generic rank of H times the parameter
map.  A full-normal cubic calculation at an actual point bounds every
component containing this family by dimension seventeen.  The manuscript
proves the rational-center and global-component separation statements.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement as cwr
from pathlib import Path
import json
import sympy as S
from sympy.polys.matrices import DomainMatrix
from flint import fmpq as F
import verify_fivefold_constant_strata as C
import verify_fivefold_radical_direction as R
import verify_mixed_pj_seventh_probe as J

L, P, V = C.L, C.P, C.V
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_affine_nonintegrable.json'
PARAMETER_VALUES = [2, 4, 4, 4, 1]


def encode(row):
    return [[list(i) if isinstance(i, tuple) else i, str(a)]
            for i, a in sorted(row.items())]


def make_family(Q):
    a, b, c, d, e = [P.variable(i) for i in range(5)]

    def bivector(entries):
        out = [{} for _ in P.pairs]
        for ij, polynomial in entries:
            out[P.pairs.index(ij)] = polynomial
        return out

    quadric = P.add(P.mul(a, c), P.mul(b, b), -1)
    return {
        (): Q[0],
        (0,): bivector([((0, 3), P.add({}, a, -1)), ((2, 3), c)]),
        (1,): bivector([((0, 4), P.add({}, a, -1)), ((2, 4), c)]),
        (2,): bivector([((3, 4), b)]),
        (3,): bivector([((3, 4), P.add(e, d, -1))]),
        (4,): bivector([((3, 4), {P.Z: 1})]),
        (0, 3): bivector([((3, 4), P.add({}, quadric, -1))]),
        (1, 3): bivector([((3, 4), quadric)]),
    }


def birational_normal_form():
    a, b, c, d, e = variables = S.symbols('a b c d e')
    p, q, s, t, gamma = S.symbols('p q s t gamma')
    kappa = q-p
    matrix = S.zeros(5)
    entries = {(0, 2): 1, (1, 3): 1, (1, 4): 1,
               (0, 3): -p*a, (0, 4): -q*a,
               (2, 3): p*c, (2, 4): q*c,
               (3, 4): t*kappa*(a*c-b*b)+s*b+t*(e-d)+gamma}
    for (i, j), value in entries.items():
        matrix[i, j], matrix[j, i] = value, -value
    new_D = d+p*a*c
    new_L = e-d+kappa*a*c
    new_M = new_L-kappa*b*b+(s+2*kappa)*b/t+gamma/t-(s+2*kappa)/t**2
    new_coordinates = S.Matrix([a, c, b, new_D, new_M])
    jacobian = new_coordinates.jacobian(variables)
    assert S.factor(jacobian.det()) == -1
    transformed = jacobian*matrix*jacobian.T
    desired = S.zeros(5)
    for i, j, value in [(0, 1, 1), (2, 3, 1), (3, 4, t*new_M)]:
        desired[i, j], desired[j, i] = value, -value
    assert all(S.factor(value) == 0 for value in transformed-desired)
    return {'requires_t_nonzero': True,
            'coordinate_order': ['a', 'c', 'b', 'D', 'M'],
            'D': str(new_D), 'M': str(S.expand(new_M)),
            'coordinate_change_Jacobian_determinant': '-1',
            'nonzero_brackets': ['{a,c}=1', '{b,D}=1', '{D,M}=t*M'],
            'rational_center_C_uses_manuscript_proof': True,
            'leaves_M_nonzero_Zariski_dense_uses_manuscript_proof': True}


def compute():
    E, weights, Q, lie = C.chart_model()
    coordinate_span = L.Span()
    for i, e in enumerate(E):
        coordinate_span.add(P.sparse_column(e), i)

    def coordinates(bivector):
        remainder, row = coordinate_span.solve(P.sparse_column(bivector))
        assert not remainder
        return row

    family = make_family(Q)
    family_rows = {m: coordinates(bivector) for m, bivector in family.items()}
    assert not R.parameter_bracket(family, family)
    fixed_field = [P.add(a, b) for a, b in zip(lie[10], lie[11])]
    assert fixed_field == [{}, {}, {}, {P.Z: 1}, {P.Z: 1}, {}]
    assert all(not any(P.lie_derivative(fixed_field, bivector))
               for bivector in family.values())
    # The group is exp(u(E_23+E_24)); its square-zero matrix is nonzero.
    fixed_matrix = S.zeros(5)
    fixed_matrix[2, 3] = fixed_matrix[2, 4] = 1
    assert fixed_matrix**2 == S.zeros(5)
    assert all(P.entry(bivector, 0, 1) == {} and P.entry(bivector, 1, 2) == {}
               for bivector in family.values())
    assert P.entry(family[()], 0, 2) == {P.Z: 1}
    assert P.entry(family[()], 1, 3) == {P.Z: 1}
    assert all(not P.entry(bivector, 0, 2) and not P.entry(bivector, 1, 3)
               for m, bivector in family.items() if m)
    # Hence the (a,b,c,d) Pfaffian equals -1 on the entire chart and family.

    parameters = S.symbols('p q s t gamma')
    columns = []
    for field in lie+[None]:
        row = [S.Integer(0)]*126
        for monomial, bivector in family.items():
            value = P.lie_derivative(field, bivector) if field is not None else bivector
            for i, coefficient in coordinates(value).items():
                row[i] += S.Rational(str(coefficient))*S.prod(parameters[j] for j in monomial)
        columns.append(row)
    family_column = columns[15]
    columns += [[S.diff(value, parameter) for value in family_column]
                for parameter in parameters]
    matrix = S.Matrix.hstack(*map(S.Matrix, columns))
    _, pivots = DomainMatrix.from_Matrix(matrix).rref()
    assert len(pivots) == 17
    # Characteristic-zero generic differential rank equals image dimension.

    values = list(map(F, PARAMETER_VALUES))
    point_row = {}
    for monomial, row in family_rows.items():
        L.accumulate(point_row, row, R.scalar_monomial(monomial, values))
    point = V.combine(point_row, E)
    assert not any(P.linearized(point, point))
    derivative, orbit = L.Span(), L.Span()
    for i, e in enumerate(E):
        derivative.add(P.sparse_column(P.linearized(point, e)), i)
    orbit_rows = [coordinates(P.lie_derivative(field, point)) for field in lie]
    for i, row in enumerate(orbit_rows):
        orbit.add(row, i)
    G_dimension = len(orbit)
    orbit.add(point_row, 15)
    H_dimension = len(orbit)
    specialized_matrix = matrix.subs(dict(zip(parameters, PARAMETER_VALUES)))
    assert len(DomainMatrix.from_Matrix(specialized_matrix).rref()[1]) == 17
    assert (126-len(derivative), G_dimension, H_dimension) == (21, 14, 15)
    normals = []
    for row in derivative.relations:
        if orbit.add(row, 16+len(normals))[0]:
            normals.append(row)
    assert len(normals) == 6
    normal_bivectors = [V.combine(row, E) for row in normals]
    quadratic_rows = {}
    for i, j in cwr(range(6), 2):
        remainder, _ = derivative.solve(P.sparse_column(P.linearized(
            normal_bivectors[i], normal_bivectors[j])))
        for key, coefficient in remainder.items():
            quadratic_rows.setdefault(key, {})[i, j] = coefficient*(1 if i == j else 2)
    quadratic_rows = L.reduced_rows(list(quadratic_rows.values()))
    assert len(quadratic_rows) == 3
    x = S.symbols('x0:6')
    actual = [sum(S.Rational(str(a))*x[i]*x[j] for (i, j), a in row.items())
              for row in quadratic_rows]
    expected = [x[5]**2, 4*x[4]**2-x[4]*x[5],
                2*x[2]**2+4*x[2]*x[3]+x[3]**2+8*x[2]*x[4]
                +32*x[3]*x[4]+2*x[2]*x[5]-2*x[3]*x[5]+50*x[4]*x[5]]
    assert list(S.groebner(actual, *x)) == list(S.groebner(expected, *x))
    # All six normals remain free while every image equation is solved
    # through ordinary degree three. Lowest-degree row reduction produces
    # genuine initial forms of full formal equations, not a closed slice.
    terms = {(i,): value for i, value in enumerate(normal_bivectors)}
    residual_rows = {}
    stages = []
    for degree in (2, 3):
        old = sorted(terms.items(), key=lambda item: (len(item[0]), item[0]))
        rhs = {}
        for position, (monomial, left) in enumerate(old):
            for other, right in old[position:]:
                if len(monomial)+len(other) != degree:
                    continue
                key = tuple(sorted(monomial+other))
                L.accumulate(rhs.setdefault(key, {}),
                             P.sparse_column(P.linearized(left, right)),
                             F(1, 2) if monomial == other else F(1))
        correction_count = 0
        for monomial, column in rhs.items():
            residual, lift = derivative.solve(column)
            for key, coefficient in residual.items():
                residual_rows.setdefault(key, {})[monomial] = coefficient
            if lift:
                terms[monomial] = V.combine({i: -a for i, a in lift.items()}, E)
                correction_count += 1
        initials = J.initial_rows(residual_rows)
        counts = {str(d): sum(len(next(iter(row))) == d for row in initials)
                  for d in range(2, degree+1)}
        stages.append({'degree': degree, 'image_corrections': correction_count,
                       'initial_equations_by_degree': counts})
    assert stages == [
        {'degree': 2, 'image_corrections': 18, 'initial_equations_by_degree': {'2': 3}},
        {'degree': 3, 'image_corrections': 45, 'initial_equations_by_degree': {'2': 3, '3': 23}}]
    initial_polynomials = [sum(S.Rational(str(a))*S.prod(x[i] for i in m)
                              for m, a in row.items()) for row in initials]
    groebner = S.groebner(initial_polynomials, *x, order='grevlex')
    assert len(groebner.polys) == 11
    assert all(all(any(i >= 2 for i in m) for m in row) for row in initials)
    nilpotence_bounds = {}
    for i in range(2, 6):
        exponent = next(k for k in range(1, 10) if groebner.reduce(x[i]**k)[1] == 0)
        nilpotence_bounds[str(i)] = exponent
    assert nilpotence_bounds == {'2': 4, '3': 4, '4': 3, '5': 2}
    leading = [poly.LM(order=groebner.order).exponents for poly in groebner.polys]
    from itertools import product
    standard_monomials = [ex for ex in product(range(4), range(4), range(3), range(2))
                          if not any(all(a <= b for a, b in zip(lm, (0, 0)+ex))
                                     for lm in leading)]
    assert len(standard_monomials) == 15
    assert all(not (poly.as_expr().free_symbols & {x[0], x[1]}) for poly in groebner.polys)
    # Two parameter directions alone, with s=t=4 and gamma=1, dominate
    # the same component after H saturation. Compute its full tangent rank
    # over Q(p,q), not by interpolation from rational sample points.
    assert len(DomainMatrix.from_Matrix(specialized_matrix[:, :18]).rref()[1]) == 17
    coefficient_values = [parameters[0], parameters[1], S.Integer(4), S.Integer(4), S.Integer(1)]
    subfamily = {}
    for monomial, bivector in family.items():
        factor = S.prod(coefficient_values[i] for i in monomial)
        for exponents, coefficient in S.Poly(factor, *parameters[:2]).terms():
            subfamily[exponents] = P.badd(subfamily.get(exponents, [{} for _ in P.pairs]),
                                         bivector, int(coefficient))
    tangent_columns, keys = [], set()
    for euler in E:
        column = {}
        for exponents, bivector in subfamily.items():
            monomial = S.prod(parameters[i]**a for i, a in enumerate(exponents))
            for key, coefficient in P.sparse_column(P.linearized(bivector, euler)).items():
                column[key] = column.get(key, 0)+S.Rational(str(coefficient))*monomial
        tangent_columns.append(column)
        keys.update(column)
    tangent_matrix = S.Matrix([[column.get(key, 0) for column in tangent_columns]
                               for key in sorted(keys)])
    assert tangent_matrix.shape == (656, 126)
    assert len(DomainMatrix.from_Matrix(tangent_matrix).rref()[1]) == 105
    # The powers above and inclusion in (x2,x3,x4,x5) prove equality
    # of radicals. The normal tangent cone has dimension at most two;
    # restoring all fifteen H orbit directions gives the upper bound17.
    return {'version': 'v0.26', 'date': '2026-12-07', 'field': 'Q',
            'parameter_order': list(map(str, parameters)),
            'family_Euler_coefficients': [[list(m), encode(row)]
                                          for m, row in sorted(family_rows.items())],
            'all_parameter_Jacobi_identity': True,
            'common_Ga1_matrix': [[2, 3, 1], [2, 4, 1]],
            'all_family_points_G_orbit_dimension_at_most': 14,
            'chart_Pfaffian_abcd': '-1', 'family_Poisson_rank': 4,
            'generic_H_plus_family_differential_rank_over_Q_parameters': 17,
            'irreducible_H_saturation_closure_dimension': 17,
            'sample_parameters': PARAMETER_VALUES,
            'sample_Euler_coordinates': encode(point_row),
            'sample_full_tangent_dimension': 21,
            'sample_G_orbit_dimension': G_dimension,
            'sample_H_orbit_dimension': H_dimension,
            'sample_H_plus_family_differential_rank': 17,
            'sample_full_H_normal_basis': list(map(encode, normals)),
            'sample_full_normal_quadratic_obstructions': list(map(encode, quadratic_rows)),
            'quadratic_reduced_support': '(x4,x5,2*x2^2+4*x2*x3+x3^2)',
            'sample_full_local_dimension_lower_bound': 17,
            'full_normal_cubic_stages': stages,
            'full_normal_initial_equations_through_degree_three': list(map(encode, initials)),
            'full_normal_initial_Groebner_basis': [str(p.as_expr()) for p in groebner.polys],
            'initial_radical_power_witnesses': nilpotence_bounds,
            'full_normal_initial_radical': '(x2,x3,x4,x5)',
            'sample_full_local_dimension_upper_bound': 17,
            'new_full_component_dimension': 17,
            'generic_full_tangent_dimension': 21,
            'generic_stabilizer_identity_component': 'Ga1',
            'generic_H_stabilizer_identity_component': 'Ga1',
            'generic_nonreduced_uses_manuscript_proof': True,
            'generic_multiplicity_bounds': [5, 15],
            'generic_multiplicity_exact_value_not_claimed': True,
            'two_parameter_dense_slice_fixed_s_t_gamma': [4, 4, 1],
            'generic_Jacobi_matrix_shape': [656, 126],
            'generic_Jacobi_rank_over_Q_p_q': 105,
            'initial_Artinian_standard_monomials': list(map(list, standard_monomials)),
            'initial_Artinian_length': 15,
            'sample_component_uniqueness_and_full_local_ring_not_claimed': True,
            'fivefold_full_component_count_lower_bound': 7,
            'component_separation_uses_manuscript_dimension_and_stabilizer_proof': True,
            'generic_new_component_rational_center_C_and_dense_leaves': True,
            'birational_normal_form': birational_normal_form()}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    arguments = parser.parse_args()
    result = compute()
    if arguments.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: nonintegrable H-saturation dimension17; seventh full component dimension17; rational normal form.')
