#!/usr/bin/env python3
"""Ordinary constant intersections of the two new fourteen-dimensional components.

Version 0.51, 2026-12-10. At the same rational chart point, the seven
linear-isotropy directions and five evaluation derivatives have rank ten
for both representatives. Nonzero exact minors prove dominance; the
manuscript's constant-contraction and nonnegative-grading arguments then
give the ordinary scheme intersections with the reduced components.
No full Poisson primary decomposition or intersection scheme is inferred.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_open_fourteen as R
import verify_fivefold_qstar_geometry as Q
import verify_fivefold_constant_core as K

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/fivefold_qstar_fourteen_constants.json'
POINT = (0, 0, 1, 0, 0)
MINOR_COLUMNS = ([0, 1, 2, 3, 4, 5, 6, 7, 9, 10],
                 [0, 1, 2, 3, 4, 5, 6, 7, 8, 10])
EXPECTED_DETERMINANTS = (S.Integer(120), S.Rational(986175, 512))


def common_nonconstant_boundary(E, lie):
    """Two exact surfaces and the common thirteen-dimensional orbit."""
    t = S.Symbol('t', nonzero=True)
    beta = S.Symbol('beta')
    torus = S.diag(1, t**2, t**-1, 1, t**-2)
    directions = [
        {115: 1, 50: t, 39: t**3/2, 37: -t**4/4},
        {115: 1, 50: t, 37: 5*t**4/16, 39: -3*t**3/4,
         36: 5*t**5/8, 46: t**3/2, 48: -t**2/2}]
    reports = []
    for index, direction in enumerate(directions):
        base = R.symrow(R.rational(R.curve(index, R.F(1))))
        line = R.symrow(R.rational(R.LINE_DIRECTIONS[index]))
        moved_base = R.O.G.A.pullback(torus, base, t**-1)
        moved_line = R.O.G.A.pullback(torus, line, t**-1)
        expected_base = R.curve(index, t)
        R.O.G.A.equal(moved_base, expected_base)
        R.O.G.A.equal(moved_line, {i: t**2*S.sympify(c)
                                 for i, c in direction.items()})
        surface = dict(expected_base)
        R.L.accumulate(surface, direction, beta)
        assert all(S.cancel(c).is_polynomial(t, beta) for c in surface.values())
        limit = {i: S.sympify(c).subs(t, 0) for i, c in surface.items()
                 if S.sympify(c).subs(t, 0)}
        expected_limit = R.symrow(R.O.AFFINE_POINT) | {115: beta}
        R.O.G.A.equal(limit, expected_limit)
        ctx = flint.fmpq_mpoly_ctx.get(('t', 'beta'))
        sparse_surface = {
            i: ctx.from_dict({m: flint.fmpq(str(c))
                              for m, c in S.Poly(S.expand(v), t, beta).terms()})
            for i, v in surface.items()}
        q = Q.V.combine(sparse_surface, E)
        assert not any(Q.P.linearized(q, q))
        reports.append({
            'component': f'C14_q_{index+1}',
            'torus_scaled_line_direction': Q.EF.encode(direction),
            'surface': 'Gamma_j(t)+beta*D_j(t)',
            'entire_Euler_identity':
                'T(t)^*(Gamma_j(1)+beta*t^(-2)*L_j)=Gamma_j(t)+beta*D_j(t)',
            'entire_two_parameter_Jacobi_zero': True,
            'limit_at_t_zero': Q.EF.encode(expected_limit),
        })
    point = dict(R.O.AFFINE_POINT)
    R.L.accumulate(point, {115: 1}, R.F(1))
    tensor = Q.V.combine(point, E)
    assert not any(Q.P.linearized(tensor, tensor))
    jacobi, jacobi_certificate = R.O.compact_rank([
        Q.P.sparse_column(Q.P.linearized(tensor, e)) for e in E])
    columns = [Q.P.sparse_column(Q.P.lie_derivative(field, tensor))
               for field in lie]
    gspan, gcertificate = R.O.compact_rank(columns)
    hspan, hcertificate = R.O.compact_rank(columns + [Q.P.sparse_column(tensor)])
    assert (126-len(jacobi), len(gspan), len(hspan)) == (22, 13, 13)
    R.O.G.A.equal(R.O.G.A.pullback(torus, R.symrow(point), t**-1),
                  R.symrow(R.O.AFFINE_POINT) | {115: t**2})
    return {
        'common_point_Euler': Q.EF.encode(point),
        'two_surfaces': reports,
        'torus_matrix': Q.encode_matrix(torus),
        'torus_radical_multiplier': str(t**-1),
        'all_126_Jacobi_rank': jacobi_certificate,
        'G_orbit_rank_certificate': gcertificate,
        'H_orbit_rank_certificate': hcertificate,
        'full_T_G_H_dimensions': [22, 13, 13],
        'common_nonzero_line_is_one_H_orbit': True,
        'Gamma13': 'closure(H.(p_a+E115))',
        'Gamma13_contains_p_a_and_p_o': True,
        'Sigma13_has_H_orbit_dimension_at_most_10':
            'five translations fix every constant tensor; scalar multiples are G-conjugate; rank bound is closed',
        'Gamma13_and_Sigma13_distinct_intersection_components': True,
        'p_open_not_in_Sigma13': 'H orbit dimension12 exceeds10',
        'full_intersection_exhaustion_not_claimed': True,
    }


def compute():
    E, _, _, lie = Q.C.chart_model()
    chart = S.symbols('a b c d e')
    pairs = list(combinations(range(5), 2))
    upper = lambda matrix: S.Matrix([matrix[i, j] for i, j in pairs])
    polynomial = lambda p: sum(
        S.Rational(str(c)) * S.prod(x**n for x, n in zip(chart, m[:5]))
        for m, c in p.items())
    linear = [S.Matrix([polynomial(p) for p in lie[i][:5]]).jacobian(chart)
              for i in K.LINEAR_LIE_INDICES]
    assert K.LINEAR_LIE_INDICES == [0, 4, 8, 9, 12, 13, 14]
    assert all(not entry.free_symbols for matrix in linear for entry in matrix)
    substitution = dict(zip(chart, POINT))
    sparse_point = list(map(R.F, POINT)) + [R.F(0)]
    reports = []
    for index in range(2):
        row = R.rational(R.curve(index, R.F(1)))
        R.L.accumulate(row, R.rational(R.LINE_DIRECTIONS[index]), R.F(1))
        tensor = Q.V.combine(row, E)
        assert not any(Q.P.linearized(tensor, tensor))
        chart_matrix = Q.chart_matrix(tensor, chart)
        value = chart_matrix.subs(substitution)
        derivative = S.Matrix.hstack(
            *[upper(A*value + value*A.T) for A in linear],
            upper(chart_matrix).jacobian(chart).subs(substitution))
        columns = MINOR_COLUMNS[index]
        determinant = S.factor(derivative[:, columns].det())
        assert determinant == EXPECTED_DETERMINANTS[index]
        assert len(derivative.rref()[1]) == 10

        # Independent representation path: sparse polynomial differentiation
        # and evaluation, followed by a Flint rational determinant. It does
        # not parse the symbolic chart matrix or its calculated Jacobian.
        sparse_value = [[Q.P.evaluate(Q.P.entry(tensor, i, j), sparse_point)
                         for j in range(5)] for i in range(5)]
        sparse_linear = [
            [[Q.P.evaluate(Q.P.diff(lie[k][i], j), sparse_point)
              for j in range(5)] for i in range(5)]
            for k in K.LINEAR_LIE_INDICES]
        sparse_columns = []
        for A in sparse_linear:
            sparse_columns.append([
                sum(A[i][k]*sparse_value[k][j] + sparse_value[i][k]*A[j][k]
                    for k in range(5)) for i, j in pairs])
        for k in range(5):
            sparse_columns.append([
                Q.P.evaluate(Q.P.diff(Q.P.entry(tensor, i, j), k), sparse_point)
                for i, j in pairs])
        sparse_matrix = flint.fmpq_mat([
            [flint.fmpq(str(column[i])) for column in sparse_columns]
            for i in range(10)])
        assert all(S.Rational(str(sparse_matrix[i, j])) == derivative[i, j]
                   for i in range(10) for j in range(12))
        independent_minor = flint.fmpq_mat([
            [sparse_matrix[i, j] for j in columns] for i in range(10)])
        independent_determinant = independent_minor.det()
        assert S.Rational(str(independent_determinant)) == determinant
        assert sparse_matrix.rank() == 10

        reports.append({
            'component': f'C14_q_{index+1}',
            'representative_Euler': Q.EF.encode(row),
            'all_126_intrinsic_Jacobi_zero': True,
            'evaluation_point': list(POINT),
            'evaluated_matrix': Q.encode_matrix(value),
            'full_differential_10_by_12': Q.encode_matrix(derivative),
            'rank': 10,
            'minor_rows': list(range(10)),
            'minor_columns': columns,
            'minor_determinant': str(determinant),
            'sparse_polynomial_differentiation_and_Flint_determinant':
                str(independent_determinant),
            'ordinary_scheme_constant_intersection': 'W0=A10',
            'full_constant_space_and_Q000_contained': True,
        })
    boundary = common_nonconstant_boundary(E, lie)
    sources = [Path(__file__), Path(R.__file__), Path(Q.__file__), Path(K.__file__)]
    return {
        'version': '0.51', 'date': '2026-12-10', 'field': 'Q',
        'source_sha256': {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest()
                          for p in sources},
        'row_order': [list(pair) for pair in pairs],
        'column_order': 'seven linear L directions, then a,b,c,d,e evaluation derivatives',
        'linear_Lie_indices': K.LINEAR_LIE_INDICES,
        'linear_chart_matrices': list(map(Q.encode_matrix, linear)),
        'components': reports,
        'nonconstant_common_boundary': boundary,
        'geometric_conclusion_uses': [
            'lem:fivefold-constant-evaluation-dominance',
            'lem:fivefold-constant-intersection-grading',
            'thm:fivefold-qstar-two-fourteen-components'],
        'new_component_count': 0,
        'certified_total_component_lower_bound': 38,
        'known_rank_four_component_constant_partition': {
            'W0': 30, 'Xi8': 3, 'Xi6': 1, 'Omega8': 2, 'decic': 1},
        'known_components_through_Q000': 34,
        'known_components_containing_W0': 30,
        'two_common_dimension_13_boundaries': ['Sigma13=closure(G.W0)',
                                              'Gamma13=closure(H.(p_a+E115))'],
        'dimension_of_reduced_intersection_of_the_two_components': 13,
        'other_intersection_components_not_excluded': True,
        'full_Poisson_primary_structure_not_claimed': True,
        'full_global_exhaustion_not_claimed': True,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: both new14 components have ordinary constant intersection W0; '
          'exact minors 120 and 986175/512; Q000/W0 counts 34/30; '
          'two distinct dimension13 common boundaries with exact contractions.')


if __name__ == '__main__':
    main()
