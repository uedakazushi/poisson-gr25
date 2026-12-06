#!/usr/bin/env python3
"""Borel fixed directions and actual contractions at the isolated representative.

The 84-dimensional normal representation has a 10-dimensional unipotent
socle, with projective fixed locus two points and four P1's.  Two nonnegative
cocharacters on the entire 239-dimensional transverse slice capture all but
the central P1 in two actual linear A7 families.  Their G-saturations are the
21-dimensional nilpotent families N_(2,4) and N_(1,3).

The central two-normal-variable closed restriction has ideal
x*(x-2*y)*(x,y)^2.  An explicit Poisson arc with tangent (-2,1) verifies that
this restriction cannot be used to exclude directions in the full normal
cone.  No component exhaustion at the isolated point is asserted.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import lcm
from pathlib import Path
import json

import polyvectors as P
from verify_borel_reduction import BWEIGHTS
from verify_bd_components import rational_kernel
from verify_mixed_fixed_directions import accumulate, combination, coordinates_in_span
from verify_mixed_isolated_point import matrix_product, vector_from_matrix
from verify_pure_twenty import exact_rank_certificate


ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_isolated_borel.json'
TORUS = [[1, 0, -1, 0, 0], [0, 0, 0, 1, -1], [1, 1, 1, 0, 0]]
ROOTS = [(0, 1), (1, 2), (0, 2), (0, 3), (0, 4), (3, 2), (4, 2), (3, 4)]
SOCLE = [{234: 1}, {4: 1}, {44: 1, 41: -2}, {45: 1},
         {13: 1}, {34: 1}, {2: 1}, {28: 1}, {36: 1}, {76: 1}]
SOCLE_CHARS = [(-1, 0, -2), (-1, 0, 0), (-1, 0, 0), (-1, 0, 2),
               (-1, 1, -1), (-1, 1, -1), (-1, 1, 1), (-1, 1, 1),
               (-1, 2, 0), (-1, 2, 0)]
FIXED = {
    'N_2,4': {'cocharacter': (-2, -1, 1),
              'B_indices': [234, 13, 34, 36, 76, 221, 231],
              'flag_blocks': [[0, 3], [1, 4], [2]],
              'center': [(0, 2), (3, 2)], 'sample_tangent': 60},
    'N_1,3': {'cocharacter': (-2, -1, -1),
              'B_indices': [45, 2, 28, 36, 76, 69, 77],
              'flag_blocks': [[0], [1, 3], [2, 4]],
              'center': [(0, 2), (0, 4)], 'sample_tangent': 64},
}
SAMPLE = [1, 2, 3, 5, 7, 11, 13]


def row_json(row):
    return {str(i): str(c) for i, c in sorted(row.items())}


def pfaffian_four(vector):
    point = [1, 2, 3, 5, 7, 11]
    for i, j, k, ell in combinations(range(6), 4):
        value = P.add(P.add(P.mul(P.entry(vector, i, j), P.entry(vector, k, ell)),
                            P.mul(P.entry(vector, i, k), P.entry(vector, j, ell)), -1),
                      P.mul(P.entry(vector, i, ell), P.entry(vector, j, k)))
        evaluated = P.evaluate(value, point)
        if evaluated:
            return {'coordinates': [i, j, k, ell], 'point': point, 'value': evaluated}
    raise AssertionError('rank-four witness not found')


def image_solver(q, source, jacobi):
    _, selected, _ = P.rank_columns(jacobi, keep_certificate=True)
    indices = [source[i] for i in selected]
    assert len(indices) == 155
    pivots = {}
    for index in indices:
        vector = {r: F(c) for r, c in P.sparse_column(P.linearized(q, P.B[index])).items()}
        lift = {index: F(1)}
        while vector:
            pivot = min(vector)
            if pivot not in pivots:
                scale = vector[pivot]
                pivots[pivot] = ({r: c/scale for r, c in vector.items()},
                                 {i: c/scale for i, c in lift.items()})
                break
            scale = vector[pivot]
            old, old_lift = pivots[pivot]
            accumulate(vector, old, -scale)
            accumulate(lift, old_lift, -scale)
        assert vector

    def solve(column):
        vector, lift = column.copy(), {}
        for pivot, (old, old_lift) in sorted(pivots.items()):
            scale = vector.get(pivot, 0)
            if scale:
                accumulate(vector, old, -scale)
                accumulate(lift, old_lift, scale)
        return vector, lift

    return indices, solve


def central_restriction(q, source, jacobi, central):
    """Compute the complete closed restriction after all image elimination."""
    image_indices, solve = image_solver(q, source, jacobi)
    terms = {(0,): central[0], (1,): central[1]}
    equations, stages = {}, []
    for degree in range(2, 13):
        rhs = {}
        items = sorted(terms.items())
        for i, (m, left) in enumerate(items):
            for n, right in items[i:]:
                if len(m) + len(n) != degree:
                    continue
                monomial = tuple(sorted(m+n))
                column = P.sparse_column(P.linearized(left, right))
                accumulate(rhs.setdefault(monomial, {}), column,
                           F(1, 2) if m == n else F(1))
        if degree > 10:
            assert not any(rhs.values())
        corrections, residual_monomials = {}, 0
        for monomial, column in rhs.items():
            residual, lift = solve(column)
            if residual:
                residual_monomials += 1
                for row, coefficient in residual.items():
                    equations.setdefault(row, {})[monomial] = coefficient
            if lift:
                assert degree <= 6
                corrections[monomial] = combination(P.B, {i: -c for i, c in lift.items()})
        terms.update(corrections)
        stages.append({'degree': degree, 'correction_monomials': len(corrections),
                       'residual_monomials': residual_monomials})
    # A lexicographic Groebner basis, checked here without a CAS dependency.
    basis = [
        {(4, 0): F(1), (1, 3): F(-8)},
        {(3, 1): F(1), (1, 3): F(-4)},
        {(2, 2): F(1), (1, 3): F(-2)},
    ]

    def remainder(polynomial):
        polynomial = polynomial.copy()
        while polynomial:
            monomial = max(polynomial)
            coefficient = polynomial[monomial]
            for divisor in basis:
                leading = max(divisor)
                if all(a >= b for a, b in zip(monomial, leading)):
                    shift = tuple(a-b for a, b in zip(monomial, leading))
                    for exponent, value in divisor.items():
                        target = tuple(a+b for a, b in zip(exponent, shift))
                        new = polynomial.get(target, 0) - coefficient * value
                        if new:
                            polynomial[target] = new
                        elif target in polynomial:
                            del polynomial[target]
                    break
            else:
                return polynomial
        return {}

    polynomials = [{(m.count(0), m.count(1)): c for m, c in eq.items()}
                   for eq in equations.values()]
    assert all(not remainder(eq) for eq in polynomials)
    quartics = [eq for eq in polynomials if all(sum(m) == 4 for m in eq)]
    rank, quartic_solver = coordinates_in_span(quartics)
    assert rank == 3
    assert all(not quartic_solver(g)[0] for g in basis)
    # The basis is f*(x^2+2xy+4y^2), f*(xy+2y^2), f*y^2,
    # with f=x*(x-2y), hence its ideal is f*(x,y)^2.
    assert rational_kernel(polynomials)[0] == 31
    return image_indices, {
        'normal_directions': [SOCLE[1], SOCLE[2]],
        'stages': stages,
        'independent_residual_polynomial_count': 31,
        'lex_basis': ['x^4-8*x*y^3', 'x^3*y-4*x*y^3', 'x^2*y^2-2*x*y^3'],
        'exact_ideal': 'x*(x-2*y)*(x,y)^2',
        'radical': '(x*(x-2*y))',
        'is_full_normal_cone_restriction': False,
    }


def counterexample_arc(q, central, orbit, normals, normal_characters, image_indices):
    J = [[0]*5 for _ in range(5)]
    J[0][1] = J[1][2] = 1
    diagonal = [2, 0, 0, -1, -1]
    D = [[diagonal[i] if i == j else 0 for j in range(5)] for i in range(5)]
    JD, DJ = matrix_product(J, D), matrix_product(D, J)
    middle = [[JD[i][j]+DJ[i][j] for j in range(5)] for i in range(5)]
    a0, a1 = vector_from_matrix(J), vector_from_matrix(D)
    b0, b1, b2 = map(vector_from_matrix,
                     [matrix_product(J, J), middle, matrix_product(D, D)])
    coefficients = [P.wedge(a0, b0), P.badd(P.wedge(a1, b0), P.wedge(a0, b1)),
                    P.badd(P.wedge(a1, b1), P.wedge(a0, b2)), P.wedge(a1, b2)]
    assert not any(P.badd(coefficients[0], q, -1))
    tangent = P.badd(central[1], central[0], -2)
    assert not any(P.badd(coefficients[1], tangent, -1))
    for degree in range(7):
        value = [{} for _ in P.triples]
        for i, left in enumerate(coefficients):
            j = degree-i
            if 0 <= j < 4:
                value = P.badd(value, P.linearized(left, coefficients[j]))
        assert not any(value)
    rank, solve = coordinates_in_span([P.sparse_column(v)
                                      for v in orbit+normals+[P.B[i] for i in image_indices]])
    assert rank == 252
    residual, lift = solve(P.sparse_column(coefficients[2]))
    assert not residual
    second_normals = {i-13: c for i, c in lift.items() if 13 <= i < 97}
    assert len(second_normals) == 7
    assert {normal_characters[i] for i in second_normals} == {(-2, 0, 0)}
    return {'matrix_J': J, 'matrix_D_diagonal': diagonal,
            'arc': 'rho(J+t*D) wedge rho((J+t*D)^2)',
            'central_first_normal_coordinates': [-2, 1],
            'full_Jacobi_identity': True,
            'second_order_other_normal_coordinates': row_json(second_normals),
            'second_order_other_normal_character': [-2, 0, 0],
            'central_closed_restriction_radical_at_first_direction': 8}


def compute():
    J = [[0]*5 for _ in range(5)]
    J[0][1] = J[1][2] = 1
    q = P.badd(P.B[0], P.B[26], -1)
    assert not any(P.badd(q, P.wedge(vector_from_matrix(J),
                                     vector_from_matrix(matrix_product(J, J))), -1))
    oldJ = [[0]*5 for _ in range(5)]
    oldJ[0][1] = oldJ[0][3] = -1
    oldJ[1][4] = 1
    G = [[-1, 0, 0, 0, 0], [0, 1, 0, 0, -1], [0, 0, 0, 1, 0],
         [0, 0, 0, 0, 1], [0, 0, 1, 0, 0]]
    inverse = [[-1, 0, 0, 0, 0], [0, 1, 0, 1, 0], [0, 0, 0, 0, 1],
               [0, 0, 1, 0, 0], [0, 0, 0, 1, 0]]
    assert matrix_product(G, inverse) == [[int(i == j) for j in range(5)] for i in range(5)]
    assert matrix_product(oldJ, G) == matrix_product(G, J)
    assert all(not any(P.lie_derivative(P.vf(*root), q)) for root in ROOTS+[(4, 3)])
    for index, diagonal in enumerate(TORUS):
        matrix = [[diagonal[i] if i == j else 0 for j in range(5)] for i in range(5)]
        assert not any(P.badd(P.lie_derivative(vector_from_matrix(matrix), q),
                              q, 3 if index == 0 else 0))
    characters = [tuple(sum(a*b for a, b in zip(w, h)) - (3 if k == 0 else 0)
                        for k, h in enumerate(TORUS)) for w in BWEIGHTS]
    orbit_all = [P.lie_derivative(v, q) for v in P.vectors]+[q]
    orbit_certificate = exact_rank_certificate([P.sparse_column(v) for v in orbit_all])
    assert orbit_certificate['rank_Q'] == 13
    _, orbit_indices, _ = P.rank_columns([P.sparse_column(v) for v in orbit_all], keep_certificate=True)
    orbit = [orbit_all[i] for i in orbit_indices]
    order = sorted(range(276), key=lambda i: (-characters[i][0], characters[i][1:], i))
    _, selected, _ = P.rank_columns([P.sparse_column(v) for v in orbit+[P.B[i] for i in order]],
                                    keep_certificate=True)
    source = [order[i-13] for i in selected[13:]]
    assert len(source) == 239 and all(characters[i][0] < 0 for i in source)
    jacobi = [P.sparse_column(P.linearized(q, P.B[i])) for i in source]
    groups = defaultdict(list)
    for i, index in enumerate(source):
        groups[characters[index]].append(i)
    normals, normal_rows, normal_chars = [], [], []
    for character, indices in sorted(groups.items()):
        _, kernel = rational_kernel([jacobi[i] for i in indices])
        for relation in kernel:
            row = {source[indices[i]]: c for i, c in relation.items()}
            normal_rows.append(row)
            normals.append(combination(P.B, row))
            normal_chars.append(character)
    assert len(normals) == 84
    assert Counter(-c[0] for c in normal_chars) == {1: 18, 2: 48, 3: 18}
    rank, solve = coordinates_in_span([P.sparse_column(v) for v in orbit+normals])
    assert rank == 97
    assert rational_kernel(jacobi)[0] == 155
    actions = []
    for root in ROOTS:
        action = []
        for normal in normals:
            column = {r: -c for r, c in P.sparse_column(P.lie_derivative(P.vf(*root), normal)).items()}
            residual, lift = solve(column)
            assert not residual
            action.append({i-13: c for i, c in lift.items() if i >= 13})
        actions.append(action)
    joint = [{(a, j): c for a, action in enumerate(actions) for j, c in action[i].items()}
             for i in range(84)]
    rank, kernel = rational_kernel(joint)
    assert rank == 74 and len(kernel) == 10
    denominator = lcm(*(c.denominator for column in joint for c in column.values()))
    joint_certificate = exact_rank_certificate([{r: int(c*denominator) for r, c in column.items()}
                                                for column in joint])
    assert joint_certificate['rank_Q'] == 74
    for relation, expected_row, expected_char in zip(kernel, SOCLE, SOCLE_CHARS):
        assert {normal_chars[i] for i in relation} == {expected_char}
        actual = combination(normals, relation)
        assert not any(P.badd(actual, combination(P.B, expected_row), -1))

    fixed_results = {}
    for name, data in FIXED.items():
        cocharacter, fixed_indices = data['cocharacter'], data['B_indices']
        values = [sum(a*b for a, b in zip(cocharacter, characters[i])) for i in source]
        assert min(values) == 0
        assert {source[i] for i, value in enumerate(values) if value == 0} == set(fixed_indices)
        fixed_vectors = [P.B[i] for i in fixed_indices]
        assert all(not any(P.linearized(q, v)) for v in fixed_vectors)
        assert all(not any(P.linearized(v, w)) for v, w in combinations_with_replacement(fixed_vectors, 2))
        # Each vector belongs to Z wedge rad(P) for the indicated three-block flag.
        blocks, center = data['flag_blocks'], data['center']
        radical = [(i, j) for a in range(3) for b in range(a+1, 3)
                   for i in blocks[a] for j in blocks[b]]
        center_radical = [P.wedge(P.vf(*z), P.vf(*r)) for z in center for r in radical]
        linear_rank, linear_solver = coordinates_in_span([P.sparse_column(v) for v in center_radical])
        assert linear_rank == 13
        assert all(not linear_solver(P.sparse_column(v))[0] for v in [q]+fixed_vectors)
        sample = combination(fixed_vectors, dict(enumerate(SAMPLE)))
        sample = P.badd(q, sample)
        sample_orbit = [P.sparse_column(P.lie_derivative(v, sample)) for v in P.vectors]
        G_certificate = exact_rank_certificate(sample_orbit)
        H_certificate = exact_rank_certificate(sample_orbit+[P.sparse_column(sample)])
        saturation = exact_rank_certificate(sample_orbit+[P.sparse_column(v) for v in fixed_vectors])
        sample_J = exact_rank_certificate([P.sparse_column(P.linearized(sample, v)) for v in P.B])
        assert G_certificate['rank_Q'] == H_certificate['rank_Q'] == 17
        assert saturation['rank_Q'] == 21
        assert 252-sample_J['rank_Q'] == data['sample_tangent']
        assert not P.bivector_pfaffian(sample)
        fixed_results[name] = {
            'cocharacter_in_T': cocharacter, 'fixed_B_indices': fixed_indices,
            'all_239_weights_nonnegative': True,
            'all_self_and_mutual_Jacobi_brackets_zero': True,
            'flag_blocks_zero_based': blocks, 'center_matrix_units_zero_based': center,
            'center_wedge_radical_linear_dimension': 13,
            'flag_dimension': 8, 'saturation_dimension': 21,
            'sample_parameters': SAMPLE, 'sample_G_orbit': G_certificate,
            'sample_H_orbit': H_certificate, 'saturation_differential': saturation,
            'sample_Jacobi': sample_J, 'sample_full_tangent_dimension': data['sample_tangent'],
            'sample_rank_four_witness': pfaffian_four(sample),
            'generic_full_tangent_dimension_determined': False,
        }
    # A cocharacter vanishing on (-1,0,0) has first coefficient zero.
    # The four displayed source weights then force its other two coefficients
    # to vanish if every slice weight is nonnegative.
    opposing = [36, 40, 45, 234]
    assert all(i in source for i in opposing)
    assert [characters[i] for i in opposing] == [(-1, 2, 0), (-1, -2, 0),
                                                (-1, 0, 2), (-1, 0, -2)]
    central = [combination(P.B, SOCLE[i]) for i in [1, 2]]
    image_indices, restriction = central_restriction(q, source, jacobi, central)
    arc = counterexample_arc(q, central, orbit, normals, normal_chars, image_indices)
    return json.loads(json.dumps({
        'schema_version': 1, 'field': 'Q', 'canonical_base_B_coefficients': {0: 1, 26: -1},
        'conjugating_matrix_from_canonical_to_pi_m_plus_B2': G,
        'stabilizer_torus_diagonal_generators': TORUS, 'torus_scalar_characters': [-3, 0, 0],
        'unipotent_root_units_zero_based': ROOTS, 'Borel_dimension': 11,
        'H_stabilizer_dimension': 12, 'base_orbit': orbit_certificate,
        'slice_B_indices': source, 'normal_characters': normal_chars,
        'normal_dimension': 84, 'joint_unipotent_action': joint_certificate,
        'unipotent_invariant_dimension': 10, 'socle_B_coefficients': SOCLE,
        'socle_characters': SOCLE_CHARS, 'projective_fixed_locus_dimensions': [0, 1, 0, 1, 1, 1],
        'actual_fixed_families': fixed_results,
        'central_P1_no_nontrivial_nonnegative_torus_cocharacter': True,
        'opposing_slice_weight_B_indices': opposing,
        'central_closed_restriction': restriction,
        'counterexample_to_direction_exclusion_from_closed_restriction': arc,
        'full_components_captured': 'two actual A7 opens OR the central P1 in the normal cone',
        'full_local_components_classified': False,
    }))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: isolated Borel socle 10; two A7 contractions; N24/N13 saturations; '
          'central restriction and integrable counterexample arc')
