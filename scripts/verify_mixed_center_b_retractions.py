#!/usr/bin/env python3
"""Three actual A7 fixed families over the general F2 ratio parameter.

At p_c=B49+c B68, c != 0,+1,-1, an explicit 238-dimensional linear
space is transverse to the thirteen orbit directions and the ratio.
Three stabilizer cocharacters act nonnegatively on the ENTIRE affine
space and fix exactly seven coordinates each.  All forty-five pairwise
Jacobi identities in each nine-vector span vanish, so the fixed schemes
are actual A7's with zero defining ideal, not truncated deformation jets.

The manuscript's relative etale/normal-cone argument captures components
containing the whole fourteen-dimensional ratio family. Components that
meet only a special ratio, and local branches at the A7 points, are not
classified by this calculation.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json

import sympy as S

import polyvectors as P
from verify_bd_components import rational_kernel
from verify_borel_reduction import BWEIGHTS
from verify_mixed_center_b import (
    GAMMA, RELATIVE_FIXED_INDICES, from_B, orbit_columns, pencil_rank,
    relative_normal_form,
)
from verify_mixed_fixed_atlas import diagonal_vector
from verify_pure_twenty import exact_rank_certificate

CERTIFICATE = Path(__file__).resolve().parents[1] / 'certificates' / 'mixed_center_b_retractions.json'
COCHARACTERS = [(-1, -1, 0, 1, 0), (-1, -1, -1, 0, 0), (-1, -1, 0, 0, 0)]
FIXED_INDICES = [[23, 27, 52, 61, 105, 126, 135],
                 [52, 53, 73, 126, 127, 143, 185],
                 [23, 24, 26, 27, 28, 105, 106]]
SAMPLE_PARAMETERS = [1, 2, 3, 4, 5, 6, 7]
DUAL_SAMPLE_DIRECTIONS = [45, 2, 28, 36, 76, 69, 77]
DUAL_SAMPLE_PARAMETERS = [1, 2, 3, 5, 7, 11, 13]


def evaluated_pfaffian(q, size):
    point = [1, 2, 3, 5, 7, 11]
    for indices in combinations(range(6), size):
        matrix = [[P.evaluate(P.entry(q, i, j), point) for j in indices] for i in indices]
        value = P.pfaffian(matrix)
        if value:
            return {'point': point, 'indices': indices, 'value': value}
    raise AssertionError('Missing Pfaffian witness')


def radical_wedge_data(kind):
    """Geometric ambient spaces giving the upper dimension bound 21."""
    if kind == 0:
        roots = [(0, 2), (0, 4), (1, 2), (1, 4),
                 (0, 3), (1, 3), (2, 3), (4, 3)]
        center = {(0, 3), (1, 3)}
        pairs = [(u, v) for u, v in combinations(roots, 2)
                 if u in center or v in center]
        # A two-step radical, with precisely the displayed two-dimensional center.
        for (i, j), (k, l) in combinations(roots, 2):
            if j == k:
                assert (i, l) in center
            if l == i:
                assert (k, j) in center
        assert all(j != k and l != i for i, j in center for k, l in roots)
        expected, flag_dimension = 13, 8
    elif kind == 1:
        roots = [(i, j) for i in [0, 1, 2] for j in [3, 4]]
        pairs = list(combinations(roots, 2))
        expected, flag_dimension = 15, 6
    else:
        roots = [(i, j) for i in [0, 1] for j in [2, 3, 4]]
        pairs = list(combinations(roots, 2))
        expected, flag_dimension = 15, 6
    if kind:
        assert all(j != k and l != i for (i, j), (k, l) in combinations(roots, 2))
    allowed_pairs = {frozenset(pair) for pair in pairs}
    for index in [49, 68]+FIXED_INDICES[kind]:
        assert frozenset(P.labels[j] for j in P.gpairs[index]) in allowed_pairs
    bivectors = [P.wedge(P.vf(*u), P.vf(*v)) for u, v in pairs]
    assert rational_kernel([P.sparse_column(v) for v in bivectors])[0] == expected
    for u, v in combinations_with_replacement(bivectors, 2):
        assert not any(P.linearized(u, v))
    return {
        'matrix_roots': roots, 'dimension_of_linear_Poisson_space': expected,
        'parameterizing_flag_dimension': flag_dimension,
        'saturation_dimension_upper_bound': expected+flag_dimension,
        'pairwise_Jacobi_identities': expected*(expected+1)//2,
    }


def derived_stabilizer(q, center):
    """Recover the matrix center intrinsically from the full G stabilizer."""
    rank, kernel = rational_kernel(orbit_columns(q))
    assert rank == 17 and len(kernel) == 7

    def matrix(relation):
        result = {}
        for index, coefficient in relation.items():
            i, j = P.labels[index]
            result[i, j] = result.get((i, j), 0)+coefficient
            if i == j:
                result[4, 4] = result.get((4, 4), 0)-coefficient
        return {ij: a for ij, a in result.items() if a}

    def product(a, b):
        result = {}
        for (i, j), coefficient in a.items():
            for (k, l), value in b.items():
                if j == k:
                    result[i, l] = result.get((i, l), 0)+coefficient*value
        return {ij: a for ij, a in result.items() if a}

    matrices = [matrix(relation) for relation in kernel]
    brackets = []
    for a, b in combinations(matrices, 2):
        bracket = product(a, b)
        for ij, value in product(b, a).items():
            bracket[ij] = bracket.get(ij, 0)-value
        brackets.append({ij: a for ij, a in bracket.items() if a})
    assert rational_kernel(brackets)[0] == 2
    assert {ij for bracket in brackets for ij in bracket} == set(center)
    images = [{i: bracket[i, j] for i in range(5) if (i, j) in bracket}
              for bracket in brackets for j in range(5)]
    common_kernel = [{(k, i): bracket[i, j] for k, bracket in enumerate(brackets)
                      for i in range(5) if (i, j) in bracket} for j in range(5)]
    return {
        'full_G_stabilizer_Lie_dimension': 7,
        'full_G_stabilizer_Lie_basis': kernel,
        'derived_Lie_dimension': 2,
        'derived_matrix_support': sorted(center),
        'sum_of_images_dimension_in_V': rational_kernel(images)[0],
        'common_kernel_dimension_in_V': 5-rational_kernel(common_kernel)[0],
    }


def dual_nilpotent_geometry():
    """The second 21-dimensional two-step family, of flag type (1,3)."""
    roots = [(0, 1), (0, 3), (0, 2), (0, 4),
             (1, 2), (1, 4), (3, 2), (3, 4)]
    center = {(0, 2), (0, 4)}
    for (i, j), (k, l) in combinations(roots, 2):
        if j == k:
            assert (i, l) in center
        if l == i:
            assert (k, j) in center
    assert all(j != k and l != i for i, j in center for k, l in roots)
    pairs = [(u, v) for u, v in combinations(roots, 2) if u in center or v in center]
    family = [P.wedge(P.vf(*u), P.vf(*v)) for u, v in pairs]
    assert rational_kernel([P.sparse_column(v) for v in family])[0] == 13
    for u, v in combinations_with_replacement(family, 2):
        assert not any(P.linearized(u, v))
    qj = P.wedge([P.add(a, b) for a, b in zip(P.vf(0, 1), P.vf(1, 2))], P.vf(0, 2))
    assert qj == from_B({0: 1, 26: -1})
    row = {0: 1, 26: -1, **dict(zip(DUAL_SAMPLE_DIRECTIONS, DUAL_SAMPLE_PARAMETERS))}
    sample = from_B(row)
    allowed_pairs = {frozenset(pair) for pair in pairs}
    assert all(frozenset(P.labels[j] for j in P.gpairs[i]) in allowed_pairs for i in row)
    # The whole isolated-point A7 is homogeneous, so scalar orbits add no dimension.
    h = (-2, -1, 0, -1, 0)
    assert all(sum(a*b for a, b in zip(h, BWEIGHTS[i])) == -3 for i in row)
    orbit = orbit_columns(sample)
    G = exact_rank_certificate(orbit)
    H = exact_rank_certificate(orbit+[P.sparse_column(sample)])
    saturation = exact_rank_certificate(orbit+[
        P.sparse_column(P.B[i]) for i in DUAL_SAMPLE_DIRECTIONS])
    J = exact_rank_certificate([P.sparse_column(P.linearized(sample, b)) for b in P.B])
    assert [G['rank_Q'], H['rank_Q'], saturation['rank_Q'], J['rank_Q']] == [17, 17, 21, 188]
    assert not P.bivector_pfaffian(sample)
    derived = derived_stabilizer(sample, center)
    assert [derived['sum_of_images_dimension_in_V'], derived['common_kernel_dimension_in_V']] == [1, 3]
    return {
        'name': 'N_1,3', 'flag_dimensions': [1, 3],
        'matrix_radical_roots': roots, 'matrix_center_roots': sorted(center),
        'linear_Poisson_dimension': 13, 'pairwise_Jacobi_identities': 91,
        'flag_parameter_dimension': 8, 'saturation_dimension': 21,
        'generic_G_and_H_orbit_dimension': 17, 'generic_Poisson_rank': 4,
        'sample_B_coefficients': row, 'sample_G_orbit': G, 'sample_H_orbit': H,
        'sample_orbit_plus_seven_directions': saturation,
        'sample_Jacobi': J, 'sample_full_tangent_dimension': 64,
        'sample_nonzero_four_Pfaffian': evaluated_pfaffian(sample, 4),
        'sample_derived_stabilizer': derived,
        'generic_full_tangent_dimension_determined': False,
    }


def compute():
    # Greedy exact elimination chooses the same raw B-coordinate complement
    # at every c in the displayed open set. No reductive slice theorem is used.
    constant = orbit_columns(P.B[49])+[
        P.sparse_column(P.B[49]), P.sparse_column(P.B[68])]+[
        P.sparse_column(b) for b in P.B]
    coefficient = orbit_columns(P.B[68])+[P.sparse_column(P.B[68]), {}]+[{} for _ in P.B]
    transverse, determinant = pencil_rank(constant, coefficient, 'c')
    c = S.Symbol('c')
    assert transverse['rank_over_function_field'] == 252
    assert S.expand(determinant-24414062500000000000*c**4*(c-1)**2*(c+1)**2) == 0
    selected = transverse['minor_columns_in_order']
    orbit_indices = [i for i in selected if i < 24]
    assert len(orbit_indices) == 13 and 24 not in selected and 25 in selected
    raw = [i-26 for i in selected if i >= 26]
    assert len(raw) == 238

    records, detected = [], set()
    for kind, (h, expected) in enumerate(zip(COCHARACTERS, FIXED_INDICES)):
        scalar = -sum(a*b for a, b in zip(h, GAMMA))
        vector = diagonal_vector(h)
        for index in [49, 68]:
            assert not any(P.badd(P.lie_derivative(vector, P.B[index]), P.B[index], -scalar))
        weights = [scalar+sum(a*b for a, b in zip(h, BWEIGHTS[index])) for index in raw]
        assert min(weights) == 0
        fixed = [index for index, weight in zip(raw, weights) if not weight]
        assert fixed == expected
        for index, weight in zip(raw, weights):
            assert not any(P.badd(P.lie_derivative(vector, P.B[index]),
                                  P.B[index], weight-scalar))
        detecting = sorted(set(fixed) & set(RELATIVE_FIXED_INDICES))
        detected.update(detecting)
        family = [P.B[i] for i in [49, 68]+fixed]
        assert rational_kernel([P.sparse_column(v) for v in family])[0] == 9
        for u, v in combinations_with_replacement(family, 2):
            assert not any(P.linearized(u, v))

        sample = from_B({49: 1, 68: 2, **dict(zip(fixed, SAMPLE_PARAMETERS))})
        J = exact_rank_certificate([P.sparse_column(P.linearized(sample, b)) for b in P.B])
        orbit = orbit_columns(sample)
        G = exact_rank_certificate(orbit)
        H = exact_rank_certificate(orbit+[P.sparse_column(sample)])
        family_rank = exact_rank_certificate(orbit+[P.sparse_column(sample)]+[
            P.sparse_column(P.B[i]) for i in [68]+fixed])
        assert [252-J['rank_Q'], G['rank_Q'], H['rank_Q'], family_rank['rank_Q']] == [
            [60, 17, 17, 21], [61, 18, 18, 21], [65, 18, 18, 21]][kind]
        geometric = radical_wedge_data(kind)
        assert geometric['saturation_dimension_upper_bound'] == family_rank['rank_Q'] == 21
        expected_Poisson_rank = [4, 6, 4][kind]
        if expected_Poisson_rank == 4:
            assert not P.bivector_pfaffian(sample)
        witness = evaluated_pfaffian(sample, expected_Poisson_rank)
        records.append({
            'saturation_name': ['N_2,4', 'A_3', 'A_2'][kind],
            'diagonal_cocharacter': h, 'scalar_exponent': scalar,
            'all_238_slice_weights': weights,
            'weight_multiplicities': dict(sorted(Counter(weights).items())),
            'fixed_B_indices': fixed, 'detecting_B_indices': detecting,
            'fixed_relative_affine_dimension': 7,
            'full_fixed_Jacobi_ideal': 'zero',
            'pairwise_full_Jacobi_identities': 45,
            'geometric_linear_Poisson_space': geometric,
            'H_saturation_dimension_including_c': 21,
            'generic_G_and_H_orbit_dimension': [17, 18, 18][kind],
            'generic_Poisson_rank': expected_Poisson_rank,
            'sample': {'c': 2, 'fixed_parameters': SAMPLE_PARAMETERS,
                       'Jacobi': J, 'G_orbit': G, 'H_orbit': H,
                       'orbit_plus_family': family_rank,
                       'full_tangent_dimension': 252-J['rank_Q'],
                       'nonzero_Pfaffian': witness},
            'generic_full_tangent_dimension_determined': False,
        })
        if kind == 0:
            derived = derived_stabilizer(sample, {(0, 3), (1, 3)})
            assert [derived['sum_of_images_dimension_in_V'], derived['common_kernel_dimension_in_V']] == [2, 4]
            records[-1]['sample_derived_stabilizer'] = derived
    assert detected == set(RELATIVE_FIXED_INDICES)

    # Strict positive grading on the same RAW 238-coordinate space.
    h = [1, 1, 0, -1, -1]
    degrees = [4-sum(a*b for a, b in zip(h, BWEIGHTS[i])) for i in raw]
    assert min(degrees) == 1 and max(degrees) == 8
    relative = relative_normal_form()
    normal_degrees = [4-sum(a*b for a, b in zip(h, weight))
                      for weight in relative['normal_weights']]
    assert dict(Counter(normal_degrees)) == {1: 12, 2: 26, 3: 24, 4: 8}
    # The lowest possible h-weight of a root is -2; Schouten values are
    # images of wedges of THREE Lie algebra elements, hence weight >= -6.
    root_degrees = [h[i]-h[j] for i in range(5) for j in range(5)]
    assert min(root_degrees) == -2
    assert all(i in raw and 4-sum(a*b for a, b in zip(h, BWEIGHTS[i])) == 7
               for i in [221, 164])
    assert any(P.linearized(P.B[221], P.B[164]))

    return {
        'schema_version': 1, 'date': '2026-12-06', 'field': 'Q(c)',
        'base': 'p_c=B49+c B68', 'parameter_open_condition': 'c*(c-1)*(c+1)!=0',
        'transverse_G_generator_indices': orbit_indices,
        'relative_slice_B_indices': raw,
        'full_transversality': transverse,
        'fixed_families': records,
        'dual_nilpotent_family': dual_nilpotent_geometry(),
        'four_21_dimensional_families_pairwise_distinct':
            'uses rank, orbit bound, and intrinsic derived-stabilizer image/kernel dimensions',
        'all_twelve_relative_fixed_directions_detected': True,
        'positive_grading': {
            'base_cocharacter_diagonal': h,
            'normalized_action': 's^4 h(s^-1)',
            'all_raw_degrees': degrees,
            'raw_degree_multiplicities': dict(sorted(Counter(degrees).items())),
            'normal_degree_multiplicities': dict(sorted(Counter(normal_degrees).items())),
            'linear_equations_to_eliminate': 168,
            'remaining_relative_normal_variables': 70,
            'maximum_Jacobi_weighted_degree_bound': 14,
            'degree_14_nonzero_bracket_B_indices': [221, 164],
            'ordinary_degree_bound_after_triangular_elimination': 14,
        },
        'capture_scope': 'components containing the whole ratio saturation Y; general ratio',
        'capture_proof': 'requires relative etale action and nonnegative retraction argument',
        'all_local_components_at_fixed_families_classified': False,
        'special_ratio_components_classified': False,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = json.loads(json.dumps(compute()))
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: relative slice 238; three actual A7 retractions; '
          'all twelve directions detected; positive normal degrees 1..4; ordinary bound 14')
