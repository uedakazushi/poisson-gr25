#!/usr/bin/env python3
"""Exact linear restriction and a necessary kernel correction for linear sections.

For E = wedge^2 T_Gr(2,5), compute the Borel--Weil--Bott weights of E(-k),
0 <= k <= 4. The manuscript combines these with the Koszul resolution to
prove that every bivector on every smooth codimension <= 4 linear section
has an ambient tangent bivector extension. This does NOT prove that every
Poisson bivector has a Poisson extension.

For the smooth standard hyperplane and codimension-two section, independently
compute all tangent ambient bivectors, the restriction kernel, and the Euler
splitting using the full 252-dimensional big-cell model over Q. An explicit
Poisson bivector has a NON-Poisson Euler lift of its restriction; its kernel
correction is retained. No finite-field ranks are used.
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb, prod
from pathlib import Path
import json

import polyvectors as P
import verify_mixed_pj_seventh_local as L

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'linear_section_restriction.json'
# All matrix and Pluecker indices are zero-based.
LINEAR_FORMS = [P.add(P.plucker[2], P.plucker[6]),
                P.add(P.plucker[5], P.plucker[8])]
SOURCE_PIVOTS = {1: [2], 2: [2, 5]}
EXPECTED = {1: (111, 141, 15, 126), 2: (161, 91, 35, 56)}


def encode_row(row):
    return [[int(i), str(c)] for i, c in sorted(row.items()) if c]


def bott(weight):
    rho = (4, 3, 2, 1, 0)
    shifted = tuple(a+b for a, b in zip(weight, rho))
    if len(set(shifted)) < 5:
        return {'weight': list(weight), 'shifted': list(shifted),
                'singular': True, 'degree': None, 'dimension': 0}
    degree = sum(shifted[i] < shifted[j] for i, j in combinations(range(5), 2))
    dominant = tuple(a-b for a, b in zip(sorted(shifted, reverse=True), rho))
    dimension = prod(Fraction(dominant[i]-dominant[j]+j-i, j-i)
                     for i, j in combinations(range(5), 2))
    assert dimension.denominator == 1
    return {'weight': list(weight), 'shifted': list(shifted),
            'singular': False, 'degree': degree,
            'dominant_weight': list(dominant), 'dimension': int(dimension)}


def bott_table():
    result = {}
    expected = {0: {0: 252}, 1: {0: 15}, 2: {1: 5}, 3: {}, 4: {}}
    for k in range(5):
        # Sym^2 S^* tensor wedge^2 Q and det(S^*) tensor Sym^2 Q.
        rows = [bott((2-k, -k, 0, -1, -1)),
                bott((1-k, 1-k, 0, 0, -2))]
        cohomology = {}
        for row in rows:
            if not row['singular']:
                q = row['degree']
                cohomology[q] = cohomology.get(q, 0)+row['dimension']
        assert cohomology == expected[k]
        result[str(k)] = {'summands': rows,
                          'cohomology_dimensions': {str(i): d for i, d in cohomology.items()}}
    return result


def trivector_bott_table():
    """Cauchy summands of wedge^3(S^* tensor Q), with negative twists."""
    result = {}
    expected = {0: {0: 1248}, 1: {0: 210}, 2: {}, 3: {1: 5}, 4: {}}
    for k in range(5):
        rows = [bott((3-k, -k, -1, -1, -1)),
                bott((2-k, 1-k, 0, -1, -2))]
        cohomology = {}
        for row in rows:
            if not row['singular']:
                q = row['degree']
                cohomology[q] = cohomology.get(q, 0)+row['dimension']
        assert cohomology == expected[k]
        result[str(k)] = {'summands': rows,
                          'cohomology_dimensions': {str(i): d for i, d in cohomology.items()}}
    return result


def substitute(polynomial, codimension):
    """Restrict on p01 != 0: x3=x4, and x2=x0*x5-x1*x4 for c=2."""
    assert codimension in (1, 2)
    images = [P.variable(i) for i in range(6)]
    images[3] = P.variable(4)
    if codimension == 2:
        images[2] = P.add(P.mul(P.variable(0), P.variable(5)),
                          P.mul(P.variable(1), P.variable(4)), -1)
    out = {}
    for monomial, coefficient in polynomial.items():
        term = {P.Z: coefficient}
        for i, exponent in enumerate(monomial):
            for _ in range(exponent):
                term = P.mul(term, images[i])
        out = P.add(out, term)
    return out


def restricted_column(bivector, codimension):
    return P.sparse_column([substitute(p, codimension) for p in bivector])


def tangency_column(bivector, codimension):
    out = {}
    for k, equation in enumerate(LINEAR_FORMS[:codimension]):
        for j in range(6):
            component = {}
            for i in range(6):
                component = P.add(component, P.mul(P.diff(equation, i),
                                                    P.entry(bivector, i, j)))
            for monomial, coefficient in substitute(component, codimension).items():
                out[k, j, monomial] = coefficient
    return out


def from_B(row):
    bivector = [{} for _ in P.pairs]
    for i, coefficient in row.items():
        bivector = P.badd(bivector, P.B[i], coefficient)
    return bivector


def basis_rows():
    span = L.Span()
    for i, bivector in enumerate(P.B):
        span.add(P.sparse_column(bivector), i)
    assert len(span) == 252
    return span.selected


def restriction_data(codimension):
    """Return actual Q bivectors for the Euler splitting and the full kernel."""
    indices = basis_rows()
    tangency, restriction = L.Span(), L.Span()
    for i in indices:
        tangency.add(tangency_column(P.B[i], codimension), i)
        restriction.add(restricted_column(P.B[i], codimension), i)
    expected_rank, expected_tangent, expected_kernel, expected_image = EXPECTED[codimension]
    assert len(tangency) == expected_rank
    assert len(tangency.relations) == expected_tangent
    assert len(restriction.relations) == expected_kernel
    assert len(restriction)-len(tangency) == expected_image
    kernel_rows = [L.primitive(row) for row in restriction.relations]
    kernel = [from_B(row) for row in kernel_rows]
    assert all(not restricted_column(k, codimension) for k in kernel)
    assert L.rank([P.sparse_column(k) for k in kernel]) == expected_kernel

    complement = [i for i in range(10) if i not in SOURCE_PIVOTS[codimension]]
    choices = list(combinations(complement, 5-codimension))
    euler = [P.gaussian(LINEAR_FORMS[:codimension]+[P.plucker[i] for i in choice])
             for choice in choices]
    euler_restriction = L.Span()
    for i, bivector in enumerate(euler):
        assert not tangency_column(bivector, codimension)
        euler_restriction.add(restricted_column(bivector, codimension), i)
    assert len(euler_restriction) == len(euler) == expected_image
    # The splitting plus the full kernel exhausts the ambient tangent space.
    assert L.rank([P.sparse_column(b) for b in euler+kernel]) == expected_tangent
    return {'codimension': codimension, 'basis_B_indices': indices,
            'tangent_dimension': expected_tangent,
            'tangency_rank': expected_rank, 'kernel_dimension': expected_kernel,
            'image_dimension': expected_image, 'kernel_rows': kernel_rows,
            'kernel': kernel, 'Euler_choices': choices, 'Euler': euler,
            'Euler_restriction': euler_restriction}


def counterexample(data):
    c = data['codimension']
    u = [P.add(a, b) for a, b in zip(P.vf(1, 3), P.vf(0, 4))]
    diagonal = [0, 4, 0, 0, -4] if c == 1 else [-2, 1, 4, 0, -3]
    d = [{} for _ in range(6)]
    for i, a in enumerate(diagonal):
        d = [P.add(v, w, a) for v, w in zip(d, P.vf(i, i))]
    ambient = P.wedge(u, d)
    assert not tangency_column(ambient, c)
    assert not any(P.linearized(ambient, ambient))
    image = restricted_column(ambient, c)
    assert image
    residual, coefficients = data['Euler_restriction'].solve(image)
    assert not residual
    euler = [{} for _ in P.pairs]
    for i, a in coefficients.items():
        euler = P.badd(euler, data['Euler'][i], a)
    correction = P.badd(ambient, euler, -1)
    assert not restricted_column(correction, c)
    kernel_span = L.Span()
    for i, k in enumerate(data['kernel']):
        kernel_span.add(P.sparse_column(k), i)
    residual, kernel_coefficients = kernel_span.solve(P.sparse_column(correction))
    assert not residual
    schouten = P.sparse_column(P.linearized(euler, euler))
    assert schouten
    # In particular the self-bracket restricts to zero, as it must.
    assert not any(substitute(p, c) for p in P.linearized(euler, euler))
    first = min(schouten)
    return {'u_matrix': [[0, 4, 1], [1, 3, 1]], 'D_diagonal': diagonal,
            'ambient_Poisson': True, 'restriction_nonzero': True,
            'Euler_coefficients': [[list(data['Euler_choices'][i]), str(a)]
                                   for i, a in sorted(coefficients.items())],
            'Euler_lift_Poisson': False,
            'twice_Jacobi_nonzero_coefficient':
                {'coordinate_triple': list(P.triples[first[0]]),
                 'monomial': list(first[1]), 'coefficient': str(schouten[first])},
            'correction_kernel_coefficients': encode_row(kernel_coefficients),
            'corrected_extension_Poisson': True,
            'is_a_counterexample_to_Poisson_extendability': False}


def vanishing_hyperplane_poisson():
    """Full zero-restriction Poisson scheme: rank-one symmetric 5x5 matrices."""
    symmetric_pairs = list(combinations_with_replacement(range(5), 2))
    positions = {pair: i for i, pair in enumerate(symmetric_pairs)}
    vector_pairs = []
    for i in range(5):
        quotient = [{} for _ in range(3)]
        if i < 2:
            quotient = [P.add({}, P.variable(2*a+i), -1) for a in range(3)]
        else:
            quotient[i-2] = {P.Z: 1}
        vector_pairs.append(([quotient[0], {}, quotient[1], {}, quotient[2], {}],
                             [{}, quotient[0], {}, quotient[1], {}, quotient[2]]))
    basis = []
    for i, j in symmetric_pairs:
        b = P.wedge(vector_pairs[i][0], vector_pairs[j][1])
        if i != j:
            b = P.badd(b, P.wedge(vector_pairs[j][0], vector_pairs[i][1]))
        basis.append([P.mul(LINEAR_FORMS[0], p) for p in b])
    assert all(not restricted_column(b, 1) for b in basis)
    assert L.rank([P.sparse_column(b) for b in basis]) == 15
    ambient = L.Span()
    for i in basis_rows():
        ambient.add(P.sparse_column(P.B[i]), i)
    rows_B = []
    for b in basis:
        residual, row = ambient.solve(P.sparse_column(b))
        assert not residual
        rows_B.append(row)

    polynomials = {}
    for i, j in combinations_with_replacement(range(15), 2):
        for target, a in P.sparse_column(P.linearized(basis[i], basis[j])).items():
            polynomials.setdefault(target, {})[i, j] = a*(1 if i == j else 2)
    jacobi_span = L.Span()
    for i, polynomial in enumerate(polynomials.values()):
        jacobi_span.add(polynomial, i)
        # All coefficient equations vanish identically under q_ij=v_i*v_j.
        veronese = {}
        for (a, b), coefficient in polynomial.items():
            monomial = tuple(sorted(symmetric_pairs[a]+symmetric_pairs[b]))
            L.accumulate(veronese, {monomial: coefficient}, 1)
        assert not veronese
    minors = []
    for a, b in combinations(range(5), 2):
        for c, d in combinations(range(5), 2):
            positive = tuple(sorted((positions[tuple(sorted((a, c)))],
                                     positions[tuple(sorted((b, d)))])))
            negative = tuple(sorted((positions[tuple(sorted((a, d)))],
                                     positions[tuple(sorted((b, c)))])))
            polynomial = {}
            L.accumulate(polynomial, {positive: 1}, 1)
            L.accumulate(polynomial, {negative: 1}, -1)
            minors.append(polynomial)
    minor_span = L.Span()
    for i, polynomial in enumerate(minors):
        minor_span.add(polynomial, i)
    assert len(jacobi_span) == len(minor_span) == 50
    assert all(not minor_span.solve(p)[0] for p in polynomials.values())
    assert all(not jacobi_span.solve(p)[0] for p in minors)
    return {
        'symmetric_matrix_indices': [list(pair) for pair in symmetric_pairs],
        'symmetric_matrix_basis_B': [encode_row(row) for row in rows_B],
        'all_basis_bivectors_vanish_on_hyperplane': True,
        'basis_dimension_Q': 15,
        'full_Jacobi_quadratic_span_dimension': 50,
        'two_by_two_minor_span_dimension': 50,
        'Jacobi_in_minor_span': True, 'minors_in_Jacobi_span': True,
        'rank_one_substitution_identity': True,
        'scheme': 'symmetric 5x5 matrices of rank at most one',
        'scheme_reduced_and_irreducible_by_straightening': True,
        'dimension': 5, 'Poisson_rank_of_every_nonzero_point': 2,
    }


def compute():
    cohomology = bott_table()
    # 2x2 minors of [[s,0],[t,s],[0,t]] are s^2, st, t^2.
    # This certifies rank 4 for every nonzero member of the skew pencil.
    cases = {}
    for c in (1, 2):
        data = restriction_data(c)
        cases[str(c)] = {
            'linear_forms': ['p03+p14', 'p13+p24'][:c],
            'big_cell_substitutions': ['x3=x4']+(['x2=x0*x5-x1*x4'] if c == 2 else []),
            'ambient_basis_B_indices': data['basis_B_indices'],
            'tangency_rank_Q': data['tangency_rank'],
            'tangent_bivectors_dimension': data['tangent_dimension'],
            'restriction_kernel_dimension': data['kernel_dimension'],
            'restriction_image_dimension': data['image_dimension'],
            'restriction_kernel_B': [encode_row(row) for row in data['kernel_rows']],
            'Euler_basis_dimension': len(data['Euler']),
            'Euler_source_complement': [i for i in range(10) if i not in SOURCE_PIVOTS[c]],
            'Euler_restriction_injective': True,
            'Euler_plus_kernel_exhausts_tangent_bivectors': True,
            'necessary_kernel_correction_example': counterexample(data),
        }
    return {
        'date': '2026-12-06', 'version': 'v0.12',
        'field': 'Q', 'finite_field_rank_used': False,
        'Bott_table_wedge2_TX_negative_twists': cohomology,
        'Bott_table_wedge3_TX_negative_twists': trivector_bott_table(),
        'Koszul_kernel_dimensions_by_codimension':
            {str(c): 15*c+5*comb(c, 2) for c in range(1, 5)},
        'Jacobi_obstruction_target_dimensions_by_codimension':
            {str(c): 210*c-5*comb(c, 3) for c in range(1, 5)},
        'linear_restriction_surjectivity_proved_in_manuscript': True,
        'all_Poisson_extension_surjectivity_in_codim_1_2_proved': False,
        'standard_pencil_cross_matrix': [['s', '0'], ['t', 's'], ['0', 't']],
        'standard_pencil_maximal_minors': ['s^2', 's*t', 't^2'],
        'cases': cases,
        'zero_fiber_for_smooth_hyperplane': vanishing_hyperplane_poisson(),
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: linear restriction; kernels 15/35/60/90; full Q ranks '
          '141 -> 126 and 91 -> 56; non-Poisson Euler lifts with exact corrections; '
          'Jacobi targets 210/420/625/820; hyperplane zero fiber is the Veronese scheme')
