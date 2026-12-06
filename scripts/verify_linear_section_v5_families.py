#!/usr/bin/env python3
"""Exact V5 Euler section, gluing obstruction, and equivariant nonexistence.

All matrix/Pluecker indices are zero-based. Use V=Sym^4 C^2 and the smooth
net p12-2p03, p13-8p04, p23-2p14. The full Euler image has Jacobi ideal equal
to the Pluecker ideal; intrinsic Jacobi quadrics have rank 23. Every SL2-
equivariant linear right inverse of restriction is included in seven
parameters. Even for the REDUCED target, its necessary quadratic equations
linearly span 1 over Q. No assertion about non-equivariant sections follows.

The verifier uses the existing exact polynomial and sparse rational linear
algebra engines. No finite-field ranks, numerical tolerances, or Groebner
basis computations are used.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path

import polyvectors as P
import verify_mixed_pj_seventh_local as L
import verify_linear_section_restriction as R

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'linear_section_v5_families.json'
COMP = (0, 1, 2, 3, 6, 8, 9)
CHOICES = tuple(combinations(COMP, 2))
ELLS = (P.add(P.plucker[4], P.plucker[2], -2),
        P.add(P.plucker[5], P.plucker[3], -8),
        P.add(P.plucker[7], P.plucker[6], -2))
IMAGES = (P.mul({P.Z: -2}, P.variable(3)), P.variable(1),
          P.mul({P.Z: -8}, P.variable(5)), P.variable(3),
          P.add(P.mul(P.variable(3), P.variable(3)),
                P.mul(P.variable(1), P.variable(5)), -4), P.variable(5))


def substitute(polynomial):
    answer = {}
    for monomial, coefficient in polynomial.items():
        term = {P.Z: coefficient}
        for i, exponent in enumerate(monomial):
            for _ in range(exponent):
                term = P.mul(term, IMAGES[i])
        answer = P.add(answer, term)
    return answer


def restriction(multivector):
    return P.sparse_column([substitute(p) for p in multivector])


def from_matrix(matrix):
    answer = [{} for _ in range(6)]
    for (i, j), coefficient in matrix.items():
        answer = [P.add(a, b, coefficient) for a, b in zip(answer, P.vf(i, j))]
    return answer


H = from_matrix({(i, i): 4-2*i for i in range(5)})
E = from_matrix({(i-1, i): i for i in range(1, 5)})
F = from_matrix({(i+1, i): 4-i for i in range(4)})
LIE = (P.wedge(H, E), P.wedge(H, F), P.wedge(E, F))
EULER = tuple(P.gaussian(list(ELLS)+[P.plucker[i] for i in pair])
              for pair in CHOICES)


def combination(basis, coefficients):
    answer = [{} for _ in range(15)]
    for i, coefficient in coefficients.items():
        answer = P.badd(answer, basis[i], coefficient)
    return answer


def exact_span(columns):
    answer = L.Span()
    for i, column in enumerate(columns):
        answer.add(column, i)
    return answer


def quadratic_rows(basis, restrict=False):
    rows = {}
    for i, j in combinations_with_replacement(range(len(basis)), 2):
        bracket = P.linearized(basis[i], basis[j])
        column = restriction(bracket) if restrict else P.sparse_column(bracket)
        factor = 1 if i == j else 2
        for key, coefficient in column.items():
            rows.setdefault(key, {})[i, j] = factor*coefficient
    return rows


def plucker_rows():
    positions = {pair: i for i, pair in enumerate(CHOICES)}
    answer = []
    for a, b, c, d in combinations(COMP, 4):
        terms = ((1, (a, b), (c, d)), (-1, (a, c), (b, d)),
                 (1, (a, d), (b, c)))
        answer.append({tuple(sorted((positions[p], positions[q]))): sign
                       for sign, p, q in terms})
    return answer


def weight(bivector):
    column = P.sparse_column(bivector)
    derivative = P.sparse_column(P.lie_derivative(H, bivector))
    first = min(column)
    value = Fraction(str(derivative.get(first, 0)))/Fraction(str(column[first]))
    assert value.denominator == 1
    value = int(value)
    assert derivative == {key: c*value for key, c in column.items() if c*value}
    return value


def highest(basis, degree):
    # vf is antihomomorphic: F raises these H-eigenvalues, E lowers them.
    span = L.Span()
    for i, bivector in enumerate(basis):
        if weight(bivector) == degree:
            span.add(P.sparse_column(P.lie_derivative(F, bivector)), i)
    return [(combination(basis, L.primitive(row)), L.primitive(row))
            for row in span.relations]


def encoded_row(row):
    return [[int(i), str(c)] for i, c in sorted(row.items())]


def encoded_quadratic(row):
    return [[list(m), str(c)] for m, c in sorted(row.items()) if c]


def model_and_gluing():
    assert all(not substitute(ell) for ell in ELLS)
    source = exact_span([restriction(b) for b in EULER])
    assert len(source) == 21
    ambient_rows = quadratic_rows(EULER)
    intrinsic_rows = quadratic_rows(EULER, restrict=True)
    ambient = exact_span(ambient_rows.values())
    intrinsic = exact_span(intrinsic_rows.values())
    plucker = exact_span(plucker_rows())
    assert len(ambient) == len(plucker) == 35
    assert len(intrinsic) == 23
    assert all(not plucker.solve(row)[0] for row in ambient_rows.values())
    assert all(not ambient.solve(row)[0] for row in plucker_rows())

    # Lie cone in coordinates a,b,c has equation c^2-4ab.
    conic = exact_span([{(2, 2): 1, (0, 1): -4}])
    assert all(not conic.solve(row)[0] for row in quadratic_rows(LIE).values())
    assert L.rank(list(quadratic_rows(LIE).values())) == 1
    lifts, differences, coordinates = [], [], []
    for b in LIE:
        residual, coefficients = source.solve(restriction(b))
        assert not residual
        lifted = combination(EULER, coefficients)
        difference = P.badd(b, lifted, -1)
        assert not restriction(difference)
        lifts.append(lifted)
        differences.append(difference)
        coordinates.append(coefficients)
    assert L.rank([P.sparse_column(b) for b in differences]) == 3
    witness = P.sparse_column(P.linearized(lifts[0], lifts[0]))
    key = min(witness)
    assert not any(P.linearized(LIE[0], LIE[0]))
    assert not restriction(P.linearized(lifts[0], lifts[0]))

    result = {
        'intrinsic_bivector_dimension': 21,
        'Euler_source_Pluecker_index_pairs': [list(pair) for pair in CHOICES],
        'Euler_ambient_Jacobi_quadratic_rank': 35,
        'Euler_ambient_Jacobi_ideal_equals_Pluecker_ideal': True,
        'intrinsic_Jacobi_quadratic_rank': 23,
        'reduced_union_quadratic_ideal_dimension': 30,
        'nilradical_degree_two_dimension': 7,
        'Lie_basis': ['h wedge e', 'h wedge f', 'e wedge f'],
        'Lie_restriction_Euler_coordinates': [encoded_row(row) for row in coordinates],
        'Lie_minus_Euler_rank': 3,
        'Euler_lift_of_he_twice_Jacobi_witness': {
            'coordinate_triple': list(P.triples[key[0]]),
            'monomial': list(key[1]), 'coefficient': str(witness[key])},
        'chosen_sections_agree_on_fat_intersection': False,
    }
    return result


def equivariant_model():
    ambient_indices = R.basis_rows()
    restriction_span = L.Span()
    for i in ambient_indices:
        restriction_span.add(restriction(P.B[i]), i)
    kernel_rows = [L.primitive(row) for row in restriction_span.relations]
    kernel = [R.from_B(row) for row in kernel_rows]
    assert len(kernel) == 60
    assert all(not restriction(k) for k in kernel)
    weights = Counter(weight(k) for k in kernel)
    expected = Counter()
    for degree, multiplicity in [(10, 1), (8, 1), (6, 3), (4, 2), (2, 3)]:
        for w in range(-degree, degree+1, 2):
            expected[w] += multiplicity
    assert weights == expected
    assert weights[0] == weights[2] == 10

    chain, shifts = [], [[] for _ in range(7)]
    parameter = 0
    highest_data = []
    for degree, multiplicity in [(10, 1), (6, 3), (2, 3)]:
        source_seeds = highest(EULER, degree)
        kernel_seeds = highest(kernel, degree)
        assert len(source_seeds) == 1 and len(kernel_seeds) == multiplicity
        highest_data.append({'degree': degree,
            'Euler_highest_coordinates': encoded_row(source_seeds[0][1]),
            'kernel_highest_B_coordinates': []})
        for _, relation in kernel_seeds:
            coefficients = {}
            for i, c in relation.items():
                L.accumulate(coefficients, kernel_rows[i], c)
            highest_data[-1]['kernel_highest_B_coordinates'].append(encoded_row(coefficients))
        seeds = [source_seeds[0][0]]+[b for b, _ in kernel_seeds]
        for _ in range(degree+1):
            chain.append(seeds[0])
            for a in range(7):
                shifts[a].append(seeds[1+a-parameter]
                    if parameter <= a < parameter+multiplicity else [{} for _ in range(15)])
            seeds = [P.lie_derivative(E, b) for b in seeds]
        assert all(not any(b) for b in seeds)
        parameter += multiplicity
    assert len(chain) == 21 and parameter == 7
    assert L.rank([P.sparse_column(b) for b in chain]) == 21
    assert L.rank([P.sparse_column(b) for b in chain+kernel]) == 81
    return chain, shifts, highest_data


def reduced_target(chain):
    grassmann_rows = L.reduced_rows(list(quadratic_rows(chain).values()))
    assert len(grassmann_rows) == 35
    source = exact_span([restriction(b) for b in chain])
    affine_coordinates = []
    for b in LIE:
        residual, coefficients = source.solve(restriction(b))
        assert not residual
        affine_coordinates.append(coefficients)
    conic = exact_span([{(2, 2): 1, (0, 1): -4}])
    plane_map = L.Span()
    for i, row in enumerate(grassmann_rows):
        restricted = {}
        for (j, k), c in row.items():
            for a in range(3):
                for b in range(3):
                    monomial = tuple(sorted((a, b)))
                    value = c*affine_coordinates[a].get(j, 0)*affine_coordinates[b].get(k, 0)
                    L.accumulate(restricted, {monomial: value}, 1)
        plane_map.add(conic.solve(restricted)[0], i)
    assert len(plane_map) == 5 and len(plane_map.relations) == 30
    target = L.Span()
    for i, relation in enumerate(plane_map.relations):
        row = {}
        for j, coefficient in relation.items():
            L.accumulate(row, grassmann_rows[j], coefficient)
        target.add(row, i)
    assert len(target) == 30
    return target


def equivariant_obstruction(chain, shifts, target):
    reductions = {pair: target.solve({pair: 1})[0]
                  for pair in combinations_with_replacement(range(21), 2)}
    candidates = [[(0, b)]+[(a+1, shifts[a][i]) for a in range(7) if any(shifts[a][i])]
                  for i, b in enumerate(chain)]
    conditions = {}
    for i, j in combinations_with_replacement(range(21), 2):
        reduction = reductions[i, j]
        if not reduction:
            continue
        for a, bi in candidates[i]:
            for b, bj in candidates[j]:
                parameter_monomial = tuple(sorted(x-1 for x in (a, b) if x))
                bracket = P.sparse_column(P.linearized(bi, bj))
                factor = 1 if i == j else 2
                for row, coefficient in bracket.items():
                    for q, value in reduction.items():
                        L.accumulate(conditions.setdefault((row, q), {}),
                                     {parameter_monomial: factor*coefficient*value}, 1)

    span, selected = L.Span(), []
    for key in sorted(conditions):
        if not conditions[key]:
            continue
        row = L.primitive(conditions[key])
        accepted, _ = span.add(row, len(selected))
        if accepted:
            selected.append((key, row))
        if len(span) == 36:
            break
    assert len(span) == 36  # all polynomials of total degree <= 2 in seven parameters
    residual, coefficients = span.solve({(): 1})
    assert not residual
    unit = {}
    for i, coefficient in coefficients.items():
        L.accumulate(unit, selected[i][1], coefficient)
    assert unit == {(): 1}

    # A much shorter contradiction than the full rank-36 unit identity.
    short_indices = (0, 13, 14, 15)
    expected_linear = [
        {(0,): -9, (1,): -70, (2,): -30, (3,): 30},
        {(0,): 9, (1,): 125, (2,): 375, (3,): -375},
        {(): 5, (0,): 2},
        {(): 6, (1,): -25, (2,): -225, (3,): 210},
    ]
    assert [selected[i][1] for i in short_indices] == expected_linear
    matrix = [[row.get((i,), 0) for i in range(4)] for row in expected_linear]
    determinant = 0
    for sigma in permutations(range(4)):
        term = (-1)**sum(sigma[i] > sigma[j] for i in range(4) for j in range(i+1, 4))
        for i in range(4):
            term *= matrix[i][sigma[i]]
        determinant += term
    assert determinant == 675000
    forced = [Fraction(-5, 2), Fraction(69, 200), Fraction(119, 200), Fraction(13, 20)]

    def evaluate_parameter_polynomial(row):
        value = Fraction(0)
        for monomial, coefficient in row.items():
            term = Fraction(str(coefficient))
            for i in monomial:
                term *= forced[i]
            value += term
        return value

    assert all(evaluate_parameter_polynomial(row) == 0 for row in expected_linear)
    expected_quadratic = {(0,): -9, (0, 1): 2, (0, 2): 18, (0, 3): -12,
                          (1,): -10, (2,): 10, (3,): 10}
    assert selected[5][1] == expected_quadratic
    assert evaluate_parameter_polynomial(expected_quadratic) == Fraction(45, 2)
    return {
        'parameter_count': 7, 'reduced_target_quadratic_dimension': 30,
        'necessary_parameter_equations_linear_rank': 36,
        'condition_basis': [
            {'ambient_trivector_component': int(key[0][0]),
             'chart_monomial': list(key[0][1]), 'source_quotient_monomial': list(key[1]),
             'parameter_polynomial': encoded_quadratic(row)} for key, row in selected],
        'unit_linear_combination': encoded_row(coefficients),
        'unit_identity_verified_over_Q': True,
        'short_contradiction': {
            'four_linear_condition_indices': list(short_indices),
            'coefficient_matrix_determinant': str(determinant),
            'forced_first_four_parameters': [str(x) for x in forced],
            'contradictory_quadratic_condition_index': 5,
            'contradictory_value': '45/2',
            'last_three_parameters_do_not_occur': True,
        },
        'equivariant_section_exists': False,
        'non_equivariant_section_decided': False,
    }


def compute():
    result = {'date': '2026-12-06', 'version': 'v0.13', 'field': 'Q',
              'net': ['p12-2p03', 'p13-8p04', 'p23-2p14'],
              'chart_substitution': ['x0=-2x3', 'x2=-8x5', 'x4=x3^2-4x1x5']}
    result.update(model_and_gluing())
    chain, shifts, highest_data = equivariant_model()
    result['module_kernel'] = {'10': 1, '8': 1, '6': 3, '4': 2, '2': 3}
    result['module_intrinsic'] = {'10': 1, '6': 1, '2': 1}
    result['ambient_tangent_SL2_invariants_dimension'] = 0
    result['highest_weight_inputs'] = highest_data
    result['equivariant_obstruction'] = equivariant_obstruction(chain, shifts, reduced_target(chain))
    return result


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: V5 Euler ideal=Pluecker; Jacobi quadrics=23; degree-2 nilradical=7; '
          'gluing difference rank3; no SL2-equivariant section even for the reduced target')
