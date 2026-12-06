#!/usr/bin/env python3
"""Two integrated central directions of the P_J family, over Q[u,t].

The complete polynomial bivectors are checked directly, without relying on
the exploratory Kuranishi model.  Their saturations are two 17-dimensional
orbit closures, and explicit compatible central wedges place each in a
strictly larger Poisson family.  Neither is an irreducible component.

The two representatives are separated from all four 21-dimensional
abelian/two-step-nilpotent families by their full stabilizer Lie algebras.
This does not classify the components passing through either orbit.
Requires SymPy and the repository's exact polynomial arithmetic.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
import json

from sympy.polys.domains import QQ

import polyvectors as P
from verify_bd_components import rational_kernel, numeric_rank_witness
from verify_borel_reduction import BWEIGHTS
from verify_mixed_fixed_directions import coordinates_in_span
from verify_mixed_pj_relative import (
    K, HA, HB, EXPECTED_INVARIANTS, ExactSpan, kernel, from_B, from_matrix,
    matrix_bracket,
)
from verify_pure_twenty import exact_rank_certificate

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_pj_integrated.json'
R = QQ.poly_ring('u', 't')
u, t = R.gens

# R_k(u) = denominator^{-1} sum_i (constant_i + linear_i*u) B_i.
# Every coefficient is stored as integers, avoiding polynomial string parsing.
CORRECTIONS = {
    'half': {
        2: (4, {0: (0, -5), 19: (0, 10), 36: (0, 2), 55: (0, 10),
                74: (0, 8), 76: (4, -2), 145: (-2, 4), 162: (6, 0),
                22: (0, -10), 198: (-2, 0), 200: (-6, 4), 244: (5, 4),
                245: (5, 0), 246: (-7, 0)}),
        3: (4, {11: (0, -10), 13: (0, 5), 34: (0, -5), 212: (3, 4),
                227: (0, -10), 230: (0, 10), 231: (6, -2)}),
        4: (4, {210: (0, -10), 221: (0, -5)}),
    },
    'seventh': {
        2: (49, {0: (120, -5), 7: (10, 0), 19: (-55, 10), 20: (60, 0),
                 21: (-45, 0), 30: (85, 0), 36: (-50, 2), 55: (-25, 10),
                 74: (0, 8), 76: (49, -2), 145: (-12, 4), 162: (6, 0),
                 181: (15, 0), 182: (-5, 0), 184: (-25, 0), 22: (55, -10),
                 183: (20, 0), 187: (10, 0), 198: (-2, 0), 200: (-26, 4),
                 244: (5, 4), 245: (15, 0), 246: (-17, 0)}),
        3: (343, {11: (140, -20), 13: (-295, 10), 16: (125, 0),
                  34: (300, -10), 160: (20, 0), 173: (-40, 0),
                  175: (195, 0), 212: (6, 8), 227: (75, -20),
                  228: (-125, 0), 229: (110, 0), 230: (-85, 20),
                  231: (122, -4)}),
        4: (2401, {210: (220, -40), 221: (735, -20), 224: (-250, 0)}),
    },
}


def family_row(name):
    denominator = 2 if name == 'half' else 7
    row = {45: u, 69: R.one, 72: R.one, 185: R.one}
    for scale, invariant in [(QQ.one, EXPECTED_INVARIANTS[2]),
                             (QQ(1, denominator), EXPECTED_INVARIANTS[3])]:
        for i, coefficient in invariant.items():
            value = R.from_sympy(K.to_sympy(K.convert(coefficient)))
            row[i] = row.get(i, R.zero)+R.convert(scale)*t*value
    for degree, (denominator, coefficients) in CORRECTIONS[name].items():
        for i, (constant, linear) in coefficients.items():
            value = R.convert(QQ(1, denominator))*(constant+linear*u)*t**degree
            row[i] = row.get(i, R.zero)+value
    return {i: c for i, c in row.items() if c}


def evaluate(poly, u_value=2, t_value=1):
    return sum((F(str(c))*u_value**m[0]*t_value**m[1]
                for m, c in poly.items()), F(0))


def integral_vector(row):
    denominator = lcm(*(c.denominator for c in row.values()))
    return denominator, from_B({i: int(c*denominator) for i, c in row.items()})


def encode_poly(poly):
    encoded = [[list(m), str(c)] for m, c in sorted(poly.items())]
    decoded = R.ring.from_dict({tuple(m): QQ(F(c).numerator, F(c).denominator)
                               for m, c in encoded})
    assert decoded == poly
    assert R.from_sympy(R.to_sympy(poly)) == poly
    return encoded


def encode_rational(value):
    value = K.convert(value)
    encoded = {'numerator': [[list(m), str(c)] for m, c in sorted(value.numer.items())],
               'denominator': [[list(m), str(c)] for m, c in sorted(value.denom.items())]}
    assert K.from_sympy(K.to_sympy(value)) == value
    return encoded


def matrix_from_relation(relation):
    matrix = {}
    for index, coefficient in relation.items():
        i, j = P.labels[index]
        matrix[i, j] = matrix.get((i, j), 0)+coefficient
        if i == j:
            matrix[4, 4] = matrix.get((4, 4), 0)-coefficient
    return {ij: a for ij, a in matrix.items() if a}


def matrix_product(a, b):
    product = {}
    for (i, j), c in a.items():
        for (k, ell), d in b.items():
            if j == k:
                product[i, ell] = product.get((i, ell), 0)+c*d
    return {ij: a for ij, a in product.items() if a}


def independent(columns):
    span, selected = ExactSpan(), []
    for i, column in enumerate(columns):
        if span.extend(column, i)[0]:
            selected.append(column)
    return selected


def combination(matrices, relation):
    result = {}
    for i, c in relation.items():
        for ij, a in matrices[i].items():
            result[ij] = result.get(ij, 0)+c*a
    return {ij: a for ij, a in result.items() if a}


def encode_matrix(matrix):
    return [[list(ij), str(a)] for ij, a in sorted(matrix.items())]


def stabilizer_certificate(q, orbit, name, base_denominator, expected_tangent):
    rank, relations = rational_kernel(orbit)
    assert rank == 17 and len(relations) == 7
    matrices = [matrix_from_relation(r) for r in relations]
    derived = independent([matrix_bracket(a, b) for a, b in combinations(matrices, 2)])
    derived2 = independent([matrix_bracket(a, b) for a, b in combinations(derived, 2)])
    lower2 = independent([matrix_bracket(a, b) for a in matrices for b in derived])
    lower3 = independent([matrix_bracket(a, b) for a in matrices for b in lower2])

    center_columns = [{(j, ij): v for j, b in enumerate(matrices)
                       for ij, v in matrix_bracket(a, b).items()} for a in matrices]
    center_rank, center_relations = rational_kernel(center_columns)
    center = [combination(matrices, r) for r in center_relations]
    assert 7-center_rank == len(center) == 2
    centralizer_columns = [{(j, ij): v for j, b in enumerate(derived)
                            for ij, v in matrix_bracket(a, b).items()} for a in matrices]
    centralizer_dimension = 7-rational_kernel(centralizer_columns)[0]
    trace_columns = [{j: sum(matrix_product(a, b).get((i, i), 0) for i in range(5))
                      for j, b in enumerate(matrices)} for a in matrices]
    trace_rank = rational_kernel(trace_columns)[0]
    expected = (5, 5, 5, 5, 2, 3) if name == 'half' else (4, 0, 2, 0, 5, 0)
    assert (len(derived), len(derived2), len(lower2), len(lower3),
            centralizer_dimension, trace_rank) == expected

    # Two commuting stabilizers yield an actual compatible Poisson direction.
    assert not matrix_bracket(*center)
    extra = P.wedge(from_matrix(center[0]), from_matrix(center[1]))
    assert not any(P.linearized(q, extra))
    assert not any(P.linearized(extra, extra))
    _, orbit_solver = coordinates_in_span(orbit+[P.sparse_column(q)])
    assert orbit_solver(P.sparse_column(extra))[0]
    extra_certificate = exact_rank_certificate(orbit+[P.sparse_column(q), P.sparse_column(extra)])
    assert extra_certificate['rank_Q'] == 18
    # Use the primitive integral chart vector so the sample is unambiguous.
    assert all(F(c).denominator == 1 for p in extra for c in p.values())
    content = reduce(gcd, [abs(int(c)) for p in extra for c in p.values()])
    primitive = [{m: int(c)//content for m, c in p.items()} for p in extra]
    deformed = P.badd(q, primitive, base_denominator)
    assert not any(P.linearized(deformed, deformed))
    assert not P.bivector_pfaffian(deformed)
    deformed_orbit = [P.sparse_column(P.lie_derivative(v, deformed)) for v in P.vectors]
    deformed_G = exact_rank_certificate(deformed_orbit)
    deformed_H = exact_rank_certificate(deformed_orbit+[P.sparse_column(deformed)])
    deformed_J = exact_rank_certificate([P.sparse_column(P.linearized(deformed, b)) for b in P.B])
    deformed_family = exact_rank_certificate(deformed_orbit+[P.sparse_column(deformed),
                                                             P.sparse_column(primitive)])
    assert deformed_G['rank_Q'] == 17
    assert deformed_H['rank_Q'] == deformed_family['rank_Q'] == 18
    assert 252-deformed_J['rank_Q'] == expected_tangent
    deformed_rank = numeric_rank_witness(deformed)
    assert deformed_rank['rank_lower_bound'] == 4
    return {
        'Lie_dimension': 7, 'basis': [encode_matrix(a) for a in matrices],
        'derived_series_dimensions': [7, len(derived), len(derived2)],
        'lower_central_series_dimensions': [7, len(derived), len(lower2), len(lower3)],
        'center_dimension': 2, 'trace_pairing_rank': trace_rank,
        'centralizer_of_derived_dimension': centralizer_dimension,
        'central_basis': [encode_matrix(a) for a in center],
        'central_wedge_is_Poisson_and_compatible': True,
        'orbit_and_central_wedge': extra_certificate,
        'orbit_closure_is_not_a_full_Poisson_component': True,
        'larger_orbit_closure': {
            'primitive_central_wedge_chart_content': content,
            'point_is_base_plus_primitive_central_wedge': True,
            'G_orbit': deformed_G, 'H_orbit': deformed_H,
            'orbit_and_line_direction': deformed_family,
            'Jacobi': deformed_J, 'full_tangent_dimension': expected_tangent,
            'full_Pfaffian_six_zero': True, 'rank_four_witness': deformed_rank,
            'orbit_closure_dimension': 18,
            'full_Poisson_component_status_determined': False,
        },
    }


def generic_orbit_certificate(row):
    qrow = {i: sum((K.convert(c)*K.gens[0]**m[0] for m, c in p.items()), K.zero)
            for i, p in row.items()}
    durow = {i: sum((K.convert(c)*m[0]*K.gens[0]**(m[0]-1)
                     for m, c in p.items() if m[0]), K.zero) for i, p in row.items()}
    q, du = from_B(qrow), from_B(durow)
    columns = [P.sparse_column(P.lie_derivative(v, q)) for v in P.vectors]
    assert kernel(columns)[0] == 17
    columns.append(P.sparse_column(q))
    assert kernel(columns)[0] == 17
    span = ExactSpan()
    for i, column in enumerate(columns):
        span.extend(column, i)
    residual, derivative_relation = span.coordinates(P.sparse_column(du))
    assert not residual
    # Recheck the displayed relation as an identity of all chart coefficients.
    reconstructed = [{} for _ in P.pairs]
    vectors = [P.lie_derivative(v, q) for v in P.vectors]+[q]
    for i, c in derivative_relation.items():
        reconstructed = P.badd(reconstructed, vectors[i], c)
    assert not any(P.badd(reconstructed, du, -1))
    return {'field': 'Q(u)', 'G_orbit_rank': 17, 'H_orbit_rank': 17,
            'H_orbit_plus_parameter_rank': 17,
            'du_as_orbit_combination': {str(i): encode_rational(c)
                                       for i, c in derivative_relation.items()}}


def compute():
    records = {}
    for name, expected_tangent in [('half', 41), ('seventh', 44)]:
        row = family_row(name)
        family = from_B(row)
        assert not any(P.linearized(family, family))
        assert not P.bivector_pfaffian(family)
        # Character k*(1,2) for every coefficient of t^k, including k=0.
        for i, poly in row.items():
            w = BWEIGHTS[i]
            character = (sum(a*b for a, b in zip(w, HA))+1,
                         sum(a*b for a, b in zip(w, HB))+7)
            assert all(character == (m[1], 2*m[1]) for m in poly)
        expected_base = from_B({45: u, 69: R.one, 72: R.one, 185: R.one})
        base = from_B({i: R.ring.from_dict({m: c for m, c in p.items() if not m[1]})
                       for i, p in row.items()})
        assert not any(P.badd(base, expected_base, -1))

        qrow = {i: evaluate(c) for i, c in row.items()}
        denominator, q = integral_vector(qrow)
        assert not any(P.linearized(q, q))
        jacobi = exact_rank_certificate([P.sparse_column(P.linearized(q, b)) for b in P.B])
        assert 252-jacobi['rank_Q'] == expected_tangent
        orbit = [P.sparse_column(P.lie_derivative(v, q)) for v in P.vectors]
        G = exact_rank_certificate(orbit)
        H = exact_rank_certificate(orbit+[P.sparse_column(q)])
        assert G['rank_Q'] == H['rank_Q'] == 17
        rank_witness = numeric_rank_witness(q)
        assert rank_witness['rank_lower_bound'] == 4
        records[name] = {
            'central_direction': [1, '1/2' if name == 'half' else '1/7'],
            'family_B_coefficients': {str(i): encode_poly(c) for i, c in row.items()},
            'full_polynomial_Jacobi_identity': True,
            'full_polynomial_Pfaffian_six_zero': True,
            'coefficient_of_t_k_has_character_k_1_2': True,
            'specialization': {'u': 2, 't': 1, 'integral_scale': denominator},
            'Jacobi_at_representative': jacobi,
            'full_tangent_dimension_at_representative': expected_tangent,
            'G_orbit_at_representative': G, 'H_orbit_at_representative': H,
            'rank_four_witness_at_representative': rank_witness,
            'generic_orbit': generic_orbit_certificate(row),
            'stabilizer_at_representative': stabilizer_certificate(q, orbit, name, denominator,
                                                                   expected_tangent),
            'saturation_orbit_closure_dimension': 17,
        }
    return json.loads(json.dumps({'schema_version': 1, 'field': 'Q[u,t]', 'families': records,
                                 'full_Poisson_components_classified': False}))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: two integrated PJ directions; two orbit closures of dimension 17; '
          'tangents 41/44; stabilizer separation and two larger orbit closures of dimension 18')
