#!/usr/bin/env python3
"""Two full seven-dimensional rank-two components on the quintic fourfold.

All 56 Jacobi directions and all eight automorphism directions are retained.
Polynomial families, a degeneration at the negative resonance, and the
homogenized nilpotent Jordan types are verified over Q.  Componenthood and
generic isomorphism use the dimension and group arguments in the paper.
"""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
import json
from fractions import Fraction as Q
import sympy as S

import verify_intrinsic_fourfold as F
import verify_mixed_pj_seventh_local as L
import verify_fourfold_residual as R
import polyvectors as P

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'fourfold_lie_components.json'


def add_fields(a, b, scale=1):
    return [P.add(x, y, scale) for x, y in zip(a, b)]


def family_checks(family):
    """Every polynomial combination is Poisson of rank at most two."""
    assert not F.coefficient_equations(family)
    assert not R.pfaffian_equations(family)


def point_data(q, basis, fields, coordinates):
    assert not any(P.linearized(q, q))
    assert not R.pfaffian(q)
    jacobian = L.Span()
    for i, beta in enumerate(basis):
        jacobian.add(P.sparse_column(P.linearized(q, beta)), i)
    orbit = L.Span()
    for i, field in enumerate(fields):
        orbit.add(P.sparse_column(P.lie_derivative(field, q)), i)
    rem, row = coordinates.solve(P.sparse_column(q))
    assert not rem
    return {
        'Euler_coordinates': F.encode(row),
        'full_Jacobi_rank': len(jacobian),
        'full_Poisson_tangent_dimension': 56-len(jacobian),
        'Jacobi_independent_column_indices': list(jacobian.selected),
        'automorphism_orbit_dimension': len(orbit),
        'automorphism_independent_column_indices': list(orbit.selected),
        'stabilizer_Lie_basis': [F.encode(r) for r in orbit.relations],
    }, orbit


def homogenized_matrix(field):
    """Affine vector field matrix on coordinates (s,a,b,c,d)."""
    matrix = S.zeros(5)
    for i in range(4):
        for m, coefficient in field[i].items():
            assert sum(m) <= 1
            j = 0 if not any(m) else next(k+1 for k, e in enumerate(m) if e)
            matrix[i+1, j] += S.Rational(str(coefficient))
    return matrix


def compute():
    basis, coordinates, fields = F.model()
    e, h, z = fields[4], fields[6], fields[7]
    assert L.rank([P.sparse_column(P.wedge(fields[i], fields[j]))
                   for i, j in combinations(range(4, 8), 2)]) == 6
    eh, ez = P.wedge(e, h), P.wedge(e, z)
    family_checks([eh, ez])
    general = P.badd(eh, ez, 2)
    data_general, orbit = point_data(general, basis, fields, coordinates)
    assert data_general['full_Poisson_tangent_dimension'] == 7
    assert data_general['automorphism_orbit_dimension'] == 6
    assert orbit.relations == [{4: 1}, {7: 1}]
    orbit.add(P.sparse_column(ez), 8)
    assert len(orbit) == 7
    # Uniform upper bound on orbit dimension, not just a special-point bound.
    for q in [eh, ez]:
        assert not any(P.lie_derivative(e, q))
        assert not any(P.lie_derivative(z, q))
        assert P.lie_derivative(h, q) == P.badd(F.zero(), q, -2)

    y = add_fields(h, z)
    linear = P.wedge(fields[3], y)
    q_one = P.badd(eh, ez)
    family_checks([q_one, linear])
    exceptional_field = add_fields(e, fields[3], -1)
    exceptional = P.wedge(exceptional_field, y)
    data_exceptional, exceptional_orbit = point_data(exceptional, basis, fields, coordinates)
    assert data_exceptional['full_Poisson_tangent_dimension'] == 7
    assert data_exceptional['automorphism_orbit_dimension'] == 7
    assert exceptional_orbit.relations == [{4: 1, 3: -1}]
    assert P.lie_derivative(h, linear) == P.badd(F.zero(), linear, 3)
    assert P.lie_derivative(z, linear) == P.badd(F.zero(), linear, -5)

    # exp(t partial_a) q_r = q_r + t(3+5r)e wedge partial_a.
    e_a = P.wedge(e, fields[0])
    assert P.lie_derivative(fields[0], eh) == P.badd(F.zero(), e_a, 3)
    assert P.lie_derivative(fields[0], ez) == P.badd(F.zero(), e_a, 5)
    assert not any(P.lie_derivative(fields[0], e_a))
    family_checks([eh, ez, e_a])

    # The leading exceptional cone is SL2-stable and closed in W2.
    # It is the orbit cone of e wedge (h+z); its span is a diagonal V2.
    leading_span = L.Span()
    leading_vectors = []
    q = q_one
    for _ in range(3):
        leading_span.add(P.sparse_column(q), len(leading_vectors))
        leading_vectors.append(q)
        q = P.lie_derivative(fields[5], q)
    assert len(leading_span) == 3 and not any(q)
    for q in leading_vectors:
        for field in fields[4:]:
            assert not leading_span.solve(P.sparse_column(P.lie_derivative(field, q)))[0]
    assert leading_span.solve(P.sparse_column(general))[0]

    N = homogenized_matrix(e)
    M = homogenized_matrix(exceptional_field)
    ranks_N = [(N**k).rank() for k in range(1, 6)]
    ranks_M = [(M**k).rank() for k in range(1, 6)]
    assert ranks_N == [3, 2, 1, 0, 0]
    assert ranks_M == [4, 3, 2, 1, 0]

    # The projective foliations have no divisorial zero: all maximal
    # minors of (radial, nilpotent, semisimple) have constant gcd.
    x = S.Matrix(S.symbols('s a b c d'))
    projective_gcds = []
    for nilpotent, semisimple in [(N, homogenized_matrix(add_fields(h, z, 2))),
                                  (M, homogenized_matrix(y))]:
        matrix = S.Matrix.hstack(x, nilpotent*x, semisimple*x)
        minors = [S.Poly(matrix[list(rows), :].det(), *x)
                  for rows in combinations(range(5), 3)]
        common = minors[0]
        for minor in minors[1:]:
            common = S.gcd(common, minor)
        assert common.total_degree() == 0
        projective_gcds.append(str(common.monic().as_expr()))

    return {
        'date': '2026-12-07', 'version': 'v0.18', 'field': 'Q',
        'general_Lie_component': {
            **data_general, 'sample_rho': '2',
            'parameter_and_orbit_differential_rank': len(orbit),
            'parameter_and_orbit_independent_column_indices': list(orbit.selected),
            'uniform_stabilizer_directions': ['e', 'z'],
            'full_component_dimension': 7,
            'generic_automorphism_stabilizer_identity': 'Ga x Gm',
            'generic_isomorphism_invariant': 'rho',
            'projective_foliation_nilpotent_Jordan_type': [4, 1],
            'nilpotent_matrix_power_ranks': ranks_N,
            'projective_distribution_minors_gcd': projective_gcds[0],
        },
        'affine_Lie_component': {
            **data_exceptional, 'sample': '(e-partial_d) wedge (h+z)',
            'full_component_dimension': 7,
            'dense_automorphism_orbit': True,
            'generic_automorphism_stabilizer_identity': 'Ga',
            'projective_foliation_nilpotent_Jordan_type': [5],
            'nilpotent_matrix_power_ranks': ranks_M,
            'projective_distribution_minors_gcd': projective_gcds[1],
        },
        'component_separation': 'exceptional leading term belongs to a closed SL2-stable three-space excluding q_2',
        'negative_resonance': {
            'rho': '-3/5',
            'translation_identity': 'exp(t partial_a)q_r=q_r+t(3+5r)e wedge partial_a',
            'all_exceptional_corrections_in_general_Lie_component': True,
        },
        'new_component_count': 2,
        'new_total_certified_component_dimensions': [16, 11, 9]+[8]*8+[7, 7],
        'all_Poisson_components_classified': False,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: two distinct full smooth seven-dimensional rank-two components; Jordan types (4,1) and (5).')
