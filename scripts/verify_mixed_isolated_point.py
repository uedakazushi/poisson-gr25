#!/usr/bin/env python3
"""The full local Poisson problem at pi_m + B2: 84 positive variables.

This verifies the 13-dimensional orbit, 97-dimensional full tangent,
positive transverse slice with 239 coordinates and 155 linear equations,
and 84 normal variables of degrees 1,2,3 with multiplicities 18,48,18.
The 339 quadratic obstructions are computed in all normal directions.
No minimal-prime decomposition or component exhaustion at this point is
asserted.  The manuscript's contraction argument, not this rank count,
relates the isolated normal-cone direction at pi_m to this actual point.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import permutations
from pathlib import Path
import json

import polyvectors as P
from verify_borel_reduction import PLUS, MINUS, BWEIGHTS
from verify_bd_components import rational_kernel
from verify_nilpotent_component import obstruction_projection, quadratic_obstructions
from verify_pure_twenty import exact_rank_certificate

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_isolated_point.json'
H_WEIGHTS = [1, 0, 0, 0, -1]


def matrix_product(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(5))
             for j in range(5)] for i in range(5)]


def vector_from_matrix(matrix):
    v = [{} for _ in range(6)]
    for i in range(5):
        for j in range(5):
            if matrix[i][j]:
                v = [P.add(a, b, matrix[i][j])
                     for a, b in zip(v, P.vf(i, j))]
    return v


def compute():
    q = P.badd(P.badd(PLUS, MINUS), P.B[2])
    assert not any(P.linearized(q, q))
    J = [[0]*5 for _ in range(5)]
    J[0][1] = J[0][3] = -1
    J[1][4] = 1
    J2 = matrix_product(J, J)
    assert not any(P.badd(q, P.wedge(vector_from_matrix(J), vector_from_matrix(J2)), -1))
    # J+t*diag(0,1,2,3,4) is upper triangular with distinct eigenvalues
    # whenever t != 0. Its first two powers lie in a common Cartan.
    # This supplies the manuscript's C_std containment, not its uniqueness.
    weights = [sum(a*b for a, b in zip(w, H_WEIGHTS)) for w in BWEIGHTS]
    orbit = [P.lie_derivative(v, q) for v in P.vectors]
    h_orbit = orbit+[q]
    orbit_cert = exact_rank_certificate([P.sparse_column(v) for v in orbit])
    h_cert = exact_rank_certificate([P.sparse_column(v) for v in h_orbit])
    assert orbit_cert['rank_Q'] == h_cert['rank_Q'] == 13
    _, orbit_ids, _ = P.rank_columns([P.sparse_column(v) for v in h_orbit], keep_certificate=True)
    orbit_basis = [h_orbit[i] for i in orbit_ids]
    order = sorted(range(276), key=lambda i: (-weights[i], i))
    columns = [P.sparse_column(v) for v in orbit_basis+[P.B[i] for i in order]]
    _, selected, _ = P.rank_columns(columns, keep_certificate=True)
    assert selected[:13] == list(range(13)) and len(selected) == 252
    source = [order[i-13] for i in selected[13:]]
    degrees = [3-weights[i] for i in source]
    assert len(source) == 239 and min(degrees) == 1 and max(degrees) == 6
    jacobi = [P.sparse_column(P.linearized(q, P.B[i])) for i in source]
    source_jacobi = exact_rank_certificate(jacobi)
    full_jacobi = exact_rank_certificate([P.sparse_column(P.linearized(q, b)) for b in P.B])
    assert source_jacobi['rank_Q'] == full_jacobi['rank_Q'] == 155
    normals, normal_B, normal_degrees = [], [], []
    groups = defaultdict(list)
    for i, d in enumerate(degrees):
        groups[d].append(i)
    for d, indices in sorted(groups.items()):
        _, relations = rational_kernel([jacobi[i] for i in indices])
        for relation in relations:
            row = {source[indices[j]]: c for j, c in relation.items()}
            v = [{} for _ in P.pairs]
            for i, c in row.items():
                v = P.badd(v, P.B[i], c)
            assert not any(P.linearized(q, v))
            normals.append(v)
            normal_B.append(row)
            normal_degrees.append(d)
    assert Counter(normal_degrees) == {1: 18, 2: 48, 3: 18}
    complete = exact_rank_certificate([P.sparse_column(v) for v in orbit_basis+normals])
    assert complete['rank_Q'] == 97
    # H^0(wedge^3 T) has the two highest weights below. Their Weyl-orbit
    # extrema bound every target weight by +/-4 for this cocharacter.
    highest = [(1, 1, 1, 0, -3), (2, 1, 0, -1, -2)]
    evaluations = [sum(a*b for a, b in zip(w, H_WEIGHTS))
                   for lam in highest for w in permutations(lam)]
    assert min(evaluations) == -4 and max(evaluations) == 4
    # Independently check the only potentially larger quadratic weights.
    high_checks = 0
    for a, i in enumerate(source):
        for b in range(a, len(source)):
            if degrees[a]+degrees[b] > 10:
                assert not any(P.linearized(P.B[i], P.B[source[b]]))
                high_checks += 1
    rank, project = obstruction_projection(jacobi)
    assert rank == 155
    quadrics = quadratic_obstructions(normals, project)
    assert len(quadrics) == 339
    result = {
        'schema_version': 1, 'field': 'Q', 'point_B_indices': [2, 45, 69],
        'matrix_J': J, 'point_equals_rho_J_wedge_rho_J_squared': True,
        'known_component_containment': 'C_std; requires semisimple-degeneration argument',
        'G_orbit': orbit_cert, 'H_orbit': h_cert, 'full_Jacobi': full_jacobi,
        'full_tangent_dimension': 97,
        'positive_normalized_cocharacter': 's^3*diag(s^-1,1,1,1,s)',
        'orbit_basis_input_indices': orbit_ids,
        'slice_B_indices': source, 'slice_degrees': degrees,
        'slice_degree_counts': dict(sorted(Counter(degrees).items())),
        'source_linear_Jacobi': source_jacobi,
        'normal_B_coefficients': normal_B,
        'normal_degrees': normal_degrees,
        'normal_degree_counts': {1: 18, 2: 48, 3: 18},
        'complete_kernel': complete,
        'quadratic_obstruction_rank': len(quadrics),
        'high_weight_zero_bracket_checks': high_checks,
        'target_cocharacter_weight_extrema': [-4, 4],
        'equation_weighted_degree_upper_bound': 10,
        'equation_ordinary_degree_upper_bound_after_elimination': 10,
        'full_84_variable_expansion_performed': False,
        'full_local_components_classified': False,
        'known_component_containment_is_unique': False,
    }
    return json.loads(json.dumps(result))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: isolated lift; orbit 13, tangent 97; '
          '84 positive normal variables, degree bound 10; 339 quadratic obstructions')
