#!/usr/bin/env python3
"""All mixed components meet one point or three pencils in the normal cone.

At pi_m the H=PGL5 x G_m orbit has dimension 12. Its stabilizer contains
U_+ semidirect T0, with diagonal (ab,a,c,b,1) and scalar a^-2 b^-1.
The 94-dimensional normal tangent representation has U_+ invariants
B_2,B_23,B_28,B_48,B_53,B_72,B_123. Their T0 multiplicities are 1,2,2,2.
The manuscript's normal-cone/Borel-fixed-point argument supplies the
exhaustiveness statement for directions, not a classification of components.
All ranks and kernel/image identities are checked over Q.
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from math import lcm
import json

import polyvectors as P
from verify_borel_reduction import setup, BWEIGHTS
from verify_bd_components import rational_kernel
from verify_nilpotent_component import obstruction_projection, quadratic_obstructions
from verify_pure_twenty import exact_rank_certificate

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_fixed_directions.json'
FIXED_B_INDICES = [2, 23, 28, 48, 53, 72, 123]
EXPECTED_CHARACTERS = [(-1, 1, 0), (0, 0, -1), (0, 0, -1),
                       (0, -2, 0), (-1, -1, 1), (-1, -1, 1), (0, -2, 0)]


def accumulate(target, source, scalar):
    for key, coefficient in source.items():
        value = target.get(key, 0) + scalar * coefficient
        if value:
            target[key] = value
        elif key in target:
            del target[key]


def coordinates_in_span(columns):
    """Exact reduction, retaining a lift to the given generating columns."""
    pivots = {}
    for index, column in enumerate(columns):
        vector = {row: F(c) for row, c in column.items()}
        lift = {index: F(1)}
        while vector:
            row = min(vector)
            if row not in pivots:
                a = vector[row]
                pivots[row] = ({r: c/a for r, c in vector.items()},
                               {i: c/a for i, c in lift.items()})
                break
            a = vector[row]
            reduced, old_lift = pivots[row]
            accumulate(vector, reduced, -a)
            accumulate(lift, old_lift, -a)

    def reduce(column):
        vector = {row: F(c) for row, c in column.items()}
        lift = {}
        for row, (reduced, old_lift) in sorted(pivots.items()):
            if row in vector:
                a = vector[row]
                accumulate(vector, reduced, -a)
                accumulate(lift, old_lift, a)
        return vector, lift

    return len(pivots), reduce


def combination(vectors, coefficients):
    result = [{} for _ in P.pairs]
    for index, coefficient in coefficients.items():
        result = P.badd(result, vectors[index], coefficient)
    return result


def serialized_row(row):
    return {str(i): str(c) for i, c in sorted(row.items())}


def compute():
    data = setup('mixed')
    base, vectors = data['base'], data['vectors']
    columns = [P.sparse_column(P.linearized(base, v)) for v in vectors]
    groups = defaultdict(list)
    for i, d in enumerate(data['degrees']):
        groups[d].append(i)
    normals, normal_B, degrees, characters = [], [], [], []
    for degree, indices in sorted(groups.items()):
        _, kernel = rational_kernel([columns[i] for i in indices])
        for relation in kernel:
            row = {indices[i]: c for i, c in relation.items()}
            normal = combination(vectors, row)
            assert not any(P.linearized(base, normal))
            normals.append(normal)
            brow = {data['selected_inputs'][i]: c for i, c in row.items()}
            normal_B.append(brow)
            degrees.append(degree)
            # T0 character: a^(w0+w1-2) b^(w0+w3-1) c^w2.
            chars = set()
            for i in brow:
                w = BWEIGHTS[i]
                chars.add((w[0]+w[1]-2, w[0]+w[3]-1, w[2]))
            assert len(chars) == 1
            characters.append(next(iter(chars)))
    assert len(normals) == 94
    assert degrees[:7] == [2]*7 and min(degrees[7:]) == 3
    assert normal_B[:7] == [{i: F(1)} for i in FIXED_B_INDICES]
    assert characters[:7] == EXPECTED_CHARACTERS

    for i, j in combinations(range(5), 2):
        assert not any(P.lie_derivative(P.vf(i, j), base))
    orbit = [P.sparse_column(P.lie_derivative(v, base)) for v in P.vectors]
    orbit.append(P.sparse_column(base))
    orbit_certificate = exact_rank_certificate(orbit)
    assert orbit_certificate['rank_Q'] == 12
    rank, solve = coordinates_in_span(orbit + [P.sparse_column(v) for v in normals])
    assert rank == 106
    full_J = [P.sparse_column(P.linearized(base, v)) for v in P.B]
    assert rational_kernel(full_J)[0] == 146
    # Orbit and normals therefore span the complete Jacobi tangent.
    actions = []
    for a in range(4):
        action = []
        for normal in normals:
            # vf is anti-homomorphic: pushforward differentiates to -L_vf.
            column = {r: -c for r, c in
                      P.sparse_column(P.lie_derivative(P.vf(a, a+1), normal)).items()}
            residual, lift = solve(column)
            assert not residual
            action.append({i-25: c for i, c in lift.items() if i >= 25})
        actions.append(action)
    joint_actions = [{(a, j): c for a, action in enumerate(actions)
                      for j, c in action[i].items()} for i in range(94)]
    action_denominator = lcm(*(c.denominator for column in joint_actions for c in column.values()))
    integral_actions = [{r: int(c * action_denominator) for r, c in column.items()}
                        for column in joint_actions]
    action_certificate = exact_rank_certificate(integral_actions)
    rank, kernel = rational_kernel(joint_actions)
    assert rank == 87 and action_certificate['rank_Q'] == 87
    assert kernel == [{i: F(1)} for i in range(7)]

    # Explicit linear lifts live in the full scheme, not necessarily in
    # every component whose normal cone contains the same direction.
    fixed_groups = [[0], [1, 2], [3, 6], [4, 5]]
    lift_checks = 0
    for group in fixed_groups:
        for i, j in combinations_with_replacement(group, 2):
            assert not any(P.linearized(normals[i], normals[j]))
            lift_checks += 1
    assert lift_checks == 10
    jacobi_rank, project = obstruction_projection(full_J)
    assert jacobi_rank == 146
    assert quadratic_obstructions(normals[:7], project) == []

    return {
        'schema_version': 1, 'field': 'Q',
        'base': 'pi_lambda + pi_mu',
        'H_orbit': orbit_certificate,
        'full_Jacobi_rank_Q': 146,
        'full_Jacobi_tangent_dimension': 106,
        'normal_tangent_dimension': 94,
        'normal_degrees': degrees,
        'normal_T0_characters': characters,
        'normal_B_coefficients': [serialized_row(row) for row in normal_B],
        'simple_positive_root_actions_on_normals': [
            [serialized_row(column) for column in action] for action in actions],
        'joint_positive_root_action': action_certificate,
        'joint_action_common_denominator': action_denominator,
        'U_positive_invariant_dimension': 7,
        'U_positive_invariant_normal_indices': list(range(7)),
        'U_positive_invariant_B_indices': FIXED_B_INDICES,
        'invariant_T0_characters': EXPECTED_CHARACTERS,
        'projective_fixed_groups_normal_indices': fixed_groups,
        'reduced_projective_fixed_locus_dimensions': [0, 1, 1, 1],
        'compatible_pairs_for_linear_lifts': lift_checks,
        'quadratic_obstruction_on_seven_invariants_is_zero': True,
        'all_components_meet_fixed_locus_in_normal_cone': 'requires manuscript proof',
        'all_components_classified': False,
        'components_containing_individual_linear_lifts_classified': False,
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
    print('PASS: mixed normal dimension 94; U_+ invariants 7; '
          'reduced projective fixed locus one point and three P1; exact linear lifts')
