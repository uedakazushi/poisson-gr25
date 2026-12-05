#!/usr/bin/env python3
"""A mixed 23-dimensional component of generic scheme multiplicity eight.

The point lies on the A1 branch of the 13-coordinate restriction. Its
PGL5 orbit has dimension 22 and its PGL5 x G_m orbit has dimension 23.
The full Jacobi tangent dimension is 28. After removing the latter orbit,
the five normal coordinates have thirteen independent quadratic
obstructions; their multiples span all 35 cubic monomials. Thus the
transverse local algebra has Hilbert function (1,5,2), length eight.

The formal-ideal argument in the paper is required in addition to these
exact finite calculations. The result is about this component, not an
exhaustion of all mixed components. No CAS or external package is used.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
from pathlib import Path
import json

import polyvectors as P
from verify_borel_reduction import PLUS, MINUS
from verify_bd_components import rational_kernel
from verify_nilpotent_component import obstruction_projection, quadratic_obstructions
from verify_pure_twenty import exact_rank_certificate

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CERTIFICATE = ROOT / 'certificates' / 'nonreduced_component.json'
HIGH_CERTIFICATE = ROOT / 'certificates' / 'mixed_high_weights.json'

# For u=y3*y4, v=y4^2, every product is (A_ij*u+B_ij*v)/102.
# The (3,4) and (4,4) entries are tautologies; the other thirteen entries
# give the complete quadratic ideal.
MULTIPLICATION_A = [
    [1080, 126, 237, 240, -111],
    [126, 468, -65, 212, 149],
    [237, -65, 42, -18, 21],
    [240, 212, -18, 96, 102],
    [-111, 149, 21, 102, 0],
]
MULTIPLICATION_B = [
    [1080, 24, 288, 240, -264],
    [24, 400, -116, 144, 132],
    [288, -116, 110, 16, -98],
    [240, 144, 16, 96, 0],
    [-264, 132, -98, 0, 102],
]


def from_B(row):
    v = [{} for _ in P.pairs]
    for i, c in row.items():
        v = P.badd(v, P.B[int(i)], int(c))
    return v


def canonical_quadrics():
    result = []
    for i, j in combinations_with_replacement(range(5), 2):
        if (i, j) in [(3, 4), (4, 4)]:
            continue
        row = {(i, j): 102}
        for mon, coefficient in [((3, 4), -MULTIPLICATION_A[i][j]),
                                 ((4, 4), -MULTIPLICATION_B[i][j])]:
            row[mon] = row.get(mon, 0) + coefficient
        result.append({m: c for m, c in row.items() if c})
    return result


def compute():
    high = json.loads(HIGH_CERTIFICATE.read_text())['verified_results']
    rows = high['normal_B_coefficients']
    U = [from_B(row) for row in rows]
    q = P.badd(PLUS, MINUS)
    for i, c in [(6, 2), (7, -1), (8, 6), (9, -3), (10, 2)]:
        q = P.badd(q, U[i], c)
    assert not any(P.linearized(q, q))

    orbit = [P.lie_derivative(v, q) for v in P.vectors]
    h_orbit = orbit + [q]
    normals = [U[i] for i in [3, 6, 7, 8, 9]]
    assert all(not any(P.linearized(q, v)) for v in normals)
    columns = [P.sparse_column(P.linearized(q, b)) for b in P.B]
    orbit_rank = exact_rank_certificate([P.sparse_column(v) for v in orbit])
    h_orbit_rank = exact_rank_certificate([P.sparse_column(v) for v in h_orbit])
    tangent_rank = exact_rank_certificate(
        [P.sparse_column(v) for v in h_orbit + normals])
    jacobi_rank = exact_rank_certificate(columns)
    assert orbit_rank['rank_Q'] == 22
    assert h_orbit_rank['rank_Q'] == 23
    assert tangent_rank['rank_Q'] == 28
    assert jacobi_rank['rank_Q'] == 224

    rank, project = obstruction_projection(columns)
    assert rank == 224
    quadrics = quadratic_obstructions(normals, project)
    assert len(quadrics) == 13
    canonical = canonical_quadrics()
    assert rational_kernel(quadrics + canonical)[0] == 13
    assert rational_kernel(canonical)[0] == 13

    # A 35-dimensional cubic row space is the entire third symmetric power
    # on five variables. This is an exact ideal-membership test for every
    # cubic, stronger than testing only the cubes of the five generators.
    cubic_rows = []
    for f in canonical:
        for i in range(5):
            cubic_rows.append({tuple(sorted((i,) + m)): c for m, c in f.items()})
    cubic_rank = exact_rank_certificate(cubic_rows)
    assert cubic_rank['rank_Q'] == 35
    assert set().union(*(set(f) for f in cubic_rows)) == set(
        combinations_with_replacement(range(5), 3))

    assert not P.bivector_pfaffian(q)
    point = [1, 0, 0, 1, 2, 3]
    indices = [0, 1, 2, 3]
    pfaffian = P.pfaffian([
        [P.evaluate(P.entry(q, i, j), point) for j in indices]
        for i in indices])
    assert pfaffian == 90
    return {
        'schema_version': 1,
        'field': 'Q',
        'point': 'pi_m + 2 U6 - U7 + 6 U8 - 3 U9 + 2 U10',
        'point_U_coefficients': {'6': 2, '7': -1, '8': 6, '9': -3, '10': 2},
        'five_H_normal_U_indices': [3, 6, 7, 8, 9],
        'five_H_normal_B_coefficients': [rows[i] for i in [3, 6, 7, 8, 9]],
        'jacobi_at_point': jacobi_rank,
        'G_orbit_at_point': orbit_rank,
        'G_times_scale_orbit_at_point': h_orbit_rank,
        'H_orbit_plus_five_normals': tangent_rank,
        'quadratic_obstruction_generators': [
            [[m, c] for m, c in sorted(f.items())] for f in quadrics],
        'quadratic_relation_rank': 13,
        'multiplication_denominator': 102,
        'multiplication_A': MULTIPLICATION_A,
        'multiplication_B': MULTIPLICATION_B,
        'all_cubic_ideal_membership': cubic_rank,
        'transverse_Hilbert_function': [1, 5, 2],
        'transverse_length': 8,
        'six_pfaffian_is_zero': True,
        'four_pfaffian': {'point': point, 'indices': indices, 'value': pfaffian},
        'component_dimension': 23,
        'full_tangent_dimension_on_open_H_orbit': 28,
        'general_poisson_rank': 4,
        'general_affine_G_orbit_dimension': 22,
        'projectivization_has_dense_G_orbit': True,
        'formal_ideal_equality_requires_manuscript_argument': True,
        'full_mixed_exhaustion_proved': False,
    }


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = json.loads(json.dumps(compute()))
    if args.write_certificate:
        DEFAULT_CERTIFICATE.write_text(json.dumps(result, indent=2) + '\n')
    else:
        assert result == json.loads(DEFAULT_CERTIFICATE.read_text())
    print('PASS: mixed dimension 23; orbit 22 plus scale 23; tangent 28; '
          'five normal variables; Hilbert function (1,5,2); multiplicity eight')
