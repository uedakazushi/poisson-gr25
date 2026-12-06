#!/usr/bin/env python3
"""Check the quadratic part of the reduced Poisson union on V_5 over Q.

The input plane and conic are Mayanskiy, arXiv:1303.5916, Section 3.3.
This script checks the restriction rank of all 35 Pluecker quadrics and a
six-row witness. Together with the cited classification and h^0(O_Y(2))=23,
the manuscript proves nonreducedness of the natural affine Poisson scheme
at zero. This is NOT a decomposition of the full Jacobi ideal, a calculation
of the full nilradical, or a determination of its support away from zero.

Only the Python standard library is needed.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path


CERTIFICATE = Path(__file__).resolve().parents[1] / 'certificates' / 'v5_reduced_union.json'
INDICES = (0, 1, 2, 3, 4, 5, 8)
PAIRS = tuple(combinations(INDICES, 2))
QUADRATIC_MONOMIALS = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
WITNESSES = ((0, 1, 2, 3), (2, 3, 5, 8), (0, 3, 4, 5),
             (0, 1, 3, 4), (0, 1, 2, 8), (0, 1, 3, 5))


def rank(rows):
    rows = [list(map(F, row)) for row in rows]
    pivot = 0
    for column in range(len(rows[0])):
        chosen = next((i for i in range(pivot, len(rows)) if rows[i][column]), None)
        if chosen is None:
            continue
        rows[pivot], rows[chosen] = rows[chosen], rows[pivot]
        scale = rows[pivot][column]
        rows[pivot] = [x / scale for x in rows[pivot]]
        for i in range(pivot + 1, len(rows)):
            scale = rows[i][column]
            if scale:
                rows[i] = [a - scale * b for a, b in zip(rows[i], rows[pivot])]
        pivot += 1
        if pivot == len(rows):
            break
    return pivot


def determinant(rows):
    rows = [list(map(F, row)) for row in rows]
    answer = F(1)
    for column in range(len(rows)):
        chosen = next((i for i in range(column, len(rows)) if rows[i][column]), None)
        if chosen is None:
            return F(0)
        if chosen != column:
            rows[column], rows[chosen] = rows[chosen], rows[column]
            answer *= -1
        diagonal = rows[column][column]
        answer *= diagonal
        for i in range(column + 1, len(rows)):
            scale = rows[i][column] / diagonal
            rows[i] = [a - scale * b for a, b in zip(rows[i], rows[column])]
    return answer


def multiply_linear(a, b):
    row = {m: F(0) for m in QUADRATIC_MONOMIALS}
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            row[tuple(sorted((i, j)))] += x * y
    return [row[m] for m in QUADRATIC_MONOMIALS]


def plucker_terms(indices):
    i, j, k, ell = indices
    return ((1, (i, j), (k, ell)),
            (-1, (i, k), (j, ell)),
            (1, (i, ell), (j, k)))


def label(indices):
    return ''.join(map(str, indices))


def compute():
    # x=a23, y=a28, z=a35. Unlisted coordinates vanish on the plane.
    plane = {pair: [F(0), F(0), F(0)] for pair in PAIRS}
    assignments = {(2, 3): (0, F(1)), (2, 8): (1, F(1)), (3, 5): (2, F(1)),
                   (0, 1): (0, F(5, 2)), (5, 8): (0, F(9, 2)),
                   (1, 2): (2, F(5, 3)), (0, 4): (2, F(5)),
                   (0, 3): (1, F(5, 3)), (1, 4): (1, F(-5))}
    for pair, (coordinate, coefficient) in assignments.items():
        plane[pair][coordinate] = coefficient

    all_monomials = tuple(combinations(range(len(PAIRS)), 2))
    # Squares do not occur in a Pluecker quadric.
    positions = {monomial: i for i, monomial in enumerate(all_monomials)}
    pair_positions = {pair: i for i, pair in enumerate(PAIRS)}
    original_rows, restrictions = [], {}
    for indices in combinations(INDICES, 4):
        original = [F(0)] * len(all_monomials)
        restricted = [F(0)] * 6
        for sign, pair1, pair2 in plucker_terms(indices):
            monomial = tuple(sorted((pair_positions[pair1], pair_positions[pair2])))
            original[positions[monomial]] += sign
            product = multiply_linear(plane[pair1], plane[pair2])
            restricted = [a + sign * b for a, b in zip(restricted, product)]
        original_rows.append(original)
        restrictions[indices] = restricted

    assert rank(original_rows) == 35
    assert rank(list(restrictions.values())) == 6
    witness_matrix = [restrictions[indices] for indices in WITNESSES]
    witness_determinant = determinant(witness_matrix)
    assert witness_determinant != 0
    # The first two rows independently span x^2 and yz.
    assert determinant([[witness_matrix[i][j] for j in (0, 5)] for i in (0, 1)]) == -10
    conic = [F(1), F(0), F(0), F(0), F(0), F(-8, 9)]
    assert rank(list(restrictions.values()) + [conic]) == 6

    return {
        'date': '2026-12-06', 'version': 'v0.12', 'field': 'Q',
        'source': {'author': 'Evgeny Mayanskiy', 'arxiv': '1303.5916',
                   'section': '3.3', 'url': 'https://arxiv.org/pdf/1303.5916'},
        'scope': 'Quadratic restriction ranks and dimension argument only; not the full Jacobi ideal.',
        'coordinates': ['x=a23', 'y=a28', 'z=a35'],
        'quadratic_monomial_order': ['x^2', 'y^2', 'z^2', 'xy', 'xz', 'yz'],
        'plane_nonzero_coordinates': {label(pair): list(map(str, row))
                                     for pair, row in plane.items() if any(row)},
        'plucker_quadric_count': len(original_rows),
        'plucker_quadrics_rank': 35,
        'restricted_quadrics_rank': 6,
        'witness_quadric_indices': [label(indices) for indices in WITNESSES],
        'witness_matrix': [list(map(str, row)) for row in witness_matrix],
        'witness_determinant': str(witness_determinant),
        'conic_quadratic': list(map(str, conic)),
        'reduced_union_quadratic_ideal_dimension': 35 - 6 + 1,
        'jacobi_quadratic_ideal_dimension_upper_bound_from_h0_O2': 23,
        'nilradical_degree_two_dimension_lower_bound': 35 - 6 + 1 - 23,
        'component_intersection_hilbert_function': [1, 3],
        'component_intersection_length': 4,
        'classification_and_cohomology_are_cited_inputs': True,
        'full_jacobi_ideal_decomposed': False,
        'nilradical_support_away_from_zero_determined': False,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: V5 reduced-union quadrics 30; Jacobi bound 23; at least 7 quadratic nilpotents; intersection length 4')
