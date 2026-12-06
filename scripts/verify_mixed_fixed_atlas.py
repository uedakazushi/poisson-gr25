#!/usr/bin/env python3
"""Four actual linear Poisson families meet every mixed component.

Four one-parameter subgroups of the stabilizer of pi_m act with
nonnegative weights on the entire 240-dimensional affine slice. Their
zero-weight spaces have dimensions 1, 3, 2, 3 and are linear Poisson
families. Thus each action extends to an algebraic retraction. The
normal-cone capture theorem and closedness/invariance of components
supply the exhaustion statement in the manuscript; this is not a
classification of all local components at the captured points.

All computations use Python's standard library and repository modules.
No high-order expansion, saturation, or numerical zero test is used.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import json

import polyvectors as P
from verify_borel_reduction import setup, BWEIGHTS

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_fixed_atlas.json'
COCHARACTERS = [(-1, -1, -1), (-2, -1, 0), (-2, 0, -1), (-2, -1, -3)]
FIXED_INDICES = [[2], [23, 26, 28], [48, 123], [53, 72, 185]]
DETECTING_INDICES = [[2], [23, 28], [48, 123], [53, 72]]


def diagonal_vector(weights):
    result = [{} for _ in range(6)]
    for i, weight in enumerate(weights):
        result = [P.add(a, b, weight) for a, b in zip(result, P.vf(i, i))]
    return result


def compute():
    data = setup('mixed')
    q, indices, vectors = data['base'], data['selected_inputs'], data['vectors']
    assert len(indices) == len(vectors) == 240
    records = []
    for h, expected, detecting in zip(COCHARACTERS, FIXED_INDICES, DETECTING_INDICES):
        a, b, c = h
        diagonal = [a+b, a, c, b, 0]
        scalar = -2*a-b
        vector = diagonal_vector(diagonal)
        # Pushforward differentiates to minus the Lie derivative.
        assert not any(P.badd(P.lie_derivative(vector, q), q, -scalar))
        weights = [scalar + sum(x*y for x, y in zip(BWEIGHTS[i], diagonal)) for i in indices]
        assert min(weights) == 0
        fixed = [i for i, weight in zip(indices, weights) if weight == 0]
        assert fixed == expected
        for v, weight in zip(vectors, weights):
            assert not any(P.badd(P.lie_derivative(vector, v), v, weight-scalar))
        family = [q] + [P.B[i] for i in fixed]
        for u, v in combinations_with_replacement(family, 2):
            assert not any(P.linearized(u, v))
        # Families 1,2,3 lie in a common abelian matrix radical.
        # Family 0 instead has the form E15 wedge (E25-E14-x E12).
        units = sorted({P.labels[j] for i in fixed+[45,69] for j in P.gpairs[i]})
        matrix_radical_is_abelian = all(j != k and l != i
            for (i,j),(k,l) in combinations_with_replacement(units,2))
        assert matrix_radical_is_abelian == (len(fixed) > 1)
        records.append({
            'T0_cocharacter': list(h),
            'diagonal_exponents': diagonal,
            'scalar_exponent': scalar,
            'all_240_slice_weights': weights,
            'weight_multiplicities': dict(sorted(Counter(weights).items())),
            'fixed_B_indices': fixed,
            'detecting_B_indices_for_normal_cone': detecting,
            'fixed_affine_dimension': len(fixed),
            'pairwise_Schouten_identities': len(family)*(len(family)+1)//2,
            'support_matrix_units_zero_based': [list(ij) for ij in units],
            'support_matrix_radical_is_abelian': matrix_radical_is_abelian,
        })
    return {
        'schema_version': 1, 'date': '2026-12-06', 'field': 'Q',
        'base_B_coefficients': {'45': 1, '69': 1},
        'affine_slice_dimension': 240,
        'selected_B_indices': indices,
        'families': records,
        'fixed_family_dimensions': [1,3,2,3],
        'all_slice_actions_extend_to_A1': True,
        'all_fixed_loci_are_linear_Poisson_families': True,
        'every_mixed_component_meets_detected_open_part': 'requires manuscript normal-cone and retraction argument',
        'local_component_exhaustion_at_these_families_proved': False,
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
    print('PASS: four algebraic retractions of the full 240-coordinate slice; '
          'fixed linear Poisson families A1, A3, A2, A3; exact weight and bracket identities')
