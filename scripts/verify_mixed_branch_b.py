#!/usr/bin/env python3
"""A second 27-dimensional Poisson component, of general rank six.

All verification uses Python's standard library.  A recorded rational
four-parameter family is verified by clearing one denominator, regenerating
every affine-chart Jacobi coefficient, and comparing its full row space with
the 26 equations in the certificate.  No truncation of a formal deformation
or numerical zero test is used.  Exact tangent and orbit ranks then prove
smoothness and the component dimension as explained in the manuscript.

The highest-weight A3_right branch is contained in this component.
The entire cleared family is fixed by E15; the orbit-23 sample therefore
proves generic stabilizer identity component Ga and quotient dimension 4.
This does not exhaust the 94-variable mixed classification problem.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import lcm
from pathlib import Path
import json

import polyvectors as P
from verify_borel_reduction import PLUS, MINUS
from verify_bd_components import rational_kernel
from verify_mixed_high_weights import accumulate
from verify_pure_twenty import exact_rank_certificate

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_branch_b.json'
ZERO = (0, 0, 0, 0)


def from_B(row):
    out = [{} for _ in P.pairs]
    for i, c in row.items():
        coefficient = F(c)
        assert coefficient.denominator == 1
        out = P.badd(out, P.B[int(i)], int(coefficient))
    return out


def decode(row):
    return {tuple(m): F(c) for m, c in row}


def add(a, b, scalar=1):
    out = a.copy()
    accumulate(out, b, scalar)
    return out


def multiply(a, b):
    out = {}
    for m, c in a.items():
        for n, d in b.items():
            key = tuple(i+j for i, j in zip(m, n))
            value = out.get(key, 0) + c*d
            if value:
                out[key] = value
            elif key in out:
                del out[key]
    return out


def evaluate(p, point):
    out = F(0)
    for m, c in p.items():
        for a, k in zip(point, m):
            c *= a**k
        out += c
    return out


def row_basis(rows):
    """Exact row echelon basis, ordered by ordinary degree then monomial."""
    pivots = {}
    for _, polynomial in sorted(rows.items()):
        v = polynomial.copy()
        while v:
            monomial = min(v, key=lambda m: (len(m), m))
            if monomial not in pivots:
                a = v[monomial]
                pivots[monomial] = {m: F(c)/a for m, c in v.items()}
                break
            accumulate(v, pivots[monomial], -v[monomial])
    return list(pivots.values())


def integer_columns(columns):
    result = []
    for column in columns:
        den = lcm(*(F(c).denominator for c in column.values()))
        result.append({r: int(c*den) for r, c in column.items()})
    return result


def compute(witness):
    high = json.loads((ROOT / 'certificates' / 'mixed_high_weights.json').read_text())
    U = [from_B(r) for r in high['verified_results']['normal_B_coefficients']]
    qb = P.badd(PLUS, MINUS)
    for i, c in witness['high_branch_sample_U_coefficients'].items():
        qb = P.badd(qb, U[int(i)], c)
    R = from_B(witness['ray_B_coefficients'])
    B2 = P.B[witness['rank_six_additional_B_index']]
    for a, b in combinations_with_replacement([qb, R, B2], 2):
        assert not any(P.linearized(a, b))
    q = P.badd(P.badd(qb, R), B2)
    normals = [from_B(r) for r in witness['four_normal_B_coefficients']]
    corrections = [P.B[i] for i in witness['correction_B_indices']]
    vectors = normals + corrections
    assert len(normals) == 4 and len(corrections) == 17
    assert all(not any(P.linearized(q, n)) for n in normals)

    # Reconstruct all Jacobi coefficients in the 21 affine ansatz variables.
    # These are coefficients in the six chart variables and all 20 trivector
    # components, not merely selected evaluations or an obstruction quotient.
    rows = {}
    for i, v in enumerate(vectors):
        for r, c in P.sparse_column(P.linearized(q, v)).items():
            rows.setdefault(r, {})[(i,)] = c
    for i, j in combinations_with_replacement(range(21), 2):
        scale = F(1, 2) if i == j else 1
        for r, c in P.sparse_column(P.linearized(vectors[i], vectors[j])).items():
            rows.setdefault(r, {})[(i, j)] = c*scale
    equations = row_basis(rows)
    recorded = [decode(row) for row in witness['finite_ansatz_Jacobi_generators']]
    assert equations == recorded
    assert len(equations) == 26

    D = decode(witness['common_denominator'])
    nums = [decode(row) for row in witness['twenty_one_numerators']]
    assert len(nums) == 21 and D.get(ZERO) == -1458
    assert all(p.get(ZERO, 0) == 0 for p in nums)
    # Check the stated factorization and hence the precise domain of the map.
    bt = {(0, 0, 1, 1): F(1)}
    d = add(bt, {ZERO: F(-3)})
    E = {(0, 0, 2, 2): F(2), (0, 0, 2, 0): F(105),
         (0, 0, 1, 1): F(-3), ZERO: F(-9)}
    Fpoly = {(0, 0, 2, 2): F(2), (0, 0, 2, 0): F(45),
             (0, 0, 1, 1): F(-7), ZERO: F(3)}
    assert D == {m: 6*c for m, c in multiply(multiply(multiply(d, d), E), Fpoly).items()}
    products = {}
    for f in equations:
        total = {}
        for monomial, c in f.items():
            if monomial not in products:
                if len(monomial) == 1:
                    products[monomial] = multiply(D, nums[monomial[0]])
                else:
                    assert len(monomial) == 2
                    products[monomial] = multiply(nums[monomial[0]], nums[monomial[1]])
            total = add(total, products[monomial], c)
        assert not total, 'A complete cleared Jacobi identity failed.'

    # Invariance holds as a polynomial identity for all parameters.
    # Together with the orbit-23 sample below this proves the generic
    # stabilizer identity component is exactly {I + r E15}.
    family_monomials = sorted(set(D).union(*(set(p) for p in nums)))
    for monomial in family_monomials:
        coefficient = P.badd([{} for _ in P.pairs], q, D.get(monomial, 0))
        for numerator, v in zip(nums, vectors):
            coefficient = P.badd(coefficient, v, numerator.get(monomial, 0))
        assert not any(P.lie_derivative(P.vf(0, 4), coefficient))

    units = [tuple(int(j == i) for j in range(4)) for i in range(4)]
    derivative_matrix = [[p.get(e, 0)/D[ZERO] for e in units] for p in nums]
    expected = [[F(1), F(0), F(0), F(0)],
                [F(0), F(1), F(0), F(0)],
                [F(0), F(0), F(-5, 3), F(1, 6)],
                [F(0), F(0), F(1), F(0)]] + [[F(0)]*4 for _ in range(17)]
    assert derivative_matrix == expected
    orbit = [P.lie_derivative(v, q) for v in P.vectors]
    orbit_rank = exact_rank_certificate([P.sparse_column(v) for v in orbit])
    h_rank = exact_rank_certificate([P.sparse_column(v) for v in orbit+[q]])
    family_rank = exact_rank_certificate([P.sparse_column(v) for v in orbit+[q]+normals])
    jacobi_rank = exact_rank_certificate([P.sparse_column(P.linearized(q, b)) for b in P.B])
    assert (orbit_rank['rank_Q'], h_rank['rank_Q'], family_rank['rank_Q'],
            jacobi_rank['rank_Q']) == (22, 23, 27, 225)
    chart_point = [1, 0, 0, 1, 2, 3]
    pf = P.evaluate(P.bivector_pfaffian(q), chart_point)
    assert pf

    # The dense locus of the A3_right branch is one H-torus orbit.  A
    # four-dimensional coefficient torus acts with full rank on the span
    # (pi_m,U4,U5,U11), and all four coefficients at qb are nonzero.
    basis = [P.badd(PLUS, MINUS)] + [U[i] for i in [4, 5, 11]]
    torus_rows = [{20: 1}, {22: 2, 21: -1}, {23: 1, 21: -1}]
    weights = [[-3, -1, -1, -1], [-1, -4, 1, -2], [1, -2, -2, -3]]
    for row, expected_weights in zip(torus_rows, weights):
        v = [{} for _ in range(6)]
        for i, c in row.items():
            v = [P.add(a, b, c) for a, b in zip(v, P.vectors[i])]
        for w, b in zip(expected_weights, basis):
            assert not any(P.badd(P.lie_derivative(v, b), b, -w))
    weight_rank = exact_rank_certificate([dict(enumerate(row)) for row in weights+[[1]*4]])
    assert weight_rank['rank_Q'] == 4

    sample_parameters = witness['generic_sample_parameters']
    denominator = evaluate(D, sample_parameters)
    assert denominator
    sample = q
    for numerator, v in zip(nums, vectors):
        sample = P.badd(sample, v, evaluate(numerator, sample_parameters)/denominator)
    assert not any(P.linearized(sample, sample))
    sample_orbit = exact_rank_certificate(integer_columns([P.sparse_column(P.lie_derivative(v, sample)) for v in P.vectors]))
    sample_h = exact_rank_certificate(integer_columns([P.sparse_column(P.lie_derivative(v, sample)) for v in P.vectors]+[P.sparse_column(sample)]))
    assert sample_orbit['rank_Q'] == 23 and sample_h['rank_Q'] == 24
    print('Rational family sample: G orbit', sample_orbit['rank_Q'], 'H orbit', sample_h['rank_Q'], flush=True)
    return {
        'date': '2026-12-06', 'version': 'v0.8', 'component': 'C_27,6',
        'component_dimension': 27, 'general_Poisson_rank': 6,
        'base_G_orbit': orbit_rank, 'base_H_orbit': h_rank,
        'base_H_and_family_tangent': family_rank, 'base_Jacobi': jacobi_rank,
        'rational_parameter_count': 4, 'affine_ansatz_variables': 21,
        'all_raw_chart_Jacobi_rows': len(rows), 'Jacobi_row_space_dimension': 26,
        'cleared_exact_Jacobi_identities': 26,
        'denominator_constant_at_origin': str(D[ZERO]),
        'family_derivative_matrix': [[str(c) for c in row] for row in derivative_matrix],
        'rank_six_witness': {'chart_point': chart_point, 'six_pfaffian': str(pf)},
        'branch_torus_weights_for_Lie_derivative': weights,
        'branch_coefficient_torus_rank': weight_rank,
        'branch_A3_right_containment_proved': True,
        'sample_parameters': sample_parameters, 'sample_G_orbit': sample_orbit,
        'sample_H_orbit': sample_h,
        'distinct_from_standard_component_by_orbit_22_gt_20': True,
        'all_cleared_family_coefficients_fixed_by_E15': True,
        'cleared_family_parameter_monomials': len(family_monomials),
        'generic_stabilizer_identity_component': 'Ga generated by E15, up to G-conjugacy',
        'generic_G_orbit_dimension': 23,
        'generic_H_orbit_dimension': 24,
        'affine_rational_quotient_dimension': 4,
        'projective_rational_quotient_dimension': 3,
        'all_mixed_components_exhausted': False,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    stored = json.loads(CERTIFICATE.read_text())
    actual = json.loads(json.dumps(compute(stored['input_witness'])))
    if args.write_certificate:
        stored['verified_results'] = actual
        CERTIFICATE.write_text(json.dumps(stored, indent=2)+'\n')
    else:
        assert actual == stored['verified_results']
    print('PASS: a second 27-dimensional component; full rational Jacobi identities; '
          'tangent 27, H orbit 23, rank six, A3_right contained.')
