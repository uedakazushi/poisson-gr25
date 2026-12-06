#!/usr/bin/env python3
"""Determine the full formal local Poisson scheme at q6, exactly over Q.

Construct a three-jet in the fourth normal variable over the whole rational
three-parameter family F6.  All coefficients are rational functions regular at
the origin.  The full Jacobi identities modulo d^4, together with the existing
nonzero fourth obstruction, prove I6=(d^4); this is not a test at sample points.

The large rational functions are regenerated, not stored.  A small certificate
records their canonical hashes, supports, regularity, and the exact quartic
obstruction.  Requires python-flint 0.9.0.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import polyvectors as P
from rational_functions import rational_function_field
from verify_borel_reduction import BWEIGHTS
from verify_mixed_branch_a import (
    Q, NORMALS, WEIGHTS, accumulate, family_coefficients, from_B,
    image_solver, integer_vector, kuranishi,
)


CERTIFICATE = Path(__file__).resolve().parents[1] / 'certificates' / 'mixed_rank_six_thickness.json'


def solve_field(matrix, column, field):
    """Exact Gaussian elimination in Q(t,c), with small pivots preferred."""
    size = len(matrix)
    rows = [row.copy() + [value] for row, value in zip(matrix, column)]
    for k in range(size):
        pivot = min((i for i in range(k, size) if rows[i][k]),
                    key=lambda i: len(rows[i][k].numer) + len(rows[i][k].denom))
        rows[k], rows[pivot] = rows[pivot], rows[k]
        scale = rows[k][k]
        for j in range(k, size + 1):
            rows[k][j] /= scale
        for i in range(k + 1, size):
            scale = rows[i][k]
            if scale:
                for j in range(k, size + 1):
                    rows[i][j] -= scale * rows[k][j]
    answer = [field(0)] * size
    for k in reversed(range(size)):
        answer[k] = rows[k][-1] - sum(rows[k][j] * answer[j]
                                    for j in range(k + 1, size))
    return answer


def row_summary(row):
    """Canonical exact coefficient digest and independently checked regularity."""
    terms, max_numerator_degree, max_denominator_degree = 0, 0, 0
    canonical = []
    values_at_origin = {}
    for index, value in sorted(row.items()):
        numerator = [[list(map(int, m)), str(co)]
                     for m, co in sorted(value.numer.terms())]
        denominator = [[list(map(int, m)), str(co)]
                       for m, co in sorted(value.denom.terms())]
        canonical.append([index, numerator, denominator])
        terms += len(numerator) + len(denominator)
        max_numerator_degree = max(max_numerator_degree,
                                   max(sum(m) for m, _ in numerator))
        max_denominator_degree = max(max_denominator_degree,
                                     max(sum(m) for m, _ in denominator))
        # This raises if a coefficient is not regular at the base point.
        values_at_origin[index] = str(value.value_at_origin())
    payload = json.dumps(canonical, separators=(',', ':')).encode()
    return {
        'nonzero_B_indices': sorted(row),
        'nonzero_coefficient_count': len(row),
        'numerator_and_denominator_term_count': terms,
        'maximum_numerator_total_degree': max_numerator_degree,
        'maximum_denominator_total_degree': max_denominator_degree,
        'all_denominators_nonzero_at_origin': True,
        'values_at_origin': values_at_origin,
        'canonical_coefficients_sha256': sha256(payload).hexdigest(),
    }


def compute(verbose=False):
    field, t, c = rational_function_field(('t', 'c'))
    q = integer_vector(from_B(Q))
    normals = [integer_vector(from_B(row)) for row in NORMALS]
    indices, _ = image_solver(q)
    weights = [sum(a*b for a, b in zip(weight, WEIGHTS)) for weight in BWEIGHTS]
    multiplier = 60 * (24-t) * (96-4*t+3*c*c)
    # R denotes the cleared family D F6(0,t,c).
    R = [{} for _ in P.pairs]
    for monomial, coefficient in family_coefficients().items():
        if 0 not in monomial:
            scalar = t ** monomial.count(1) * c ** monomial.count(2)
            R = P.badd(R, coefficient, scalar)
    assert not any(P.linearized(R, R))
    assert not any(P.linearized(R, normals[0]))
    assert not any(P.linearized(normals[0], normals[0]))
    # Thus F6=q+aN0+((t-c^2)/15)N1+cN2+M, with precisely these normal coordinates.
    family_correction_indices = [94, 161, 156, 178, 212, 217, 218, 219, 225, 233]
    assert set(family_correction_indices) <= set(indices)

    systems, coefficient_rows = {}, {}

    def system(weight):
        selected = [i for i in indices if weights[i] == weight]
        pivots = {}
        for index in selected:
            vector = {r: F(v) for r, v in
                      P.sparse_column(P.linearized(q, P.B[index])).items()}
            lift = {index: F(1)}
            while vector:
                pivot = min(vector)
                if pivot not in pivots:
                    scale = vector[pivot]
                    pivots[pivot] = (
                        {r: v/scale for r, v in vector.items()},
                        {i: v/scale for i, v in lift.items()})
                    break
                scale = vector[pivot]
                old, old_lift = pivots[pivot]
                accumulate(vector, old, -scale)
                accumulate(lift, old_lift, -scale)
            assert vector

        def project(vector):
            vector, lift = vector.copy(), {}
            for pivot, (old, old_lift) in sorted(pivots.items()):
                scale = vector.get(pivot, 0)
                if scale:
                    accumulate(vector, old, -scale)
                    accumulate(lift, old_lift, scale)
            return vector, lift

        columns = []
        for index in selected:
            column = P.sparse_column(P.linearized(R, P.B[index]))
            _, lift = project(column)
            columns.append([field(lift.get(i, 0)) for i in selected])
        matrix = [list(row) for row in zip(*columns)]
        # The selected minor is a unit at (t,c)=0, not merely generically nonzero.
        constant = multiplier.value_at_origin()
        for i, row in enumerate(matrix):
            assert [x.value_at_origin() for x in row] == [
                constant if i == j else 0 for j in range(len(selected))]
        return selected, matrix, project

    def solve(weight, rhs, name):
        if weight not in systems:
            systems[weight] = system(weight)
        selected, matrix, project = systems[weight]
        _, lift = project(P.sparse_column(rhs))
        column = [field(lift.get(i, 0)) for i in selected]
        values = solve_field(matrix, column, field)
        answer, row = [{} for _ in P.pairs], {}
        for index, value in zip(selected, values):
            if value:
                row[index] = value
                answer = P.badd(answer, P.B[index], value)
        # Verify every chart coefficient, including those outside the chosen minor.
        assert not any(P.badd(P.linearized(R, answer), rhs, -1)), name
        coefficient_rows[name] = row
        if verbose:
            print('verified', name, 'weight', weight, 'system size', len(selected), flush=True)
        return answer

    def scale(vector, scalar):
        return P.badd([{} for _ in P.triples], vector, scalar)

    # T1=T10+aT25.  T10 is the only term with a prescribed normal component.
    T10 = solve(10, scale(P.linearized(R, normals[3]), -1), 'T10_correction')
    T10 = P.badd(T10, normals[3])
    T25 = solve(25, scale(P.linearized(normals[0], T10), -multiplier), 'T25')
    assert not any(P.linearized(normals[0], T25))

    # T2=T5+aT20.  These equations are the complete coefficient of d^2.
    T5 = solve(5, scale(P.linearized(T10, T10), -multiplier/2), 'T5')
    rhs = P.badd(P.linearized(normals[0], T5), P.linearized(T10, T25))
    T20 = solve(20, scale(rhs, -multiplier), 'T20')
    assert not any(P.badd(P.linearized(normals[0], T20),
                         P.linearized(T25, T25), field(1)/2))

    # T3=T0+aT15.  These equations are the complete coefficient of d^3.
    T0 = solve(0, scale(P.linearized(T10, T5), -multiplier), 'T0')
    rhs = P.badd(P.badd(P.linearized(normals[0], T0), P.linearized(T10, T20)),
                 P.linearized(T25, T5))
    T15 = solve(15, scale(rhs, -multiplier), 'T15')
    assert not any(P.badd(P.linearized(normals[0], T15), P.linearized(T25, T20)))

    summaries = {name: row_summary(row) for name, row in coefficient_rows.items()}
    assert all(value == '0' for value in summaries['T10_correction']['values_at_origin'].values())
    assert sum(summary['nonzero_coefficient_count'] for summary in summaries.values()) == 116
    # Recompute the full tangent direct sum and the existing all-four-variable
    # quadratic, cubic, and quartic Kuranishi calculation.  The regular jet above
    # gives I6 subset (d^4); this nonzero quartic gives the reverse inclusion.
    low_order = kuranishi(q, normals)
    assert low_order['chosen_nonzero_coefficient'] == '16875/32'
    result = {
        'schema_version': 1,
        'component_name': 'C_25,6',
        'exact_coefficient_field': 'Q(t,c)',
        'base_family': 'F6(a,t,c)',
        'normal_coordinate_change': 'b=(t-c^2)/15; inverse t=15b+c^2',
        'nilpotent_jet': 'F6+d*(T10+a*T25)+d^2*(T5+a*T20)+d^3*(T0+a*T15)',
        'cleared_family_multiplier': '60*(24-t)*(96-4*t+3*c^2)',
        'family_correction_B_indices_in_M': family_correction_indices,
        'image_blocks': {weight: data[0] for weight, data in sorted(systems.items())},
        'rational_coefficient_rows': summaries,
        'all_Jacobi_coefficients_through_d_degree_3_vanish': True,
        'all_lift_coefficients_regular_at_origin': True,
        'fourth_normal_tangent_at_origin': 'N3',
        'ambient_tangent_direct_sum_rank': low_order['ambient_direct_sum']['rank_Q'],
        'quartic_obstruction_coefficient': low_order['chosen_nonzero_coefficient'],
        'formal_normal_ideal': '(d^4)',
        'completed_local_ring': 'C[[u1,...,u25,d]]/(d^4)',
        'unique_component_through_base': True,
        'reduced_support_smooth_at_base': True,
        'generic_scheme_multiplicity': 4,
        'generic_full_Poisson_tangent_dimension': 26,
        'full_mixed_exhaustion_claimed': False,
    }
    return json.loads(json.dumps(result))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    parser.add_argument('--verbose', action='store_true')
    args = parser.parse_args()
    result = compute(args.verbose)
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + '\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: q6 formal local ring C[[u1,...,u25,d]]/(d^4); '
          'unique component; generic multiplicity four')
