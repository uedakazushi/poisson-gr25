#!/usr/bin/env python3
"""Exact local checks at the L/V points of the full Q000 positive fibre.

Regenerate the entire 127-equation ideal, evaluate its Jacobian over
Q(sqrt(7)), and certify rank 21 by a nonzero minor and four independent
kernel vectors.  Reconstruct each full Euler tensor from the 25 normal
coordinates and compare it with the previously certified L/V representative.
All 126 intrinsic directions and all 15 Lie directions are retained.
An explicit 3-by-3 linear pivot eliminates the three weight-two variables
on an open containing both points; no large left inverse is required.

The manuscript supplies the dimension lower bound and the Ga^3 gauge
argument.  The canonical L/V orbit membership uses the conjugations in
fivefold_component_directions; it is not inferred from tangent dimensions.
This is a local result at two points, not a decomposition of the whole
x19 chart, the zero-base fibre, or the full relative Poisson scheme.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import time
import flint
import sympy as S
import verify_fivefold_positive_model as M
import verify_fivefold_cubic_obstructions as C

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_lv_positive_local.json'
SOURCE = ROOT/'certificates/fivefold_component_directions.json'
Q, P, V = flint.fmpq, C.P, C.V
ZERO, ONE = (Q(0), Q(0)), (Q(1), Q(0))
LINEAR_LIE_INDICES = [0, 4, 8, 9, 12, 13, 14]


# Exact a+b*rho arithmetic, with rho^2=7.  No floating point or finite-field
# specialization enters any of the ranks below.
def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def neg(a):
    return -a[0], -a[1]


def mul(a, b):
    if not a[1] and not b[1]:
        return a[0]*b[0], Q(0)
    return a[0]*b[0]+7*a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def inv(a):
    denominator = a[0]*a[0]-7*a[1]*a[1]
    assert denominator
    return a[0]/denominator, -a[1]/denominator


def encode(a):
    return [str(a[0]), str(a[1])]


def decode(value):
    value = S.expand(S.sympify(value))
    b = value.coeff(S.sqrt(7))
    a = S.expand(value-b*S.sqrt(7))
    assert a.is_Rational and b.is_Rational
    return Q(str(a)), Q(str(b))


def dot(a, b):
    value = ZERO
    for x, y in zip(a, b):
        value = add(value, mul(x, y))
    return value


def rref(matrix):
    rows = [r[:] for r in matrix]
    pivots, selected, indices = [], [], list(range(len(rows)))
    rank = 0
    for j in range(len(rows[0])):
        pivot = next((k for k in range(rank, len(rows))
                      if rows[k][j] != ZERO), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        indices[rank], indices[pivot] = indices[pivot], indices[rank]
        inverse = inv(rows[rank][j])
        rows[rank] = [mul(a, inverse) for a in rows[rank]]
        for k in range(len(rows)):
            if k != rank and rows[k][j] != ZERO:
                scalar = rows[k][j]
                rows[k] = [add(a, neg(mul(scalar, b)))
                           for a, b in zip(rows[k], rows[rank])]
        pivots.append(j)
        selected.append(indices[rank])
        rank += 1
    return rows[:rank], pivots, selected


def determinant(matrix):
    rows = [r[:] for r in matrix]
    result = ONE
    for j in range(len(rows)):
        pivot = next((k for k in range(j, len(rows))
                      if rows[k][j] != ZERO), None)
        if pivot is None:
            return ZERO
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            result = neg(result)
        result = mul(result, rows[j][j])
        inverse = inv(rows[j][j])
        for k in range(j+1, len(rows)):
            if rows[k][j] != ZERO:
                scalar = mul(rows[k][j], inverse)
                for ell in range(j+1, len(rows)):
                    rows[k][ell] = add(rows[k][ell], neg(mul(scalar, rows[j][ell])))
    return result


def evaluate_jacobian(polynomials, point):
    powers, inverses = [], []
    for x in point:
        sequence = [ONE]
        for _ in range(5):
            sequence.append(mul(sequence[-1], x))
        powers.append(sequence)
        inverses.append(inv(x) if x != ZERO else None)
    values, rows = [], []
    for polynomial in polynomials:
        value, row = ZERO, [ZERO]*25
        for exponents, coefficient in polynomial.to_dict().items():
            support = [(i, n) for i, n in enumerate(exponents) if n]
            zero_factors = [(i, n) for i, n in support if point[i] == ZERO]
            if zero_factors:
                if len(zero_factors) > 1 or zero_factors[0][1] > 1:
                    continue
                k = zero_factors[0][0]
                derivative = coefficient, Q(0)
                for i, n in support:
                    if i != k:
                        derivative = mul(derivative, powers[i][n])
                row[k] = add(row[k], derivative)
                continue
            product = coefficient, Q(0)
            for i, n in support:
                product = mul(product, powers[i][n])
            value = add(value, product)
            for i, n in support:
                derivative = mul(mul(product, inverses[i]), (Q(n), Q(0)))
                row[i] = add(row[i], derivative)
        values.append(value)
        rows.append(row)
    return values, rows


def column_pair(a, b):
    a, b = P.sparse_column(a), P.sparse_column(b)
    return {k: (a.get(k, Q(0)), b.get(k, Q(0))) for k in set(a)|set(b)
            if a.get(k, Q(0)) or b.get(k, Q(0))}


def rank_pair_columns(columns):
    """Restrict scalars: rank_Q [[A,7B],[B,A]] = 2 rank_Q(rho)(A+rho B)."""
    keys = sorted(set().union(*(set(column) for column in columns)))
    a = [[column.get(k, ZERO)[0] for column in columns] for k in keys]
    b = [[column.get(k, ZERO)[1] for column in columns] for k in keys]
    rows = [ar+[7*x for x in br] for ar, br in zip(a, b)]
    rows += [br+ar for ar, br in zip(a, b)]
    rank = flint.fmpq_mat(rows).rank()
    assert rank % 2 == 0
    return rank//2


def bracket_pair(left, right):
    a, b = left
    c, d = right
    return (P.badd(P.linearized(a, c), P.linearized(b, d), 7),
            P.badd(P.linearized(a, d), P.linearized(b, c)))


def reconstruct_point(point, E, weights, base, derivative, N1, N2):
    zero = [{} for _ in P.pairs]
    pieces = {0: (base, zero)}
    for weight in range(1, 5):
        coordinates = {}
        for scalar, row in zip(point, N1+N2):
            if C.C.C.degree(row, weights) == weight:
                for i, coefficient in row.items():
                    coordinates[i] = add(coordinates.get(i, ZERO),
                                         mul(scalar, (coefficient, Q(0))))
        value = tuple(V.combine({i: a[j] for i, a in coordinates.items() if a[j]}, E)
                      for j in range(2))
        obstruction = bracket_pair(pieces[0], value)
        for j in range(1, weight):
            new = bracket_pair(pieces[j], pieces[weight-j])
            obstruction = tuple(P.badd(a, b, Q(1, 2)) for a, b in zip(obstruction, new))
        lifts = []
        for tensor in obstruction:
            remainder, lift = derivative.solve(P.sparse_column(tensor))
            assert not remainder
            lifts.append(lift)
        pieces[weight] = tuple(P.badd(tensor, V.combine(lift, E), -1)
                               for tensor, lift in zip(value, lifts))
    result = (zero, zero)
    for piece in pieces.values():
        result = tuple(P.badd(a, b) for a, b in zip(result, piece))
    return result


def evaluate_polynomial(polynomial, point):
    value = ZERO
    for exponents, coefficient in polynomial.to_dict().items():
        term = coefficient, Q(0)
        for i, power in enumerate(exponents):
            if power and point[i] == ZERO:
                term = ZERO
                break
            for _ in range(power):
                term = mul(term, point[i])
        value = add(value, term)
    return value


def small_linear_chart():
    """Reconstruct three original affine equations, without scratch input."""
    stage = C.reconstruct_stage()
    raw_rows = stage['raw_rows']
    source = json.loads(C.CERTIFICATE.read_text())
    linear_span = C.L.Span()
    for i, row in enumerate(raw_rows):
        linear_span.add({m: a for m, a in row.items() if len(m) == 2}, i)
    assert linear_span.selected == source['selected_48_rows']
    selected_indices = [1, 3, 30]
    indices = [linear_span.selected[i] for i in selected_indices]
    assert indices == [1, 3, 39]
    assert [[i, list(m)] for i, m in stage['raw_keys']] == source['raw_weight_three_keys']
    ctx = flint.fmpq_mpoly_ctx.get(tuple('x'+str(i) for i in range(22)))
    x, zero = ctx.gens(), ctx.constant(0)
    rows = [raw_rows[i] for i in indices]
    matrix = [[sum((a*x[m[0]] for m, a in row.items()
                    if len(m) == 2 and m[1] == 22+j), zero)
               for j in range(3)] for row in rows]
    constants = [sum((a*x[m[0]]*x[m[1]]*x[m[2]]
                      for m, a in row.items() if len(m) == 3), zero)
                 for row in rows]
    a, b, c = matrix
    delta = (a[0]*(b[1]*c[2]-b[2]*c[1])
             - a[1]*(b[0]*c[2]-b[2]*c[0])
             + a[2]*(b[0]*c[1]-b[1]*c[0]))
    adjugate = []
    for i in range(3):
        entries = []
        for j in range(3):
            rr = [k for k in range(3) if k != j]
            cc = [k for k in range(3) if k != i]
            entries.append((-1)**(i+j)*(
                matrix[rr[0]][cc[0]]*matrix[rr[1]][cc[1]]
                - matrix[rr[0]][cc[1]]*matrix[rr[1]][cc[0]]))
        adjugate.append(entries)
    assert all(sum((adjugate[i][k]*matrix[k][j] for k in range(3)), zero)
               == (delta if i == j else zero)
               for i in range(3) for j in range(3))
    assert all(sum((matrix[i][k]*adjugate[k][j] for k in range(3)), zero)
               == (delta if i == j else zero)
               for i in range(3) for j in range(3))
    numerators = [-sum((adjugate[i][j]*constants[j] for j in range(3)), zero)
                  for i in range(3)]
    assert {sum(e) for e in delta.to_dict()} == {3}
    assert all({sum(e) for e in p.to_dict()} == {3} for p in constants)
    assert all({sum(e) for e in p.to_dict()} == {5} for p in numerators)
    assert all(sum((matrix[i][j]*numerators[j] for j in range(3)), zero)
               + delta*constants[i] == zero for i in range(3))
    assert len(delta) == 74
    assert sum(len(p) for row in adjugate for p in row) == 206
    assert [len(p) for p in numerators] == [8803, 6485, 3129]
    def digest(polynomial):
        return sha256(str(polynomial).encode()).hexdigest()
    record = {
        'source_cubic_obstructions_sha256': sha256(C.CERTIFICATE.read_bytes()).hexdigest(),
        'raw_row_indices_0_based': indices,
        'raw_row_keys': [[stage['raw_keys'][i][0], list(stage['raw_keys'][i][1])]
                         for i in indices],
        'selected_48_row_indices_0_based': selected_indices,
        'matrix': [[str(p) for p in row] for row in matrix],
        'determinant': str(delta),
        'determinant_degree': 3,
        'determinant_terms': len(delta),
        'determinant_sha256': digest(delta),
        'adjugate_terms': [[len(p) for p in row] for row in adjugate],
        'c_terms': [len(p) for p in constants],
        'c_sha256': [digest(p) for p in constants],
        'y_numerator_degrees': [5, 5, 5],
        'y_numerator_terms': [len(p) for p in numerators],
        'y_numerator_sha256': [digest(p) for p in numerators],
        'both_nine_entry_adjugate_identities_checked_over_Q': True,
        'all_three_affine_identities_checked_over_Q': True,
        'open': 'determinant != 0; does not cover all x19 != 0',
        'elimination': 'y = -adj(matrix)*c/determinant',
        'weight_4_5_denominator_clearing_power': 2,
        'weight_4_5_cleared_degree_bounds': [10, 11],
        'all_high_weight_equations_must_still_be_substituted': True,
        'expanded_high_weight_eliminated_ideal_not_generated': True,
    }
    return record, (delta, numerators, matrix, constants)


def compute():
    started = time.monotonic()
    model, _, equations = M.reconstruct()
    assert model == json.loads(M.CERTIFICATE.read_text())
    E, weights, constants, derivative, N1, N2 = C.local_basis()
    _, _, _, lie = C.C.chart_model()
    chart_record, (delta, numerators, chart_matrix, chart_constants) = small_linear_chart()
    source = json.loads(SOURCE.read_text())
    assert [sample['component'] for sample in source['samples']] == ['C15_1L', 'C15_1V']
    records = []
    for sample in source['samples']:
        point = [mul(decode(a), (Q(4), Q(0))) for a in sample['x_coordinates']]
        point += [mul(decode(a), (Q(16), Q(0))) for a in sample['y_coordinates']]
        assert point[4] == ZERO and point[19] == ONE
        delta_value = evaluate_polynomial(delta, point[:22])
        assert delta_value == (Q(-192), Q(0))
        numerator_values = [evaluate_polynomial(p, point[:22]) for p in numerators]
        assert [mul(a, inv(delta_value)) for a in numerator_values] == point[22:]
        assert all(add(dot([evaluate_polynomial(p, point[:22]) for p in row], point[22:]),
                       evaluate_polynomial(c, point[:22])) == ZERO
                   for row, c in zip(chart_matrix, chart_constants))
        values, rows = evaluate_jacobian(equations, point)
        assert all(value == ZERO for value in values)
        reduced, pivots, selected = rref(rows)
        assert len(pivots) == 21
        assert max(selected) < 52  # All selected equations have weight at most three.
        minor = determinant([[rows[i][j] for j in pivots] for i in selected])
        assert minor != ZERO
        free = [j for j in range(25) if j not in pivots]
        kernel = []
        for j in free:
            vector = [ZERO]*25
            vector[j] = ONE
            for i, pivot in enumerate(pivots):
                vector[pivot] = neg(reduced[i][j])
            assert all(dot(row, vector) == ZERO for row in rows)
            kernel.append(vector)
        assert [[vector[j] for j in free] for vector in kernel] == [
            [ONE if i == j else ZERO for j in range(4)] for i in range(4)]
        assert any(vector[19] != ZERO for vector in kernel)
        chart_row = [ZERO]*25
        chart_row[19] = ONE
        assert len(rref(rows+[chart_row])[1]) == 22
        ranks = [len(rref(rows[:n])[1]) for n in (3, 52, 116, 127)]
        assert ranks == [3, 21, 21, 21]

        # Match the normal coordinates to the full tensor again, rather than
        # trusting a stored orbit label for an unrelated Poisson point.
        coordinates = {i: mul(decode(a), (Q(4)**weights[i], Q(0)))
                       for i, a in sample['normalized_all_Euler_coefficients']}
        tensor = tuple(V.combine({i: a[j] for i, a in coordinates.items() if a[j]}, E)
                       for j in range(2))
        rebuilt = reconstruct_point(point, E, weights, constants[0], derivative, N1, N2)
        assert all(not any(P.badd(a, b, -1)) for a, b in zip(tensor, rebuilt))
        assert all(not any(part) for part in bracket_pair(tensor, tensor))
        A, B = tensor
        jacobi = [column_pair(P.linearized(A, e), P.linearized(B, e)) for e in E]
        orbit = [column_pair(P.lie_derivative(z, A), P.lie_derivative(z, B)) for z in lie]
        intrinsic_rank = rank_pair_columns(jacobi)
        g_rank = rank_pair_columns(orbit)
        h_rank = rank_pair_columns(orbit+[column_pair(A, B)])
        assert (intrinsic_rank, g_rank, h_rank) == (111, 14, 15)

        constant_keys = [(i, P.Z) for i, (a, b) in enumerate(P.pairs) if b < 5]
        evaluation = [[column.get(k, ZERO) for column in orbit+[column_pair(A, B)]]
                      for k in constant_keys]
        assert len(rref(evaluation)[1]) == 8
        eval_rows = [0, 1, 3, 4, 5, 6, 7, 9]
        eval_columns = [0, 1, 2, 3, 4, 8, 9, 12]
        eval_minor = determinant([[evaluation[i][j] for j in eval_columns] for i in eval_rows])
        assert eval_minor != ZERO
        linear = [[row[j] for j in LINEAR_LIE_INDICES] for row in evaluation]
        assert len(rref(linear)[1]) == 7
        gamma = [2, 0, 0, -1, 2, 0, 0, -1, 0, 1]
        gamma_pairs = [(Q(a), Q(0)) for a in gamma]
        assert all(dot(gamma_pairs, [row[j] for row in evaluation]) == ZERO
                   for j in LINEAR_LIE_INDICES)
        translation = dot(gamma_pairs, [row[2] for row in evaluation])
        assert translation != ZERO

        record = {
            'component': sample['component'],
            'field_representation': 'a+b*rho, rho^2=7',
            'positive_coordinates_x19_1': list(map(encode, point)),
            'small_pivot_determinant_at_point': encode(delta_value),
            'small_pivot_numerator_values': list(map(encode, numerator_values)),
            'small_pivot_recovers_all_three_y_coordinates': True,
            'all_127_equations_vanish': True,
            'Jacobian_ranks_through_weights_2_3_4_5': ranks,
            'Jacobian_rank': 21,
            'Jacobian_minor_rows_0_based': selected,
            'Jacobian_minor_columns_0_based': pivots,
            'Jacobian_minor_determinant': encode(minor),
            'kernel_free_columns_0_based': free,
            'kernel_basis': [[encode(a) for a in vector] for vector in kernel],
            'all_127_rows_annihilate_all_four_kernel_vectors': True,
            'x19_differential_on_kernel_basis': [encode(vector[19]) for vector in kernel],
            'positive_fibre_tangent_dimension': 4,
            'x19_1_section_tangent_dimension': 3,
            'full_Euler_reconstruction_matches': True,
            'full_intrinsic_Jacobi_vanishes': True,
            'full_intrinsic_Jacobi_rank': intrinsic_rank,
            'full_intrinsic_tangent_dimension': 15,
            'G_orbit_dimension': g_rank,
            'H_orbit_dimension': h_rank,
            'constant_evaluation_rank': 8,
            'constant_evaluation_minor_rows_0_based': eval_rows,
            'constant_evaluation_minor_columns_0_based': eval_columns,
            'constant_evaluation_minor_determinant': encode(eval_minor),
            'linear_Lie_evaluation_rank': 7,
            'gamma_on_translation_Lie_2': encode(translation),
        }
        records.append(record)
        print('%s: positive tangent 4, x19=1 tangent 3; intrinsic tangent/H orbit 15/15; evaluation rank 8 (%.2fs)'
              % (sample['component'], time.monotonic()-started), flush=True)
    return {
        'version': 'v0.36', 'date': '2026-12-08',
        'source_positive_model_sha256': sha256(M.CERTIFICATE.read_bytes()).hexdigest(),
        'source_component_directions_sha256': sha256(SOURCE.read_bytes()).hexdigest(),
        'normal_coordinates': list(M.NAMES),
        'full_positive_equation_counts_by_weight': [3, 49, 64, 11],
        'all_ranks_exact_over_Q_or_Q_sqrt_7': True,
        'finite_field_or_floating_point_rank_not_used': True,
        'linear_Lie_indices': LINEAR_LIE_INDICES,
        'gamma_covector_on_constant_coefficients': [2, 0, 0, -1, 2, 0, 0, -1, 0, 1],
        'small_linear_chart': chart_record,
        'samples': records,
        'smoothness_and_unique_branch_use_manuscript_dimension_argument': True,
        'canonical_component_membership_uses_existing_exact_conjugations': True,
        'whole_x19_chart_decomposition_not_claimed': True,
        'full_relative_zero_weight_scheme_not_determined': True,
        'formal_proof_assistant_not_used': True,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate the compact certificate')
    args = parser.parse_args()
    certificate = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(certificate, ensure_ascii=False, indent=2)+'\n')
    else:
        assert certificate == json.loads(CERTIFICATE.read_text())
    print('PASS: full Q000 positive-fibre local checks at the L/V points.')


if __name__ == '__main__':
    main()
