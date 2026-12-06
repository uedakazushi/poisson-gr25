#!/usr/bin/env python3
"""A new 25-dimensional rank-six component and the A3-left containment.

All calculations use rational arithmetic.  A rational three-parameter
family and its 22-dimensional group orbit give the lower bound 25.
The full Jacobi tangent has dimension 26.  Four normal coordinates have
zero quadratic and cubic Kuranishi terms and a nonzero fourth term d^4,
giving the local upper bound 25.  Generic multiplicity and uniqueness of
the component through the base point are NOT inferred from these facts.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import lcm
from pathlib import Path
import json

import polyvectors as P
from verify_bd_components import rational_kernel
from verify_borel_reduction import parameter_add, parameter_multiply, BWEIGHTS
from verify_mixed_high_weights import accumulate
from verify_pure_twenty import exact_rank_certificate

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_branch_a.json'
Q = {156: -24, 218: 8, 174: 24, 221: -16, 161: -8, 94: -8,
     220: -8, 250: 8, 255: 8}
NORMALS = [
    {213: 1},
    {220: 9, 217: -6, 161: 15, 94: 15, 218: -1, 219: 4},
    {253: 1, 165: 2, 98: 2, 178: -3, 212: -2},
    {228: 6, 175: -27, 186: -3, 90: -3, 111: 2, 11: 12,
     227: -9, 168: -9, 169: 9},
]
WEIGHTS = [-9, -4, 1, 6, 6]
U2 = {171: 1, 158: -1}
U4 = {199: 1, 8: 1, 176: -1}
U11 = {222: 1, 12: -1}
LINE_DIRECTION = {83: 1, 32: -1, 1: -2}
BEFORE_CONJUGATION = {158: -1, 171: 1, 32: -1, 45: 1, 1: -2,
                      69: 1, 83: 1, 12: -3, 222: 3}
G = [[-3, 9, 1, 1, 0], [-4, 4, 0, 0, 0], [0, 0, 0, 0, 1],
     [6, 12, 2, 0, 0], [8, 0, 0, 0, 0]]
G_INVERSE = [[0, 0, 0, 0, F(1, 8)], [0, F(1, 4), 0, 0, F(1, 8)],
             [0, F(-3, 2), 0, F(1, 2), F(-9, 8)],
             [1, F(-3, 4), 0, F(-1, 2), F(3, 8)], [0, 0, 1, 0, 0]]


def from_B(row):
    out = [{} for _ in P.pairs]
    for i, c in row.items():
        out = P.badd(out, P.B[int(i)], F(c))
    return out


def integer_vector(v):
    assert all(F(c).denominator == 1 for p in v for c in p.values())
    return [{m: int(c) for m, c in p.items()} for p in v]


def diagonal_vector(weights):
    out = [{} for _ in range(6)]
    for i, c in enumerate(weights):
        out = [P.add(a, b, c) for a, b in zip(out, P.vf(i, i))]
    return out


def matrix_product(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(5))
             for j in range(5)] for i in range(5)]


def conjugate_B(row, left, right):
    assert matrix_product(left, right) == [
        [int(i == j) for j in range(5)] for i in range(5)]
    vectors = []
    for a, b in P.labels:
        matrix = [[0]*5 for _ in range(5)]
        matrix[a][b] = 1
        if a == b:
            matrix[4][4] = -1
        matrix = matrix_product(matrix_product(left, matrix), right)
        vector = [{} for _ in range(6)]
        for i in range(5):
            for j in range(5):
                if matrix[i][j]:
                    vector = [P.add(x, y, matrix[i][j])
                              for x, y in zip(vector, P.vf(i, j))]
        vectors.append(vector)
    out = [{} for _ in P.pairs]
    for i, c in row.items():
        a, b = P.gpairs[i]
        out = P.badd(out, P.wedge(vectors[a], vectors[b]), c)
    return out


def family_coefficients():
    """Coefficients of 60 A K F(a,t,c); A=24-t, K=96-4t+3c^2."""
    A = {(): F(24), (1,): F(-1)}
    K = {(): F(96), (1,): F(-4), (2, 2): F(3)}
    D = {m: 60*c for m, c in parameter_multiply(A, K).items()}
    terms = {}

    def add(row, polynomial):
        v = from_B(row)
        for m, c in polynomial.items():
            terms[m] = P.badd(terms.get(m, [{} for _ in P.pairs]), v, c)

    def times(f, g):
        return parameter_multiply(f, g)

    add(Q, D)
    add(NORMALS[0], times({(0,): F(1)}, D))
    add(NORMALS[1], times({(1,): F(1, 15), (2, 2): F(-1, 15)}, D))
    add(NORMALS[2], times({(2,): F(1)}, D))
    add({94: 1, 161: 1}, times({(2, 2): F(1)}, D))
    add({156: 1}, times({(2, 2): F(-1080)}, K))
    add({178: 1}, times({(1, 2): F(-180)}, K))
    add({212: 1}, times({(1, 2): F(1, 4)}, D))
    add({217: -3, 218: 1, 219: 5}, times({(2, 2): F(1, 12)}, D))
    add({225: 1, 233: -1}, times({(1, 2): F(480)}, A))
    return {m: integer_vector(v) for m, v in terms.items() if any(v)}


def family_value(a, t, c):
    A, K = 24-t, 96-4*t+3*c*c
    assert A and K
    q = from_B(Q)
    for row, coefficient in zip(NORMALS[:3], [a, F(t-c*c, 15), c]):
        q = P.badd(q, from_B(row), coefficient)
    correction = {94: c*c, 161: c*c, 156: F(-18*c*c, A),
                  178: F(-3*t*c, A), 212: F(t*c, 4),
                  217: F(-c*c, 4), 218: F(c*c, 12), 219: F(5*c*c, 12),
                  225: F(8*c*t, K), 233: F(-8*c*t, K)}
    q = P.badd(q, from_B(correction))
    denominator = lcm(*(F(x).denominator for p in q for x in p.values()))
    return integer_vector(P.badd([{} for _ in P.pairs], q, denominator)), denominator


def image_solver(q):
    weights = [sum(a*b for a, b in zip(w, WEIGHTS)) for w in BWEIGHTS]
    order = sorted(range(276), key=lambda i: (-weights[i], i))
    columns = [P.sparse_column(P.linearized(q, P.B[i])) for i in order]
    rank, selected, _ = P.rank_columns(columns, keep_certificate=True)
    assert rank == 226
    indices = [order[i] for i in selected]
    pivots = {}
    for i in indices:
        v = {r: F(c) for r, c in P.sparse_column(P.linearized(q, P.B[i])).items()}
        lift = {i: F(1)}
        while v:
            r = min(v)
            if r not in pivots:
                a = v[r]
                pivots[r] = ({s: c/a for s, c in v.items()},
                             {j: c/a for j, c in lift.items()})
                break
            a = v[r]
            old, old_lift = pivots[r]
            accumulate(v, old, -a)
            accumulate(lift, old_lift, -a)
        assert v

    def solve(rhs):
        v = {r: F(c) for r, c in rhs.items()}
        lift = {}
        for r, (old, old_lift) in sorted(pivots.items()):
            a = v.get(r, 0)
            if a:
                accumulate(v, old, -a)
                accumulate(lift, old_lift, a)
        return v, lift

    return indices, solve


def kuranishi(q, normals):
    indices, solve = image_solver(q)
    orbit = [P.lie_derivative(v, q) for v in P.vectors]
    ambient = exact_rank_certificate([P.sparse_column(v)
                                     for v in orbit+normals+[P.B[i] for i in indices]])
    assert ambient['rank_Q'] == 252
    terms = {(): q, **{(i,): n for i, n in enumerate(normals)}}
    stages, residual4 = [], {}
    for degree in [2, 3, 4]:
        rhs = {}
        old = [(m, v) for m, v in terms.items() if m]
        for i, (m, a) in enumerate(old):
            for n, b in old[i:]:
                if len(m)+len(n) != degree:
                    continue
                monomial = tuple(sorted(m+n))
                column = P.sparse_column(P.linearized(a, b))
                accumulate(rhs.setdefault(monomial, {}), column,
                           F(1, 2) if m == n else F(1))
        residuals, corrections = {}, {}
        for m, column in rhs.items():
            residual, lift = solve(column)
            if residual:
                residuals[m] = residual
            if lift:
                corrections[m] = {i: -c for i, c in lift.items()}
        stages.append({'degree': degree, 'correction_monomials': len(corrections),
                       'obstruction_monomials': len(residuals)})
        if degree < 4:
            assert not residuals
            terms.update({m: from_B(row) for m, row in corrections.items()})
        else:
            assert set(residuals) == {(3, 3, 3, 3)}
            residual4 = residuals[(3, 3, 3, 3)]
    chosen = (8, (0, 1, 0, 0, 1, 0))
    assert residual4[chosen] == F(16875, 32)
    return {'ambient_direct_sum': ambient, 'image_B_indices': indices,
            'stages': stages,
            'fourth_obstruction_monomial': [3, 3, 3, 3],
            'fourth_obstruction': [[i, list(m), str(c)]
                                   for (i, m), c in sorted(residual4.items())],
            'chosen_nonzero_coefficient': '16875/32',
            'normal_local_dimension_upper_bound': 3}


def containment(q):
    base = from_B({45: 1, 69: 1})
    q_a = P.badd(P.badd(P.badd(base, from_B(U2)), from_B(U4), 2), from_B(U11), 3)
    v = [P.add(a, b, F(2, 3))
         for a, b in zip([P.add({}, p, F(4, 3)) for p in P.vf(0, 1)], P.vf(2, 3))]
    conjugated, term = q_a, q_a
    for k in range(1, 5):
        term = P.badd([{} for _ in P.pairs], P.lie_derivative(v, term), F(-1, k))
        conjugated = P.badd(conjugated, term)
    assert not any(term)
    expected = P.badd(P.badd(base, from_B(U2)), from_B(U11), 3)
    assert not any(P.badd(conjugated, expected, -1))
    line = from_B(LINE_DIRECTION)
    assert all(not any(P.linearized(x, y))
               for x, y in combinations_with_replacement([conjugated, line], 2))
    assert not any(P.badd(P.badd(conjugated, line), from_B(BEFORE_CONJUGATION), -1))
    assert not any(P.badd(conjugate_B(BEFORE_CONJUGATION, G_INVERSE, G), q, -1))
    h = diagonal_vector([3, -3, 4, 1, -5])
    assert not any(P.badd(P.lie_derivative(h, conjugated), conjugated, 10))
    assert not any(P.badd(P.lie_derivative(h, line), line, 8))
    torus = [[-1, -1, 2, 0, 0], [0, -1, 0, 1, 0], [-1, 0, 0, 0, 1]]
    characters = [[-2, -1, -3, 1], [5, 0, 0, 1], [3, 2, -1, 1], [1, 3, -1, 1]]
    for vector, row in zip([base, from_B(U2), from_B(U4), from_B(U11)], characters):
        for weights, c in zip(torus, row[:3]):
            assert not any(P.badd(P.lie_derivative(diagonal_vector(weights), vector), vector, c))
    assert rational_kernel([{i: row[i] for i in range(4)} for row in characters])[0] == 4
    return {'sample_A3a_coordinates': [1, 2, 3],
            'unipotent_exponential': 'exp(4 E12/3 + 2 E34/3)',
            'line_cocharacter_weights': [3, -3, 4, 1, -5],
            'line_bivector_weights': [10, 8],
            'conjugating_matrix_G': G,
            'torus_cocharacters': torus, 'characters_with_scale': characters,
            'character_matrix_rank': 4, 'A3a_entirely_contained': True}


def compute():
    q, normals = integer_vector(from_B(Q)), [integer_vector(from_B(row)) for row in NORMALS]
    assert not any(P.linearized(q, q))
    assert all(not any(P.linearized(q, n)) for n in normals)
    h = diagonal_vector(WEIGHTS)
    assert not any(P.badd(P.lie_derivative(h, q), q, 15))
    for n, degree in zip(normals, [-15, 0, 0, 5]):
        assert not any(P.badd(P.lie_derivative(h, n), n, 15-degree))
    orbit = [P.lie_derivative(v, q) for v in P.vectors]
    ranks = {}
    for name, columns in [
        ('Jacobi', [P.sparse_column(P.linearized(q, b)) for b in P.B]),
        ('G_orbit', [P.sparse_column(v) for v in orbit]),
        ('H_orbit', [P.sparse_column(v) for v in orbit+[q]]),
        ('orbit_plus_family', [P.sparse_column(v) for v in orbit+normals[:3]]),
        ('full_tangent', [P.sparse_column(v) for v in orbit+normals]),
    ]:
        ranks[name] = exact_rank_certificate(columns)
    assert [ranks[n]['rank_Q'] for n in ranks] == [226, 22, 22, 25, 26]
    terms = family_coefficients()
    jacobi = {}
    items = sorted(terms.items())
    for i, (m, a) in enumerate(items):
        for n, b in items[i:]:
            monomial = tuple(sorted(m+n))
            column = P.sparse_column(P.linearized(a, b))
            accumulate(jacobi.setdefault(monomial, {}), column, 1 if m == n else 2)
    assert not any(jacobi.values())
    for v in [P.vf(3, 0), P.vf(4, 0)]:
        assert all(not any(P.lie_derivative(v, coefficient)) for coefficient in terms.values())
    point = [1, 2, 3, 5, 7, 11]
    pfaffian = P.evaluate(P.bivector_pfaffian(q), point)
    assert pfaffian != 0
    sample, denominator = family_value(1, 2, 3)
    assert not any(P.linearized(sample, sample))
    sample_orbit = [P.sparse_column(P.lie_derivative(v, sample)) for v in P.vectors]
    sample_G = exact_rank_certificate(sample_orbit)
    sample_H = exact_rank_certificate(sample_orbit+[P.sparse_column(sample)])
    assert sample_G['rank_Q'] == 22 and sample_H['rank_Q'] == 23
    result = {
        'schema_version': 1, 'field': 'Q', 'component_name': 'C_25,6',
        'base_B_coefficients': Q, 'normal_B_coefficients': NORMALS,
        'normal_weights': [-15, 0, 0, 5], 'base_ranks': ranks,
        'cleared_family_multiplier': '60*(24-t)*(96-4*t+3*c^2)',
        'polynomial_family_coefficient_count': len(terms),
        'full_family_Jacobi_identity': True,
        'common_stabilizer_matrices_one_based': ['E41', 'E51'],
        'base_rank_six_witness': {'point': point, 'pfaffian': pfaffian},
        'sample': {'parameters_a_t_c': [1, 2, 3], 'integer_multiplier': denominator,
                   'G_orbit': sample_G, 'H_orbit': sample_H},
        'kuranishi': kuranishi(q, normals), 'A3a_containment': containment(q),
        'component_dimension': 25, 'generic_Poisson_rank': 6,
        'generic_G_orbit_dimension': 22,
        'generic_stabilizer_identity_component': 'Ga^2',
        'generic_affine_quotient_dimension': 3,
        'generic_projective_quotient_dimension': 2,
        'unique_component_through_base_claimed': False,
        'generic_scheme_multiplicity_determined': False,
        'full_mixed_exhaustion_claimed': False,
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
    print('PASS: C_25,6; rank six; generic Ga^2; full A3a containment; '
          'three-parameter family and nonzero fourth Kuranishi obstruction')
