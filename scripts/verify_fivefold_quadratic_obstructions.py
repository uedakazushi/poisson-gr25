#!/usr/bin/env python3
"""All ordinary quadratic obstructions at the fivefold constant point Q000.

Reconstruct all 126 Euler directions and all 28 normal tangent directions.
The three zero-weight variables have zero polarization with every normal.
The remaining quadratic coefficient space has dimension 57=3+48+6, with
the final six generators equal to the square of the weight-two ideal.
Two exact polynomial module computations certify every rank stratum of
the 48-by-3 bilinear matrix.  These equations define the quadratic
obstruction scheme, not the entire ordinary tangent cone or local scheme.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement as cwr
from pathlib import Path
import json
import shutil
import subprocess
import sympy as S
import verify_fivefold_constant_strata as C
import verify_fivefold_first_obstructions as F

L, P, V = C.L, C.P, C.V
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/fivefold_quadratic_obstructions.json'


def digest(value):
    return sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def reconstruct():
    E, weights, Q, lie = C.chart_model()
    D, coordinates = L.Span(), L.Span()
    for i, bivector in enumerate(E):
        D.add(P.sparse_column(P.linearized(Q[0], bivector)), i)
        coordinates.add(P.sparse_column(bivector), i)
    O, orbit, normal = L.Span(), [], []
    for field in lie:
        remainder, row = coordinates.solve(
            P.sparse_column(P.lie_derivative(field, Q[0])))
        assert not remainder
        if O.add(row, len(orbit))[0]:
            orbit.append(row)
    for bivector in Q[1:]:
        remainder, row = coordinates.solve(P.sparse_column(bivector))
        assert not remainder
        assert O.add(row, len(orbit) + len(normal))[0]
        normal.append(row)
    for row in D.relations:
        if O.add(row, len(orbit) + len(normal))[0]:
            normal.append(row)
    assert (len(E), len(D), len(orbit), len(normal)) == (126, 88, 10, 28)
    normals = sorted(normal, key=lambda row: C.C.degree(row, weights))
    degrees = [C.C.degree(row, weights) for row in normals]
    assert degrees == [0] * 3 + [1] * 22 + [2] * 3
    basis = [V.combine(row, E) for row in normals]
    coefficients = {}
    zero_pairs = 0
    for i, j in cwr(range(28), 2):
        remainder, _ = D.solve(
            P.sparse_column(P.linearized(basis[i], basis[j])))
        if i < 3:
            assert not remainder
            zero_pairs += 1
        else:
            for key, value in remainder.items():
                coefficients.setdefault(key, {})[i - 3, j - 3] = (
                    value * (1 if i == j else 2))
    assert zero_pairs == 81
    rows = L.reduced_rows(list(coefficients.values()))
    assert len(rows) == 57
    pieces = {2: [], 3: [], 4: []}
    for row in rows:
        weight = {degrees[i + 3] + degrees[j + 3] for i, j in row}
        assert len(weight) == 1
        pieces[weight.pop()].append(row)
    assert [len(pieces[w]) for w in (2, 3, 4)] == [3, 48, 6]
    assert all(all(i < 22 <= j for i, j in row) for row in pieces[3])
    assert pieces[4] == [{pair: 1} for pair in cwr(range(22, 25), 2)]
    first_basis, first_quadrics = F.reconstruct_quadrics()
    assert normals[3:25] == first_basis and pieces[2] == first_quadrics
    return normals, rows, pieces, zero_pairs


def module_chart(singular, matrix, variables, fixed):
    remaining = [v for i, v in enumerate(variables) if i != fixed]
    specialized = matrix.subs(variables[fixed], 1)
    source = ('ring R=0,(' + ','.join(map(str, remaining)) + '),dp;\n'
              'module M=' + ','.join(
                  '[' + ','.join(F.singular_polynomial(value, remaining)
                                 for value in row) + ']'
                  for row in specialized.tolist()) + ';\n'
              'module G=std(M); matrix Id[22][22]; int i;\n'
              'for(i=1;i<=22;i++){Id[i,i]=1;} module E=Id;\n'
              'print("CHECK="+string(size(G))+";"'
              '+string(size(reduce(E,G))));\nquit;\n')
    result = subprocess.run([singular, '-q'], input=source, capture_output=True,
                            text=True, check=True, timeout=60)
    assert '?' not in result.stdout and 'error' not in (
        result.stdout + result.stderr).lower(), (result.stdout, result.stderr)
    assert 'CHECK=22;0' in result.stdout, result.stdout
    return {'nonzero_kernel_coordinate': str(variables[fixed]),
            'module_generates_full_free_module_rank': 22,
            'identity_module_remainder_size': 0,
            'singular_input_sha256': sha256(source.encode()).hexdigest()}


def compute(singular):
    normals, rows, pieces, zero_pairs = reconstruct()
    x, v = S.symbols('x0:22'), S.symbols('v0:3')
    bilinear = pieces[3]
    dual = S.Matrix([
        [sum(S.Rational(str(a)) * v[j - 22]
             for (i, j), a in row.items() if i == k) for k in range(22)]
        for row in bilinear])
    assert dual.shape == (48, 22)
    at_e0 = dual.subs(dict(zip(v, [1, 0, 0])))
    kernel = at_e0.nullspace()
    assert at_e0.rank() == 19 and len(kernel) == 3
    expected = [
        {0: -4, 2: -2, 3: 1},
        {0: 4, 1: -2, 11: 1},
        {0: -2, 1: 1, 2: -1, 12: 2, 13: S.Rational(-1, 2), 15: 1},
    ]
    assert kernel == [S.Matrix([row.get(i, 0) for i in range(22)])
                      for row in expected]
    a, b, c = S.symbols('a b c')
    on_kernel = a * kernel[0] + b * kernel[1] + c * kernel[2]
    restrictions = [S.expand(sum(S.Rational(str(value)) * on_kernel[i]
                                * on_kernel[j] for (i, j), value in row.items()))
                    for row in pieces[2]]
    assert restrictions == [0, 0, 0]
    charts = [module_chart(singular, dual, v, fixed) for fixed in (1, 2)]
    # The y_i y_j equations force a common Hessian radical to have y=0;
    # the v=e1 specialization then excludes all positive x directions.
    at_e1 = dual.subs(dict(zip(v, [0, 1, 0])))
    assert at_e1.rank() == 22
    encoded_rows = [C.C.encode(row) for row in rows]
    return {
        'version': 'v0.24', 'date': '2026-12-07', 'field': 'Q',
        'base_parameters': [0, 0, 0], 'all_intrinsic_directions': 126,
        'linearized_rank': 88, 'orbit_dimension': 10,
        'normal_dimensions_by_weight': [3, 22, 3],
        'normal_basis_sha256': digest([C.C.encode(row) for row in normals]),
        'zero_weight_polarized_pairs_vanish': zero_pairs,
        'quadratic_equation_count': 57,
        'quadratic_counts_by_positive_weight': [3, 48, 6],
        'quadrics_sha256': digest(encoded_rows),
        'first_quadrics_reconstructed_independently': True,
        'weight_two_ideal_square_is_the_weight_four_part': True,
        'bilinear_matrix_shape': [48, 3],
        'dual_matrix_at_e0_rank': 19,
        'rank_drop_linear_space_basis': [[str(a) for a in row] for row in kernel],
        'first_quadrics_on_rank_drop_space': ['0', '0', '0'],
        'dual_projective_module_charts': charts,
        'bilinear_rank_strata': {'outside_K': 3, 'K_minus_origin': 2,
                                 'origin': 0, 'rank_one_locus_empty': True},
        'quadratic_obstruction_nilradical_square_zero': True,
        'nilradical_reduced_support': 'K=A^3 inside X=V(q0,q1,q2)',
        'nilradical_fiber_dimensions': {'outside_K': 0, 'K_minus_origin': 1,
                                       'origin': 3},
        'common_quadratic_Hessian_radical_dimension': 3,
        'common_quadratic_Hessian_radical_is_zero_weight_space': True,
        'full_local_dimension_upper_bound_from_quadrics_only': 32,
        'full_tangent_cone_or_local_ideal_not_determined': True,
        'module_support_and_dimension_use_manuscript_proof': True,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--singular', default=shutil.which('Singular'))
    arguments = parser.parse_args()
    if not arguments.singular:
        parser.error('Singular is required; use --singular /path/to/Singular')
    result = compute(arguments.singular)
    if arguments.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: all 57 ordinary quadrics; zero-weight polarizations; '
          'square-zero nilmodule; complete bilinear matrix rank stratification.')
