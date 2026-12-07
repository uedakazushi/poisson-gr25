#!/usr/bin/env python3
"""Full four-normal completion at a crossing of the two kernel components.

All 126 Euler directions are reconstructed over Q.  The H orbit has dimension
15; its stabilizer grades the four normal directions by 1,2,2,2.  Equivariant
elimination of all 107 image directions is finite.  The resulting entire
four-variable ideal is a reduced squarefree monomial ideal after a weighted
polynomial change of coordinates.  The two sixteen-dimensional branches give different global components by
exterior flattening rank, raising the certified lower bound to six.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from flint import fmpq_mat
from pathlib import Path
import json
import shutil
import sympy as S
import verify_fivefold_radical_direction as R

F, L, P, V = R.F, R.L, R.P, R.V
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'fivefold_kernel_boundary.json'
POINT = {1: '-1/8', 7: '-3/16', 10: '1/4', 11: '3/4', 13: '1/8',
         14: '-5/4', 15: '1/4', 19: '1/4', 22: '-1/2', 23: '-1/8',
         25: '1', 27: '1/4', 28: '1/4', 32: '2', 41: '-1/4',
         42: '-1/2', 45: '-1/4', 47: '1/2', 48: '3', 51: '1/2',
         52: '1/4', 53: '1', 61: '1/2', 64: '-1/2', 77: '1/4',
         82: '1/2', 83: '-2', 86: '1/2', 95: '-1/2', 97: '2',
         99: '-1/2', 101: '1', 102: '1', 105: '1', 106: '1', 125: '1'}


def encode(row):
    return R.W.C.C.encode(row)


def flattening(row):
    """Contraction Λ²(V*) -> Λ²V for the Euler tensor in Λ⁴V, dim V=9."""
    fours = list(combinations(range(9), 4))
    pairs = list(combinations(range(9), 2))
    tensor = {fours[i]: coefficient for i, coefficient in row.items()}
    matrix = []
    for left in pairs:
        line = []
        for right in pairs:
            if set(left) & set(right):
                line.append(F(0))
            else:
                sign = (-1)**sum(i > j for i in left for j in right)
                line.append(sign*tensor.get(tuple(sorted(left+right)), F(0)))
        matrix.append(line)
    assert matrix == list(map(list, zip(*matrix)))
    columns = [{i: a for i, a in enumerate(column) if a} for column in zip(*matrix)]
    exact_rank = L.rank(columns)
    sympy_matrix = S.Matrix([[S.Rational(str(a)) for a in line] for line in matrix])
    _, pivots = sympy_matrix.rref()
    assert len(pivots) == exact_rank
    determinant = fmpq_mat([[matrix[i][j] for j in pivots] for i in pivots]).det()
    assert determinant
    return {'rank': exact_rank, 'principal_minor_indices': list(pivots),
            'principal_minor_determinant': str(determinant)}


def compute(singular):
    E, weights, Q, lie = R.W.C.chart_model()
    qrow = {i: F(c) for i, c in POINT.items()}
    q = V.combine(qrow, E)
    assert not any(P.linearized(q, q))
    euler_span = L.Span()
    for i, e in enumerate(E):
        euler_span.add(P.sparse_column(e), i)

    def coordinates(polyvector):
        remainder, row = euler_span.solve(P.sparse_column(polyvector))
        assert not remainder
        return row

    derivative, orbit = L.Span(), L.Span()
    for i, e in enumerate(E):
        derivative.add(P.sparse_column(P.linearized(q, e)), i)
    orbit_rows = []
    for i, field in enumerate(lie):
        row = coordinates(P.lie_derivative(field, q))
        orbit.add(row, i)
        orbit_rows.append(row)
    G_orbit = len(orbit)
    orbit.add(qrow, 15)
    assert (len(derivative), G_orbit, len(orbit)) == (107, 15, 15)
    assert len(orbit.relations) == 1
    stabilizer = orbit.relations[0]
    assert stabilizer.get(15) == 1
    combined, initial_normals = L.Span(), []
    for i, row in enumerate(orbit_rows+[qrow]):
        combined.add(row, i)
    for row in derivative.relations:
        if combined.add(row, 16+len(initial_normals))[0]:
            initial_normals.append(row)
    assert len(initial_normals) == 4
    field = [{} for _ in range(6)]
    for i, coefficient in stabilizer.items():
        if i < 15:
            field = [P.add(a, b, coefficient) for a, b in zip(field, lie[i])]
    A = [coordinates(P.badd(P.lie_derivative(field, e), e)) for e in E]

    def action(row):
        result = {}
        for i, coefficient in row.items():
            L.accumulate(result, A[i], coefficient)
        return result

    matrices = V.POSITIVE_ROOTS+[
        {(j, i): a for (i, j), a in matrix.items()} for matrix in V.POSITIVE_ROOTS]
    matrices += [{(2, j): 1} for j in [0, 1, 3, 4]]
    matrices += [{(i, i): a for i, a in enumerate(row)} for row in V.DIAGONALS]
    M = S.zeros(5)
    for i, coefficient in stabilizer.items():
        if i < 15:
            for (j, k), a in matrices[i].items():
                M[j, k] += S.Rational(str(coefficient))*a
    assert M**3 == M and M.eigenvals() == {-1: 1, 0: 3, 1: 1}
    involution = S.eye(5)-2*M**2
    assert involution**2 == S.eye(5) and involution != S.eye(5)
    alternating = S.zeros(5)
    for i, j in [(0, 3), (1, 4)]:
        alternating[i, j], alternating[j, i] = 1, -1
    assert M.T*alternating+alternating*M == S.zeros(5)
    assert involution.T*alternating*involution == alternating

    roots = [-2, -1, 0, 1, 2, 3, 4]

    def project(row, eigenvalue):
        result = dict(row)
        for other in roots:
            if other == eigenvalue:
                continue
            value = action(result)
            L.accumulate(value, result, -other)
            result = {i: a/F(eigenvalue-other) for i, a in value.items()}
        return result

    eigen_span, eigen_rows, eigen_weights = L.Span(), [], []
    for eigenvalue in roots:
        for i in range(126):
            row = project({i: F(1)}, eigenvalue)
            if row and eigen_span.add(row, len(eigen_rows))[0]:
                assert action(row) == {
                    j: eigenvalue*a for j, a in row.items() if eigenvalue*a}
                eigen_rows.append(row)
                eigen_weights.append(eigenvalue)
    assert len(eigen_rows) == 126
    assert Counter(eigen_weights) == {-2: 3, -1: 12, 0: 30,
                                      1: 36, 2: 30, 3: 12, 4: 3}
    eigen_basis = [V.combine(row, E) for row in eigen_rows]
    images = {weight: L.Span() for weight in range(-2, 9)}
    for i, e in enumerate(eigen_basis):
        images[eigen_weights[i]].add(P.sparse_column(P.linearized(q, e)), i)
    assert sum(len(v) for v in images.values()) == 107
    normals = [project(initial_normals[1], 1)]+[
        project(initial_normals[i], 2) for i in (0, 2, 3)]
    full = L.Span()
    for i, row in enumerate(orbit_rows+[qrow]):
        full.add(row, i)
    for i, row in enumerate(normals):
        assert full.add(row, 16+i)[0]
        assert not any(P.linearized(q, V.combine(row, E)))
    normal_projection = full
    # Preserve the orbit+normal solver before checking the full complement.
    full_check = L.Span()
    for row in orbit_rows+[qrow]+normals:
        full_check.add(row, len(full_check))
    for image in images.values():
        for i in image.selected:
            assert full_check.add(eigen_rows[i], len(full_check))[0]
    assert len(full_check) == 126

    pieces = {0: {(): q}, 1: {(0,): V.combine(normals[0], E)}}
    rows = {}
    for weight in range(2, 5):
        source = R.source_at_weight(pieces, weight)
        rows[weight], lifts = R.residual_and_lift(images[weight], source)
        pieces[weight] = ({(i,): V.combine(normals[i], E)
                           for i in range(1, 4)} if weight == 2 else {})
        for monomial, row in lifts.items():
            assert all(eigen_weights[i] == weight for i in row)
            R.add_parameter_polyvectors(pieces[weight], {
                monomial: V.combine(row, eigen_basis)}, -1)
        actual = dict(source)
        R.add_parameter_polyvectors(actual, R.parameter_bracket(
            {(): q}, pieces[weight]))
        actual_rows, actual_lifts = R.residual_and_lift(images[weight], actual)
        assert not actual_lifts and actual_rows == rows[weight]
    for weight in range(5, 9):
        rows[weight], lifts = R.residual_and_lift(
            images[weight], R.source_at_weight(pieces, weight))
        assert not lifts
    # On the actual Z-axis all nonzero terms have even H weights, so the
    # cocharacter at -1 fixes the tensor in H, and its G part sends it to -pi.
    Z_axis_rows = {}
    for weight, parts in pieces.items():
        for monomial, value in parts.items():
            if 0 in monomial or 1 in monomial:
                continue
            coefficient = F(11)**monomial.count(3)
            row = coordinates(value)
            assert weight % 2 == 0
            assert action(row) == {i: weight*a for i, a in row.items() if weight*a}
            L.accumulate(Z_axis_rows.setdefault(len(monomial), {}), row, coefficient)
    Z_axis_rows = {degree: row for degree, row in Z_axis_rows.items() if row}

    x, y, z, w = variables = S.symbols('x y z w')
    by_weight = {}
    for weight, coefficients in rows.items():
        reduced = L.reduced_rows(list(coefficients.values()))
        assert all(sum([1, 2, 2, 2][i] for i in m) == weight
                   for row in reduced for m in row)
        by_weight[weight] = [S.expand(sum(
            S.Rational(str(a))*S.prod(variables[i] for i in m)
            for m, a in row.items())) for row in reduced]
    assert [len(by_weight[s]) for s in range(2, 9)] == [0, 3, 4, 5, 3, 0, 0]
    actual = [p for ps in by_weight.values() for p in ps]
    assert list(S.groebner(actual, *variables)) == list(S.groebner(
        by_weight[3]+by_weight[4], *variables))
    X, Y, Z, T = new_variables = S.symbols('X Y Z T')
    substitution = {x: X, y: Y-280*X**2,
                    z: Z+S.Rational(56, 5)*X**2,
                    w: T+11*Z+S.Rational(2768, 11)*X**2}
    changed = [S.expand(p.subs(substitution, simultaneous=True)) for p in actual]
    expected = [X*Y, X*Z, X*T, Y*Z, Z*T]
    assert list(S.groebner(changed, *new_variables)) == expected
    R.exact_ideal_check(singular, changed, expected, new_variables)
    # Squarefree monomial intersection: two-dimensional plane, X and Z axes.
    prime_generators = [[X, Z], [Y, Z, T], [X, Y, T]]
    monomial = lambda p: S.Poly(p, *new_variables).monoms()[0]
    exponents = {monomial(p) for p in prime_generators[0]}
    for generators in prime_generators[1:]:
        exponents = {tuple(max(a, b) for a, b in zip(u, monomial(p)))
                     for u in exponents for p in generators}
        exponents = {u for u in exponents if not any(
            v != u and all(a <= b for a, b in zip(v, u)) for v in exponents)}
    assert exponents == {monomial(p) for p in expected}

    samples = []
    for name, values in [
            ('plane', [F(0), F(1), F(0), F(1)]),
            ('Z_axis', [F(0), F(0), F(1), F(11)]),
            ('X_axis', [F(1), F(-280), F(56, 5), F(2768, 11)])]:
        sample = [{} for _ in P.pairs]
        for parts in pieces.values():
            for monomial, value in parts.items():
                sample = P.badd(sample, value, R.scalar_monomial(monomial, values))
        assert not any(P.linearized(sample, sample))
        tangent = 126-L.rank([P.sparse_column(P.linearized(sample, e)) for e in E])
        orbit_columns = [P.sparse_column(P.lie_derivative(v, sample)) for v in lie]
        G = L.rank(orbit_columns)
        H = L.rank(orbit_columns+[P.sparse_column(sample)])
        assert (tangent, G, H) == (17 if name == 'plane' else 16, 15, 16)
        rank_at_origin = L.rank([
            {i: coefficient for i in range(5)
             if (coefficient := P.entry(sample, i, j).get(P.Z, F(0)))}
            for j in range(5)])
        assert rank_at_origin == 4
        samples.append({'name': name, 'old_normal_values': list(map(str, values)),
                        'Euler_coordinates': encode(coordinates(sample)),
                        'full_Jacobi_zero': True,
                        'Poisson_rank_at_chart_origin': rank_at_origin,
                        'full_tangent_dimension': tangent,
                        'G_orbit_dimension': G, 'H_orbit_dimension': H,
                        'Euler_exterior_flattening': flattening(coordinates(sample))})

    # Locate the pre-existing families in the full local branches.  These
    # explicit polynomial families are input assets from the previous verifier.
    prior = json.loads((ROOT/'certificates'/'fivefold_radical_direction.json').read_text())
    family_projections = []
    point = [F(-1, 2), F(0), F(1)]
    for branch in prior['full_kernel_restriction_and_new_components']['families_and_full_components']:
        value, derivative_row = {}, {}
        for m, entries in branch['family_Euler_coefficients_by_parameter_monomial']:
            row = {i: F(c) for i, c in entries}
            L.accumulate(value, row, R.scalar_monomial(m, point))
            scalar = sum((R.scalar_monomial(m[:i]+m[i+1:], point)/2
                          for i, k in enumerate(m) if k == 0), F(0))
            L.accumulate(derivative_row, row, scalar)
        assert value == qrow
        remainder, expression = normal_projection.solve(derivative_row)
        assert not remainder
        family_projections.append([str(expression.get(16+i, F(0))) for i in range(4)])
    assert family_projections == [['0', '-1/2', '0', '0'], ['-1/32', '0', '0', '0']]
    old_sample = prior['full_kernel_restriction_and_new_components']['families_and_full_components'][1]['samples'][0]
    old_flat = flattening({i: F(c) for i, c in old_sample['Euler_coordinates']})
    assert old_flat['rank'] == 32
    assert [sample['Euler_exterior_flattening']['rank'] for sample in samples] == [22, 28, 32]
    assert samples[1]['Euler_exterior_flattening']['principal_minor_determinant'] == '625/1073741824'

    return {
        'version': 'v0.25', 'date': '2026-12-07', 'field': 'Q',
        'point_r_s_c': [0, 1, 1], 'point_a_b_c': ['-1/2', '0', '1'],
        'point_Euler_coordinates': encode(qrow),
        'full_intrinsic_directions': 126, 'Jacobi_image_dimension': 107,
        'full_tangent_dimension': 19, 'G_orbit_dimension': 15, 'H_orbit_dimension': 15,
        'H_Lie_stabilizer_coordinates': encode(stabilizer),
        'H_stabilizer_five_by_five_generator': [[str(a) for a in row] for row in M.tolist()],
        'generator_cube_equals_generator': True,
        'G_sign_involution_matrix': [[str(a) for a in row] for row in involution.tolist()],
        'G_sign_involution_preserves_defining_alternating_form': True,
        'Z_axis_polynomial_Euler_coefficients': [[degree, encode(row)] for degree, row in sorted(Z_axis_rows.items())],
        'Z_axis_even_H_weights_and_G_sign_isomorphism_checked': True,
        'full_finite_stabilizer_not_determined': True,
        'ambient_eigenweight_multiplicities': dict(sorted(Counter(eigen_weights).items())),
        'normal_weights': [1, 2, 2, 2],
        'normal_Euler_coordinates': [encode(row) for row in normals],
        'full_direct_sum_verified': True,
        'image_weight_multiplicities': {i: len(v) for i, v in images.items() if len(v)},
        'full_polynomial_lift_Euler_coefficients': [
            [weight, list(m), encode(coordinates(p))]
            for weight, ps in pieces.items() for m, p in sorted(ps.items())],
        'residual_ranks_by_weight': {i: len(ps) for i, ps in by_weight.items()},
        'independent_residual_polynomials': {i: list(map(str, ps)) for i, ps in by_weight.items()},
        'all_weights_checked_through': 8,
        'ideal_generated_in_weights_three_four': True,
        'change_of_coordinates': {'X': 'x', 'Y': 'y+280*x^2',
                                 'Z': 'z-(56/5)*x^2',
                                 'T': 'w-11*z-(7064/55)*x^2'},
        'full_ideal_after_change': list(map(str, expected)),
        'ideal_equality_checked_in_SymPy_and_Singular': True,
        'minimal_primes': [list(map(str, ps)) for ps in prime_generators],
        'full_completion_reduced': True,
        'formal_branch_dimensions_with_orbit': [17, 16, 16],
        'pairwise_formal_intersections': 'smooth H orbit of dimension 15',
        'original_family_r_derivatives_in_old_normal_coordinates': family_projections,
        'original_P17_branch': 'plane X=Z=0',
        'original_P16_meets_branch': 'X axis Y=Z=T=0',
        'existing_P16_open_orbit_exterior_flattening': old_flat,
        'new_Z_axis_open_orbit_flattening_rank': 28,
        'two_sixteen_dimensional_global_components_separated_by_flattening': True,
        'exact_global_components_through_this_point': 3,
        'certified_fivefold_component_dimensions': [21, 17, 16, 16, 16, 16],
        'global_exhaustiveness_not_claimed': True,
        'samples': samples,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--singular', default=shutil.which('Singular'))
    args = parser.parse_args()
    if not args.singular:
        parser.error('Singular is required; pass --singular /path/to/Singular')
    result = compute(args.singular)
    # Normalize JSON dictionary keys for comparison.
    result = json.loads(json.dumps(result))
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: full reduced four-normal completion; three distinct full components 17/16/16; flattening rank28 separates new sixth component.')
