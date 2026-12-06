#!/usr/bin/env python3
"""Complete the full local rings at the two standard half-boundary points.

All seven normal directions and all 224 Jacobi-image directions are kept.
The weights 0^6+1 and the constant nonzero image minor along the positive
line permit a-adic elimination over Q[z].  Through total degree three,
the coefficient ideal of z contains one linear equation and an independent
square.  The known full double rings at s1/s2 then determine every order:
C[[v1,...,v25,u,d,z]]/(u*z,d^2*z).  The formal argument is in the manuscript;
the conclusion is not inferred from a Taylor truncation alone.

Requires python-flint and the existing exact chart routines.  No Singular,
saved Taylor arrays, or exploratory files are used.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

from flint import fmpq
import polyvectors as P
import verify_mixed_pj_seventh_local as L
import verify_mixed_pj_half_standard as C
import verify_mixed_pj_half_boundary as B
from verify_mixed_branch_a import conjugate_B
from verify_borel_reduction import BWEIGHTS, GWEIGHTS

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'sixfold_boundary_completion.json'


def rational_vector(vector):
    return [{m: fmpq(c.numerator, c.denominator)
             if isinstance(c, Fraction) else fmpq(c) for m, c in p.items()}
            for p in vector]


def from_B(row):
    result = [{} for _ in P.pairs]
    for i, c in row.items():
        result = P.badd(result, P.B[i], c)
    return result


def chart_weight(row, exterior_degree):
    component, monomial = row
    indices = (P.pairs if exterior_degree == 2 else P.triples)[component]
    return monomial[4] + monomial[5] - sum(i >= 4 for i in indices)


def has_weight(column, weight, exterior_degree):
    return all(chart_weight(row, exterior_degree) == weight for row in column)


def truncated_ideal_basis(rows, variables, order):
    """Include all polynomial multiples, retaining the given finite order."""
    pivots = {}

    def add(row):
        vector = {m: c for m, c in row.items() if c and len(m) <= order}
        while vector:
            monomial = min(vector, key=lambda m: (len(m), m))
            coefficient = vector[monomial]
            if monomial not in pivots:
                pivots[monomial] = {m: c / coefficient for m, c in vector.items()}
                return pivots[monomial]
            L.accumulate(vector, pivots[monomial], -coefficient)
        return None

    for row in rows:
        add(row)
    queue = list(pivots.values())
    cursor = 0
    while cursor < len(queue):
        row = queue[cursor]
        cursor += 1
        if min(map(len, row)) >= order:
            continue
        for i in range(variables):
            multiple = {tuple(sorted(m + (i,))): c
                        for m, c in row.items() if len(m) < order}
            added = add(multiple)
            if added is not None:
                queue.append(added)
    return pivots


def encode(row):
    return [[list(m), str(c)] for m, c in sorted(row.items(),
                                               key=lambda item: (len(item[0]), item[0]))]


def compute_case(name):
    witness = C.ADDITIONAL_WITNESSES[name]
    g = witness['G']
    inverse = C.inverse(g)
    q = rational_vector(conjugate_B(witness['sample_B'], g, inverse))
    positive = rational_vector(conjugate_B(B.DIRECTIONS[name], g, inverse))
    assert has_weight(P.sparse_column(q), 0, 2)
    assert has_weight(P.sparse_column(positive), 1, 2)
    assert all(not any(P.linearized(a, b)) for a, b in
               ((q, q), (q, positive), (positive, positive)))

    image = L.Span()
    for i, v in enumerate(P.B):
        image.add(P.sparse_column(P.linearized(q, v)), i)
    assert len(image) == 224
    orbit = [P.lie_derivative(v, q) for v in P.vectors] + [q]
    tangent = L.Span()
    for i, v in enumerate(orbit):
        tangent.add(P.sparse_column(v), i)
    assert len(tangent) == 21
    orbit_indices = tangent.selected.copy()
    assert tangent.add(P.sparse_column(positive), 1000)[0]
    normals, normal_rows = [], []
    for row in image.relations:
        if any(BWEIGHTS[i][-1] for i in row):
            continue
        v = from_B(row)
        if tangent.add(P.sparse_column(v), 1001 + len(normals))[0]:
            normals.append(v)
            normal_rows.append(row)
    assert len(normals) == 6 and len(tangent) == 28
    normals.append(positive)
    assert all(has_weight(P.sparse_column(v), 0, 2) for v in normals[:6])
    assert L.rank([P.sparse_column(v) for v in orbit + normals]
                  + [P.sparse_column(P.B[i]) for i in image.selected]) == 252

    # Both Jacobians along q+zV are block triangular by weights, with the
    # same invertible diagonal blocks as at z=0.  Their determinants are
    # therefore nonzero constants, not just units near z=0.
    for index, pivot_row in zip(image.selected, image.pivots):
        weight = -BWEIGHTS[index][-1]
        assert has_weight(P.sparse_column(P.B[index]), weight, 2)
        assert chart_weight(pivot_row, 3) == weight
        assert has_weight(P.sparse_column(P.linearized(positive, P.B[index])),
                          weight + 1, 3)
    for i in orbit_indices:
        weight = -GWEIGHTS[i][-1] if i < 24 else 0
        derivative = P.lie_derivative(P.vectors[i], positive) if i < 24 else positive
        assert has_weight(P.sparse_column(orbit[i]), weight, 2)
        assert has_weight(P.sparse_column(derivative), weight + 1, 2)

    terms = {(i,): v for i, v in enumerate(normals)}
    rows = {}
    correction_counts = {}
    for degree in (2, 3):
        old = sorted(terms.items(), key=lambda item: (len(item[0]), item[0]))
        rhs = {}
        for i, (monomial, a) in enumerate(old):
            for other, b in old[i:]:
                if len(monomial) + len(other) != degree:
                    continue
                L.accumulate(rhs.setdefault(tuple(sorted(monomial + other)), {}),
                             P.sparse_column(P.linearized(a, b)),
                             fmpq(1, 2) if monomial == other else fmpq(1))
        corrections = 0
        for monomial, column in rhs.items():
            residual, lift = image.solve(column)
            weight = monomial.count(6)
            assert has_weight(column, weight, 3)
            assert all(-BWEIGHTS[i][-1] == weight for i in lift)
            for row, coefficient in residual.items():
                rows.setdefault(row, {})[monomial] = coefficient
            if lift:
                terms[monomial] = from_B({i: -c for i, c in lift.items()})
                corrections += 1
        correction_counts[str(degree)] = corrections
    assert all(6 in m for row in rows.values() for m in row)

    weight_one = [{tuple(i for i in m if i != 6): c
                   for m, c in row.items() if m.count(6) == 1}
                  for row in rows.values()]
    basis = truncated_ideal_basis(weight_one, 6, 2)
    assert Counter(map(len, basis)) == {1: 1, 2: 7}
    linear_row = next(row for m, row in basis.items() if len(m) == 1)
    linear = {m[0]: c for m, c in linear_row.items() if len(m) == 1}
    expected = {0: fmpq(1), 5: fmpq(6713, 2432)} if name == 'one' else {
        2: fmpq(1), 5: fmpq(37, 116)}
    assert linear == expected
    assert any(row == {(5, 5): fmpq(1)} for m, row in basis.items() if len(m) == 2)
    quadratic = [row for m, row in basis.items() if len(m) == 2]
    model = [{tuple(sorted((i, j))): c for j, c in linear.items()}
             for i in range(6)] + [{(5, 5): fmpq(1)}]
    assert L.rank(quadratic) == L.rank(model) == L.rank(quadratic + model) == 7

    full_basis = truncated_ideal_basis(rows.values(), 7, 3)
    assert Counter(map(len, full_basis)) == {2: 1, 3: 8}
    quadric = {tuple(sorted((i, 6))): c for i, c in linear.items()}
    model_full = [quadric] + [
        {tuple(sorted(m + (i,))): c for m, c in quadric.items()} for i in range(7)]
    model_full.append({(5, 5, 6): fmpq(1)})
    initials = [{n: c for n, c in row.items() if len(n) == len(m)}
                for m, row in full_basis.items()]
    assert L.rank(initials + model_full) == L.rank(initials) == 9
    encoded = [encode(row) for row in basis.values()]
    return {
        'standard_boundary': name, 'full_Jacobi_rank': 224,
        'full_tangent_dimension': 28, 'H_orbit_dimension': 21,
        'normal_weights': [0, 0, 0, 0, 0, 0, 1],
        'Jacobi_image_source_B_indices': image.selected,
        'selected_orbit_indices': orbit_indices,
        'orbit_index_convention': '0..23: P.vectors; 24: scalar action',
        'zero_normal_B': [[[i, str(c)] for i, c in sorted(row.items())]
                          for row in normal_rows],
        'orbit_and_slice_rank': 252,
        'orbit_slice_jacobian_constant_nonzero_on_positive_line': True,
        'image_minor_constant_nonzero_on_positive_line': True,
        'all_normal_and_all_Jacobi_coefficients_kept': True,
        'image_correction_counts': correction_counts,
        'full_projected_row_count_through_three': len(rows),
        'z_coefficient_initial_dimensions': {'1': 1, '2': 7},
        'z_coefficient_linear_form': [[i, str(c)] for i, c in sorted(linear.items())],
        'independent_square_variable_index': 5,
        'z_coefficient_basis_sha256': sha256(json.dumps(encoded,
            separators=(',', ':')).encode()).hexdigest(),
        'full_initial_dimensions_through_three': {'2': 1, '3': 8},
        'normal_Hilbert_function_through_three': [1, 7, 27, 76],
        'full_Hilbert_function_through_three': [1, 28, 405, 4031],
        'nonzero_line_completion_dependency': 'prop:sixfold-s1-double'
            if name == 'one' else 'prop:pj-half-two-double',
        'full_formal_local_ring': 'C[[v1,...,v25,u,d,z]]/(u*z,d^2*z)',
        'minimal_primary_ideals': ['(z)', '(u,d^2)'],
        'embedded_associated_primes': False,
        'reduced_component_dimensions': [27, 26],
        'reduced_intersection_dimension': 25,
        'nilradical_generator': 'z*d', 'nilradical_square_zero': True,
    }


def compute():
    return {'date': '2026-12-06', 'version': 'v0.16', 'field': 'Q',
            'cases': {name: compute_case(name) for name in ('one', 'two')},
            'global_component_exhaustiveness_proved': False,
            'q30_local_dimension_determined': False}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + '\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: both full boundary completions C[[25,u,d,z]]/(u*z,d^2*z); '
          'weighted all-direction cubic calculation and known nonzero-line doubles')
