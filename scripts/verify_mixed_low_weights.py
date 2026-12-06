#!/usr/bin/env python3
"""The exact seven-variable lowest-weight closed restriction of the mixed slice.

All 240-coordinate Jacobi equations are regenerated. After their linear
terms are eliminated, the 87 free coordinates of weights 3 through 8 are
set to zero. The remaining ideal has 283 homogeneous generators, degrees
4 through 12. Its radical is the principal prime (F), where
F=y2*(y4-y5)-y0*y6. Exact division and a five-term ideal-membership identity
prove I subset (F) and F^3 in I. A rational rank check proves F^2 not in I.

This is a closed restriction, not the entire 94-variable mixed problem,
and its nilpotents do not prove nilpotents in the ambient Poisson scheme.
Only the Python standard library and repository modules are used.
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json

from verify_borel_reduction import (setup, write_equations, parameter_add,
    parameter_multiply, parameter_row_basis)
from verify_bd_components import rational_kernel

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_low_weights.json'
QUADRIC = {(2, 4): Q(1), (2, 5): Q(-1), (0, 6): Q(-1)}
CUBE_WITNESS = {
    0: {(2, 2): Q(2)},
    1: {(0, 1): Q(-11, 2), (0, 2): Q(-3, 4)},
    4: {(2, 4): Q(-1), (0, 6): Q(41, 16)},
    6: {(0, 6): Q(-1)},
    33: {(2,): Q(-1)},
}


def encode(polynomial):
    return [[m, str(c)] for m, c in sorted(polynomial.items())]


def expand_restriction(data):
    degrees = data['coordinate_degrees']
    grouped = defaultdict(list)
    for row in data['equations_before_linear_elimination']:
        grouped[row['weighted_degree']].append(
            {tuple(m): Q(c) for m, c in row['terms']})
    pivots = {}
    for degree, rows in sorted(grouped.items()):
        pivots.update(parameter_row_basis(rows))
    linear = {m[0]: row for m, row in pivots.items() if len(m) == 1}
    all_free = [i for i in range(len(degrees)) if i not in linear]
    free = [i for i in all_free if degrees[i] == 2]
    assert len(linear) == 146 and len(all_free) == 94 and len(free) == 7
    replacements = {i: {} for i in all_free}
    replacements.update({i: {(j,): Q(1)} for j, i in enumerate(free)})

    def expand(row):
        result = {}
        for monomial, coefficient in row.items():
            term = {(): coefficient}
            for i in monomial:
                term = parameter_multiply(term, replacements[i])
            result = parameter_add(result, term)
        return result

    for i in sorted(linear, key=lambda i: (degrees[i], -i)):
        row = linear[i].copy()
        assert row.pop((i,)) == 1
        replacements[i] = {m: -c for m, c in expand(row).items()}
    assert all(not expand(row) for row in linear.values())

    generators, statistics = [], []
    for degree in sorted(grouped):
        rows = [expand(row) for m, row in pivots.items()
                if len(m) > 1 and sum(degrees[i] for i in m) == degree]
        basis = list(parameter_row_basis(rows).values())
        assert all(2 * len(m) == degree for row in basis for m in row)
        generators.extend(basis)
        if basis:
            statistics.append({'ordinary_degree': degree // 2,
                               'generators': len(basis),
                               'terms': sum(map(len, basis))})
    return generators, replacements, free, statistics


def monomial_key(monomial):
    return (len(monomial), tuple(monomial.count(i) for i in range(7)))


def divide_by_quadric(polynomial):
    """Division by the single polynomial F, with a multiplicative order."""
    remainder, quotient = polynomial.copy(), {}
    leading = max(QUADRIC, key=monomial_key)
    lead_counts = [leading.count(i) for i in range(7)]
    while remainder:
        monomial = max(remainder, key=monomial_key)
        counts = [monomial.count(i) - lead_counts[i] for i in range(7)]
        assert min(counts) >= 0, 'A Jacobi generator is not divisible by F.'
        factor = tuple(i for i, count in enumerate(counts) for _ in range(count))
        coefficient = remainder[monomial] / QUADRIC[leading]
        quotient = parameter_add(quotient, {factor: coefficient})
        remainder = parameter_add(remainder,
            parameter_multiply(QUADRIC, {factor: coefficient}), -1)
    assert parameter_multiply(QUADRIC, quotient) == polynomial
    return quotient


def compute(export=None):
    with TemporaryDirectory(prefix='gr25-low-weights-') as directory:
        write_equations(setup('mixed'), Path(directory))
        data = json.loads((Path(directory) / 'mixed.json').read_text())
    generators, replacements, free, statistics = expand_restriction(data)
    assert len(generators) == 283 and sum(map(len, generators)) == 6015
    assert max(len(m) for row in generators for m in row) == 12
    assert [data['selected_B_indices'][i] for i in free] == [2, 23, 28, 48, 53, 72, 123]
    for row in generators:
        divide_by_quadric(row)
    square = parameter_multiply(QUADRIC, QUADRIC)
    cube = parameter_multiply(square, QUADRIC)
    product = {}
    for i, coefficient in CUBE_WITNESS.items():
        product = parameter_add(product,
            parameter_multiply(generators[i], coefficient))
    assert product == cube
    quartics = [row for row in generators if len(next(iter(row))) == 4]
    assert len(quartics) == 7
    assert rational_kernel(quartics)[0] == 7
    assert rational_kernel(quartics + [square])[0] == 8
    # A quadratic form of rank four cannot be a product of two linear forms
    # over C. Thus (F) is geometrically prime, not merely prime over Q.
    matrix = [[0] * 7 for _ in range(7)]
    for (i, j), c in QUADRIC.items():
        matrix[i][j] += c
        matrix[j][i] += c
    assert rational_kernel([{j: c for j, c in enumerate(row) if c}
                            for row in matrix])[0] == 4
    payload = {
        'free_source_coordinates': free,
        'source_B_indices': data['selected_B_indices'],
        'eliminated_source_coordinates': {
            str(i): encode(row) for i, row in sorted(replacements.items())
            if i not in free and row},
        'generators': [encode(row) for row in generators],
    }
    if export is not None:
        export.write_text(json.dumps(payload, separators=(',', ':')) + '\n')
    digest = sha256(json.dumps(payload, sort_keys=True,
                               separators=(',', ':')).encode()).hexdigest()
    return {
        'schema_version': 1, 'field': 'Q',
        'restriction': 'All free coordinates of weights 3 through 8 are zero',
        'ambient_mixed_free_coordinates': 94,
        'free_B_indices': [2, 23, 28, 48, 53, 72, 123],
        'free_source_coordinates': free,
        'generator_count': len(generators), 'generator_terms': 6015,
        'degree_statistics': statistics,
        'expanded_family_and_equations_sha256': digest,
        'radical_quadric': encode(QUADRIC),
        'quadric_rank_over_Q': 4,
        'all_generators_divisible_by_quadric': True,
        'cube_membership_identity': [[i, encode(c)] for i, c in CUBE_WITNESS.items()],
        'cube_membership_verified': True,
        'quartic_rank': 7, 'quartic_rank_with_quadric_squared': 8,
        'quadric_nilpotence_order_in_restricted_ring': 3,
        'reduced_dimension': 6,
        'reduced_description': 'A3 times the affine rank-four quadric cone',
        'full_mixed_exhaustion_proved': False,
        'ambient_nonreducedness_inferred_from_restriction': False,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    parser.add_argument('--write-equations', type=Path)
    args = parser.parse_args()
    result = json.loads(json.dumps(compute(args.write_equations)))
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + '\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: lowest-weight restriction; 7 variables; 283 equations; '
          'radical (y2*(y4-y5)-y0*y6); F^2 nonzero and F^3 zero; dimension 6')
