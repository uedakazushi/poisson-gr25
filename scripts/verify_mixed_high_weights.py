#!/usr/bin/env python3
"""Exact decomposition of the 13 highest-weight mixed slice coordinates.

This is a proper closed restriction of the 94-variable mixed problem:
its free coordinates have degrees 7 (eleven) and 8 (two), and all free
coordinates of degrees 2 through 6 are zero. Positive-weight elimination
then needs just two degree-14 quadratic corrections. The resulting ideal
has 48 quadratic and 15 cubic generators.

A small stored certificate proves that its radical is the intersection
of four explicitly given linear primes, of dimensions 3, 3, 1, 5. Every
one of the 19 radical generators has its cube in the original ideal.
The 19 identities, with 231 nonzero polynomial coefficients, are verified
by exact multiplication;
Singular is not needed to rerun this verifier.

The restricted scheme is nonreduced. This does not imply nonreducedness
of the full Poisson scheme: restriction to a closed slice can create it.
No exhaustion of the 94-variable mixed problem is claimed.
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, combinations
from pathlib import Path
import json

import polyvectors as P
from verify_borel_reduction import (setup, PLUS, MINUS, parameter_add,
    parameter_multiply, parameter_row_basis)
from verify_bd_components import rational_kernel
from verify_nilpotent_component import parse_polynomial, add_product

DEFAULT_CERTIFICATE = Path(__file__).resolve().parents[1] / 'certificates' / 'mixed_high_weights.json'


def accumulate(a, b, scalar):
    for i, v in b.items():
        z = a.get(i, 0) + scalar*v
        if z:
            a[i] = z
        elif i in a:
            del a[i]


def linear_solver(columns):
    """Return a projection and a fixed right inverse on its image."""
    pivots = {}
    for i, column in enumerate(columns):
        v = {r: F(c) for r, c in column.items()}
        lift = {i: F(1)}
        while v:
            r = min(v)
            if r not in pivots:
                a = v[r]
                pivots[r] = ({s: c/a for s, c in v.items()},
                             {j: c/a for j, c in lift.items()})
                break
            a = v[r]
            u, old_lift = pivots[r]
            accumulate(v, u, -a)
            accumulate(lift, old_lift, -a)

    def solve(rhs):
        v = {r: F(c) for r, c in rhs.items()}
        lift = {}
        for r, (u, old_lift) in sorted(pivots.items()):
            if r in v:
                a = v[r]
                accumulate(v, u, -a)
                accumulate(lift, old_lift, a)
        return v, lift

    assert len(pivots) == 146
    return solve


def equations():
    data = setup('mixed')
    assert max(data['degrees']) == 14 and data['degrees'].count(14) == 2
    base = data['base']
    columns = [P.sparse_column(P.linearized(base, v)) for v in data['vectors']]
    indices = sorted([i for i, d in enumerate(data['degrees']) if d in [7, 8]],
                     key=lambda i: (data['degrees'][i], i))
    _, relations = rational_kernel([columns[i] for i in indices])
    normals, normal_rows, weights = [], [], []
    for relation in relations:
        row = {indices[i]: c for i, c in relation.items()}
        v = [{} for _ in P.pairs]
        for i, c in row.items():
            v = P.badd(v, data['vectors'][i], c)
        assert not any(P.linearized(base, v))
        normals.append(v)
        normal_rows.append(row)
        weights.append(data['degrees'][next(iter(row))])
    assert weights == [7]*11 + [8]*2

    solve = linear_solver(columns)
    rows, corrections = {}, {}
    for i, j in combinations_with_replacement(range(13), 2):
        rhs = P.sparse_column(P.linearized(normals[i], normals[j]))
        rhs = {r: c*(F(1, 2) if i == j else 1) for r, c in rhs.items()}
        residual, lift = solve(rhs)
        for row, c in residual.items():
            rows.setdefault(row, {})[(i, j)] = c
        for k, c in lift.items():
            corrections.setdefault(k, {})[(i, j)] = -c
    assert sorted(corrections) == [186, 216]
    assert [data['selected_inputs'][k] for k in sorted(corrections)] == [213, 248]
    assert all(data['degrees'][k] == 14 for k in corrections)

    # These cubic terms, and the vanishing correction/correction brackets,
    # complete the full Jacobi equation of the corrected family.
    for i in range(13):
        for k, polynomial in corrections.items():
            column = P.sparse_column(P.linearized(normals[i], data['vectors'][k]))
            for row, c in column.items():
                target = rows.setdefault(row, {})
                for monomial, a in polynomial.items():
                    accumulate(target, {tuple(sorted((i,) + monomial)): c*a}, 1)
    for k, l in combinations_with_replacement(corrections, 2):
        assert not any(P.linearized(data['vectors'][k], data['vectors'][l]))

    grouped = defaultdict(list)
    for row in rows.values():
        if row:
            ds = {sum(weights[i] for i in m) for m in row}
            assert len(ds) == 1
            grouped[next(iter(ds))].append(row)
    generators, counts, terms = [], {}, {}
    for degree, rows in sorted(grouped.items()):
        basis = list(parameter_row_basis(rows).values())
        generators.extend(basis)
        counts[str(degree)] = len(basis)
        terms[str(degree)] = sum(map(len, basis))
    assert counts == {'14': 37, '15': 11, '21': 13, '22': 2}
    assert terms == {'14': 332, '15': 45, '21': 467, '22': 40}
    normal_B = [{str(data['selected_inputs'][i]): c for i, c in row.items()}
                for row in normal_rows]
    correction_B = {str(data['selected_inputs'][k]):
                    [[m, str(c)] for m, c in sorted(row.items())]
                    for k, row in corrections.items()}
    return generators, normal_B, correction_B, counts, terms


def substitute(polynomial, replacement):
    out = {}
    for monomial, c in polynomial.items():
        term = {(): c}
        for i in monomial:
            term = parameter_multiply(term, replacement.get(i, {}))
        out = parameter_add(out, term)
    return out


def branch_samples(normal_B):
    """Exact data at four specified points; no generic-rank assertion."""
    U = []
    for row in normal_B:
        v = [{} for _ in P.pairs]
        for i, c in row.items():
            v = P.badd(v, P.B[int(i)], c)
        U.append(v)
    line_direction = U[10]
    for i, c in [(6, 1), (7, F(-1, 2)), (8, 3), (9, F(-3, 2))]:
        line_direction = P.badd(line_direction, U[i], c)
    cases = [
        ('A3_left', {2: 1, 4: 2, 11: 3}, [U[i] for i in [2, 4, 11]],
         (34, 21, 21, 21, 2)),
        ('A3_right', {4: 1, 5: 2, 11: 3}, [U[i] for i in [4, 5, 11]],
         (32, 21, 22, 22, -8)),
        ('A1', {6: 2, 7: -1, 8: 6, 9: -3, 10: 2}, [line_direction],
         (28, 22, 23, 23, 90)),
        ('A5', {0: 1, 1: 2, 5: 3, 11: 4, 12: 5},
         [U[i] for i in [0, 1, 5, 11, 12]], (25, 24, 24, 24, -334)),
    ]
    result = []
    for name, coordinates, directions, expected in cases:
        q = P.badd(PLUS, MINUS)
        for i, c in coordinates.items():
            q = P.badd(q, U[i], c)
        assert not any(P.linearized(q, q))
        jacobi = [P.sparse_column(P.linearized(q, v)) for v in P.B]
        orbit = [P.lie_derivative(v, q) for v in P.vectors]
        orbit_columns = [P.sparse_column(v) for v in orbit]
        tangent = 252 - rational_kernel(jacobi)[0]
        orbit_rank = rational_kernel(orbit_columns)[0]
        joint_rank = rational_kernel(
            orbit_columns + [P.sparse_column(v) for v in directions])[0]
        scale_rank = rational_kernel(orbit_columns + [P.sparse_column(q)])[0]
        assert not P.bivector_pfaffian(q)
        point = [1, 0, 0, 1, 2, 3]
        ids = [0, 1, 2, 3]
        pf = P.pfaffian([[P.evaluate(P.entry(q, i, j), point) for j in ids]
                        for i in ids])
        assert (tangent, orbit_rank, joint_rank, scale_rank, pf) == expected
        result.append({
            'branch': name, 'scope': 'specified point only',
            'nonzero_coordinates': {str(i): c for i, c in coordinates.items()},
            'full_Poisson_tangent_dimension': tangent,
            'G_orbit_rank_Q': orbit_rank,
            'G_orbit_plus_branch_directions_rank_Q': joint_rank,
            'G_orbit_plus_scale_rank_Q': scale_rank,
            'G_normal_tangent_dimension': tangent-orbit_rank,
            'H_normal_tangent_dimension': tangent-scale_rank,
            'six_pfaffian_is_zero': True,
            'four_pfaffian': {'chart_point': point, 'indices': ids, 'value': pf},
            'Poisson_rank_at_this_structure': 4,
        })
    return result


def verify(witness):
    generators, normal_B, correction_B, counts, terms = equations()
    radicals = [parse_polynomial(p) for p in witness['radical_generators']]
    assert len(radicals) == 19
    products = [{} for _ in radicals]
    for i, j, coefficient in witness['cube_membership_lifts']:
        add_product(products[j], parse_polynomial(coefficient), generators[i])
    cubes = [parameter_multiply(parameter_multiply(f, f), f) for f in radicals]
    assert products == cubes

    # The five linear equations leave eight coordinates. The remaining
    # radical ideal is squarefree monomial, so its maximal allowed subsets
    # are exactly the four linear components below.
    assert witness['radical_generators'][:5] == [
        '2*x9+3*x10', 'x8-3*x10', '2*x7+x10', 'x6-x10', 'x3']
    vertices = [0, 1, 2, 4, 5, 10, 11, 12]
    edges = [frozenset(next(iter(f))) for f in radicals[5:]]
    assert all(len(f) == 1 and len(next(iter(f))) == 2
               and next(iter(f.values())) == 1 for f in radicals[5:])
    allowed = []
    for size in range(9):
        for subset in combinations(vertices, size):
            if not any(e <= set(subset) for e in edges):
                allowed.append(frozenset(subset))
    facets = sorted(sorted(s) for s in allowed
                    if not any(s < t for t in allowed))
    expected = sorted([[2, 4, 11], [4, 5, 11], [10], [0, 1, 5, 11, 12]])
    assert facets == expected

    # Check I lies in every linear prime, not just at sampled points.
    for facet in facets:
        replacement = {i: {(i,): F(1)} for i in facet}
        if 10 in facet:
            replacement.update({6: {(10,): F(1)}, 7: {(10,): F(-1, 2)},
                                8: {(10,): F(3)}, 9: {(10,): F(-3, 2)}})
        assert all(not substitute(g, replacement) for g in generators)
        assert all(not substitute({tuple(m): F(c) for m, c in row}, replacement)
                   for row in correction_B.values())

    # f is linear while I is generated in ordinary degrees 2 and 3.
    # Thus f is not in I. Its square is not in the quadratic row space,
    # while its cube membership was checked above.
    f = radicals[0]
    square = parameter_multiply(f, f)
    quadratic = [g for g in generators if all(len(m) == 2 for m in g)]
    basis = parameter_row_basis(quadratic)
    remainder = square.copy()
    while remainder:
        m = min(remainder, key=lambda m: (len(m), m))
        if m not in basis:
            break
        remainder = parameter_add(remainder, basis[m], -remainder[m])
    assert remainder

    result = {
        'variables': 13,
        'variable_weight_counts': {'7': 11, '8': 2},
        'normal_B_coefficients': normal_B,
        'quadratic_corrections_B': correction_B,
        'equation_counts_by_weight': counts,
        'equation_terms_by_weight': terms,
        'quadratic_generators': 48, 'cubic_generators': 15,
        'radical_generators': 19,
        'exact_cube_membership_identities': 19,
        'membership_lift_terms': len(witness['cube_membership_lifts']),
        'linear_component_free_coordinates_after_linear_elimination': facets,
        'component_dimensions': [len(s) for s in facets],
        'nilpotent_of_exact_order_three': '2*x9+3*x10',
        'full_mixed_94_variable_decomposition': False,
        'full_Poisson_nonreducedness_inferred': False,
        'specified_branch_samples': branch_samples(normal_B),
    }
    return result, generators


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--write-certificate', action='store_true')
    parser.add_argument('--write-equations', type=Path)
    args = parser.parse_args()
    witness = json.loads(DEFAULT_CERTIFICATE.read_text())
    result, generators = verify(witness)
    result = json.loads(json.dumps(result))
    if args.write_certificate:
        witness['verified_results'] = result
        DEFAULT_CERTIFICATE.write_text(json.dumps(witness, indent=2) + '\n')
    else:
        assert result == witness['verified_results']
    if args.write_equations:
        args.write_equations.write_text(json.dumps({
            'description': 'Proper 13-variable restriction; not the full mixed ideal',
            'verified_results': result,
            'generators': [[[m, str(c)] for m, c in sorted(g.items())]
                           for g in generators]}, indent=2) + '\n')
    print('PASS: high-weight restriction has radical A5 union A3 union A3 union A1; '
          '19 cube identities; nilpotence order three; no full exhaustion claimed')
