#!/usr/bin/env python3
"""The entire 25-variable positive fibre at Q000, including weights four and five.

Rebuild all 126 Euler directions and eliminate every image variable over Q.
The Bianchi complex gives 3,49,64,11 cohomology coordinates in weights 2..5;
these 127 explicit polynomials generate the entire positive-fibre ideal.
The next differential is injective at weights six and seven, so the
manuscript's ideal-theoretic Bianchi induction accounts for every higher
Jacobi coefficient.  This is the closed zero-base fibre, not the full
28-variable relative scheme or a component decomposition.

Only the recipe and compact certificates are retained.  --export writes
the large, reproducible polynomial ideal to a user-selected temporary file.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import time
import flint
import verify_fivefold_cubic_obstructions as C

L, P, V, F = C.L, C.P, C.V, flint.fmpq
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_positive_model.json'
NAMES = tuple('x'+str(i) for i in range(22))+('y0', 'y1', 'y2')
PARAMETER_WEIGHTS = [1]*22+[2]*3


def digest_polynomials(polynomials):
    h = sha256()
    for polynomial in polynomials:
        h.update(str(polynomial).encode())
        h.update(b'\n')
    return h.hexdigest()


def reconstruct():
    start = time.monotonic()
    ctx = flint.fmpq_mpoly_ctx.get(NAMES)
    variables, zero = ctx.gens(), ctx.constant(0)
    E, weights, Q, derivative, N1, N2 = C.local_basis()
    q = Q[0]

    def next_differential(row):
        trivector = [{} for _ in P.triples]
        for (i, monomial), coefficient in row.items():
            trivector[i][monomial] = coefficient
        out = []
        for indices in combinations(range(5), 4):
            polynomial = {}
            for j, k in enumerate(indices):
                ti = P.triples.index(indices[:j]+indices[j+1:])
                for ell in range(5):
                    polynomial = P.add(polynomial, P.mul(
                        P.entry(q, k, ell), P.diff(trivector[ti], ell)), (-1)**j)
            out.append(polynomial)
        return P.sparse_column(out)

    assert all(not next_differential(P.sparse_column(P.linearized(q, e))) for e in E)
    coefficients = {i: zero for i in range(126)}
    for j, row in enumerate(N1+N2):
        for i, coefficient in row.items():
            coefficients[i] += coefficient*variables[j]

    expected = {2: (8, 5, 3), 3: (73, 24, 49), 4: (134, 70, 64),
                5: (105, 94, 11), 6: (39, 39, 0), 7: (3, 3, 0), 8: (0, 0, 0)}
    equations, stages = {}, []
    for weight in range(2, 9):
        sources, target = [], L.Span()
        for i in range(126):
            if not coefficients[i]:
                continue
            for j in range(i, 126):
                if not coefficients[j] or weights[i]+weights[j] != weight:
                    continue
                column = P.sparse_column(P.linearized(E[i], E[j]))
                remainder, lift = derivative.solve(column)
                if not column:
                    continue
                target.add(remainder, len(sources))
                sources.append((i, j, remainder, lift))
        nxt = L.Span()
        for index in target.selected:
            nxt.add(next_differential(sources[index][2]), index)
        cohomology = [index for index in target.selected if index not in nxt.selected]
        assert (len(target), len(nxt), len(cohomology)) == expected[weight]
        stage = {'weight': weight, 'bracket_pairs': len(sources),
                 'residual_target_dimension': len(target),
                 'next_differential_rank': len(nxt),
                 'cohomology_dimension': len(cohomology),
                 'target_basis_pairs': [list(sources[k][:2]) for k in target.selected],
                 'next_image_basis_indices': nxt.selected,
                 'retained_coordinate_indices': cohomology}
        if weight > 5:
            assert not cohomology and all(not source[3] for source in sources)
            stages.append(stage)
            continue

        residual = {k: zero for k in cohomology}
        lift_polynomials = {}
        for i, j, remainder, lift in sources:
            rem, coordinates = target.solve(remainder)
            assert not rem
            product = coefficients[i]*coefficients[j]*(F(1, 2) if i == j else F(1))
            for k, coefficient in coordinates.items():
                if k in residual:
                    residual[k] += coefficient*product
            for k, coefficient in lift.items():
                lift_polynomials[k] = lift_polynomials.get(k, zero)+coefficient*product
        lift_polynomials = {k: p for k, p in lift_polynomials.items() if p}
        if weight <= 4:
            for i, polynomial in lift_polynomials.items():
                assert weights[i] == weight
                coefficients[i] -= polynomial
        else:
            assert not lift_polynomials
        assert all(residual.values())
        equations[weight] = [residual[k] for k in cohomology]
        degrees = Counter()
        for polynomial in equations[weight]:
            for exponents in polynomial.to_dict():
                assert sum(a*b for a, b in zip(exponents, PARAMETER_WEIGHTS)) == weight
                degrees[int(sum(exponents))] += 1
        stage.update({'explicit_equation_count': len(equations[weight]),
                      'equation_monomial_count': sum(len(p) for p in equations[weight]),
                      'equation_terms_by_ordinary_degree': sorted(map(list, degrees.items())),
                      'equations_sha256': digest_polynomials(equations[weight]),
                      'image_correction_count': len(lift_polynomials),
                      'image_correction_monomials': sum(len(p) for p in lift_polynomials.values()),
                      'image_corrections_sha256': digest_polynomials(
                          [lift_polynomials[k] for k in sorted(lift_polynomials)])})
        stages.append(stage)
        print('weight %d: %d equations, %d terms (%.2fs)' %
              (weight, len(equations[weight]), stage['equation_monomial_count'],
               time.monotonic()-start), flush=True)

    assert [len(equations[w]) for w in range(2, 6)] == [3, 49, 64, 11]
    all_equations = [p for w in range(2, 6) for p in equations[w]]
    assert len(all_equations) == 127
    samples = []

    def check_point(label, values, expected_poisson):
        values = list(map(F, values))
        euler = {i: p(*values) for i, p in coefficients.items() if p}
        tensor = P.badd(q, V.combine(euler, E))
        jacobi_zero = not P.sparse_column(P.linearized(tensor, tensor))
        nonzero = [sum(bool(p(*values)) for p in equations[w]) for w in range(2, 6)]
        assert jacobi_zero == (not any(nonzero)) == expected_poisson
        samples.append({'name': label, 'parameters': list(map(str, values)),
                        'nonzero_equations_by_weight': nonzero,
                        'all_Jacobi_coefficients_zero': jacobi_zero})

    check_point('origin', [0]*25, True)
    a, b, c = F(1), F(2), F(3)
    point = [sum((s*row.get(i, F(0)) for s, row in zip((a, b, c), C.K_BASIS)), F(0))
             for i in range(22)]
    check_point('kernel_first_branch', point+[-c*c/2, 0, 0], True)
    check_point('kernel_second_branch',
                point+[-(17*c*c-4*a*b+2*a*c-2*b*c)/32, 0, 0], True)
    check_point('genuine_weight_four_obstruction', [0]*22+[1, 0, 0], False)
    assert samples[-1]['nonzero_equations_by_weight'][:2] == [0, 0]
    assert samples[-1]['nonzero_equations_by_weight'][2] > 0
    check_point('generic_non_Poisson_point', list(range(1, 23))+[2, 3, 5], False)

    certificate = {'version': 'v0.33', 'date': '2026-12-08', 'field': 'Q',
       'all_Euler_directions': 126, 'Jacobi_image_dimension': 88,
       'base': 'Q000; all three zero-weight normal coordinates set to zero',
       'variables': list(NAMES), 'variable_weights': PARAMETER_WEIGHTS,
       'explicit_equation_counts_by_weight_2_to_5': [3, 49, 64, 11],
       'total_equations': 127, 'maximum_ordinary_degree': 5,
       'maximum_positive_weight': 5,
       'all_image_weights_eliminated_through': 4,
       'all_higher_Jacobi_weights_accounted_for_through': 8,
       'higher_weight_ideal_membership_uses_Bianchi_induction_in_manuscript': True,
       'bivector_Euler_coefficient_count': sum(bool(p) for p in coefficients.values()),
       'bivector_parameter_monomials_with_Euler_index': sum(len(p) for p in coefficients.values()),
       'bivector_sha256': digest_polynomials([coefficients[i] for i in range(126)]),
       'stages': stages, 'exact_all_direction_sample_checks': samples,
       'full_relative_zero_weight_dependency_not_expanded': True,
       'reduced_or_primary_decomposition_not_claimed': True}
    return certificate, ctx, all_equations


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--export', type=Path)
    args = parser.parse_args()
    certificate, ctx, equations = reconstruct()
    if args.write:
        CERTIFICATE.write_text(json.dumps(certificate, indent=2)+'\n')
    else:
        assert certificate == json.loads(CERTIFICATE.read_text())
    if args.export is not None:
        args.export.parent.mkdir(parents=True, exist_ok=True)
        header = '// Entire positive fibre at Q000; zero-weight base fixed at zero.\n'
        header += 'ring R=0,('+','.join(NAMES)+'),wp('+','.join(map(str, PARAMETER_WEIGHTS))+');\n'
        args.export.write_text(header+'ideal I='+',\n'.join(map(str, equations))+';\n')
    print('PASS: explicit full Q000 positive fibre, 127 equations and Bianchi induction.')


if __name__ == '__main__':
    main()
