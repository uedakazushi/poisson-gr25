#!/usr/bin/env python3
"""The first weight-two fivefold obstruction scheme is a normal integral CI.

All 22 weight-one normal directions and their brackets are reconstructed.
Three selected 7-by-7 minors of the Hessian net have no common projective
zero.  The manuscript combines this exact rank certificate with the
Jacobian incidence bound and Serre's criterion.  This is not a claim about
the full higher-weight Poisson ideal or its irreducible components.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import shutil
import subprocess
import sympy as S
from sympy.polys.matrices import DomainMatrix
import verify_fivefold_constant_strata as C

L, P, V = C.L, C.P, C.V
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'fivefold_first_obstructions.json'
MINORS = [
    ([15, 3, 20, 14, 12, 2, 10], [9, 6, 17, 10, 14, 5, 4]),
    ([6, 12, 3, 2, 5, 4, 10], [13, 10, 12, 4, 0, 14, 15]),
    ([8, 19, 12, 21, 16, 17, 18], [20, 11, 0, 15, 12, 21, 17]),
]


def digest(value):
    return sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def reconstruct_quadrics():
    E, weights, Q, lie = C.chart_model()
    D, coordinates = L.Span(), L.Span()
    for i, b in enumerate(E):
        D.add(P.sparse_column(P.linearized(Q[0], b)), i)
        coordinates.add(P.sparse_column(b), i)
    O, orbit, normal = L.Span(), [], []
    for field in lie:
        remainder, row = coordinates.solve(
            P.sparse_column(P.lie_derivative(field, Q[0])))
        assert not remainder
        if O.add(row, len(orbit))[0]:
            orbit.append(row)
    for b in Q[1:]:
        remainder, row = coordinates.solve(P.sparse_column(b))
        assert not remainder
        assert O.add(row, len(orbit) + len(normal))[0]
        normal.append(row)
    for row in D.relations:
        if O.add(row, len(orbit) + len(normal))[0]:
            normal.append(row)
    assert (len(E), len(D), len(orbit), len(normal)) == (126, 88, 10, 28)
    N = [row for row in normal if C.C.degree(row, weights) == 1]
    assert len(N) == 22
    basis = [V.combine(row, E) for row in N]
    coefficients = {}
    for i, j in combinations_with_replacement(range(22), 2):
        remainder, _ = D.solve(
            P.sparse_column(P.linearized(basis[i], basis[j])))
        for key, a in remainder.items():
            coefficients.setdefault(key, {})[i, j] = a * (1 if i == j else 2)
    quadrics = L.reduced_rows(list(coefficients.values()))
    assert len(quadrics) == 3
    return N, quadrics


def singular_polynomial(polynomial, variables):
    # Put rational coefficients before monomials: Singular parses a^3/2
    # differently from (1/2)*a^3.
    return '+'.join(
        '(' + str(coefficient) + ')*' + '*'.join(
            [str(v) + '^' + str(e) for v, e in zip(variables, monomial) if e]
            + ['1'])
        for monomial, coefficient in S.Poly(polynomial, *variables).terms())


def compute(singular):
    normals, rows = reconstruct_quadrics()
    x = S.symbols('x0:22')
    parameters = S.symbols('a b c')
    quadrics = [sum(S.Rational(str(coefficient)) * x[i] * x[j]
                   for (i, j), coefficient in row.items()) for row in rows]
    hessians = [S.hessian(polynomial, x) for polynomial in quadrics]
    net = sum((a * h for a, h in zip(parameters, hessians)), S.zeros(22))
    minor_data, polynomials = [], []
    for selected_rows, selected_columns in MINORS:
        determinant = DomainMatrix.from_Matrix(
            net.extract(selected_rows, selected_columns)).det().as_expr()
        assert determinant
        polynomial = S.Poly(determinant, *parameters).monic().as_expr()
        polynomials.append(polynomial)
        minor_data.append({
            'rows': selected_rows, 'columns': selected_columns,
            'monic_determinant': str(polynomial),
        })
    charts = []
    for parameter in parameters:
        variables = [a for a in parameters if a != parameter]
        source = ('ring R=0,(' + ','.join(map(str, variables)) + '),dp;\n'
                  'ideal I=' + ','.join(singular_polynomial(
                      p.subs(parameter, 1), variables) for p in polynomials)
                  + ';\nideal G=std(I);\n'
                  'print("CHECK="+string(size(G))+";"+string(G[1]));\nquit;\n')
        result = subprocess.run([singular, '-q'], input=source,
                                capture_output=True, text=True, check=True)
        assert '?' not in result.stdout and 'error' not in result.stderr.lower(), (
            result.stdout, result.stderr)
        assert 'CHECK=1;1' in result.stdout, result.stdout
        charts.append({'nonzero_coordinate': str(parameter), 'ideal_is_unit': True})
    common_radical = S.Matrix.vstack(*hessians).nullspace()
    assert len(common_radical) == 1
    encoded_rows = [C.C.encode(row) for row in rows]
    return {
        'version': 'v0.23', 'date': '2026-12-07', 'field': 'Q',
        'base_parameters': [0, 0, 0], 'all_intrinsic_directions': 126,
        'normal_weight_one_dimension': 22, 'quadratic_equation_count': 3,
        'normal_basis_sha256': digest([C.C.encode(row) for row in normals]),
        'quadrics_sha256': digest(encoded_rows),
        'individual_Hessian_ranks': [h.rank() for h in hessians],
        'common_Hessian_radical': [[str(a) for a in row] for row in common_radical],
        'Hessian_minors': minor_data, 'projective_chart_unit_ideals': charts,
        'every_nonzero_Hessian_combination_rank_at_least': 7,
        'Jacobian_degeneracy_locus_dimension_at_most': 17,
        'first_obstruction_scheme_dimension': 19,
        'normal_geometrically_integral_complete_intersection': True,
        'Hilbert_series': '(1-t^2)^3/(1-t)^22', 'degree': 8,
        'geometry_uses_manuscript_incidence_and_Serre_proof': True,
        'full_higher_weight_ideal_not_classified': True,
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
    print('PASS: full 22-direction first obstruction net; uniform Hessian rank >=7; normal integral CI input.')
