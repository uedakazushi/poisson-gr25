#!/usr/bin/env python3
"""Certify the conic presentation of the full rational Poisson centres.

Recompute the complete cubic-Casimir certificate before checking the new
polynomial identities.  The conclusion about the full centre and geometric
generic fibres uses the characteristic-zero field argument in the manuscript.
No claim of rationality or a classification of exceptional fibres is made.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_kernel_casimirs as C

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/fivefold_casimir_field.json'


def compute():
    source = C.compute()
    assert source == json.loads(C.CERTIFICATE.read_text())
    A, B, Cc, D, E, a, b, t = S.symbols('A B C D E a b t')
    sections = [A*Cc-B**2, A*E-B*D, A, B*E-Cc*D,
                -Cc, B, -E, D, S.Integer(1)]
    F = A*Cc-(B-2)**2
    results = []
    for i, family in enumerate(source['families']):
        numerator = S.expand(sum(
            S.prod([a, b][j] for j in monomial)*sum(
                S.Rational(coefficient)*S.prod(sections[j] for j in indices)
                for indices, coefficient in terms)
            for monomial, terms in
            family['cubic_potential_by_parameter_and_section_monomials']))
        vertical = S.Poly(numerator, D, E)
        assert vertical.total_degree() == 2
        at_zero = S.expand(numerator.subs({A: 0, B: 0, Cc: 0}))
        expected = -(D*E+2*D-2*E)/8 if i < 2 else (
            D**2-2*D*E-10*D+4*E)/16
        assert S.expand(at_zero-expected) == 0
        fibre_at_zero = S.Poly(at_zero+64*t, D, E)
        coefficient = fibre_at_zero.coeff_monomial
        matrix = S.Matrix([
            [coefficient(D**2), coefficient(D*E)/2, coefficient(D)/2],
            [coefficient(D*E)/2, coefficient(E**2), coefficient(E)/2],
            [coefficient(D)/2, coefficient(E)/2, coefficient(1)]])
        determinant = S.factor(matrix.det())
        expected_det = -(128*t-1)/512 if i < 2 else -(64*t-1)/256
        assert S.expand(determinant-expected_det) == 0
        assert determinant != 0
        # These are polynomial identities in every family parameter.
        assert not (matrix.free_symbols & {a, b})
        assert F.subs({A: 0, B: 0, Cc: 0}) == -4
        results.append({
            'component': family['component'],
            'parameter_scope': family['parameters'],
            'vertical_degree': vertical.total_degree(),
            'numerator_at_A_B_C_zero': str(S.factor(at_zero)),
            'homogenized_conic_matrix_at_A_B_C_zero': [
                [str(v) for v in matrix.row(j)] for j in range(3)],
            'conic_determinant_at_A_B_C_zero': str(determinant),
            'nonzero_over_Q_t_independently_of_family_parameters': True,
        })
    return {
        'version': '0.26', 'date': '2026-12-07', 'field': 'Q',
        'input_certificate': str(C.CERTIFICATE.relative_to(ROOT)),
        'input_certificate_sha256': sha256(C.CERTIFICATE.read_bytes()).hexdigest(),
        'complete_Casimir_Jacobi_and_kernel_certificate_recomputed': True,
        'families': results,
        'field_tower': 'C(f) subset C(f)(A,B,C) subset C(Y5)',
        'generic_conic_geometrically_integral_uses_nonzero_determinant': True,
        'full_rational_Poisson_centre': 'C(f)',
        'relative_algebraic_closure_and_centre_use_manuscript_proof': True,
        'general_fibres_on_chart_F_nonzero_are_single_leaves_uses_proof': True,
        'exceptional_fibres_and_rationality_not_classified': True,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: full Casimir-field conic certificates for all three families')


if __name__ == '__main__':
    main()
