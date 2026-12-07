#!/usr/bin/env python3
"""Exact polynomial product form and full rational centre of the rho family.

All identities are checked over Q(lambda), from the full Euler model.
The manuscript proves completeness of the rational centre and of the
symplectic-leaf list on the displayed affine chart; no boundary-leaf
classification on the projective fivefold is asserted.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_fivefold_cubic_thickness as T

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_rho_leaves.json'


def chart_matrix(row, basis, variables):
    bivector = T.V.combine(row, basis)
    assert T.exact_zero(T.P.linearized(bivector, bivector))
    matrix = S.zeros(5)
    for (i, j), polynomial in zip(T.P.pairs, bivector):
        if j >= 5:
            assert not polynomial
            continue
        assert all(m[5] == 0 for m in polynomial)
        value = S.factor(sum((v if isinstance(v, S.Basic) else S.Rational(str(v)))*S.prod(x**k for x, k in zip(variables, m[:5]))
                             for m, v in polynomial.items()))
        matrix[i, j], matrix[j, i] = value, -value
    return matrix


def compute():
    E, _, _, _ = T.R.W.C.chart_model()
    lam = S.symbols('lambda')
    a, b, c, d, e = variables = S.symbols('a b c d e')
    row = T.family(lam)
    matrix = chart_matrix(row, E, variables)
    alpha = (2*lam+1)/32
    beta = (2*lam+1)/(64*lam)
    kappa = (2*lam+1)**2/(8*lam)
    AA, BB, CC = a+alpha*d*d, b+d*e/16, c+beta*e*e
    coordinates = S.Matrix([AA, BB, CC, d, e])
    jacobian = coordinates.jacobian(variables)
    assert jacobian.det() == 1
    transformed = jacobian*matrix*jacobian.T
    expected = S.zeros(5)
    for i, j, value in [(0, 1, AA), (0, 2, 2*kappa*BB), (1, 2, CC), (3, 4, -8)]:
        expected[i, j], expected[j, i] = value, -value
    assert all(S.cancel(v) == 0 for v in transformed-expected)
    h = S.expand(AA*CC-kappa*BB**2)
    assert all(S.cancel(v) == 0 for v in matrix*S.Matrix([S.diff(h, x) for x in variables]))
    assert S.Poly(h, *variables).total_degree() == 3
    sections = [a*c-b*b, a*e-b*d, a, b*e-c*d, -c, b, -e, d, S.Integer(1)]
    quadratic_terms = {(0, 8): S.Integer(1), (5, 5): 1-kappa,
                       (3, 7): -alpha, (1, 6): -beta}
    numerator = sum(v*sections[i]*sections[j] for (i, j), v in quadratic_terms.items())
    assert S.cancel(numerator-h) == 0
    A, B, C, D, E2, H = S.symbols('A B C D E H')
    inverse = {a: A-alpha*D**2, b: B-D*E2/16, c: C-beta*E2**2, d: D, e: E2}
    assert all(S.cancel(v.subs(inverse, simultaneous=True)-x) == 0
               for v, x in zip(coordinates, [A, B, C, D, E2]))
    assert S.cancel(h.subs(inverse, simultaneous=True)-(A*C-kappa*B**2)) == 0
    assert S.cancel((A*C-kappa*B**2).subs(C, (H+kappa*B**2)/A)-H) == 0
    assert S.cancel(h.subs(lam, -S.Rational(1, 2))-a*c) == 0
    # The rank-two locus of the product is A=B=C=0 if kappa != 0,
    # and A=C=0 if kappa == 0; the symplectic (d,e) factor never vanishes.
    assert S.factor(kappa) == (2*lam+1)**2/(8*lam)
    representatives = []
    for name, value, extras, multiplicity in [('p3', S.Integer(1), {35: 2, 67: 1}, 2),
                                            ('p4', S.Rational(3, 2), {70: 1}, 1)]:
        rr = T.family(value)
        for i, v in extras.items():
            rr[i] = rr.get(i, 0)+v
        mm = chart_matrix(rr, E, variables)
        kk = kappa.subs(lam, value)
        if name == 'p3':
            aa = a+3*d*d/32
            bb = b+d*e/16+a*d/4+d**3/64
            cc = c+3*e*e/64+a*e/8+3*bb*d/8-3*aa*d*d/64+3*d**4/4096+aa**2/12
            extra = a**3/12+a*a*e/8-3*a*b*d/16
        else:
            aa, bb, cc = a+d*d/8, b+d*e/16, c-a/2+e*e/24
            extra = -a*a/2-a*d*d/16
        yy = S.Matrix([aa, bb, cc, d, e])
        jj = yy.jacobian(variables)
        assert jj.det() == 1
        nn = S.zeros(5)
        for i, j, v in [(0, 1, aa), (0, 2, 2*kk*bb), (1, 2, cc), (3, 4, -8)]:
            nn[i, j], nn[j, i] = v, -v
        assert all(S.cancel(v) == 0 for v in jj*mm*jj.T-nn)
        hh = S.expand(aa*cc-kk*bb*bb)
        assert S.cancel(hh-h.subs(lam, value)-extra) == 0
        assert all(S.cancel(v) == 0 for v in mm*S.Matrix([S.diff(hh, x) for x in variables]))
        # Triangular inverses are polynomial: first a, then b, then c.
        ia = S.solve(aa-A, a)[0]
        ib = S.solve((bb-B).subs(a, ia), b)[0]
        ic = S.solve((cc-C).subs({a: ia, b: ib}, simultaneous=True), c)[0]
        inverse_extra = {a: ia, b: ib, c: ic}
        assert all(S.cancel(v.subs(inverse_extra, simultaneous=True)-w) == 0
                   for v, w in zip([aa, bb, cc], [A, B, C]))
        representatives.append({
            'name': name, 'component_generic_multiplicity': multiplicity,
            'Euler_coordinates': [[i, str(v)] for i, v in sorted(rr.items())],
            'polynomial_coordinates': [str(S.expand(v)) for v in yy],
            'polynomial_inverse_verified': True, 'kappa': str(kk),
            'Casimir_original_coordinates': str(S.factor(hh)),
            'Casimir_correction_to_q_lambda': str(extra),
            'global_numerator_section_degree': 3,
            'full_rational_center_uses_proof': 'C(h)',
            'dense_open_of_general_leaf': 'Gm x A3',
        })
    negative_row = T.family(S.Integer(-1))
    for i, v in {91: 1, 42: -3, 75: S.Rational(1, 32),
                 43: -S.Rational(1, 16), 73: S.Rational(1, 16)}.items():
        negative_row[i] = negative_row.get(i, 0)+v
    negative_matrix = chart_matrix(negative_row, E, variables)
    FF, LL = b*e-c*d+8, c+e*e/64
    hh = S.cancel(h.subs(lam, -1)/FF**2)
    gradient = S.Matrix([S.diff(hh, x) for x in variables])
    assert all(S.cancel(v) == 0 for v in negative_matrix*gradient)
    for j in range(5):
        i, k2, l, n = [i for i in range(5) if i != j]
        pfaffian = (-1)**j*(negative_matrix[i, k2]*negative_matrix[l, n]
                           -negative_matrix[i, l]*negative_matrix[k2, n]
                           +negative_matrix[i, n]*negative_matrix[k2, l])
        assert S.cancel(pfaffian+FF**4*gradient[j]/8) == 0
    inverse_a = (H*FF**2-b*b/8-b*d*e/64+c*d*d/32)/LL
    assert S.cancel(hh.subs(a, inverse_a)-H) == 0
    assert S.cancel(hh-numerator.subs(lam, -1)/(sections[3]+8*sections[8])**2) == 0
    return {
        'version': '0.27', 'date': '2026-12-07', 'field': 'Q(lambda)',
        'parameter_scope': 'lambda != 0, including lambda = -1/2 and 1/2',
        'full_Euler_Jacobi_verified': True,
        'chart_brackets': [[i, j, str(matrix[i, j])] for i in range(5) for j in range(i+1, 5) if matrix[i, j] != 0],
        'polynomial_coordinates': [str(v) for v in coordinates],
        'coordinate_Jacobian_determinant': 1,
        'kappa': str(kappa),
        'product_brackets': ['{A,B}=A', '{A,C}=2*kappa*B', '{B,C}=C', '{d,e}=-8'],
        'Casimir_in_original_coordinates': str(S.factor(h)),
        'Casimir_normal_form': 'h=A*C-kappa*B^2',
        'quadratic_section_numerator_coefficients': [[list(ij), str(S.factor(v))] for ij, v in sorted(quadratic_terms.items())],
        'global_Casimir': 'quadratic_section / s8^2',
        'rational_coordinate_field': 'C(h)(A,B,d,e), C=(h+kappa*B^2)/A',
        'full_rational_center_uses_manuscript_proof': 'C(h)',
        'general_fiber_dense_open': 'Gm x A3',
        'nonzero_fibers_are_single_four_dimensional_chart_leaves': True,
        'kappa_nonzero_zero_fiber_leaves': ['(quadratic cone minus its vertex) x A2', 'vertex x A2'],
        'lambda_minus_half_zero_fiber_leaves': ['A=0,C!=0 x A2', 'C=0,A!=0 x A2', 'A=C=0,B=constant x A2'],
        'chart_leaf_classification_uses_manuscript_proof': True,
        'projective_boundary_leaves_not_classified': True,
        'additional_fifteen_dimensional_component_representatives': representatives,
        'rational_Darboux_coordinates': ['A', 'B/A', 'd', '-e/8', 'h'],
        'rational_Darboux_brackets': ['{A,B/A}=1', '{d,-e/8}=1'],
        'negative_resonance_component': {
            'Euler_coordinates': [[i, str(v)] for i, v in sorted(negative_row.items())],
            'F': str(FF), 'L': str(LL), 'Casimir': str(S.factor(hh)),
            'Pfaffian_one_form': '-F^4*dh/8',
            'rational_inverse_a': str(inverse_a),
            'rational_coordinate_field': 'C(h)(b,c,d,e)',
            'full_rational_center_uses_proof': 'C(h)',
            'global_Casimir': 'Q_lambda=-1 / (s3+8*s8)^2',
            'all_fibers_on_F_L_nonzero': 'one smooth rational four-dimensional leaf',
            'other_chart_and_projective_boundary_leaves_not_classified': True,
        },
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: rho-family polynomial product, quadratic-section Casimir, full centre C(h) and chart leaves.')
