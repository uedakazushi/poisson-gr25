#!/usr/bin/env python3
"""Rational normal forms, full centres, and rational leaves of the k=1 L/V orbits.

The exact symplectic changes of basis are read from the full-stabilizer
certificate and their actions on all 126 Euler coefficients are checked again.
Each actual Poisson tensor satisfies the complete intrinsic Jacobi identity.
Both coordinate maps and inverses, all brackets, the rank determinants, and
the V Darboux pair are exact identities over Q(sqrt(2)).  Fullness of the
centres and connectedness of the displayed fibres use the manuscript proof.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_fivefold_rho_leaves as R
import verify_fivefold_rho_stabilizers as A


ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_one_leaves.json'
SOURCE = ROOT/'certificates/fivefold_one_stabilizers.json'


def zero(value):
    return S.cancel(S.expand(value)) == 0


def matrix_encode(matrix):
    return [[str(S.factor(x)) for x in row] for row in matrix.tolist()]


def check_coordinates(matrix, variables, coordinates, target, inverse, expected):
    jacobian = S.Matrix(coordinates).jacobian(variables)
    transformed = jacobian*matrix*jacobian.T
    substitution = dict(zip(target, coordinates))
    assert all(zero(transformed[i,j]-expected[i,j].subs(
        substitution, simultaneous=True)) for i in range(5) for j in range(5))
    assert all(zero(f.subs(inverse, simultaneous=True)-y)
               for f,y in zip(coordinates, target))
    assert all(zero(inverse[x].subs(substitution, simultaneous=True)-x)
               for x in variables)


def compute():
    source = json.loads(SOURCE.read_text())
    positive = json.loads((ROOT/'certificates/fivefold_one_positive.json').read_text())
    samples = {x['name']: x for x in positive['samples']}
    E, _, _, _ = R.T.R.W.C.chart_model()
    a,b,c,d,e = variables = S.symbols('a b c d e')
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    matrices, reports = {}, {}
    for name in ('flat', 'veronese'):
        data = source['representatives'][name]
        assert data['source_Euler_coordinates'] == samples[name]['Euler_coordinates']
        original = {i:S.Rational(v) for i,v in data['source_Euler_coordinates']}
        row = {i:S.sympify(v) for i,v in data['canonical_Euler_coordinates']}
        Q = S.Matrix([[S.sympify(x) for x in line]
                      for line in data['symplectic_change_of_basis']])
        assert Q.T*omega*Q == omega and Q.det() == 1
        A.equal(A.pullback(Q, original, S.Integer(1)), row)
        matrices[name] = R.chart_matrix(row, E, variables)
        reports[name] = {
            'component': 'C^{1,L}_{15}' if name == 'flat' else 'C^{1,V}_{15}',
            'canonical_Euler_coordinates': data['canonical_Euler_coordinates'],
            'symplectic_conjugation_all_126_Euler_coefficients_rechecked': True,
            'complete_intrinsic_Euler_Jacobi_identity': True,
            'canonical_chart_matrix': matrix_encode(matrices[name]),
        }

    # L: a nondegenerate logarithmic product after one scalar rescaling.
    kappa = 16*S.sqrt(2)
    matrix = matrices['flat']/S.sqrt(2)
    t = (c+2*a)/b
    F = kappa*a+d*e
    h = (2*d*d-t*d*e+e*e)/a-kappa*t
    B = b*F/d**2
    H, X, Y, D, Z = target = S.symbols('h x y delta z')
    coordinates = [h,a,B,d,F]
    inverse_e = (Z-kappa*X)/D
    inverse_b = Y*D**2/Z
    inverse_t = (2*D**2+inverse_e**2-X*H)/Z
    inverse = {a:X, b:inverse_b, c:inverse_b*inverse_t-2*X,
               d:D, e:inverse_e}
    expected = S.zeros(5)
    expected[1,2], expected[2,1] = 2*X*Y, -2*X*Y
    expected[3,4], expected[4,3] = -D*Z, D*Z
    check_coordinates(matrix, variables, coordinates, target, inverse, expected)
    rank_determinant = S.factor(expected[1:5,1:5].det())
    assert rank_determinant == 4*X**2*Y**2*D**2*Z**2
    reports['flat'].update({
        'scalar_normalization': 'canonical_tensor/sqrt(2)',
        'kappa': str(kappa),
        'auxiliary_t': str(t),
        'auxiliary_F': str(F),
        'coordinates_h_x_y_delta_z': list(map(str,coordinates)),
        'inverse': [[str(x),str(inverse[x])] for x in variables],
        'source_open': 'a*b*d*(kappa*a+d*e) != 0',
        'target_open': 'A1_h times Gm_(x,y,delta,z)^4',
        'Poisson_matrix_in_target_coordinates': matrix_encode(expected),
        'all_forward_brackets_and_two_inverse_compositions_checked': True,
        'relative_rank_four_determinant': str(rank_determinant),
        'full_rational_centre': 'C(h)',
        'every_displayed_h_fibre': 'a single Gm^4 symplectic leaf on the open',
        'rational_Darboux_pair': False,
        'no_Darboux_pair_uses': 'logarithmic Laurent-series constant-term proof',
    })

    # V: a rational centre and an additive Darboux pair.
    matrix = matrices['veronese']
    t = a/c
    v = (d-t)/e
    discriminant = v*v-t
    h = ((d-t)**2-t*e*e)/(c+1)+16*t-t*t
    H,T,V,Eb,Bb = target = S.symbols('h t v epsilon beta')
    coordinates = [h,t,v,e,b]
    Delta = V*V-T
    N = H-16*T+T*T
    inverse_c = Eb**2*Delta/N-1
    inverse = {a:T*inverse_c, b:Bb, c:inverse_c, d:T+V*Eb, e:Eb}
    expected = S.zeros(5)
    for i,j,entry in [
        (1,2,Delta),
        (1,3,-V*Eb),
        (2,3,Eb*((8-T)*Delta/N-S.Rational(1,2))),
        (3,4,-inverse_c*Eb/2),
    ]:
        expected[i,j], expected[j,i] = entry,-entry
    check_coordinates(matrix, variables, coordinates, target, inverse, expected)
    rank_determinant = S.factor(expected[1:5,1:5].det())
    assert zero(rank_determinant-Delta**2*inverse_c**2*Eb**2/4)
    dar_x, dar_y = Delta, -V/Delta
    bracket = (S.Matrix([dar_x]).jacobian(target)*expected*
               S.Matrix([dar_y]).jacobian(target).T)[0]
    assert zero(bracket-1)
    # For every complex h, the fibre is a nonempty principal open in A4.
    # The excluded polynomial is never the zero polynomial in t,v,epsilon,beta:
    # its highest epsilon coefficient is D^2*N, whose t^2*v^4 coefficient is 1.
    open_polynomial = Eb*Delta*N*(Eb**2*Delta-N)
    highest_epsilon = S.Poly(open_polynomial,Eb).coeff_monomial(Eb**3)
    assert S.Poly(highest_epsilon,T,V).coeff_monomial(T**2*V**4) == 1
    reports['veronese'].update({
        'coordinates_h_t_v_epsilon_beta': list(map(str,coordinates)),
        'inverse': [[str(x),str(inverse[x])] for x in variables],
        'auxiliary_D': str(Delta),
        'auxiliary_N': str(N),
        'source_open': 'c*(c+1)*e*((d-a/c)^2/e^2-a/c) != 0',
        'target_open': str(S.factor(open_polynomial))+' != 0',
        'Poisson_matrix_in_target_coordinates': matrix_encode(expected),
        'all_forward_brackets_and_two_inverse_compositions_checked': True,
        'relative_rank_four_determinant': str(rank_determinant),
        'every_h_fibre_nonempty_principal_open_in_A4': True,
        'nonzero_excluded_polynomial_coefficient_uniform_in_h': 'epsilon^3*t^2*v^4: 1',
        'full_rational_centre': 'C(h)',
        'every_displayed_h_fibre': 'a single smooth rational symplectic leaf on the open',
        'Darboux_pair_in_target_coordinates': [str(dar_x),str(dar_y)],
        'Darboux_pair_bracket_exactly_one': True,
    })
    return {
        'version': '0.32', 'date': '2026-12-08', 'field': 'Q(sqrt(2))',
        'source_certificate': str(SOURCE.relative_to(ROOT)),
        'intrinsic_Euler_dimension': len(E),
        'representatives': reports,
        'full_centres_use': 'purely transcendental degree-four extension of C(h) and invertible relative Poisson matrix',
        'all_fibres_on_each_displayed_open_connected_uses': 'nonempty irreducible complex smooth principal opens',
        'general_component_scope_uses': 'the certified dense H orbits of L and V',
        'general_leaf_closures_for_both': 'rational fourfolds',
        'L_and_V_generically_birationally_Poisson_nonisomorphic': True,
        'birational_nonisomorphism_invariant': 'existence of rational f,g with {f,g}=1',
        'boundary_leaves_not_classified': True,
        'formal_proof_assistant_not_used': True,
    }


def main():
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: L/V rational normal forms, full centres, rational leaves, and Darboux separation')


if __name__ == '__main__':
    main()
