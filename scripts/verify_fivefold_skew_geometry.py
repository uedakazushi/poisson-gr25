#!/usr/bin/env python3
"""Rational Poisson charts, centres and leaves for the eight skew-torus families.

All eight displayed three-planes are read from their sole definition.  Seven
families have explicit algebraic Poisson torus charts on the stated parameter
opens.  The remaining family, and the beta=0 strata of families 6 and 7,
have an additive/logarithmic product chart.  The exact full-Euler identity
Q7(u,2w,w)=Q6(u,2w,w)=Q1(-2u,u,w) transfers every remaining stratum of
family 6 to family 7, including the rank-two and zero tensors.
Every inverse, all ten brackets, ranks,
kernel vectors and rational Darboux identities are checked symbolically.
Completeness of rational centres, analytic leaves and the obstruction to
rational Darboux pairs use the accompanying proofs, not finite searches.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_skew_torus as T
import verify_fivefold_rho_leaves as R

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_skew_geometry.json'


def zero(value):
    return S.cancel(value) == 0


def encode(matrix):
    return [[str(S.factor(value)) for value in row] for row in matrix.tolist()]


def skew_matrix(entries, n=5):
    result = S.zeros(n)
    for i, j, value in entries:
        result[i, j], result[j, i] = value, -value
    return result


def inverse_check(coordinates, inverse, old, target):
    assert all(zero(value.subs(inverse, simultaneous=True)-variable)
               for value, variable in zip(coordinates, target))
    forward = dict(zip(target, coordinates))
    assert all(zero(inverse[variable].subs(forward, simultaneous=True)-variable)
               for variable in old)


def bracket(matrix, variables, f, g):
    left = S.Matrix([S.diff(f, variable) for variable in variables])
    right = S.Matrix([S.diff(g, variable) for variable in variables])
    return S.factor((left.T*matrix*right)[0])


def torus_chart(number, old, parameters, target):
    a, b, c, d, e = old
    u, v, w = parameters
    A, B, X, H, L = target
    delta = a*c-b*b
    gamma = a*e-b*d
    xi = b*e-c*d
    beta = v-2*w
    if number in (2, 3, 4, 5):
        coefficient = v+3*w if number == 2 else beta
        N = u*delta-coefficient*d
        denominator = {
            2: b*gamma,
            3: u*delta**2-beta*b*gamma,
            4: delta*N+beta*b*gamma,
            5: a*xi,
        }[number]
        coordinates = S.Matrix([N/c, b, a*c/b**2, N/(a*c), N**2/denominator])
        rr = u*(X-1)-H*X
        last = {
            2: H**2*X**2/L+rr/coefficient,
            3: (u*X*(X-1)-H*X-H**2*X**2/L)/beta,
            4: (H**2*X**2/L-H*X**2+u*(X-1))/beta,
            5: H**2*X**2/L+X*rr/beta,
        }[number]
        inverse = {a: A/H, b: B, c: B**2*X*H/A,
                   d: B**2*rr/coefficient, e: B**3*H*last/A}
        values = {
            2: [4*w, coefficient, -coefficient, 0, coefficient],
            3: [v+2*w, beta, 0, beta, beta],
            4: [2*v, -2*beta, 3*beta, 2*beta, -2*beta],
            5: [4*w, 2*beta, -beta, 0, 2*beta],
        }[number]
        pairs = [(0, 1), (1, 2), (1, 3), (1, 4), (2, 3)]
        matrix = skew_matrix([(i, j, value) for (i, j), value in zip(pairs, values)])
        if number in (2, 5):
            kernel = S.Matrix([0, 0, 0, 0, 1])
            centre = 'C(L)'
            parameter_open = f'w*({coefficient}) != 0'
            theta = None
        else:
            theta = (v+2*w)/beta if number == 3 else v/beta
            kernel = S.Matrix([1, 0, 0, 0, theta])
            centre = 'C if theta not in Q; C(A^n*L^m) if theta=m/n in lowest terms'
            parameter_open = 'v-2*w != 0'
        domain = a*b*c*N*denominator
        auxiliary = {'N': str(N), 'P': str(denominator)}
    elif number in (6, 7):
        N = u*delta-beta*d
        denominator = u*c*delta+beta*xi if number == 6 else u*c*delta-beta*b*e
        coordinates = S.Matrix([a, b, delta/b**2, N/delta, a*denominator/(delta*N)])
        last = H*(X*(L-1)-1) if number == 6 else u*(X+1)-H*X*L
        inverse = {a: A, b: B, c: B**2*(X+1)/A,
                   d: B**2*X*(u-H)/beta, e: B**3*X*last/(beta*A)}
        values = ([v+2*w, 2*beta, beta, beta, -2*beta] if number == 6 else
                  [4*(v-w), -2*beta, beta, -2*beta, 2*beta])
        pairs = [(0, 1), (0, 2), (1, 3), (1, 4), (2, 4)]
        matrix = skew_matrix([(i, j, value) for (i, j), value in zip(pairs, values)])
        theta = 2*v/beta
        kernel = S.Matrix([1, 0, 0, theta, -1])
        centre = 'C if theta not in Q; C(A^n*H^m/L^n) if theta=m/n in lowest terms'
        parameter_open = 'v-2*w != 0'
        domain = a*b*delta*N*denominator
        auxiliary = {'N': str(N), 'P': str(denominator)}
    elif number == 8:
        coefficient = u-w
        N = v*d+coefficient*delta
        coordinates = S.Matrix([a, gamma/d, gamma/(a*e), v*d/N,
                                d**2*N/(coefficient*a**2*e**2)])
        inverse = {
            a: A, b: B*(1-X)/X,
            c: B**2*(L*(1-H)+(1-X)**2)/(A*X**2),
            d: coefficient*H*B**2*L/(v*X**2),
            e: coefficient*H*B**3*L/(v*A*X**3),
        }
        matrix = skew_matrix([
            (0, 1, 5*w-u), (0, 3, coefficient), (0, 4, 2*coefficient),
            (1, 2, -coefficient), (1, 4, -2*coefficient),
            (2, 3, -coefficient), (2, 4, -2*coefficient), (3, 4, 2*coefficient)])
        kernel = S.Matrix([0, 0, -2, -2, 1])
        centre = 'C(L/(X^2*H^2)) = C(N^3/Gamma^2)'
        theta = None
        parameter_open = 'v*w*(u-w) != 0'
        domain = a*d*e*gamma*N
        auxiliary = {'N': str(N)}
    else:
        raise ValueError(number)
    return coordinates, inverse, matrix, kernel, domain, {
        'family': number, 'parameter_open': parameter_open,
        'coordinates_A_B_X_H_L': list(map(str, coordinates)),
        'inverse': {str(var): str(value) for var, value in inverse.items()},
        'domain_nonzero_product': str(domain), 'target': 'Gm5_(A,B,X,H,L)',
        'auxiliary_polynomials': auxiliary,
        'constant_log_Poisson_matrix': encode(matrix),
        'complex_kernel_generator': list(map(str, kernel)),
        'theta': None if theta is None else str(theta),
        'full_rational_centre': centre,
        'rational_Darboux_pair': 'none, by iterated Laurent constant-term trace',
        'rational_parameter_leaves': 'Gm4, the fibres of the primitive monomial Casimir',
        'irrational_parameter_leaves': (None if theta is None else
            'analytically C x Gm3, Zariski dense in Y5'),
    }


def additive_chart(number, old, parameters, target):
    """Family 1, or family 6 specialized to v=2w with u != 0."""
    a, b, c, d, e = old
    u, v, w = parameters
    X, B, S0, L, Y = target
    delta, gamma = a*c-b*b, a*e-b*d
    xi = b*e-c*d
    if number == 1:
        ll = 2*d/delta-(u+2*v)*b*gamma/(v*delta**2)
        yy = -2*v*a*xi/(u*delta**2)
        DD = -v*L/u+(u+2*v)*Y/(2*v)
        ZZ = (S0-1)*(Y-v*L/u)
        eta, kappa = u, -2*v
        parameter_open = 'u*v != 0'
    elif number == 6:
        ll, yy = d/delta, a*xi/delta**2
        DD, ZZ = L, (S0-1)*(Y+L)
        eta, kappa = -u, -2*u
        parameter_open = 'v=2*w and u != 0'
    else:
        raise ValueError(number)
    coordinates = S.Matrix([delta/c, delta/b, a*c/b**2, ll, yy])
    inverse = {
        a: X*S0/(S0-1), b: B/(S0-1), c: B**2/(X*(S0-1)),
        d: DD*B**2/(S0-1), e: B**3*(DD+ZZ)/(X*S0*(S0-1)),
    }
    matrix = skew_matrix([(0, 1, 4*w*X*B), (1, 3, eta*B), (2, 4, kappa*S0)])
    darboux = [-L/(eta*B), B, -Y/(kappa*S0), S0]
    integral = X*S.exp(4*w*L/eta)
    return coordinates, inverse, matrix, darboux, integral, {
        'family': number, 'parameter_open': parameter_open,
        'coordinates_X_B_S_L_Y': list(map(str, coordinates)),
        'inverse': {str(var): str(value) for var, value in inverse.items()},
        'domain_nonzero_product': str(a*b*c*delta),
        'target': 'Gm_X x Gm_B x (A1 minus {0,1})_S x A1_L x A1_Y',
        'Poisson_matrix': encode(matrix),
        'commuting_rational_Darboux_pairs': [list(map(str, darboux[:2])), list(map(str, darboux[2:]))],
        'analytic_first_integral': str(integral),
        'full_rational_centre': 'C if w != 0; C(X) if w=0',
        'open_leaf_type': 'analytically A2 x Gm x (A1 minus {0,1})',
        'open_leaves': 'connected fibres of the displayed first integral',
        'leaf_Zariski_closure': 'Y5 if w != 0; the rational Casimir fibre if w=0',
    }


def compute():
    basis, _, _, _ = T.G.C.C.chart_model()
    a, b, c, d, e = old = S.symbols('a b c d e')
    u, v, w = parameters = S.symbols('u v w')
    aa, bb, tt, dd, zz = middle = S.symbols('aa bb tt dd zz')
    A, B, X, H, L = target = S.symbols('A B X H L')
    delta, gamma = a*c-b*b, a*e-b*d
    intermediate = S.Matrix([a, b, delta/b**2, d/delta, gamma/(b*delta)])
    middle_inverse = {a: aa, b: bb, c: bb**2*(tt+1)/aa,
                      d: dd*tt*bb**2, e: tt*bb**3*(zz+dd)/aa}
    inverse_check(intermediate, middle_inverse, old, middle)
    middle_jacobian = intermediate.jacobian(old)

    rows = T.three_planes(u, v, w)
    originals, middle_matrices, curves = {}, {}, {}
    for number, row in enumerate(rows, 1):
        curve = {i: value for i, value in zip(T.FIXED, row) if value != 0}
        curves[number] = curve
        original = R.chart_matrix(curve, basis, old).applyfunc(S.factor)
        originals[number] = original
        middle_matrices[number] = (middle_jacobian*original*middle_jacobian.T).applyfunc(
            lambda value: S.factor(value.subs(middle_inverse, simultaneous=True)))

    # Equality of the full projective tensors, with no localization or group
    # transformation. This includes every u,w, in particular the zero tensor.
    common_boundary = {
        6: {i: S.expand(value.subs(v, 2*w)) for i, value in curves[6].items()},
        7: {i: S.expand(value.subs(v, 2*w)) for i, value in curves[7].items()},
        1: {i: S.expand(value.subs({u: -2*u, v: u}, simultaneous=True))
            for i, value in curves[1].items()},
    }
    expected_boundary = {11: -2*u, 19: w, 21: u, 45: -2*w, 52: -5*w,
                         62: -w, 77: -w, 82: -3*w, 93: 2*w, 95: w}
    assert all(S.expand(row.get(i, 0)-expected_boundary.get(i, 0)) == 0
               for row in common_boundary.values() for i in range(126))
    boundary_certificate = {
        'identity': 'Q7(u,2*w,w)=Q6(u,2*w,w)=Q1(-2*u,u,w)',
        'coefficient_ring': 'Q[u,w]',
        'parameter_order': ['u', 'w'],
        'common_full_Euler_coordinates': [[i, str(value)]
                                           for i, value in sorted(expected_boundary.items())],
        'all_126_Euler_coordinates_verified_for_each_of_three_families': True,
        'no_parameter_inverted': True,
        'no_group_action_or_scalar_rescaling_required': True,
        'includes_u_w_both_zero': True,
    }

    charts = []
    for number in range(2, 9):
        coordinates, inverse, log_matrix, kernel, domain, record = torus_chart(
            number, old, parameters, target)
        inverse_check(coordinates, inverse, old, target)
        converted = coordinates.applyfunc(
            lambda value: S.factor(value.subs(middle_inverse, simultaneous=True)))
        jacobian = converted.jacobian(middle)
        transformed = jacobian*middle_matrices[number]*jacobian.T
        assert all(zero(transformed[i, j]-log_matrix[i, j]*converted[i]*converted[j])
                   for i, j in combinations(range(5), 2))
        assert all(zero(value) for value in log_matrix*kernel)
        selected = [1, 2, 3, 4] if number in (3, 4) else [0, 1, 2, 3]
        minor = S.factor(log_matrix.extract(selected, selected).det())
        expected = {2: 16*w**2*(v+3*w)**2, 3: (v-2*w)**4,
                    4: 16*(v-2*w)**4, 5: 64*w**2*(v-2*w)**2,
                    6: 4*(v-2*w)**4, 7: 4*(v-2*w)**4,
                    8: 16*w**2*(u-w)**2}[number]
        assert zero(minor-expected)
        record.update({'both_inverse_maps_verified': True, 'all_ten_brackets_verified': True,
                       'log_rank_four_minor_indices': selected, 'log_rank_four_minor': str(minor)})
        charts.append(record)

    # Three especially simple rational Casimirs, also in the original chart.
    beta = v-2*w
    casimirs = {
        2: (u*delta-(v+3*w)*d)**2/(b*gamma),
        5: (u*delta-beta*d)**2/(a*(b*e-c*d)),
        8: (v*d+(u-w)*delta)**3/gamma**2,
    }
    for number, function in casimirs.items():
        assert all(zero(value) for value in
                   originals[number]*S.Matrix([S.diff(function, variable) for variable in old]))

    additive = []
    AX, AB, AS, AL, AY = additive_target = S.symbols('X B S L Y')
    for number in (1, 6):
        coordinates, inverse, matrix, darboux, integral, record = additive_chart(
            number, old, parameters, additive_target)
        inverse_check(coordinates, inverse, old, additive_target)
        converted = coordinates.applyfunc(
            lambda value: S.factor(value.subs(middle_inverse, simultaneous=True)))
        jacobian = converted.jacobian(middle)
        source = middle_matrices[number]
        if number == 6:
            source = source.subs(v, 2*w)
        transformed = jacobian*source*jacobian.T
        expected = matrix.subs(dict(zip(additive_target, converted)), simultaneous=True)
        assert all(zero(value) for value in transformed-expected)
        assert bracket(matrix, additive_target, darboux[0], darboux[1]) == 1
        assert bracket(matrix, additive_target, darboux[2], darboux[3]) == 1
        assert all(bracket(matrix, additive_target, first, second) == 0
                   for first in darboux[:2] for second in darboux[2:])
        assert all(zero(value) for value in
                   matrix*S.Matrix([S.diff(integral, variable) for variable in additive_target]))
        minor = S.factor(matrix.extract([1, 2, 3, 4], [1, 2, 3, 4]).det())
        record.update({'both_inverse_maps_verified': True, 'all_ten_brackets_verified': True,
                       'two_Darboux_pairs_and_all_cross_brackets_verified': True,
                       'analytic_first_integral_checked_in_all_five_directions': True,
                       'rank_four_minor': str(minor)})
        additive.append(record)

    # The remaining beta=0 stratum of family 6: u=0, w != 0.
    rank_two = originals[6].subs({u: 0, v: 2*w})
    h1, h2, h3 = S.symbols('h1 h2 h3')
    rank_two_coordinates = S.Matrix([a, b, a*c/b**2, d/b**2, a*e/b**3])
    rank_two_target = a, b, h1, h2, h3
    rank_two_inverse = {a: a, b: b, c: h1*b**2/a, d: h2*b**2, e: h3*b**3/a}
    inverse_check(rank_two_coordinates, rank_two_inverse, old, rank_two_target)
    jj = rank_two_coordinates.jacobian(old)
    expected = skew_matrix([(0, 1, 4*w*a*b)])
    assert all(zero(value) for value in jj*rank_two*jj.T-expected)
    assert all(value == 0 for value in rank_two.subs(w, 0))

    sources = [Path(__file__), Path(T.__file__), Path(R.__file__), Path(T.G.C.C.__file__)]
    return {
        'date': '2026-12-08', 'version': 'v0.43', 'field': 'Q(u,v,w)',
        'direct_source_sha256': {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
                                 for path in sources},
        'sole_family_source': 'verify_fivefold_skew_torus.three_planes',
        'source_Euler_indices': T.FIXED,
        'original_chart_coordinate_order': list(map(str, old)),
        'all_eight_original_Poisson_matrices': {str(j): encode(matrix) for j, matrix in originals.items()},
        'intermediate_coordinate_order': list(map(str, middle)),
        'intermediate_coordinates': list(map(str, intermediate)),
        'intermediate_inverse': {str(var): str(value) for var, value in middle_inverse.items()},
        'intermediate_both_inverse_maps_verified': True,
        'seven_log_torus_charts': charts,
        'three_original_rational_Casimirs': {str(j): str(value) for j, value in casimirs.items()},
        'three_original_Casimirs_checked_in_all_five_directions': True,
        'additive_logarithmic_charts': additive,
        'families_6_7_common_boundary_full_Euler_identity': boundary_certificate,
        'family_6_rank_two_stratum': {
            'parameters': 'u=0, v=2*w, w != 0',
            'domain': 'a*b*c*d*e != 0',
            'coordinates': list(map(str, rank_two_coordinates)),
            'inverse': {str(var): str(value) for var, value in rank_two_inverse.items()},
            'Poisson_matrix': encode(expected),
            'both_inverse_maps_and_all_ten_brackets_verified': True,
            'full_rational_centre': 'C(a*c/b^2, d/b^2, a*e/b^3)',
            'open_leaves': 'Gm2, each joint Casimir fibre',
            'rational_Darboux_pair': 'none, by Laurent constant-term trace',
        },
        'family_6_zero_parameter': {
            'parameters': 'u=v=w=0', 'Poisson_tensor': '0',
            'full_rational_centre': 'C(a,b,c,d,e)', 'leaves': 'points',
        },
        'family_6_all_parameters_covered_for_rational_centre_and_Darboux_existence': True,
        'family_7_all_parameters_covered_for_rational_centre_and_Darboux_existence': True,
        'family_7_beta_zero_geometry_equals_family_6_for_all_u_w': True,
        'families_with_all_parameter_strata_covered': [6, 7],
        'centres_leaves_and_Darboux_completeness_use_manuscript_proofs': True,
        'projective_boundary_leaves_not_classified': True,
        'excluded_parameter_strata_of_other_families_not_classified': True,
        'families_with_remaining_excluded_parameter_strata': [1, 2, 3, 4, 5, 8],
        'formal_proof_assistant_not_used': True,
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
    print('PASS: eight skew-torus geometries; seven log charts; full Euler boundary identity and all parameter strata of families 6 and 7.')
