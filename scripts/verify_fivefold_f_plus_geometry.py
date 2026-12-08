#!/usr/bin/env python3
"""Uniform affine Poisson geometry of the doubled F+ component's curve.

For every t != 0,1, reconstruct q_+(t) from its sole Euler definition and
check one linear Poisson model on the entire standard affine five-space.
Then verify the rational product chart, every rank stratum, and the analytic
first-integral identities for all leaves in that chart.  Completeness of the
rational centre and of the leaf lists uses the accompanying proofs, not a
bounded-degree search.  This does not classify the projective boundary or
the full global G/H isomorphism relation on the family.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_f_plus_local as F
import verify_fivefold_rho_leaves as R

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_f_plus_geometry.json'


def zero(value):
    return S.cancel(value) == 0


def encode(matrix):
    return [[str(S.factor(value)) for value in row] for row in matrix.tolist()]


def pfaffian4(matrix, indices):
    i, j, k, l = indices
    return S.factor(matrix[i, j]*matrix[k, l]
                    - matrix[i, k]*matrix[j, l]
                    + matrix[i, l]*matrix[j, k])


def casimir_identity(matrix, variables, function):
    return all(zero(value) for value in
               matrix*S.Matrix([S.diff(function, v) for v in variables]))


def compute():
    basis, weights, _, _ = F.G.C.C.chart_model()
    t = S.Symbol('t')
    r = t-1
    a, b, c, d, e = old = S.symbols('a b c d e')
    x, s, B, Q, z = normal = S.symbols('x s B Q z')
    row = F.curve(t)
    polynomial_tensor = F.polynomial_tensor(row, 2*r, t, basis)
    assert not any(F.P.linearized(polynomial_tensor, polynomial_tensor))
    original = R.chart_matrix(row, basis, old)
    assert all(S.Poly(v, *old).total_degree() <= 1 for v in original)
    present_weights = sorted({weights[i] for i in row})
    assert present_weights == [0, 1]

    coordinates = S.Matrix([
        a, (r*d+e+b)/t, b, (2*r*(d-e)-(r-1)*b)/t, r*a-c])
    inverse = {
        a: x, b: B, c: r*x-z,
        d: s+(Q-B)/(2*r), e: s-(Q+B)/2,
    }
    assert all(zero(value.subs(inverse, simultaneous=True)-v)
               for value, v in zip(coordinates, normal))
    forward = dict(zip(normal, coordinates))
    assert all(zero(value.subs(forward, simultaneous=True)-v)
               for v, value in inverse.items())
    jac = coordinates.jacobian(old)
    assert zero(jac.det()+2*r/t)
    matrix = (jac*original*jac.T).applyfunc(
        lambda v: S.factor(v.subs(inverse, simultaneous=True)))
    expected = S.zeros(5)
    for i, j, value in [
            (0, 1, 1), (0, 2, 2*B), (0, 4, 2*z),
            (1, 2, -B), (1, 3, Q), (2, 3, z)]:
        expected[i, j], expected[j, i] = value, -value
    assert all(zero(value) for value in matrix-expected)
    assert t not in set().union(*(v.free_symbols for v in matrix))

    y, p = S.symbols('y p')
    target = x, y, p, Q, z
    rational = S.Matrix([x, s-B*Q/z, B/z, Q, z])
    rational_inverse = {x: x, s: y+p*Q, B: p*z, Q: Q, z: z}
    assert all(zero(value.subs(rational_inverse, simultaneous=True)-v)
               for value, v in zip(rational, target))
    rational_forward = dict(zip(target, rational))
    assert all(zero(value.subs(rational_forward, simultaneous=True)-v)
               for v, value in rational_inverse.items())
    jj = rational.jacobian(normal)
    rational_matrix = (jj*matrix*jj.T).applyfunc(S.factor)
    product_matrix = S.zeros(5)
    for i, j, value in [(0, 1, 1), (2, 3, 1), (0, 4, 2*z)]:
        product_matrix[i, j], product_matrix[j, i] = value, -value
    assert all(zero(value) for value in rational_matrix-product_matrix)
    assert zero(jj.det()-1/z)
    assert product_matrix.extract([0, 1, 2, 3], [0, 1, 2, 3]).det() == 1
    dense_integral = z*S.exp(-2*y)
    assert casimir_identity(product_matrix, target, dense_integral)

    lam = S.Symbol('lambda', nonzero=True)
    scalar_normalization = S.diag(1/lam, 1, 1/lam, 1, 1)
    assert all(zero(v) for v in
               scalar_normalization*(lam*product_matrix)*scalar_normalization.T
               - product_matrix)

    pfaffians = {','.join(map(str, ii)): pfaffian4(matrix, ii)
                 for ii in combinations(range(5), 4)}
    assert list(pfaffians.values()) == [z-2*B*Q, -2*B*z, 2*Q*z, 2*z**2, 0]
    # Exact rank-two degeneracy ideal, distinct from the parameter-space
    # nonreduced structure proved in verify_fivefold_f_plus_local.py.
    generators = [z-2*B*Q, B**2*Q, B*Q**2]
    gb_pfaffian = S.groebner(list(pfaffians.values()), z, B, Q)
    gb_compact = S.groebner(generators, z, B, Q)
    assert gb_pfaffian == gb_compact
    assert all(zero(value) for value in matrix[4, :].subs(z, 0))

    divisor_matrix = matrix.extract([0, 1, 2, 3], [0, 1, 2, 3]).subs(z, 0)
    assert zero(divisor_matrix.det()-4*B**2*Q**2)
    b_zero_matrix = matrix.extract([0, 1, 3], [0, 1, 3]).subs({B: 0, z: 0})
    q_zero_matrix = matrix.extract([0, 1, 2], [0, 1, 2]).subs({Q: 0, z: 0})
    b_zero_integral = Q*S.exp(x)
    q_zero_integral = B*S.exp(-x-2*s)
    assert casimir_identity(b_zero_matrix, (x, s, Q), b_zero_integral)
    assert casimir_identity(q_zero_matrix, (x, s, B), q_zero_integral)
    assert matrix.extract([0, 1], [0, 1]) == S.Matrix([[0, 1], [-1, 0]])
    # The ideals defining all three boundary strata are Poisson ideals.
    for i in [2, 4]:
        assert all(zero(v) for v in matrix[i, :].subs({B: 0, z: 0}))
    for i in [3, 4]:
        assert all(zero(v) for v in matrix[i, :].subs({Q: 0, z: 0}))
    for i in [2, 3, 4]:
        assert all(zero(v) for v in matrix[i, :].subs({B: 0, Q: 0, z: 0}))

    # At t=0 the previously classified F resonance has a nonconstant rational
    # Casimir.  This check records why the new centre theorem excludes t=0.
    resonance_casimir = (a+c)/(2*(a+2*b+c)*(b-d+e))
    assert casimir_identity(original.subs(t, 0), old, resonance_casimir)
    assert any(not zero(S.diff(resonance_casimir, v)) for v in old)
    F.G.A.equal(F.curve(0), F.G.family('F', 1, -S.Rational(3, 2)))

    sources = [Path(__file__), Path(F.__file__), Path(R.__file__),
               Path(F.G.C.C.__file__)]
    return {
        'date': '2026-12-08', 'version': 'v0.42',
        'field': 'Q(t)', 'parameter_domain': 't*(t-1) != 0',
        'direct_source_sha256': {
            str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
            for path in sources},
        'sole_Euler_curve_source': 'verify_fivefold_f_plus_local.curve',
        'full_Euler_Jacobi_identity_verified': True,
        'Euler_weights': present_weights,
        'original_affine_Poisson_matrix': encode(original),
        'linear_coordinates_x_s_B_Q_z': list(map(str, coordinates)),
        'linear_inverse': {str(v): str(value) for v, value in inverse.items()},
        'linear_Jacobian_determinant': str(S.factor(jac.det())),
        'linear_Poisson_matrix': encode(matrix),
        'whole_standard_affine_chart_isomorphism': True,
        'normal_model_independent_of_t': True,
        'rational_coordinates_x_y_p_Q_z': list(map(str, rational)),
        'rational_inverse': {str(v): str(value)
                             for v, value in rational_inverse.items()},
        'rational_domain': 'z != 0',
        'rational_target': 'A4_(x,y,p,Q) x Gm_z',
        'rational_Poisson_matrix': encode(product_matrix),
        'both_coordinate_changes_and_both_inverses_verified': True,
        'all_ten_brackets_verified_for_each_change': True,
        'commuting_rational_Darboux_pairs': [['x', 'y'], ['p', 'Q']],
        'full_rational_centre': 'C',
        'centre_completeness_uses_polynomial_eigenvector_proof': True,
        'scalar_normalization_on_dense_open': {
            'nonzero_scalar': 'lambda', 'coordinates': ['x/lambda', 'y', 'p/lambda', 'Q', 'z'],
            'all_brackets_verified': True},
        'principal_four_by_four_Pfaffians': {
            key: str(value) for key, value in pfaffians.items()},
        'rank_two_degeneracy_ideal': list(map(str, generators)),
        'rank_two_reduced_locus': 'z = B*Q = 0',
        'rank_zero_locus': 'empty',
        'affine_leaf_strata': [
            {'stratum': 'z != 0', 'rank': 4, 'first_integral': str(dense_integral),
             'leaf': 'A4 analytically', 'parameter': 'nonzero constant',
             'Zariski_closure': 'entire affine A5'},
            {'stratum': 'z = 0, B*Q != 0', 'rank': 4,
             'leaf': 'one algebraic A2 x Gm2', 'Zariski_closure': 'z = 0'},
            {'stratum': 'z = B = 0, Q != 0', 'rank': 2,
             'first_integral': str(b_zero_integral), 'leaf': 'A2 analytically',
             'parameter': 'nonzero constant', 'Zariski_closure': 'z = B = 0'},
            {'stratum': 'z = Q = 0, B != 0', 'rank': 2,
             'first_integral': str(q_zero_integral), 'leaf': 'A2 analytically',
             'parameter': 'nonzero constant', 'Zariski_closure': 'z = Q = 0'},
            {'stratum': 'z = B = Q = 0', 'rank': 2,
             'leaf': 'one algebraic A2', 'Zariski_closure': 'z = B = Q = 0'},
        ],
        'all_first_integral_identities_verified': True,
        'leaf_completeness_and_density_use_manuscript_proofs': True,
        'excluded_t_zero_rational_Casimir': str(resonance_casimir),
        'excluded_t_zero_Casimir_identity_verified': True,
        'projective_boundary_leaves_not_classified': True,
        'full_global_G_H_isomorphism_relation_not_determined': True,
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
    print('PASS: F+ uniform affine model, rational Darboux chart, rank strata and leaf identities.')
