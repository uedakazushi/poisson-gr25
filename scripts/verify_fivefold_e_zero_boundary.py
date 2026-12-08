#!/usr/bin/env python3
"""Exact identities for the rank-four constant boundary of Omega8.

The classification and full-transporter argument are proved in the manuscript.
This verifier checks the global L actions, all normal-form restrictions, the
uniform infinitesimal ranks, the matrices used to recover translations, and
independent full-G orbit ranks at normal forms.  It does not infer a full-group
classification from Lie ranks alone.  Rank-two zero-horizontal tensors and the
full local Poisson ideals are outside the assertion.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_e_zero_constants as C

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/fivefold_e_zero_boundary.json'
PAIRS = list(combinations(range(5), 2))


def matrix(entries):
    q = S.zeros(5)
    for i, j, value in entries:
        q[i, j], q[j, i] = value, -value
    return q


def linear(g, lam=1):
    result = C.K.linear_chart_GL2(g)
    result[3:5, 3:5] = lam * g
    return result


def shear(s, t):
    result = S.eye(5)
    result[3, 0] = result[4, 1] = s
    result[3, 1] = result[4, 2] = t
    return result


def zero_matrix(B, h=0):
    q = S.zeros(5)
    q[:3, 3:] = B
    q[3:, :3] = -B.T
    q[3, 4], q[4, 3] = h, -h
    return q


def nil_matrix(z, gamma, h):
    return matrix([(0, 1, 1), (0, 4, z), (1, 4, gamma), (3, 4, h)])


def equal(a, b):
    assert a.shape == b.shape
    assert all(S.cancel(x) == 0 for x in a - b)


def minors(a, size=2):
    return [S.factor(a[list(rows), list(cols)].det())
            for rows in combinations(range(a.rows), size)
            for cols in combinations(range(a.cols), size)]


def strings(a):
    return [[str(x) for x in a.row(i)] for i in range(a.rows)]


def nilpotent_action():
    D, E, F, gamma, J, s, t = S.symbols('D E F gamma J s t')
    q = matrix([(0, 1, 1), (0, 3, D), (0, 4, E), (1, 3, F),
                (1, 4, gamma), (3, 4, J)])
    sh = shear(s, t)
    moved = sh * q * sh.T
    expected = matrix([(0, 1, 1), (0, 3, D+t), (0, 4, E+s),
        (1, 3, F-s), (1, 4, gamma),
        (3, 4, J+s*s+s*(E-F)+t*gamma)])
    equal(moved, expected)
    equal(moved.subs({s: F, t: -D}), nil_matrix(E+F, gamma, J+E*F-D*gamma))
    p, r, lam, z, h = S.symbols('p r lambda z h', nonzero=True)
    gl = linear(S.Matrix([[p, r], [0, p**-3]]), lam)
    moved = gl * nil_matrix(z, gamma, h) * gl.T
    renormalize = shear(moved[1, 3], -moved[0, 3])
    equal(renormalize*moved*renormalize.T,
          nil_matrix(lam*(p*z+3*r*gamma)/p**2, lam*gamma/p**5,
                     lam**2*h/p**2))
    q = nil_matrix(z, gamma, h)
    pf = [C.second_pfaff(q, *quad) for quad in combinations(range(5), 4)]
    assert pf == [0, 0, h, 0, 0]
    mm = C.incidence(q)
    assert set(minors(mm)) == {0, z, gamma, -gamma, -gamma**2}
    return {
        'normal_form': 'N(z,gamma,h)=ea^eb+z*ea^ee+gamma*eb^ee+h*ed^ee',
        'normalized_coordinates': ['E+F', 'G', 'J+E*F-D*G'],
        'residual_action': ['lambda*(p*z+3*r*gamma)/p**2',
                            'lambda*gamma/p**5', 'lambda**2*h/p**2'],
        'residual_horizontal_matrix': [['p', 'r'], ['0', 'p**(-3)']],
        'rank_four_iff': 'h != 0', 'Xi6_iff': 'z=gamma=0',
        'rank_four_types': [
            {'name': 'N_gamma', 'z': '0', 'gamma': '1', 'h': '1', 'G_orbit_dimension': 10},
            {'name': 'N_kappa', 'z': '1', 'gamma': '0', 'h': 'kappa',
             'restriction': 'kappa != 0', 'equivalence': 'kappa=kappa_prime', 'G_orbit_dimension': 8},
            {'name': 'N_star', 'z': '0', 'gamma': '0', 'h': '1', 'G_orbit_dimension': 8}],
        'rank_two_nonzero_nilpotent_types': [
            {'z': '0', 'gamma': '1', 'h': '0', 'G_orbit_dimension': 9},
            {'z': '1', 'gamma': '0', 'h': '0', 'G_orbit_dimension': 8},
            {'z': '0', 'gamma': '0', 'h': '0', 'G_orbit_dimension': 7}],
        'full_G_equivalence_requires_translation_recovery_proof': True}


def zero_horizontal_action():
    D, E, F, G, H, I, J = S.symbols('D E F G H I J')
    B = S.Matrix([[D, E], [F, G], [H, I]])
    q = zero_matrix(B, J)
    p, r, u, v, lam, s, t = S.symbols('p r u v lambda s t')
    gl2 = S.Matrix([[p, r], [u, v]])
    gl = linear(gl2, lam)
    moved = gl*q*gl.T
    covariant = lambda M: S.Matrix([M[0, 4]-M[1, 3], M[1, 4]-M[2, 3]])
    equal(covariant(moved), lam*gl2.det()*gl2*S.Matrix([E-F, G-H]))
    sh = shear(s, t)
    assert S.expand((sh*q*sh.T)[3, 4]-J-s*(E-F)-t*(G-H)) == 0
    # The three Pfaffians with two horizontal and both vertical indices
    # are precisely minus the minors of B; the other two vanish.
    for rows in combinations(range(3), 2):
        assert S.expand(C.second_pfaff(q, *rows, 3, 4)+B[list(rows), :].det()) == 0
    assert C.second_pfaff(q, 0, 1, 2, 3) == C.second_pfaff(q, 0, 1, 2, 4) == 0
    F0, G0, I0, D0, ell, rr, T = S.symbols('F0 G0 I0 D0 ell r0 T')
    marked = S.Matrix([[D0, F0+1], [F0, G0], [G0, I0]])
    marked_q = zero_matrix(marked)
    representative = linear(S.Matrix([[1, rr], [0, 1/ell]]), ell)
    moved = representative*marked_q*representative.T
    f = I0*T**3+3*G0*T**2+(3*F0+1)*T+D0
    transformed_f = moved[2, 4]*T**3+3*moved[1, 4]*T**2+(3*moved[1, 3]+1)*T+moved[0, 3]
    assert S.cancel(transformed_f-ell*f.subs(T, rr+T/ell)) == 0
    tt = S.Symbol('tau', nonzero=True)
    central = linear(tt*S.eye(2), tt**-3)
    equal(central*q*central.T, zero_matrix(B, tt**-4*J))
    return {
        'mixed_matrix_order': [['D', 'E'], ['F', 'G'], ['H', 'I']],
        'rank_four_iff': 'rank(B)=2',
        'marked_covariant': ['E-F', 'G-H'],
        'covariance': 'v -> lambda*det(g)*g*v',
        'shear_vertical_action': 'J -> J+s*(E-F)+t*(G-H)',
        'marked_slice': {'v': ['1', '0'], 'J': '0', 'mixed_matrix': strings(marked),
                         'polynomial': str(f), 'residual_action': 'f(T) -> ell*f(r+T/ell)'},
        'central_kernel_on_B': 'g=tau*I2, lambda=tau**(-3)',
        'central_vertical_weight': '-4',
        'unmarked_slice': 'E=F, G=H; binary cubic D*xi^3+3*F*xi^2*eta+3*G*xi*eta^2+I*eta^3',
        'unmarked_rank_two_B_root_types': ['three distinct roots', 'double and simple root'],
        'unmarked_J_orbits': ['0', '1']}


def marked_normal_forms():
    a, b, T = S.symbols('alpha beta T')
    forms = [
        ('cubic', T**3+a*T+b, S.Matrix([[b, (a+2)/3], [(a-1)/3, 0], [0, 1]]),
         '(alpha,beta)!=(1,0); (alpha,beta)~(alpha,-beta)', 5, 8),
        ('quadratic', T**2+b, S.Matrix([[b, S.Rational(2, 3)], [-S.Rational(1, 3), S.Rational(1, 3)], [S.Rational(1, 3), 0]]),
         'all beta, no identifications', 5, 8),
        ('linear', a*T, S.Matrix([[0, (a+2)/3], [(a-1)/3, 0], [0, 0]]),
         'alpha not in {0,1,-2}, no identifications', 4, 7),
        ('one', S.Integer(1), S.Matrix([[1, S.Rational(2, 3)], [-S.Rational(1, 3), 0], [0, 0]]),
         'one orbit', 4, 7),
        ('zero', S.Integer(0), S.Matrix([[0, S.Rational(2, 3)], [-S.Rational(1, 3), 0], [0, 0]]),
         'one orbit', 3, 6)]
    records = []
    for name, f, B, restriction, Ldim, Gdim in forms:
        assert B[0, 1]-B[1, 0] == 1 and B[1, 1]-B[2, 0] == 0
        assert S.expand(B[2, 1]*T**3+3*B[1, 1]*T**2+(3*B[1, 0]+1)*T+B[0, 0]-f) == 0
        affine = S.Matrix([[S.expand(v).coeff(T, n) for v in [S.diff(f, T), f-T*S.diff(f, T)]]
                           for n in range(4)])
        expected = {'cubic': -6, 'quadratic': -2, 'linear': a, 'one': 1, 'zero': 0}[name]
        if name == 'cubic': witness = affine[[2, 3], :].det()
        elif name == 'quadratic': witness = affine[[1, 2], :].det()
        elif name == 'linear': witness = affine[0, 0]
        elif name == 'one': witness = affine[0, 1]
        else: witness = sum(affine)
        assert witness == expected
        bminors = minors(B)
        ximinors = minors(C.incidence(zero_matrix(B)))
        if name == 'cubic':
            assert list(S.groebner(bminors, a, b)) == [a-1, b]
            assert list(S.groebner(ximinors, a, b)) == [a+S.Rational(1, 2), b]
        elif name == 'quadratic':
            assert S.Rational(-1, 9) in bminors
            assert S.Rational(-2, 9) in ximinors
        elif name == 'linear':
            assert S.cancel(bminors[0]+(a-1)*(a+2)/9) == 0
            assert S.cancel(ximinors[2]+(a-1)*(2*a+1)/9) == 0
        else:
            assert S.Rational(2, 9) in bminors
            assert S.Rational(1, 9) in ximinors
        records.append({'name': name, 'f': str(f), 'B': strings(B), 'restriction': restriction,
                        'B_minors': list(map(str, bminors)), 'Xi6_minors': list(map(str, ximinors)),
                        'affine_infinitesimal_matrix': strings(affine),
                        'uniform_rank_witness': str(witness),
                        'L_orbit_dimension': Ldim, 'G_orbit_dimension': Gdim})
    return records


def unipotent_and_quadratic_checks():
    N0 = S.zeros(5)
    for i, j, x in [(0, 1, 2), (1, 2, 1), (3, 4, 1)]: N0[i, j] = x
    N8 = shear(1, 0)-S.eye(5)
    N9 = shear(0, 1)-S.eye(5)
    z, s, t = S.symbols('z s t')
    assert N0*N9 == N9*N0
    assert (N0-z*N9).rank() == 3 and ((N0-z*N9)**2).rank() == 1
    assert (N0-z*N9)**3 == S.zeros(5)
    assert N8.col_join(N9).rank() == N0.col_join(N9).rank() == 3
    # Every nonzero shear has rank two: minors include s^2, s*t, t^2.
    nonzero = set(minors((s*N8+t*N9)[3:, :3]))
    assert nonzero == {s*s, s*t, t*t}
    assert N9.rank() == 2
    # For a nonzero N0 coefficient, columns b,c,e give a constant nonzero
    # rank-three minor after normalizing that coefficient to one.
    assert (N0+t*N9)[[0, 1, 3], [1, 2, 4]].det() == 2
    D, E, F, G, H, I = S.symbols('D E F G H I')
    B = S.Matrix([[D, E], [F, G], [H, I]])
    u = S.Symbol('u')
    def infinitesimal(A):
        gl = linear(S.eye(2)+u*A)
        return (gl*zero_matrix(B)*gl.T).diff(u).subs(u, 0)[:3, 3:]
    equal(infinitesimal(S.eye(2)), 3*B)
    equal(infinitesimal(S.diag(1, 0)), S.Matrix([[3*D, 2*E], [2*F, G], [H, 0]]))
    equal(infinitesimal(S.Matrix([[0, 0], [1, 0]])).subs({D: 0, E: 0, F: 0, G: 0, H: 0}), S.zeros(3, 2))
    return {
        'N0': strings(N0), 'N8': strings(N8), 'N9': strings(N9),
        'nilpotent_horizontal_unipotent_generator': 'N0-z*N9',
        'nilpotent_horizontal_generator_Jordan_type': [3, 2],
        'nonzero_shear_rank': 2, 'two_shear_common_kernel_dimension': 2,
        'N0_N9_commute': True, 'N0_N9_common_kernel_dimension': 2,
        'nonzero_N0_coefficient_rank': 3,
        'zero_horizontal_quadratic_injectivity_ingredients': {
            'identity_GL2_action_on_B': '3*B',
            'E11_weights_on_B': [[3, 2], [2, 1], [1, 0]],
            'E11_E21_common_fixed_B': 'only I can be nonzero, so rank(B)<=1'},
        'unique_connected_commutative_five_dimensional_subgroup_proof':
            'For A in Ru with projected dimension k, dim(A intersect U)=5-k; this exceeds the common kernel dimensions for every nonzero projected subspace.'}


def orbit_checks():
    _, _, _, lie = C.G.C.C.chart_model()
    chart = S.symbols('a b c d e')
    def polynomial(p):
        return sum(S.Rational(str(c))*S.prod(x**n for x, n in zip(chart, m)) for m, c in p.items())
    jac = [S.Matrix([polynomial(p) for p in field[:5]]).jacobian(chart) for field in lie]
    quadratic_indices = [i for i, jj in enumerate(jac) if any(v.free_symbols for v in jj)]
    assert len(quadratic_indices) == 3
    # Nonzero nilpotent horizontal components already separate all three
    # quadratic directions, regardless of mixed/vertical coefficients.
    expected_N0 = S.zeros(5)
    expected_N0[0, 1], expected_N0[1, 2], expected_N0[3, 4] = 2, 1, 1
    assert jac[0] == expected_N0
    assert jac[8] == shear(1, 0)-S.eye(5)
    assert jac[9] == shear(0, 1)-S.eye(5)
    qnil = nil_matrix(0, 0, 0)
    horizontal_coefficients = [S.expand((-jac[i]*qnil-qnil*jac[i].T)[0, 1]) for i in quadratic_indices]
    assert S.Matrix([[f.coeff(x) for f in horizontal_coefficients] for x in chart]).rank() == 3
    k = S.Symbol('kappa')
    records = []
    examples = [
        ('qstar', C.second_matrix_normal(0, 0, 1), 9),
        ('nil_gamma_h1', nil_matrix(0, 1, 1), 10),
        ('nil_gamma_h0', nil_matrix(0, 1, 0), 9),
        ('nil_kappa_all', nil_matrix(1, 0, k), 8),
        ('nil_pure_h1', nil_matrix(0, 0, 1), 8),
        ('nil_pure_h0', nil_matrix(0, 0, 0), 7),
        ('marked_one', zero_matrix(S.Matrix([[1, S.Rational(2, 3)], [-S.Rational(1, 3), 0], [0, 0]])), 7),
        ('marked_zero', zero_matrix(S.Matrix([[0, S.Rational(2, 3)], [-S.Rational(1, 3), 0], [0, 0]])), 6),
        ('unmarked_distinct_h0', zero_matrix(S.Matrix([[1, 0], [0, 0], [0, 1]])), 7),
        ('unmarked_distinct_h1', zero_matrix(S.Matrix([[1, 0], [0, 0], [0, 1]]), 1), 8),
        ('unmarked_double_h0', zero_matrix(S.Matrix([[0, 1], [1, 0], [0, 0]])), 6),
        ('unmarked_double_h1', zero_matrix(S.Matrix([[0, 1], [1, 0], [0, 0]]), 1), 7),
        ('Xi6_marked_cubic', zero_matrix(S.Matrix([[0, S.Rational(1, 2)], [-S.Rational(1, 2), 0], [0, 1]])), 8),
        ('Xi6_marked_linear', zero_matrix(S.Matrix([[0, S.Rational(1, 2)], [-S.Rational(1, 2), 0], [0, 0]])), 7)]
    monomials = [(0,)*5]+[tuple(int(i == j) for i in range(5)) for j in range(5)]
    for name, q, expected in examples:
        if name.startswith('unmarked_'):
            assert C.incidence(q).rank() == 2
        if name.startswith('Xi6_') or name == 'qstar':
            assert C.incidence(q).rank() == 1 and q.rank() == 4
        columns = []
        for jj in jac:
            action = -jj*q-q*jj.T
            columns.append(S.Matrix([S.Poly(action[i, j], *chart).coeff_monomial(m)
                           for i, j in PAIRS for m in monomials]))
        full = S.Matrix.hstack(*columns)
        cols = list(full.rref()[1])
        rows = list(full[:, cols].T.rref()[1])
        det = S.factor(full[rows, cols].det())
        assert len(cols) == expected and det != 0
        assert not det.free_symbols  # Uniform for the entire kappa family.
        assert full[:, C.K.LINEAR_LIE_INDICES].rank() == expected-3
        records.append({'name': name, 'G_orbit_dimension': expected, 'L_orbit_dimension': expected-3,
                        'minor_rows': rows, 'minor_columns': cols, 'minor_determinant': str(det)})
    x, w, h = S.symbols('x w h')
    assert list(S.groebner(minors(C.incidence(C.second_matrix_normal(x, w, h))), x, w)) == [x, w]
    return {'quadratic_Lie_indices': quadratic_indices,
            'nilpotent_horizontal_ab_coefficients': list(map(str, horizontal_coefficients)),
            'full_rank_checks': records,
            'marked_families_uniform_dimensions_use_affine_rank_and_quadratic_injectivity': True}



def Xi_rank_four_degenerations():
    t = S.Symbol('t')
    r1 = zero_matrix(S.Matrix([[0, S.Rational(1, 2)], [-S.Rational(1, 2), 0], [0, 0]]))
    r3 = r1 + matrix([(2, 4, 1)])
    paths = [
        ('qstar', 'N_star', nil_matrix(0, 0, 1)+matrix([(0, 2, t)]), t*t),
        ('qstar', 'R_cubic', r3+matrix([(0, 1, t/2), (1, 2, -t)]), 2*t*t),
        ('N_star', 'R_linear', r1+matrix([(0, 1, t/2)]), S.Integer(0)),
        ('R_cubic', 'R_linear', r1+matrix([(2, 4, t)]), S.Integer(0))]
    records = []
    for source, target, q, discriminant in paths:
        assert all(x == 0 for x in minors(C.incidence(q)))
        assert S.expand(q[0, 2]**2-4*q[0, 1]*q[1, 2]-discriminant) == 0
        pf = C.second_pfaff(q, 0, 1, 3, 4)
        assert pf in [1, -S.Rational(1, 4)]
        records.append({'source': source, 'target': target, 'matrix': strings(q),
                        'horizontal_discriminant': str(discriminant),
                        'nonzero_constant_abde_Pfaffian': str(pf)})
    return {'curves': records,
            'all_curves_stay_in_rank_four_Xi6': True,
            'source_orbit_for_t_nonzero_uses_normal_form_classification': True,
            'rank_four_closure_poset_is_diamond': True,
            'no_other_strict_relations_uses_orbit_dimensions_and_distinctness': True}


def compute():
    result = {'version': 'v0.47', 'date': '2026-12-09', 'field': 'Q identities; classification over C',
              'nilpotent_horizontal': nilpotent_action(),
              'zero_horizontal_action': zero_horizontal_action(),
              'marked_normal_forms': marked_normal_forms(),
              'translation_recovery': unipotent_and_quadratic_checks(),
              'full_G_orbit_ranks': orbit_checks(),
              'rank_four_Xi6_degenerations': Xi_rank_four_degenerations(),
              'rank_four_Xi6_exactly_four_G_orbits': [
                  {'name': 'qstar', 'G_orbit_dimension': 9},
                  {'name': 'N_star', 'G_orbit_dimension': 8},
                  {'name': 'marked cubic T^3-T/2', 'G_orbit_dimension': 8},
                  {'name': 'marked linear -T/2', 'G_orbit_dimension': 7}],
              'scope': {'rank_four_Omega8_full_G_and_H_classification': True,
                        'rank_two_nonzero_nilpotent_horizontal_classified': True,
                        'rank_two_zero_horizontal_classified': False,
                        'global_two_point_component_capture_proved': False,
                        'full_Poisson_local_ideals_determined': False,
                        'formal_proof_assistant_used': False,
                        'classification_completeness_and_full_transporter_proofs_in_manuscript': True}}
    deps = sorted({Path(__file__), Path(C.__file__), Path(C.K.__file__),
                   Path(C.G.__file__), Path(C.G.C.__file__), Path(C.G.C.C.__file__)})
    result['source_sha256'] = {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in deps}
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: Omega8 rank-four boundary actions, normal forms, translation recovery and full-G orbit ranks.')


if __name__ == '__main__':
    main()
