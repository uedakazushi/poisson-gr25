#!/usr/bin/env python3
"""Full stabilizers and scalar equivalences of the two new affine components.

The modular vector forces the Levi projection into the diagonal torus.
All remaining affine transformations are solved over Q, including their
finite components.  Actual chart pullbacks independently check the Euler
weight calculation.  The ineffective common mu2 is removed explicitly.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S

import verify_fourfold_affine_membership as M

F, L, P, Q, E = M.F, M.L, M.P, M.Q, M.E
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'fourfold_affine_stabilizers.json'
COORDINATE_WEIGHTS = [3, 1, -1, -3]


def chart_expressions(basis, row, variables):
    result = []
    for i, j in F.PAIRS:
        expression = 0
        for index, coefficient in row.items():
            expression += E.rational(coefficient)*sum(
                E.rational(a)*S.prod(x**n for x, n in zip(variables, monomial[:4]))
                for monomial, a in P.entry(basis[index], i, j).items())
        result.append(S.expand(expression))
    return result


def diagonal_affine_pullback(expressions, variables, scales, shifts):
    substitution = {x: scale*x+shift for x, scale, shift in zip(variables, scales, shifts)}
    return [S.cancel(expression.subs(substitution, simultaneous=True)/(scales[i]*scales[j]))
            for expression, (i, j) in zip(expressions, F.PAIRS)]


def equal_expressions(left, right):
    assert len(left) == len(right)
    assert all(S.cancel(a-b) == 0 for a, b in zip(left, right))


def exact_ideal(left, right, variables):
    first = S.groebner(left, *variables, order='grevlex', domain=S.QQ)
    second = S.groebner(right, *variables, order='grevlex', domain=S.QQ)
    assert all(not first.reduce(S.expand(f))[1] for f in right)
    assert all(not second.reduce(S.expand(f))[1] for f in left)
    return list(first)


def solve_conformal_stabilizer(basis, fields, actions, name, point):
    """Solve g^*q=k*q after the exhaustive modular-vector reduction."""
    variables = S.symbols('a b c d')
    r, k = S.symbols('r k', nonzero=True)
    va, vb, vc, vd = shifts = S.symbols('v_a v_b v_c v_d')
    linear = {i: a for i, a in point.items() if M.degree(basis[i]) == 1}
    constant = {i: a for i, a in point.items() if M.degree(basis[i]) == 0}
    q = F.linear_combination(basis, point)
    assert not any(P.linearized(q, q)) and M.R.pfaffian(q)
    expected_modular = 27 if name == 'A7_mod2' else 1
    assert M.A.divergence(q) == M.A.constant_vector([0, expected_modular, 0, 0])
    orbit = L.Span()
    for index, field in enumerate(fields):
        orbit.add(P.sparse_column(P.lie_derivative(field, q)), index)
    lie_kernel = list(orbit.relations)
    h_dimension = len(orbit)
    if orbit.add(P.sparse_column(q), 8)[0]:
        h_dimension += 1
    assert h_dimension == 7

    weights = {i: actions[6][i].get(i, 0) for i in point}
    assert all(set(actions[6][i]) <= {i} for i in point)
    # Dq is a nonzero multiple of partial_b.  For the coordinate torus
    # diag(delta*r^3,delta*r,delta/r,delta/r^3), equivariance of D gives
    # delta*r*k=1.  We eliminate delta using this unit equation.
    diagonal = {
        i: E.rational(a)*k**(2-M.degree(basis[i]))
           *r**(weights[i]+2-M.degree(basis[i])) for i, a in point.items()
    }
    diagonal_linear = {i: a for i, a in diagonal.items() if i in linear}
    translated = M.add_rows(diagonal, *(M.scale_row(M.act(diagonal_linear, actions[j]), shifts[j])
                                      for j in range(4)))
    residual = M.add_rows(translated, M.scale_row(point, -k))
    # Independent affine-coordinate substitution: g=B o translation_v.
    scales = [r**(weight-1)/k for weight in COORDINATE_WEIGHTS]
    direct = diagonal_affine_pullback(chart_expressions(basis, point, variables), variables,
                                     scales, [scale*v for scale, v in zip(scales, shifts)])
    equal_expressions(direct, chart_expressions(basis, translated, variables))
    equations = [S.fraction(S.cancel(a/k))[0] for a in residual.values() if a]
    ring_variables = [r, k, va, vb, vc, vd]
    if name == 'A7_mod2':
        expected = [r*r-1, k-1, 8*va+vd, 2*vc+vd]
        witness = {42: -2, 53: -4, 55: 1}
        expected_translation_kernel = [{1: Q(1)}, {3: Q(1), 2: Q(-1, 2), 0: Q(-1, 8)}]
        expected_g_dimension = 6
    else:
        expected = [k*r**6-1, va, vc, vd]
        witness = {42: 1}
        expected_translation_kernel = [{1: Q(1)}]
        expected_g_dimension = 7
    groebner = exact_ideal(equations, expected, ring_variables)
    # These ideals already make r and k units; no extra solution at r*k=0
    # is being silently discarded by clearing Laurent denominators.
    assert exact_ideal(expected+[r*k], [S.Integer(1)], ring_variables) == [1]
    columns = [M.rational_row(M.act(linear, action)) for action in actions[:4]]
    image = L.Span()
    for index, column in enumerate(columns):
        image.add(column, index)
    assert image.relations == expected_translation_kernel == lie_kernel
    assert len(image) == (2 if name == 'A7_mod2' else 3)
    assert all(sum(witness.get(i, 0)*a for i, a in column.items()) == 0 for column in columns)
    assert sum(witness.get(i, 0)*a for i, a in constant.items()) == 1
    assert M.orbit_dimensions(basis, fields, point) == [expected_g_dimension, 7]
    return {
        'name': name, 'point': F.encode(point), 'linear_part': F.encode(linear),
        'constant_part': F.encode(constant), 'modular_vector': [0, expected_modular, 0, 0],
        'linear_h_weights': [[i, str(weights[i])] for i in sorted(linear)],
        'constant_h_weights': [[i, str(weights[i])] for i in sorted(constant)],
        'translation_columns': [F.encode(column) for column in columns],
        'translation_kernel': [F.encode(row) for row in image.relations],
        'constant_quotient_witness': F.encode(witness),
        'conformal_equations_after_delta_elimination': list(map(str, expected)),
        'original_affine_equation_Groebner_basis': list(map(str, groebner)),
        'both_ideal_inclusions_checked': True, 'unit_parameters_forced_by_ideal': True,
        'direct_coordinate_pullback_checked': True,
        'G_H_orbit_dimensions': [expected_g_dimension, 7],
    }


def actual_group_laws(basis):
    x = S.symbols('a b c d')
    t, z, v, w = S.symbols('t z v w')
    u, s = S.symbols('u s', nonzero=True)
    qm = chart_expressions(basis, M.NEW_DOUBLE_POINT, x)
    qv = chart_expressions(basis, M.NEW_VERTICAL_POINT, x)
    translation = [-t/8, v, -t/2, t]
    equal_expressions(diagonal_affine_pullback(qm, x, [1]*4, translation), qm)
    first_m = [a+b for a, b in zip(x, translation)]
    second_m = [x[0]-z/8, x[1]+w, x[2]-z/2, x[3]+z]
    product_m = [f.subs(dict(zip(x, second_m)), simultaneous=True) for f in first_m]
    equal_expressions(product_m, [x[0]-(t+z)/8, x[1]+v+w, x[2]-(t+z)/2, x[3]+t+z])
    first_v = [u**4*x[0], u**3*x[1]+v, u**2*x[2], u*x[3]]
    second_v = [s**4*x[0], s**3*x[1]+w, s**2*x[2], s*x[3]]
    product_v = [f.subs(dict(zip(x, second_v)), simultaneous=True) for f in first_v]
    equal_expressions(product_v, [(u*s)**4*x[0], (u*s)**3*x[1]+v+u**3*w,
                                  (u*s)**2*x[2], u*s*x[3]])
    equal_expressions(diagonal_affine_pullback(qv, x, [u**4, u**3, u**2, u], [0, v, 0, 0]),
                      [f/u**3 for f in qv])
    inverse_v = [u**-4*x[0], u**-3*x[1]-v/u**3, u**-2*x[2], u**-1*x[3]]
    equal_expressions([f.subs(dict(zip(x, inverse_v)), simultaneous=True) for f in first_v], list(x))
    # Central-cover bookkeeping, using actual chart coordinates.
    delta, r = S.symbols('delta r', nonzero=True)
    scales = [delta*r**weight for weight in COORDINATE_WEIGHTS]
    equal_expressions(scales, [f.subs({delta: -delta, r: -r}, simultaneous=True) for f in scales])
    kernel_equations = [S.fraction(S.cancel(f-1))[0] for f in scales]
    exact_ideal(kernel_equations, [r*r-1, delta-r], [delta, r])
    faithful = [S.expand(f.subs(delta, r**5)) for f in scales]
    assert faithful == [r**8, r**6, r**4, r**2]
    return {
        'faithful_Levi_cover_kernel': '((I,1),(-I,-1))',
        'mod2_affine_group': ['a-t/8', 'b+v', 'c-t/2', 'd+t'],
        'mod2_group_law': '(v,t)*(w,z)=(v+w,t+z)',
        'vertical_conformal_group': list(map(str, first_v)),
        'vertical_group_law': '(v,u)*(w,s)=(v+u^3*w,u*s)',
        'vertical_inverse': '(-v/u^3,1/u)',
        'vertical_multiplier_character': 'u^(-3)',
        'vertical_finite_kernel': 'u^3=1; diag(u,1,u^2,u)',
        'vertical_H_stabilizer': '((g_(v,u),u^3)); Ga semidirect Gm with weight 3',
    }


def fixed_leading_fibers(basis, fields, actions):
    """Retain a useful full constant-fiber interpretation of the modulus."""
    output = []
    variables = S.symbols('a b c d')
    tau = S.symbols('tau')
    u = S.symbols('u', nonzero=True)
    for name, point in [('A7_mod2', M.NEW_DOUBLE_POINT), ('A7_vert', M.NEW_VERTICAL_POINT)]:
        linear = {i: a for i, a in point.items() if M.degree(basis[i]) == 1}
        constant = {i: a for i, a in point.items() if M.degree(basis[i]) == 0}
        q1 = F.linear_combination(basis, linear)
        kernel = L.Span()
        for index in M.A.CONSTANT:
            kernel.add(P.sparse_column(P.linearized(q1, basis[index])), index)
        image = L.Span()
        for i in range(4):
            image.add(M.rational_row(M.act(linear, actions[i])), i)
        old_dimension = len(image)
        assert image.add(constant, 4)[0]
        assert len(image) == len(kernel.relations)
        assert all(not image.solve(row)[0] for row in kernel.relations)
        assert old_dimension == (2 if name == 'A7_mod2' else 3)
        family = M.add_rows(linear, M.scale_row(constant, tau))
        expressions = chart_expressions(basis, family, variables)
        pfaffian = E.pfaffian_expression(basis, family, variables)
        if name == 'A7_mod2':
            a, b, c, d = variables
            assert S.expand(pfaffian-27*(2*c+d)*(4*a-3*c-d)) == 0
            target = M.add_rows(linear, M.scale_row(constant, u))
            equal_expressions(diagonal_affine_pullback(
                chart_expressions(basis, M.scale_row(point, 1/u), variables),
                variables, [1/u]*4, [0]*4), chart_expressions(basis, target, variables))
        else:
            assert pfaffian == variables[0]*tau
            moved = M.add_rows(linear, M.scale_row(constant, tau*u**3))
            equal_expressions(diagonal_affine_pullback(expressions, variables,
                [u, 1, 1/u, 1/u**2], [0]*4), chart_expressions(basis, moved, variables))
        pure_dimensions = M.orbit_dimensions(basis, fields, linear)
        assert pure_dimensions == [6, 6]
        output.append({'name': name, 'whole_constant_fiber_dimension': len(kernel.relations),
                       'translation_image_dimension': old_dimension,
                       'constant_fiber_is_translation_image_plus_C': True,
                       'normal_form': F.encode(family), 'normal_form_Pfaffian': str(pfaffian),
                       'pure_linear_G_H_orbit_dimensions': pure_dimensions,
                       'pure_linear_Poisson_rank': 4 if name == 'A7_mod2' else 2,
                       'pure_linear_full_G_stabilizer': 'Ga^2' if name == 'A7_mod2' else 'Ga x Gm',
                       'normal_form_isomorphism_condition':
                            'tau=sigma' if name == 'A7_mod2' else '(tau=0) iff (sigma=0)'})
    return output


def compute():
    basis, span, fields = F.model()
    actions = E.euler_actions(basis, span, fields)
    first = solve_conformal_stabilizer(basis, fields, actions, 'A7_mod2', M.NEW_DOUBLE_POINT)
    second = solve_conformal_stabilizer(basis, fields, actions, 'A7_vert', M.NEW_VERTICAL_POINT)
    first.update({'full_G_stabilizer': 'Ga^2', 'component_group_order': 1,
                  'full_H_stabilizer': 'Ga^2', 'scalar_equivalence': 'lambda=mu',
                  'generic_G_orbit_space': 'Gm'})
    second.update({'full_G_stabilizer': 'Ga x mu3', 'component_group_order': 3,
                   'full_H_stabilizer': 'Ga semidirect Gm (weight 3)',
                   'scalar_equivalence': 'all nonzero lambda,mu',
                   'all_scalar_isomorphisms': 'g_(v,u), u^3=lambda/mu, v arbitrary',
                   'generic_G_orbit_space': 'point'})
    return {
        'date': '2026-12-07', 'version': 'v0.23', 'field': 'Q',
        'coordinate_Levi': '(SL2 x Gm)/<(-I,-1)> acting by delta Sym^3',
        'coordinate_homothety_not_the_original_weight_five_parameter': True,
        'modular_double_root_forces_diagonal_Levi': True,
        'components': [first, second], 'actual_group_laws': actual_group_laws(basis),
        'fixed_leading_fibers': fixed_leading_fibers(basis, fields, actions),
        'finite_group_computed_after_removing_ineffective_center': True,
        'all_disconnected_stabilizer_elements_accounted_for': True,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: complete affine stabilizers Ga^2 and Ga x mu3; '
          'all scalar equivalences, faithful central quotient, and exact group laws.')
