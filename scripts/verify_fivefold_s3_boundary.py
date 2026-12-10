#!/usr/bin/env python3
"""An actual S3 surface and its specified smooth branch at b_*.

2026-12-10 / v0.56. The rational P1 curve is rescaled with t=z*u.
All negative Euler weights are checked before extending to (z,u)=(0,0).
The resulting actual surface, the equivariant formal inverse theorem and
the established full local dimension give a minimal prime, not merely a
finite-jet candidate. Its two exact axes determine five intersections.
Neither the full S3 completion nor the full b_* germ is exhausted here.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_boundary_intersection as B
import verify_fivefold_qstar_boundary_surfaces as SUR
import verify_fivefold_p1_complete_local as C

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_s3_boundary.json'
P, V, L, F, A = B.P, B.V, B.L, B.Q, C.A


def decode(row):
    return {int(i): F(c) for i, c in row}


def encode(row):
    return A.encode({i: S.Rational(str(c)) for i, c in row.items()})


def negative_second_coefficient(degeneration, euler_weights):
    """Exact coefficient extraction from the actual rational Cayley curve.

    log Cayley(tX)=tX+t^3 X^3/12+O(t^5). The target lambda weights
    lie in [-2,2], so coefficients through order three determine Gamma_2.
    This is coefficient extraction from an explicit entire rational family;
    it is not an assertion that a truncated Poisson solution extends.
    """
    X = S.Matrix(degeneration['X']).applyfunc(S.sympify)
    D = lambda row: C.infinitesimal_pullback(X, row)
    q, n = C.SOURCE, C.NORMAL
    dq, dn = D(q), D(n)
    d2q = D(dq)
    b1 = dict(dq)
    L.accumulate(b1, q, C.SCALAR)
    L.accumulate(b1, n, C.NU)
    b2 = {i: c/F(2) for i, c in d2q.items()}
    L.accumulate(b2, dn, C.NU)
    L.accumulate(b2, dq, C.SCALAR)
    L.accumulate(b2, n, C.SCALAR*C.NU)
    b3 = {i: c/F(6) for i, c in D(d2q).items()}
    L.accumulate(b3, C.infinitesimal_pullback(X**3, q), F(1, 12))
    L.accumulate(b3, D(dn), C.NU/F(2))
    L.accumulate(b3, d2q, C.SCALAR/F(2))
    L.accumulate(b3, dn, C.SCALAR*C.NU)
    rows = [C.B.ratrow(A.pullback(C.H.inv(), C.B.symrow(row), S.Integer(1)))
            for row in (q, b1, b2, b3)]
    lw = degeneration['all126_actual_lambda_weights']
    gamma0 = {i: rows[lw[i]-1].get(i, F(0)) for i in range(126) if lw[i] >= 1}
    gamma0 = {i: c for i, c in gamma0.items() if c}
    gamma1 = {i: rows[lw[i]].get(i, F(0)) for i in range(126) if lw[i] >= 0}
    gamma1 = {i: c for i, c in gamma1.items() if c}
    assert gamma0 == decode(degeneration['regular_limit_Euler'])
    assert gamma1 == decode(degeneration['actual_curve_first_derivative'])
    gamma2 = {i: rows[1+lw[i]].get(i, F(0)) for i in range(126) if lw[i] >= -1}
    return {i: c for i, c in gamma2.items() if c and euler_weights[i] == -2}


def polynomial_jacobi_zero(row, variable, E):
    ctx = flint.fmpq_mpoly_ctx.get((str(variable),))
    converted = SUR.flint_row(row, ctx, (variable,))
    q = V.combine(converted, E)
    assert not any(P.linearized(q, q))


def compute():
    E, lie, base, tensor, normals, derivative, full, weights, model = B.exact_data()
    source = C.source_component(E, lie)
    degeneration = C.rational_degeneration(E, lie)
    prior = json.loads(C.CERTIFICATE.read_text())
    assert degeneration == prior['actual_rational_degeneration']
    gamma0 = decode(degeneration['regular_limit_Euler'])
    gamma1 = decode(degeneration['actual_curve_first_derivative'])
    negative_indices = {str(w): [i for i, v in enumerate(weights) if v == w]
                        for w in (-2, -1)}
    assert negative_indices['-2'] == [110, 124, 125]
    assert all(weights[i] >= 0 for i in gamma0)
    assert not {i: c for i, c in gamma1.items() if weights[i] == -2}
    tangent_z = {i: c for i, c in gamma0.items() if weights[i] == 1}
    tangent_u = {i: c for i, c in gamma1.items() if weights[i] == -1}
    assert tangent_z == normals[0]
    alpha = F(23739, 6272)
    expected_u = {i: -F(3, 7)*c for i, c in normals[8].items()}
    expected_u[122] = alpha
    assert tangent_u == expected_u
    for row, expected in [(tangent_z, {15: F(1)}),
                          (tangent_u, {23: -F(3, 7), 10: alpha})]:
        rem, coordinates = full.solve(row)
        assert not rem and coordinates == expected
    orbit_columns = [P.sparse_column(P.lie_derivative(f, tensor)) for f in lie]
    orbit_chart_indices = [i for i in full.selected if i < 15]
    assert orbit_chart_indices == [1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]
    _, rank = B.O.compact_rank(orbit_columns + [
        P.sparse_column(V.combine(row, E)) for row in (tangent_z, tangent_u)])
    assert rank['rank'] == 15

    # The positive axis is an exact curve in the original linear slice.
    z, u, a, c = S.symbols('z u a c')
    positive = {i: S.Rational(str(coefficient))*z**weights[i]
                for i, coefficient in gamma0.items()}
    A.equal({i: value.subs(z, 0) for i, value in positive.items()}, C.B.symrow(base))
    coordinates = SUR.linear_coordinates(positive, base, full)
    assert not {i: v for i, v in coordinates.items() if i < 15}
    positive_normal = {i-15: v for i, v in coordinates.items() if 15 <= i < 24}
    A.equal(positive_normal, {0: z, 1: -z**4, 2: 2*z*z, 3: z*z})
    polynomial_jacobi_zero(positive, z, E)

    # Negative Euler weights are bounded below by -2. Hence this is the
    # WHOLE z=0 axis of the actual two-variable surface, not its 2-jet.
    second_negative = negative_second_coefficient(degeneration, weights)
    assert second_negative == {110: -F(3, 49), 124: -F(168009, 307328)}
    negative = C.B.symrow(base)
    L.accumulate(negative, C.B.symrow(tangent_u), u)
    L.accumulate(negative, C.B.symrow(second_negative), u*u)
    polynomial_jacobi_zero(negative, u, E)
    M1 = B.F14.matrix_from_lie({10: F(1)})
    M2 = B.F14.matrix_from_lie({2: F(1)})
    assert M1*M1 == S.zeros(5) and M2*M2 == S.zeros(5)
    g1 = S.eye(5)-S.Rational(str(alpha))*u*M1
    g2 = S.eye(5)+S.Rational(165255, 307328)*u*u*M2
    omega = C.B.omega_matrix()
    for g in (g1, g2):
        assert g.T*omega*g == omega and g.det() == 1
    normalized = A.pullback(g2, A.pullback(g1, negative, S.Integer(1)), S.Integer(1))
    expected = C.B.symrow(base)
    L.accumulate(expected, C.B.symrow(normals[8]), -3*u/7)
    expected[110] = -S.Rational(3, 49)*u*u
    A.equal(normalized, expected)
    negative_coordinates = SUR.linear_coordinates(normalized, base, full)
    assert not {i: v for i, v in negative_coordinates.items() if i < 15}
    A.equal({i-15: v for i, v in negative_coordinates.items() if 15 <= i < 24},
            {8: -3*u/7})

    # A useful mixed coefficient of the exact graph. The first orbit gauge
    # is -alpha*u*M1; second-order orbit gauges have zero normal projection.
    mixed = {i: v for i, v in gamma1.items() if weights[i] == 0}
    L.accumulate(mixed, C.infinitesimal_pullback(M1, normals[0]), -alpha)
    rem, mixed_coordinates = full.solve(mixed)
    assert not rem
    mixed_normal = {i-15: -F(7, 3)*v for i, v in mixed_coordinates.items()
                    if 15 <= i < 24}
    assert mixed_normal == {6: F(1, 6), 7: -F(7, 3)}

    x = S.symbols('x0:9')
    old_branches = json.loads(SUR.CERTIFICATE.read_text())['normal_graph_ideals']
    known = {name: [S.sympify(v, locals=dict(zip(map(str, x), x))) for v in values]
             for name, values in old_branches.items()}
    positive_graph = {x[0]: a, x[1]: -a**4, x[2]: 2*a*a, x[3]: a*a,
                      **{x[i]: S.Integer(0) for i in range(4, 9)}}
    fourteen_intersections = []
    for name in ('C14_I', 'C14_II'):
        restricted = [S.expand(v.subs(positive_graph)) for v in known[name]]
        gb = S.groebner([c]+restricted, a, c, order='lex', domain=S.QQ)
        assert list(gb) == [a*a, c]
        fourteen_intersections.append({'component': name,
            'restricted_positive_axis_equations': list(map(str, restricted)),
            'full_graph_intersection_ideal': ['c', 'a^2'],
            'full_intersection_ring': 'C[[s1,...,s13,a]]/(a^2)'})
    unit = S.eye(9)
    tangent = unit[:, 0].row_join(unit[:, 8])
    sp = unit[:, 1].row_join(unit[:, 6]+2*unit[:, 7])
    torus = (2*unit[:, 2]+unit[:, 3]).row_join(unit[:, 6]-2*unit[:, 7])
    ga = unit[:, 8].row_join(unit[:, 6]-2*unit[:, 7])
    assert tangent.row_join(sp).rank() == 4
    assert tangent.row_join(torus).rank() == 4
    assert tangent.row_join(ga).rank() == 3

    dependencies = [Path(__file__), Path(C.__file__), Path(B.__file__),
                    Path(SUR.__file__), C.CERTIFICATE, SUR.CERTIFICATE,
                    ROOT/'certificates/fivefold_qstar_open_local_structure.json',
                    ROOT/'certificates/fivefold_qstar_boundary_zero.json']
    return {'date': '2026-12-10', 'version': '0.56', 'field': 'Q',
        'source_sha256': {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest()
                          for p in dependencies},
        'full_model_dimensions': {'Euler': 126, 'orbit': 13, 'normal': 9,
            'image': 104, 'full_normal_local_dimension_from_prior_proof': 2},
        'actual_source_component': {'name': 'C15_S3',
            'source_full_T_G_H': source['T_G_H_dimensions'],
            'source_plus_H_rank': source['H_plus_line_rank']['rank'],
            'entire_transverse_line_Poisson': True},
        'actual_surface': {
            'formula': 'Phi_i(z,u)=z^w_i*Gamma_i(z*u)',
            'Gamma_exact_definition': degeneration['unambiguous_actual_target_curve'],
            'Gamma_source': str(C.CERTIFICATE.relative_to(ROOT)),
            'Cayley_denominator': degeneration['Cayley_denominator'],
            'all126_R_weights': weights,
            'negative_weight_Euler_indices': negative_indices,
            'Gamma0_all_negative_weights_zero': True,
            'Gamma1_weight_minus2_identically_zero': True,
            'negative_weight_t_divisibility': {'-1': 't', '-2': 't^2'},
            'extension_has_only_unit_denominators_at_origin': True,
            'Gamma1_weight_minus1': encode(tangent_u),
            'Gamma2_weight_minus2': encode(second_negative),
            'regular_value_is_bstar': True,
            'entire_Poisson_reason': 'actual rational curve, genuine H action, regular extension',
            'equivariance': 'Phi(s*z,s^-1*u)=s^2 R(s)^*Phi(z,u)',
            'normal_differential': {'z': [[0, '1']], 'u': [[8, '-3/7']]},
            'H_orbit_plus_surface_rank': rank},
        'positive_axis': {'whole_Euler_row': A.encode(positive),
            'normal_graph': A.encode(positive_normal),
            'orbit_coordinates_identically_zero': True, 'entire_Jacobi_zero': True},
        'negative_axis': {'whole_Euler_row': A.encode(negative),
            'entire_Jacobi_zero': True, 'first_gauge': C.T.GEO.encode_matrix(g1),
            'second_gauge': C.T.GEO.encode_matrix(g2),
            'gauge_order': 'g2^* (g1^* Phi(0,u))',
            'normalized_whole_Euler_row': A.encode(normalized),
            'normal_graph': [[8, '-3*u/7']],
            'exact_polynomial_equality_with_known_negative_curve': True},
        'specified_formal_branch': {
            'exact_primitive_map': 'psi=pr_slice Theta^-1 Phi; reparametrize by a=x0,c=x8',
            'Theta_definition': 'fixed R-equivariant 13-group-chart times the original orbit-complement slice',
            'Theta_ordered_exponential_Lie_indices': orbit_chart_indices,
            'Theta_slice_image_Euler_indices': derivative.selected,
            'formal_inverse_exists': True,
            'prime': '(x_j-phi_j(x0,x8):1<=j<=7)',
            'phi_definition': 'the unique graph of the exact primitive map, not a finite-jet fit',
            'normal_regular_dimension': 2, 'full_regular_dimension': 15,
            'minimal_prime_reason': 'actual closed regular2 image and full normal dimension2',
            'global_component': 'C15_S3', 'tangent_plane': '(x1,x2,x3,x4,x5,x6,x7)',
            'necessary_plane_label': 'p+(x6)',
            'positive_axis_phi': ['-a^4', '2*a^2', 'a^2', '0', '0', '0', '0'],
            'negative_axis_phi': ['0']*7,
            'mixed_quadratic_phi': {'phi6': 'a*c/6', 'phi7': '-7*a*c/3'},
            'mixed_coefficients_used_to_infer_full_prime': False},
        'specified_branch_intersections': [
            {'component': 'Sp1 specified branch', 'restricted_ideal': ['a', 'c'],
             'full_intersection_ring': 'C[[s1,...,s13]]'},
            {'component': 'torus specified branch', 'restricted_ideal': ['a', 'c'],
             'full_intersection_ring': 'C[[s1,...,s13]]'},
            {'component': 'Ga specified branch', 'restricted_ideal': ['a'],
             'full_intersection_ring': 'C[[s1,...,s13,c]]'},
            *fourteen_intersections],
        'scope': {'at_least_four_distinct_regular15_formal_branches': True,
            'whole_S3_completion_unibranch_claimed': False,
            'all_bstar_formal_branches_exhausted': False,
            'full_bstar_primary_structure_claimed': False,
            'remaining_necessary_plane': 'p+(x8)'}}


def main():
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    report = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(report, indent=2, ensure_ascii=False)+'\n')
    else:
        assert report == json.loads(CERTIFICATE.read_text())
    print('PASS: actual S3 boundary surface, regular15 formal branch and five exact intersections')


if __name__ == '__main__':
    main()
