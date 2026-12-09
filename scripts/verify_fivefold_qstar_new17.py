#!/usr/bin/env python3
"""All-parameter geometry and full automorphisms of the qstar new 17-plane.

2026-12-10 / v0.49.  Reconstruct the entire Euler family and fifteen group
vectors.  Constant minors prove that every parameter has the same stabilizer
Lie line.  The complete normalizer, not only its Lie algebra, is evaluated in
all 126 coefficients.  The manuscript proves necessity and invariant-field
identifications.  Rational coordinate identities hold for every complex u,v.
No classification of all boundary orbits of the component is asserted.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_pencils as Q
import verify_fivefold_qstar_geometry as GEO

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_new17.json'
P, V, L = Q.P, Q.V, Q.L


def family(u, v):
    row = Q.sympy_row(Q.pencil(6, 0))
    row.update({29: u, 15: 8*v, 88: v})
    return row


def matrix_encode(matrix):
    return [[str(S.factor(c)) for c in row] for row in matrix.tolist()]


def equal_matrix(left, right):
    assert (left-right).applyfunc(S.cancel) == S.zeros(*left.shape)


def geometry(E):
    a, b, c, d, e, u, v = S.symbols('a b c d e u v')
    coordinates = (a, b, c, d, e)
    tensor = V.combine(family(u, v), E)
    matrix = GEO.chart_matrix(tensor, coordinates)
    expected = [8*a*b*(b*v-1), (b*v-1)*(8*a*c+8*b*b-1), -4*a*d,
                4*a*e*(2*b*v-1), 8*b*c*(b*v-1), -8*a*b*e*v, 0,
                -8*a*c*e*v-8*b*b*e*v+4*c*d+e*v,
                -4*c*e*(2*b*v-1),
                -8*a*c+8*a*e*e*v+8*b*b+2*b*u+4*d*e+1]
    assert [S.factor(matrix[i, j]-q) for (i, j), q in
            zip(Q.CHART_PAIRS, expected)] == [0]*10
    h = (a*c-b*b-S.Rational(1, 8))/b
    yy, zz = v-1/b, e/b
    dd = d-v*a*e/(b*v-1)
    ww = S.factor(zz*dd-2*h+u/2)
    xx = a/ww
    new = S.Matrix([h, xx, yy, zz, ww])
    jac = new.jacobian(coordinates)
    X, Y, Z, W, H = S.symbols('X Y Z W h')
    normal = S.zeros(5)
    normal[1, 2] = 8*xx*yy
    normal[2, 1] = -normal[1, 2]
    normal[3, 4] = -4*zz*ww
    normal[4, 3] = -normal[3, 4]
    equal_matrix(jac*matrix*jac.T, normal)
    bb = 1/(v-Y)
    inverse = {a: X*W, b: bb,
               c: (bb*bb+H*bb+S.Rational(1, 8))/(X*W),
               d: (W+2*H-u/2)/Z+v*X*W*Z/Y, e: Z*bb}
    assert [S.cancel(q.subs(inverse, simultaneous=True)-r) for q, r in
            zip(new, [H, X, Y, Z, W])] == [0]*5
    forward = dict(zip([H, X, Y, Z, W], new))
    assert all(S.cancel(q.subs(forward, simultaneous=True)-s) == 0
               for s, q in inverse.items())
    scale = S.Symbol('s', nonzero=True)
    log_matrix = S.zeros(5)
    log_matrix[1, 2], log_matrix[2, 1] = 8*scale*X*Y, -8*scale*X*Y
    log_matrix[3, 4], log_matrix[4, 3] = -4*scale*Z*W, 4*scale*Z*W
    inversion = S.Matrix([H, X, 1/Y, Z, 1/W]).jacobian((H, X, Y, Z, W))
    target_opposite = (-log_matrix).subs({Y: 1/Y, W: 1/W}, simultaneous=True)
    equal_matrix(inversion*log_matrix*inversion.T, target_opposite)
    return {'Euler_plane': Q.G.encode(family(u, v)),
            'chart_upper_triangle': [str(S.factor(q)) for q in expected],
            'new_coordinates_h_X_Y_Z_W': list(map(str, new)),
            'inverse_a_b_c_d_e': [str(inverse[t]) for t in coordinates],
            'all_brackets_and_both_inverse_compositions_verified': True,
            'domain': 'a*b*e*(b*v-1)*w != 0',
            'image': 'A1_h times {(X,Y,Z,W) in Gm^4 : Y != v}',
            'nonzero_brackets': ['{X,Y}=8*X*Y', '{Z,W}=-4*Z*W'],
            'all_complex_parameters_allowed': True,
            'opposite_scalar_isomorphism': '(h,X,Y,Z,W) -> (h,X,1/Y,Z,1/W)',
            'opposite_scalar_bracket_identity_verified': True,
            'nonzero_scalar_birational_classification': 's2 = s1 or -s1, by constant log-commutator set 4*s*Z',
            'rational_centre': 'C(h)',
            'leaves_of_this_open': 'connected fibres h=kappa',
            'no_rational_Darboux_pair_uses_Laurent_trace_proof': True}


def lie_data(E, lie):
    u, v = S.symbols('u v')
    coordinates = L.Span()
    for i, tensor in enumerate(E):
        coordinates.add(P.sparse_column(tensor), i)
    columns = []
    for field in lie:
        column = {}
        for scalar, row in [(S.Integer(1), Q.pencil(6, 0)),
                            (u, {29: Q.Q(1)}),
                            (v, {15: Q.Q(8), 88: Q.Q(1)})]:
            rem, values = coordinates.solve(P.sparse_column(
                P.lie_derivative(field, V.combine(row, E))))
            assert not rem
            for i, value in values.items():
                column[i] = column.get(i, 0)+scalar*S.Rational(str(value))
        columns.append(column)
    matrix = S.Matrix(126, 15, lambda i, j: columns[j].get(i, 0))
    assert matrix[:, 12] == matrix[:, 13]
    selections = [([0, 3, 5], [44, 71, 116]),
                  ([1, 4, 7], [20, 24, 69]),
                  ([8, 11], [25, 34]), ([9, 10], [14, 51]),
                  ([2, 6, 12, 14], [41, 55, 125, 26])]
    records = []
    for columns, rows in selections:
        small = matrix[rows, columns]
        determinant = S.factor(small.det())
        assert determinant.is_number and determinant != 0
        records.append({'Lie_columns': columns, 'Euler_rows': rows,
                        'matrix': matrix_encode(small),
                        'constant_nonzero_determinant': str(determinant)})
    full_columns = [j for cc, _ in selections for j in cc]
    full_rows = [i for _, rr in selections for i in rr]
    full_minor = S.factor(matrix[full_rows, full_columns].det())
    assert full_minor.is_number and full_minor != 0
    assert matrix[62, :] == S.zeros(1, 15)
    assert family(u, v)[62] == -1
    normals = S.zeros(126, 2)
    normals[29, 0], normals[15, 1], normals[88, 1] = 1, 8, 1
    normal_minor = matrix[:, [2, 6, 12, 14]].row_join(normals)[
        [15, 26, 29, 41, 55, 103], :]
    assert S.factor(normal_minor.det()) == 81920
    return {'all_parameter_G_orbit_dimension': 14,
            'all_parameter_H_orbit_dimension': 15,
            'Lie_generator': 'diag(1,-1,0,-1,1)',
            'five_constant_minors': records,
            'combined_constant_14_minor': str(full_minor),
            'combined_14_columns': full_columns, 'combined_14_rows': full_rows,
            'H_scalar_independence': 'all group columns have Euler62=0; Pi has Euler62=-1',
            'H_plus_plane_rank_for_all_parameters': 17,
            'plane_transversality_minor_rows': [15, 26, 29, 41, 55, 103],
            'plane_transversality_minor': '81920',
            'does_not_infer_full_scheme_smoothness_for_all_parameters': True}


def normalizer_data():
    u, v, A, B, C, D, rho, tau = S.symbols('u v A B C D rho tau')
    base = S.zeros(5)
    for j, (i, sign) in enumerate([(0, 1), (4, 1), (2, 1), (3, 1), (1, -1)]):
        base[i, j] = sign
    omega = Q.omega()
    assert base.T*omega*base == omega
    cmat = base*Q.centralizer(S.Matrix([[A, B], [C, D]]), rho)*base.inv()
    Weyl = S.zeros(5)
    Weyl[2, 2] = 1
    for i in [0, 1]:
        Weyl[i, i+3], Weyl[i+3, i] = -1, 1
    torus = S.diag(tau, 1/tau, 1, 1/tau, tau)
    equal_matrix(cmat*torus, torus*cmat)
    equal_matrix(Weyl*torus*Weyl.inv(), torus.inv())
    result = []
    out_c = Q.G.A.pullback(cmat, family(u, v), rho)
    out_w = Q.G.A.pullback(cmat*Weyl, family(u, v), rho)
    assert out_c[62] == -1 and out_c[93] == 1
    assert out_w[62] == 1 and out_w[93] == -1
    delta = A*D-B*C
    for output in [out_c, out_w]:
        assert len(output) == 17
    # Algebraic forcing rows used in the manuscript; these are full coefficients.
    assert S.cancel(out_c[119]*D-out_c[125]*C) == 0
    assert S.cancel(out_w[119]*(A*v-C)+out_w[125]*(B*v-D)) == 0
    R = v*v+2*u*v+8
    N = (v*v+8)*u+16*v
    for epsilon in [1, -1]:
        sub = {A: tau, B: 0, C: 0, D: epsilon*tau}
        reduced = {i: S.cancel(q.subs(sub).subs(rho**2, epsilon))
                   for i, q in out_c.items()}
        Q.G.A.equal(reduced, family(epsilon*u, epsilon*v))
        sub_anti = {A: epsilon*tau*v/8, B: tau,
                    C: epsilon*tau, D: tau*v}
        reduced = {i: S.cancel(q.subs(sub_anti).subs(
            rho**2, epsilon*R/(v*v-8))) for i, q in out_w.items()}
        target = family(-epsilon*N/R, epsilon*v)
        Q.G.A.equal(reduced, {i: -q for i, q in target.items()})
        result.append({'epsilon': epsilon,
                       'centralizer_parameters': ['A=tau', 'B=C=0',
                                                  'D=epsilon*tau', 'rho^2=epsilon'],
                       'centralizer_target': [str(epsilon*u), str(epsilon*v)],
                       'anti_parameters': ['A=epsilon*tau*v/8', 'B=tau',
                                           'C=epsilon*tau', 'D=tau*v',
                                           'rho^2=epsilon*(v^2+2*u*v+8)/(v^2-8)'],
                       'anti_open': '(v^2-8)*(v^2+2*u*v+8) != 0',
                       'anti_target': [str(-epsilon*N/R), str(epsilon*v)],
                       'anti_Poisson_multiplier': '-1'})
    t = (u+v)/(u*v+8)
    transformed = {u: -N/R, v: v}
    assert S.cancel(t.subs(transformed, simultaneous=True)+t) == 0
    assert S.cancel((-N/R).subs(transformed, simultaneous=True)-u) == 0
    assert S.cancel(t.subs({u: -u, v: -v}, simultaneous=True)+t) == 0
    assert S.expand(u*R+N-2*(u+v)*(u*v+8)) == 0
    return {'torus': matrix_encode(torus),
            'centralizer_matrix': matrix_encode(cmat),
            'Weyl_matrix': matrix_encode(Weyl),
            'all_centralizer_Euler_coefficients': Q.G.encode(out_c),
            'all_anti_Euler_coefficients': Q.G.encode(out_w),
            'all_coefficient_conjugacies': result,
            'normalizer_exhaustion_uses_full_Lie_line_and_eigenspaces': True,
            'G_equivalence_on_plane': '(u2,v2)=(u,v) or (-u,-v)',
            'H_equivalence_on_plane': 'G equivalence or either anti target on its stated open',
            'rational_coordinate_t': str(t),
            'generic_H_invariant_field': 'C(v^2,t^2)',
            'generic_G_invariant_field': 'C(v^2,t^2,s*v/t), with scalar s',
            'component_boundary_outside_H_saturation_not_classified': True}


def groups():
    u, v, t, r = S.symbols('u v t rho')
    torus = S.diag(t, 1/t, 1, 1/t, t)
    sign = S.diag(S.I, S.I, S.I, -S.I, -S.I)
    assert sign.T*Q.omega()*sign == Q.omega()
    assert sign.det() == S.I
    Q.G.A.equal(Q.G.A.pullback(sign, family(u, v), S.I), family(-u, -v))
    assert sign*sign == -S.eye(5)
    swap = S.zeros(5)
    for i, j in [(0, 1), (1, 0), (2, 2), (3, 4), (4, 3)]:
        swap[i, j] = 1
    assert swap*swap == S.eye(5)
    equal_matrix(swap*torus*swap.inv(), torus.inv())
    Q.G.A.equal(Q.G.A.pullback(swap, family(u, 0), S.Integer(1)),
                {i: -q for i, q in family(u, 0).items()})
    J = S.Matrix([[0, 1, 0, -v/8, 0],
                  [8/(v*v-8), 0, 0, 0, -v/(v*v-8)],
                  [0, 0, r, 0, 0],
                  [8*v/(v*v-8), 0, 0, 0, -8/(v*v-8)],
                  [0, v, 0, -1, 0]])
    equal_matrix(J.T*Q.omega()*J, Q.omega())
    equal_matrix(J*torus*J.inv(), torus.inv())
    equal_matrix(J*J, S.diag(-1, -1, r*r, -1, -1))
    for uu, rr in [(-v, S.I), (-8/v, S.Integer(1))]:
        Q.G.A.equal(Q.G.A.pullback(J.subs(r, rr), family(uu, v), rr),
                    {i: -q for i, q in family(uu, v).items()})
    J0 = J.subs({v: 0, r: S.I})
    equal_matrix(sign*J0, J0*sign)
    assert J0*J0 == -S.eye(5)
    return {'sign_involution_projective_matrix': matrix_encode(sign),
            'split_at_v_zero_matrix': matrix_encode(swap),
            'anti_self_conjugacy_matrix_J': matrix_encode(J),
            'anti_H_scalar': '-1',
            'J_square': 'diag(-1,-1,rho^2,-1,-1)',
            'G_full_group': 'T except at (0,0), where T times mu2',
            'H_full_groups': [
                {'parameters': '(u,v)=(0,0)', 'group': '(T semidirect mu2) times mu2'},
                {'parameters': 'v=0,u!=0', 'group': 'T semidirect mu2'},
                {'parameters': 'u+v=0,v!=0,v^2!=8', 'group': 'T semidirect mu2'},
                {'parameters': 'u*v+8=0,v^2!=8',
                 'group': 'T union j*T; j*t*j^-1=t^-1, j^2=T(-1); nonsplit'},
                {'parameters': 'all remaining parameters', 'group': 'T'}],
            'excluded_curve_intersections_v_squared_8_have_group_T': True,
            'all_finite_components_follow_from_full_normalizer_not_Lie_alone': True}


def compute():
    E, *_ = Q.POS.local_basis()
    _, _, _, lie = Q.G.C.C.chart_model()
    ctx = flint.fmpq_mpoly_ctx.get(('u', 'v'))
    u, v = ctx.gens()
    row = {i: ctx.constant(c) for i, c in Q.pencil(6, 0).items()}
    row.update({29: u, 15: 8*v, 88: v})
    tensor = V.combine(row, E)
    assert not any(P.linearized(tensor, tensor))
    report = {'version': '0.49', 'date': '2026-12-10',
              'all_parameter_intrinsic_Jacobi_zero': True,
              'geometry': geometry(E), 'Lie_and_transversality': lie_data(E, lie),
              'full_normalizer_and_equivalence': normalizer_data(),
              'full_stabilizer_groups': groups(),
              'verification_kind': 'exact rational and symbolic arithmetic; manuscript supplies exhaustion proofs',
              'formal_proof_assistant': False}
    return report


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    report = compute()
    data = json.dumps(report, ensure_ascii=False, indent=2, sort_keys=True)+'\n'
    if args.write:
        CERTIFICATE.write_text(data)
        print('WROTE', CERTIFICATE.relative_to(ROOT))
    else:
        assert json.loads(CERTIFICATE.read_text()) == report
    print('PASS: all-parameter qstar new17 geometry, normalizer, equivalence and full groups')


if __name__ == '__main__':
    main()
