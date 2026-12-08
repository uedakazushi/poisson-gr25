#!/usr/bin/env python3
"""Exact rational linearization of dense open parts of the full E/F components.

Reconstruct each family from the full 126-direction triangular Euler model,
check all intrinsic Jacobi coefficients, and conjugate to explicit linear
Poisson tensors.  This verifies whole parameter families, not interpolation.
The Lie normal forms, the F Jordan divisor, and the generic Ga2 stabilizer
generators are checked separately.  No exhaustive boundary classification or
global component assignment is inferred from these calculations.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_lv_orbit_boundary as O
import verify_fivefold_rho_leaves as R
import verify_fivefold_ef_global as G

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_ef_linear_family.json'
C, P, V, A = O.C, O.P, O.V, O.A
F = flint.fmpq


class PolynomialSpan:
    """Extend an already computed rational splitting to a polynomial ring."""
    def __init__(self, rational_span):
        self.span = rational_span

    def solve(self, column):
        vector, lift = dict(column), {}
        for pivot, (old, old_lift) in sorted(self.span.pivots.items()):
            scalar = vector.get(pivot, 0)
            if scalar:
                C.L.accumulate(vector, old, -scalar)
                C.L.accumulate(lift, old_lift, scalar)
        return vector, lift


def equal_matrix(left, right):
    assert left.shape == right.shape
    assert all(S.cancel(value) == 0 for value in left-right)


def graph_point(ctx, seven):
    t, s, j, z, ell, n, k = seven
    point = [ctx.constant(0)]*25
    for i, value in {
        0:n-t+k-2*s-z, 1:2*s, 2:-2*s, 3:ell-k/4, 5:z,
        11:j+k/4, 12:k, 13:s-k/4, 15:k/2, 19:t,
        22:2*s*s-t*z-k*k/8,
    }.items():
        point[i] = value
    return point


def matrix_encode(matrix):
    return [[str(S.factor(value)) for value in row] for row in matrix.tolist()]


def linear_matrix(family, pars, variables):
    a, b, c, d, e = variables
    if family == 'E':
        t, z, s = pars
        LL = z*a+t*c
        entries = [2*t*b,2*LL,4*t*b,4*t*b,2*z*b,
                   2*LL,2*LL,4*z*b,4*z*b,8*s*(e-d)]
    else:
        w, gamma, delta = pars
        LL = a+c
        entries = [2*w*b,2*w*LL,4*w*b,2*w*(gamma+2)*b,
                   2*w*b,w*(2*LL-gamma*b),w*(2*LL-gamma*b),
                   2*w*(gamma+2)*b,4*w*b,
                   -w*(gamma*(delta-gamma)*b+2*gamma*LL+delta*(d-e))]
    matrix = S.zeros(5)
    for (i,j), value in zip(((i,j) for i in range(5) for j in range(i+1,5)),entries):
        matrix[i,j],matrix[j,i] = value,-value
    return matrix


def diagonal_matrix(coordinates, weights):
    """Coordinates are two commuting quotient lifts and three ideal vectors."""
    result = S.zeros(5)
    for i in range(2):
        for j in range(3):
            result[i,j+2] = weights[i,j]*coordinates[j+2]
            result[j+2,i] = -result[i,j+2]
    return result


def lie_normal_form(family, pars, variables, matrix):
    a,b,c,d,e = variables
    if family == 'E':
        t,z,s = pars
        q = S.Symbol('q')
        LL = z*a+t*c
        coordinates = S.Matrix([a,d-2*b,d-e,LL+2*q*b,LL-2*q*b])
        weights = S.Matrix([[0,2*t,2*t],[8*s,-4*q,4*q]])
        jacobian = coordinates.jacobian(variables)
        remainder = jacobian*matrix*jacobian.T-diagonal_matrix(coordinates,weights)
        for value in remainder:
            numerator = S.cancel(value).as_numer_denom()[0]
            assert S.rem(numerator,q*q-t*z,q) == 0
        assert S.factor(jacobian.det()) == -4*q*t
        # The rational, split metabelian form precedes adjoining the square root.
        rational_coordinates = S.Matrix([a,d-2*b,b,LL,d-e])
        rational_jacobian = rational_coordinates.jacobian(variables)
        assert S.factor(rational_jacobian.det()) == -t
        quotient_actions = [S.diag(2*t,2*t,0),
                            S.Matrix([[0,-8*t*z,0],[-2,0,0],[0,0,8*s]])]
        relation = [-q/s,-S.Integer(1),S.Integer(1)]
        report = {
            'linearization_open':'t != 0',
            'diagonalization_open':'t*z != 0; q^2=t*z',
            'actual_derived_ideal_has_dimension_three_on':'s*t != 0',
            'derived_dimension_on_s_zero_t_nonzero':2,
            'center_on_t_nonzero':'C*(d-e) if s=0; zero otherwise',
            'square_root_extension':'Q(t,z,s)[q]/(q^2-t*z)',
            'joint_weight_relation_on_s_nonzero':list(map(str,relation)),
        }
    else:
        w,gamma,delta = pars
        LL = a+c
        coordinates = S.Matrix([a,d-2*b,LL+2*b,d-e+gamma*b,
                                LL-(gamma+4)*b/2])
        weights = S.Matrix([[2*w,0,2*w],[-4*w,w*delta,w*(gamma+4)]])
        jacobian = coordinates.jacobian(variables)
        equal_matrix(jacobian*matrix*jacobian.T,diagonal_matrix(coordinates,weights))
        assert S.cancel(jacobian.det()-(gamma+8)/2) == 0
        rational_coordinates = S.Matrix([a,d-2*b,b,LL,d-e+gamma*b])
        rational_jacobian = rational_coordinates.jacobian(variables)
        assert rational_jacobian.det() == -1
        quotient_actions = [S.diag(2*w,2*w,0),
                            w*S.Matrix([[gamma,-2*(gamma+4),0],[-2,0,0],[0,0,delta]])]
        relation = [-S.Integer(1),-(gamma+8)/delta,S.Integer(1)]
        assert (weights*S.Matrix(relation)).applyfunc(S.cancel) == S.zeros(2,1)
        jordan_coordinates = S.Matrix([a,d-2*b,LL+2*b,b,d-e-8*b])
        jj = jordan_coordinates.jacobian(variables)
        expected = S.zeros(5)
        for i,j,value in [(0,2,2*w*jordan_coordinates[2]),
                          (0,3,2*w*jordan_coordinates[3]),
                          (1,2,-4*w*jordan_coordinates[2]),
                          (1,3,-2*w*jordan_coordinates[2]-4*w*jordan_coordinates[3]),
                          (1,4,w*delta*jordan_coordinates[4])]:
            expected[i,j],expected[j,i] = value,-value
        equal_matrix(jj*matrix.subs(gamma,-8)*jj.T,expected)
        assert jj.det() != 0
        report = {
            'linearization_open':'w*delta != 0',
            'diagonalization_open':'w*delta*(gamma+8) != 0',
            'actual_derived_ideal_has_dimension_three_on':'w*delta != 0',
            'center_on_linearization_open':'zero',
            'joint_weight_relation':list(map(str,relation)),
            'Jordan_divisor':'gamma=-8; w*delta != 0',
            'Jordan_coordinates':list(map(str,jordan_coordinates)),
            'Jordan_quotient_action_on_first_two_ideal_vectors':
                matrix_encode(w*S.Matrix([[-4,-2],[0,-4]])),
            'Jordan_identity_checked':True,
        }
    # In this basis the three-dimensional ideal is abelian, and the two lifts commute.
    transformed = rational_jacobian*matrix*rational_jacobian.T
    assert S.expand(transformed[0,1]) == 0
    assert transformed[2:5,2:5].applyfunc(S.expand) == S.zeros(3)
    for i in range(2):
        for j in range(3):
            expected = sum(quotient_actions[i][k,j]*rational_coordinates[k+2]
                           for k in range(3))
            assert S.expand(transformed[i,j+2]-expected) == 0
    report.update({
        'rational_split_coordinates':list(map(str,rational_coordinates)),
        'rational_split_change_determinant':str(S.factor(rational_jacobian.det())),
        'two_quotient_actions':list(map(matrix_encode,quotient_actions)),
        'diagonal_coordinates':list(map(str,coordinates)),
        'diagonal_change_determinant':str(S.factor(jacobian.det())),
        'joint_weight_matrix':matrix_encode(weights),
        'all_linear_coordinate_bracket_identities_checked':True,
    })
    return report


def affine_isomorphism_counterexample(E,weights,bases,D0,N1,N2,lie,variables,coordinates):
    """Same linear Lie--Poisson chart, distinct global Poisson tangent spaces."""
    seven = list(map(F,[2,1,-1,2,1,2,4]))
    point = G.positive_values(seven)
    tensor,_ = O.reconstruct_with_derivative(
        point,[F(0)]*25,E,weights,bases[0],D0,N1,N2)
    assert not any(P.linearized(tensor,tensor))
    remainder,source = coordinates.solve(P.sparse_column(tensor))
    assert not remainder
    t,s,j,z,ell,n,k = seven
    assert seven == [t,s,s-t,z,z-s,t+z-2*s,4*s]
    w,gamma,delta = S.Integer(2),S.Integer(0),S.Integer(4)
    alpha,beta = (gamma+delta)/8,1+(7*gamma-delta)/8
    nu = 3-2*beta+beta*beta-2*alpha*beta-3*alpha*alpha
    assert seven == [F(str(value)) for value in
                     [w,w*alpha,-w*beta,w,w*beta,w*nu,4*w*alpha]]
    change = S.Matrix([[1,0,0,0,0],[0,1,0,0,-S.Rational(1,4)],
                       [0,0,1,0,0],[2,0,0,1,0],[0,2,0,0,S.Rational(1,2)]])
    canonical = A.pullback(change,{i:S.Rational(str(value)) for i,value in source.items()},S.Integer(1))
    matrix = R.chart_matrix(canonical,E,variables)
    equal_matrix(matrix,linear_matrix('F',(w,gamma,delta),variables))
    a,b,c,d,e = variables
    LL,AA,DD = a+c,a,d-2*b
    source_coordinates = S.Matrix([AA/2,(DD-AA)/8,LL+2*b,d-e,LL-2*b])
    weights_matrix = S.Matrix([[2,0,2],[-S.Rational(3,2),1,S.Rational(1,2)]])
    jj = source_coordinates.jacobian(variables)
    assert jj.det() == S.Rational(1,4)
    equal_matrix(jj*matrix*jj.T,diagonal_matrix(source_coordinates,weights_matrix))
    plane_row = G.family('F',0,-S.Rational(5,4))
    plane = V.combine({i:F(str(value)) for i,value in plane_row.items()},E)
    plane_matrix = R.chart_matrix(plane_row,E,variables)
    plane_coordinates = S.Matrix([(a-2*c)/3,d-S.Rational(5,12)*b,
                                 a+2*b+c,b-d+e,S.Rational(3,4)*(a+c)-b/2])
    kk = plane_coordinates.jacobian(variables)
    assert kk.det() == -2
    equal_matrix(kk*plane_matrix*kk.T,diagonal_matrix(plane_coordinates,weights_matrix))
    witnesses = {}
    for name,q,expected in [('intersection_point',tensor,(19,12,12)),
                            ('F_plane_u0_v_minus5over4',plane,(15,13,13))]:
        assert not any(P.linearized(q,q))
        jacobian = [P.sparse_column(P.linearized(q,e)) for e in E]
        orbit = [P.sparse_column(P.lie_derivative(field,q)) for field in lie]
        derivative,dc = G.rank_witness(jacobian)
        gg,gc = G.rank_witness(orbit)
        hh,hc = G.rank_witness(orbit+[P.sparse_column(q)])
        observed = (126-len(derivative),len(gg),len(hh))
        assert observed == expected
        witnesses[name] = {'full_tangent_G_H_dimensions':list(observed),
                           'full_Jacobi_rank_certificate':dc,
                           'G_orbit_rank_certificate':gc,'H_orbit_rank_certificate':hc}
    return {'common_t_s_j_z_ell_n_k':list(map(str,seven)),
            'point_lies_in_both_E_and_F':True,
            'F_parameters_w_gamma_delta':['2','0','4'],
            'source_full_Euler_coordinates':G.encode(source),
            'source_symplectic_change':matrix_encode(change),
            'source_linear_Euler_coordinates':A.encode(canonical),
            'source_linear_chart_coordinates':list(map(str,source_coordinates)),
            'comparison_plane_parameters_u_v':['0','-5/4'],
            'comparison_plane_full_Euler_coordinates':A.encode(plane_row),
            'comparison_plane_linear_chart_coordinates':list(map(str,plane_coordinates)),
            'joint_weight_matrix':matrix_encode(weights_matrix),
            'both_constant_cocycles_zero':True,
            'both_invertible_linear_chart_bracket_identities_checked':True,
            'exact_rank_witnesses':witnesses,
            'global_G_and_H_nonconjugacy_from_full_tangent_dimension':True}


def compute():
    E,weights,bases,D0,N1,N2 = C.local_basis()
    _,_,_,lie = C.C.chart_model()
    rational_coordinates = C.L.Span()
    for i,e in enumerate(E):
        rational_coordinates.add(P.sparse_column(e),i)
    coordinates, derivative = PolynomialSpan(rational_coordinates),PolynomialSpan(D0)
    variables = S.symbols('a b c d e')
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    reports = {}
    for family in ('E','F'):
        parameter_names = ('t','z','s') if family == 'E' else ('w','gamma','delta')
        ctx = flint.fmpq_mpoly_ctx.get(parameter_names)
        pars = S.symbols(' '.join(parameter_names))
        if family == 'E':
            t,z,s = ctx.gens()
            seven = [t,s,s-t,z,z-s,t+z-2*s,4*s]
            tt,zz,_ = pars
            radical_shear = S.Integer(0)
            sample_sub = dict(zip(pars,[4,3,1]))
        else:
            w,gamma,delta = ctx.gens()
            aa,bb = (gamma+delta)/8,1+(7*gamma-delta)/8
            nn = w*(3-2*bb+bb*bb-2*aa*bb-3*aa*aa)
            seven = [w,w*aa,-w*bb,w,w*bb,nn,4*w*aa]
            ww,gg,dd = pars
            tt = zz = ww
            radical_shear = gg/(ww*dd)
            sample_sub = dict(zip(pars,[1,-1,1]))
        point = graph_point(ctx,seven)
        tensor,_ = O.reconstruct_with_derivative(
            point,[ctx.constant(0)]*25,E,weights,bases[0],derivative,N1,N2)
        assert not any(P.linearized(tensor,tensor))
        remainder,row_polynomial = coordinates.solve(P.sparse_column(tensor))
        assert not remainder
        locals_map = dict(zip(parameter_names,pars))
        row = {i:S.sympify(str(value),locals=locals_map) for i,value in row_polynomial.items()}
        change = S.Matrix([[1,0,0,0,0],
                           [0,1,0,0,-1/(2*tt)],
                           [0,0,1,radical_shear,0],
                           [zz,0,0,1,0],
                           [0,tt,0,0,S.Rational(1,2)]])
        equal_matrix(change.T*omega*change,omega)
        assert change.det() == 1 and change[:,2] == S.eye(5)[:,2]
        canonical = A.pullback(change,row,S.Integer(1))
        assert set(weights[i] for i in canonical) == {1}
        A.equal(A.pullback(change.inv(),canonical,S.Integer(1)),row)
        matrix = R.chart_matrix(canonical,E,variables).applyfunc(S.factor)
        expected = linear_matrix(family,pars,variables)
        equal_matrix(matrix,expected)
        assert all(S.Poly(value,*variables).total_degree() <= 1 for value in matrix)
        assert matrix.subs(dict.fromkeys(variables,0)) == S.zeros(5)
        normal = lie_normal_form(family,pars,variables,expected)

        # Integrate the two nilpotent generators in the full projective action.
        NN,MM = S.zeros(5),S.zeros(5)
        NN[0,3],NN[1,4] = 1,-zz/tt
        MM[2,3] = MM[2,4] = 1
        assert NN*NN == MM*MM == NN*MM == MM*NN == S.zeros(5)
        uu,vv = S.symbols('u v')
        unipotent = S.eye(5)+uu*NN+vv*MM
        equal_matrix(unipotent.T*omega*unipotent,omega)
        A.equal(A.pullback(unipotent,canonical,S.Integer(1)),canonical)
        symmetric = S.diag(1,-zz/tt)
        radical_covector = S.Matrix([[1,1]])
        contraction = S.factor((radical_covector*symmetric.inv()*radical_covector.T)[0])
        assert S.cancel(contraction-(zz-tt)/zz) == 0

        # At one point the full G rank is 13; two independent generators give
        # the opposite generic bound.  This asserts generic rank, not all strata.
        sample_row = {i:F(str(value.subs(sample_sub))) for i,value in canonical.items()}
        sample_tensor = V.combine(sample_row,E)
        orbit = C.L.Span()
        for i,field in enumerate(lie):
            orbit.add(P.sparse_column(P.lie_derivative(field,sample_tensor)),i)
        assert len(orbit) == 13
        reports[family] = {
            'parameter_names':list(parameter_names),
            'common_t_s_j_z_ell_n_k':list(map(str,seven)),
            'positive_25_coordinates':list(map(str,point)),
            'source_full_Euler_coordinates':A.encode(row),
            'all_intrinsic_Jacobi_coefficients_zero_as_polynomials':True,
            'symplectic_change':matrix_encode(change),
            'change_preserves_rank_four_form_radical_and_determinant_one':True,
            'canonical_full_Euler_coordinates':A.encode(canonical),
            'full_Euler_pullback_and_inverse_checked':True,
            'canonical_only_weight_one':True,
            'linear_Poisson_upper':{
                str(variables[i])+str(variables[j]):str(S.factor(matrix[i,j]))
                for i in range(5) for j in range(i+1,5)},
            'Lie_normal_form':normal,
            'two_Ga_generators':list(map(matrix_encode,[NN,MM])),
            'whole_two_parameter_unipotent_action_checked':True,
            'generic_G_orbit_dimension':13,
            'generic_G_stabilizer_identity_component':'Ga2',
            'rank13_witness_parameters':{str(k):str(v) for k,v in sample_sub.items()},
            'rank13_witness_selected_G_columns':list(orbit.selected),
            'symmetric_block':matrix_encode(symmetric),
            'radical_covector':['1','1'],
            'radical_covector_inverse_symmetric_contraction':str(contraction),
            'contraction_defined_on':'t*z != 0' if family == 'E' else 'w != 0',
            'full_finite_stabilizer_not_computed':True,
        }
    counterexample = affine_isomorphism_counterexample(
        E,weights,bases,D0,N1,N2,lie,variables,rational_coordinates)
    dependencies = [Path(__file__),Path(O.__file__),Path(C.__file__),
                    Path(A.__file__),Path(R.__file__),Path(G.__file__)]
    return {
        'date':'2026-12-08','version':'v0.39',
        'field':'Q; the E diagonalization adjoins q with q^2=t*z',
        'whole_parameter_identities_not_sample_interpolation':True,
        'all_126_intrinsic_Euler_directions_retained':True,
        'direct_source_sha256':{
            str(path.relative_to(ROOT)):sha256(path.read_bytes()).hexdigest()
            for path in dependencies},
        'families':reports,
        'affine_Lie_isomorphism_not_global_isomorphism':counterexample,
        'global_component_assignment_not_claimed_by_this_verifier':True,
        'excluded_boundary_strata_not_classified':True,
        'formal_proof_assistant_not_used':True,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: full E/F linearization, Lie forms, Jordan divisor, Ga2, and affine/global isomorphism counterexample.')
