#!/usr/bin/env python3
"""Exact inputs for the integral fixed-evaluation fibres of the L/V open orbits.

The verifier reconstructs the canonical tensors from their full Euler rows,
checks the complete origin/evaluation stabilizer coefficients, both ordered-root
normalizations, the omitted b=0 locus for L, and points on the unique chart
boundary.  Integrality and faithfully flat descent use the manuscript proof;
they are not inferred from samples or finite-field tests.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_fivefold_constant_core as K
import verify_fivefold_constant_strata as C
import verify_fivefold_rho_leaves as R
import verify_fivefold_rho_stabilizers as A


ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_lv_evaluation_fibers.json'


def equal_matrix(left, right):
    assert left.shape == right.shape
    assert all(K.zero(x) for x in left-right)


def normal_matrix(y, z, h, horizontal=S.Integer(1)):
    result = S.zeros(5)
    result[0,2] = horizontal
    result[1,3], result[1,4], result[3,4] = y, z, h
    return result-result.T


def derivative(matrix, vertical=S.Integer(1)):
    result = K.linear_chart_GL2(matrix)
    result[3:5,3:5] = vertical*matrix
    return result


def upper(matrix, variables):
    return {str(variables[i])+str(variables[j]):str(S.factor(matrix[i,j]))
            for i in range(5) for j in range(i+1,5)}


def origin_stabilizer():
    p,q,r,s,lam,v,w,sigma = S.symbols('p q r s lambda v w sigma')
    matrix = S.Matrix([[p,q],[r,s]])
    diff = derivative(matrix, lam)
    diff[3:5,:3] = matrix*S.Matrix([[v,w,0],[0,v,w]])
    constant = K.standard_constant(0,0,0)
    out = (sigma*diff*constant*diff.T).applyfunc(S.factor)
    det = p*s-q*r
    horizontal = [sigma*p*q*det, sigma*(p*s+q*r)*det, sigma*r*s*det]
    assert all(K.zero(out[i,j]-entry) for (i,j),entry in
               zip([(0,1),(0,2),(1,2)], horizontal))
    diagonal = out.subs({q:0,r:0}, simultaneous=True).applyfunc(S.factor)
    swapped = out.subs({p:0,s:0}, simultaneous=True).applyfunc(S.factor)
    assert diagonal[0,4] == p*p*s*sigma*w
    assert diagonal[2,3] == -p*s*s*sigma*v
    assert swapped[0,4] == -q*q*r*sigma*v
    assert swapped[2,3] == q*r*r*sigma*w
    diagonal = diagonal.subs({v:0,w:0}, simultaneous=True)
    swapped = swapped.subs({v:0,w:0}, simultaneous=True)
    equal_matrix(diagonal,normal_matrix(lam*p*p*s*sigma,lam*p*s*s*sigma,
                                        0,p*p*s*s*sigma))
    equal_matrix(swapped,normal_matrix(lam*q*q*r*sigma,lam*q*r*r*sigma,
                                       0,-q*q*r*r*sigma))
    t = S.symbols('t', nonzero=True)
    equal_matrix(diagonal.subs({p:t,s:t,lam:t,sigma:t**-4},
                              simultaneous=True), constant)
    equal_matrix(swapped.subs({q:t,r:t,lam:-t,sigma:-t**-4},
                             simultaneous=True), constant)
    reflection = S.Matrix([[0,0,1,0,0],[0,1,0,0,0],[1,0,0,0,0],
                           [0,0,0,0,-1],[0,0,0,-1,0]])
    assert reflection**2 == S.eye(5)
    assert -reflection*constant*reflection.T == constant
    b00,b01,b11 = S.symbols('b00 b01 b11')
    B = S.Matrix([[b00,b01],[b01,b11]])
    unipotent = S.eye(5)
    unipotent[3:5,:2] = B
    diagonal_lift = S.diag(t,t,t,1/t,1/t)
    permutation = S.Matrix([[0,1],[1,0]])
    reflection_lift = S.zeros(5)
    reflection_lift[:2,:2] = reflection_lift[3:5,3:5] = permutation
    reflection_lift[2,2] = -1
    conjugate = diagonal_lift*unipotent*diagonal_lift.inv()
    assert conjugate[3:5,:2] == t**-2*B
    assert (reflection_lift*unipotent*reflection_lift)[3:5,:2] == permutation*B*permutation
    assert diagonal_lift.subs(t,-t) == -diagonal_lift

    # The invariant gamma descends through both residual root orderings.
    Y,Z = S.symbols('Y Z', nonzero=True)
    H = S.Symbol('H')
    form = normal_matrix(Y,Z,H)
    for matrix,scale in [(S.diag(p,s),1/(p*p*s*s)),
                         (S.Matrix([[0,q],[r,0]]),-1/(q*q*r*r))]:
        jac = derivative(matrix,lam)
        transformed = (scale*jac*form*jac.T).applyfunc(S.factor)
        assert transformed[0,2] == 1
        assert K.zero(transformed[3,4]/(transformed[1,3]*transformed[1,4])-H/(Y*Z))
    jac = derivative(S.diag(Z/Y,1),1/Y)
    equal_matrix((Y/Z)**2*jac*form*jac.T, K.standard_constant(0,0,H/(Y*Z)))
    return {
        'horizontal_forcing_coefficients':list(map(str,horizontal)),
        'mixed_forcing_diagonal':[str(out) for out in
                                  [p*p*s*sigma*w,-p*s*s*sigma*v]],
        'mixed_forcing_antidiagonal':[str(out) for out in
                                     [-q*q*r*sigma*v,q*r*r*sigma*w]],
        'diagonal_solution':'A=t I2, lambda=t, sigma=t^-4; t and -t identified',
        'antidiagonal_solution':'A=t [[0,1],[1,0]], lambda=-t, sigma=-t^-4',
        'full_origin_q_stabilizer':'Ga3 semidirect (Gm times mu2)',
        'identity_component_derivative':'u I5, Poisson scalar u^-2, u=t^2',
        'other_component_derivative':'u R, Poisson scalar -u^-2',
        'R':K.matrix_encode(reflection),
        'symmetric_B_conjugation':['B -> u^-1 B','B -> P B P'],
        'gamma':'H/(Y Z)',
        'gamma_invariance_and_normalization_all_coefficients_checked':True,
    }


def compute():
    stabilizer = origin_stabilizer()
    E,_,_,_ = C.chart_model()
    a,b,c,d,e,r,u,v = S.symbols('a b c d e r u v')
    variables = (a,b,c,d,e)
    source = K.read('fivefold_one_stabilizers')
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    rows, matrices = {}, {}
    for name in ('flat','veronese'):
        data = source['representatives'][name]
        row = K.decode(data['canonical_Euler_coordinates'])
        original = K.decode(data['source_Euler_coordinates'])
        change = S.Matrix([[S.sympify(x) for x in line]
                           for line in data['symplectic_change_of_basis']])
        assert change.T*omega*change == omega and change.det() == 1
        A.equal(A.pullback(change,original,S.Integer(1)),row)
        rows[name] = row
        matrices[name] = R.chart_matrix(row,E,variables)
    matrices['flat'] /= S.sqrt(2)
    kappa = 16*S.sqrt(2)

    # L: this is the whole ordered-root chart, including T=0.
    L = matrices['flat']
    xi,eta = S.symbols('xi eta')
    horizontal_L = L[0,1]*xi**2+L[0,2]*xi*eta+L[1,2]*eta**2
    assert K.zero(horizontal_L-2*a*(b*xi**2+(c+2*a)*xi*eta+2*b*eta**2))
    bzero = (L.subs(b,0)/(2*a*(c+2*a))).applyfunc(S.factor)
    _,bzero = K.mixed_shear(bzero)
    equal_matrix(bzero,normal_matrix(0,0,-(kappa*a+d*e)/(2*a*(c+2*a))))
    D = r*r-2
    T = d*(r*r+2)-2*e*r
    F = a*(kappa*a+d*e)*D**2-b*T**2
    A0 = S.Matrix([[-2,r],[r*r,-r]])/D
    jac = derivative(A0)
    normalized = (-D/(2*a*b*r)*jac*L.subs(c,b*(r+2/r)-2*a)*jac.T).applyfunc(S.factor)
    _,normalized = K.mixed_shear(normalized)
    Y = (-2*d+e*r)/(2*a*D)
    Z = -r*(d*r-e)/(2*a*D)
    H = -F/(2*a*a*b*D**2)
    equal_matrix(normalized,normal_matrix(Y,Z,H))
    root_free_L = (a*(kappa*a+d*e)*((c+2*a)**2-8*b*b)
                   -b*(d*(c+2*a)-2*e*b)**2)
    assert K.zero(root_free_L.subs(c,b*(r+2/r)-2*a)-b*b/r**2*F)
    gcd = S.gcd(S.Poly(kappa*a+d*e,a,d,e,r,extension=S.sqrt(2)),
                S.Poly(T,a,d,e,r,extension=S.sqrt(2)))
    assert gcd.is_one
    boundary_point = {a:1,b:1,c:1,d:1,e:0}
    ordered_point = {a:1,b:1,r:1,d:1,e:0}
    L_boundary = [S.factor(q.subs(ordered_point)) for q in (Y,Z,H,H/(Y*Z))]
    assert all(K.zero(x-y) for x,y in
               zip(L_boundary,[1,S.Rational(1,2),(9-kappa)/2,9-kappa]))
    KL = S.Matrix([[0,0,0,0,1],[0,0,0,-1,0],[0,0,1,0,0],
                   [0,-1,0,0,0],[1,0,0,0,0]])
    assert KL.T*omega*KL == omega
    A.equal(A.pullback(KL,rows['flat'],S.Integer(1)),
            {i:-q for i,q in rows['flat'].items()})
    chart_plane = S.Matrix([[a,b],[b,c],[d,e],[1,0],[0,1]])
    assert (KL*chart_plane)[3:5,:].det() == a*c-b*b
    assert (KL*chart_plane.subs(boundary_point))[3:5,:].det() == 0

    # V: the whole ordered-root chart is a primitive irreducible quadric.
    V = matrices['veronese']
    horizontal_V = V[0,1]*xi**2+V[0,2]*xi*eta+V[1,2]*eta**2
    assert K.zero(horizontal_V-(-a*(c+1)*xi**2+c*(c+1)*eta**2))
    discriminant_V = S.factor(S.discriminant(horizontal_V.subs(eta,1),xi))
    assert discriminant_V == 4*a*c*(c+1)**2
    A0V = S.Matrix([[1/(2*r),-S.Rational(1,2)],[1/(2*r),S.Rational(1,2)]])
    jac = derivative(A0V)
    normal_V = (-2*r/(c*(c+1))*jac*V.subs(a,c*r*r)*jac.T).applyfunc(S.factor)
    _,normal_V = K.mixed_shear(normal_V)
    FV = -c*u*u+2*(c+1)*r*r*u+(c+1)*r*r*e*e+2*(c+1)**2*r*r*(r*r-8)
    YV = (-u+e*r)/(4*r*(c+1))
    ZV = (u+e*r)/(4*r*(c+1))
    HV = FV/(2*c*r*r*(c+1)**2)
    equal_matrix(normal_V.subs(d,u+r*r),normal_matrix(YV,ZV,HV))
    quadric = -c*v*v+2*(c+1)*r*v+(c+1)*e*e+2*(c+1)**2*(r*r-8)
    assert K.zero(FV.subs(u,r*v)/r**2-quadric)
    quadric_matrix = S.Matrix([[-c,c+1,0,0],[c+1,2*(c+1)**2,0,0],
                              [0,0,c+1,0],[0,0,0,-16*(c+1)**2]])
    homogeneous_variables = S.Matrix([v,r,e,1])
    assert K.zero((homogeneous_variables.T*quadric_matrix*homogeneous_variables)[0]-quadric)
    quadric_det = S.factor(quadric_matrix.det())
    assert quadric_det == 16*(c+1)**5*(2*c+1)
    assert quadric_matrix.subs(c,-S.Rational(1,2)).rank() == 3
    assert K.zero((YV*ZV).subs(u,r*v)-(e*e-v*v)/(16*(c+1)**2))

    # Reusable rational charts for evaluation points, before the orbit quotient.
    p,z,tau,Rvar,Tvar = S.symbols('p z tau R T')
    ell = 8*(c+1)*(-c*p+c+1+(c+1)*z)
    denominator = -c*p*p+2*(c+1)*p+(c+1)*z*z+2*(c+1)**2
    projected_quadric = quadric.subs(
        {v:4*(c+1)+p*tau,r:tau,e:4*(c+1)+z*tau}, simultaneous=True)
    assert K.zero(projected_quadric-tau*(ell+denominator*tau))
    projected_r = -ell/denominator
    projected_v = 4*(c+1)+p*projected_r
    projected_e = 4*(c+1)+z*projected_r
    assert K.zero(quadric.subs(
        {v:projected_v,r:projected_r,e:projected_e}, simultaneous=True))
    quotient_denominator = -c*Tvar*Tvar+2*(c+1)*Tvar+2*(c+1)**2
    quotient_numerator = (c+1)*(16*(c+1)-e*e)
    assert K.zero(FV.subs({u:Tvar*Rvar,r*r:Rvar}, simultaneous=True)/Rvar
                  -(Rvar*quotient_denominator-quotient_numerator))
    quotient_R = quotient_numerator/quotient_denominator
    assert K.zero(FV.subs({u:Tvar*quotient_R,r*r:quotient_R}, simultaneous=True))

    # One exact good point on the unique global chart boundary, for V.
    W = S.zeros(5)
    W[:2,3:5] = S.eye(2)
    W[2,2] = 1
    W[3:5,:2] = -S.eye(2)
    assert W.T*omega*W == omega and W.det() == 1
    opposite_row = A.pullback(W,rows['veronese'],S.Integer(1))
    opposite = R.chart_matrix(opposite_row,E,variables)
    opposite_111 = opposite.subs({a:1,b:1,c:1})
    assert opposite_111[0,1] == -1 and opposite_111[0,2] == 0 and opposite_111[1,2] == 1
    jac = derivative(S.Matrix([[1,-1],[1,1]])/2)
    _,opposite_normal = K.mixed_shear(-2*jac*opposite_111*jac.T)
    opposite_Y,opposite_Z = (d-e)/4,-(d+e+2)/4
    opposite_H = -d*d+d*e-2*d+2*e+7
    equal_matrix(opposite_normal,normal_matrix(opposite_Y,opposite_Z,opposite_H))
    V_boundary = [S.factor(q.subs({d:1,e:0})) for q in
                  (opposite_Y,opposite_Z,opposite_H,opposite_H/(opposite_Y*opposite_Z))]
    assert V_boundary == [S.Rational(1,4),-S.Rational(3,4),4,-S.Rational(64,3)]
    assert (W*chart_plane)[3:5,:].det() == a*c-b*b
    assert (W*chart_plane.subs(boundary_point))[3:5,:].det() == 0
    return {
        'date':'2026-12-08','version':'v0.37',
        'field':'Q(sqrt(2)) and rational function fields',
        'source_certificate':'fivefold_one_stabilizers.json',
        'canonical_changes_rechecked_in_all_126_Euler_coefficients':True,
        'origin_evaluation_stabilizer':stabilizer,
        'L':{
            'canonical_chart_coefficients':upper(L,variables),
            'horizontal_form':str(S.factor(horizontal_L)),
            'b_zero_normalized_coefficients':upper(bzero,variables),
            'ordered_root_substitution':'c=b*(r+2/r)-2*a',
            'open':'a*b*r*(r^2-2)*(-2*d+e*r)*(d*r-e) != 0',
            'normalizer_GL2':K.matrix_encode(A0),
            'normalizer_scalar':str(-D/(2*a*b*r)),
            'normalized_YZH':list(map(str,[Y,Z,H])),
            'incidence_equation':str(F),
            'root_free_equation':str(root_free_L),
            'root_free_substitution_identity':'root_free_L = (b^2/r^2)*F_L',
            'primitive_linear_equation_gcd':str(gcd.as_expr()),
            'T_nonzero_not_required':True,
            'boundary_symmetry_K':K.matrix_encode(KL),
            'K_pullback_minus_tensor_all_Euler_coefficients_checked':True,
            'source_boundary_point':[1,1,1,1,0],
            'boundary_YZHgamma':list(map(str,L_boundary)),
        },
        'V':{
            'canonical_chart_coefficients':upper(V,variables),
            'horizontal_form':str(S.factor(horizontal_V)),
            'horizontal_discriminant':str(discriminant_V),
            'ordered_root_substitution':'a=c*r^2; v=(d-r^2)/r',
            'open':'c*(c+1)*r*(e^2-v^2) != 0',
            'normalizer_GL2':K.matrix_encode(A0V),
            'normalizer_scalar':str(-2*r/(c*(c+1))),
            'normalized_YZH':list(map(str,[YV,ZV,HV])),
            'ordered_quadric':str(quadric),
            'homogenized_quadric_matrix':K.matrix_encode(quadric_matrix),
            'homogenized_quadric_determinant':str(quadric_det),
            'rank_at_c_minus_half':3,
            'ordered_rational_projection':{
                'ell':str(ell),'denominator':str(denominator),
                'r':str(projected_r),'v':str(projected_v),'e':str(projected_e),
                'inverse':['p=(v-4*(c+1))/r','z=(e-4*(c+1))/r'],
                'line_intersection_identity':'G_V(4*(c+1)+p*tau,tau,4*(c+1)+z*tau) = tau*(ell+denominator*tau)',
            },
            'root_exchange_quotient':{
                'invariants':['R=r^2','T=v/r'],
                'numerator':str(quotient_numerator),
                'denominator':str(quotient_denominator),
                'R':str(quotient_R),'a':str(c*quotient_R),
                'd':str((Tvar+1)*quotient_R),
                'identity':'F_V/R = R*denominator-numerator',
            },
            'opposite_chart_W':K.matrix_encode(W),
            'opposite_Euler_coefficients':K.encode(opposite_row),
            'opposite_abc111_normalized_YZH':list(map(str,[opposite_Y,opposite_Z,opposite_H])),
            'source_boundary_point':[1,1,1,1,0],
            'boundary_YZHgamma':list(map(str,V_boundary)),
        },
        'boundary_coordinate_identity_for_K_and_W':'p34(image)=a*c-b^2',
        'global_integrality_uses_manuscript_Cartier_torsor_and_descent_proof':True,
        'scope':'entire fixed evaluation fibre within each dense H orbit; orbit-closure boundary excluded',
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
    print('PASS: L/V ordered-root incidence, full origin-q stabilizer, and both global boundary witnesses.')
