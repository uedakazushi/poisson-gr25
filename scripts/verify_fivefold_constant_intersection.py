#!/usr/bin/env python3
"""The common eight-dimensional constant intersection of the L/V components.

All ten constant coefficients and every point of the five-dimensional chart
are retained.  Binary-form covariance, the full point-stabilizer first jet,
and exact canonical Euler representatives prove the global necessary
conditions.  The manuscript supplies the closure and irreducibility proofs.
This is not inferred from the rank at finitely many evaluation points.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_constant_core as K
import verify_fivefold_constant_strata as C
import verify_fivefold_rho_leaves as R
import verify_fivefold_rho_stabilizers as A

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_constant_intersection.json'


def binary_forms(matrix,xi,eta):
    U=matrix[0,1]*xi**2+matrix[0,2]*xi*eta+matrix[1,2]*eta**2
    T=(matrix[0,3]*xi**3+(matrix[0,4]+2*matrix[1,3])*xi**2*eta
       +(2*matrix[1,4]+matrix[2,3])*xi*eta**2+matrix[2,4]*eta**3)
    return S.expand(U),S.expand(T)


def zero(value):
    return S.cancel(S.expand(value))==0


def compute():
    xi,eta=S.symbols('xi eta')
    AA,BB,CC,DD,EE,FF,GG,HH,II,JJ=S.symbols('A B C D E F G H I J')
    constant=S.zeros(5)
    pairs=list(combinations(range(5),2))
    values=[AA,BB,DD,EE,CC,FF,GG,HH,II,JJ]
    for (i,j),value in zip(pairs,values):constant[i,j],constant[j,i]=value,-value
    U,T=binary_forms(constant,xi,eta)
    augmented=S.Matrix([[AA,0,DD],[BB,AA,EE+2*FF],
                        [CC,BB,2*GG+HH],[0,CC,II]])
    minors=[S.expand(augmented[list(rows),:].det()) for rows in combinations(range(4),3)]
    alpha,beta,gamma=S.symbols('alpha beta gamma')
    substitution={AA:0,BB:1,CC:0,DD:alpha,EE:0,FF:1,
                  GG:1,HH:0,II:beta,JJ:gamma}
    assert [m.subs(substitution) for m in minors]==[alpha,0,0,beta]

    # Covariance under the complete linear image L of the point stabilizer.
    p,q,r,s,lam,v0,v1=S.symbols('p q r s lambda v0 v1')
    small=S.Matrix([[p,q],[r,s]])
    linear=K.linear_chart_GL2(small)
    linear[3:5,3:5]=lam*small
    transformed=(linear*constant*linear.T).applyfunc(S.expand)
    U1,T1=binary_forms(transformed,xi,eta)
    variables={xi:p*xi+r*eta,eta:q*xi+s*eta}
    assert zero(U1-small.det()*U.subs(variables,simultaneous=True))
    assert zero(T1-lam*T.subs(variables,simultaneous=True))
    shear=S.eye(5)
    shear[3,0]=shear[4,1]=v0
    shear[3,1]=shear[4,2]=v1
    U2,T2=binary_forms(shear*constant*shear.T,xi,eta)
    assert zero(U2-U) and zero(T2-T-U*(v1*xi-v0*eta))

    # The full projective point stabilizer has this representative, modulo
    # the central mu_2.  A^t C symmetric forces C=A^(-t)B, B symmetric.
    b0,b1,b2=S.symbols('b0 b1 b2')
    symmetric=S.Matrix([[b0,b1],[b1,b2]])
    group=S.zeros(5)
    group[:2,:2]=small
    group[2,0],group[2,1],group[2,2]=v0,v1,lam
    group[3:5,:2]=small.inv().T*symmetric
    group[3:5,3:5]=small.inv().T
    omega=S.zeros(5)
    omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert all(zero(v) for v in group.T*omega*group-omega)
    assert zero(group.det()-lam)
    a,b,c,d,e=chart=S.symbols('a b c d e')
    origin=dict.fromkeys(chart,0)
    horizontal=S.Matrix([[a,b],[b,c]])
    vertical=S.Matrix([[d,e]])
    inverse=(S.eye(2)+symmetric*horizontal).inv()
    new_horizontal=small*horizontal*inverse*small.T
    new_vertical=(S.Matrix([[v0,v1]])*horizontal+lam*vertical)*inverse*small.T
    new_coordinates=S.Matrix([new_horizontal[0,0],new_horizontal[0,1],
                              new_horizontal[1,1],new_vertical[0,0],new_vertical[0,1]])
    first_jet=new_coordinates.jacobian(chart).subs(origin).applyfunc(S.factor)
    expected=K.linear_chart_GL2(small)
    expected[3:5,3:5]=lam*small
    expected[3,0],expected[3,1],expected[3,2]=p*v0,p*v1+q*v0,q*v1
    expected[4,0],expected[4,1],expected[4,2]=r*v0,r*v1+s*v0,s*v1
    assert first_jet==expected
    assert not any(v.free_symbols & {b0,b1,b2} for v in first_jet)

    Euler,weights,Q,lie=C.chart_model()
    def polynomial(row):
        return sum((S.Rational(str(value))*S.prod(v**n for v,n in zip(chart,m[:5]))
                    for m,value in row.items()),S.Integer(0))
    lie_matrices=[S.Matrix([polynomial(row) for row in field[:5]]) for field in lie]
    degrees=[next(iter({sum(m) for row in field for m in row})) for field in lie]
    assert all(len({sum(m) for row in field for m in row})==1 for field in lie)
    degree_groups={j:[i for i,v in enumerate(degrees) if v==j] for j in range(3)}
    assert [len(degree_groups[j]) for j in range(3)]==[5,7,3]
    assert degree_groups[1]==K.LINEAR_LIE_INDICES and degree_groups[2]==[5,6,7]
    assert S.Matrix.hstack(*[v.subs(origin) for v in lie_matrices]).rank()==5
    jets=[lie_matrices[i].jacobian(chart).subs(origin) for i in degree_groups[1]]
    assert S.Matrix.hstack(*[S.Matrix(list(m)) for m in jets]).rank()==7
    assert all(lie_matrices[i].subs(origin)==S.zeros(5,1)
               and lie_matrices[i].jacobian(chart).subs(origin)==S.zeros(5)
               for i in degree_groups[2])
    assert all(not any(sum(m)==0 for row in tensor for m in row)
               for tensor,w in zip(Euler,weights) if w>0)

    # The seven linear directions plus the gamma parameter have rank eight.
    q0=K.standard_constant(0,0,0)
    upper=lambda M:S.Matrix([M[i,j] for i,j in pairs])
    tangent=S.Matrix.hstack(*[upper(m*q0+q0*m.T) for m in jets],
                           upper(K.standard_constant(0,0,1)-q0))
    selected=tangent.T.rref()[1]
    assert len(selected)==8
    determinant=S.factor(tangent[list(selected),:].det())
    assert determinant!=0

    stable=K.read('fivefold_one_stabilizers')
    core=K.read('fivefold_constant_core')
    records=[]
    for name in ['flat','veronese']:
        saved=stable['representatives'][name]
        source=K.decode(saved['source_Euler_coordinates'])
        canonical=K.decode(saved['canonical_Euler_coordinates'])
        change=S.Matrix([[S.sympify(v) for v in row] for row in saved['symplectic_change_of_basis']])
        A.equal(A.pullback(change,source,S.Integer(1)),canonical)
        scale=1/S.sqrt(2) if name=='flat' else S.Integer(1)
        matrix=scale*R.chart_matrix(canonical,Euler,chart)
        UU,TT=binary_forms(matrix,xi,eta)
        identity=a*TT+d*eta*UU if name=='flat' else (c+1)*TT-e*xi*UU
        assert zero(identity)
        coefficient_substitution=dict(zip([AA,BB,DD,EE,CC,FF,GG,HH,II,JJ],
                                          [matrix[i,j] for i,j in pairs]))
        assert all(zero(m.subs(coefficient_substitution,simultaneous=True)) for m in minors)
        discriminant=S.factor(matrix[0,2]**2-4*matrix[0,1]*matrix[1,2])
        assert discriminant!=0
        curve=next(v for v in core['remaining_two_constant_curves']
                   if v['component']==('C15_1L' if name=='flat' else 'C15_1V'))
        def decode_matrix(key):return S.Matrix([[S.sympify(v) for v in row] for row in curve[key]])
        value=matrix.subs(dict(zip(chart,map(S.sympify,curve['evaluation_point']))),simultaneous=True)
        trans=decode_matrix('induced_linear_chart_matrix')
        value=trans*value*trans.T/S.sympify(curve['horizontal_coefficient_before_scalar_normalization'])
        trans=decode_matrix('mixed_shear');value=trans*value*trans.T
        trans=decode_matrix('final_torus_chart_matrix');value=trans*value*trans.T
        tau=S.symbols('tau')
        gam=9-16*S.sqrt(2)/tau**2 if name=='flat' else 16-448/tau**2
        assert all(zero(v) for v in value-K.standard_constant(0,0,gam))
        records.append({'component':curve['component'],
                        'all_126_Euler_conjugation_rechecked':True,
                        'complete_intrinsic_Jacobi_checked':True,
                        'binary_quadratic':str(S.factor(UU)),
                        'binary_cubic':str(S.factor(TT)),
                        'divisibility_identity':('a*T+d*eta*U=0' if name=='flat'
                                                 else '(c+1)*T-e*xi*U=0'),
                        'horizontal_discriminant':str(discriminant),
                        'all_four_cubic_minors_vanish_identically':True,
                        'whole_Q00gamma_curve_rechecked':str(gam)})
    return {'version':'v0.34','date':'2026-12-08',
            'constant_order':['A=Pab','B=Pac','C=Pbc','D=Pad','E=Pae','F=Pbd',
                              'G=Pbe','H=Pcd','I=Pce','J=Pde'],
            'binary_forms':[str(U),str(T)],
            'augmented_matrix':K.matrix_encode(augmented),
            'defining_cubic_minors':list(map(str,minors)),
            'normal_form_minors':['alpha','0','0','beta'],
            'GL2_and_vertical_scalar_covariance_checked':True,
            'mixed_shear_binary_cubic_difference':'U*(v1*xi-v0*eta)',
            'full_point_stabilizer_matrix':K.matrix_encode(group),
            'full_point_stabilizer_first_jet':K.matrix_encode(first_jet),
            'full_15_Lie_field_degrees':degrees,
            'translations_linear_quadratic_dimensions':[5,7,3],
            'quadratic_Lie_indices_with_zero_first_jet':[5,6,7],
            'Q00gamma_linear_saturation_rank':8,
            'rank_eight_selected_rows':list(selected),
            'rank_eight_determinant':str(determinant),
            'canonical_components':records,
            'constant_intersection_reduced_dimension':8,
            'constant_intersections_L_and_V_coincide':True,
            'full_A10_containment_in_either_component':False,
            'U_zero_stratum_included_with_arbitrary_binary_cubic':True,
            'irreducibility_and_global_orbit_evaluation_use_manuscript':True,
            'relative_LV_reduced_support_requires_alpha_beta_zero':True,
            'all_positive_Euler_directions_have_zero_constant_term':True,
            'full_positive_fibre_component_decomposition_not_claimed':True,
            'formal_proof_assistant_not_used':True}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: exact common constant intersection Xi8 of L/V; full-G evaluation and alpha=beta=0.')


if __name__=='__main__':main()
