#!/usr/bin/env python3
"""A new dimension-15 component through the negative F resonance.

The rational curve is globally Poisson, its H-saturation has dimension 15,
and a smooth full-Poisson witness certifies an entire component.  Its generic
Ga2 stabilizer pencil is anisotropic.  Both complete E-normalizer slices
give a nonzero Euler coefficient obstruction, separating this component
from C_E despite their identical abstract generic stabilizer type.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_ef_moduli as M

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_f_minus_component.json'
P,V,L,F=G.P,G.V,G.L,G.Q


def curve(w):
    """Full Euler coordinates, defined on A1 minus {1,-1}."""
    w=S.sympify(w)
    eta=(1-w)/(1+w)
    return {
        29:(w*w+2*w+4)/4,32:w*(w-1)*(w+2)/(4*(w+1)),
        34:(w-1)*(w+2)/(2*(w+1)),48:w*(w+1)*(w+2)/(4*(w-1)),
        50:-w*(w+1)/(2*(w-1)),51:-S.Integer(1),53:-w,64:w-1,
        67:w*eta**2,69:eta**2,83:w,89:eta**2,94:S.Integer(1),
        107:-eta**2,108:-eta**2,109:-eta**2,116:S.Integer(1),
        118:-S.Integer(1),121:S.Integer(1),122:S.Integer(1),123:S.Integer(1)}


def euler_coefficient(matrix,row,rho,index):
    """One exact coefficient of the complete fourth-compound Euler action."""
    section=S.zeros(9)
    for i,ij in enumerate(G.A.C.SECTION_PAIRS):
        for q,kl in enumerate(G.A.PLUECKER):
            for p,c in G.A.COORDINATES[q].items():
                section[i,p]+=c*matrix.extract(ij,kl).det()
    return sum(c*section.extract(G.A.C.FOURS[i],G.A.C.FOURS[index]).det()
               for i,c in row.items())/rho**2


def q000_degeneration(curve, G):
    """An exact H-orbit degeneration through all 126 Euler coordinates."""
    E,weights,_,_=G.C.C.chart_model()
    z=S.Symbol('z',nonzero=True)
    source={i:S.cancel(v) for i,v in curve(S.Rational(1,2)).items() if v}
    assert {weights[i] for i in source}=={0,1}
    U=S.eye(5)
    for i,j,v in [(0,3,10),(0,4,1),(1,3,1),(2,3,24)]:
        U[i,j]=v/z
    T=S.Matrix([
        [-S.Rational(9,16),-S.Rational(1,8),0,0,0],
        [-S.Rational(1,16),-S.Rational(1,8),0,0,0],
        [-S.Rational(9,16),S.Rational(1,4),-S.Rational(3,16),0,0],
        [0,0,0,-2,1],[0,0,0,2,-9]])
    rho,kappa=-S.Rational(3,16),S.Rational(9,4096)
    omega=S.zeros(5)
    omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert U.T*omega*U==omega and U.det()==1
    assert T.T*omega*T==omega and T.det()==rho
    g=U*T
    assert g.T*omega*g==omega and g.det()==rho
    cstar={124:S.Integer(2),125:S.Rational(20,9),122:S.Rational(3,2),
           123:-S.Rational(5,2),110:-S.Rational(2,9),105:S.Rational(11,6),
           106:S.Rational(1,2),108:-S.Rational(25,18),109:-S.Rational(1,18),
           103:S.Rational(25,3)}
    q000={125:S.Integer(1),105:S.Integer(1),106:S.Integer(1)}
    translated=G.A.pullback(U,source,S.Integer(1))
    G.A.equal({i:S.cancel(z*v) for i,v in translated.items()},
              {i:S.cancel(cstar.get(i,0)+z*source.get(i,0)) for i in set(cstar)|set(source)})
    G.A.equal({i:S.cancel(kappa*v) for i,v in G.A.pullback(T,cstar,rho).items()},q000)
    qprime={i:S.cancel(kappa*v) for i,v in G.A.pullback(T,source,rho).items()}
    full={i:S.cancel(kappa*z*v) for i,v in G.A.pullback(g,source,rho).items()}
    G.A.equal(full,{i:S.cancel(q000.get(i,0)+z*qprime.get(i,0)) for i in set(q000)|set(qprime)})
    assert all(S.cancel(full.get(i,0)).subs(z,0)==q000.get(i,0) for i in range(126))
    original_constant={i:c for i,c in source.items() if weights[i]==0}
    constant_matrix=S.zeros(5)
    for (i,j),p in zip(P.pairs,V.combine(original_constant,E)):
        if j<5:
            constant_matrix[i,j]=p.get(P.Z,0);constant_matrix[j,i]=-constant_matrix[i,j]
    assert constant_matrix.rank()==2
    return {'source_parameter':'1/2','translation_direction':[10,1,0,24,0],
        'translation_matrix_U':G.matrix_encode(U),'normalizing_pullback_matrix_T':G.matrix_encode(T),
        'combined_group_matrix_g':G.matrix_encode(g),'determinant_character_rho':str(rho),
        'normalizing_scalar_kappa':str(kappa),'combined_H_scalar':str(kappa*z),
        'linear_evaluation_Euler_coefficients':G.encode(cstar),
        'Q000_Euler_coefficients':G.encode(q000),'qprime_Euler_coefficients':G.encode(qprime),
        'all_126_Euler_identity':'(9*z/4096)*(U(z)*T)^*curve(1/2)=Q000+z*qprime',
        'all_126_Euler_identity_verified':True,'parameter_domain':'z != 0',
        'regular_extension_at_zero_is_Q000':True,
        'source_H_orbit_closure_contains_Q000':True,
        'origin_constant_rank_two_does_not_itself_degenerate_to_Q000':True,
        'whole_constant_space_containment_not_asserted':True}


def compute():
    E,_,_,lie=G.C.C.chart_model()
    w=S.Symbol('w')
    sqrt3=S.sqrt(3)
    red=lambda c:S.cancel(c,extension=sqrt3)
    row=curve(w)
    G.A.equal(curve(S.Integer(0)),G.family('F',1,-2))
    # Clear a parameter denominator, then check every intrinsic Jacobi term.
    denominator=4*(w-1)*(w+1)**2
    ctx=flint.fmpq_mpoly_ctx.get(('w',))
    polynomial={i:ctx.from_dict({m:F(str(c)) for m,c in
                S.Poly(S.cancel(denominator*value),w,domain=S.QQ).terms()})
                for i,value in row.items()}
    tensor=V.combine(polynomial,E)
    assert not any(P.linearized(tensor,tensor))
    eta=(1-w)/(1+w)
    N,R=S.zeros(5),S.zeros(5)
    N[0,3],N[1,4]=1,-eta**2
    R[2,3]=R[2,4]=1
    omega=S.zeros(5)
    omega[0,3]=omega[1,4]=1
    omega[3,0]=omega[4,1]=-1
    tau,zeta=S.symbols('tau zeta')
    unipotent=S.eye(5)+tau*N+zeta*R
    assert N*N==N*R==R*N==R*R==S.zeros(5)
    M.equal_matrix(unipotent.T*omega*unipotent,omega)
    assert S.cancel(unipotent.det()-1)==0
    G.A.equal(G.A.pullback(unipotent,row,S.Integer(1)),row)
    contraction=S.cancel(1-1/eta**2)
    assert S.cancel(contraction+4*w/(w-1)**2)==0

    # Normalize the embedded pencil, not merely its abstract Lie algebra.
    TE=S.Matrix([[3,1],[4,1]])
    TC=S.Matrix([[1,1],[1,eta**2]])
    block=(TC*S.diag(2*sqrt3*eta,1)*TE.inv()).applyfunc(red)
    inverse=(TE*S.diag(1/(2*sqrt3*eta),1)*TC.inv()).applyfunc(red)
    change=S.zeros(5)
    change[:2,:2],change[2,2],change[3:5,3:5]=block,1,inverse.T
    M.equal_matrix(change.T*omega*change,omega)
    assert red(change.det()-1)==0
    _,_,NE,ME=M.pencil('E')
    M.equal_matrix((change*NE*change.inv()).applyfunc(red),4*(1-eta**2)*N)
    M.equal_matrix((change*ME*change.inv()).applyfunc(red),sqrt3*eta*R/2)
    normalized={i:red(c) for i,c in G.A.pullback(change,row,S.Integer(1)).items()}
    a,b,rho=S.symbols('a b rho',nonzero=True)
    h,k,l,m=S.symbols('h k l m')
    obstructions=[]
    for epsilon in [1,-1]:
        normalizer,_,_=M.normalizer_slice('E',epsilon,a,b,rho,h,k,l,m)
        coefficients={i:red(euler_coefficient(normalizer,normalized,rho,i)) for i in [83,97]}
        obstruction=red(3*coefficients[97]+4*coefficients[83])
        expected=(epsilon*97-56*sqrt3)*(w+1)**2/(4*a*rho*w*w)
        assert red(obstruction-expected)==0
        # An independent full-action check at an exact group/curve sample.
        values={w:S.Rational(1,2),a:S.Integer(2),rho:S.Integer(3),
                h:S.Integer(1),k:S.Integer(2),l:-S.Integer(1),m:S.Integer(4)}
        sample_normalizer=normalizer.subs(values)
        sample_normalized={i:red(c.subs(values)) for i,c in normalized.items()}
        sample_output=G.A.pullback(sample_normalizer,sample_normalized,S.Integer(3))
        assert all(red(coefficients[i].subs(values)-sample_output.get(i,0))==0 for i in coefficients)
        obstructions.append({'normalizer_epsilon':epsilon,
            'full_normalizer_slice_matrix':G.matrix_encode(normalizer),
            'all_four_shear_parameters_retained':['h','k','l','m'],
            'selected_full_Euler_action_coefficients':G.A.encode(coefficients),
            'three_E97_plus_four_E83':str(S.factor(obstruction,extension=sqrt3)),
            'independent_full_Euler_sample_checked':True})
    assert S.expand((97-56*sqrt3)*(97+56*sqrt3))==1
    target=G.family('E',S.Symbol('u'),S.Symbol('v'))
    assert 3*target.get(97,0)+4*target.get(83,0)==0

    # A full smooth witness and a dominant, actual H-family.
    sample={i:F(str(c.subs(w,S.Rational(1,2)))) for i,c in row.items()}
    derivative_row={i:F(str(S.diff(c,w).subs(w,S.Rational(1,2)))) for i,c in row.items()}
    q,dq=V.combine(sample,E),V.combine(derivative_row,E)
    derivative,jacobian_certificate=G.rank_witness([P.sparse_column(P.linearized(q,e)) for e in E])
    assert len(derivative)==111
    orbit_columns=[P.sparse_column(P.lie_derivative(X,q)) for X in lie]
    gorbit,gcert=G.rank_witness(orbit_columns)
    horbit,hcert=G.rank_witness(orbit_columns+[P.sparse_column(q)])
    family,familycert=G.rank_witness(orbit_columns+[P.sparse_column(q),P.sparse_column(dq)])
    assert (len(gorbit),len(horbit),len(family))==(13,14,15)
    chart=S.Matrix(5,5,lambda i,j:S.Rational(str(P.evaluate(P.entry(q,i,j),[1,1,1,1,1,0]))))
    nonzero_minors=[[list(ids),str(chart.extract(ids,ids).det())] for ids in combinations(range(5),4)
                    if chart.extract(ids,ids).det()!=0]
    assert nonzero_minors and chart.rank()==4
    base={i:F(str(c)) for i,c in curve(0).items()}
    tangent={i:F(str(S.diff(c,w).subs(w,0))) for i,c in row.items()}
    q0=V.combine(base,E)
    base_orbit=[P.sparse_column(P.lie_derivative(X,q0)) for X in lie]+[P.sparse_column(q0)]
    base_family=base_orbit+[
        P.sparse_column(V.combine({i:F(str(c)) for i,c in G.DATA['F']['linear'].items()},E)),
        P.sparse_column(V.combine(tangent,E))]
    bs,base_orbit_cert=G.rank_witness(base_orbit)
    ns,base_two_branch_cert=G.rank_witness(base_family)
    assert len(bs)==14 and len(ns)==16
    degeneration=q000_degeneration(curve,G)
    dependencies=[Path(__file__),Path(G.__file__),Path(M.__file__),Path(G.A.__file__),Path(G.C.C.__file__)]
    return {'version':'v0.40','date':'2026-12-08',
        'field':'Q and Q(sqrt(3)); exact rational parameter identities',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'curve_full_Euler':G.A.encode(row),'curve_domain':'w != 1,-1',
        'clearing_denominator':str(denominator),'all_intrinsic_Jacobi_coefficients_zero':True,
        'base_point_equals_F_plane':['u=1','v=-2'],
        'base_curve_tangent_full_Euler':G.encode(tangent),
        'base_H_orbit_certificate':base_orbit_cert,
        'base_H_and_two_curve_tangents_certificate':base_two_branch_cert,
        'generic_Ga2_generators':list(map(G.matrix_encode,[N,R])),
        'whole_generic_Ga2_group_action_fixed':True,
        'generic_pencil_contraction':str(contraction),
        'generic_pencil_anisotropic_open':'w != 0,1,-1',
        'pencil_normalization':G.matrix_encode(change),
        'normalized_full_Euler':G.A.encode(normalized),
        'both_complete_E_normalizer_obstructions':obstructions,
        'generic_E_plane_H_nonconjugacy':True,
        'smooth_witness':{'w':'1/2','full_Euler':G.encode(sample),
            'full_tangent_dimension':15,'full_Jacobi_certificate':jacobian_certificate,
            'G_orbit_certificate':gcert,'H_orbit_certificate':hcert,
            'H_plus_curve_certificate':familycert,'rank_four_chart_point':[1,1,1,1,1],
            'nonzero_Poisson_four_minor':nonzero_minors[0]},
        'new_component_name':'C_Eprime_15','new_component_dimension':15,
        'generic_Poisson_rank':4,'generic_multiplicity':1,
        'generic_G_H_stabilizer_identity_components':['Ga2','Ga2'],
        'generic_G_H_orbit_dimensions':[13,14],
        'component_separation_uses_dense_constructible_saturations_and_full_normalizers':True,
        'known_component_count_lower_bound':23,
        'dimension_distribution':{'21':1,'17':2,'16':5,'15':15},
        'Q000_explicit_orbit_degeneration':degeneration,
        'known_generic_rank_four_components_through_Q000':22,
        'entire_constant_space_containment_not_claimed':True,
        'full_finite_stabilizers_or_full_moduli_of_new_component_not_claimed':True,
        'formal_proof_assistant_used':False}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: negative-F curve gives a new dimension-15 component, distinct from E/F and all earlier components.')
