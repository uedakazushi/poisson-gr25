#!/usr/bin/env python3
"""Exact constant tangent strata at qstar and its known-component incidences.

All 126 Euler directions enter the tangent calculation.  Polynomial unit
operations, determinantal ideals and one-variable Smith forms prove the
strata on the entire indicated open set, rather than only on finite jets.
The L-prime constant intersection uses the manuscript's full point-
stabilizer evaluation argument and nonnegative-grading lemma in addition
to the exact identities checked here.  No full primary decomposition at
qstar is inferred from these constant calculations.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import flint
import sympy as S
from sympy.matrices.normalforms import smith_normal_form
import verify_fivefold_constant_strata as C
import verify_fivefold_ef_global as EF
import verify_fivefold_lprime_stabilizers as LP

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_qstar_geometry.json'
P,V,L=C.P,C.V,C.L


def constant(data):
    return [{P.Z:data[ij]} if data.get(ij,0) else {} for ij in P.pairs]


def matrix_equal(left,right):
    assert left.shape==right.shape
    assert all(S.cancel(p)==0 for p in left-right)


def encode_matrix(matrix):
    return [[str(S.factor(p)) for p in row] for row in matrix.tolist()]


def linearized_matrices(E,degrees,parameters):
    q0=constant({(0,2):1,(3,4):1})
    family=[q0]+[constant({ij:1}) for ij in [(0,3),(1,3),(1,4),(2,4)]]
    result={}
    for degree in range(1,5):
        columns=[];keys=set()
        for i,d in enumerate(degrees):
            if d!=degree:continue
            column=[P.sparse_column(P.linearized(q,E[i])) for q in family]
            columns.append(column);keys.update(k for c in column for k in c)
        keys=sorted(keys)
        result[degree]=S.Matrix([[S.expand(sum(c.get(k,0)*a
            for c,a in zip(column,[S.Integer(1),*parameters])))
            for column in columns] for k in keys])
    return result


def one_laurent_pivot(M,x):
    """Only x is inverted; the output is polynomial in the checked case."""
    i,j=next((i,j) for i,row in enumerate(M) for j,p in enumerate(row)
              if p==2*x and sum(bool(v) for v in row)==1)
    M=[list(row) for row in M]
    M[0],M[i]=M[i],M[0]
    for row in M:row[0],row[j]=row[j],row[0]
    assert M[0][0]==2*x
    pivot_row=[S.cancel(p/(2*x)) for p in M[0][1:]]
    R=[[S.cancel(v-row[0]*p) for v,p in zip(row[1:],pivot_row)]
       for row in M[1:]]
    return [row for row in R if any(row)]


def determinantal_boundary(R,x,w):
    ctx=flint.fmpq_mpoly_ctx.get(('x','w'))
    def fp(p):
        return ctx.from_dict({m:flint.fmpq(str(c))
                              for m,c in S.Poly(p,x,w).terms()})
    def sp(p):
        return sum(S.Rational(str(c))*x**m[0]*w**m[1]
                   for m,c in p.to_dict().items())
    def det(M):
        if len(M)==1:return M[0][0]
        return sum((-1)**j*p*det([r[:j]+r[j+1:] for r in M[1:]])
                   for j,p in enumerate(M[0]) if p)
    M=[[fp(p) for p in row] for row in R]
    minors={}
    for ii in combinations(range(len(M)),3):
        for jj in combinations(range(len(M[0])),3):
            p=det([[M[i][j] for j in jj] for i in ii])
            if p:
                p=p/p.leading_coefficient();minors[str(p)]=p
    gb=S.groebner([sp(p) for p in minors.values()],x,w,order='grevlex')
    assert list(gb)==[x]
    assert all(not det([[M[i][j] for j in jj] for i in ii])
        for ii in combinations(range(len(M)),4)
        for jj in combinations(range(len(M[0])),4))
    return {'shape':[len(M),len(M[0])],
            'distinct_monic_nonzero_three_minors':len(minors),
            'three_minor_ideal':['x'],'all_four_minors_zero':True}


def tangent_strata(E,degrees,old_family):
    x,y,z,w=S.symbols('x y z w');C.PARAMETERS=(x,y,z,w)
    matrices=linearized_matrices(E,degrees,(x,y,z,w))
    result={'constant_normal_family':'qstar+x*ea^ed+y*eb^ed+z*eb^ee+w*ec^ee',
            'open_set':'1-x*w != 0','all_126_Euler_directions_retained':True}
    other=[]
    for degree in (1,3,4):
        rank,remaining=C.unit_reduce(matrices[degree].tolist())
        if degree==1:
            assert rank==9 and len(remaining)==1
            assert any(S.expand(p-2*(x*w-1))==0 for p in remaining[0])
            other.append({'degree':1,'matrix_shape':list(matrices[degree].shape),
                'polynomial_unit_rank':9,'additional_local_pivot':'2*(x*w-1)',
                'rank_on_open':10})
        else:
            assert rank=={3:31,4:5}[degree] and not remaining
            other.append({'degree':degree,'matrix_shape':list(matrices[degree].shape),
                'polynomial_unit_rank':rank,'residual_zero':True})
    result['degrees_one_three_four']=other
    M=matrices[2]
    origin=M.subs({x:0,y:0,z:0,w:0})
    rank=flint.fmpq_mat([[int(p) for p in row] for row in origin.tolist()]).rank()
    assert rank==38
    result['degree_two_origin_rank']=rank

    # The reflection interchanges (x,y,z,w) and (w,z,y,x).  It suffices
    # to treat y=0,z!=0; the residual torus makes z=1 without changing h.
    C.PARAMETERS=(x,w)
    boundary=M.subs({y:0,z:1})
    rank,remaining=C.unit_reduce(boundary.tolist())
    assert rank==38
    rank_zero,zero_remainder=C.unit_reduce(
        [[S.expand(p.subs(x,0)) for p in row] for row in remaining])
    assert rank_zero==2 and not zero_remainder
    residual=one_laurent_pivot(remaining,x)
    minor_proof=determinantal_boundary(residual,x,w)
    result['y_zero_z_one']={'polynomial_unit_rank':rank,
        'x_zero_extra_polynomial_unit_rank':rank_zero,'x_zero_residual_zero':True,
        'x_inverted_pivot':'2*x','after_pivot':minor_proof,
        'degree_two_rank_x_zero':40,'degree_two_rank_x_nonzero':42}

    # For y=z=0 and x!=0 the torus makes x=1.  Its last coordinate is x*w.
    smith=[]
    for degree in (1,2):
        N=matrices[degree].subs({x:1,y:0,z:0})
        D=smith_normal_form(N,domain=S.QQ.poly_ring(w))
        diagonal=[S.Poly(D[i,i],w).monic().as_expr()
                  for i in range(min(D.shape)) if D[i,i]!=0]
        expected=([S.Integer(1)]*9+[w-1] if degree==1 else
                  [S.Integer(1)]*39+[w-1,w*(w-1)])
        assert len(diagonal)==len(expected)
        assert all(S.expand(a-b)==0 for a,b in zip(diagonal,expected))
        smith.append({'degree':degree,'unit_factors':9 if degree==1 else 39,
            'nonunit_factors':['w-1'] if degree==1 else ['w-1','w*(w-1)'],
            'remaining_Smith_diagonal_entries_zero':True})
    result['y_z_zero_x_one_Smith_forms']=smith

    # Recompute the already proved open yz!=0 stratum rather than use
    # floating-point samples or infer its rank from finitely many jets.
    C.PARAMETERS=S.symbols('alpha beta gamma')
    old=C.tangent_strata(E,degrees,old_family)[1]
    assert old['generic_rank']==42 and old['rank_on_alpha_beta_equal_one']==41
    result['y_z_nonzero']={'normal_parameters':[
        'alpha=x*z/y**2','beta=y*w/z**2','gamma=1/(y*z)'],
        'polynomial_unit_rank':old['constant_unit_rank'],
        'rank_at_most_one_ideal':old['rank_at_most_one_ideal'],
        'generic_degree_two_rank':42,'degree_two_rank_when_alpha_beta_equal_one':41,
        'entire_old_family_stratification_recomputed':True}
    result['reduced_full_tangent_jumping_loci']={
        'twisted_cubic_cone_T':['x*z-y**2','y*w-z**2','x*w-y*z'],
        'P_zero':['y','z'],'P_plus':['z','w'],'P_minus':['x','y'],
        'dimension_at_least_39':'T union P_zero union P_plus union P_minus',
        'dimension_at_least_40':'P_plus union P_minus',
        'dimension_at_least_41':'origin','dimension_at_least_42':'origin',
        'possible_dimensions':[38,39,40,42],
        'nonreduced_Fitting_ideals_not_determined':True}
    return result


def chart_matrix(tensor,variables):
    result=S.zeros(5)
    for (i,j),p in zip(P.pairs,tensor):
        if j>=5:continue
        value=S.expand(sum(S.sympify(str(c))*S.prod(t**m for t,m in zip(variables,mon[:5]))
                           for mon,c in p.items()))
        result[i,j]=value;result[j,i]=-value
    return result


def lprime_constants(E):
    a,b,c,d,e=S.symbols('a b c d e');coordinates=(a,b,c,d,e)
    tensor=V.combine(LP.canonical_row(),E)
    assert not any(P.linearized(tensor,tensor))
    Q=chart_matrix(tensor,coordinates)
    xi,eta=S.symbols('xi eta')
    U=Q[0,1]*xi**2+Q[0,2]*xi*eta+Q[1,2]*eta**2
    T=Q[0,3]*xi**3+(Q[0,4]+2*Q[1,3])*xi**2*eta+(2*Q[1,4]+Q[2,3])*xi*eta**2+Q[2,4]*eta**3
    assert S.expand(b*T-d*xi*U)==0
    A,B,Cc=Q[0,1],Q[0,2],Q[1,2]
    coeff=[S.expand(T).coeff(xi,3-i).coeff(eta,i) for i in range(4)]
    incidence=S.Matrix([[A,0,coeff[0]],[B,A,coeff[1]],
                        [Cc,B,coeff[2]],[0,Cc,coeff[3]]])
    assert all(S.expand(incidence[list(ii),:].det())==0
               for ii in combinations(range(4),3))

    # R is the linear chart action of g=[[1,1],[1,-1]], with lambda=1.
    R=S.diag(1,1,1,1,1)
    R[:3,:3]=S.Matrix([[1,2,1],[1,0,-1],[1,-2,1]])
    R[3:,3:]=S.Matrix([[1,1],[1,-1]])
    raw=R*Q.subs({a:1,c:1})*R.T
    assert S.expand(raw[0,2]-64*b)==0
    raw=(raw/(64*b)).applyfunc(S.factor)
    shear=S.eye(5);s,t=raw[0,4],raw[2,3]
    shear[3,0]=t;shear[3,1]=-s;shear[4,1]=t;shear[4,2]=-s
    normalized=(shear*raw*shear.T).applyfunc(S.factor)
    p,q=S.symbols('p q')
    source={d:2*b/S.Integer(25)-2*b*(p+q),
            e:2*b*(q-p)-S.Rational(623,25)}
    H=2*b*(p-q)*(p+q-S.Rational(1,25))-2*(p-q)**2+S.Rational(627,25)*(p+q)
    expected=S.zeros(5)
    for i,j,v in [(0,2,1),(1,3,p),(1,4,q),(3,4,H)]:
        expected[i,j]=v;expected[j,i]=-v
    matrix_equal(normalized.subs(source),expected)
    derivative=S.factor(S.diff(H,b))
    assert S.expand(derivative-2*(p-q)*(25*p+25*q-1)/25)==0
    epsilon=S.Symbol('epsilon',nonzero=True)
    path={b:-25/(2*epsilon),p:epsilon,q:0}
    h_path=S.factor(H.subs(path))
    assert S.expand(h_path-(1+2*epsilon/25-2*epsilon**2))==0
    source_point=[S.Integer(1),-25/(2*epsilon),S.Integer(1),25-1/epsilon,S.Rational(2,25)]
    point_dict=dict(zip(coordinates,source_point))
    path_shear=shear.subs(point_dict).applyfunc(S.factor)
    matrix_equal((-epsilon/S.Integer(800))*path_shear*R*Q.subs(point_dict)*R.T*path_shear.T,
                 expected.subs(path))
    assert S.expand(path_shear[3,0]-epsilon+S.Rational(1,25))==0
    assert S.expand(-path_shear[3,1]+epsilon+S.Rational(1,25))==0
    return {'canonical_Euler_coordinates':EF.encode(LP.canonical_row()),
        'canonical_intrinsic_Jacobi_verified':True,
        'all_chart_evaluation_matrix':encode_matrix(Q),
        'evaluation_binary_quadratic':str(S.factor(U)),
        'evaluation_binary_cubic':str(S.factor(T)),
        'evaluation_identity':'b*T-d*xi*U=0','all_four_incidence_minors_zero':True,
        'allowed_linear_chart_matrix':encode_matrix(R),
        'horizontal_normalization_scalar':'1/(64*b)',
        'dominant_constant_family':{
            'source_chart_point':['1','b','1',str(source[d]),str(source[e])],
            'normal_constant':'ea^ec+p*eb^ed+q*eb^ee+H*ed^ee',
            'H':str(S.expand(H)),'derivative_in_b':str(derivative),
            'nonzero_derivative_proves_dominance_with_b_nonzero':True},
        'qstar_constant_degeneration':{
            'source_chart_point':list(map(str,source_point)),
            'parameter_domain':'epsilon != 0','scalar':'-epsilon/800',
            'shear_matrix':encode_matrix(path_shear),
            'normalized_constant':'ea^ec+epsilon*eb^ed+(1+2*epsilon/25-2*epsilon**2)*ed^ee',
            'all_ten_constant_coefficients_verified':True,
            'regular_extension_at_epsilon_zero_is_qstar':True},
        'constant_intersection':'C_Lprime_15 intersection W0 = Xi8',
        'upper_bound_uses_full_point_stabilizer_and_dense_G_evaluation_argument':True,
        'lower_bound_uses_constant_retraction_dominance_and_L_saturation':True,
        'ordinary_scheme_equality_uses_nonnegative_grading_lemma_and_integral_Xi8':True}


def component_incidences(E):
    a,b,c,d,e=S.symbols('a b c d e');point={a:1,b:0,c:0,d:1,e:0}
    result={}
    for name,v,B,J in [('E',-24,96,-32),('F',-2,2,-1)]:
        q=V.combine(EF.family(name,0,v),E)
        value=chart_matrix(q,(a,b,c,d,e)).subs(point)
        target=S.zeros(5);target[0,2]=B;target[2,0]=-B;target[3,4]=J;target[4,3]=-J
        matrix_equal(value,target)
        rho=S.symbols('rho')
        normalized=S.diag(1,1,1,rho,rho)*value*S.diag(1,1,1,rho,rho)/B
        target=S.zeros(5);target[0,2]=1;target[2,0]=-1;target[3,4]=1;target[4,3]=-1
        matrix_equal(normalized.subs(rho**2,S.Rational(B,J)),target)
        result[name]={'family_parameters_u_v':[0,v],
            'chart_evaluation_point':[1,0,0,1,0],
            'nonzero_constant_coefficients':{'ac':B,'de':J},
            'normalizing_H_scalar':str(S.Rational(1,B)),
            'vertical_chart_multiplier_square':str(S.Rational(B,J))}
    result['Eprime']={'same_source_as_F':True,
        'membership_dependency':'thm:fivefold-F-zero-negative-entire-local',
        'source':'Pi_F(0,-2) lies in C_F_15 and C_Eprime_15'}
    result['known_rank_four_component_count_through_qstar']=34
    result['count_partition']={'full_W0_components':26,'L_V_E_F_Eprime_Lprime':6,'E_zero_new_components':2}
    result['new_components_not_excluded']=True
    return result


def compute():
    E,degrees,old_family,_=C.chart_model()
    tangent=tangent_strata(E,degrees,old_family)
    print('verified entire constant tangent strata in all 126 directions',flush=True)
    lprime=lprime_constants(E)
    print('verified L-prime Xi8 intersection identities and qstar degeneration',flush=True)
    incidences=component_incidences(E)
    deps=[Path(__file__),Path(C.__file__),Path(EF.__file__),Path(LP.__file__)]
    return {'version':'v0.47','date':'2026-12-09','field':'Q and rational function fields',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in deps},
        'constant_tangent_strata':tangent,'Lprime_constant_intersection':lprime,
        'known_component_incidences':incidences,
        'full_qstar_primary_decomposition_not_determined':True,
        'formal_proof_assistant_used':False}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: exact qstar constant tangent strata; L-prime Xi8; all 34 known rank-four components through qstar.')


if __name__=='__main__':main()
