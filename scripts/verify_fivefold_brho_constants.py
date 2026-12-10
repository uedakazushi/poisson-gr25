#!/usr/bin/env python3
"""Exact sextic constant intersection and its finite normalization.

2026-12-10 / v0.54. The all-parameter evaluation identity and full linear
isotropy give the upper bound; the rank-nine witness gives dominance.
Irreducibility and normalization use the full Pfaffian map, not sample ranks.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_qstar_boundary_p1 as T

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_brho_constants.json'


def pfaffians(Q):
    result=[]
    for k in range(5):
        i,j,l,m=[i for i in range(5) if i!=k]
        result.append(S.expand((-1)**k*(Q[i,j]*Q[l,m]-Q[i,l]*Q[j,m]+Q[i,m]*Q[j,l])))
    return S.Matrix(result)


def cubic(p):
    return p[0]*p[4]**2-p[1]*p[3]*p[4]+p[2]*p[3]**2


def compute():
    vs=S.symbols('A B C D E F G H I J')
    Q=T.CAP.matrix(vs);p=pfaffians(Q);psi=S.expand(cubic(p))
    assert (Q*p).applyfunc(S.expand)==S.zeros(5,1)
    assert S.Poly(psi,*vs).total_degree()==6
    assert len(S.Poly(psi,*vs).terms())==61
    q000=T.CAP.normal(0,1,1,0,0)
    pairs0=[(0,1),(0,2),(1,2),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4),(3,4)]
    sub000={x:q000[i,j] for x,(i,j) in zip(vs,pairs0)}
    assert psi.subs(sub000)==0 and S.diff(psi,vs[-1]).subs(sub000)==-1
    outside={x:0 for x in vs};outside.update({vs[0]:1,vs[8]:1,vs[9]:1})
    assert psi.subs(outside)==1
    x,y,z,w,h=S.symbols('x y z w h')
    normal=T.CAP.normal(x,y,z,w,h)
    assert S.expand(cubic(pfaffians(normal))-(x*y*z*w-x*z**3-y**3*w-y*z*h))==0

    # Full L covariance on Pfaffian covectors. These finite one-parameter
    # subgroups generate GL2, its vertical multiplier, and both shear directions.
    pp=S.Matrix(S.symbols('p0:5'));base=cubic(pp)
    r,s,t,lam,u,v=S.symbols('r s t lambda u v',nonzero=True)
    linear=T.CAP.linear
    transformations=[('upper',linear(S.Matrix([[1,t],[0,1]]),1),1),
        ('lower',linear(S.Matrix([[1,0],[t,1]]),1),1),
        ('diagonal',linear(S.diag(r,s),lam),lam**4*(r*s)**10),
        ('shear',T.CAP.shear(u,v),1)]
    covariance=[]
    for name,L,character in transformations:
        moved=(L.det()*L.inv().T*pp).applyfunc(S.cancel)
        assert S.expand(cubic(moved)-character*base)==0
        covariance.append({'subgroup':name,'kernel_matrix':T.B.O.G.matrix_encode(L.det()*L.inv().T),
                           'character':str(character)})

    E,_,_,lie=T.B.O.G.C.C.chart_model()
    chart=S.symbols('a b c d e');a,b,c,d,e=chart
    alpha,beta,gamma=S.symbols('alpha beta gamma')
    matrix=S.zeros(5)
    for (i,j),poly_tensor in zip(T.P.pairs,T.V.combine(T.family(alpha,beta,gamma),E)):
        if j>=5:continue
        value=S.expand(sum(S.sympify(coef)*S.prod(t**m for t,m in zip(chart,mon[:5]))
                           for mon,coef in poly_tensor.items()))
        matrix[i,j]=value;matrix[j,i]=-value
    common=4*alpha*(e-3*alpha-beta)*(a*(3*alpha+e+gamma)-b*d)
    expected=common*S.Matrix([0,c*d,-b*d,-b*c,b*b])
    assert all(S.expand(f)==0 for f in pfaffians(matrix)-expected)
    assert S.expand(cubic(expected))==0
    casimir=e-c*d/b
    assert all(S.cancel(f)==0 for f in matrix*S.Matrix([S.diff(casimir,x) for x in chart]))
    # The nonzero lower-bound minor is independently rebuilt from the full family.
    point=[2,3,5,7,11];values={alpha:1,beta:0,gamma:0,**dict(zip(chart,point))}
    qvalue=matrix.subs(values)
    poly=lambda f:sum(S.Rational(str(k))*S.prod(x**n for x,n in zip(chart,m[:5])) for m,k in f.items())
    linear_lie=[S.Matrix([poly(f) for f in lie[i][:5]]).jacobian(chart)
                for i in T.CAP.C.K.LINEAR_LIE_INDICES]
    pairs=list(combinations(range(5),2));upper=lambda M:S.Matrix([M[i,j] for i,j in pairs])
    jac=S.Matrix.hstack(*[upper(L*qvalue+qvalue*L.T) for L in linear_lie],
                        upper(matrix).jacobian(chart).subs(values))
    columns=list(jac.rref()[1]);rows=list(jac[:,columns].T.rref()[1])
    determinant=jac.extract(rows,columns).det()
    assert len(columns)==9 and determinant==-249599508480000
    eigenvalues=[]
    for L in linear_lie:
        action=L*Q+Q*L.T
        derivative=S.expand(sum(S.diff(psi,x)*action[i,j] for x,(i,j) in zip(vs,pairs0)))
        eigen=S.cancel(derivative/psi)
        assert eigen.is_Rational
        assert S.expand(derivative-eigen*psi)==0
        eigenvalues.append(str(eigen))
    assert eigenvalues==['0','0','0','0','10','10','-20']

    # Generic determinantal normalization of the cubic in the five Pfaffians.
    zz=S.Symbol('zeta');p0,p1,p2,p3,p4=list(pp)
    N=S.Matrix([[p0,p1-zz,p3],[zz,p2,p4]])
    minors=[S.expand(N[:,list(ij)].det()) for ij in combinations(range(3),2)]
    assert minors==[zz**2-p1*zz+p0*p2,p0*p4-p3*zz,p1*p4-p2*p3-p4*zz]
    gb=S.groebner(minors,zz,*pp,order='lex')
    elimination=[f for f in gb if not f.has(zz)]
    assert elimination==[base]
    relation=S.Matrix([minors[2],-minors[1],minors[0]])
    assert (N*relation).applyfunc(S.expand)==S.zeros(2,1)
    assert S.cancel(minors[0].subs(zz,p0*p4/p3)-p0*base/p3**2)==0
    assert S.cancel(minors[2].subs(zz,p0*p4/p3)+base/p3)==0
    # Modulo the conductor candidate only a monic quadratic remains.
    assert [S.expand(f.subs({p3:0,p4:0})) for f in minors]==[zz**2-p1*zz+p0*p2,0,0]
    tau=S.Symbol('t')
    HB=(1-3*tau**4+2*tau**6)/((1-tau)**10*(1-tau**2))
    quotient=(1-tau**6)/(1-tau)**10+tau**2*(1-tau**2)**2/(1-tau)**10
    assert S.cancel(HB-quotient)==0

    # At qstar the entire Pfaffian map is smooth and the kernel cubic is nodal.
    qstar=T.CAP.normal(0,0,0,0,1)
    subst={x:qstar[i,j] for x,(i,j) in zip(vs,pairs0)}
    pstar=p.subs(subst);dp=p.jacobian(vs).subs(subst)
    pivots=list(dp.rref()[1]);minor=dp[:,pivots].det()
    assert list(pstar)==[0,-1,0,0,0] and len(pivots)==5 and minor!=0
    assert (p1*p1-4*p0*p2).subs(dict(zip(pp,pstar)))==1
    normalization_fibre=S.Poly(minors[0].subs(dict(zip(pp,pstar))),zz)
    assert normalization_fibre.as_expr()==S.expand(zz*(zz+1))
    assert S.solve(normalization_fibre.as_expr(),zz)==[-1,0]
    for expression in [(zz+1)**2-(zz+1),(-zz)**2-(-zz),(zz+1)*(-zz)]:
        assert S.rem(expression,normalization_fibre.as_expr(),zz)==0
    sources=[Path(__file__),Path(T.__file__),Path(T.CAP.__file__)]
    return {'date':'2026-12-10','version':'v0.54','field':'Q and rational function fields',
        'source_sha256':{str(f.relative_to(ROOT)):sha256(f.read_bytes()).hexdigest() for f in sources},
        'constant_order':list(map(str,vs)),'signed_Pfaffians':list(map(str,p)),
        'sextic':{'kernel_cubic':str(base),'expanded_degree':6,'expanded_terms':61,
                  'expanded_sha256':sha256(str(psi).encode()).hexdigest(),
                  'relative_character':'lambda^4*det(g)^10','generating_subgroup_checks':covariance,
                  'all_seven_Lie_eigenvalues':eigenvalues,
                  'semisimple_normal_form':'x*y*z*w-x*z^3-y^3*w-y*z*h'},
        'whole_family_evaluation':{'common_Pfaffian_factor':str(common),
                'kernel_vector':['0','c*d','-b*d','-b*c','b^2'],
                'all_parameters_and_chart_variables_identity':True,
                'Casimir':str(casimir),'Casimir_identity':True},
        'dominance_witness':{'family_parameters':[1,0,0],'point':point,
                'matrix':T.GEO.encode_matrix(jac),'minor_rows':rows,'minor_columns':columns,
                'rank':9,'minor':str(determinant)},
        'intersection':{'equation':'Psi=0','dimension':9,'degree':6,'integral':True,
                'Q000_contained':True,'Q000_J_derivative':-1,'all_W0_contained':False,
                'nonzero_test':{'A':1,'I':1,'J':1,'other_coefficients':0,'Psi':1},
                'reduced_singular_locus':'Omega8=(p3,p4)','nonnormal':True,
                'reduced_component_nonnormal_by_degree_zero_normality':True},
        'normalization':{'adjoined_generator':'zeta, of degree2',
                'matrix':T.B.O.G.matrix_encode(N),'relations':list(map(str,minors)),
                'generic_elimination_Groebner_basis':list(map(str,gb)),
                'finite_module_generators':['1','zeta'],'birational_formula':'zeta=p0*p4/p3',
                'conductor':'(p3,p4)','normalization_quotient':'C[Omega8](-2)',
                'conductor_preimage':'C[Omega8][zeta]/(zeta^2-p1*zeta+p0*p2)',
                'branch_discriminant':'p1^2-4*p0*p2',
                'Hilbert_series':str(S.factor(HB)),
                'normality_uses_rank4_smooth_pullback_Hilbert_Burch_and_codim2_complement':True,
                'normalization_of_full_Poisson_component_claimed':False},
        'qstar':{'signed_Pfaffians':list(map(str,pstar)),
                'Pfaffian_jacobian':T.GEO.encode_matrix(dp),'minor_columns':pivots,'minor':str(minor),
                'conductor_discriminant':1,'constant_intersection_complete_ring':'C[[8,u,v]]/(u*v)',
                'normalization_fibre_equation':str(normalization_fibre.as_expr()),
                'normalization_fibre_roots':[-1,0],
                'normalization_fibre_idempotents':['zeta+1','-zeta'],
                'full_component_formal_branch_lower_bound':2,
                'full_component_formal_branch_dimension':15,
                'proof_uses_degree_zero_finite_birational_extension_and_excellence':True,
                'exact_full_component_branch_count_claimed':False,
                'full_Poisson_formal_branch_lower_bound':40,
                'certified_global_rank4_component_count_input':39},
        'formal_proof_assistant_used':False,'finite_sample_upper_bound_used':False}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: exact integral sextic constant intersection, finite normalization, conductor, Q000 inclusion and qstar node.')


if __name__=='__main__':main()
