#!/usr/bin/env python3
"""Two further genuine dimension-15 components with connected stabilizer S.

2026-12-10 / v0.55. Exact whole Euler families, full126 smooth witnesses,
whole normalizer actions, and rank10 constant evaluations. The two families
are separated by the normalizer invariant r^2, not by single nonconjugate
samples. No P1 membership or complete S-fixed classification is assumed.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_boundary_p1 as T
import verify_fivefold_brho_constants as C

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_s_torus_components.json'
B=T.B
P,V,L,F,A=B.P,B.V,B.L,B.F,B.A


def family(k,r,u,v,z):
    return {43:-r*k,45:u,52:v,54:r*z,73:r*k,75:k,
        77:(3*(u-v)+(u+v)/r)/2,82:v,93:-u,
        95:(3*(u-v)-(u+v)/r)/2,97:z,102:r*z}


def whole_family(E):
    k,r,u,v,z=S.symbols('k r u v z')
    row=family(k,r,u,v,z)
    variables=(k,r,u,v,z)
    ctx=flint.fmpq_mpoly_ctx.get(tuple(map(str,variables)))
    numerator={i:ctx.from_dict({m:F(str(c)) for m,c in
                  S.Poly(S.cancel(2*r*f),*variables).terms()}) for i,f in row.items()}
    jacobi=P.sparse_column(P.linearized(V.combine(numerator,E),V.combine(numerator,E)))
    residual=(r*r-1)*(4*k*r*r*z+(u+v)**2)
    polynomial=ctx.from_dict({m:F(str(c)) for m,c in S.Poly(residual,*variables).terms()})
    quotients={}
    for key,p in jacobi.items():
        quotient,remainder=divmod(p,polynomial)
        assert not remainder
        quotients[str(key)]=str(quotient)
    assert len(jacobi)==4 and set(quotients.values())=={'2','-2'}
    s,t=S.symbols('s t',nonzero=True)
    torus=S.diag(s,1/t,t,1/s,t)
    A.equal(A.pullback(torus,row,t),row)
    return row,variables,{'whole_Euler_family':A.encode(row),
        'parameter_order':list(map(str,variables)),'open_conditions':['k!=0','r!=0'],
        'common_Euler_denominator':'2*r','Jacobi_of_numerator_nonzero_rows':quotients,
        'full_Jacobi_ideal_after_inverting_k_r':str(S.expand(residual)),
        'whole_family_S_fixed':True,'S_matrix':B.O.G.matrix_encode(torus),
        'families':{'S1':'r=1; the r=-1 family is conjugate',
                    'S2':'z=-(u+v)^2/(4*k*r^2)'},
        'whole_S_fixed_locus_exhaustion_claimed':False}


def normalizer(row,variables):
    k,r,u,v,z=variables
    aa,bb,rho=S.symbols('a b rho',nonzero=True)
    tau,sigma=S.symbols('tau sigma',nonzero=True)
    torus=S.diag(aa,bb,rho,1/aa,1/bb)
    shear=S.eye(5);shear[2,4]=tau
    weyl=S.zeros(5);weyl[3,0]=-1;weyl[0,3]=1
    weyl[1,1]=weyl[2,2]=weyl[4,4]=1
    omega=B.omega_matrix()
    assert all(g.T*omega*g==omega for g in (torus,shear,weyl))
    chi=bb*rho
    actions={
        'T3':{k:chi*k,z:z/chi},
        'Ga':{u:u-r*k*tau,v:v-r*k*tau,z:z+(u+v)*tau/r-k*tau*tau},
        'W':{r:-r,u:-u,v:-v},
        'scalar':{k:sigma*k,u:sigma*u,v:sigma*v,z:sigma*z}}
    for tag,g,det in [('T3',torus,rho),('Ga',shear,S.Integer(1)),('W',weyl,S.Integer(1))]:
        expected={i:S.cancel(f.subs(actions[tag],simultaneous=True)) for i,f in row.items()}
        A.equal(A.pullback(g,row,det),expected)
    A.equal({i:sigma*f for i,f in row.items()},
            {i:S.cancel(f.subs(actions['scalar'],simultaneous=True)) for i,f in row.items()})
    discriminant=4*k*r*r*z+(u+v)**2
    for tag,sub in actions.items():
        assert S.cancel((r*r).subs(sub,simultaneous=True)-r*r)==0
        multiplier=sigma*sigma if tag=='scalar' else 1
        assert S.cancel(discriminant.subs(sub,simultaneous=True)-multiplier*discriminant)==0
    assert weyl**2==S.diag(-1,1,1,-1,1)
    return {'T3_matrix':B.O.G.matrix_encode(torus),'Ga_matrix':B.O.G.matrix_encode(shear),
        'W_matrix':B.O.G.matrix_encode(weyl),'W_square':B.O.G.matrix_encode(weyl**2),
        'all_parameter_actions':{tag:{str(x):str(f) for x,f in sub.items()} for tag,sub in actions.items()},
        'r_squared_invariant_under_whole_normalizer_and_H_scalar':True,
        'discriminant_relative_invariant':str(discriminant),
        'r_plus_minus_are_conjugate':True,
        'exhaustion_proof':'R is preserved; weights a,b,b^-1,a^-1,b^-1 permit only a inversion, and the centralizer is T3 with the single shear E24',
        'old_brho_family_has_r_zero_on_k_nonzero_chart':True,
        'S1_S2_generic_normalizer_orbits_disjoint':True}


def witness(E,lie,tag,expression,variables,values):
    sub=dict(zip(variables,values))
    row=B.ratrow({i:S.sympify(c).subs(sub) for i,c in expression.items()})
    pi,derivative,coordinates,tangent,normals,report=B.linear_data(row,E,lie)
    assert report['T_G_H_dimensions']==[15,13,14]
    assert report['G_Lie_kernel']==[[[12,'1']],[[13,'5'],[14,'1']]]
    directions=[V.combine(B.ratrow({i:S.diff(S.sympify(c),x).subs(sub)
                                   for i,c in expression.items()}),E) for x in variables]
    _,differential=B.O.compact_rank([P.sparse_column(P.lie_derivative(f,pi)) for f in lie]
                    +[P.sparse_column(pi)]+[P.sparse_column(d) for d in directions])
    assert differential['rank']==15
    chart=S.symbols('a b c d e')
    matrix=T.GEO.chart_matrix(pi,chart)
    pfaffian=C.pfaffians(matrix.subs(dict(zip(chart,(1,2,3,4,5)))))
    return {'tag':tag,'parameter_values':list(map(str,values)),'Euler':B.O.G.encode(row),
            'full_linear_data':report,'H_plus_actual_family_differential':differential,
            'Pfaffian_evaluation_point':[1,2,3,4,5],
            'signed_Pfaffians':list(map(str,pfaffian)),'old_brho_sextic_value':str(C.cubic(pfaffian))}


def constants(E,lie,tag,parameters):
    row=B.ratrow(family(*map(S.sympify,parameters)))
    chart=S.symbols('a b c d e')
    polynomial=lambda f:sum(S.Rational(str(c))*S.prod(x**n for x,n in zip(chart,m[:5]))
                             for m,c in f.items())
    indices=T.CAP.C.K.LINEAR_LIE_INDICES
    linear=[S.Matrix([polynomial(f) for f in lie[i][:5]]).jacobian(chart) for i in indices]
    assert all(not any(c.free_symbols for c in m) for m in linear)
    matrix=T.GEO.chart_matrix(V.combine(row,E),chart)
    point=(2,3,5,7,11);sub=dict(zip(chart,point));value=matrix.subs(sub)
    pairs=list(combinations(range(5),2));upper=lambda m:S.Matrix([m[i,j] for i,j in pairs])
    differential=S.Matrix.hstack(*[upper(m*value+value*m.T) for m in linear],
                                  upper(matrix).jacobian(chart).subs(sub))
    columns=list(differential.rref()[1]);rows=list(differential[:,columns].T.rref()[1])
    minor=differential.extract(rows,columns).det()
    assert len(rows)==len(columns)==10
    expected={'S1':S.Integer(30011427019700000),
              'S2':S.Rational(1550811161315816925,512)}
    assert minor==expected[tag]
    return {'component':tag,'source_parameters':list(map(str,parameters)),
        'chart_evaluation_point':list(point),'linear_Lie_indices':indices,
        'full_differential':T.GEO.encode_matrix(differential),
        'nonzero_minor_rows':rows,'nonzero_minor_columns':columns,'nonzero_minor':str(minor),
        'rank':10,'ordinary_constant_intersection':'W0',
        'proof_uses':'constant contraction and dense rank10 evaluation image; reduced component ideal vanishes on all W0'}


def compute():
    E,_,_,lie=B.O.G.C.C.chart_model()
    row,variables,whole=whole_family(E)
    k,r,u,v,z=variables
    specs=[('S1+',family(k,S.Integer(1),u,v,z),(k,u,v,z),(1,2,3,5)),
           ('S1-',family(k,S.Integer(-1),u,v,z),(k,u,v,z),(1,2,3,5)),
           ('S2',family(k,r,u,v,-(u+v)**2/(4*k*r*r)),(k,r,u,v),(1,2,2,3)),
           ('S1+second',family(k,S.Integer(1),u,v,z),(k,u,v,z),(2,1,4,7)),
           ('S2second',family(k,r,u,v,-(u+v)**2/(4*k*r*r)),(k,r,u,v),(2,3,1,4))]
    witnesses=[witness(E,lie,*spec) for spec in specs]
    assert witnesses[0]['old_brho_sextic_value']=='44125664'
    assert witnesses[2]['old_brho_sextic_value']=='-62705648691/512'
    norm=normalizer(row,variables)
    constant=[constants(E,lie,'S1',(1,1,2,3,5)),
              constants(E,lie,'S2',(1,2,2,3,-S.Rational(25,16)))]
    sources=[Path(__file__),Path(T.__file__),Path(B.__file__),Path(C.__file__)]
    return {'date':'2026-12-10','version':'v0.55','field':'Q and rational function fields',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
        'whole_family':whole,'normalizer':norm,'full126_witnesses':witnesses,
        'constant_intersections':constant,
        'component_conclusions':{'two_new_distinct_components':True,'dimension_each':15,
            'generically_reduced_smooth':True,'generic_connected_G_stabilizer':'S=ker(b*rho)',
            'generic_G_H_orbit_dimensions':[13,14],
            'full_component_count_lower_bound':42,'known_rank4_qstar_components':41,
            'known42_Q000_containment_count':38,'known42_whole_W0_count':33,
            'full_qstar_reduced_formal_component_count_lower_bound':42,
            'P1_membership_claimed':False,'full_fivefold_exhaustion_claimed':False,
            'newness_proof':'generic stabilizer separation from the older39 types; r=0 versus r^2=1 versus generic variable r^2 in the full normalizer for the three S types'}}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: two new S-type full15 components, whole normalizer separation, both constant intersections W0; lower bound42')


if __name__=='__main__':main()
