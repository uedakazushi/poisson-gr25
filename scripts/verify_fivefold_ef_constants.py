#!/usr/bin/env python3
"""Exact constant intersections of E, F and E-prime.

The invariant decic is reconstructed from binary forms, not read as an
expanded input. All seven linear isotropy directions and all five chart
variables enter the evaluation witnesses. Scheme equality uses the
manuscript's nonnegative-grading and full point-stabilizer arguments.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_qstar_geometry as Q
import verify_fivefold_constant_core as K
import verify_fivefold_f_minus_component as EP

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_ef_constants.json'


def decic():
    variables=S.symbols('A B C D E F G H I')
    A,B,C,D,E,F,G,H,I=variables
    X,Y=S.symbols('X Y')
    delta=B*B-4*A*C
    U=A*X*X+B*X*Y+C*Y*Y
    T=D*X**3+(E+2*F)*X*X*Y+(2*G+H)*X*Y*Y+I*Y**3
    n1,n2=E-F,G-H
    R=S.expand(delta*T+U*((-B*n1+2*A*n2)*X+(B*n2-2*C*n1)*Y))
    m=-S.det(S.Matrix([[A,-F,D],[B,-H-G,E+F],[C,-I,G]]))
    r=-S.resultant(U.subs(Y,1),T.subs(Y,1),X)
    disc=S.discriminant(R.subs(Y,1),X)
    quotient,remainder=S.div(disc,delta,*variables)
    assert remainder==0
    phi=S.expand(2*r*r-3*delta*r*m+S.Rational(3,4)*delta**2*m*m-quotient/108)
    assert S.Poly(phi,*variables).total_degree()==10
    assert len(S.Poly(phi,*variables).terms())==207
    assert S.expand(phi.subs({A:0,C:0,E:0,H:0})-B**6*(D*G**3+F**3*I))==0
    assert phi.subs({A:1,B:0,C:0,D:0,E:0,F:0,G:0,H:0,I:1})==2
    return variables,phi,{'horizontal_discriminant':str(delta),
        'binary_quadratic':str(U),'binary_cubic':str(T),
        'shear_invariant_cubic':str(R),'minus_determinant':str(S.expand(m)),
        'minus_resultant':str(r),'discriminant_division_by_delta_exact':True,
        'decic_formula':'2*r^2-3*Delta*r*m+3*Delta^2*m^2/4-Disc(R)/(108*Delta)',
        'total_degree':10,'horizontal_degree':6,'mixed_degree':4,
        'expanded_term_count':207,'expanded_polynomial_sha256':sha256(str(phi).encode()).hexdigest(),
        'semisimple_normal_restriction':'B^6*(D*G^3+F^3*I)',
        'delta_zero_nonvanishing_point':{'A':1,'I':1,'others':0,'value':2}}


def normalization():
    x,p,q,r,y,z,a,b,c,d=S.symbols('x p q r y z a b c d')
    values={x:a**3*c,p:a*a*b*c,q:a*b*b*c,r:b**3*c,y:a*d,z:b*d}
    M=S.Matrix([[x,p,q,y],[p,q,r,z]])
    minors=[S.expand(M[:,list(ij)].det()) for ij in combinations(range(4),2)]
    assert all(S.expand(f.subs(values))==0 for f in minors)
    gb=S.groebner(minors,x,p,q,r,y,z,order='lex')
    leading=[f.LM(order='lex').exponents for f in gb.polys]
    expected=[(1,0,1,0,0,0),(1,0,0,1,0,0),(1,0,0,0,0,1),(0,1,0,1,0,0),(0,1,0,0,0,1),(0,0,1,0,0,1)]
    assert leading==expected
    assert all(e<=1 for mon in leading for e in mon)
    relations=[p*p-x*q,q*q-r*p,p*q-x*r,p**3-x*x*r,q**3-x*r*r,y*p-x*z,y*y*q-x*z*z]
    for f in relations:assert gb.reduce(f)[1]==0
    products=[p*y*y,p*y*z,p*z*z,q*y*y,q*y*z,q*z*z]
    answers=[x*y*z,x*z*z,r*y*y,x*z*z,r*y*y,r*y*z]
    for f,g in zip(products,answers):assert gb.reduce(f-g)[1]==0
    assert S.expand((x*z**3-r*y**3).subs(values))==0
    assert S.Matrix([[3,1,0],[0,0,1],[1,0,0],[0,1,1]]).rank()==3
    record={'scope':'A=C[x,r,y,z]/(xz^3-r*y^3), h and smooth directions omitted',
            'normalization_generators':{str(k):str(v) for k,v in values.items()},
            'scroll_minors':list(map(str,minors)),
            'Groebner_basis':list(map(str,gb)),
            'squarefree_initial_monomials':['x*q','x*r','x*z','p*r','p*z','q*z'],
            'finite_module_generators':['1','p','q'],
            'conductor': '(y,z)^2 A = (y,z)^2 B',
            'conductor_products':list(map(str,answers)),
            'conductor_reverse_inclusion_uses_all_degree_semigroup_proof_in_manuscript':True,
            'global_F_normalization_not_claimed':True,
            'reduced_F_component_nonnormal_uses_normality_descent_to_degree_zero_subring':True}
    return record


def compute():
    E,degrees,_,lie=Q.C.chart_model()
    coordinates=S.symbols('a b c d e')
    polynomial=lambda p:sum(S.Rational(str(c))*S.prod(z**n for z,n in zip(coordinates,m[:5]))
                             for m,c in p.items())
    linear=[S.Matrix([polynomial(p) for p in lie[i][:5]]).jacobian(coordinates)
            for i in K.LINEAR_LIE_INDICES]
    assert all(not any(x.free_symbols for x in M) for M in linear)
    pairs=list(combinations(range(5),2))
    upper=lambda M:S.Matrix([M[i,j] for i,j in pairs])
    vs,phi,invariant=decic()
    alpha_pairs=[(0,1),(0,2),(1,2),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]
    universal=S.zeros(5)
    for (i,j),v in zip(alpha_pairs,vs):universal[i,j]=v;universal[j,i]=-v
    eigenvalues=[]
    for index,M in zip(K.LINEAR_LIE_INDICES,linear):
        action=M*universal+universal*M.T
        derivative=S.expand(sum(S.diff(phi,v)*action[i,j] for v,(i,j) in zip(vs,alpha_pairs)))
        eigen={12:18,13:18,14:-20}.get(index,0)
        assert S.expand(derivative-eigen*phi)==0
        eigenvalues.append(eigen)
    invariant['all_seven_Lie_relative_invariance_eigenvalues']=eigenvalues
    invariant['connected_L_group_character']='lambda^4*det(g)^18'

    u,v,w=S.symbols('u v w')
    families=[('E',Q.EF.family('E',1,2)),('Eprime',EP.curve(S.Rational(1,2))),
              ('F',Q.EF.family('F',1,2))]
    point=[1,0,0,1,0];sub=dict(zip(coordinates,point))
    reports={}
    for name,row in families:
        tensor=Q.V.combine(row,E)
        assert not any(Q.P.linearized(tensor,tensor))
        chart=Q.chart_matrix(tensor,coordinates)
        value=chart.subs(sub)
        matrix=S.Matrix.hstack(*[upper(M*value+value*M.T) for M in linear],
                              upper(chart).jacobian(coordinates).subs(sub))
        columns=list(matrix.rref()[1]);rows=list(matrix[:,columns].T.rref()[1])
        expected=9 if name=='F' else 10
        assert len(columns)==len(rows)==expected
        determinant=S.factor(matrix.extract(rows,columns).det());assert determinant!=0
        reports[name]={'fixed_family_parameters':[1,2] if name!='Eprime' else ['1/2'],
            'fixed_Euler_row':Q.EF.encode(row),'point':point,'all_126_Jacobi_zero':True,
            'linear_Lie_indices':K.LINEAR_LIE_INDICES,
            'matrix_order':'seven L directions followed by a,b,c,d,e evaluation derivatives',
            'full_10_by_12_matrix':Q.encode_matrix(matrix),'rank':expected,
            'minor_rows':rows,'minor_columns':columns,'nonzero_minor':str(determinant),
            'constant_Poisson_rank':value.rank()}

    chart=Q.chart_matrix(Q.V.combine(Q.EF.family('F',u,v),E),coordinates)
    substitution={z:chart[i,j] for z,(i,j) in zip(vs,alpha_pairs)}
    assert S.expand(phi.subs(substitution,simultaneous=True))==0
    a,b,c,d,e=coordinates
    normalized=K.mixed_shear((chart/(2*(a+c))).subs(b,0))[1]
    x,y,h=S.symbols('x y h')
    # At a=1,c=b=d=0, choose u,v,e to realize all x,y,h.
    source={a:1,b:0,c:0,d:0,u:2*x,v:2*y-2,e:2*h-2*y+2*x*x}
    target=S.zeros(5)
    for i,j,z in [(0,2,1),(0,3,x),(1,3,y),(1,4,y),(2,4,-x),(3,4,h)]:
        target[i,j]=z;target[j,i]=-z
    assert all(S.cancel(z)==0 for z in normalized.subs(source,simultaneous=True)-target)
    reports['F']['all_two_parameters_and_five_chart_variables_decic_zero']=True
    reports['F']['normalized_dominant_three_family']='ac+x*ad+y*bd+y*be-x*ce+h*de'
    reports['F']['normalized_source_parameters']={str(z):str(c) for z,c in source.items()}
    reports['F']['all_ten_normalized_coefficients_verified']=True
    sources=[Path(__file__),Path(Q.__file__),Path(K.__file__),Path(EP.__file__),Path(Q.EF.__file__)]
    return {'version':'v0.48','date':'2026-12-09','field':'Q and rational function fields',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
        'invariant_decic':invariant,'evaluation_witnesses':reports,
        'semisimple_transverse_normalization':normalization(),
        'ordinary_constant_intersections':{'E':'W0','Eprime':'W0','F':'V(Phi), integral degree-ten hypersurface'},
        'irreducibility_proof':'semisimple restriction x*z^3+y^3*w irreducible; Delta is not a factor',
        'full_group_and_scheme_arguments_use_manuscript':True,
        'does_not_determine_full_Poisson_primary_thickenings':True}


def main():
    parser=ArgumentParser();parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert json.loads(CERTIFICATE.read_text())==result
    print('PASS: E and E-prime contain W0; F constant intersection is the integral invariant decic.')


if __name__=='__main__':main()
