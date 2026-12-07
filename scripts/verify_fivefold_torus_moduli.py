#!/usr/bin/env python3
"""All parameter tangent strata and isomorphisms on the two-torus families.

All 126 Jacobi columns and all 15 infinitesimal automorphisms are used.
Smith forms over Q[t] certify the complete rank stratification, including
every exceptional parameter.  Exact normalizer coefficient ideals give
the entire isomorphism relation on the four displayed affine lines with
arbitrary nonzero scalar.  The manuscript supplies normalizer reduction
and the rational-quotient descent argument.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S
from sympy.matrices.normalforms import smith_normal_form
import verify_fivefold_rho_zero_torus as Z

T,C,R,L,P,V,F=Z.T,Z.C,Z.R,Z.L,Z.P,Z.V,Z.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_torus_moduli.json'
POINT={19:1,45:-1,52:2,62:-1,77:-6,82:4,93:1,95:-4,103:8}
AXES=S.Matrix([[0,-1,-1,-3],[1,1,3,11],[0,0,0,-2],[1,1,1,7]])


def family(j,t):
    b,d,f,g=list(AXES[:,j])
    delta={45:-2*b-d+g,52:b,62:-f,77:d,82:-g,93:f,95:g}
    return {i:S.Integer(c)+t*delta.get(i,0) for i,c in POINT.items()}


def pencil_columns(left,right,t):
    return [{r:S.Rational(str(a.get(r,0)))+t*S.Rational(str(b.get(r,0)))
             for r in set(a)|set(b)} for a,b in zip(left,right)]


def smith(columns,t):
    rows=sorted(set().union(*columns))
    matrix=S.Matrix([[c.get(r,0) for c in columns] for r in rows])
    diagonal=smith_normal_form(matrix,domain=S.QQ[t])
    nonzero=[S.Poly(diagonal[i,i],t,domain=S.QQ).monic()
             for i in range(min(diagonal.shape)) if diagonal[i,i]!=0]
    return len(nonzero),[S.factor(p.as_expr()) for p in nonzero if p.degree()>0]


def compute():
    t,s,r=S.symbols('t s r')
    E,_,_,lie=R.W.C.chart_model()
    point={i:F(c) for i,c in POINT.items()}
    q=V.combine(point,E)
    D0=[P.sparse_column(P.linearized(q,e)) for e in E]
    O0=[P.sparse_column(P.lie_derivative(v,q)) for v in lie]+[P.sparse_column(q)]
    weights=list(zip(T.weights([-1,1,0,1,-1]),T.weights([-2,0,1,2,0],-2)))
    assert [i for i,w in enumerate(weights) if w==(0,0)]==sorted(POINT)
    expected={
        0:{S.Integer(0):18,S.Integer(4):17,S.Integer(8):17,S.Rational(16,3):16},
        1:{S.Integer(0):18,S.Integer(2):16,S.Integer(4):18},
        2:{S.Integer(0):18,S.Integer(2):16,S.Rational(8,3):16,S.Integer(4):18},
        3:{S.Integer(0):18,S.Rational(2,3):16,S.Rational(4,7):18}}
    smith_tables=[]
    for j in range(4):
        row=family(j,t)
        delta={i:F(str(S.diff(c,t))) for i,c in row.items() if S.diff(c,t)}
        dq=V.combine(delta,E)
        assert not any(P.linearized(q,q))
        assert not any(P.linearized(q,dq)) and not any(P.linearized(dq,dq))
        DD=pencil_columns(D0,[P.sparse_column(P.linearized(dq,e)) for e in E],t)
        table=[];allfactors=[];rank=0
        for w in sorted(set(weights)):
            rk,ff=smith([d for d,ww in zip(DD,weights) if ww==w],t)
            rank+=rk;allfactors+=ff
            table.append({'weight':list(w),'rank':rk,'nonunit_factors':list(map(str,ff))})
        assert rank==111
        roots=set().union(*(set(S.roots(f,t)) for f in allfactors))
        assert roots==set(expected[j])
        for value,tangent in expected[j].items():
            assert 126-rank+sum(f.subs(t,value)==0 for f in allfactors)==tangent
            specialized=L.Span()
            for i,col in enumerate(DD):
                specialized.add({k:F(str(c.subs(t,value))) for k,c in col.items()
                                 if c.subs(t,value)},i)
            assert 126-len(specialized)==tangent
        OO=pencil_columns(O0,[P.sparse_column(P.lie_derivative(v,dq)) for v in lie]
                           +[P.sparse_column(dq)],t)
        orbit_data=[]
        for n,rr in [(15,13),(16,14),(17,15)]:
            columns=OO[:n] if n<17 else OO+[P.sparse_column(dq)]
            rk,ff=smith(columns,t)
            assert rk==rr and not ff
            orbit_data.append({'columns':n,'constant_rank':rk,'nonunit_factors':[]})
        smith_tables.append({'axis':j,'Jacobi_blocks':table,'generic_full_tangent':15,
          'exceptional_full_tangents':{str(k):v for k,v in expected[j].items()},
          'all_parameter_orbit_and_family_Smith':orbit_data})

    # Independently reconstruct the finite normalizer element on all fixed
    # Euler directions as the fourth exterior power of the Pluecker action.
    w=S.zeros(5)
    for i,j in enumerate([1,0,2,4,3]):w[j,i]=1
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert w.T*omega*w==omega and w*w==S.eye(5)
    pluecker=list(combinations(range(5),2))
    coords=[{0:1},{1:1},{5:-1},{2:1},{3:1},{4:1},{5:1},{6:1},{7:1},{8:1}]
    action=S.zeros(9)
    for i,ij in enumerate(C.SECTION_PAIRS):
        for k,kl in enumerate(pluecker):
            for h,a in coords[k].items():action[i,h]+=a*w.extract(ij,kl).det()
    fixed_action={}
    for i in POINT:
        out={j:action.extract(C.FOURS[i],J).det() for j,J in enumerate(C.FOURS)}
        fixed_action[i]={j:c for j,c in out.items() if c}
    assert fixed_action=={19:{45:1},45:{19:1},52:{52:-1},62:{93:1},
                          77:{77:-1},82:{95:1},93:{62:1},95:{82:1},103:{103:-1}}
    def transform(row):
        out={}
        for i,a in row.items():
            for j,b in fixed_action[i].items():out[j]=out.get(j,0)+a*b
        return out
    # Coefficient 103 is freely adjusted by the primitive character chi.
    # On the other eight coefficients these are the full transporter ideals,
    # with r denoting the target/source scalar ratio (both scalars nonzero).
    ideals=[]
    for use_w in [False,True]:
        for j in range(4):
            source=transform(family(j,t)) if use_w else family(j,t)
            for k in range(4):
                target=family(k,s)
                pols=[S.expand(source[i]-r*target[i]) for i in POINT if i!=103]
                if not use_w:
                    wanted=[r-1,s-t] if j==k else [r-1,s,t]
                elif j==k and j in [0,2]:wanted=[r+1,s-t]
                elif {j,k}=={1,3}:wanted=[r-(2*t-1),r*s-t]
                else:wanted=[r+1,s,t]
                actual=S.groebner(pols,r,s,t,order='lex')
                expected_ideal=S.groebner(wanted,r,s,t,order='lex')
                assert actual.polys==expected_ideal.polys
                ideals.append({'weyl':use_w,'source_axis':j,'target_axis':k,
                               'exact_ideal':list(map(lambda p:str(p.as_expr()),actual.polys))})
    phi=t/(2*t-1)
    assert S.cancel(phi.subs(t,phi)-t)==0
    assert S.cancel((2*t-1)*(2*phi-1)-1)==0
    # All nontrivial Weyl identifications preserve rational/irrational t.
    # On axes 0 and 2 the scalar is identified only with its negative;
    # on the nonzero part of axis 1 no residual identification remains.
    return {'version':'v0.30','date':'2026-12-07','field':'Q',
      'families':[ {str(i):str(c) for i,c in family(j,t).items()} for j in range(4)],
      'full_Smith_strata':smith_tables,
      'all_parameter_G_H_orbit_dimensions':[13,14],
      'all_parameter_H_plus_family_dimension':15,
      'normalizer_weyl_action':{str(i):{str(j):str(c) for j,c in a.items()} for i,a in fixed_action.items()},
      'all_32_exact_transporter_ideals':ideals,
      'cross_axis_1_3_parameter':'t/(2*t-1)',
      'cross_axis_1_3_scalar_multiplier':'2*t-1',
      'rational_quotient_fields_G':['C(t,alpha^2)','C(t,alpha^2)','C(t,alpha)'],
      'rational_quotient_fields_H':['C(t)','C(t)','C(t)'],
      'full_stabilizers_and_quotient_descent_use_manuscript_proof':True,
      'exceptional_tangent_values_do_not_determine_full_local_branches':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: all torus-family tangent strata, full transporter ideals, and quotient data')
