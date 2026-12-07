#!/usr/bin/env python3
"""Full torus-fixed local model at q_{-1/2}, with a rigorous dimension bound.

All 126 Euler directions are retained. A 13-dimensional orbit factor and
90 nonzero-weight image directions leave an exact 23-variable quadratic
model. Its 72 equations are reconstructed from all Jacobi coefficients.
The seven-normal initial ideal through degree three bounds the entire
local dimension by sixteen. Its five planes are NOT asserted to be the
branches of the full completed ring. Requires SymPy and python-flint.
"""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
import json
import sympy as S
import verify_fivefold_rho_strata as T
import verify_mixed_pj_seventh_probe as J
C,R,L,P,V,F=T.C,T.R,T.L,T.P,T.V,T.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_rho_zero.json'

def encode(row):
    return [[list(i) if isinstance(i,tuple) else i,str(a)] for i,a in sorted(row.items())]

def compute():
    E,_,_,lie=R.W.C.chart_model()
    row={i:F(str(c)) for i,c in C.family(S.Rational(-1,2)).items()}
    q=V.combine(row,E);assert not any(P.linearized(q,q))
    co=L.Span()
    for i,e in enumerate(E):co.add(P.sparse_column(e),i)
    def coordinates(p):
        rem,r=co.solve(P.sparse_column(p));assert not rem;return r
    derivative=L.Span()
    for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(q,e)),i)
    orbit=L.Span();orows=[]
    for i,v in enumerate(lie):
        r=coordinates(P.lie_derivative(v,q));orbit.add(r,i);orows.append(r)
    grels=list(orbit.relations);assert grels==[{2:F(1)},{13:F(1),12:F(-1)}]
    assert len(orbit)==13;orbit.add(row,15)
    assert len(orbit)==13 and len(derivative)==106
    gw=T.weights([-1,1,0,1,-1]);cw=T.weights([1,1,0,-1,-1],2)
    torus=[P.add(a,b,-1) for a,b in zip(lie[13],lie[12])]
    for i,e in enumerate(E):
        assert coordinates(P.lie_derivative(torus,e))==({i:F(gw[i])} if gw[i] else {})
    quotient=L.Span();normals=[];normal_weights=[]
    joint=sorted(set(zip(cw,gw)))
    def project(r,w):return {i:c for i,c in r.items() if (cw[i],gw[i])==w}
    for w in joint:
        for r in orows+[row]:quotient.add(project(r,w),len(quotient))
    for w in joint:
        for r in derivative.relations:
            n=project(r,w)
            if quotient.add(n,len(quotient))[0]:normals.append(n);normal_weights.append(w)
    assert normal_weights==[(-2,0),(0,0),(0,0),(0,0),(2,0),(2,0),(4,0)]
    full=L.Span()
    for r in orows+[row]+normals:full.add(r,len(full))
    for i in derivative.selected:assert full.add({i:F(1)},len(full))[0]
    assert len(full)==126
    fixed_ids=[i for i,w in enumerate(gw) if w==0]
    image_ids=[i for i in derivative.selected if gw[i]==0]
    assert len(fixed_ids)==26 and len(image_ids)==16
    N=[V.combine(n,E) for n in normals]
    x=S.symbols('x0:7');y=S.symbols('y0:16');allvars=list(x)+list(y)
    sliceq=q
    for a,n in zip(x,N):sliceq=P.badd(sliceq,n,a)
    for a,i in zip(y,image_ids):sliceq=P.badd(sliceq,E[i],a)
    coefficient_rows={}
    for key,f in P.sparse_column(P.linearized(sliceq,sliceq)).items():
        f=S.expand(f)
        if not f:continue
        coefficient_rows[key]={tuple(i for i,a in enumerate(m) for _ in range(a)):F(str(c))
            for m,c in S.Poly(f,*allvars).terms() if c}
    assert len(coefficient_rows)==246
    equations=L.Span();ordered=sorted(coefficient_rows.items())
    for i,(_,r) in enumerate(ordered):equations.add(r,i)
    assert len(equations)==72
    generators=[ordered[i][1] for i in equations.selected]
    assert all(not equations.solve(r)[0] for r in coefficient_rows.values())
    assert all(1<=len(m)<=2 for r in generators for m in r)
    # Exact elimination of all image directions through ordinary degree three.
    terms={(i,):n for i,n in enumerate(N)};residual_rows={};stages=[]
    for degree in (2,3):
        rhs={};old=sorted(terms.items(),key=lambda z:(len(z[0]),z[0]))
        for ii,(m,left) in enumerate(old):
            for n,right in old[ii:]:
                if len(m)+len(n)!=degree:continue
                mon=tuple(sorted(m+n))
                L.accumulate(rhs.setdefault(mon,{}),P.sparse_column(P.linearized(left,right)),
                    F(1,2) if m==n else F(1))
        for mon,col in rhs.items():
            rem,lift=derivative.solve(col)
            for key,c in rem.items():residual_rows.setdefault(key,{})[mon]=c
            if lift:terms[mon]=V.combine({i:-c for i,c in lift.items()},E)
        initials=J.initial_rows(residual_rows)
        stages.append({'degree':degree,'initial_rows':len(initials)})
    pols=[sum(S.Rational(str(c))*S.prod(x[i] for i in mon) for mon,c in r.items()) for r in initials]
    a,b,c,d,e,f,g=x
    quadrics=[-2*a*e-4*a*f+b*b-4*c*c+12*d*d,
      a*e+2*a*f+b*c+2*b*d+2*c*c+2*c*d-4*d*d,
      a*d,b*e+2*b*f-4*d*f,c*e+2*c*f+4*d*f,d*e,(e+2*f)**2,e*g]
    cubic=g*(c*c-4*d*d)
    expected=S.groebner(quadrics+[cubic],*x,order='grevlex')
    actual=S.groebner(pols,*x,order='grevlex')
    assert actual.polys==expected.polys and len(actual.polys)==16
    radical_tests=[e+2*f,a*d,d*f,f*g,b*b-4*c*c+12*d*d,
                   (b+2*c-2*d)*(c+2*d),cubic]
    power_witnesses=[]
    for r in radical_tests:
        power=next(k for k in range(1,9) if actual.reduce(S.expand(r**k))[1]==0)
        power_witnesses.append([str(r),power])
    # These substitutions are all five maximal linear spaces of the radical,
    # as established by the factorization argument in the manuscript.
    planes=[{b:-2*c,d:0,e:-2*f,g:0},
            {b:0,c:0,d:0,e:0,f:0},
            {a:0,b:-2*d,c:2*d,e:0,f:0},
            {a:0,b:2*d,c:-2*d,e:0,f:0},
            {a:0,b:-2*d,c:-2*d,e:0,f:0}]
    assert all(S.expand(p.as_expr().subs(sub,simultaneous=True))==0 for sub in planes for p in actual.polys)
    supports=[{i for i,v in enumerate(p.LM(order=actual.order).exponents) if v} for p in actual.polys]
    codimension=next(k for k in range(8) if any(all(set(cut)&sp for sp in supports)
                    for cut in combinations(range(7),k)))
    assert codimension==4
    # An explicit rank-four chart witness excludes the rank-two Gaussian component.
    matrix=S.zeros(5);point=[1,0,1,0,0,0]
    for (i,j),poly in zip(P.pairs,q):
        if j<5:
            value=sum(S.Rational(str(c))*S.prod(S.Integer(z)**m for z,m in zip(point,ex)) for ex,c in poly.items())
            matrix[i,j]=value;matrix[j,i]=-value
    assert matrix.rank()==4
    return {'version':'v0.28','date':'2026-12-07','field':'Q','base_parameter':'-1/2',
      'base_Euler_coordinates':encode(row),'full_tangent_dimension':20,'G_H_orbit_dimensions':[13,13],
      'G_stabilizer_Lie_relations':list(map(encode,grels)),
      'torus_diagonal_exponents':[-1,1,0,1,-1],'torus_weights_verified_on_all_126_directions':True,
      'normal_Euler_coordinates':list(map(encode,normals)),'normal_joint_weights':list(map(list,normal_weights)),
      'full_orbit_normal_image_dimension':126,'fixed_Euler_indices':fixed_ids,'fixed_image_indices':image_ids,
      'nonzero_weight_image_dimension':90,'exact_fixed_slice_variables':23,
      'all_nonzero_Jacobi_coefficient_count':246,'independent_quadratic_equation_count':72,
      'fixed_slice_variable_order':list(map(str,allvars)),'fixed_slice_quadratic_generators':list(map(encode,generators)),
      'completion_uses_manuscript_etale_and_Nakayama_proof':'C[[u1,...,u13,x0,...,x6,y0,...,y15]]/(72 reconstructed quadrics)',
      'normal_initial_stages':stages,'normal_initial_rows_through_degree_three':list(map(encode,initials)),
      'normal_quadratic_generators':list(map(str,quadrics)),'additional_genuine_cubic':str(cubic),
      'normal_initial_Groebner_basis':list(map(lambda p:str(p.as_expr()),actual.polys)),
      'radical_generator_power_witnesses':power_witnesses,
      'initial_reduced_linear_spaces':[{str(k):str(v) for k,v in sub.items()} for sub in planes],
      'initial_reduced_linear_space_dimensions':[3,2,2,2,2],
      'full_local_dimension_bounds':[15,16], 'chart_rank_witness':point[:5],'chart_rank':4,
      'all_local_components_generically_have_a_conjugate_Gm_uses_manuscript_proof':True,
      'full_branch_decomposition_and_dimension_15_or_16_undetermined':True}

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: q_-half full 23-variable/72-equation model, seven-normal initial ideal, local dimension 15..16.')
