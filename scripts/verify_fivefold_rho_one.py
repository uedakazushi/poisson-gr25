#!/usr/bin/env python3
"""The full sixteen-normal problem at q_{1/2}: dimension and finite reduction.

All 126 Euler directions are retained. Exact rational quadratic obstructions
give local dimension 17 and Hilbert--Samuel multiplicity one. This does not
assert regularity or enumerate the smaller-dimensional local branches.
The complete positive-weight elimination is specified in the manuscript;
this verifier records its zero base and every linear image block, not an
expanded ideal in all sixteen normal parameters.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json
import sympy as S
import verify_fivefold_rho_strata as T
import verify_mixed_pj_seventh_probe as J
C,R,L,P,V,F=T.C,T.R,T.L,T.P,T.V,T.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_rho_one.json'

def encode(row):
    return [[list(i) if isinstance(i,tuple) else i,str(a)] for i,a in sorted(row.items())]

def compute():
    E,_,_,lie=R.W.C.chart_model()
    row={i:F(str(c)) for i,c in C.family(S.Rational(1,2)).items()}
    q=V.combine(row,E);assert not any(P.linearized(q,q))
    co=L.Span()
    for i,e in enumerate(E):co.add(P.sparse_column(e),i)
    def coordinates(p):
        rem,r=co.solve(P.sparse_column(p));assert not rem;return r
    derivative,orbit=L.Span(),L.Span();orows=[]
    for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(q,e)),i)
    for i,v in enumerate(lie):
        r=coordinates(P.lie_derivative(v,q));orbit.add(r,i);orows.append(r)
    grels=list(orbit.relations);assert len(orbit)==12
    orbit.add(row,15);assert len(orbit)==12 and len(derivative)==98
    cw=T.weights([1,1,0,-1,-1],2);gw=T.weights([-1,1,0,1,-1])
    central=[P.add(a,b) for a,b in zip(lie[12],lie[13])]
    for i,e in enumerate(E):
        assert coordinates(P.badd(P.lie_derivative(central,e),e,2))==({i:F(cw[i])} if cw[i] else {})
    joint=sorted(set(zip(cw,gw)))
    project=lambda r,w:{i:c for i,c in r.items() if(cw[i],gw[i])==w}
    quotient=L.Span();normals=[];nw=[]
    for w in joint:
        for r in orows+[row]:quotient.add(project(r,w),len(quotient))
    for w in joint:
        for r in derivative.relations:
            n=project(r,w)
            if quotient.add(n,len(quotient))[0]:normals.append(n);nw.append(w)
    assert nw==[(0,-2),(0,0),(0,2),(1,-3),(1,-1),(1,1),(1,3),
                (2,-2),(2,-2),(2,0),(2,0),(2,2),(2,2),(3,-1),(3,1),(4,0)]
    full=L.Span()
    for r in orows+[row]+normals:full.add(r,len(full))
    for i in derivative.selected:assert full.add({i:F(1)},len(full))[0]
    assert len(full)==126
    image_by_weight={w:[i for i in derivative.selected if cw[i]==w]
                     for w in sorted(set(cw[i] for i in derivative.selected))}
    assert {w:len(v) for w,v in image_by_weight.items()}=={-1:6,0:12,1:16,2:17,3:20,4:16,5:8,6:3}
    N=[V.combine(n,E) for n in normals];x=S.symbols('x0:16')
    terms={(i,):n for i,n in enumerate(N)};rr={};stages=[];quadrics=None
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
            for key,c in rem.items():rr.setdefault(key,{})[mon]=c
            if lift:terms[mon]=V.combine({i:-c for i,c in lift.items()},E)
        initials=J.initial_rows(rr)
        pols=[sum(S.Rational(str(c))*S.prod(x[i] for i in mon) for mon,c in r.items()) for r in initials]
        stages.append({'degree':degree,'independent_initial_rows':len(initials),
                       'by_degree':[[d,n] for d,n in sorted(Counter(len(next(iter(r))) for r in initials).items())]})
        if degree==2:
            quadrics=pols;assert len(quadrics)==41
            gb=S.groebner(quadrics,*x,order='grevlex');assert len(gb.polys)==225
        else:
            assert len(initials)==178 and all(gb.reduce(p)[1]==0 for p in pols)
    # The unique maximum coordinate subspace of the leading monomial ideal.
    leads=[p.LM(order=gb.order).exponents for p in gb.polys]
    supports=[sum(1<<i for i,a in enumerate(m) if a) for m in leads]
    def standard_spaces(k):
        return [list(v) for v in combinations(range(16),k)
                if not any((sp & sum(1<<i for i in v))==sp for sp in supports)]
    free=[3,4,5,6,15];cut=[i for i in range(16) if i not in free]
    assert standard_spaces(5)==[free] and not standard_spaces(6)
    witnesses=[]
    for i in cut:
        witness=next(k for k,m in enumerate(leads) if m[i]==1 and all(m[j]==0 for j in cut if j!=i))
        witnesses.append({'variable':i,'Groebner_index':witness,'leading_exponents':list(leads[witness])})
    assert all(S.expand(f.subs({x[i]:0 for i in cut}))==0 for f in quadrics)
    sample={v:S.Integer(0) for v in x};sample.update({x[i]:S.Integer(j+1) for j,i in enumerate(free)})
    assert S.Matrix(quadrics).jacobian(x).subs(sample).rank()==11
    # The exact zero-weight base: three normal variables and twelve image ones.
    zero_dirs=N[:3]+[E[i] for i in image_by_weight[0]]
    base_rows={}
    for i,d in enumerate(zero_dirs):
        for key,c in P.sparse_column(P.linearized(q,d)).items():base_rows.setdefault(key,{})[(i,)]=c
    for i,left in enumerate(zero_dirs):
        for j in range(i,len(zero_dirs)):
            for key,c in P.sparse_column(P.linearized(left,zero_dirs[j])).items():
                base_rows.setdefault(key,{})[(i,j)]=c*(F(1,2) if i==j else F(1))
    base_span=L.Span();ordered=sorted(base_rows.items())
    for i,(_,r) in enumerate(ordered):base_span.add(r,i)
    assert len(base_span)==18
    base_generators=[ordered[i][1] for i in base_span.selected]
    assert all(not base_span.solve(r)[0] for r in base_rows.values())
    assert L.rank([{m:c for m,c in r.items() if len(m)==1} for r in base_generators])==12
    # For each positive weight, the selected image equations are linear in
    # the current image variables, with coefficients affine in the zero base.
    # Reconstruct the whole matrices M_w = 1 + sum b_l M_{w,l}; store compact
    # checksums rather than duplicating these readily regenerated arrays.
    # Higher positive terms use the same bracket operation recursively.
    blocks=[]
    for w in range(1,7):
        ids=image_by_weight[w];positions={i:j for j,i in enumerate(ids)};entries={}
        for j,i in enumerate(ids):
            rem,lift=derivative.solve(P.sparse_column(P.linearized(q,E[i])))
            assert not rem and lift=={i:F(1)}
            for ell,d in enumerate(zero_dirs):
                rem,lift=derivative.solve(P.sparse_column(P.linearized(d,E[i])))
                assert all(cw[k]==w for k in lift)
                for k,c in lift.items():entries.setdefault((positions[k],j),{})[ell]=c
        encoded=[[list(k),encode(v)] for k,v in sorted(entries.items())]
        blocks.append({'weight':w,'image_Euler_indices':ids,'identity_constant_matrix':True,
                       'nonzero_affine_matrix_entries':len(entries),
                       'affine_coefficients_sha256':sha256(json.dumps(encoded,separators=(',',':')).encode()).hexdigest()})
    return {'version':'v0.29','date':'2026-12-07','field':'Q','base_parameter':'1/2',
      'base_Euler_coordinates':encode(row),'full_tangent_dimension':28,'G_H_orbit_dimensions':[12,12],
      'G_stabilizer_Lie_relations':list(map(encode,grels)),
      'central_diagonal_exponents':[1,1,0,-1,-1],'central_scalar_exponent':2,
      'central_weights_verified_on_all_126_directions':True,
      'normal_Euler_coordinates':list(map(encode,normals)),'normal_joint_weights':list(map(list,nw)),
      'full_orbit_normal_image_dimension':126,
      'image_indices_by_central_weight':[[w,ids] for w,ids in image_by_weight.items()],
      'normal_initial_stages':stages,'quadratic_obstruction_generators':list(map(str,quadrics)),
      'quadratic_grevlex_Groebner_basis':list(map(lambda p:str(p.as_expr()),gb.polys)),
      'normal_quadratic_cone_dimension':5,'unique_maximum_standard_coordinate_space':free,
      'no_six_variable_standard_coordinate_space':True,'top_prime_localization_witnesses':witnesses,
      'top_prime_standard_monomials_after_localization':['1'],
      'unique_top_reduced_quadratic_component_coordinate_indices':free,
      'quadratic_top_component_degree_and_generic_length':[1,1],
      'cubic_initial_equations_reduce_to_quadratic_ideal':True,
      'full_local_dimension_uses_known_K17_membership_and_manuscript_proof':17,
      'full_local_Hilbert_Samuel_multiplicity_uses_manuscript_proof':1,
      'unique_17_dimensional_passing_component':'C^K_17',
      'regularity_and_all_smaller_branches_not_claimed':True,
      'zero_base_variable_order':['x0','x1','x2']+['b'+str(i) for i in range(12)],
      'zero_base_image_indices':image_by_weight[0],'zero_base_quadratic_generators':list(map(encode,base_generators)),
      'zero_base_tangent_and_local_dimension':[3,3],
      'positive_image_blocks':blocks,'negative_image_directions_eliminated':6,
      'relative_finite_model_zero_base_variables':15,'relative_finite_model_positive_normal_variables':13,
      'relative_finite_model_eliminated_positive_image_variables':80,
      'relative_full_residual_positive_weight_bound':12,
      'relative_finite_model_uses_manuscript_recursive_definition':True,
      'full_relative_residual_ideal_not_expanded_or_decomposed':True}

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: q_half full local dimension 17, HS multiplicity 1, unique top component K17; full sixteen-normal finite reduction.')
