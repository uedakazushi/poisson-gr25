#!/usr/bin/env python3
"""Full positive slice at the half central orbit: a reduced five-branch model.

All 252 bivector directions are used to obtain the 41-dimensional tangent
and 23 normal directions.  The complete positive slice has 85 coordinates,
76 eliminable linear-image directions, and nine normal variables.  Exact
weighted elimination and direct substitution give a polynomial model; its
ideal is a radical intersection of five explicitly prime ideals.

This is a full positive-slice calculation, not the whole 23-variable local
ideal.  The manuscript's arc-slope theorem proves capture of actual points
of every component through the base point, not a bijection of components
with these five branches.  Requires SymPy; no external CAS is needed.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import reduce
from itertools import combinations_with_replacement
from math import gcd, lcm
from pathlib import Path
import json
import sympy as S

import polyvectors as P
import verify_mixed_pj_integrated as Integrated
from verify_bd_components import rational_kernel, numeric_rank_witness
from verify_borel_reduction import BWEIGHTS
from verify_mixed_branch_a import conjugate_B, matrix_product
from verify_mixed_fixed_directions import coordinates_in_span, combination
from verify_mixed_pj_relative import from_B, from_matrix, matrix_bracket
from verify_nilpotent_component import obstruction_projection, quadratic_obstructions
from verify_pure_twenty import exact_rank_certificate

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_pj_half.json'
Q = {125:-10,126:16,136:4,137:-16,138:4,139:4,158:-100,
     171:15,194:10,195:-20,196:10,197:-10}
G = S.Matrix([[0,S.Rational(1,2),-1,0,-2],[1,0,0,S.Rational(2,5),0],
              [0,1,0,0,1],[0,0,1,0,0],[0,0,0,1,0]])
WEIGHT = (-1,0,0,0,1)
STABILIZER = [{(0,4):1},{(4,0):1},{(0,0):1,(4,4):-1},
              {(2,0):1},{(2,4):1},{(1,3):1},{(2,3):1}]
U_INDICES = (1,3,4,5,6)


def add_to(a,b,scale=1):
    for k,c in b.items():
        a[k]=a.get(k,0)+scale*c
        if not a[k]: del a[k]


def primitive(v):
    den=lcm(*(F(c).denominator for p in v for c in p.values()))
    v=[{m:int(F(c)*den) for m,c in p.items()} for p in v]
    content=reduce(gcd,(abs(c) for p in v for c in p.values()))
    return [{m:c//content for m,c in p.items()} for p in v]


def integer_vector(v):
    den=lcm(*(F(c).denominator for p in v for c in p.values()))
    return [{m:int(F(c)*den) for m,c in p.items()} for p in v]


def encode_row(row):
    return [[i,str(c)] for i,c in sorted(row.items())]


def encode_polynomial(row):
    return [[list(m),str(c)] for m,c in sorted(row.items())]


def polynomial_row(expression, variables):
    result={}
    for exponent,c in S.Poly(expression,*variables,domain=S.QQ).terms():
        if c:
            m=tuple(i for i,e in enumerate(exponent) for _ in range(e))
            result[m]=F(c)
    return result


def normal_form():
    row={i:Integrated.evaluate(p) for i,p in Integrated.family_row('half').items()}
    denominator,base=Integrated.integral_vector(row)
    orbit=[P.sparse_column(P.lie_derivative(v,base)) for v in P.vectors]
    rank,relations=rational_kernel(orbit)
    assert rank==17
    matrices=[Integrated.matrix_from_relation(r) for r in relations]
    cc=[{(j,ij):v for j,b in enumerate(matrices)
         for ij,v in matrix_bracket(a,b).items()} for a in matrices]
    _,relations=rational_kernel(cc)
    center=[Integrated.combination(matrices,r) for r in relations]
    assert len(center)==2
    eta=primitive(P.wedge(from_matrix(center[0]),from_matrix(center[1])))
    larger=P.badd(base,eta,denominator)
    _,solve=coordinates_in_span([P.sparse_column(b) for b in P.B])
    rem,row=solve(P.sparse_column(larger)); assert not rem
    converted=conjugate_B(row,[[F(c) for c in r] for r in G.inv().tolist()],
                         [[F(c) for c in r] for r in G.tolist()])
    q=from_B(Q)
    first=next(iter(P.sparse_column(q)))
    scale=F(P.sparse_column(q)[first],P.sparse_column(converted)[first])
    assert not any(P.badd(q,converted,-scale))
    assert not any(P.linearized(q,q))
    assert all(not any(P.lie_derivative(from_matrix(a),q)) for a in STABILIZER)
    return q,{'original_family':'half','original_parameters':[2,1],
              'central_wedge_primitive':True,'conjugation_matrix':[[str(c) for c in r] for r in G.tolist()],
              'additional_scalar':str(scale),'canonical_B':encode_row(Q)}


def tangent_data(q):
    weights=[sum(a*b for a,b in zip(WEIGHT,w)) for w in BWEIGHTS]
    assert all(weights[i]==0 for i in Q)
    orbit=[P.lie_derivative(v,q) for v in P.vectors]+[q]
    Gcert=exact_rank_certificate([P.sparse_column(v) for v in orbit[:-1]])
    Hcert=exact_rank_certificate([P.sparse_column(v) for v in orbit])
    assert (Gcert['rank_Q'],Hcert['rank_Q'])==(17,18)
    _,ids,_=P.rank_columns([P.sparse_column(v) for v in orbit],keep_certificate=True)
    ob=[orbit[i] for i in ids]
    order=sorted(range(276),key=lambda i:(weights[i],i))
    _,selected,_=P.rank_columns([P.sparse_column(v) for v in ob]+[P.sparse_column(P.B[i]) for i in order],keep_certificate=True)
    assert selected[:18]==list(range(18)) and len(selected)==252
    source=[order[i-18] for i in selected[18:]]
    assert exact_rank_certificate([P.sparse_column(v) for v in ob]+[P.sparse_column(P.B[i]) for i in source])['rank_Q']==252
    J=[P.sparse_column(P.linearized(q,P.B[i])) for i in source]
    groups=defaultdict(list)
    for j,i in enumerate(source): groups[weights[i]].append(j)
    normals=[]; rows=[]; normal_weights=[]; ranks={}
    for w,indices in sorted(groups.items()):
        rank,relations=rational_kernel([J[i] for i in indices]);ranks[w]=rank
        for relation in relations:
            row={source[indices[i]]:c for i,c in relation.items()}
            den=lcm(*(c.denominator for c in row.values()))
            content=reduce(gcd,(int(c*den) for c in row.values()))
            row={i:int(c*den)//content for i,c in row.items()}
            normals.append(from_B(row));rows.append(row);normal_weights.append(w)
    assert sum(ranks.values())==211 and len(normals)==23
    assert Counter(normal_weights)=={-3:1,-2:3,-1:5,0:5,1:5,2:3,3:1}
    rank,solve=coordinates_in_span([P.sparse_column(v) for v in ob+normals]);assert rank==41
    actions=[]
    for a in STABILIZER:
        columns=[]
        for n in normals:
            rem,lift=solve({r:-c for r,c in P.sparse_column(P.lie_derivative(from_matrix(a),n)).items()})
            assert not rem
            columns.append({i-18:c for i,c in lift.items() if i>=18})
        actions.append(columns)
    rank,invariants=rational_kernel([{(a,j):c for a in U_INDICES for j,c in actions[a][i].items()} for i in range(23)])
    assert 23-rank==5
    invariant_weights=[]
    for row in invariants:
        ws={normal_weights[i] for i in row};assert len(ws)==1
        invariant_weights.append(ws.pop())
    assert Counter(invariant_weights)=={1:4,3:1}
    rank,project=obstruction_projection(J);assert rank==211
    quadrics=quadratic_obstructions(normals,project);assert len(quadrics)==32
    positive=[i for i,w in enumerate(normal_weights) if w>0]
    assert positive==list(range(14,23))
    positive_source=[i for i in source if weights[i]>0]
    assert len(positive_source)==85
    assert sum(r for w,r in ranks.items() if w>0)==76
    return {'q':q,'source':source,'J':J,'normal_rows':rows,'normals':normals,
            'normal_weights':normal_weights,'positive':positive}, {
        'G_orbit':Gcert,'H_orbit':Hcert,'full_tangent_dimension':41,
        'normal_dimension':23,'source_B':source,'Jacobi_weight_ranks':ranks,
        'normal_B':[encode_row(r) for r in rows],'normal_weights':normal_weights,
        'stabilizer_actions':[[encode_row(r) for r in a] for a in actions],
        'U_fixed_normal_coordinates':[encode_row(r) for r in invariants],
        'U_fixed_weights':invariant_weights,'quadratic_obstructions':[encode_polynomial(p) for p in quadrics],
        'quadratic_rank':32,'positive_source_dimension':85,'positive_image_dimension':76,
        'positive_normal_indices':positive,'positive_normal_weights':[1]*5+[2]*3+[3],
        'bivector_positive_weight_maximum':3,'trivector_positive_weight_maximum':4}


def positive_model(data):
    _,solve=coordinates_in_span(data['J'])
    terms={(i,):data['normals'][j] for i,j in enumerate(data['positive'])}
    brows={(i,):data['normal_rows'][j] for i,j in enumerate(data['positive'])}
    obstructions={};counts=[]
    for degree in (2,3,4):
        rhs={}
        for m,n in combinations_with_replacement(sorted(terms),2):
            if len(m)+len(n)!=degree: continue
            mon=tuple(sorted(m+n))
            add_to(rhs.setdefault(mon,{}),P.sparse_column(P.linearized(terms[m],terms[n])),F(1,2) if m==n else 1)
        correction={};obs={}
        for m,column in rhs.items():
            rem,lift=solve(column)
            if rem: obs[m]=rem
            if lift:
                row={data['source'][i]:-c for i,c in lift.items()}
                v=from_B(row)
                if any(v):correction[m]=v;brows[m]=row
        terms.update(correction);obstructions.update(obs)
        counts.append([degree,len(correction),len(obs)])
    assert counts==[[2,20,11],[3,17,42],[4,0,30]]
    terms={():data['q'],**terms};brows={():Q,**brows}
    direct={}
    for m,n in combinations_with_replacement(sorted(terms),2):
        add_to(direct.setdefault(tuple(sorted(m+n)),{}),P.sparse_column(P.linearized(terms[m],terms[n])),F(1,2) if m==n else 1)
    direct={m:p for m,p in direct.items() if p};assert direct==obstructions
    rows={}
    for m,column in obstructions.items():
        for r,c in column.items(): rows.setdefault(r,{})[m]=c
    rank,_=rational_kernel(list(rows.values()));assert rank==7
    x=S.symbols('x0:9');c=x[3]-x[4];d=x[4];e=x[2]+15*x[3]+30*x[4]
    A=x[0]+x[1]+64*c;B=x[0]+16*c;p=e-105*c+75*d;k=e+45*c-75*d
    R=S.Rational(200,3)*x[6];T=100*x[5];V=2*(3*e*c+135*c*c-225*c*d+25*x[7])
    images=[A,B,e,p,k,R,T,V,x[8]]
    compact=S.symbols('A B e p q R S V z');a,b,ee,pp,kk,rr,ss,vv,zz=compact
    generators=[a*vv-ee*ss,b*vv-ee*rr,pp*vv,kk*(ee*(2*ee-pp-kk)-vv)]
    transformed=[polynomial_row(g.subs(dict(zip(compact,images))),x) for g in generators]
    _,row_solver=coordinates_in_span(list(rows.values()))
    assert all(not row_solver(f)[0] for f in transformed)
    multiples=list(transformed)
    for j in range(5):
        multiples += [{tuple(sorted(m+(j,))):v for m,v in f.items()} for f in transformed]
    _,ideal_solver=coordinates_in_span(multiples)
    assert all(not ideal_solver(row)[0] for row in rows.values())
    cc=(2*ee-pp-kk)/60;dd=(pp-ee+105*cc)/75
    inverse=[b-16*cc,a-b-48*cc,ee-15*cc-45*dd,cc+dd,dd,ss/100,3*rr/200,
             (vv/2-3*ee*cc-135*cc*cc+225*cc*dd)/25,zz]
    assert all(S.expand(f.subs(dict(zip(x,inverse)))-z)==0 for f,z in zip(images,compact))
    primes=[[ee,vv],[vv,rr,ss,kk],[vv,rr,ss,pp+kk-2*ee],
            [pp,vv-ee*(2*ee-kk),ss-a*(2*ee-kk),rr-b*(2*ee-kk)],
            [pp,kk,a*vv-ee*ss,b*vv-ee*rr,a*rr-b*ss]]
    J=primes[0];aux=S.Symbol('intersection_parameter')
    for prime in primes[1:]:
        gb=S.groebner([aux*g for g in J]+[(1-aux)*g for g in prime],aux,*compact,order='lex')
        J=[g.as_expr() for g in gb.polys if not g.as_expr().has(aux)]
    gb=S.groebner(generators,*compact,order='lex')
    assert gb==S.groebner(J,*compact,order='lex')
    pgb=[S.groebner(pr,*compact,order='lex') for pr in primes]
    assert all(any(gb0.reduce(g)[1]!=0 for g in pr) for i,pr in enumerate(primes)
               for j,gb0 in enumerate(pgb) if i!=j)
    # The U-fixed closed section is also exact, but it does not capture
    # arbitrary components.  Its proper role is recorded in the note.
    y=S.symbols('y0:5')
    fixed=[y[0],y[1],-15*y[2]-30*y[3],y[2],y[3],0,0,0,y[4]]
    fixed_images=[S.expand(f.subs(dict(zip(x,fixed)))) for f in images]
    fixed_ideal=[S.expand(g.subs(dict(zip(compact,fixed_images)))) for g in generators]
    factor=(y[2]-y[3])*(3*y[2]-8*y[3])
    assert S.groebner(fixed_ideal,*y)==S.groebner([factor*t for t in y[:4]],*y)
    certificate={'elimination_counts':counts,'direct_Jacobi_checked':True,
        'positive_model_B':[[list(m),encode_row(row)] for m,row in sorted(brows.items())],
        'residual_polynomial_linear_rank':7,'compact_variable_order':[str(t) for t in compact],
        'coordinate_change':[encode_polynomial(polynomial_row(t,x)) for t in images],
        'compact_ideal':[encode_polynomial(polynomial_row(t,compact)) for t in generators],
        'five_prime_ideals':[[encode_polynomial(polynomial_row(t,compact)) for t in pr] for pr in primes],
        'prime_dimensions':[7,5,5,5,5],'intersection_equals_actual_ideal':True,
        'positive_slice_reduced':True,'full_23_variable_ideal_computed':False,
        'U_fixed_closed_ideal':'(y2-y3)*(3*y2-8*y3)*(y0,y1,y2,y3)'}
    return terms,certificate


def branch_inputs():
    a,b,c,d,e,f,z=S.symbols('a b c d e f z')
    return {
      'main':([a,b,-15*c-30*d,c,d,e,f,(-27*c*c+99*c*d-72*d*d)/5,z],[a,b,c,d,e,f,z],[1,2,1,2,3,5,7]),
      'one':([a,b,c,d,d,0,0,0,z],[a,b,c,d,z],[1,2,3,5,7]),
      'two':([a,b,-60*c+90*d,c,d,0,0,0,z],[a,b,c,d,z],[1,2,3,5,7]),
      'three':([a,b,90*c-210*d,c,d,S.Rational(3,5)*(c-d)*(a+b+64*(c-d)),S.Rational(9,10)*(c-d)*(a+16*(c-d)),36*(c-d)*(3*c-5*d),z],[a,b,c,d,z],[1,2,3,5,7]),
      'four':([a,b,-30*d,2*d,d,(a+b+64*d)*e/(60*d),(a+16*d)*e/(40*d),e,z],[a,b,d,e,z],[1,2,3,5,7])}


def value(terms,x,derivative=None):
    result=[{} for _ in P.pairs]
    for m,v in terms.items():
        if derivative is None:coefficient=reduce(lambda a,b:a*b,(x[i] for i in m),F(1))
        else:
            coefficient=sum(derivative[i]*reduce(lambda a,b:a*b,(x[j] for k,j in enumerate(m) if k!=ell),F(1)) for ell,i in enumerate(m))
        result=P.badd(result,v,coefficient)
    return integer_vector(result)


def main_family_stabilizer(terms):
    from sympy.polys.domains import QQ
    ring=QQ.poly_ring('a','b','c','d','e','f','z')
    a,b,c,d,e,f,z=ring.gens
    xs=[a,b,-15*c-30*d,c,d,e,f,
        ring.convert(QQ(1,5))*(-27*c*c+99*c*d-72*d*d),z]
    q=[{} for _ in P.pairs]
    for m,v in terms.items():
        coefficient=ring.one
        for i in m: coefficient*=xs[i]
        for j,column in enumerate(v):
            for key,c0 in column.items():
                q[j][key]=q[j].get(key,ring.zero)+coefficient*ring.convert(QQ(F(c0).numerator,F(c0).denominator))
    q=[{k:v for k,v in column.items() if v} for column in q]
    assert not any(P.linearized(q,q))
    beta=-3*(c-d)
    matrices=[{(1,3):ring.one,(1,0):beta},{(2,0):ring.one},
              {(2,3):ring.one},{(4,0):ring.one}]
    assert all(not any(P.lie_derivative(from_matrix(a0),q)) for a0 in matrices)
    dense=[[[a0.get((i,j),ring.zero) for j in range(5)] for i in range(5)] for a0 in matrices]
    zero=[[ring.zero]*5 for _ in range(5)]
    assert all(matrix_product(a0,b0)==zero for a0 in dense for b0 in dense)
    g=[[ring.convert(int(i==j)) for j in range(5)] for i in range(5)]
    gi=[row[:] for row in g];g[3][0]=-beta;gi[3][0]=beta
    constant=[{(1,3):1},{(2,0):1},{(2,3):1},{(4,0):1}]
    conjugated_frame=[dense[0],dense[1],
        [[dense[2][i][j]+beta*dense[1][i][j] for j in range(5)] for i in range(5)],dense[3]]
    for a0,expected in zip(constant,conjugated_frame):
        matrix=[[ring.convert(a0.get((i,j),0)) for j in range(5)] for i in range(5)]
        assert matrix_product(matrix_product(g,matrix),gi)==expected
    return {'polynomial_family_Poisson':True,
            'whole_family_stabilizers':['E13-3*(c-d)*E10','E20','E23','E40'],
            'all_matrix_products_zero':True,'conjugation_matrix':'I+3*(c-d)*E30',
            'constant_stabilizer':['E13','E20','E23','E40'],
            'generic_stabilizer_dimension':4}


def first_two_family_stabilizers(terms):
    """Four independent generic stabilizers, with global polynomial identities.

    Matrix labels in the certificate are one-based.  The rank <= 20 locus
    of the full G-action is closed, so the generic four-frame proves the
    stated orbit upper bound at every point of both parameter spaces.
    """
    from sympy.polys.domains import QQ
    ring=QQ.poly_ring('a','b','c','d','z')
    a,b,c,d,z=ring.gens
    result={}
    for name,xs in [('one',[a,b,c,d,d,0,0,0,z]),
                    ('two',[a,b,-60*c+90*d,c,d,0,0,0,z])]:
        q=[{} for _ in P.pairs]
        for m,v in terms.items():
            coefficient=ring.one
            for i in m: coefficient*=xs[i]
            if not coefficient: continue
            for j,column in enumerate(v):
                for key,c0 in column.items():
                    q[j][key]=q[j].get(key,ring.zero)+coefficient*ring.convert(QQ(F(c0).numerator,F(c0).denominator))
        q=[{k:v for k,v in column.items() if v} for column in q]
        assert not any(P.linearized(q,q))
        if name=='one':
            beta=ring.zero
            diagonal=2*(c+45*d)*(c+120*d)
            other={(2,4):-1000*(c+45*d),(4,0):5*z*(c+120*d)}
        else:
            beta=-3*(c-d)
            diagonal=6*(c-6*d)*(3*c-8*d)
            other={(2,4):100*(3*c-8*d),(4,0):-z*(c-6*d)}
        other.update({(i,i):diagonal for i in range(4)})
        other[4,4]=-4*diagonal
        matrices=[{(1,3):ring.one,(1,0):beta},
                  {(2,0):ring.one},{(2,3):ring.one},other]
        assert all(not any(P.lie_derivative(from_matrix(t),q)) for t in matrices)
        frame_minor=S.Matrix([[ring.to_sympy(t.get(ij,ring.zero)) for t in matrices]
                              for ij in [(1,3),(2,0),(2,3),(0,0)]]).det()
        assert S.expand(frame_minor-ring.to_sympy(diagonal))==0 and frame_minor!=0
        encoded=[]
        for t in matrices:
            row=[]
            for (i,j),coefficient in sorted(t.items()):
                if not coefficient: continue
                expression=ring.to_sympy(coefficient)
                serialized=str(expression)
                assert ring.from_sympy(S.sympify(serialized))==coefficient
                row.append([i+1,j+1,serialized])
            encoded.append(row)
        result[name]={'matrix_indices':'one-based','parameter_order':['a','b','c','d','z'],
                      'global_stabilizer_frame':encoded,
                      'generic_independence_minor':str(S.factor(frame_minor)),
                      'full_Lie_identities_zero':True,'full_Jacobi_zero':True,
                      'whole_family_G_orbit_upper_bound':20,
                      'whole_family_H_orbit_upper_bound':21}
    return result


def sample_certificates(terms):
    expected={'main':(20,21,26,27),'one':(20,21,24,28),'two':(20,21,24,28),
              'three':(20,21,24,27),'four':(21,22,24,26)}
    result={}
    for name,(values,parameters,sample) in branch_inputs().items():
        substitution=dict(zip(parameters,sample))
        x=[F(S.sympify(v).subs(substitution)) for v in values]
        q=value(terms,x);assert not any(P.linearized(q,q))
        if name=='main':
            from verify_mixed_pj_half_standard import SAMPLE_B
            assert q==from_B(SAMPLE_B)
        if name in ('one','two','three'):
            from verify_mixed_pj_half_standard import ADDITIONAL_WITNESSES
            assert q==from_B(ADDITIONAL_WITNESSES[name]['sample_B'])
        if name=='four':
            from verify_mixed_pj_half_four import FOUR_B
            assert q==from_B(FOUR_B)
        derivatives=[value(terms,x,[F(S.diff(v,s).subs(substitution)) for v in values]) for s in parameters]
        orbit=[P.sparse_column(P.lie_derivative(v,q)) for v in P.vectors]
        h=orbit+[P.sparse_column(q)]
        certificates=[exact_rank_certificate(cols) for cols in
                      [orbit,h,h+[P.sparse_column(v) for v in derivatives],
                       [P.sparse_column(P.linearized(q,b)) for b in P.B]]]
        ranks=[t['rank_Q'] for t in certificates];ranks[-1]=252-ranks[-1]
        assert tuple(ranks)==expected[name]
        assert P.bivector_pfaffian(q)
        result[name]={'parameters':sample,'positive_coordinates':[str(v) for v in x],
                      'G_orbit':certificates[0],'H_orbit':certificates[1],
                      'orbit_and_family':certificates[2],'Jacobi':certificates[3],
                      'full_tangent_dimension':ranks[-1],'rank_six':numeric_rank_witness(q)}
    return result


def compute():
    q,normalization=normal_form()
    data,tangent=tangent_data(q)
    terms,positive=positive_model(data)
    samples=sample_certificates(terms)
    main_stabilizer=main_family_stabilizer(terms)
    first_two_stabilizers=first_two_family_stabilizers(terms)
    return json.loads(json.dumps({'schema_version':1,'field':'Q',
        'normalization':normalization,'tangent':tangent,'positive_slice':positive,
        'branch_samples':samples,'main_family_stabilizer':main_stabilizer,
        'first_two_family_stabilizers':first_two_stabilizers,
        'standard_witness_sample_equality':True,
        'other_three_standard_samples_equality':True,
        'four_smooth_sample_equality':True,
        'full_local_component_classification_complete':False}))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: half; 23 full normal directions, 32 quadratic obstructions; '
          'complete reduced positive slice A7 + 3 A5 + determinantal fivefold')
