#!/usr/bin/env python3
"""Exact fifth-order initial relation proving dim_q(-1/2) Pois(Y5)=15.

This does NOT identify the full completed ideal or its branches. All 126
Euler directions and all 106 image directions are used. A finite polynomial
combination of genuine formal residuals has initial form x2^2*x5^3;
this suffices for the dimension bound, without any finite-jet stabilization.
"""
from argparse import ArgumentParser
from collections import deque
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_rho_strata as T
C,R,L,P,V,F=T.C,T.R,T.L,T.P,T.V,T.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_rho_zero_completion.json'

def encode(row):
    return [[list(m),str(c)] for m,c in sorted(row.items())]

def macaulay_witness(raw,degree=5):
    """Return an explicit lift of x2^2*x5^3 modulo m^6.

    Every pivot is built from an input row or a variable times an earlier
    pivot, then exact constant row operations. Back substitution produces
    polynomial multipliers of the ORIGINAL residual coefficient rows.
    """
    pivots={};nodes={};queue=deque();ordered=[]
    keys=list(raw);rows=list(raw.values())
    def add(row,seed):
        row={m:c for m,c in row.items() if len(m)<=degree};reductions=[]
        while row:
            m=min(row,key=lambda v:(len(v),v));a=row[m]
            if m not in pivots:
                pivots[m]={k:c/a for k,c in row.items()}
                nodes[m]=(seed,reductions,F(1)/a)
                ordered.append(m);queue.append(m);return
            L.accumulate(row,pivots[m],-a);reductions.append((m,a))
    for j,row in enumerate(rows):add(row,('raw',j))
    while queue:
        m=queue.popleft();row=pivots[m]
        if len(m)<degree:
            for i in range(7):
                add({tuple(sorted(mm+(i,))):c for mm,c in row.items() if len(mm)<degree},('mult',m,i))
    target={(2,2,5,5,5):F(1)};weights={}
    while target:
        m=min(target,key=lambda v:(len(v),v));a=target[m]
        assert m in pivots
        L.accumulate(target,pivots[m],-a)
        L.accumulate(weights.setdefault(m,{}),{():a},F(1))
    lift={}
    for m in reversed(ordered):
        if m not in weights:continue
        pp=weights.pop(m);seed,reductions,scale=nodes[m]
        if seed[0]=='raw':L.accumulate(lift.setdefault(seed[1],{}),pp,scale)
        else:
            _,parent,i=seed
            L.accumulate(weights.setdefault(parent,{}),{tuple(sorted(mm+(i,))):c for mm,c in pp.items()},scale)
        for prev,a in reductions:L.accumulate(weights.setdefault(prev,{}),pp,-a*scale)
    assert not weights
    check={}
    for j,pp in lift.items():
        for m,a in pp.items():
            for n,b in rows[j].items():
                if len(m)+len(n)<=degree:
                    L.accumulate(check,{tuple(sorted(m+n)):a*b},F(1))
    assert check=={(2,2,5,5,5):F(1)}
    witness=[[[keys[j][0],list(keys[j][1])],encode(pp)] for j,pp in sorted(lift.items()) if pp]
    return pivots,witness

def compute():
    E,_,_,lie=R.W.C.chart_model()
    base={i:F(str(c)) for i,c in C.family(S.Rational(-1,2)).items()}
    q=V.combine(base,E);assert not any(P.linearized(q,q))
    derivative=L.Span()
    for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(q,e)),i)
    assert len(derivative)==106
    normal_rows=[{125:1},{88:1,55:F(-1,2)},{99:1,86:-1},{104:1,86:-2},
      {77:1,52:1,19:F(-1,2),45:F(1,2),29:16},{93:1,62:-1},
      {41:1,23:1,13:-1,15:-1,10:1,26:16}]
    normal_rows=[{i:F(c) for i,c in r.items()} for r in normal_rows]
    old=json.loads((ROOT/'certificates/fivefold_rho_zero.json').read_text())
    assert [[[i,str(c)] for i,c in sorted(r.items())] for r in normal_rows]==old['normal_Euler_coordinates']
    normals=[V.combine(r,E) for r in normal_rows]
    terms={(i,):n for i,n in enumerate(normals)};residual={};stages=[]
    for degree in range(2,6):
        rhs={};previous=sorted(terms.items(),key=lambda z:(len(z[0]),z[0]))
        for ii,(m,left) in enumerate(previous):
            for n,right in previous[ii:]:
                if len(m)+len(n)!=degree:continue
                mon=tuple(sorted(m+n))
                L.accumulate(rhs.setdefault(mon,{}),P.sparse_column(P.linearized(left,right)),
                             F(1,2) if m==n else F(1))
        for mon,col in rhs.items():
            rem,lift=derivative.solve(col)
            for key,c in rem.items():residual.setdefault(key,{})[mon]=c
            if lift:terms[mon]=V.combine({i:-c for i,c in lift.items()},E)
        stages.append({'degree':degree,'image_series_monomials':len(terms)})
    pivots,witness=macaulay_witness(residual)
    assert len(pivots)==617 and sum(len(p) for _,p in witness)==116
    x=S.symbols('x0:7');a,b,c,d,e,f,g=x
    quadrics=[-2*a*e-4*a*f+b*b-4*c*c+12*d*d,
      a*e+2*a*f+b*c+2*b*d+2*c*c+2*c*d-4*d*d,a*d,
      b*e+2*b*f-4*d*f,c*e+2*c*f+4*d*f,d*e,(e+2*f)**2,e*g]
    cubic=g*(c*c-4*d*d);quintic=c*c*f**3
    gb=S.groebner(quadrics+[cubic,quintic],*x,order='grevlex',domain=S.QQ)
    assert len(gb.polys)==17
    # Equality here concerns the initial forms found by this truncated
    # multiplication closure, NOT the full formal initial ideal.
    initials=[]
    for mon,row in pivots.items():
        h=sum(S.Rational(str(v))*S.prod(x[i] for i in mm)
              for mm,v in row.items() if len(mm)==len(mon))
        assert gb.reduce(h)[1]==0
        initials.append(h)
    assert S.groebner(initials,*x,order='grevlex',domain=S.QQ).polys==gb.polys
    supports=[{i for i,v in enumerate(p.LM(order=gb.order).exponents) if v} for p in gb.polys]
    codimension=next(k for k in range(8) if any(all(set(cut)&sp for sp in supports)
                    for cut in combinations(range(7),k)))
    assert codimension==5
    planes=[{b:0,c:0,d:0,e:-2*f,g:0},{b:-2*c,d:0,e:0,f:0,g:0},
      {b:0,c:0,d:0,e:0,f:0},
      {a:0,b:-2*d,c:2*d,e:0,f:0},{a:0,b:2*d,c:-2*d,e:0,f:0},
      {a:0,b:-2*d,c:-2*d,e:0,f:0}]
    assert all(S.expand(p.as_expr().subs(z,simultaneous=True))==0 for z in planes for p in gb.polys)
    # A genuine two-parameter Poisson family gives the matching lower bound
    # independently of the classification of known global components.
    u,s=S.symbols('u s')
    family={55:-u,86:u,88:2*u*u,99:-u,103:S.Integer(8),119:S.Rational(-1,2),125:s}
    family_poly=V.combine(family,E)
    assert not any(S.expand(v) for v in P.sparse_column(P.linearized(family_poly,family_poly)).values())
    assert {i:F(str(v.subs({u:S.Rational(1,2),s:0}))) for i,v in family.items() if v.subs({u:S.Rational(1,2),s:0})}==base
    rank=L.Span()
    for i,v in enumerate(lie):rank.add(P.sparse_column(P.lie_derivative(v,q)),i)
    assert len(rank)==13
    for j,t in enumerate((u,s),15):
        r={i:F(str(S.diff(v,t).subs({u:S.Rational(1,2),s:0}))) for i,v in family.items()}
        rank.add(P.sparse_column(V.combine(r,E)),j)
    assert len(rank)==15
    return {'version':'v0.29','date':'2026-12-07','field':'Q',
      'base_parameter':'-1/2','full_Euler_dimension':126,'full_image_rank':106,
      'orbit_regular_factor_dimension':13,'normal_dimension':7,'formal_image_elimination_stages':stages,
      'truncation_order':5,'residual_coefficient_rows':len(residual),'truncated_Macaulay_rank':len(pivots),
      'quintic':'x2**2*x5**3','quintic_membership_modulo_m6_verified':True,
      'witness_original_residual_rows':len(witness),'witness_multiplier_terms':sum(len(p) for _,p in witness),
      'quintic_original_coefficient_multiplier_witness':witness,
      'necessary_initial_ideal_Groebner_basis':[str(p.as_expr()) for p in gb.polys],
      'necessary_initial_reduced_planes':[{str(k):str(v) for k,v in z.items()} for z in planes],
      'necessary_initial_dimension':2,'exact_Poisson_family':{str(i):str(v) for i,v in family.items()},
      'family_base_point':['1/2','0'],'family_plus_G_orbit_differential_rank':15,
      'full_local_dimension':15,'full_branch_decomposition_and_nonreduced_structure_undetermined':True,
      'no_finite_jet_stabilization_assumption':True}

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: genuine fifth-order relation x2^2*x5^3; full local dimension at q_-half is exactly 15.')
