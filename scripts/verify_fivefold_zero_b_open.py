#!/usr/bin/env python3
"""Full d=0,b!=0 fibre at q_{-1/2}: a triple rho branch and three reduced branches.

Every row of the 23-variable quadratic model is retained.  The only
discarded factors are b and units at the origin.  The manuscript supplies
the completion, Chinese-remainder and closure arguments.
"""
from argparse import ArgumentParser
from pathlib import Path
import hashlib
import json
import sympy as S
from flint import fmpq_mat
import verify_fivefold_zero_decomposition as Z

T,C,R,L,P,V,F=Z.T,Z.C,Z.R,Z.L,Z.P,Z.V,Z.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_zero_b_open.json'


def compute(verbose=False):
    source=ROOT/'certificates/fivefold_rho_zero.json'
    old=json.loads(source.read_text())
    x=S.symbols('x0:7');y=S.symbols('y0:16');variables=x+y
    raw=[sum(S.Rational(c)*S.prod(variables[i] for i in m) for m,c in row)
         for row in old['fixed_slice_quadratic_generators']]
    Z.check_d_zero_factor(raw,x,y)
    initial={x[3]:0,y[15]:0,y[14]:0,y[12]:0,y[5]:-y[2],
             y[11]:0,y[13]:0,y[4]:-y[8]}
    polys=[S.expand(p.subs(initial,simultaneous=True)) for p in raw]
    origin=dict.fromkeys(variables,0);b=x[1]

    def removable(p):
        return p==b or p.subs(origin)!=0

    def primitive(p):
        numerator=S.cancel(p).as_numer_denom()[0]
        if not numerator:return S.S.Zero
        return S.expand(S.prod(f**k for f,k in S.factor_list(numerator)[1]
                               if not removable(f)))

    def clean(rows):
        rows=list(dict.fromkeys(p for p in map(primitive,rows) if p))
        vv=sorted(set().union(*(p.free_symbols for p in rows)),key=str)
        data=[S.Poly(p,*vv).terms() for p in rows]
        mon=sorted(set(m for rr in data for m,c in rr),key=lambda m:(-sum(m),m))
        pos={m:i for i,m in enumerate(mon)};mat=fmpq_mat(len(rows),len(mon))
        for i,rr in enumerate(data):
            for m,c in rr:mat[i,pos[m]]=str(c)
        reduced,rank=mat.rref()
        rows=[sum(S.Rational(str(reduced[i,j]))*S.prod(v**k for v,k in zip(vv,m))
                  for j,m in enumerate(mon) if reduced[i,j]) for i in range(rank)]
        return list(dict.fromkeys(p for p in map(primitive,rows) if p))

    steps=[];eliminations=[]
    for iteration in range(12):
        polys=clean(polys)
        vv=sorted(set().union(*(p.free_symbols for p in polys)),key=str)
        options=[]
        for v in vv:
            for j,p in enumerate(polys):
                coefficient=p.coeff(v);remainder=S.expand(p-coefficient*v)
                if not coefficient or coefficient.has(v) or remainder.has(v):continue
                if all(removable(f) for f,k in S.factor_list(coefficient)[1]):
                    score=int(3*S.count_ops(coefficient)+S.count_ops(remainder))
                    score+=1000*(not str(v).startswith('y'))
                    options.append((score,len(p.free_symbols),str(v),j,coefficient,remainder))
        if not options:break
        _,_,name,j,coefficient,remainder=min(options)
        v=next(v for v in vv if str(v)==name);solution=S.factor(-remainder/coefficient)
        eliminations.append((v,solution))
        steps.append({'variable':name,'solution':str(solution),
                      'invertible_coefficient':str(S.factor(coefficient)),
                      'equations_before':len(polys)})
        polys=[p.subs(v,solution) for k,p in enumerate(polys) if k!=j]
        if verbose:print('exact b-open elimination',name,len(polys),flush=True)
    assert [str(v) for v,s in eliminations]==[
        'y9','y8','y10','y0','y7','y1','y2','y3','y6','x1','x5']
    assert len(polys)==5
    a,c,e,g=x[0],x[2],x[4],x[6];u=4*c-1
    Q=2*a*a*g+c*c*u
    H=(4*a*a*e*e*g-4*a*c*e*g+8*c**3*e*e-3*c**3*g
       -10*c*c*e*e+4*c*c*g+2*c*e*e-c*g)
    assert S.expand(polys[-1]-g*Q)==0
    for p in polys[1:]:
        quotient=S.cancel(p/(g*Q));assert S.denom(quotient)==1
    quotient=S.cancel((polys[0]-16*e*u**4*H)/(g*Q))
    assert S.denom(quotient)==1
    assert S.factor(H.subs(g,0))==2*c*(c-1)*(4*c-1)*e*e
    L1=2*a*e-3*c*c+c;L2=2*a*e+c*c-c
    assert S.cancel(H.subs(g,-c*c*u/(2*a*a))+c*u*L1*L2/(2*a*a))==0
    # Reconstruct the two normal coordinates eliminated after all nine images.
    back=dict(reversed(eliminations[-2:]))
    f_solution=back[x[5]]
    b_solution=S.factor(back[x[1]].subs(x[5],f_solution))
    assert S.cancel(f_solution+a*g/u+e/2)==0
    assert S.cancel(b_solution-2*Q/u+2*c)==0

    A,t=S.symbols('a t')
    base={i:S.Rational(c) for i,c in old['base_Euler_coordinates']}
    normals=[{i:S.Rational(c) for i,c in row} for row in old['normal_Euler_coordinates']]
    normal_inputs=[{x[0]:A,x[2]:t,x[3]:0,x[4]:0,x[6]:0}]
    for ee in [0,(3*A*t*t-t)/2,(t-A*t*t)/2]:
        normal_inputs.append({x[0]:A,x[2]:A*t,x[3]:0,x[4]:S.sympify(ee),
                              x[6]:t*t*(1-4*A*t)/2})
    families=[]
    for env in normal_inputs:
        for v,s in reversed(eliminations):
            env[v]=S.factor(S.cancel(s.subs(env,simultaneous=True)))
        env.update({y[15]:0,y[14]:0,y[12]:0,y[5]:-env[y[2]],
                    y[11]:0,y[13]:0,y[4]:-env[y[8]]})
        assert all(S.cancel(p.subs(env,simultaneous=True))==0 for p in raw)
        row={i:base.get(i,0)+sum(env[v]*n.get(i,0) for v,n in zip(x,normals))
             for i in old['fixed_Euler_indices']}
        for v,i in zip(y,old['fixed_image_indices']):row[i]+=env[v]
        row={i:S.factor(S.cancel(c)) for i,c in row.items() if S.cancel(c)}
        assert all(S.denom(c).subs({A:0,t:0})!=0 for c in row.values())
        families.append(row)
    E,_,_,lie=R.W.C.chart_model();samples=[]
    for j,row in enumerate(families):
        assert C.exact_zero(P.linearized(V.combine(row,E),V.combine(row,E)))
        if j==0:continue
        point={A:S.Rational(1,10),t:S.Rational(1,5)}
        qq=V.combine({i:F(str(c.subs(point))) for i,c in row.items()},E)
        derivative=L.Span();orbit=L.Span()
        for i,ee in enumerate(E):derivative.add(P.sparse_column(P.linearized(qq,ee)),i)
        for i,v in enumerate(lie):orbit.add(P.sparse_column(P.lie_derivative(v,qq)),i)
        assert len(derivative)==111 and len(orbit)==13
        relations=list(orbit.relations);orbit.add(P.sparse_column(qq),15)
        assert len(orbit)==14
        for k,v in enumerate([A,t],16):
            rr={i:F(str(S.diff(c,v).subs(point))) for i,c in row.items()}
            orbit.add(P.sparse_column(V.combine(rr,E)),k)
        assert len(orbit)==15
        samples.append({'branch':j,'a':'1/10','t':'1/5','full_tangent':15,
                        'G_H_orbit':[13,14],'family_plus_orbit_rank':15,
                        'Lie_relations':[[[i,str(c)] for i,c in sorted(rr.items())]
                                         for rr in relations]})
    return {'version':'v0.31','date':'2026-12-08','field':'Q',
      'input_certificate':'fivefold_rho_zero.json',
      'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
      'scope':'full ideal specialized to d=0 and localized at b and origin units',
      'elimination_steps':steps,'remaining_variables':['a','c','e','g'],
      'short_ideal':['g*Q','e*H'],
      'Q':str(Q),'H':str(H),'b':str(b_solution),'f':str(f_solution),
      'all_five_remaining_generators_verified_equal_to_short_ideal':True,
      'rho_factor':'e^3 on g=0; b=2c(c-1)',
      'Q_factor':'e*(2*a*e-3*c^2+c)*(2*a*e+c^2-c)',
      'CRT_and_formal_closure_arguments':'manuscript thm:fivefold-zero-ten-branches',
      'rho_and_three_Euler_families':[{str(i):str(c) for i,c in row.items()} for row in families],
      'family_parameters':['a','t'],'all_family_Jacobi_zero':True,
      'generic_smooth_samples':samples,
      'entire_zero_resonance_thickness_not_determined':True}


if __name__=='__main__':
    ap=ArgumentParser(description=__doc__);ap.add_argument('--write',action='store_true')
    ap.add_argument('--verbose',action='store_true');args=ap.parse_args();result=compute(args.verbose)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full b-open fibre is a triple rho branch and three reduced branches.')
