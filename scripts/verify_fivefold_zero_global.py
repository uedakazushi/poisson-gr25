#!/usr/bin/env python3
"""Two further full fivefold components from the three zero-resonance branches.

The full normalizer of the maximal Sp4 torus is used.  All 72 transporter
ideals are checked over Q, including the exclusions between the two
classes.  Generic stabilizer reduction and the component argument are
proved in the manuscript; no exhaustion of the resonance is claimed.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_rho_zero_torus as Z

T,C,R,L,P,V,F=Z.T,Z.C,Z.R,Z.L,Z.P,Z.V,Z.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_zero_global.json'
FIXED=[19,29,45,52,62,77,78,82,93,95]
ZERO_CHARACTER=[19,45,52,62,77,82,93,95]


def curves(d):
    return [
      {19:-d,29:-8,45:-d,52:2*d-1,62:d,77:1-2*d,82:-1,93:d,95:4*d+1},
      {19:-d,29:-8,45:-d,52:2*d-1,62:d,77:1-2*d,82:8*d-1,93:d,95:1-4*d},
      {19:d,29:-8,45:d,52:-2*d-1,62:-d,77:2*d+1,82:-1,93:3*d,95:4*d+1}]


def compute():
    d,t,e,r=S.symbols('d t e r');rows=curves(d)
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    g=S.Matrix([[1,0,0,0,-S.Rational(1,2)],
                [0,1,0,-S.Rational(1,2),0],[0,0,1,0,0],
                [0,1,0,S.Rational(1,2),0],[1,0,0,0,S.Rational(1,2)]])
    assert g.T*omega*g==omega
    pluecker=list(combinations(range(5),2))
    coords=[{0:1},{1:1},{5:-1},{2:1},{3:1},{4:1},{5:1},{6:1},{7:1},{8:1}]
    four_index={v:i for i,v in enumerate(C.FOURS)}

    def action(mat):
        act=S.zeros(9)
        for i,ij in enumerate(C.SECTION_PAIRS):
            for k,kl in enumerate(pluecker):
                for j,v in coords[k].items():act[i,j]+=v*mat.extract(ij,kl).det()
        return act

    def transform(row,act):
        out={}
        for i,c in row.items():
            terms={():S.sympify(c)}
            for k in C.FOURS[i]:
                new={}
                for inds,a in terms.items():
                    for j in range(9):
                        if j in inds or not act[k,j]:continue
                        ni=tuple(sorted(inds+(j,)))
                        new[ni]=new.get(ni,0)+a*act[k,j]*(-1)**sum(h>j for h in inds)
                terms=new
            for inds,c in terms.items():out[four_index[inds]]=out.get(four_index[inds],0)+c
        return {i:S.factor(S.cancel(c)) for i,c in sorted(out.items()) if S.cancel(c)!=0}

    local=json.loads((ROOT/'certificates/fivefold_zero_decomposition.json').read_text())
    for j,family in enumerate(local['regular_Euler_families']):
        family={int(i):S.sympify(c).subs(t,(1-4*d)/2 if j<2 else 2) for i,c in family.items()}
        actual=transform(family,action(g))
        assert set(actual)==set(rows[j])
        assert all(S.cancel(actual[i]-rows[j][i])==0 for i in actual)

    vector_weights=[(1,0,0),(0,1,0),(0,0,1),(-1,0,0),(0,-1,0)]
    section_weights=[tuple(vector_weights[i][k]+vector_weights[j][k] for k in range(3))
                     for i,j in C.SECTION_PAIRS]
    characters={i:tuple(sum(section_weights[j][k] for j in C.FOURS[i])-(2 if k==2 else 0)
                        for k in range(3)) for i in range(126)}
    assert [i for i,c in characters.items() if c[:2]==(0,0)]==FIXED
    assert [characters[i][2] for i in FIXED]==[0,-2,0,0,0,0,2,0,0,0]
    E,_,_,lie=R.W.C.chart_model();samples=[]
    for j,row in enumerate(rows):
        q=V.combine(row,E);assert C.exact_zero(P.linearized(q,q))
        assert C.exact_zero(P.lie_derivative(lie[12],q))
        assert C.exact_zero(P.lie_derivative(lie[13],q))
        at={i:F(str(S.sympify(c).subs(d,S.Rational(1,10)))) for i,c in row.items()}
        qq=V.combine(at,E);derivative=L.Span();orbit=L.Span()
        for i,ee in enumerate(E):derivative.add(P.sparse_column(P.linearized(qq,ee)),i)
        for i,v in enumerate(lie):orbit.add(P.sparse_column(P.lie_derivative(v,qq)),i)
        assert len(derivative)==111 and len(orbit)==13
        assert orbit.relations==[{12:F(1)},{13:F(1)}]
        orbit.add(P.sparse_column(qq),15);assert len(orbit)==14
        direction={i:F(str(S.diff(c,d))) for i,c in row.items() if S.diff(c,d)}
        orbit.add(P.sparse_column(V.combine(direction,E)),16);assert len(orbit)==15
        poisson_matrix=S.Matrix([[S.Rational(str(P.evaluate(P.entry(qq,i,j),[1,1,1,1,1,0])))
                                  for j in range(5)] for i in range(5)])
        minor=poisson_matrix[:4,:4].det()
        assert poisson_matrix.rank()==4 and minor==[S.Rational(256,625),S.Rational(256,625),S.Rational(576,625)][j]
        samples.append({'curve':j,'parameter':'1/10','full_tangent':15,
                        'G_H_orbits':[13,14],'H_plus_curve_rank':15,
                        'Poisson_rank':4,'chart_point':[1,1,1,1,1],'rank_four_minor':str(minor)})

    w1=S.zeros(5)
    for i,j in enumerate([1,0,2,4,3]):w1[j,i]=1
    w2=S.eye(5);w2[1,1]=w2[4,4]=0;w2[4,1]=1;w2[1,4]=-1
    weyl=[S.eye(5)]
    for w in weyl:
        for gen in [w1,w2]:
            ww=w*gen
            if not any(ww.applyfunc(abs)==a.applyfunc(abs) for a in weyl):weyl.append(ww)
    assert len(weyl)==8 and all(w.T*omega*w==omega for w in weyl)
    epsilon=S.diag(-1,-1,1,-1,-1)
    assert weyl[6]*weyl[6]==epsilon
    aa,bb=S.symbols('a b',nonzero=True)
    torus=S.diag(aa,bb,1,1/aa,1/bb)
    assert weyl[6]*torus*weyl[6].inv()==S.diag(1/bb,1/aa,1,bb,aa)
    split_lift=S.diag(-1,1,1,-1,1)*weyl[6]
    assert split_lift*split_lift==S.eye(5)
    maps=[{i:transform({i:1},action(w)) for i in FIXED} for w in weyl]
    records=[];dominant=[]
    for w,act in enumerate(maps):
        for j,row in enumerate(rows):
            out={}
            for i,c in row.items():
                for k,a in act[i].items():out[k]=out.get(k,0)+a*c
            for k,target in enumerate(rows):
                eq=[S.expand(out.get(i,0)-r*S.sympify(target.get(i,0)).subs(d,e))
                    for i in ZERO_CHARACTER]
                gb=S.groebner(eq,r,e,d,order='lex')
                rec={'weyl':w,'source':j,'target':k,'ideal':[str(p.as_expr()) for p in gb.polys]}
                records.append(rec)
                if not any(p.as_expr().free_symbols<={d} and p.as_expr()!=0 for p in gb.polys):
                    dominant.append(rec)
                    if w==0:wanted=[r-1,e-d];assert j==k
                    elif w==1:wanted=[r-4*d+1,(4*d-1)*e-d];assert {j,k}=={0,1}
                    elif w==6:wanted=[r+1,e-d];assert j==k and j<2
                    elif w==7 and j<2:wanted=[r+4*d-1,(4*d-1)*e-d];assert {j,k}=={0,1}
                    else:
                        assert w==7 and j==k==2
                        wanted=[r-4*d-1,(4*d+1)*e+d]
                    assert gb.polys==S.groebner(wanted,r,e,d,order='lex').polys
    assert len(dominant)==10
    assert {(a['source'],a['target']) for a in dominant}=={(0,0),(0,1),(1,0),(1,1),(2,2)}
    phi=-d/(4*d+1)
    assert S.cancel(phi.subs(d,phi)-d)==0
    assert S.cancel((4*d+1)*(4*phi+1)-1)==0
    assert S.cancel((phi/(2*phi+1))**2-(d/(2*d+1))**2)==0
    assert S.cancel((2*phi+1)*(4*d+1)-(2*d+1))==0
    for row in rows[:2]:
        assert transform(row,action(split_lift))=={i:-S.sympify(c) for i,c in row.items()}
    return {'version':'v0.30','date':'2026-12-07','field':'Q',
      'Sp4_conjugation':[[str(c) for c in row] for row in g.tolist()],
      'curves':[{str(i):str(c) for i,c in sorted(row.items())} for row in rows],
      'maximal_Sp4_torus_fixed_indices':FIXED,
      'fixed_characters':{str(i):list(characters[i]) for i in FIXED},
      'generic_smooth_samples':samples,
      'Weyl_representatives':[[[str(c) for c in row] for row in w.tolist()] for w in weyl],
      'Weyl_action_on_fixed_space':[{str(i):{str(k):str(c) for k,c in row.items()} for i,row in a.items()} for a in maps],
      'all_72_exact_transporter_ideals':records,'dominant_transporter_ideals':dominant,
      'global_saturation_classes_uses_manuscript_normalizer_proof':[[0,1],[2]],
      'generic_G_stabilizer_identity_component':'kernel(rho^2), maximal Sp4 torus',
      'generic_full_G_stabilizers':['maximal Sp4 torus','maximal Sp4 torus'],
      'generic_full_H_stabilizers':['maximal Sp4 torus semidirect mu2; (a,b) maps to (b^-1,a^-1)','maximal Sp4 torus'],
      'rational_quotients_G':['C(d,alpha^2)','C(d^2/(2*d+1)^2,(2*d+1)*alpha)'],
      'rational_quotients_H':['C(d)','C(d^2/(2*d+1)^2)'],
      'new_full_components':2,'dimension':15,'generic_multiplicity':1,
      'fivefold_component_lower_bound':17,
      'entire_zero_resonance_and_full_component_completions_not_exhausted':True}


if __name__=='__main__':
    ap=ArgumentParser(description=__doc__);ap.add_argument('--write',action='store_true');args=ap.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full Weyl transporters identify exactly two new dimension-15 components.')
