#!/usr/bin/env python3
"""Global membership of all ten reduced formal branches at q_{-1/2}.

The two residual pinch surfaces map to the existing Sp-torus components;
the other four residual surfaces map to the four known T-torus axes.
The separate three full-ideal verifiers and the manuscript prove exhaustion.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_rho_zero as Z

T,C,R,L,P,V,F=Z.T,Z.C,Z.R,Z.L,Z.P,Z.V,Z.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_zero_exhaustion.json'


def section_action(matrix):
    pairs=list(combinations(range(5),2))
    projection=[{0:1},{1:1},{5:-1},{2:1},{3:1},{4:1},{5:1},{6:1},{7:1},{8:1}]
    action=S.zeros(9)
    for i,ij in enumerate(C.SECTION_PAIRS):
        for k,kl in enumerate(pairs):
            for j,v in projection[k].items():action[i,j]+=v*matrix.extract(ij,kl).det()
    return action


def transform(row,action):
    indices={v:i for i,v in enumerate(C.FOURS)};out={}
    for i,c in row.items():
        terms={():S.sympify(c)}
        for k in C.FOURS[i]:
            following={}
            for inds,v in terms.items():
                for j in range(9):
                    if j in inds or not action[k,j]:continue
                    ni=tuple(sorted(inds+(j,)))
                    following[ni]=following.get(ni,0)+v*action[k,j]*(-1)**sum(h>j for h in inds)
            terms=following
        for inds,v in terms.items():out[indices[inds]]=out.get(indices[inds],0)+v
    return {i:S.factor(S.cancel(v)) for i,v in sorted(out.items()) if S.cancel(v)}


def compute():
    old=json.loads((ROOT/'certificates/fivefold_rho_zero_torus.json').read_text())
    sp=json.loads((ROOT/'certificates/fivefold_zero_global.json').read_text())
    closed=json.loads((ROOT/'certificates/fivefold_zero_residual.json').read_text())
    opened=json.loads((ROOT/'certificates/fivefold_zero_b_open.json').read_text())
    families=[{int(i):S.sympify(c) for i,c in row.items()} for row in
              closed['polynomial_Euler_families']+opened['rho_and_three_Euler_families'][1:]]
    a,t,z=S.symbols('a t z');weights=T.weights([1,1,0,-1,-1],2)
    for row in families:
        for i,c in row.items():
            assert S.cancel(c.subs({a:a/z**2,t:t*z**2},simultaneous=True)-z**weights[i]*c)==0
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    gsp=S.Matrix(sp['Sp4_conjugation']);gt=S.Matrix(old['symplectic_conjugation'])
    assert gsp.T*omega*gsp==omega and gt.T*omega*gt==omega
    targets=[{int(i):S.sympify(c) for i,c in row.items()} for row in sp['curves']]
    d=S.Symbol('d');sp_records=[]
    for branch,w,target,parameter,scalar in [
        (0,2,0,a/(2*(1-a)),a-1),(3,3,2,a/(2*(1-3*a)),1-3*a)]:
        row={i:c.subs(t,1) for i,c in families[branch].items()}
        standard=transform(row,section_action(gsp))
        weyl=S.Matrix(sp['Weyl_representatives'][w])
        out=transform(standard,section_action(weyl))
        assert out.get(78,0)==0 and out.get(29,0)!=0
        for i in [19,45,52,62,77,82,93,95]:
            assert S.cancel(out.get(i,0)-scalar*S.sympify(targets[target].get(i,0)).subs(d,parameter))==0
        assert scalar.subs(a,0)!=0 and S.diff(parameter,a).subs(a,0)!=0
        sp_records.append({'branch':'ABCDEF'[branch],'t':1,'weyl':w,'target_R':target,
                           'target_parameter':str(parameter),'zero_character_scalar':str(scalar),
                           'nonzero_residual_character_coefficient':str(out[29])})

    point={i:S.Rational(c) for i,c in old['point_Euler_coordinates']}
    axis=S.Matrix([[0,-1,-1,-3],[1,1,3,11],[0,0,0,-2],[1,1,1,7]])
    t_records=[]
    for branch,tv,j,alpha,parameter in [
        (1,-4,0,1-8*a,-64*a/(1-8*a)),(2,4,2,1-16*a,-32*a/(1-16*a)),
        (4,4,1,1-4*a,16*a/(1-4*a)),(5,-4,3,1-20*a,-16*a/(1-20*a))]:
        row={i:c.subs(t,tv) for i,c in families[branch].items()}
        out=transform(row,section_action(gt));assert out[19]==alpha and out[103]==8
        bb,dd,ff,gg=axis[:,j]
        delta={45:-2*bb-dd+gg,52:bb,62:-ff,77:dd,82:-gg,93:ff,95:gg}
        expected={i:point.get(i,0)+parameter*delta.get(i,0) for i in set(point)|set(delta)}
        for i in set(out)|set(expected):
            if i!=103:assert S.cancel(out.get(i,0)/alpha-expected.get(i,0))==0
        assert alpha.subs(a,0)!=0 and S.diff(parameter,a).subs(a,0)!=0
        t_records.append({'branch':'ABCDEF'[branch],'t':tv,'target_axis':j,
                          'scalar':str(alpha),'axis_parameter':str(parameter)})

    E,_,_,lie=R.W.C.chart_model();samples=[]
    # The b-open samples are already independently checked by their verifier.
    for j,row in enumerate(families[:3]):
        assert C.exact_zero(P.linearized(V.combine(row,E),V.combine(row,E)))
        at={a:S.Rational(1,10),t:S.Rational(1,5)}
        qq=V.combine({i:F(str(c.subs(at))) for i,c in row.items()},E)
        derivative=L.Span();orbit=L.Span()
        for i,ee in enumerate(E):derivative.add(P.sparse_column(P.linearized(qq,ee)),i)
        for i,v in enumerate(lie):orbit.add(P.sparse_column(P.lie_derivative(v,qq)),i)
        assert len(derivative)==111 and len(orbit)==13
        orbit.add(P.sparse_column(qq),15);assert len(orbit)==14
        for k,v in enumerate([a,t],16):
            rr={i:F(str(S.diff(c,v).subs(at))) for i,c in row.items()}
            orbit.add(P.sparse_column(V.combine(rr,E)),k)
        assert len(orbit)==15
        samples.append({'branch':'ABC'[j],'a':'1/10','t':'1/5','full_tangent':15,
                        'G_H_orbit':[13,14],'family_plus_orbit_rank':15})
    return {'version':'v0.31','date':'2026-12-08','field':'Q',
      'input_certificates':['fivefold_zero_decomposition.json','fivefold_zero_residual.json',
                            'fivefold_zero_b_open.json','fivefold_rho_zero_torus.json','fivefold_zero_global.json'],
      'normal_torus_action':{'a':'z^-2*a','t':'z^2*t'},
      'all_six_full_families_equivariant':True,
      'Sp_membership':sp_records,'T_membership':t_records,
      'b_closed_generic_smooth_samples':samples,
      'formal_branch_grouping':{'rho':['rho'],'T1':['B'],'T2':['C'],'Tn':['E','F'],
                                'Sp1':['J--','J-+','A'],'Sp2':['J+-','D']},
      'exact_formal_branch_count_uses_manuscript_exhaustion':10,
      'exact_global_components_through_q0_uses_manuscript':6,
      'smooth_reduced_formal_branches':7,'pinch_reduced_formal_branches':3,
      'generic_lengths':[3,1,1,1,1,1,1,1,1,1],
      'full_Hilbert_Samuel_multiplicity_uses_associativity':15,
      'reduced_Hilbert_Samuel_multiplicity':13,
      'whole_nonreduced_ideal_and_embedded_primes_not_determined':True,
      'zero_resonance_exhaustion_adds_new_global_components':False}


if __name__=='__main__':
    ap=ArgumentParser(description=__doc__);ap.add_argument('--write',action='store_true');args=ap.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: all ten formal branches belong to exactly six known global components.')
