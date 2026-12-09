#!/usr/bin/env python3
"""The qstar open-chart witness belongs to the existing first Sp component.

Version 0.50, 2026-12-10. All 126 Euler directions are retained. An explicit
Sp4 conjugacy moves p_a+N5 to a point of a polynomial two-parameter Poisson
family. At this point, the H orbit and family fill the full tangent space of
dimension 15. A second, entire-parameter Euler conjugacy identifies a line
of the family with the previously certified first Sp component. Torus
contraction then puts p_a and p_open on that same dimension-15 component.
This proves the local dimension lower bound 15, not the upper bound or the
complete local primary decomposition.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_open as O

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_qstar_open_components.json'
P,V,L,F=O.P,O.V,O.L,O.Q
CENTER={48:2,44:2,92:2,74:-4,112:4}
U={65:1,63:F(-1,2),60:-1,20:F(-1,2),32:F(1,2)}
VROW={92:1,81:-2,44:-1,49:-2,74:4}
W={33:F(1,2),96:F(1,2),63:F(-1,4),20:F(1,4),60:1}


def symrow(row):
    return {i:S.Rational(str(c)) for i,c in row.items()}


def actual_family(x,y):
    row={}
    for scalar,part in [(1,CENTER),(x,U),(y,VROW),(x*y,W)]:
        L.accumulate(row,part,scalar)
    return row


def first_conjugacy():
    return S.Matrix([
        [S.Rational(-1,2),0,0,0,S.Rational(-1,2)],
        [1,0,0,0,0],
        [0,0,1,0,0],
        [0,2,0,0,0],
        [0,1,0,1,0],
    ])


def full_ranks(row,E,lie,family_directions=()):
    row={i:F(c) for i,c in row.items() if c}
    q=V.combine(row,E)
    assert not any(P.linearized(q,q))
    ds,jc=O.compact_rank([P.sparse_column(P.linearized(q,e)) for e in E])
    orbit=[P.sparse_column(P.lie_derivative(f,q)) for f in lie]
    gs,gc=O.compact_rank(orbit)
    hs,hc=O.compact_rank(orbit+[P.sparse_column(q)])
    total,tc=O.compact_rank(orbit+[P.sparse_column(q)]+[
        P.sparse_column(V.combine(r,E)) for r in family_directions])
    return {'T_G_H_family_dimensions':[126-len(ds),len(gs),len(hs),len(total)],
            'full126_Jacobi_rank':jc,'full_G_orbit':gc,'full_H_orbit':hc,
            'full_H_plus_family':tc}


def compute():
    E,_,_,lie=O.G.C.C.chart_model()
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    q1=dict(O.AFFINE_POINT);L.accumulate(q1,O.NORMAL[5],F(1))
    g0=first_conjugacy()
    assert g0.T*omega*g0==omega and g0.det()==1
    O.G.A.equal(O.G.A.pullback(g0,symrow(q1),S.Integer(1)),symrow(CENTER))

    # The entire polynomial two-family, including the mixed correction.
    R=flint.fmpq_mpoly_ctx.get(('x','y'));x,y=R.gens()
    family=actual_family(x,y)
    assert not any(P.linearized(V.combine(family,E),V.combine(family,E)))
    tensors=[V.combine({i:F(c) for i,c in r.items()},E) for r in [CENTER,U,VROW,W]]
    for i,j in combinations_with_replacement(range(4),2):
        if (i,j) in [(0,3),(1,2)]:continue
        assert not any(P.linearized(tensors[i],tensors[j]))
    mixed=P.linearized(tensors[0],tensors[3])
    mixed2=P.linearized(tensors[1],tensors[2])
    assert all(not P.add(a,b) for a,b in zip(mixed,mixed2))
    rank0=full_ranks(CENTER,E,lie,[U,VROW])
    assert rank0['T_G_H_family_dimensions']==[15,13,13,15]
    row10=actual_family(F(1),F(0))
    dy=dict(VROW);L.accumulate(dy,W,F(1))
    rank10=full_ranks(row10,E,lie,[U,dy])
    assert rank10['T_G_H_family_dimensions']==[15,13,14,15]

    # Full Euler conjugacy of Psi(1,y) to Sp curve 1.
    sy=S.Symbol('y');source=actual_family(S.Integer(1),sy)
    source={i:S.Rational(str(c)) if not isinstance(c,S.Basic) else c for i,c in source.items()}
    small=S.Matrix([[2*S.I,-2*S.I],[1,1]])
    block=S.zeros(5);block[:2,:2]=small;block[3:5,3:5]=small.inv().T;block[2,2]=1
    weyl=S.eye(5);weyl[1,1]=weyl[4,4]=0;weyl[4,1]=1;weyl[1,4]=-1
    rho=S.sqrt(2)/8
    radical=S.diag(1,1,rho,1,1)
    g=block*weyl*radical
    assert block.T*omega*block==omega and weyl.T*omega*weyl==omega
    assert g.T*omega*g==omega and S.simplify(g.det()-rho)==0
    records=json.loads((ROOT/'certificates/fivefold_sp_geometry.json').read_text())
    sp=next(c for c in records['families'] if c['curve']==1)
    assert sp['component']=='C15_1_0Sp'
    ss=S.Symbol('s');parameter=(2-sy)/8;scalar=-4*S.I
    target={i:S.expand(scalar*S.sympify(c).subs(ss,parameter)) for i,c in sp['Euler_coordinates']}
    result=O.G.A.pullback(g,source,rho)
    O.G.A.equal(result,target)

    # The nonzero N5 line is a single G orbit, with p_a in its closure.
    t=S.Symbol('t',nonzero=True)
    torus=S.diag(1,t**2,t**-1,1,t**-2)
    expected=symrow(O.AFFINE_POINT)
    L.accumulate(expected,symrow(O.NORMAL[5]),t**-2)
    O.G.A.equal(O.G.A.pullback(torus,symrow(q1),t**-1),expected)
    assert torus.T*omega*torus==omega and S.simplify(torus.det()-t**-1)==0

    # Retain the existing all-Euler change from p_open to p_a explicitly.
    go=S.eye(5)
    go[1,1],go[1,4],go[4,1],go[4,4]=1,S.Rational(1,2),-1,S.Rational(1,2)
    O.G.A.equal(O.G.A.pullback(go,symrow(O.OPEN_POINT),S.Integer(1)),symrow(O.AFFINE_POINT))
    dependencies=[Path(__file__),Path(O.__file__),Path(O.G.__file__),
                  ROOT/'certificates/fivefold_sp_geometry.json']
    return {
        'version':'0.50','date':'2026-12-10','field':'Q and Q(i,sqrt(2)) for the conjugacy',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'p_open':O.G.encode(O.OPEN_POINT),'p_affine':O.G.encode(O.AFFINE_POINT),
        'line_direction_N5':O.G.encode(O.NORMAL[5]),'line_parameter_one':O.G.encode(q1),
        'first_Sp4_matrix':O.G.matrix_encode(g0),'center':O.G.encode(CENTER),
        'polynomial_family':'Psi(x,y)=center+x*U+y*V+x*y*W',
        'U':O.G.encode(U),'V':O.G.encode(VROW),'W':O.G.encode(W),
        'entire_two_parameter_Jacobi_checked':True,
        'all_polarized_identities_checked':True,
        'regular_center_full_ranks':rank0,'second_regular_witness_full_ranks':rank10,
        'Sp_conjugacy':{'source':'Psi(1,y)','small_GL2_matrix':O.G.matrix_encode(small),
                        'Weyl_matrix':O.G.matrix_encode(weyl),'radical_multiplier':str(rho),
                        'matrix':O.G.matrix_encode(g),'target_component':sp['component'],
                        'target_curve':1,'target_parameter':str(parameter),'Poisson_scalar':str(scalar),
                        'all_126_Euler_coefficients_checked':True},
        'line_torus':{'matrix':O.G.matrix_encode(torus),'rho':str(t**-1),
                      'entire_Euler_action':'p_a+N5 maps to p_a+t^(-2)*N5',
                      'p_a_in_orbit_closure_uses_manuscript_argument':True},
        'whole_family_saturation_is_existing_Sp1_component_uses_manuscript':True,
        'p_open_on_existing_Sp1_component':True,'full_local_dimension_lower_bound':15,
        'new_global_component_claimed':False,'full_local_upper_bound_claimed':False,
    }


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: exact polynomial 2-family, full regular dimension15 witnesses, all126 Sp1 conjugacy, torus contraction, p_open local dimension >=15.')

if __name__=='__main__':main()
