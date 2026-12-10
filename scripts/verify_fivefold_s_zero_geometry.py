#!/usr/bin/env python3
"""Rational Darboux coordinates and the full center of the C18 family.

2026-12-11 / v0.60. Exact identities on (t+1)(t-cu) != 0.
The explicit open in Y5 is z(rz-sy) != 0 in the p34 chart.
No projective-boundary leaf classification or global isomorphism is claimed.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_s_zero_component as Z

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/fivefold_s_zero_geometry.json'
t, a, b, c, d, u = Z.PARAMETERS
x, y, z, r, s = S.symbols('x y z r s')
X, Y, R, W, Q = S.symbols('X Y R W Q')
delta = t-c*u
k = d/(t+1)
poly = u*W**2+(t+1)*W+c
aa = u*W+t
bb = u*W+1


def clean(q):
    return S.factor(S.cancel(q))


def bracket(f, g, matrix, variables):
    df = [S.diff(f, v) for v in variables]
    dg = [S.diff(g, v) for v in variables]
    return clean(sum(matrix[i,j]*(df[i]*dg[j]-df[j]*dg[i])
                     for i,j in combinations(range(len(variables)), 2)))


def compute():
    E, _, _, lie = Z.B.O.G.C.C.chart_model()
    tensor = Z.V.combine(Z.family(), E)
    original = [x,y,z,r,s]
    full = S.zeros(5)
    for (i,j), coefficients in zip(Z.P.pairs, tensor):
        if j == 5:
            assert not coefficients
            continue
        f = clean(sum(co*S.prod(original[k]**m[k] for k in range(5))
                      for m,co in coefficients.items()))
        full[i,j],full[j,i] = f,-f
    new = [x-y*y/z,y/z,r-s*y/z,s/z,1/z]
    variables = [X,Y,R,W,Q]
    inverse = {x:X+Y*Y/Q,y:Y/Q,z:1/Q,r:R+W*Y/Q,s:W/Q}
    assert [clean(v.subs(inverse,simultaneous=True)) for v in new] == variables
    expected = S.zeros(5)
    entries = {
        (0,1):(1-t)*R*X, (0,2):u*R**3,
        (0,3):R**2*bb, (1,2):R**2*aa, (1,3):R*poly,
        (2,3):S.Integer(0),
        (0,4):(t-1)*W*X-d*X-R*Y*(1+k*u),
        (1,4):b-a*X-Y*(W+c+d+k*u*W),
        (2,4):R*((W-k)*aa-k),
        (3,4):(W-k)*poly-a*R,
    }
    for (i,j),f in entries.items():
        expected[i,j],expected[j,i]=f,-f
    for i,j in combinations(range(5),2):
        actual=bracket(new[i],new[j],full,original)
        moved=clean(actual.subs(inverse,simultaneous=True))
        assert clean(moved-expected[i,j])==0,(i,j)
    four=expected[:4,:4]
    pf=clean(four[0,1]*four[2,3]-four[0,2]*four[1,3]+four[0,3]*four[1,2])
    assert pf==R**4*delta
    pR=poly*X/(delta*R**3)-bb*Y/(delta*R**2)
    pW=-aa*X/(delta*R**2)+u*Y/(delta*R)
    canonical=[R,pR,W,pW]
    standard=S.zeros(4);standard[0,1]=standard[2,3]=1
    standard[1,0]=standard[3,2]=-1
    for i,j in combinations(range(4),2):
        assert bracket(canonical[i],canonical[j],four,variables[:4])==standard[i,j]
    pr,pw,h=S.symbols('pr pw h')
    inverse_xy={X:-u*R**3*pr-bb*R**2*pw,
                Y:-aa*R**2*pr-poly*R*pw}
    assert clean(pR.subs(inverse_xy,simultaneous=True)-pr)==0
    assert clean(pW.subs(inverse_xy,simultaneous=True)-pw)==0
    vR=expected[2,4];vW=expected[3,4]
    H0=clean(vR*pR+vW*pW)
    residues=[clean(expected[i,4]-bracket(variables[i],H0,four,variables[:4]))
              for i in range(4)]
    assert residues==[0,b,0,0]
    correction=-b*bb/(delta*R)
    assert [bracket(v,correction,four,variables[:4]) for v in variables[:4]]==residues
    Hamiltonian=clean(H0+correction)
    casimir=Q-Hamiltonian
    # Since {f,Q}={f,H} for all four generators and H is Q-independent,
    # Q-H commutes with the four generators and with Q itself.
    assert clean(sum(S.diff(Hamiltonian,variables[i])*expected[i,4] for i in range(4)))==0
    canonical_H=vR*pr+vW*pw-b*bb/(delta*R)
    assert clean(Hamiltonian.subs(inverse_xy,simultaneous=True)-canonical_H)==0
    plA=x*z-y*y;plB=x*s-y*r;plC=r*z-s*y
    numerator=(delta*plC*(r-k*y)-a*plC*(u*plB+t*plA)
               +k*((u*s+z)*plB+(t*s+c*z)*plA)+b*plC*(u*s+z))
    pencil=clean(numerator/(delta*plC**2))
    assert clean(pencil.subs(inverse,simultaneous=True)-casimir)==0
    vf=[sum(co*S.prod(original[k]**m[k] for k in range(5))
             for m,co in vv.items()) for vv in lie[5][:5]]
    action=[clean(sum(vf[j]*S.diff(f,original[j]) for j in range(5))) for f in new]
    assert action==[0,0,0,0,1]
    sources=[Path(__file__),Path(Z.__file__)]
    return {
      'date':'2026-12-11','version':'v0.60','field':'Q(t,a,b,c,d,u)',
      'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
      'parameter_open':'(t+1)*(t-c*u) != 0',
      'chart_open':'z*(r*z-s*y) != 0 in the original p34 chart',
      'all_Euler_family_used':Z.encode(Z.family()),
      'straightened_coordinates':list(map(str,new)),
      'inverse_chart':{str(k):str(v) for k,v in inverse.items()},
      'all_ten_chart_brackets':{f'{i},{j}':str(v) for (i,j),v in entries.items()},
      'four_variable_Pfaffian':str(pf),
      'canonical_momenta':[str(pR),str(pW)],
      'canonical_inverse_X_Y':{str(k):str(v) for k,v in inverse_xy.items()},
      'canonical_four_by_four_matrix':[[int(v) for v in row] for row in standard.tolist()],
      'Q_derivation_base_velocities':[str(vR),str(vW)],
      'linear_cotangent_Hamiltonian_residue':list(map(str,residues)),
      'rational_correction':str(correction),
      'Hamiltonian_in_canonical_coordinates':str(canonical_H),
      'Casimir_in_straightened_coordinates':str(casimir),
      'Casimir_original_chart_quadratic_Plucker_numerator':str(numerator),
      'Casimir_original_chart_denominator':str(delta*plC**2),
      'quadratic_Plucker_pencil_identity_checked':True,
      'all_generator_Casimir_brackets_zero':True,
      'full_rational_center':'C(h), h=Q-H',
      'birational_Poisson_model':'C(R,pr,W,pw,h), {R,pr}={W,pw}=1',
      'entire_explicit_open_model':'R != 0 and h+H(R,W,pr,pw) != 0',
      'restricted_symplectic_leaves':'connected fibers h=lambda, for every lambda in C',
      'each_finite_fiber_nonempty_and_rational':True,
      'rank_on_entire_explicit_open':4,
      'U41_straightened_velocity':list(map(str,action)),
      'U41_action_on_Casimir':'h -> h+v',
      'scope':{'full_projective_boundary_classification':False,
               'parameter_delta_zero_classification':False,
               'global_G_or_H_isomorphism_classification':False,
               'formal_proof_assistant_used':False},
    }


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: C18 full rational center, two rational Darboux pairs, open leaf fibers, U41 translation')


if __name__=='__main__':main()
