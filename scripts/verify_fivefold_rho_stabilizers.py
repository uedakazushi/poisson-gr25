#!/usr/bin/env python3
"""Full stabilizers of four dense fivefold Poisson orbits.

The scalar coordinate of the one-dimensional H-stabilizer Lie algebra is
normalized to one. Every full stabilizer element therefore CENTRALIZES its
trace-free G matrix. The complete centralizers, including the radical shear
at p0, are evaluated in all 126 Euler coordinates. Explicit nonzero
coefficients force the displayed tori and finite groups. Necessity uses the
algebraic-group argument in the manuscript; no finite group is inferred just
from the Lie algebra.
"""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
import json
import sympy as S
import verify_fivefold_cubic_thickness as C

R,L,P,V,F=C.R,C.L,C.P,C.V,C.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_rho_stabilizers.json'
PLUECKER=list(combinations(range(5),2))
COORDINATES=[{0:1},{1:1},{5:-1},{2:1},{3:1},{4:1},{5:1},{6:1},{7:1},{8:1}]
FOUR_INDEX={indices:i for i,indices in enumerate(C.FOURS)}


def pullback(matrix,row,rho):
    """Euler action for a representative preserving omega, with det=rho."""
    section=S.zeros(9)
    for i,ij in enumerate(C.SECTION_PAIRS):
        for k,kl in enumerate(PLUECKER):
            for j,c in COORDINATES[k].items():
                section[i,j]+=c*matrix.extract(ij,kl).det()
    result={}
    for index,coefficient in row.items():
        terms={():coefficient/rho**2}
        for i in C.FOURS[index]:
            next_terms={}
            for indices,value in terms.items():
                for j in range(9):
                    entry=section[i,j]
                    if not entry or j in indices:continue
                    target=tuple(sorted(indices+(j,)))
                    sign=(-1)**sum(k>j for k in indices)
                    next_terms[target]=next_terms.get(target,0)+sign*value*entry
            terms=next_terms
        for indices,value in terms.items():
            j=FOUR_INDEX[indices];result[j]=result.get(j,0)+value
    return {i:S.factor(c) for i,c in result.items() if S.cancel(c)!=0}


def equal(left,right):
    assert all(S.cancel(left.get(i,0)-right.get(i,0))==0
               for i in set(left)|set(right))


def encode(row):
    return [[i,str(c)] for i,c in sorted(row.items())]


def compute():
    rows={}
    rows['p3']=C.family(S.Integer(1));rows['p3'].update({35:S.Integer(2),67:S.Integer(1)})
    rows['p4']=C.family(S.Rational(3,2));rows['p4'][70]=S.Integer(1)
    rows['p_minus']=C.family(S.Integer(-1));rows['p_minus'].update(
        {91:S.Integer(1),42:S.Integer(-3),75:S.Rational(1,32),43:S.Rational(-1,16),73:S.Rational(1,16)})
    rows['p0']=C.family(S.Integer(-1));rows['p0'].update({106:S.Integer(1),90:S.Rational(1,32)})
    E,_,_,lie=R.W.C.chart_model();euler=L.Span()
    for i,e in enumerate(E):euler.add(P.sparse_column(e),i)
    expected={
        'p3':{15:F(1),12:F(1,3),13:F(2,3)},
        'p4':{15:F(1),12:F(1,2),13:F(1,2)},
        'p_minus':{15:F(1),12:F(2),13:F(-1)},
        'p0':{15:F(1),12:F(1)}}
    tangent_expected={'p3':16,'p4':15,'p_minus':15,'p0':17}
    report={}
    for name,row in rows.items():
        rational={i:F(str(c)) for i,c in row.items()};q=V.combine(rational,E)
        assert not any(P.linearized(q,q))
        derivative,orbit=L.Span(),L.Span()
        for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(q,e)),i)
        for i,field in enumerate(lie):
            remainder,coordinates=euler.solve(P.sparse_column(P.lie_derivative(field,q)))
            assert not remainder;orbit.add(coordinates,i)
        assert len(orbit)==15 and not orbit.relations
        orbit.add(rational,15)
        assert len(orbit)==15 and orbit.relations==[expected[name]]
        assert 126-len(derivative)==tangent_expected[name]
        diagonal=[expected[name].get(12,0),expected[name].get(13,0),0,
                  -expected[name].get(12,0),-expected[name].get(13,0)]
        report[name]={'representative':encode(row),'full_tangent':126-len(derivative),
                      'G_H_orbits':[15,15],'normalized_H_Lie_relation':encode(expected[name]),
                      'normalized_tracefree_G_diagonal':list(map(str,diagonal))}

    a,b,c,d,e,r,u,v,t=S.symbols('a b c d e rho u v t')
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    diagonal=S.diag(a,b,r,1/a,1/b)
    assert diagonal.T*omega*diagonal==omega
    for name in ['p3','p_minus']:
        output=pullback(diagonal,rows[name],r)
        assert S.cancel(output[55]+1/(2*a*b))==0
        assert S.cancel(output[103]-8/(a*b*r**2))==0
        if name=='p3':
            assert S.cancel(output[35]-2*a/(b**2*r))==0
            g=S.diag(t,t**2,1,1/t,1/t**2);scalar=t**3
            # rho^2=1 and a^2=b*rho; the central mu2 quotient sets rho=1.
            forcing=['rho^2=1','a^2=b*rho']
            Ggroup='mu3'
        else:
            assert S.cancel(output[91]-b/r)==0
            assert S.cancel(output[75]-b*r/32)==0
            g=S.diag(t**2,1/t,1,1/t**2,t);scalar=t
            forcing=['rho^2=1','a*b^2=rho']
            Ggroup='trivial'
        equal(pullback(g,rows[name],S.Integer(1)),{i:c/scalar for i,c in rows[name].items()})
        report[name].update({'all_centralizer_Euler_coefficients':encode(output),
                            'necessary_equations':forcing,'full_G_stabilizer':Ggroup,
                            'full_H_stabilizer':'Gm','H_scalar_character':str(scalar),
                            'H_matrix':[[str(x) for x in g.row(i)] for i in range(5)]})

    delta=a*d-b*c
    g=S.Matrix([[a,b,0,0,0],[c,d,0,0,0],[0,0,r,0,0],
                [0,0,0,d/delta,-c/delta],[0,0,0,-b/delta,a/delta]])
    assert (g.T*omega*g-omega).applyfunc(S.cancel)==S.zeros(5)
    output=pullback(g,rows['p4'],r)
    assert S.cancel(output[55]+1/(2*delta))==0
    assert S.cancel(output[103]-8/(r**2*delta))==0
    f=3*a*a*b-a*c*d+3*b*c*c;h=3*a*a*b+a*c*d+b*c*c
    assert S.cancel(output[69]+a*f/(3*delta**3))==0
    assert S.cancel(output[89]-2*a*h/(3*delta**3))==0
    assert S.expand(f+h-2*b*(3*a*a+2*c*c))==0
    assert S.cancel(output[70]-a*a*(3*a*a+2*c*c)/(3*delta**3))==0
    # E70 is delta^-1, hence a and 3a^2+2c^2 are nonzero.  E69=E89=0
    # then force b=0, followed by c=0.  E70 forces d^2=a^2.
    reduced={i:S.factor(x.subs({b:0,c:0})) for i,x in output.items()}
    assert S.cancel(reduced[70]-a/d**3)==0
    torus=[]
    for epsilon in [1,-1]:
        g=S.diag(t,epsilon*t,1,1/t,epsilon/t);scalar=epsilon*t*t
        equal(pullback(g,rows['p4'],S.Integer(1)),{i:c/scalar for i,c in rows['p4'].items()})
        torus.append({'epsilon':epsilon,'matrix':[[str(x) for x in g.row(i)] for i in range(5)],
                      'scalar':str(scalar)})
    generator=S.diag(S.I,-S.I,1,-S.I,S.I)
    assert generator**4==S.eye(5) and generator**2!=S.eye(5)
    equal(pullback(generator,rows['p4'],S.Integer(1)),rows['p4'])
    report['p4'].update({'all_centralizer_Euler_coefficients':encode(output),
                         'necessary_equations':['rho^2=1','b=c=0','d^2=a^2'],
                         'full_G_stabilizer':'mu4','full_H_stabilizer':'Gm times mu2',
                         'H_components':torus,'finite_generator_diagonal':list(map(str,generator.diagonal()))})

    # At p0 the zero eigenspace includes the radical: retain all two shears.
    g=S.Matrix([[a,0,0,0,0],[0,b,0,0,c],[0,u,r,0,v],
                [0,0,0,1/a,0],[0,d,0,0,e]])
    determinant=b*e-c*d
    preserved=g.T*omega*g-omega
    assert all(S.rem(x,determinant-1,b)==0 for x in preserved if x!=0)
    output=pullback(g,rows['p0'],r)
    assert S.cancel(output[72]-d*d*r/(32*a))==0
    # d=0 implies b*e=1; substitute b=1/e in the entire output.
    step={i:S.factor(x.subs(d,0).subs(b,1/e)) for i,x in output.items()}
    assert S.cancel(step[110]-e*e*(-32*c+v)/(32*a))==0
    assert S.cancel(step[55]-step[99]-e*e*u/(32*a))==0
    step={i:S.factor(x.subs({v:32*c,u:0})) for i,x in step.items()}
    assert S.cancel(step[119]+e/a)==0
    assert S.cancel(step[90]-e*e*r/(32*a))==0
    assert S.cancel(step[103]-8*e/(a*r*r))==0
    assert S.cancel(step[106]-e*(e+16*c)/(a*r))==0
    g=S.diag(t,1,1,1/t,1);scalar=t
    equal(pullback(g,rows['p0'],S.Integer(1)),{i:c/scalar for i,c in rows['p0'].items()})
    report['p0'].update({'all_centralizer_Euler_coefficients_before_SL2_relation':encode(output),
                        'centralizer_relation':'b*e-c*d=1',
                        'necessary_equations':['d=0','v=32*c','u=0','e*rho=1','rho^2=1','c=0'],
                        'full_G_stabilizer':'trivial','full_H_stabilizer':'Gm',
                        'H_scalar_character':'t','H_matrix':[[str(x) for x in g.row(i)] for i in range(5)]})

    # The unique nilpotent normal of p3 is fixed even by its full diagonal torus.
    normal=dict(C.ETA);normal.update({5:4,31:-4})
    section_weights=[sum(([1,2,0,-1,-2][i],[1,2,0,-1,-2][j])) for i,j in C.SECTION_PAIRS]
    normal_weights={i:sum(section_weights[j] for j in C.FOURS[i]) for i in normal}
    assert set(normal_weights.values())=={0}
    return {'version':'v0.28','date':'2026-12-07','field':'Q and rational function fields',
            'all_126_Euler_directions_used':True,'H_action_convention':'(g,s) acts by s*g^*',
            'all_H_stabilizers_centralize_normalized_Lie_generator':True,
            'projective_identification':'(Sp4 block,radical rho) modulo simultaneous -1',
            'representatives':report,'p3_normal_fixed_by_full_mu3':True,
            'p3_normal_Euler_coordinates':encode(normal),'p3_normal_diagonal_weights':encode(normal_weights),
            'all_nonzero_scalar_multiples_are_G_isomorphic':True,
            'full_group_necessity_uses_manuscript_centralizer_argument':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full G/H stabilizers mu3/Gm, mu4/(Gm x mu2), 1/Gm, 1/Gm.')
