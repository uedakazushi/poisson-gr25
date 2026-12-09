#!/usr/bin/env python3
"""Projective Casimir fibers and normalization at the open witness.

2026-12-10 / v0.50. Exact chart identities and the finite normalization
algebra are checked over Q. Integrality, normality, the global incidence
description, and completeness of the conductor use the manuscript proof.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_qstar_open as O

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_qstar_open_pencil.json'
G,P,V=O.G,O.P,O.V


def poly(expression,coordinates):
    return S.expand(sum(S.Rational(str(coefficient))*
                        S.prod(x**power for x,power in zip(coordinates,monomial))
                        for monomial,coefficient in expression.items()))


def pluecker(matrix,i,j):
    return S.expand(matrix.extract([i,j],[0,1]).det())


def compute():
    a,b,c,d,e=S.symbols('a b c d e')
    coordinates=[a,b,c,d,e]
    E,_,_,_=G.C.C.chart_model()
    tensor=V.combine(O.AFFINE_POINT,E)
    bracket=S.Matrix(5,5,lambda i,j:poly(P.entry(tensor,i,j),coordinates))
    h=(b+e**2/2)/c
    assert all(S.cancel(z)==0 for z in bracket*S.Matrix([S.diff(h,x) for x in coordinates]))
    chart=S.Matrix([[a,b],[b,c],[d,e],[1,0],[0,1]])
    p={(i,j):pluecker(chart,i,j) for i,j in combinations(range(5),2)}
    eta=S.symbols('eta')
    q=p[2,3]**2-2*p[0,3]*p[3,4]+2*eta*p[1,3]*p[3,4]
    assert S.expand(q-(e**2+2*b-2*eta*c))==0
    pfaffians=[]
    for i,j,k,l in combinations(range(5),4):
        pfaffians.append(S.factor(bracket[i,j]*bracket[k,l]
                         -bracket[i,k]*bracket[j,l]+bracket[i,l]*bracket[j,k]))
    assert S.groebner(pfaffians,*coordinates,order='grevlex',domain=S.QQ)==S.groebner([c,b+e**2/2],*coordinates,order='grevlex',domain=S.QQ)
    assert bracket.subs({a:0,b:1,c:0,d:0,e:0}).rank()==4

    # A rank-four point on the second component p34=0 of the infinity fiber.
    g=S.zeros(5)
    for column,entries in enumerate([{4:-1},{0:1},{2:1},{1:1,2:1},{3:1}]):
        for row,value in entries.items():g[row,column]=value
    omega=S.zeros(5)
    omega[0,3]=omega[1,4]=1
    omega[3,0]=omega[4,1]=-1
    assert g.T*omega*g==omega and g.det()==1
    origin=chart.subs(dict.fromkeys(coordinates,0))
    point=g*origin
    assert pluecker(point,3,4)==0
    assert pluecker(point,2,3)==pluecker(point,1,3)==1
    transformed=G.A.pullback(g,{i:S.Rational(str(v)) for i,v in O.AFFINE_POINT.items()},S.Integer(1))
    transformed_tensor=V.combine({i:O.Q(str(v)) for i,v in transformed.items()},E)
    at_origin=S.Matrix(5,5,lambda i,j:poly(P.entry(transformed_tensor,i,j),coordinates).subs(dict.fromkeys(coordinates,0)))
    assert at_origin.rank()==4

    # Exact Grassmann chart at M0=<e0,e1>; e=d is imposed by omega.
    aa,bb,cc,dd,ff,uu=S.symbols('a b c d f u')
    local=S.Matrix([[1,0],[0,1],[aa,bb],[cc,dd],[dd,ff]])
    lp={(i,j):pluecker(local,i,j) for i,j in combinations(range(5),2)}
    assert lp[0,3]+lp[1,4]==0
    F=(aa*dd-bb*cc)**2-2*dd*(cc*ff-dd**2)
    assert S.expand(lp[2,3]**2-2*lp[0,3]*lp[3,4]-F)==0
    Delta=(aa*bb+ff)**2-bb**2*(aa**2+2*dd)
    normalization_relations=[
        uu**2-Delta,
        dd*uu-bb**2*cc+(aa*bb+ff)*dd,
        cc*uu-(aa*bb+ff)*cc+(aa**2+2*dd)*dd]
    gb=S.groebner(normalization_relations,uu,aa,bb,cc,dd,ff,order='lex')
    elimination=[f.as_expr() for f in gb.polys if not f.as_expr().has(uu)]
    basegb=S.groebner([F],aa,bb,cc,dd,ff,order='grevlex')
    assert elimination
    assert all(basegb.reduce(f)[1]==0 for f in elimination)
    assert S.groebner(elimination,aa,bb,cc,dd,ff,order='grevlex').reduce(F)[1]==0
    assert S.rem(S.cancel(normalization_relations[0].subs(uu,bb**2*cc/dd-(aa*bb+ff))*dd**2),F,cc)==0
    assert S.expand(Delta.subs(dd,0)-ff*(ff+2*aa*bb))==0

    vv,ww=S.symbols('v w')
    matrix=S.Matrix([[bb**2,ww,dd],[vv,aa**2+2*dd,cc]])
    minors=[S.expand(matrix[:,list(pair)].det()) for pair in combinations(range(3),2)]
    substitution={vv:aa*bb+ff+uu,ww:aa*bb+ff-uu}
    assert all(gb.reduce(S.expand(f.subs(substitution,simultaneous=True)))[1]==0 for f in minors)
    reverse={ff:(vv+ww)/2-aa*bb,uu:(vv-ww)/2}
    minor_gb=S.groebner(minors,aa,bb,cc,dd,vv,ww,order='grevlex')
    assert all(minor_gb.reduce(S.expand(f.subs(reverse,simultaneous=True)))[1]==0 for f in normalization_relations)
    variables=[aa,bb,cc,dd,vv,ww]
    jacobian=S.Matrix(minors).jacobian(variables)
    singular_sub={bb:0,dd:0,vv:0,ww:0}
    assert all(S.expand(jacobian.extract(rows,cols).det().subs(singular_sub))==0
               for rows in combinations(range(3),2) for cols in combinations(range(6),2))
    assert all(S.expand(f.subs(singular_sub))==0 for f in minors)

    # Incidence chart: ell has coordinate ratio c/d=z.
    z=S.symbols('z')
    incidence_d=z*ff-(aa-bb*z)**2/2
    assert S.expand(F.subs({cc:z*incidence_d,dd:incidence_d},simultaneous=True))==0
    # Quadric cone in P(H): x2^2+2*x0*x4; only isotropic ruling is <e0,e1>.
    x0,x1,x2,x4=S.symbols('x0 x1 x2 x4')
    cone=x2*x2+2*x0*x4
    assert [S.diff(cone,x) for x in [x0,x1,x2,x4]]==[2*x4,0,2*x2,2*x0]
    assert cone.subs({x0:0,x1:0,x2:1,x4:0})==1
    assert cone.subs({x2:0,x4:0})==0
    # The infinity linear forms yield square-zero rank-two self-adjoint maps.
    nilpotents={}
    W=[0,1,3,4]
    ow=omega.extract(W,W)
    for pair in [(1,3),(3,4)]:
        beta=S.zeros(5);beta[pair[0],pair[1]]=1;beta[pair[1],pair[0]]=-1
        operator=ow.inv()*beta.extract(W,W)
        assert operator.rank()==2 and operator**2==S.zeros(4)
        nilpotents[str(pair)]=[[str(x) for x in row] for row in operator.tolist()]
    return {
        'version':'v0.50','date':'2026-12-10',
        'affine_Casimir':str(h),'all_five_Casimir_equations':True,
        'projective_pencil':'p23^2-2*p03*p34+2*eta*p13*p34',
        'finite_affine_fiber':str(q),'five_affine_Pfaffians':list(map(str,pfaffians)),
        'infinity_components':['p13=0','p34=0'],
        'infinity_rank_four_witnesses_checked':True,
        'boundary_witness_matrix':[[str(x) for x in row] for row in g.tolist()],
        'infinity_nilpotent_selfadjoint_operators':nilpotents,
        'finite_leaf_closure_degree':10,'finite_leaf_closure_canonical_class':'-2H',
        'incidence_base':'quadric cone x2^2+2*x0*x4=0 in P(H)',
        'incidence_rank_three_bundle':'ell_perp/ell',
        'only_positive_dimensional_fiber':'P1 over M0=<e0,e1>',
        'normalization_global':'Stein factor of the normal projective incidence variety',
        'local_fiber_equation':str(S.expand(F)),
        'normalization_generator_relations':list(map(str,normalization_relations)),
        'normalization_Groebner_basis':list(map(str,gb)),
        'normalization_elimination_agrees_with_F':True,
        'normalization_determinantal_matrix':[[str(x) for x in row] for row in matrix.tolist()],
        'normalization_minors':list(map(str,minors)),
        'normalization_singular_support':['b','d','v','w'],
        'conductor_on_M0_chart':['c','d'],
        'conductor_reverse_inclusion_uses_nonsquare':str(ff*(ff+2*aa*bb)),
        'normalization_at_M0_Cohen_Macaulay_type':2,
        'canonical_degree_on_exceptional_P1':-3*(-1)-2,
        'normalization_not_Q_Gorenstein_at_contraction_point':'smallness and K_Z.C=1',
        'proof_scope':'normality, conductor equality, global Stein factor and leaf closure use manuscript proofs; no full projective leaf stratification'}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    data=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:assert data==json.loads(CERTIFICATE.read_text())
    print('PASS: global open-point Casimir pencil; nonnormal finite fibers; exact normalization chart and conductor; two infinity leaf closures.')


if __name__=='__main__':main()
