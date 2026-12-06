#!/usr/bin/env python3
"""Exact full-component membership of all four cube-modular affine strata.

All curves are verified in the original 128 Jacobi equations, over Q with
their parameters.  Full tangent/orbit ranks identify the cubic target by
the complete cubic classification.  An affine component is captured only
after a dense actual group orbit or family of the required dimension has
been verified.  No truncated normal cone is used as a membership test.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S

import verify_fourfold_R1_membership as R
import verify_fourfold_affine_components as A

F,L,P,Q=R.F,R.L,R.P,R.Q
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fourfold_affine_cube_membership.json'

# (Euler index, coefficient, parameter exponent).  This complete list is
# the polynomial input, not a numerical interpolation of a formal arc.
MINUS_TERMS=[
    (0,'13522432/3',11),(2,'-8253952/3',10),(3,'82432',8),
    (4,'-3186176/3',9),(5,'448/3',6),(6,'-31962112/3',10),
    (7,'2766638/3',8),(8,'20426/3',6),(9,'349468/3',7),
    (10,'4963/6',4),(11,'9683968/3',9),(12,'-11264/3',7),
    (13,'809984/3',8),(14,'3456',5),(15,'12340/3',5),
    (16,'-24094/3',6),(17,'47',3),(18,'-898/3',4),(19,'-5',1),
    (20,'101/6',2),(21,'-1430016',9),(22,'275282/3',7),
    (23,'1554',5),(24,'6860',6),(25,'63',3),(26,'1551872/3',8),
    (27,'-6656/3',6),(28,'180736/3',7),(29,'1472/3',4),
    (30,'964',4),(31,'-4598',5),(32,'-17/6',2),(33,'-254/3',3),
    (35,'3',1),(36,'-4270/3',6),(37,'182/3',4),(38,'-3868/3',5),
    (39,'-1/6',2),(40,'-35/3',2),(41,'197',3),(43,'1',1),
    (46,'52/3',3),(47,'-158/3',4),(49,'-2/3',2),
]


MINUS_ADDITIONAL_TERMS=[[[0, '464763904/81', 11], [2, '271225856/81', 10], [3, '-146432/9', 8], [4, '14744576/27', 9], [5, '-200288/27', 6], [6, '-280766464/81', 10], [7, '766645352/2187', 8], [8, '-3167384/243', 6], [9, '116245184/729', 7], [10, '-4697/6', 4], [11, '56748032/27', 9], [12, '-47104/3', 7], [13, '3356672/9', 8], [14, '-31936/9', 5], [15, '-518240/81', 5], [16, '4907672/81', 6], [17, '-20753/81', 3], [18, '16328/27', 4], [19, '-5', 1], [20, '409/54', 2], [21, '-14001152/27', 9], [22, '26646136/729', 7], [23, '-164296/81', 5], [24, '5294080/243', 6], [25, '-7997/81', 3], [26, '2917376/9', 8], [27, '-3072', 6], [28, '183296/3', 7], [29, '-416', 4], [30, '-31072/27', 4], [31, '268744/27', 5], [32, '-1513/54', 2], [33, '1048/9', 3], [35, '3', 1], [36, '2441560/243', 6], [37, '-3112/27', 4], [38, '159424/81', 5], [39, '-169/54', 2], [40, '65/27', 2], [41, '-15383/81', 3], [43, '1', 1], [46, '-224/9', 3], [47, '1496/9', 4], [49, '8/3', 2]], [[7, '10/729', 8], [8, '-10/81', 6], [9, '20/243', 7], [10, '19/54', 4], [15, '-20/27', 5], [16, '10/27', 6], [17, '215/81', 3], [18, '10/9', 4], [19, '-5', 1], [20, '349/54', 2], [22, '10/243', 7], [23, '-10/27', 5], [24, '20/81', 6], [25, '23/81', 3], [30, '-20/9', 4], [31, '10/9', 5], [32, '95/54', 2], [33, '10/3', 3], [35, '3', 1], [36, '-10/81', 6], [37, '10/9', 4], [38, '-20/27', 5], [39, '-1/54', 2], [40, '-19/27', 2], [41, '29/81', 3], [43, '1', 1], [46, '-20/3', 3], [47, '10/3', 4], [49, '10', 2]]]


def specialize(row, substitutions):
    return {i:Q(str(R.rational(a).subs(substitutions))) for i,a in row.items()
            if R.rational(a).subs(substitutions)}


def ranks(basis,fields,row):
    q=F.linear_combination(basis,{i:Q(str(a)) for i,a in row.items()})
    assert not any(P.linearized(q,q))
    orbit=[P.sparse_column(P.lie_derivative(f,q)) for f in fields]
    return [56-L.rank([P.sparse_column(P.linearized(q,b)) for b in basis]),
            L.rank(orbit),L.rank(orbit+[P.sparse_column(q)])]


def weight_check(actions,row,t,cocharacter,denominator):
    """A rational cocharacter becomes integral after a finite cover of Gm."""
    scalar,h,z=map(R.rational,cocharacter)
    weights={}
    for i,a in row.items():
        assert not(set(actions[6][i])-{i}) and not(set(actions[7][i])-{i})
        weight=scalar+h*actions[6][i].get(i,0)+z*actions[7][i].get(i,0)
        polynomial=S.Poly(a,t)
        for (exponent,),_ in polynomial.terms():assert weight==denominator*exponent
        weights[str(i)]=str(weight/denominator)
    return weights


def horizontal(basis,span,fields,actions,original):
    r,t=S.symbols('r t')
    q={34:r,51:-S.Rational(1,6),52:-S.Rational(1,3)}
    eta={14:S.Rational(1,18),15:-S.Rational(1,9),31:-S.Rational(2,9),
         38:-S.Rational(1,9),23:-r}
    curve=dict(q)
    for i,a in eta.items():curve[i]=t*a
    assert not any(R.Z.G7.equations_in_coordinates(original,curve))
    R.equal_rows(R.exponential(eta,actions[0],1/t),
                 {i:S.cancel(a/t) for i,a in curve.items()})
    p=specialize(q,{r:2});q0=F.linear_combination(basis,p)
    columns=[P.sparse_column(P.lie_derivative(f,q0)) for f in fields]
    assert L.rank(columns)==6
    assert L.rank(columns+[P.sparse_column(basis[34])])==7
    # Generic constants and the second plane parameter are removable by
    # actual e and translation actions; the rank above proves density.
    e={}
    for i,a in q.items():
        for j,b in actions[4][i].items():e[j]=S.expand(e.get(j,0)+a*b)
    assert e=={50:2*r+S.Rational(1,6)}
    assert all(A.degree(basis[i])<=2 for i in eta)
    return {'affine_component_dimension':7,'dense_family':R.encode(q),
            'actual_family_plus_G_rank':7,'quadratic_source':R.encode(eta),
            'curve':R.encode(curve),
            'identity':'q_r+t*eta_r = t*exp(partial_a/t)*eta_r',
            'target':'Z0','all_128_Jacobi_identically':True}


def vertical_plus(basis,span,fields,actions,original):
    t=S.symbols('t')
    p={34:S.Rational(2,3),51:-S.Rational(1,6),52:-S.Rational(1,3),45:1}
    groups={1:{20:4,32:-4,33:4,39:-2,40:-2,46:1},
            2:{10:6,14:-9,15:-6,27:6,31:-18,38:-3},
            3:{9:36,13:-18,22:-36,26:-18},4:{2:108,6:-54}}
    curve=dict(p)
    for k,row in groups.items():
        for i,a in row.items():curve[i]=a*t**k
    assert not any(R.Z.G7.equations_in_coordinates(original,curve))
    assert ranks(basis,fields,p)==[13,7,7]
    at_one=specialize(curve,{t:1});assert ranks(basis,fields,at_one)==[9,8,8]
    top={i:a for i,a in at_one.items() if A.degree(basis[i])==3}
    assert max(A.degree(basis[i]) for i in at_one)==3
    a,b,c,d=S.symbols('a b c d')
    pf=R.pfaffian_expression(basis,top,[a,b,c,d])
    restriction=S.factor(pf.subs({a:0,b:1,c:0}))
    assert restriction==108*(d-3)**2*(d+6)
    weights=weight_check(actions,curve,t,(8,1,1),4)
    return {'affine_component_dimension':7,'point':R.encode(p),'curve':R.encode(curve),
            'endpoint_full_T_G_H':[13,7,7],'nonzero_full_T_G_H':[9,8,8],
            'curve_weights':weights,'curve_weight_generator':'(8*scalar+h+z)/4',
            'highest_cubic_Pfaffian_restriction':str(restriction),
            'highest_cubic_outside_B5':True,'target':'E9',
            'recognition':'B4 boundary is contained in B5; B4 dense highest-term fiber is A4',
            'all_128_Jacobi_identically':True}


def vertical_minus(basis,span,fields,actions,original):
    t=S.symbols('t')
    p={34:-S.Rational(5,6),51:-S.Rational(1,6),52:-S.Rational(1,3),42:1}
    curve=dict(p)
    for i,a,k in MINUS_TERMS:curve[i]=S.Rational(a)*t**k
    assert not any(R.Z.G7.equations_in_coordinates(original,curve))
    assert ranks(basis,fields,p)==[12,7,7]
    at_one=specialize(curve,{t:1});assert ranks(basis,fields,at_one)==[8,8,8]
    assert max(A.degree(basis[i]) for i in at_one)==3
    weights=weight_check(actions,curve,t,(10,1,S.Rational(7,5)),2)
    top={i:a for i,a in at_one.items() if A.degree(basis[i])==3}
    assert R.V.R.pfaffian(F.linear_combination(basis,top))
    additional=[]
    for terms,expected in zip(MINUS_ADDITIONAL_TERMS,[[8,7,8],[10,8,8]]):
        arc=dict(p)
        for i,a,k in terms:arc[i]=S.Rational(a)*t**k
        assert not any(R.Z.G7.equations_in_coordinates(original,arc))
        sample=specialize(arc,{t:1});assert ranks(basis,fields,sample)==expected
        weight_check(actions,arc,t,(10,1,S.Rational(7,5)),2)
        if expected[0]==8:
            top={i:a for i,a in sample.items() if A.degree(basis[i])==3}
            assert R.V.R.pfaffian(F.linear_combination(basis,top))
        additional.append({'curve':R.encode(arc),'nonzero_full_T_G_H':expected,
                           'target':'C3_8,b' if expected[0]==8 else 'not used for membership',
                           'nonzero_highest_degree':max(A.degree(basis[i]) for i in sample),
                           'all_128_Jacobi_identically':True})
    return {'affine_component_dimension':7,'point':R.encode(p),'curve':R.encode(curve),
            'endpoint_full_T_G_H':[12,7,7],'nonzero_full_T_G_H':[8,8,8],
            'curve_weights':weights,'curve_weight_generator':'(10*scalar+h+7*z/5)/2',
            'nonzero_highest_degree':3,'nonGaussian_highest_cubic':True,
            'target':'C3_8,a','additional_exact_curves':additional,
            'recognition':'complete cubic classification, full tangent 8 and G orbit 8',
            'all_128_Jacobi_identically':True}


def eightfold(basis,span,fields,actions,original):
    t=S.symbols('t',nonzero=True)
    p={42:1,48:1,51:S.Rational(2,3),52:-S.Rational(1,3)}
    curve=dict(p)
    for i,a in {32:3*t,39:3*t,40:-3*t,46:-3*t,49:t,
                29:9*t*t,30:-9*t*t,37:-9*t*t,27:-27*t**3}.items():curve[i]=a
    assert not any(R.Z.G7.equations_in_coordinates(original,curve))
    reflected={}
    for i,a in curve.items():
        remainder,row=span.solve(P.sparse_column(A.reflection(basis[i])))
        assert not remainder
        for j,b in row.items():
            reflected[j]=S.expand(reflected.get(j,0)+a*S.Rational(str(b)))
    reflected={i:S.cancel(-a/(27*t**3)) for i,a in reflected.items()}
    shifts=[-1/(3*t),-1/(9*t*t),-1/(27*t*t)]
    for i,a in enumerate(shifts):reflected=R.exponential(reflected,actions[i],a)
    parameters=[-1/(243*t**4),2/(9*t*t),-2/(81*t**3),(3*t+2)/(2187*t**6)]
    R.equal_rows(reflected,R.cubic(*parameters))
    sample={42:-3,44:S.Rational(1,12),45:1,48:1,50:S.Rational(1,12),
            51:S.Rational(1,3),52:-S.Rational(1,3),53:2,54:3,55:4}
    moved=R.exponential(sample,actions[4],S.Rational(1,6))
    for i,a in [(1,S.Rational(41,12)),(2,S.Rational(353,24)),(3,-98)]:
        moved=R.exponential(moved,actions[i],a)
    R.equal_rows(moved,{42:-3,48:1,51:S.Rational(2,3),52:-S.Rational(1,3)})
    R.equal_rows({i:S.cancel(a*S.Integer(-3)**(A.degree(basis[i])-1))
                  for i,a in moved.items()},p)
    assert ranks(basis,fields,p)==[12,7,8]
    a,b,c,d=S.symbols('a b c d')
    pf=R.pfaffian_expression(basis,curve,[a,b,c,d])
    assert S.expand(pf+(3*d*t+1)**2*(3*b*d*t+b-3*c*c*t))==0
    return {'affine_component_dimension':8,'point':R.encode(p),'curve':R.encode(curve),
            'endpoint_full_T_G_H':[12,7,8],'target':'C3_9',
            'normalization':'Weyl, scalar -1/(27*t^3), then translations a,b,c',
            'translations':list(map(str,shifts)),'P2_parameters':list(map(str,parameters)),
            'Pfaffian':str(pf),'old_sample_to_point_verified':True,
            'all_128_Jacobi_identically':True}


def compute():
    basis,span,fields=F.model();actions=R.euler_actions(basis,span,fields)
    original=L.reduced_rows(F.coefficient_equations(basis));assert len(original)==128
    return {'date':'2026-12-07','version':'v0.22','field':'Q',
            'horizontal_sevenfold':horizontal(basis,span,fields,actions,original),
            'vertical_two_thirds':vertical_plus(basis,span,fields,actions,original),
            'vertical_minus_five_sixths':vertical_minus(basis,span,fields,actions,original),
            'vertical_eightfold':eightfold(basis,span,fields,actions,original),
            'all_four_affine_components_assigned':True,
            'new_full_Poisson_components_from_cube_modular_locus':0}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: all four cube-modular affine components lie in known full components; '
          'all 128 Jacobi equations and dense orbit/family dimensions verified.')
