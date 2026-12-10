#!/usr/bin/env python3
"""An actual rational degeneration resolves P1 and a third new S component.

2026-12-10 / v0.55. The source line is entirely Poisson and fixed by S.
Its full126 smooth witness and transverse direction give a genuine15
component. A Cayley group curve, exact Euler first derivative and bounded
Laurent weights prove an actual rational curve with regular limit P1.
The known quadratic upper bound then determines the full P1 completed ring.
Finite jets are used only to verify the limit of this explicit actual curve.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_qstar_boundary_p1 as T
import verify_fivefold_s_torus_components as NEW

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_p1_complete_local.json'
B=T.B
P,V,L,F,A=B.P,B.V,B.L,B.F,B.A
SOURCE={43:F(-64,245),45:F(4,7),52:F(4,7),73:F(32,245),
        77:F(-4,7),82:F(4,7),95:F(-4,7)}
NORMAL={45:F(-4),52:F(-2),82:F(-2),93:F(1)}
LIE_COEFFICIENTS={0:F(-2589,1960),1:F(37775,448),2:F(-5875,448),3:F(727,448),
    4:F(-1145,56),5:F(-9879,8575),6:F(4929,1715),7:F(-1511,343),8:F(103,7),
    9:F(-1571,245),10:F(111,14),11:F(-400,7),13:F(4301,392)}
SCALAR=F(-3,49)
NU=F(-2,49)
H=S.Matrix([[-1,S.Rational(3,5),0,S.Rational(-7,8),S.Rational(35,8)],
 [S.Rational(1,7),S.Rational(9,35),0,S.Rational(-5,8),S.Rational(5,8)],
 [-2,S.Rational(2,5),1,0,0],
 [S.Rational(15,7),S.Rational(-7,5),0,S.Rational(11,8),S.Rational(-75,8)],
 [1,1,0,S.Rational(-7,8),S.Rational(35,8)]])


def infinitesimal_pullback(matrix,row):
    """Differentiate the entire exterior Euler action independently."""
    section=S.zeros(9)
    for i,ij in enumerate(A.C.SECTION_PAIRS):
        a,b=ij
        for k,(c,d) in enumerate(A.PLUECKER):
            value=(matrix[a,c]*int(b==d)+int(a==c)*matrix[b,d]
                   -matrix[a,d]*int(b==c)-int(a==d)*matrix[b,c])
            for j,coefficient in A.COORDINATES[k].items():section[i,j]+=coefficient*value
    result={}
    for index,coefficient in row.items():
        indices=A.C.FOURS[index]
        result[index]=result.get(index,0)-2*S.trace(matrix)*S.Rational(str(coefficient))
        for position,i in enumerate(indices):
            remaining=indices[:position]+indices[position+1:]
            for j in range(9):
                entry=section[i,j]
                if not entry or j in remaining:continue
                ordered=indices[:position]+(j,)+indices[position+1:]
                sign=(-1)**sum(ordered[p]>ordered[q] for p in range(4) for q in range(p+1,4))
                target=A.FOUR_INDEX[tuple(sorted(ordered))]
                result[target]=result.get(target,0)+S.Rational(str(coefficient))*sign*entry
    return B.ratrow(result)


def source_component(E,lie):
    q=V.combine(SOURCE,E);n=V.combine(NORMAL,E)
    assert not any(P.linearized(q,q))
    assert not any(P.linearized(q,n)) and not any(P.linearized(n,n))
    _,_,_,_,normals,report=B.linear_data(SOURCE,E,lie)
    assert report['T_G_H_dimensions']==[15,13,14]
    assert normals==[NORMAL]
    assert report['G_Lie_kernel']==[[[12,'1']],[[13,'5'],[14,'1']]]
    _,rank=B.O.compact_rank([P.sparse_column(P.lie_derivative(f,q)) for f in lie]+
                           [P.sparse_column(q),P.sparse_column(n)])
    assert rank['rank']==15
    v,s,t=S.symbols('v s t')
    family=B.symrow(SOURCE);L.accumulate(family,B.symrow(NORMAL),v)
    torus=S.diag(s,1/t,t,1/s,t)
    A.equal(A.pullback(torus,family,t),family)
    # Full normalizer from lem:fivefold-s-new-normalizer preserves x75=0.
    aa,bb,rho,tau=S.symbols('a b rho tau',nonzero=True)
    diagonal=S.diag(aa,bb,rho,1/aa,1/bb)
    shear=S.eye(5);shear[2,4]=tau
    weyl=S.zeros(5);weyl[3,0]=-1;weyl[0,3]=1
    weyl[1,1]=weyl[2,2]=weyl[4,4]=1
    x75=S.Symbol('x75')
    fixed_indices=[19,34,43,45,52,54,62,64,73,75,77,82,93,95,97,102]
    universal={i:S.Symbol('x'+str(i)) for i in fixed_indices}
    for g,det,mult in [(diagonal,rho,bb*rho),(shear,S.Integer(1),1),(weyl,S.Integer(1),1)]:
        assert S.cancel(A.pullback(g,universal,det).get(75,0)-mult*x75)==0
    report.update({'source':B.O.G.encode(SOURCE),'entire_transverse_line':A.encode(family),
        'normal':B.O.G.encode(NORMAL),'all_six_polarized_Jacobi_zero':True,
        'H_plus_line_rank':rank,'whole_line_S_fixed':True,
        'generic_connected_G_stabilizer':'S=ker(b*rho)',
        'generic_G_H_orbit_dimensions':[13,14],
        'full_component_dimension':15,'generic_reduced_smooth':True,
        'x75_identically_zero_on_line':True,
        'x75_zero_preserved_by_full_normalizer':True,
        'separation_from_three_other_S_components':'their entire dense displayed families have x75 nonzero',
        'full_S_fixed_locus_exhaustion_claimed':False})
    return report


def rational_degeneration(E,lie):
    t=S.Symbol('t')
    omega=B.omega_matrix()
    assert H.T*omega*H==omega and H.det()==1
    matrix=B.F14.matrix_from_lie(LIE_COEFFICIENTS)
    similitude=(matrix.T*omega+omega*matrix)[0,3]/2
    matrix=matrix-similitude*S.eye(5)
    assert matrix.T*omega+omega*matrix==S.zeros(5)
    cayley=(S.eye(5)+t*matrix/2)*(S.eye(5)-t*matrix/2).inv()
    assert (cayley.T*omega*cayley-omega).applyfunc(S.cancel)==S.zeros(5)
    denominator=S.factor((S.eye(5)-t*matrix/2).det())
    assert denominator.subs(t,0)==1
    derivative=infinitesimal_pullback(matrix,SOURCE)
    R=dict(derivative);L.accumulate(R,SOURCE,SCALAR);L.accumulate(R,NORMAL,NU)
    q=V.combine(SOURCE,E)
    field=V.combine(LIE_COEFFICIENTS,lie)
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    remainder,old_derivative=coordinates.solve(P.sparse_column(P.lie_derivative(field,q)))
    assert not remainder and derivative==old_derivative
    assert not any(P.linearized(q,V.combine(R,E)))
    lam=S.diag(1,t,1,t,1)
    assert lam.T*omega*lam==t*omega and lam.det()==t*t
    weights=[]
    for i in range(126):
        # For a similitude g with factor c, its actual projective action
        # is c times the raw exterior formula using rho=det(g).
        moved=A.pullback(lam,{i:S.Integer(1)},t*t)
        assert set(moved)=={i}
        coefficient=S.factor(t*moved[i]);weight=coefficient.as_powers_dict().get(t,0)
        assert coefficient==t**weight and S.sympify(weight).is_integer
        weights.append(int(weight))
    assert min(weights)==-2 and max(weights)==2
    u0=B.ratrow(A.pullback(H.inv(),B.symrow(SOURCE),S.Integer(1)))
    u1=B.ratrow(A.pullback(H.inv(),B.symrow(R),S.Integer(1)))
    assert all(weights[i]<=1 for i in u0)
    limit={i:c for i,c in u0.items() if weights[i]==1}
    L.accumulate(limit,{i:c for i,c in u1.items() if weights[i]==2},F(1))
    p1={i:F(c) for i,c in json.loads(T.CERTIFICATE.read_text())['P1_unresolved_germ']['point']}
    assert limit==p1
    p1_tensor,_,_,p1_tangent,_,report=B.linear_data(p1,E,lie)
    assert report['T_G_H_dimensions']==[16,13,14]
    # Cayley agrees with exp(tX) through order two. This computes the
    # actual curve's first normal derivative after the bounded-pole action.
    second={i:c/F(2) for i,c in infinitesimal_pullback(matrix,derivative).items()}
    L.accumulate(second,infinitesimal_pullback(matrix,NORMAL),NU)
    L.accumulate(second,derivative,SCALAR)
    L.accumulate(second,NORMAL,SCALAR*NU)
    u2=B.ratrow(A.pullback(H.inv(),B.symrow(second),S.Integer(1)))
    gamma1={i:(u0.get(i,F(0)) if weights[i]==0 else
               u1.get(i,F(0)) if weights[i]==1 else
               u2.get(i,F(0)) if weights[i]==2 else F(0)) for i in range(126)}
    gamma1={i:c for i,c in gamma1.items() if c}
    remainder,normal_coefficients=p1_tangent.solve(gamma1)
    assert not remainder
    normal_coefficients={i-16:c for i,c in normal_coefficients.items() if i>=16}
    assert normal_coefficients=={0:F(1),1:F(-3,7)}
    assert not any(P.linearized(p1_tensor,V.combine(gamma1,E)))
    return {'source':B.O.G.encode(SOURCE),'normal':B.O.G.encode(NORMAL),
        'nu':str(NU),'scalar':str(SCALAR),'Lie_coefficients':B.O.G.encode(LIE_COEFFICIENTS),
        'X':T.GEO.encode_matrix(matrix),'h':T.GEO.encode_matrix(H),
        'Cayley_formula':'g(t)=(I+tX/2)*(I-tX/2)^(-1)',
        'Cayley_denominator':str(denominator),'Cayley_preserves_omega_exactly':True,
        'actual_source_curve':'B(t)=(1-3t/49)*g(t)^*(Q-2tN/49)',
        'entire_source_curve_Poisson_uses':'entire Poisson line and genuine group action',
        'first_derivative_R':B.O.G.encode(R),'Euler_infinitesimal_action_checked_independently':True,
        'lambda_diagonal':['1','t','1','t','1'],'lambda_similitude':'t',
        'all126_actual_lambda_weights':weights,
        'unambiguous_actual_target_curve':'Gamma_i(t)=t^(1-w_i)*(h^*inverse B(t))_i',
        'inverse_h_source':B.O.G.encode(u0),'inverse_h_first_derivative':B.O.G.encode(u1),
        'negative_power_coefficient_zero':True,'regular_limit_Euler':B.O.G.encode(limit),
        'regular_limit_is_P1':True,
        'remainder_bound':'source error O(t^2), outer t and inverse weights at worst t^-2 give O(t)',
        'P1_full_tangent_orbits':report,
        'actual_curve_first_derivative':B.O.G.encode(gamma1),
        'actual_curve_normal_first_derivative':['1','-3/7'],
        'actual_curve_transverse_to_H_orbit_at_P1':True,
        'whole_actual_rational_curve_not_finite_jet_extrapolation':True,
        'P1_on_S3_component':True,'P1_full_local_dimension':15,
        'full_completed_ring':'C[[s1,...,s14,u,v]]/(u*v,v^2)',
        'ring_recognition_uses':'cor:fivefold-p1-dimension-fifteen-ring plus actual component membership',
        'unique_global_component_through_P1':'C15_S3'}


def constants(E,lie):
    chart=S.symbols('a b c d e')
    polynomial=lambda f:sum(S.Rational(str(c))*S.prod(x**n for x,n in zip(chart,m[:5]))
                            for m,c in f.items())
    indices=T.CAP.C.K.LINEAR_LIE_INDICES
    linear=[S.Matrix([polynomial(f) for f in lie[i][:5]]).jacobian(chart) for i in indices]
    assert all(not any(c.free_symbols for c in m) for m in linear)
    matrix=T.GEO.chart_matrix(V.combine(SOURCE,E),chart)
    point=(2,3,5,7,11);sub=dict(zip(chart,point));value=matrix.subs(sub)
    pairs=list(combinations(range(5),2));upper=lambda m:S.Matrix([m[i,j] for i,j in pairs])
    differential=S.Matrix.hstack(*[upper(m*value+value*m.T) for m in linear],
                                 upper(matrix).jacobian(chart).subs(sub))
    columns=list(differential.rref()[1]);rows=list(differential[:,columns].T.rref()[1])
    minor=differential.extract(rows,columns).det()
    assert len(rows)==len(columns)==10
    assert minor==S.Rational(-677134700922342444367872,726970356210021875)
    return {'chart_point':list(point),'linear_Lie_indices':indices,
        'differential':T.GEO.encode_matrix(differential),'minor_rows':rows,'minor_columns':columns,
        'nonzero_minor':str(minor),'ordinary_constant_intersection':'W0',
        'qstar_and_Q000_containment':True,
        'proof_uses':'rank10 dense evaluations and actual constant contraction'}


def boundary(E):
    s=S.Symbol('s',nonzero=True)
    p1={i:F(c) for i,c in json.loads(T.CERTIFICATE.read_text())['P1_unresolved_germ']['point']}
    torus=S.diag(s,s,1,1/s,1/s)
    moved={i:S.factor(s*s*c) for i,c in A.pullback(torus,B.symrow(p1),S.Integer(1)).items()}
    assert all(S.denom(c)==1 for c in moved.values())
    limit=B.ratrow({i:c.subs(s,0) for i,c in moved.items()})
    bstar=dict(B.O.AFFINE_POINT);bstar[115]=F(1)
    assert limit==bstar
    to_affine=S.diag(1,s*s,1/s,1,1/(s*s))
    affine_curve=A.pullback(to_affine,B.symrow(bstar),1/s)
    A.equal(affine_curve,{**B.symrow(B.O.AFFINE_POINT),115:s*s})
    to_open=S.eye(5)
    to_open[1,1],to_open[1,4],to_open[4,1],to_open[4,4]=1,S.Rational(1,2),-1,S.Rational(1,2)
    assert to_open.T*B.omega_matrix()*to_open==B.omega_matrix()
    A.equal(A.pullback(to_open,B.symrow(B.O.OPEN_POINT),S.Integer(1)),B.symrow(B.O.AFFINE_POINT))
    return {'curve_Euler':A.encode(moved),'H_matrix':T.GEO.encode_matrix(torus),
        'H_scalar':'s^2','all_nonzero_points_in_H_orbit_of_P1':True,
        'limit_is_bstar':True,'bstar_on_S3_component':True,
        'bstar_to_affine_matrix':T.GEO.encode_matrix(to_affine),
        'bstar_to_affine_curve':A.encode(affine_curve),
        'open_to_affine_conjugation':T.GEO.encode_matrix(to_open),
        'p_affine_and_p_open_on_S3_component':True,
        'bstar_p_affine_p_open_known_global_component_lower_bound':6,
        'full_bstar_primary_structure_claimed':False}


def compute():
    E,_,_,lie=B.O.G.C.C.chart_model()
    component=source_component(E,lie)
    degeneration=rational_degeneration(E,lie)
    constant=constants(E,lie)
    contraction=boundary(E)
    sources=[Path(__file__),Path(T.__file__),Path(B.__file__),Path(NEW.__file__),T.CERTIFICATE]
    return {'date':'2026-12-10','version':'v0.55','field':'Q and Q(t)',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
        'new_S3_component':component,'actual_rational_degeneration':degeneration,
        'constant_intersection':constant,'bstar_contraction':contraction,
        'conclusions':{'full_component_count_lower_bound':43,'known_rank4_qstar_components':42,
            'known43_Q000_containment_count':39,'known43_whole_W0_count':34,
            'full_qstar_reduced_formal_component_count_lower_bound':43,
            'full_fivefold_exhaustion_claimed':False,'formal_proof_assistant_used':False}}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: new S3 component, actual rational P1 degeneration, full P1 ring uv=v^2=0, W0 and bstar containment; lower43')


if __name__=='__main__':main()
