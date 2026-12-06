#!/usr/bin/env python3
"""A regular rational four-parameter family through the first half boundary point.

All Jacobi equations of a twelve-dimensional fixed linear model are
verified against twelve explicit polynomials.  Seven image coordinates
are eliminated, and a quadratic algebraic relation is rationalized by
t=x3*w.  All denominators are nonzero at the origin.  This proves a
26-dimensional component with generic connected stabilizer Ga3 of matrix
type (total image, common kernel)=(2,3).  Separation from the second
boundary component is verified by verify_mixed_pj_half_two_component.py.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import lcm
from pathlib import Path
import json
import sympy as S
import polyvectors as P
import verify_mixed_pj_half as Half
from verify_borel_reduction import BWEIGHTS
from verify_mixed_branch_a import conjugate_B, from_B, matrix_product
from verify_mixed_fixed_directions import coordinates_in_span
from verify_mixed_pj_half_standard import ADDITIONAL_WITNESSES, integer_vector, encode_row
from verify_mixed_pj_half_boundary import DIRECTIONS, normal_certificate
from verify_bd_components import numeric_rank_witness
from verify_pure_twenty import exact_rank_certificate
from verify_ga3_fixed_chart import polynomial_row

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'mixed_pj_half_one_component.json'
BASE_B = {6: -160,
 24: 9120,
 27: -274968,
 28: 13680,
 32: -160,
 45: -120,
 48: 4074,
 49: -180,
 57: -160,
 66: -200,
 67: -4560,
 68: 90,
 69: 160,
 83: 40,
 84: 40,
 85: 40,
 88: 150,
 105: 1000,
 110: 100,
 126: 70,
 131: 100,
 136: 1500,
 137: 1500,
 138: -4530,
 139: 30,
 152: -200,
 154: 100,
 155: 100}

NORMAL_ROWS = [{45: F(1, 1), 48: F(-147, 20), 49: F(3, 2)},
 {24: F(1, 1),
  28: F(3, 2),
  48: F(305, 1216),
  67: F(-1, 2),
  136: F(-201, 1216),
  137: F(-201, 1216),
  138: F(603, 1216)},
 {27: F(1, 1),
  48: F(-1, 304),
  136: F(-5, 912),
  137: F(-5, 912),
  138: F(5, 304)},
 {6: F(1, 1),
  28: F(171, 2),
  32: F(1, 1),
  48: F(6339, 320),
  49: F(-9, 8),
  57: F(1, 1),
  67: F(57, 4),
  83: F(-1, 4),
  84: F(-1, 4),
  85: F(-1, 4),
  110: F(15, 16),
  127: F(5, 112),
  136: F(-603, 64),
  137: F(-603, 64),
  138: F(1809, 64),
  147: F(25, 196)}]

IMAGE_ROWS = [{48: F(1, 1)},
 {45: F(1, 1)},
 {27: F(1, 1)},
 {24: F(1, 1)},
 {6: F(1, 1),
  32: F(1, 1),
  57: F(1, 1),
  83: F(-1, 4),
  84: F(-1, 4),
  85: F(-1, 4)},
 {28: F(1, 1)},
 {110: F(1, 1)},
 {127: F(1, 1)}]

EQUATION_ROWS = [{(0, 1): F(-2412, 1),
  (0, 2): F(-80, 1),
  (0, 3): F(-137484, 1),
  (1, 3): F(1809, 1),
  (2, 3): F(60, 1),
  (3, 3): F(103113, 1),
  (4,): F(2918400, 1),
  (9,): F(-680960, 1)},
 {(0, 1): F(-2412, 1),
  (0, 2): F(-80, 1),
  (0, 3): F(-3420, 1),
  (0, 8): F(134064, 1),
  (1, 3): F(-4575, 1),
  (1, 5): F(-2412, 1),
  (1, 8): F(-4575, 1),
  (2, 3): F(60, 1),
  (2, 5): F(-80, 1),
  (2, 8): F(60, 1),
  (3, 3): F(-361323, 1),
  (3, 4): F(-18240, 1),
  (3, 5): F(-137484, 1),
  (3, 8): F(-361323, 1),
  (4,): F(2918400, 1),
  (4, 8): F(-18240, 1),
  (5,): F(21450240, 1),
  (7,): F(-1021440, 1),
  (8,): F(-74309760, 1)},
 {(0, 3): F(4, 1),
  (0, 8): F(4, 1),
  (3, 3): F(-3, 1),
  (3, 8): F(-3, 1),
  (5,): F(640, 1),
  (8,): F(-480, 1)},
 {(0, 3): F(-223440, 1),
  (1, 3): F(-3015, 1),
  (1, 11): F(-238336, 1),
  (2, 3): F(-100, 1),
  (3, 3): F(-459135, 1),
  (3, 4): F(30400, 1),
  (3, 9): F(-10640, 1),
  (3, 11): F(-23774016, 1),
  (5,): F(-35750400, 1),
  (9, 11): F(-238336, 1),
  (11,): F(-2173624320, 1)},
 {(1, 1): F(1809, 1),
  (1, 2): F(60, 1),
  (1, 3): F(206226, 1),
  (1, 9): F(1206, 1),
  (2, 3): F(3420, 1),
  (2, 9): F(40, 1),
  (3, 3): F(5877441, 1),
  (3, 9): F(68742, 1),
  (6,): F(-547200, 1),
  (9,): F(-10998720, 1)},
 {(1, 1): F(-603, 1),
  (1, 2): F(-20, 1),
  (1, 3): F(-171855, 1),
  (1, 9): F(-1206, 1),
  (2, 3): F(-1140, 1),
  (2, 9): F(-40, 1),
  (2, 10): F(3648, 1),
  (3, 3): F(-7836588, 1),
  (3, 6): F(3420, 1),
  (3, 9): F(-68742, 1),
  (6,): F(182400, 1),
  (6, 10): F(3648, 1),
  (9,): F(10998720, 1),
  (10,): F(-1003083264, 1)},
 {(1, 1): F(-603, 1),
  (1, 2): F(-20, 1),
  (1, 3): F(-34371, 1),
  (1, 7): F(-603, 1),
  (2, 3): F(-1140, 1),
  (2, 7): F(-20, 1),
  (2, 8): F(-1140, 1),
  (3, 6): F(-1140, 1),
  (3, 7): F(-34371, 1),
  (6,): F(182400, 1),
  (6, 8): F(-1140, 1),
  (7,): F(5499360, 1),
  (8,): F(313463520, 1)},
 {(1, 3): F(3, 1),
  (1, 8): F(3, 1),
  (3, 3): F(171, 1),
  (3, 8): F(171, 1),
  (3, 9): F(2, 1),
  (7,): F(480, 1),
  (8,): F(27360, 1),
  (8, 9): F(2, 1),
  (9,): F(-320, 1)},
 {(1, 3): F(60, 1),
  (1, 10): F(64, 1),
  (3, 3): F(5985, 1),
  (3, 9): F(60, 1),
  (3, 10): F(6384, 1),
  (7,): F(9600, 1),
  (9,): F(-6400, 1),
  (9, 10): F(64, 1),
  (10,): F(583680, 1)},
 {(3, 3): F(-225, 1),
  (3, 10): F(-480, 1),
  (8,): F(48000, 1),
  (10,): F(-51200, 1),
  (10, 10): F(-256, 1)},
 {(1, 3): F(-603, 1),
  (2, 3): F(-20, 1),
  (3, 3): F(-34371, 1),
  (8,): F(-5362560, 1)},
 {(3, 3): F(-75, 1),
  (3, 10): F(-80, 1),
  (3, 11): F(-1680, 1),
  (10, 11): F(-1792, 1),
  (11,): F(-358400, 1)}]

def equations(x):
    return [sum(S.Rational(c.numerator,c.denominator)*S.prod(x[i] for i in mon)
                for mon,c in row.items()) for row in EQUATION_ROWS]


def rational_coordinates():
    x=S.symbols('x0:12');eqs=equations(x);solution={}
    for equation,variable in [(10,8),(2,5),(11,11),(4,6),(5,9),(0,4),(7,7)]:
        e=S.cancel(eqs[equation].subs(solution))
        poly=S.Poly(S.fraction(e)[0],x[variable]);assert poly.degree()==1
        solution[x[variable]]=S.cancel(-poly.nth(0)/poly.nth(1))
        solution={v:S.cancel(a.subs(solution)) for v,a in solution.items()}
    f=715008*x[10]**2+1340640*x[10]*x[3]+143001600*x[10]+15075*x[1]*x[3]+500*x[2]*x[3]+1487700*x[3]**2
    discriminant=S.Poly(S.discriminant(f,x[10]),x[1])
    assert discriminant.degree()==1 and discriminant.nth(1)!=0
    field=S.QQ.frac_field(*x[:4]);fp=S.Poly(f,x[10],domain=field)
    for e in eqs:
        numerator=S.fraction(S.cancel(e.subs(solution)))[0]
        assert S.Poly(numerator,x[10],domain=field).rem(fp).is_zero
    w=S.Symbol('w')
    first=-(715008*w*w*x[3]+1340640*w*x[3]+143001600*w+500*x[2]+1487700*x[3])/15075
    replacement={x[1]:first,x[10]:x[3]*w}
    result=[S.cancel(solution.get(v,v).subs(replacement)) for v in x]
    parameters=[x[0],x[2],x[3],w];zero=dict.fromkeys(parameters,0)
    assert all(e.subs(zero)==0 for e in result)
    assert all(S.fraction(e)[1].subs(zero)!=0 for e in result)
    assert all(S.cancel(e.subs(dict(zip(x,result))))==0 for e in eqs)
    # The factored recursive display in the manuscript is checked exactly.
    a,b,c,w=parameters;xi=result[1];t=c*w
    aa=603*xi+20*b+34371*c;bb=2*aa-10998720
    ee=3648*t+3420*c+182400;nn=(3*xi+171*c)*aa
    rr=-603*xi**2-20*xi*b-171855*xi*c-1140*b*c-7836588*c*c+3648*t*b-1003083264*t
    compact={8:-c*aa/5362560}
    compact[5]=(480*compact[8]-(4*a-3*c)*(c+compact[8]))/640
    compact[11]=-5*c*(16*t+15*c)/(112*(16*t+15*c+3200))
    compact[9]=-(547200*rr+ee*nn)/(bb*(ee-547200))
    compact[6]=(nn+bb*compact[9])/547200
    compact[4]=((4*a-3*c)*aa+680960*compact[9])/2918400
    compact[7]=(320*compact[9]-27360*compact[8]-(c+compact[8])*(3*xi+171*c+2*compact[9]))/480
    assert all(S.cancel(value-result[i])==0 for i,value in compact.items())
    assert all(S.diff(result[i],v).subs(zero)==0 for i in range(4,12) for v in parameters)
    jac=S.Matrix([[S.diff(result[i],v).subs(zero) for v in parameters] for i in range(4)])
    assert jac.det()==-S.Rational(1906688,201)
    return x,parameters,result,jac


def compute():
    q=integer_vector(from_B(BASE_B),1)
    original=dict(ADDITIONAL_WITNESSES['one']['sample_B'])
    for i,c in DIRECTIONS['one'].items():original[i]=original.get(i,0)+c
    permutation=(3,0,1,4,2)
    g=[[F(i==permutation[j]) for j in range(5)] for i in range(5)]
    gi=[list(row) for row in zip(*g)]
    assert not any(P.badd(q,conjugate_B(original,g,gi),-1))
    boundary=ADDITIONAL_WITNESSES['one']['sample_B'];limit={}
    for i,c in boundary.items():
        weight=sum(a*b for a,b in zip(BWEIGHTS[i],Half.WEIGHT))
        assert weight>=0
        if weight==0:limit[i]=c
    assert not any(P.badd(from_B(limit),from_B(Half.Q),-10))
    normals=[from_B(r) for r in NORMAL_ROWS];images=[from_B(r) for r in IMAGE_ROWS]
    basis=normals+images
    assert not any(P.linearized(q,q))
    assert all(not any(P.linearized(q,n)) for n in normals)
    rank,project=coordinates_in_span([P.sparse_column(P.linearized(q,v)) for v in images]);assert rank==8
    actual={}
    for i,v in enumerate(images):
        for row,c in P.sparse_column(P.linearized(q,v)).items():actual.setdefault(row,{})[(i+4,)]=F(c)
    for i,j in combinations_with_replacement(range(12),2):
        for row,c in P.sparse_column(P.linearized(basis[i],basis[j])).items():
            actual.setdefault(row,{})[(i,j)]=F(c,2) if i==j else F(c)
    rank,reduce_stated=coordinates_in_span(EQUATION_ROWS);assert rank==12
    assert all(not reduce_stated(row)[0] for row in actual.values())
    rank,reduce_actual=coordinates_in_span(list(actual.values()));assert rank==12
    assert all(not reduce_actual(row)[0] for row in EQUATION_ROWS)
    x,parameters,solution,jac=rational_coordinates()
    fixed_roots=[(0,4),(1,4),(1,3)]
    assert all(not any(P.lie_derivative(P.vf(*root),v)) for root in fixed_roots for v in [q,*basis])
    orbit=[P.sparse_column(P.lie_derivative(v,q)) for v in P.vectors]
    Gcert=exact_rank_certificate(orbit);Hcert=exact_rank_certificate(orbit+[P.sparse_column(q)])
    columns=orbit+[P.sparse_column(q)]+[P.sparse_column(n) for n in normals]
    integral=[]
    for column in columns:
        den=lcm(*(F(c).denominator for c in column.values()))
        integral.append({r:int(F(c)*den) for r,c in column.items()})
    familyrank=exact_rank_certificate(integral)
    assert (Gcert['rank_Q'],Hcert['rank_Q'],familyrank['rank_Q'])==(21,22,26)
    local=normal_certificate(q,orbit+[P.sparse_column(q)])
    rank_six=numeric_rank_witness(q)
    assert rank_six['rank_lower_bound']==6
    zero=dict.fromkeys(parameters,0)
    def encode_expression(e):
        numerator,denominator=S.fraction(e)
        return {'numerator':[[list(m),str(c)] for m,c in sorted(polynomial_row(numerator,parameters).items())],
                'denominator':[[list(m),str(c)] for m,c in sorted(polynomial_row(denominator,parameters).items())]}
    return json.loads(json.dumps({'schema_version':1,'field':'Q','point_B':encode_row(BASE_B),
        'normal_B':[encode_row(r) for r in NORMAL_ROWS],'image_B':[encode_row(r) for r in IMAGE_ROWS],
        'fixed_linear_model_dimension':12,'full_Jacobi_generator_rank':12,
        'all_Jacobi_equations_verified':True,'rational_parameters':[str(v) for v in parameters],
        'rational_coordinates':[encode_expression(e) for e in solution],
        'denominators_at_origin':[str(S.fraction(e)[1].subs(zero)) for e in solution],
        'normal_derivative_determinant':str(jac.det()),
        'first_standard_boundary_point_limit':'10*sigma',
        'original_image_coordinate_algebraic_degree':2,
        'common_fixed_roots_one_based':[[i+1,j+1] for i,j in fixed_roots],
        'generic_connected_stabilizer':'Ga^3','generic_stabilizer_total_image':2,
        'generic_stabilizer_common_kernel':3,'G_orbit':Gcert,'H_orbit':Hcert,
        'orbit_and_family':familyrank,'component_dimension':26,'generic_Poisson_rank':6,
        'rank_six':rank_six,'full_normal_calculation':local,
        'separation_from_second_boundary_component':{
            'verification_script':'verify_mixed_pj_half_two_component.py',
            'manuscript_label':'prop:pj-half-one-two-separation'},
        'generic_multiplicity_determined':False}))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: first boundary rational four-family, full Jacobi, dimension26, Ga3 type(2,3)')
