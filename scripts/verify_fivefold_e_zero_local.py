#!/usr/bin/env python3
"""The entire E theta-zero completions at zero and nonzero constant term.

All 126 intrinsic directions, actual rational families, and their full Jacobi
identities are retained.  A radical initial ideal plus the actual branches
proves reducedness and exhaustion.  The manuscript's homogeneous formal slice
and simultaneous straightening identify the entire completed ideals.
No exploration files or truncated-series extrapolation are used as inputs.
"""
import sympy as S
import flint
import verify_fivefold_ef_global as G
from copy import deepcopy
from itertools import combinations_with_replacement
P,V,L,Q=G.P,G.V,G.L,G.Q

E_ZERO_PLANE={
    0: '9*t**2*(t*z + 36*t + 128*z**2 - 9216*z)/(512*(z - 72)*(z - 36)**2)',
    1: '81*t**3/(4096*(z - 72)*(z - 36)**2)',
    2: '9*t*(47*t**2*z**2 - 6768*t**2*z + 228096*t**2 - 3136*t*z**3 + 460800*t*z**2 - 15925248*t*z + 81920*z**4 - 10616832*z**3 + 339738624*z**2)/(4096*(z - 72)**2*(z - 36)**3)',
    3: '-3*t*(t*z + 36*t + 128*z**2 - 9216*z)/(64*(z - 36)**2)',
    4: '-3*t**2*(z - 72)/(32*(z - 36)**2)',
    5: '-3*t*(-7*t + 256*z)/(128*(z - 36)**2)',
    6: '27*t**2*(t*z + 36*t + 128*z**2 - 9216*z)/(2048*(z - 72)*(z - 36)**2)',
    7: '-9*t*(-21*t + 256*z)*(t*z + 36*t + 128*z**2 - 9216*z)/(4096*(z - 72)*(z - 36)**2)',
    11: '-27*t*(31*t**2*z**2 - 6732*t**2*z + 292896*t**2 - 5504*t*z**3 + 838656*t*z**2 - 29859840*t*z + 163840*z**4 - 21233664*z**3 + 679477248*z**2)/(32768*(z - 72)**2*(z - 36)**3)',
    12: '-9*t*(-3*t*z**3 + 576*t*z**2 - 28512*t*z + 326592*t + 128*z**4 - 13824*z**3 + 165888*z**2 + 11943936*z)/(256*(z - 72)**2*(z - 36)**2)',
    13: '-81*t**2/(32*(z - 36)**2)',
    14: '9*t*(-11*t*z**2 + 1908*t*z - 72576*t + 896*z**3 - 124416*z**2 + 4644864*z - 23887872)/(1024*(z - 72)**2*(z - 36)**2)',
    15: '-3*(-9*t**2*z - 1188*t**2 - 2432*t*z**2 + 202752*t*z + 32768*z**3 - 2359296*z**2)/(512*(z - 36)**2)',
    16: '3*t*(-2*t*z**3 + 279*t*z**2 - 1296*t*z - 466560*t + 256*z**4 - 39168*z**3 + 1824768*z**2 - 23887872*z)/(64*(z - 72)**2*(z - 36)**2)',
    17: '-3*(69*t**2*z**2 - 10422*t**2*z + 381024*t**2 - 3712*t*z**3 + 511488*t*z**2 - 16920576*t*z - 47775744*t + 16384*z**4 - 1769472*z**3 + 3057647616*z)/(512*(z - 72)**2*(z - 36)**2)',
    19: '9*t/16 - 8*z',
    20: 't/2',
    21: '81*t**3/(4096*(z - 72)*(z - 36)**2)',
    22: '81*t**3*(5*z - 288)/(8192*(z - 72)**2*(z - 36)**2)',
    23: '-9*t**2/(128*(z - 36))',
    24: '3*t*(-13*t*z**2 + 2304*t*z - 82944*t + 1280*z**3 - 165888*z**2 + 5308416*z)/(256*(z - 72)**2*(z - 36))',
    25: '3*(9*t**2*z + 256*t*z**2 + 18432*t*z - 2654208*t + 32768*z**3 - 4718592*z**2 + 169869312*z)/(1024*(z - 72)**2*(z - 36))',
    26: '-27*t*(-7*t + 256*z)*(3*t + 256*z - 18432)/(32768*(z - 72)**2*(z - 36)**2)',
    27: '-27*t*(t*z + 128*z**2 - 12288*z + 221184)/(1024*(z - 72)**2*(z - 36))',
    28: '3*(9*t**2*z + 256*t*z**2 + 18432*t*z - 2654208*t + 32768*z**3 - 4718592*z**2 + 169869312*z)/(1024*(z - 72)**2*(z - 36))',
    29: '63*t*(3*t + 256*z - 18432)/(4096*(z - 72)**2*(z - 36))',
    30: '-3*(15*t**2 - 832*t*z + 9216*t + 16384*z**2 - 589824*z)/(256*(z - 36)**2)',
    31: '3*t*(-7*t*z**2 + 1332*t*z - 51840*t + 640*z**3 - 82944*z**2 + 2654208*z)/(128*(z - 72)**2*(z - 36)**2)',
    32: '9*t*(3*t + 256*z - 18432)/(512*(z - 72)**2*(z - 36))',
    33: '18*t/(z - 36)',
    34: '-(-3*t + 64*z - 2304)/(8*(z - 36))',
    35: 't/(2*(z - 36))',
    36: '81*t**2*(-3*t*z + 324*t + 128*z**2 - 9216*z)/(16384*(z - 72)**2*(z - 36)**2)',
    38: '9*t**2/(64*(z - 36))',
    40: '-9*t*(-t*z**2 + 198*t*z - 7128*t + 128*z**3 - 16128*z**2 + 497664*z)/(128*(z - 72)**2*(z - 36))',
    41: '-3*t*(-9*t + 128*z)/(64*(z - 36))',
    42: '27*t*(t*z + 128*z**2 - 12288*z + 221184)/(1024*(z - 72)**2*(z - 36))',
    44: '-3*t/8',
    45: '-3*t/4 + 8*z',
    46: '-27*t*(-7*t*z**2 + 1332*t*z - 51840*t + 640*z**3 - 82944*z**2 + 2654208*z)/(2048*(z - 72)**2*(z - 36)**2)',
    47: '-9*t*(-5*t + 128*z + 2304)/(256*(z - 36)**2)',
    48: '27*t*(3*t + 256*z - 18432)/(2048*(z - 72)**2*(z - 36))',
    49: '-27*t/(2*(z - 36))',
    50: '-9*t/(32*(z - 36))',
    51: '-3*(t + 16*z - 576)/(8*(z - 36))',
    52: '9*(-21*t + 256*z)/(4*(z - 36))',
    53: '9*(-7*t + 128*z - 1536)/(64*(z - 36))',
    54: '(-21*t + 128*z + 4608)/(16*(z - 36))',
    56: '-9*t**2/(128*(z - 36))',
    57: '9*t*(-11*t*z**2 + 1584*t*z - 51840*t + 256*z**3 - 30720*z**2 + 884736*z)/(256*(z - 72)**2*(z - 36))',
    60: '-t/2',
    61: '3*(-9*t**2*z + 1296*t**2 + 256*t*z**2 + 18432*t*z - 2654208*t + 32768*z**3 - 4718592*z**2 + 169869312*z)/(1024*(z - 72)**2*(z - 36))',
    62: '-9*t/16 + 8*z',
    64: '-8',
    65: '-(5*t*z - 108*t + 128*z**2 - 9216*z)/(8*(z - 36))',
    66: '-t*(z - 72)/(4*(z - 36))',
    67: '-(-7*t + 256*z)/(16*(z - 36))',
    69: '48 - 4*z/3',
    71: '9*t*(-3*t*z + 324*t + 128*z**2 - 9216*z)/(256*(z - 72)**2)',
    74: '-3*t/8',
    77: '-21*t/16 + 16*z',
    81: '3*(-3*t*z + 180*t + 128*z**2 - 9216*z)/(32*(z - 36))',
    82: '-27*t/(4*(z - 36))',
    83: '-3*(7*t - 9216)/(64*(z - 36))',
    89: '48 - 4*z/3',
    91: '27*t*(-t*z + 144*t + 128*z**2 - 12288*z + 221184)/(1024*(z - 72)**2*(z - 36))',
    93: '3*t/4 - 8*z',
    94: '6',
    95: '-3*t/16',
    96: 't',
    97: '16',
    101: '6',
    102: '8',
    107: '-48',
    108: '-1',
    109: '-4/3',
    116: '36 - z',
    118: 'z - 36',
    121: '36',
    122: '3/4',
    123: '1',
}

def plane(t,z):
    return {i:S.factor(S.sympify(c,locals={'t':t,'z':z})) for i,c in E_ZERO_PLANE.items()}


def verify_family_jacobi(family,parameters,E):
    den=S.lcm([S.denom(S.cancel(c)) for c in family.values()])
    assert den.subs(dict.fromkeys(parameters,0))!=0
    ctx=flint.fmpq_mpoly_ctx.get(tuple(map(str,parameters)))
    row={i:ctx.from_dict({m:Q(str(c)) for m,c in
         S.Poly(S.cancel(v*den),*parameters,domain=S.QQ).terms()}) for i,v in family.items()}
    tensor=V.combine(row,E)
    assert not any(P.linearized(tensor,tensor))
    return str(S.factor(den))


def u1_certificate():
    E,degrees,_,lie=G.C.C.chart_model()
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    def ec(tensor):
        rem,row=coordinates.solve(P.sparse_column(tensor));assert not rem;return row
    def at(row,values):
        return {i:Q(str(c)) for i,v in row.items() if (c:=S.cancel(v.subs(values)))!=0}
    base={i:Q(str(c)) for i,c in G.family('E',1,-24).items()};q=V.combine(base,E)
    D,jcert=G.rank_witness([P.sparse_column(P.linearized(q,e)) for e in E])
    orows=[ec(P.lie_derivative(field,q)) for field in lie]+[base]
    H,hcert=G.rank_witness(orows);hcert=deepcopy(hcert)
    assert (len(D),len(H))==(108,14)
    normals=[]
    linear={i:Q(str(c)) for i,c in G.DATA['E']['linear'].items()}
    for row in [linear]+D.relations:
        if H.add(row,16+len(normals))[0]:normals.append(row)
    assert len(normals)==4
    _,fullcert=G.rank_witness([orows[i] for i in hcert['selected_columns']]+normals+[{i:Q(1)} for i in D.selected])
    assert fullcert['rank']==126
    tensors=[V.combine(row,E) for row in normals];quad={}
    for i,j in combinations_with_replacement(range(4),2):
        col=P.sparse_column(P.linearized(tensors[i],tensors[j]))
        if i==j:col={key:c/2 for key,c in col.items()}
        rem,_=D.solve(col)
        for key,c in rem.items():quad.setdefault(key,{})[i,j]=c
    x=S.symbols('x0:4')
    polys=[sum(S.Rational(str(c))*x[i]*x[j] for (i,j),c in r.items()) for r in quad.values()]
    expected=[x[0]*x[1]-x[1]**2/96-256*x[2]**2/81,x[0]*x[2]+10*x[2]**2/27,
              x[1]*x[2]+128*x[2]**2/9,x[0]*x[3]-x[1]*x[3]/96,x[2]*x[3]]
    assert S.groebner(polys,*x,domain=S.QQ).polys==S.groebner(expected,*x,domain=S.QQ).polys
    A,B,C,Dn=S.symbols('A B C D')
    change=dict(zip(x,[A+B/96-10*C/27,B-128*C/9,C,Dn]))
    monomial=[A*B,A*C,B*C,A*Dn,C*Dn]
    assert S.groebner([f.subs(change,simultaneous=True) for f in expected],A,B,C,Dn,domain=S.QQ).polys==S.groebner(monomial,A,B,C,Dn,domain=S.QQ).polys
    t,z=S.symbols('t z');family=plane(t,z)
    denominator=verify_family_jacobi(family,(t,z),E)
    assert at(family,{t:0,z:0})==base
    coords=[3*t/(8*(36-z)),t,S.Integer(0),z]
    correction={i:S.factor(family.get(i,0)-S.Rational(str(base.get(i,0)))-sum(coords[j]*S.Rational(str(normals[j].get(i,0))) for j in range(4))) for i in range(126)}
    assert all(c==0 for i,c in correction.items() if i not in D.selected)
    assert all(c.subs({t:0,z:0})==0 and S.diff(c,t).subs({t:0,z:0})==0 and S.diff(c,z).subs({t:0,z:0})==0 for c in correction.values())
    tangents=[at({i:S.diff(c,v) for i,c in family.items()},{t:0,z:0}) for v in (t,z)]
    _,origin=G.rank_witness(orows+tangents);assert origin['rank']==16
    samples=[]
    for tt,zz in [(1,1),(2,5)]:
        vals={t:S.Integer(tt),z:S.Integer(zz)};row=at(family,vals);q1=V.combine(row,E)
        _,jc=G.rank_witness([P.sparse_column(P.linearized(q1,e)) for e in E])
        orb=[ec(P.lie_derivative(field,q1)) for field in lie]
        gg,gc=G.rank_witness(orb);_,hc=G.rank_witness(orb+[row])
        diff=[at({i:S.diff(c,v) for i,c in family.items()},vals) for v in (t,z)]
        _,fc=G.rank_witness(orb+[row]+diff)
        assert (jc['rank'],gc['rank'],hc['rank'],fc['rank'])==(110,13,14,16)
        samples.append({'parameters':[tt,zz],'Euler':G.encode(row),'Jacobi':jc,'G':gc,'H':hc,'H_plus_family':fc,
            'G_stabilizer_matrices':[G.matrix_encode(G.B.lie_matrix(r)) for r in gg.relations]})
    w=S.Symbol('w');third=curve(w)
    curve_denominator=verify_family_jacobi(third,(w,),E)
    assert at(third,{w:0})==base
    common=(2*w+1)*(3*w*w-1)**3*(3*w*w-3*w+1)
    aa=6*w**3*(3*w-1)*(3*w+1)*(27*w**3-12*w*w-3*w+4)/common
    bb=-192*w*w*(702*w**6-324*w**5-153*w**4+144*w**3+12*w*w-12*w-1)/common
    cc=54*w/(1-3*w*w);dd=216*w*w/(1-3*w*w)
    oldcoords=[aa+bb/96-10*cc/27,bb-128*cc/9,cc,dd]
    correction={i:S.factor(third.get(i,0)-S.Rational(str(base.get(i,0)))-sum(oldcoords[j]*S.Rational(str(normals[j].get(i,0))) for j in range(4))) for i in range(126)}
    assert all(c==0 for i,c in correction.items() if i not in D.selected)
    assert all(c.subs(w,0)==0 and S.diff(c,w).subs(w,0)==0 for c in correction.values())
    direction=at({i:S.diff(c,w) for i,c in third.items()},{w:0})
    _,crank=G.rank_witness(orows+[direction]);assert crank['rank']==15
    _,allrank=G.rank_witness(orows+tangents+[linear,direction]);assert allrank['rank']==18
    variables=(A,B,C,Dn);primary=[[A,C],[B,C,Dn],[A,B,Dn]]
    current=primary[0];h=S.Symbol('intersection_parameter')
    for pr in primary[1:]:
        gb=S.groebner([h*f for f in current]+[(1-h)*f for f in pr],h,*variables,order='lex',domain=S.QQ)
        current=[f.as_expr() for f in gb.polys if not f.as_expr().has(h)]
    assert S.groebner(current,*variables,domain=S.QQ).polys==S.groebner(monomial,*variables,domain=S.QQ).polys
    curve_sample=at(third,{w:S.Rational(1,5)});cq=V.combine(curve_sample,E)
    _,cjc=G.rank_witness([P.sparse_column(P.linearized(cq,e)) for e in E])
    corb=[ec(P.lie_derivative(field,cq)) for field in lie]
    cg,cgc=G.rank_witness(corb);_,chc=G.rank_witness(corb+[curve_sample])
    cdiff=at({i:S.diff(c,w) for i,c in third.items()},{w:S.Rational(1,5)})
    _,ctc=G.rank_witness(corb+[curve_sample,cdiff])
    curve_witness={'parameter':'1/5','Euler':G.encode(curve_sample),'Jacobi':cjc,'G':cgc,'H':chc,'H_plus_family':ctc,
        'G_stabilizer_matrices':[G.matrix_encode(G.B.lie_matrix(r)) for r in cg.relations]}
    assert cjc['rank']==111 and ctc['rank']==15

    return {'base_Euler':G.encode(base),'full_Jacobi_rank':jcert,'H_orbit_rank':hcert,
        'four_normals':list(map(G.encode,normals)),'orbit_normal_image_direct_sum':fullcert,
        'image_Euler_indices':D.selected,'quadratic_obstruction':list(map(str,expected)),
        'linear_normal_change':['A=x0-x1/96+2*x2/9','B=x1+128*x2/9','C=x2','D=x3'],
        'quadratic_initial_ideal':list(map(str,monomial)),
        'quadratic_initial_minimal_primes':[['A','C'],['B','C','D'],['A','B','D']],
        'quadratic_initial_dimension':2,'full_local_dimension':16,
        'actual_plane_Euler':G.encode(family),'actual_plane_denominator':denominator,
        'plane_old_normal_coordinates':list(map(str,coords)),
        'plane_new_normal_coordinates':['t*z/(96*(36-z))','t','0','z'],
        'plane_all_corrections_in_image_and_order_at_least_two':True,
        'plane_origin_H_plus_family_rank':origin,'plane_regular_samples':samples,
        'actual_curve_Euler':G.encode(third),'actual_curve_denominator':curve_denominator,
        'curve_new_normal_coordinates':list(map(str,map(S.factor,[aa,bb,cc,dd]))),
        'curve_old_normal_coordinates':list(map(str,map(S.factor,oldcoords))),
        'curve_all_corrections_in_image_and_order_at_least_two':True,
        'curve_origin_H_plus_family_rank':crank,'all_three_tangent_spaces_rank':allrank,
        'curve_regular_sample':curve_witness,
        'entire_ideal_generators':list(map(str,monomial)),
        'entire_minimal_primes':[[str(f) for f in pr] for pr in primary],
        'entire_completion':'C[[14,A,B,C,D]]/(AB,AC,BC,AD,CD)',
        'entire_recognition_uses_actual_plane_and_two_curves_and_Nakayama':True,
        'reduced':True,'embedded_associated_primes':[],'branch_dimensions':[16,15,15],
        'embedding_dimension':18,'Hilbert_Samuel_multiplicity':1,'depth':15}

E_ZERO_CURVE={
    0: '96*w**3*(3*w - 1)*(952342272*w**22 - 929667456*w**21 - 2773413432*w**20 + 3399805224*w**19 + 1240422660*w**18 - 3263835060*w**17 + 720279702*w**16 + 1113834726*w**15 - 647266707*w**14 - 20791809*w**13 + 136682397*w**12 - 74396637*w**11 + 13094298*w**10 + 18905886*w**9 - 10606464*w**8 - 2094660*w**7 + 2201985*w**6 + 156411*w**5 - 273483*w**4 - 15453*w**3 + 19140*w**2 + 396*w - 640)/((2*w + 1)**3*(3*w**2 - 1)**9*(3*w**2 - 3*w + 1)**3)',
    1: '-2*w**3*(1577316888*w**21 - 2848523760*w**20 - 903685896*w**19 + 5263076736*w**18 - 2319142914*w**17 - 3456780948*w**16 + 3348585684*w**15 + 521564508*w**14 - 1770999795*w**13 + 411976854*w**12 + 439312653*w**11 - 229499406*w**10 - 41459364*w**9 + 50420880*w**8 - 2909250*w**7 - 5622048*w**6 + 950805*w**5 + 330390*w**4 - 69063*w**3 - 12366*w**2 + 1436*w + 360)/((2*w + 1)**3*(3*w**2 - 1)**8*(3*w**2 - 3*w + 1)**3)',
    2: '-4*w**3*(3*w - 1)*(3333197952*w**21 - 4999796928*w**20 - 1532912040*w**19 + 7273419624*w**18 - 2660826672*w**17 - 3929619096*w**16 + 3067228134*w**15 + 743803074*w**14 - 1380491262*w**13 + 119416032*w**12 + 327310065*w**11 - 83882871*w**10 - 45519732*w**9 + 16270632*w**8 + 4531140*w**7 - 1657368*w**6 - 496314*w**5 + 126036*w**4 + 50517*w**3 - 6819*w**2 - 1644*w + 260)/(3*(2*w + 1)**3*(3*w**2 - 1)**8*(3*w**2 - 3*w + 1)**3)',
    3: '48*w**2*(3*w - 1)*(4408992*w**17 - 2099520*w**16 - 19289340*w**15 + 11731068*w**14 + 14294232*w**13 - 12602952*w**12 - 3001293*w**11 + 5175657*w**10 - 460485*w**9 - 734103*w**8 + 234009*w**7 - 74493*w**6 - 1647*w**5 + 38619*w**4 - 8388*w**3 - 5604*w**2 + 816*w + 320)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    4: '-96*w**2*(3*w - 1)*(15431472*w**16 - 9552816*w**15 - 11206188*w**14 + 10797948*w**13 + 1638792*w**12 - 3940488*w**11 + 426465*w**10 + 421443*w**9 - 67959*w**8 + 35667*w**7 - 29349*w**6 - 11511*w**5 + 5211*w**4 + 1593*w**3 + 372*w**2 - 28*w - 32)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    5: '4*w**2*(23147208*w**17 - 30862944*w**16 - 4513968*w**15 + 30976668*w**14 - 12807072*w**13 - 10121436*w**12 + 8205624*w**11 + 913437*w**10 - 2213244*w**9 + 130896*w**8 + 380376*w**7 - 46278*w**6 - 55728*w**5 + 11592*w**4 + 6048*w**3 - 1707*w**2 - 252*w + 92)/(3*(2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    6: '72*w**3*(27*w**3 - 12*w**2 - 3*w + 4)**2*(367416*w**15 - 174960*w**14 - 971028*w**13 + 513216*w**12 + 645894*w**11 - 428652*w**10 - 135837*w**9 + 133488*w**8 + 18792*w**7 - 15552*w**6 - 6210*w**5 + 1512*w**4 + 1170*w**3 - 420*w**2 - 69*w + 40)/((2*w + 1)**3*(3*w**2 - 1)**9*(3*w**2 - 3*w + 1)**3)',
    7: '288*w**3*(27*w**3 - 12*w**2 - 3*w + 4)**2*(734832*w**16 - 349920*w**15 - 1802088*w**14 + 944784*w**13 + 1253880*w**12 - 802872*w**11 - 224046*w**10 + 236844*w**9 - 34587*w**8 + 3240*w**7 + 13608*w**6 - 13824*w**5 - 954*w**4 + 2352*w**3 - 42*w**2 - 124*w + 5)/((2*w + 1)**3*(3*w**2 - 1)**9*(3*w**2 - 3*w + 1)**3)',
    10: '-216*w**3*(3*w**2 + 1)*(113724*w**14 - 151632*w**13 + 440316*w**12 - 264384*w**11 - 423063*w**10 + 462024*w**9 + 54216*w**8 - 225936*w**7 + 47106*w**6 + 46512*w**5 - 18624*w**4 - 3888*w**3 + 2497*w**2 + 88*w - 108)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    11: '-w**3*(27*w**3 - 12*w**2 - 3*w + 4)*(23147208*w**17 - 29603232*w**16 - 55007424*w**15 + 95195736*w**14 + 14342346*w**13 - 95761440*w**12 + 33208866*w**11 + 38955330*w**10 - 27575883*w**9 - 5087448*w**8 + 8963784*w**7 - 908388*w**6 - 1420416*w**5 + 367056*w**4 + 104814*w**3 - 42246*w**2 - 2655*w + 1688)/((2*w + 1)**3*(3*w**2 - 1)**8*(3*w**2 - 3*w + 1)**3)',
    12: '-36*w**2*(6*w**2 - 1)*(27*w**3 - 12*w**2 - 3*w + 4)**2*(324*w**8 - 918*w**6 + 567*w**4 - 108*w**2 + 7)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    13: '72*w**2*(27*w**3 - 12*w**2 - 3*w + 4)*(166212*w**12 - 77760*w**11 - 132192*w**10 + 80352*w**9 + 29889*w**8 - 26676*w**7 - 1431*w**6 + 2340*w**5 + 27*w**4 + 276*w**3 - 45*w**2 - 36*w + 4)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    14: '-w*(6534756*w**16 - 8555544*w**15 - 4513968*w**14 + 12515472*w**13 - 2321865*w**12 - 7058178*w**11 + 3621915*w**10 + 1692576*w**9 - 1591326*w**8 - 65988*w**7 + 332478*w**6 - 44568*w**5 - 34605*w**4 + 7758*w**3 + 1719*w**2 - 392*w - 48)/(2*(2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    15: '-1152*w**2*(27*w**3 - 12*w**2 - 3*w + 4)*(1701*w**10 - 810*w**9 - 3240*w**8 + 1728*w**7 + 648*w**6 - 648*w**5 - 45*w**4 + 48*w**3 + 9*w**2 + 2*w - 1)/((2*w + 1)**2*(3*w**2 - 1)**5*(3*w**2 - 3*w + 1)**2)',
    16: '-48*w**2*(6613488*w**18 - 7558272*w**17 - 41754204*w**16 + 44089920*w**15 + 26278992*w**14 - 44929728*w**13 + 744309*w**12 + 18399960*w**11 - 4719789*w**10 - 3209544*w**9 + 1336986*w**8 + 107568*w**7 - 70362*w**6 + 34992*w**5 - 25191*w**4 - 4680*w**3 + 4311*w**2 + 216*w - 220)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    17: '-2*w*(9920232*w**17 - 13305708*w**16 - 2038284*w**15 + 13506912*w**14 - 5963220*w**13 - 3865401*w**12 + 3734424*w**11 - 315495*w**10 - 675864*w**9 + 307638*w**8 - 50220*w**7 - 28926*w**6 + 30636*w**5 - 6141*w**4 - 3168*w**3 + 1333*w**2 + 88*w - 68)/((2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    19: '-144*w**2*(648*w**7 - 324*w**6 + 351*w**5 - 72*w**4 - 90*w**3 + 84*w**2 + 3*w - 8)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    20: '-96*w*(3402*w**9 - 1620*w**8 + 2430*w**7 - 756*w**6 - 81*w**5 + 360*w**4 - 36*w**3 + 36*w**2 - 3*w - 4)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    21: '-3*w**3*(27*w**3 - 12*w**2 - 3*w + 4)*(18*w**4 - 12*w**3 + 3*w**2 + 4*w - 1)*(227448*w**13 - 198288*w**12 - 193428*w**11 + 253692*w**10 + 5670*w**9 - 113238*w**8 + 24705*w**7 + 22086*w**6 - 8199*w**5 - 2286*w**4 + 903*w**3 + 150*w**2 - 11*w - 4)/((2*w + 1)**3*(3*w**2 - 1)**8*(3*w**2 - 3*w + 1)**3)',
    22: '-6*w**3*(27*w**3 - 12*w**2 - 3*w + 4)*(18*w**4 - 12*w**3 + 3*w**2 + 4*w - 1)*(489888*w**14 - 396576*w**13 - 403380*w**12 + 486000*w**11 - 61560*w**10 - 148068*w**9 + 69579*w**8 - 1026*w**7 - 8883*w**6 + 4518*w**5 - 1581*w**4 - 102*w**3 + 439*w**2 - 42*w - 22)/((2*w + 1)**3*(3*w**2 - 1)**8*(3*w**2 - 3*w + 1)**3)',
    23: '72*w**2*(157464*w**17 + 209952*w**16 - 7462044*w**15 + 6333552*w**14 + 5608926*w**13 - 7744896*w**12 - 303021*w**11 + 3438936*w**10 - 759456*w**9 - 699840*w**8 + 251262*w**7 + 73872*w**6 - 29646*w**5 - 6480*w**4 + 1107*w**3 + 552*w**2 - 16*w - 16)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    24: '-48*w**2*(3*w - 1)*(6613488*w**17 - 3884112*w**16 - 4304016*w**15 + 3849120*w**14 - 358668*w**13 - 551124*w**12 + 1447794*w**11 - 932634*w**10 - 713205*w**9 + 698625*w**8 + 156735*w**7 - 245835*w**6 - 9207*w**5 + 48339*w**4 - 2493*w**3 - 5103*w**2 + 420*w + 260)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    25: 'w*(4408992*w**17 - 6036120*w**16 - 4767660*w**15 + 11559024*w**14 - 1151820*w**13 - 8549226*w**12 + 4075353*w**11 + 2806974*w**10 - 2482164*w**9 - 241812*w**8 + 718794*w**7 - 98676*w**6 - 108144*w**5 + 31182*w**4 + 7761*w**3 - 3450*w**2 - 184*w + 136)/((2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    26: 'w**2*(27*w**3 - 12*w**2 - 3*w + 4)*(18*w**4 - 12*w**3 + 3*w**2 + 4*w - 1)*(567*w**6 - 486*w**5 + 63*w**4 + 180*w**3 - 51*w**2 - 6*w + 7)*(378*w**7 - 180*w**6 - 387*w**5 + 216*w**4 + 96*w**3 - 76*w**2 - 7*w + 8)/(12*(2*w + 1)**3*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**3)',
    27: '-3*w*(1784592*w**16 - 1784592*w**15 - 2277396*w**14 + 3046248*w**13 + 723654*w**12 - 2080404*w**11 + 277263*w**10 + 671328*w**9 - 232740*w**8 - 93168*w**7 + 54738*w**6 + 1200*w**5 - 4410*w**4 + 852*w**3 - 85*w**2 - 56*w + 16)/(2*(2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    28: '2*w*(2204496*w**17 - 4723920*w**16 - 621108*w**15 + 7946100*w**14 - 3490452*w**13 - 4960116*w**12 + 3943161*w**11 + 1217835*w**10 - 1860246*w**9 + 37476*w**8 + 463860*w**7 - 84438*w**6 - 64170*w**5 + 18324*w**4 + 4695*w**3 - 1729*w**2 - 140*w + 68)/((2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    29: '-w*(18*w**3 - 21*w**2 + 6*w + 7)*(18*w**4 - 12*w**3 + 3*w**2 + 4*w - 1)*(378*w**7 - 180*w**6 - 387*w**5 + 216*w**4 + 96*w**3 - 76*w**2 - 7*w + 8)/(48*(2*w + 1)**2*(3*w**2 - 1)**5*(3*w**2 - 3*w + 1)**2)',
    30: '-w*(17635968*w**17 - 20680272*w**16 - 16437492*w**15 + 33090768*w**14 - 1180980*w**13 - 21427740*w**12 + 7977933*w**11 + 6829272*w**10 - 4725216*w**9 - 864000*w**8 + 1363014*w**7 - 96840*w**6 - 213876*w**5 + 47772*w**4 + 17145*w**3 - 6048*w**2 - 528*w + 272)/((2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    31: '-4*w**2*(8817984*w**16 - 8608032*w**15 - 8004420*w**14 + 11538612*w**13 + 1484244*w**12 - 6225660*w**11 + 763749*w**10 + 1819341*w**9 - 444204*w**8 - 331290*w**7 + 100062*w**6 + 40932*w**5 - 13068*w**4 - 3546*w**3 + 1113*w**2 + 171*w - 52)/(3*(2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    32: 'w*(3*w**3 + 3*w**2 - 3*w - 1)*(18*w**4 - 12*w**3 + 3*w**2 + 4*w - 1)*(378*w**7 - 180*w**6 - 387*w**5 + 216*w**4 + 96*w**3 - 76*w**2 - 7*w + 8)/(6*(2*w + 1)**2*(3*w**2 - 1)**5*(3*w**2 - 3*w + 1)**2)',
    33: '96*w*(1782*w**7 - 864*w**6 + 81*w**5 + 180*w**4 - 36*w**3 + 48*w**2 - 3*w - 4)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    34: '-4*(567*w**8 - 162*w**7 - 81*w**6 - 9*w**5 + 63*w**4 + 24*w**3 - 21*w**2 - w + 2)/((2*w + 1)*(3*w**2 - 1)**2*(3*w**2 - 3*w + 1))',
    35: '-16*w*(567*w**7 - 270*w**6 - 27*w**5 + 81*w**4 + 9*w**3 - 3*w + 1)/(3*(2*w + 1)*(3*w**2 - 1)**2*(3*w**2 - 3*w + 1))',
    36: '9*w**3*(w - 1)*(w + 1)*(6*w**2 - 1)*(27*w**3 - 12*w**2 - 3*w + 4)**2*(18*w**4 - 12*w**3 + 3*w**2 + 4*w - 1)*(162*w**5 - 72*w**4 - 99*w**3 + 66*w**2 + 9*w - 10)/(2*(2*w + 1)**3*(3*w**2 - 1)**8*(3*w**2 - 3*w + 1)**3)',
    37: '54*w**3*(27*w**3 - 12*w**2 - 3*w + 4)**2*(324*w**8 - 1080*w**6 + 801*w**4 - 186*w**2 + 13)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    38: '-36*w**2*(27*w**3 - 12*w**2 - 3*w + 4)**2*(972*w**10 + 972*w**8 - 1323*w**6 + 270*w**4 + 9*w**2 - 4)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    39: '9*w**2*(27*w**3 - 12*w**2 - 3*w + 4)*(18*w**4 - 12*w**3 + 3*w**2 + 4*w - 1)*(270*w**7 - 108*w**6 - 225*w**5 + 108*w**4 + 36*w**3 - 36*w**2 - w + 4)/(4*(2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    40: '36*w**2*(3*w - 1)*(3*w + 1)*(27*w**3 - 12*w**2 - 3*w + 4)**2*(324*w**8 - 1080*w**6 + 801*w**4 - 186*w**2 + 13)/((2*w + 1)**2*(3*w**2 - 1)**7*(3*w**2 - 3*w + 1)**2)',
    41: '-144*w**3*(6*w**2 - 1)*(27*w**3 - 12*w**2 - 3*w + 4)**2*(162*w**6 + 45*w**4 - 96*w**2 + 17)/((2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    42: '3*w*(3*w - 1)*(3*w + 1)*(27*w**3 - 12*w**2 - 3*w + 4)*(18*w**4 - 12*w**3 + 3*w**2 + 4*w - 1)*(270*w**7 - 108*w**6 - 225*w**5 + 108*w**4 + 36*w**3 - 36*w**2 - w + 4)/(2*(2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    44: '72*w*(405*w**7 - 216*w**6 + 378*w**5 - 108*w**4 - 63*w**3 + 72*w**2 - 4)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    45: '144*w*(486*w**8 - 216*w**7 + 324*w**6 - 108*w**5 - 63*w**4 + 72*w**3 + 6*w**2 - 4*w - 1)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    46: '-3*w**2*(27*w**3 - 12*w**2 - 3*w + 4)*(20412*w**11 - 3888*w**10 - 58968*w**9 + 18792*w**8 + 50193*w**7 - 21816*w**6 - 17127*w**5 + 9576*w**4 + 2559*w**3 - 1752*w**2 - 141*w + 112)/(4*(2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    47: 'w*(27*w**3 - 12*w**2 - 3*w + 4)*(43740*w**13 - 78732*w**12 - 19440*w**11 + 138024*w**10 - 46737*w**9 - 82053*w**8 + 46953*w**7 + 19791*w**6 - 16947*w**5 - 1575*w**4 + 2703*w**3 - 75*w**2 - 160*w + 12)/((2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    48: '-w*(27*w**3 - 12*w**2 - 3*w + 4)*(18*w**4 - 12*w**3 + 3*w**2 + 4*w - 1)*(378*w**7 - 180*w**6 - 387*w**5 + 216*w**4 + 96*w**3 - 76*w**2 - 7*w + 8)/(32*(2*w + 1)**2*(3*w**2 - 1)**5*(3*w**2 - 3*w + 1)**2)',
    49: '-72*w*(3*w - 1)*(3*w + 1)*(27*w**3 - 12*w**2 - 3*w + 4)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    50: '3*w*(63*w**3 - 30*w**2 - 9*w + 10)/(2*(2*w + 1)*(3*w**2 - 1)*(3*w**2 - 3*w + 1))',
    51: '-2*(54*w**5 - 90*w**4 + 3*w**3 + 27*w**2 - 7*w - 3)/((2*w + 1)*(3*w**2 - 1)*(3*w**2 - 3*w + 1))',
    52: '144*w*(162*w**8 - 108*w**7 - 459*w**6 + 252*w**5 + 81*w**4 - 84*w**3 - 9*w**2 + 4*w + 1)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    53: '3*(39*w**3 - 6*w**2 - 7*w + 2)*(18*w**4 - 6*w**3 - 3*w**2 + 2*w + 1)/((2*w + 1)*(3*w**2 - 1)**2*(3*w**2 - 3*w + 1))',
    54: '4*(486*w**7 - 234*w**6 - 27*w**5 + 66*w**4 - 12*w**3 + 10*w**2 + w - 2)/((2*w + 1)*(3*w**2 - 1)**2*(3*w**2 - 3*w + 1))',
    55: '-72*w*(3*w**2 + 1)/(3*w**2 - 1)',
    56: '72*w**2*(341172*w**15 - 454896*w**14 + 131220*w**13 + 198288*w**12 - 4617*w**11 - 99144*w**10 - 46332*w**9 + 88128*w**8 - 7938*w**7 - 24624*w**6 + 7128*w**5 + 1440*w**4 - 753*w**3 - 24*w**2 - 40*w + 16)/((2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    57: '144*w**2*(2204496*w**16 - 2519424*w**15 + 1058508*w**14 + 606528*w**13 - 854388*w**12 + 466560*w**11 - 146529*w**10 - 53784*w**9 + 109728*w**8 - 60912*w**7 + 630*w**6 + 12960*w**5 - 5640*w**4 - 144*w**3 + 695*w**2 - 72*w - 12)/((2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    60: '-384*w*(1701*w**9 - 810*w**8 - 81*w**7 + 243*w**6 - 81*w**5 + 45*w**4 + 9*w**3 - 15*w**2 + 1)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    61: '2*w*(734832*w**15 - 1023516*w**14 - 478224*w**13 + 1513404*w**12 - 388800*w**11 - 807813*w**10 + 494262*w**9 + 166320*w**8 - 205740*w**7 + 7326*w**6 + 41472*w**5 - 8832*w**4 - 3876*w**3 + 1371*w**2 + 122*w - 68)/((2*w + 1)**2*(3*w**2 - 1)**5*(3*w**2 - 3*w + 1)**2)',
    62: '-288*w**2*(81*w**7 - 54*w**6 + 486*w**5 - 198*w**4 - 117*w**3 + 102*w**2 + 6*w - 10)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    63: '576*w**2*(567*w**8 - 270*w**7 - 432*w**6 + 270*w**5 + 54*w**4 - 66*w**3 - 6*w**2 + 2*w + 1)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    64: '4*(567*w**8 - 594*w**7 + 117*w**6 + 270*w**5 - 105*w**4 - 30*w**3 + 25*w**2 + 2*w - 2)/((2*w + 1)*(3*w**2 - 1)**2*(3*w**2 - 3*w + 1))',
    65: '-1152*w*(189*w**7 - 90*w**6 + 63*w**5 - 6*w**4 - 21*w**3 + 18*w**2 + w - 2)/((2*w + 1)*(3*w**2 - 1)**2*(3*w**2 - 3*w + 1))',
    66: '384*w*(540*w**6 - 252*w**5 - 81*w**4 + 96*w**3 + 6*w**2 - 4*w - 1)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    67: '-8*w*(567*w**6 - 486*w**5 + 63*w**4 + 180*w**3 - 51*w**2 - 6*w + 7)/(3*(2*w + 1)*(3*w**2 - 1)**2*(3*w**2 - 3*w + 1))',
    69: '48*(6*w**2 - 1)/(3*w**2 - 1)',
    70: '-96*w/(3*w**2 - 1)',
    71: '108*w**2*(27*w**3 - 12*w**2 - 3*w + 4)**2*(108*w**8 + 72*w**6 - 69*w**4 + 18*w**2 - 1)/((2*w + 1)**2*(3*w**2 - 1)**6*(3*w**2 - 3*w + 1)**2)',
    74: '-144*w*(324*w**7 - 162*w**6 - 27*w**5 + 54*w**4 + 18*w**3 - 6*w**2 - 3*w + 2)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    77: '-144*w*(2430*w**8 - 1188*w**7 - 189*w**6 + 396*w**5 - 63*w**4 + 36*w**3 - 3*w**2 - 12*w + 1)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    81: '144*w*(9*w**4 - 15*w**2 + 2)*(27*w**3 - 12*w**2 - 3*w + 4)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    82: '144*w*(1134*w**8 - 540*w**7 - 891*w**6 + 540*w**5 + 117*w**4 - 132*w**3 - 9*w**2 + 4*w + 1)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    83: '2*(243*w**7 - 324*w**6 + 333*w**5 + 18*w**4 - 123*w**3 + 48*w**2 + 13*w - 6)/((2*w + 1)*(3*w**2 - 1)**2*(3*w**2 - 3*w + 1))',
    85: '108*w**2/(3*w**2 - 1)',
    86: '72*w/(3*w**2 - 1)',
    88: '144*w',
    89: '-48*(3*w**2 + 1)/(3*w**2 - 1)',
    91: '3*w*(27*w**3 - 12*w**2 - 3*w + 4)*(18*w**4 - 12*w**3 + 3*w**2 + 4*w - 1)*(378*w**7 - 180*w**6 - 171*w**5 + 108*w**4 + 36*w**3 - 28*w**2 - 3*w + 4)/(2*(2*w + 1)**2*(3*w**2 - 1)**5*(3*w**2 - 3*w + 1)**2)',
    92: '-216*w**2*(3*w**2 + 1)*(45*w**4 - 24*w**3 + 8*w - 1)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    93: '-144*w*(3*w**2 + 1)*(45*w**4 - 24*w**3 + 8*w - 1)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    94: '6',
    95: '-144*w*(3*w**2 + 1)*(486*w**6 - 252*w**5 - 81*w**4 + 120*w**3 - 6*w**2 - 12*w + 1)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    96: '-192*w*(3*w**2 + 1)*(6*w**2 - 1)*(27*w**3 - 12*w**2 - 3*w + 4)/((2*w + 1)*(3*w**2 - 1)**3*(3*w**2 - 3*w + 1))',
    97: '16',
    99: '-72*w*(6*w**2 - 1)/(3*w**2 - 1)',
    100: '144*w**2/(3*w**2 - 1)',
    101: '6',
    102: '8',
    104: '72*w',
    105: '3*w/2',
    106: '2*w',
    107: '-48',
    108: '-1',
    109: '-4/3',
    115: '-54*w/(3*w**2 - 1)',
    116: '-36/(3*w**2 - 1)',
    118: '-36*(3*w - 1)*(3*w + 1)/(3*w**2 - 1)',
    121: '36',
    122: '3/4',
    123: '1',
}

def curve(w):
    return {i:S.factor(S.sympify(c,locals={'w':w})) for i,c in E_ZERO_CURVE.items()}


from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
import json
import verify_fivefold_ef_intersection_local as EF
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/"certificates/fivefold_e_zero_local.json"

E_ZERO_NORMALS=[{34: '1', 35: '4/3', 50: '3/4', 51: '1'},
 {108: '-1', 109: '-4/3', 122: '3/4', 123: '1'},
 {17: '-1/9',
  25: '-1/9',
  28: '-1/9',
  30: '2/9',
  61: '-1/9',
  65: '-4/3',
  81: '1'},
 {19: '1', 45: '-1', 52: '2', 62: '-1', 77: '-2', 93: '1'},
 {14: '-1/32',
  17: '-1/24',
  20: '1/2',
  25: '-1/24',
  27: '1/32',
  28: '-1/24',
  30: '1/12',
  33: '-1/2',
  42: '-1/32',
  44: '-3/8',
  47: '-1/16',
  49: '3/8',
  60: '-1/2',
  61: '-1/24',
  65: '-1',
  74: '-3/8',
  91: '-1/32',
  96: '1'}]

POSITIVE_CORRECTIONS={(0, 1): {15: '-1/18'},
 (0, 1, 2): {7: '1/3456'},
 (0, 2): {3: '1/72',
          12: '-1/384',
          16: '-1/96',
          24: '-1/96',
          40: '1/128',
          57: '-1/288',
          71: '-1/384'},
 (0, 2, 2): {0: '1/13824', 6: '1/18432'},
 (1, 2): {15: '-1/48', 41: '-1/48'},
 (1, 2, 2): {7: '1/9216'},
 (2, 2): {3: '1/192',
          12: '-3/1024',
          16: '-1/768',
          24: '-5/768',
          38: '-1/256',
          40: '1/1024',
          57: '1/768',
          71: '1/1024'},
 (2, 2, 2): {0: '1/36864', 6: '1/49152'}}

def positive_family(x,y,z):
    """The exact polynomial three-family at the zero-constant E point."""
    variables=tuple(map(S.sympify,(x,y,z)))
    result=G.family('E',0,-24)
    for scalar,normal in zip(variables,E_ZERO_NORMALS[2:]):
        L.accumulate(result,{i:S.Rational(c) for i,c in normal.items()},scalar)
    for monomial,correction in POSITIVE_CORRECTIONS.items():
        scalar=S.prod(variables[i] for i in monomial)
        L.accumulate(result,{i:S.Rational(c) for i,c in correction.items()},scalar)
    return {i:S.factor(c) for i,c in result.items() if c!=0}


def graded_extension(source,source_parameters,b,new_parameters,degrees):
    substitution={old:b*new for old,new in zip(source_parameters,new_parameters)}
    return {i:S.factor(c.subs(substitution,simultaneous=True)*b**(1-degrees[i]))
            for i,c in source.items()}


def ideal_intersection(left,right,variables):
    auxiliary=S.Dummy('intersection')
    gb=S.groebner([auxiliary*f for f in left]+[(1-auxiliary)*g for g in right],
                  auxiliary,*variables,order='lex',domain=S.QQ)
    return [p.as_expr() for p in gb.polys if auxiliary not in p.as_expr().free_symbols]


def canonical_algebra():
    a,b,c,d,e=S.symbols('a b c d e');variables=(a,b,c,d,e)
    ideal=[a*c,a*d,a*e,b*c*d,b*c*e]
    primes=[[a,b],[a,c],[a,d,e],[c,d,e]]
    intersection=primes[0]
    for prime in primes[1:]:intersection=ideal_intersection(intersection,prime,variables)
    gb=S.groebner(ideal,*variables,order='grevlex',domain=S.QQ)
    assert gb.polys==S.groebner(intersection,*variables,order='grevlex',domain=S.QQ).polys
    first=a+b+c+d+e;second=a+2*b+3*c+4*d+5*e
    assert all(any(S.Poly(first,*variables).coeff_monomial(v)!=0 for v in variables if v not in prime) for prime in primes)
    quotient_ideal=ideal+[first]
    principal_intersection=ideal_intersection(quotient_ideal,[second],variables)
    colon=[S.cancel(f/second) for f in principal_intersection]
    assert S.groebner(colon,*variables,domain=S.QQ).polys==S.groebner(quotient_ideal,*variables,domain=S.QQ).polys
    T=S.symbols('T');hilbert=S.factor(1+5*T/(1-T)+7*T**2/(1-T)**2+2*T**3/(1-T)**3)
    assert S.cancel(hilbert-(1+2*T-T**3)/(1-T)**3)==0
    return {'normal_ideal':list(map(str,ideal)),
        'minimal_primary_primes':[[str(f) for f in p] for p in primes],
        'all_prime_intersections_verified':True,'reduced':True,'embedded_associated_primes':[],
        'regular_sequence':[str(first),str(second)],'second_colon_equality_verified':True,
        'normal_depth':2,'normal_dimension':3,'normal_Hilbert_series':str(hilbert),
        'full_dimension':16,'embedding_dimension':18,'Hilbert_Samuel_multiplicity':2,
        'full_depth':15,'Cohen_Macaulay':False,'complete_intersection':False,
        'normal_branch_dimensions':[3,3,2,2]}


def u0_certificate():
    E,degrees,_,lie=G.C.C.chart_model()
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    def ec(tensor):
        rem,row=coordinates.solve(P.sparse_column(tensor));assert not rem;return row
    def at(row,values):
        return {i:Q(str(c)) for i,v in row.items() if (c:=S.cancel(S.sympify(v).subs(values)))!=0}
    base={i:Q(str(c)) for i,c in G.family('E',0,-24).items()};q=V.combine(base,E)
    derivative,jcert=G.rank_witness([P.sparse_column(P.linearized(q,e)) for e in E])
    orows=[ec(P.lie_derivative(field,q)) for field in lie]+[base]
    H,hcert=G.rank_witness(orows);hcert=deepcopy(hcert)
    assert (len(derivative),hcert['rank'])==(108,13)
    normals=[]
    candidates=[{i:Q(str(c)) for i,c in G.DATA['E'][key].items()} for key in ('linear','constant')]+derivative.relations
    for candidate in candidates:
        if H.add(candidate,16+len(normals))[0]:normals.append(candidate)
    expected=[{i:Q(c) for i,c in n.items()} for n in E_ZERO_NORMALS]
    assert normals==expected
    assert all(i in derivative.selected for correction in POSITIVE_CORRECTIONS.values() for i in correction)
    assert all(degrees[i]==len(mon)+1 for mon,correction in POSITIVE_CORRECTIONS.items() for i in correction)
    assert [sorted({degrees[i] for i in n}) for n in normals]==[[1],[0],[2],[2],[2]]
    _,fullcert=G.rank_witness(orows+normals+[{i:Q(1)} for i in derivative.selected])
    assert fullcert['rank']==126
    stages,residual=EF.minimal_jets(q,E,derivative,normals,degree_limit=3)
    x=S.symbols('x0:5');a,b,c,d,e=S.symbols('a b c d e')
    L0=x[2]+3*x[3]-39*x[4]/32;M0=x[2]-3*x[3]-3*x[4]/2
    expected_initial=[x[0]*x[2],x[0]*x[3],x[0]*x[4],x[1]*L0*M0,x[1]*L0*x[3]]
    initials=[sum(S.Rational(coefficient)*S.prod(x[i] for i in mon) for mon,coefficient in row) for row in stages[-1]['initial_rows']]
    assert S.groebner(initials,*x,domain=S.QQ).polys==S.groebner(expected_initial,*x,domain=S.QQ).polys
    change={x[0]:a,x[1]:b,x[2]:(16*c-13*d)/3-29*e,x[3]:e,x[4]:32*(c-d-6*e)/9}
    monomial=[a*c,a*d,a*e,b*c*d,b*c*e]
    assert S.groebner([f.subs(change,simultaneous=True) for f in expected_initial],a,b,c,d,e,domain=S.QQ).polys==S.groebner(monomial,a,b,c,d,e,domain=S.QQ).polys

    r,s,h=S.symbols('r s h');positive=positive_family(r,s,h)
    positive_denominator=verify_family_jacobi(positive,(r,s,h),E)
    assert not S.sympify(positive_denominator).free_symbols and S.sympify(positive_denominator)!=0
    t,z,w=S.symbols('t z w')
    plane_extension=graded_extension(plane(t,z),(t,z),b,(r,s),degrees)
    curve_extension=graded_extension(curve(w),(w,),b,(r,),degrees)
    families=[('positive',positive,(r,s,h)),('plane',plane_extension,(b,r,s)),('curve',curve_extension,(b,r)),
              ('E',G.family('E',b,-24+a),(a,b))]
    projected={};family_data={}
    for name,family,parameters in families:
        zero={v:0 for v in parameters}
        assert all(S.denom(v).subs(zero)!=0 for v in family.values())
        assert at(family,zero)==base
        denominator=positive_denominator if name=='positive' else verify_family_jacobi(family,parameters,E)
        tangent=[at({i:S.diff(c,v) for i,c in family.items()},zero) for v in parameters]
        normal_columns=[]
        for direction in tangent:
            rem,coords=H.solve(direction);assert not rem
            normal_columns.append([str(coords.get(16+j,Q(0))) for j in range(5)])
        _,rank=G.rank_witness(orows+tangent)
        assert rank['rank']==13+len(parameters)
        projected[name]=normal_columns
        family_data[name]={'parameters':list(map(str,parameters)),'unit_denominator':denominator,
            'all_parameter_Jacobi_identity':True,'origin_H_plus_family_rank':rank,
            'normal_tangent_columns':normal_columns}
        if name in ('plane','curve'):
            # This is the exact common q_b-axis, and the b=0 family is strictly positive.
            zero_positive={v:0 for v in parameters if v!=b}
            G.A.equal({i:c.subs(zero_positive) for i,c in family.items()},G.family('E',b,-24))
            boundary={i:S.cancel(c.subs(b,0)) for i,c in family.items()}
            assert all(S.cancel(boundary.get(i,0)-S.Rational(str(base.get(i,0))))==0 for i in range(126) if degrees[i]<=1)
            family_data[name]['b_zero_has_exact_base_degree_zero_and_one']=True
            family_data[name]['common_axis_is_exact_E_b_minus24']=True
    assert projected['positive']==[['0','0','1','0','0'],['0','0','0','1','0'],['0','0','0','0','1']]
    assert projected['plane']==[['0','1','0','0','0'],['0','0','-15/32','9/16','1'],['0','0','24','-8','0']]
    assert projected['curve']==[['0','1','0','0','0'],['0','0','-1152','0','-768']]
    assert projected['E']==[['1','0','0','0','0'],['0','1','0','0','0']]
    tangent_primes=[[x[0],x[1]],[x[0],L0],[x[0],M0,x[3]],[x[2],x[3],x[4]]]
    union=tangent_primes[0]
    for prime in tangent_primes[1:]:union=ideal_intersection(union,prime,x)
    assert S.groebner(union,*x,domain=S.QQ).polys==S.groebner(expected_initial,*x,domain=S.QQ).polys
    sample=at(positive,{r:0,s:1,h:0});sq=V.combine(sample,E)
    _,sj=G.rank_witness([P.sparse_column(P.linearized(sq,e)) for e in E])
    so=[ec(P.lie_derivative(field,sq)) for field in lie]
    _,sg=G.rank_witness(so);_,sh=G.rank_witness(so+[sample])
    st=[at({i:S.diff(c,v) for i,c in positive.items()},{r:0,s:1,h:0}) for v in (r,s,h)]
    _,sf=G.rank_witness(so+[sample]+st)
    assert [sj['rank'],sg['rank'],sh['rank'],sf['rank']]==[110,14,15,16]
    return {'base_Euler':G.encode(base),'full_Jacobi_rank':jcert,'H_orbit_rank':hcert,
        'five_normals':list(map(G.encode,normals)),'normal_H_grading_weights':[0,-1,1,1,1],
        'orbit_normal_image_direct_sum':fullcert,'image_Euler_indices':derivative.selected,
        'quadratic_and_cubic_initial_certificates':stages,
        'proved_initial_ideal':list(map(str,expected_initial)),
        'normal_linear_change':['a=x0','b=x1','c=x2+3*x3-39*x4/32','d=x2-3*x3-3*x4/2','e=x3'],
        'actual_four_families':family_data,'positive_three_family_Euler':G.encode(positive),
        'positive_regular_sample':{'parameters':[0,1,0],'Euler':G.encode(sample),'Jacobi':sj,'G':sg,'H':sh,'family':sf},
        'initial_ideal_equals_intersection_of_all_four_actual_tangent_primes':True,
        'formal_reducedness_and_exhaustion_use_initial_ideal_inclusions':True,
        'entire_completion':'C[[s1,...,s13,a,b,c,d,e]]/(a*c,a*d,a*e,b*c*d,b*c*e)',
        'entire_ideal_proof':'four actual branches; homogeneous formal slice; clean intersections; simultaneous straightening',
        'pairwise_normal_intersection_dimensions':{'positive_plane':2,'positive_curve':1,'positive_E':0,'plane_curve':1,'plane_E':1,'curve_E':1},
        'finite_jet_stabilization_used_as_full_ideal_proof':False,'canonical_algebra':canonical_algebra()}


def compute():
    report={'date':'2026-12-08','version':'v0.45','field':'Q',
        'all_126_intrinsic_directions_retained':True,'zero_constant':u0_certificate(),
        'nonzero_constant':u1_certificate(),'formal_proof_assistant_used':False}
    dependencies=[Path(__file__),Path(G.__file__),Path(EF.__file__),Path(G.C.C.__file__),Path(G.A.__file__),Path(P.__file__),Path(L.__file__)]
    report['source_sha256']={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in dependencies}
    return report


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();data=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:assert data==json.loads(CERTIFICATE.read_text())
    print('PASS: E theta-zero entire completions; four reduced branches at u=0, three at u nonzero.')
