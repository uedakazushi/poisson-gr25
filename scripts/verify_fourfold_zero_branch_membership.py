#!/usr/bin/env python3
"""Full normal rings at two non-Gaussian Theta7 boundary strata.

The entire 56-dimensional Jacobi differential is retained.  A diagonal
one-parameter stabilizer makes the positive normal variables homogeneous;
all Jacobi-image variables are eliminated polynomially by weight.  The
formal implicit-function argument for nonpositive image variables and the
actual group-orbit product are proved in the companion paper.
An exact cubic transition from one point of the R1 stratum is
also retained; this curve does not determine its full component membership.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import sympy as S

import verify_fourfold_zero_covariant_corrections as Z
import verify_fourfold_rank_two_local as W
import verify_fourfold_open_orbits as O

F,L,P,Q,V=Z.F,Z.L,Z.P,Z.Q,Z.V
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fourfold_zero_branch_membership.json'
POINTS={
    'R2':{7:1,20:1,39:Q(1,2),32:Q(-1,4),40:1},
    'R3':{7:1,20:Q(1,10),39:-4,32:2,40:1,55:Q(81,10)},
}


def encode(row):return [[i,str(a)] for i,a in sorted(row.items()) if a]
def digest(data):return sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()
def rational(a):return S.Rational(str(a))


def symmetry(basis,span,fields):
    actions=[]
    for field in fields:
        matrix=[]
        for b in basis:
            rem,row=span.solve(P.sparse_column(P.lie_derivative(field,b)))
            assert not rem;matrix.append(row)
        actions.append(matrix)
    weights=[]
    for i in range(56):
        assert set(actions[6][i])<={i} and set(actions[7][i])<={i}
        w=3+Q(-actions[6][i].get(i,0)+actions[7][i].get(i,0))/2
        assert w.denominator==1;weights.append(int(w))
    return actions,weights


def full_normal_model(name,basis,span,fields,weights,original):
    point=POINTS[name];q=F.linear_combination(basis,point)
    assert all(weights[i]==0 for i in point)
    assert not any(P.linearized(q,q))
    image=L.Span();orbit=L.Span();orbit_rows=[]
    for i,b in enumerate(basis):image.add(P.sparse_column(P.linearized(q,b)),i)
    for i,field in enumerate(fields):
        rem,row=span.solve(P.sparse_column(P.lie_derivative(field,q)));assert not rem
        if orbit.add(row,i)[0]:orbit_rows.append(row)
    gdim=len(orbit);assert gdim==(7 if name=='R2' else 8)
    assert not orbit.add(point,8)[0]
    normals=[]
    for kernel in image.relations:
        if orbit.add(kernel,20+len(normals))[0]:normals.append(kernel)
    assert 56-len(image)==10 and len(normals)==10-gdim
    assert L.rank([{i:1} for i in image.selected]+orbit_rows+normals)==56
    normal_weights=[]
    for row in normals:
        ws={weights[i] for i in row};assert len(ws)==1
        normal_weights.append(ws.pop())
    assert normal_weights==([2,3,2] if name=='R2' else [2,2])
    positive=[i for i in image.selected if weights[i]>0]
    rows=[{i:Q(1)} for i in positive]+normals
    ws=[weights[i] for i in positive]+normal_weights
    polys=[q]+[F.linear_combination(basis,row) for row in rows]
    equations=[]
    for row in L.reduced_rows(F.coefficient_equations(polys)):
        restricted={}
        for monomial,a in row.items():
            key=tuple(i-1 for i in monomial if i)
            L.accumulate(restricted,{key:Q(a)},1)
        if restricted:equations.append(restricted)
    images=list(range(len(positive)));pivots={};residual=[]
    for equation in equations:
        row=equation.copy()
        while True:
            i=next((i for i in images if row.get((i,),0)),None)
            if i is None:
                if row:residual.append(row)
                break
            a=row[i,]
            if i not in pivots:
                pivots[i]={m:b/a for m,b in row.items()};break
            L.accumulate(row,pivots[i],-a)
    assert len(pivots)==len(images)
    for i in reversed(images):
        for j in images:
            if i!=j and pivots[j].get((i,),0):
                L.accumulate(pivots[j],pivots[i],-pivots[j][i,])
    for row in list(pivots.values())+residual:
        assert len({sum(ws[i] for i in m) for m in row})==1
    substitutions={i:{(j,):Q(1)} for j,i in enumerate(range(len(images),len(rows)))}
    cache={}
    for i in sorted(images,key=lambda i:(ws[i],i)):
        row=pivots[i].copy();del row[i,]
        assert all(ws[j]<ws[i] for m in row for j in m)
        substitutions[i]={m:-a for m,a in W.evaluate_quadratic(row,substitutions,cache).items()}
    assert all(not W.evaluate_quadratic(row,substitutions,cache) for row in pivots.values())
    remaining=L.reduced_rows([W.evaluate_quadratic(row,substitutions,cache) for row in residual])
    variables=S.symbols('x0:'+str(len(normals)))
    expression=lambda row:S.expand(sum(rational(a)*S.prod(variables[i] for i in m) for m,a in row.items()))
    actual=[expression(row) for row in remaining]
    if name=='R2':
        x,y,z=variables
        expected=[(9*x-26*z)*(9*x+25*z)*(27*x+7*z),y*(9*x-26*z),y*y,y*z*z]
    else:
        x,z=variables
        quadratic=36994120*x*x-3148450*x*z-919553*z*z
        assert S.discriminant(quadratic,x)==145984953515940*z*z
        expected=[quadratic,x**3,x*x*z,x*z*z,z**3]
    Z.G7.same_ideal(actual,expected,variables)
    graph={i:{():Q(a)} for i,a in point.items()}
    for j,row in enumerate(rows):
        for i,a in row.items():L.accumulate(graph.setdefault(i,{}),substitutions[j],a)
    coordinate_map={i:expression(row) for i,row in graph.items() if row}
    # Re-substitute in the original 128 quadrics, not only the restricted
    # equations used in elimination, and compare full ideals both ways.
    all128=Z.G7.equations_in_coordinates(original,coordinate_map)
    Z.G7.same_ideal(all128,expected,variables)
    gb=S.groebner(expected,*variables,order='grevlex',domain=S.QQ)
    reduced_graph={i:S.expand(gb.reduce(value)[1]) for i,value in coordinate_map.items()}
    reduced_graph={i:value for i,value in reduced_graph.items() if value}
    result={'point':encode(point),'full_Jacobi_rank':len(image),'full_tangent_dimension':10,
            'G_orbit_dimension':gdim,'H_orbit_dimension':gdim,
            'normal_basis':[encode(row) for row in normals],'normal_weights':normal_weights,
            'full_image_Euler_indices':image.selected,'positive_image_Euler_indices':positive,
            'nonpositive_image_Euler_indices':[i for i in image.selected if weights[i]<=0],
            'positive_slice_dimension':len(rows),'positive_restricted_equation_count':len(equations),
            'full_normal_ideal':list(map(str,expected)),
            'full_128_substitution_ideal_equality':True,
            'polynomial_graph_modulo_ideal':encode(reduced_graph),
            'unreduced_polynomial_graph_sha256':digest(encode(coordinate_map))}
    if name=='R3':
        # The faithful Levi action is (r,s) modulo (-1,-1).  The highest
        # sextic has weight six, all nonzero linear terms have weight one,
        # and the constant term has weight minus four.  Thus the displayed
        # finite subgroup has order three, and r=s^(-5) scales q by s^6.
        hweights={i:span.solve(P.sparse_column(P.lie_derivative(fields[6],basis[i])))[1].get(i,0)
                  for i in point}
        assert hweights=={7:6,20:1,39:1,32:1,40:1,55:-4}
        assert not any(P.lie_derivative(fields[5],basis[7]))
        translations=[span.solve(P.sparse_column(P.lie_derivative(f,basis[7])))[1] for f in fields[:4]]
        assert all(all(span.solve(P.sparse_column(P.lie_derivative(fields[6],basis[i])))[1].get(i,0)>1
                       for i in row) for row in translations)
        pf=V.R.pfaffian(q)
        assert P.evaluate(pf,[0,0,0,1,0,0])==Q(-243,10)
        result.update({'transverse_Hilbert_function':[1,2,2],'generic_multiplicity':5,
                       'unique_full_component_through_point':True,'full_component_dimension':8,
                       'completed_local_ring_over_C':'C[[t1,...,t8,x,y]]/(x*y,x^3,y^3)',
                       'full_general_G_stabilizer':'mu3','all_nonzero_scalar_multiples_G_isomorphic':True,
                       'Pfaffian_at_0_0_0_1':'-243/10'})
    return result,coordinate_map,variables


def exponential(row,action,parameter):
    result={i:rational(a) for i,a in row.items()};term=dict(result)
    for n in range(1,12):
        new={}
        for i,a in term.items():
            for j,b in action[i].items():new[j]=S.expand(new.get(j,0)+a*rational(b)*parameter/n)
        term={i:a for i,a in new.items() if a}
        if not term:break
        for i,a in term.items():result[i]=S.expand(result.get(i,0)+a)
    else:raise AssertionError('unipotent exponential did not terminate')
    return {i:a for i,a in result.items() if a}


def R2_curves(basis,span,fields,actions,coordinate_map,variables):
    x,y,z=variables;result=[]
    for ratio,value,target in [(S.Rational(26,9),1,None),
                               (S.Rational(-25,9),-1,{14:1,15:-2,23:S.Rational(3,2),31:-4,38:-2}),
                               (S.Rational(-7,27),3,{14:1,15:-2,31:S.Rational(1,2),38:-2})]:
        family={i:S.factor(a.subs({x:ratio*z,y:0})) for i,a in coordinate_map.items()}
        family={i:a for i,a in family.items() if a}
        sample={i:Q(str(a.subs(z,value))) for i,a in family.items()}
        q=F.linear_combination(basis,sample);assert not any(P.linearized(q,q))
        image=L.Span();orbit=L.Span()
        for i,b in enumerate(basis):image.add(P.sparse_column(P.linearized(q,b)),i)
        for i,f in enumerate(fields):orbit.add(P.sparse_column(P.lie_derivative(f,q)),i)
        gdim=len(orbit);orbit.add(P.sparse_column(q),8)
        assert (56-len(image),gdim,len(orbit))==(8,7,8)
        if target:
            top={i:a for i,a in sample.items() if V.degree(basis[i])==2}
            transformed=exponential(exponential(top,actions[4],S.Integer(1)),actions[5],-S.Rational(1,2))
            scalar=transformed[14]
            normalized={i:S.simplify(a/scalar) for i,a in transformed.items() if a}
            assert normalized==target
            component='C2_8_0' if ratio==S.Rational(-25,9) else 'C2_8_2'
            membership={'unipotent_parameters':['1','-1/2'],
                        'normalizing_scalar':str(scalar)}
        else:
            normalized={i:rational(a)*S.Rational(9,64) for i,a in sample.items()}
            normalized=exponential(exponential(normalized,actions[1],-S.Rational(3,8)),
                                   actions[3],S.Rational(3,8))
            model=[F.linear_combination(basis,O.BASE),
                   P.badd(F.zero(),P.wedge(fields[5],fields[6]),Q(-3,8)),
                   F.linear_combination(basis,O.QUARTIC_LINEAR),
                   P.badd(F.zero(),P.wedge(fields[4],fields[6]),Q(3,14)),
                   F.linear_combination(basis,O.QUARTIC_TERM)]
            modelspan=L.Span()
            for i,b in enumerate(model):modelspan.add(P.sparse_column(b),i)
            rem,parameters=modelspan.solve(P.sparse_column(F.linear_combination(
                basis,{i:Q(str(a)) for i,a in normalized.items()})))
            assert not rem and parameters=={0:Q(27,1024),1:Q(1,8),3:Q(-7,32),4:Q(-16,27)}
            assert 7*parameters[0]*parameters[4]-4*parameters[1]*parameters[3]==0
            component='C4_oo'
            membership={'overall_scalar':'9/64','translation_b':'-3/8','translation_d':'3/8',
                        'C4_model_parameters':encode(parameters)}
        result.append({'normal_line_ratio':str(ratio),'curve':encode(family),'sample_parameter':value,
                       'full_tangent_dimension':8,'G_orbit_dimension':7,'H_orbit_dimension':8,
                       'normalized_semisimple_highest_term':None if target is None else encode(target),
                       'full_component':component,'membership_certificate':membership})
    return result


def R1_cubic_transition(basis,span,fields,actions,original):
    """An actual polynomial arc, not an assertion about the whole R1 fiber."""
    point={7:1,25:2,41:3,44:-6,54:-18}
    sample={
        0:Q(-1,128),2:Q(3,512),3:Q(-1,8192),4:Q(-3,2048),5:Q(3,128),
        6:Q(-1,256),7:1,8:Q(-17,128),9:Q(-7,8),11:Q(-3,1024),
        12:Q(1,16384),13:Q(3,4096),14:Q(-3,256),15:Q(43,512),
        16:Q(15,32),18:Q(23,2048),19:Q(-27,128),20:Q(-9,8),
        21:Q(1,2048),22:Q(-1,2),23:Q(7,128),24:Q(47,128),25:2,
        26:Q(3,8192),27:Q(-1,131072),28:Q(-3,32768),29:Q(3,2048),
        30:Q(-17,512),31:Q(-93,512),32:Q(-9,4),33:Q(-37,8192),
        34:Q(19,128),35:Q(141,128),36:Q(-3,16),37:Q(39,2048),
        38:Q(33,256),39:1,41:3,43:Q(-33,128),44:-6,
        46:Q(93,8192),47:Q(63,1024),48:Q(9,8),49:Q(51,32768),
        50:Q(-125,2048),51:Q(-123,256),52:Q(75,512),53:Q(9,4),
        54:-18,55:Q(171,128),
    }
    weights=[]
    for i in range(56):
        w=3+Q(3,10)*actions[7][i].get(i,0)-Q(1,2)*actions[6][i].get(i,0)
        assert w.denominator==1;weights.append(int(w))
    assert all(weights[i]>=0 for i in sample)
    assert {i:a for i,a in sample.items() if weights[i]==0}==point
    t=S.symbols('t')
    curve={i:rational(a)*t**weights[i] for i,a in sample.items()}
    assert not any(Z.G7.equations_in_coordinates(original,curve))
    highest={i:a for i,a in curve.items() if V.degree(basis[i])==3}
    assert max(V.degree(basis[i]) for i in curve)==3
    predicted={i:S.expand(t*t*a) for i,a in exponential({0:Q(-1,128)},actions[4],-t/4).items()}
    assert highest==predicted
    tangents=[]
    for row in [point,sample]:
        q=F.linear_combination(basis,row);image=L.Span();orbit=L.Span()
        assert not any(P.linearized(q,q))
        for i,b in enumerate(basis):image.add(P.sparse_column(P.linearized(q,b)),i)
        for i,f in enumerate(fields):orbit.add(P.sparse_column(P.lie_derivative(f,q)),i)
        gdim=len(orbit);orbit.add(P.sparse_column(q),8)
        tangents.append([56-len(image),gdim,len(orbit)])
    assert tangents==[[14,7,7],[12,7,8]]
    a,b,c,d=S.symbols('a b c d')
    pf=V.R.pfaffian(F.linear_combination(basis,sample))
    expression=S.expand(sum(rational(x)*S.prod(v**e for v,e in zip([a,b,c,d],m[:4]))
                            for m,x in pf.items()))
    expected=(64*a-48*b+12*c-d-192)**2*(
        144*a*c-36*a*d-4096*a-144*b*b+36*b*c+9*b*d+7680*b
        -9*c*c-3504*c+460*d-24576)/S.Integer(8388608)
    assert S.expand(expression-expected)==0
    assert S.Poly(expression,a,b,c,d).total_degree()==4
    return {'base_point':encode(point),'sample_at_t_1':encode(sample),
            'cocharacter':'3*scalar+3*Lie_z/10-Lie_h/2','all_56_weights':weights,
            'curve_rule':'coefficient_i(t)=sample_at_t_1_i*t**all_56_weights_i',
            'all_128_Jacobi_equations_vanish_identically':True,
            'highest_cubic':'exp(-t*e/4)*(-t^2*Theta0/128)',
            'base_dimensions_tangent_G_H':tangents[0],
            'nonzero_curve_dimensions_tangent_G_H':tangents[1],
            'nonzero_curve_is_one_H_orbit':True,'nonzero_curve_Poisson_rank':4,
            'Pfaffian_at_t_1':str(S.factor(expression)),
            'Pfaffian_total_degree_at_t_1':4,'nonzero_curve_outside_C10':True,
            'full_component_membership':'whole R1 containment is certified separately by verify_fourfold_R1_membership.py'}


def compute():
    basis,span,fields=F.model();original=L.reduced_rows(F.coefficient_equations(basis));assert len(original)==128
    actions,weights=symmetry(basis,span,fields)
    data={'date':'2026-12-07','version':'v0.21','field':'Q; displayed normal form over C',
          'full_cocharacter':'3*scalar+(Lie_z-Lie_h)/2','all_56_weights':weights,'strata':{}}
    for name in POINTS:
        item,graph,variables=full_normal_model(name,basis,span,fields,weights,original)
        if name=='R2':item['three_reduced_curves']=R2_curves(basis,span,fields,actions,graph,variables)
        data['strata'][name]=item
    data['R1_partial_transition']=R1_cubic_transition(basis,span,fields,actions,original)
    return json.loads(json.dumps(data))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: full R2/R3 normal rings, multiplicity-five eight-dimensional component, and exact R1 cubic transition.')
