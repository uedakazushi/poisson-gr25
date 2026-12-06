#!/usr/bin/env python3
"""The whole Theta7 R1 family lies in a new full cubic ninefold component.

The component certificate keeps all 56 Euler directions: nine actual family
directions, 44 independent Jacobi-image directions and three normal kernel
directions.  Exact fourth-order elimination proves m^4 subset I+m^5 in the
complete transverse ring.  Nakayama then proves m^4=0, so this is a local
dimension certificate, not an extrapolation from a finite jet.

The length ten below belongs to this specified transverse closed section;
it is not asserted to be the general multiplicity of the full component.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import sympy as S

import verify_fourfold_zero_covariant_corrections as Z

F,L,P,Q,V=Z.F,Z.L,Z.P,Z.Q,Z.V
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fourfold_R1_membership.json'


def rational(a):return a if isinstance(a,S.Basic) else S.Rational(str(a))
def encode(row):return [[i,str(a)] for i,a in sorted(row.items()) if a]
def encode_polynomial(row):return [[list(m),str(a)] for m,a in sorted(row.items()) if a]
def digest(value):return sha256(json.dumps(value,sort_keys=True).encode()).hexdigest()


def R1(B,E,F0,G):
    return {7:1,25:B,41:E,42:F0,44:-B*E,45:G,54:-2*E*E}


def cubic(u,s,w,z):
    return {0:1,10:u,22:s,25:-s*s/S.Integer(4),17:w/S.Integer(2),
            41:w,45:w*s/S.Integer(2),42:z}


def transition(B,E,F0,G,v):
    return {7:1,25:B,41:E-2*G*v,42:F0,44:-B*E,45:G,
            54:-2*E*E+E*G*v,9:4*E*v,20:4*E*E*v,22:4*B*v,
            32:4*B*E*v,40:4*B*E*v,53:-4*B*E*E*v,17:-G*v,
            0:-4*B*v*v,5:4*B*E*v*v,8:4*B*E*v*v,24:4*B*E*v*v,
            19:4*B*E*E*v*v,35:4*B*E*E*v*v,43:-4*B*E*E*v*v,
            55:4*B*E**3*v*v}


def euler_actions(basis,span,fields):
    result=[]
    for field in fields:
        action=[]
        for b in basis:
            rem,row=span.solve(P.sparse_column(P.lie_derivative(field,b)))
            assert not rem;action.append({i:rational(a) for i,a in row.items()})
        result.append(action)
    return result


def exponential(row,action,parameter):
    result={i:rational(a) for i,a in row.items()};term=dict(result)
    for n in range(1,12):
        new={}
        for i,a in term.items():
            for j,b in action[i].items():
                new[j]=S.expand(new.get(j,0)+a*b*parameter/n)
        term={i:a for i,a in new.items() if a}
        if not term:break
        for i,a in term.items():result[i]=S.expand(result.get(i,0)+a)
    else:raise AssertionError('unipotent exponential did not terminate')
    return {i:a for i,a in result.items() if a}


def equal_rows(left,right):
    assert all(S.cancel(rational(left.get(i,0))-rational(right.get(i,0)))==0
               for i in set(left)|set(right))


def symbolic_bivector(basis,row):
    out=F.zero()
    for i,a in row.items():
        for j,p in enumerate(basis[i]):
            for m,b in p.items():out[j][m]=out[j].get(m,0)+rational(a)*rational(b)
    return out


def pfaffian_expression(basis,row,variables):
    pf=V.R.pfaffian(symbolic_bivector(basis,row))
    return S.factor(sum(a*S.prod(x**e for x,e in zip(variables,m[:4])) for m,a in pf.items()))


def all_parameter_geometry(basis,span,fields,actions,original):
    B,E,F0,G,v,eta,tau=S.symbols('B E F G v eta tau')
    u,s,w,z=S.symbols('u s w z');a,b,c,d=S.symbols('a b c d')
    family=R1(B,E,F0,G);pencil=cubic(u,s,w,z);curve=transition(B,E,F0,G,v)
    for row in [family,pencil,curve]:
        assert not any(Z.G7.equations_in_coordinates(original,row))
    assert pfaffian_expression(basis,family,[a,b,c,d])==-B*(a-E)**2*(a+2*E)
    expected=a*a*(12*a*c*w+8*a*s*u+8*a*z-12*b*b*w+12*b*s*w-3*s*s*w)/8
    assert S.expand(pfaffian_expression(basis,pencil,[a,b,c,d])-expected)==0
    # These are actual unipotent actions inside the fixed-highest gauge.
    fB=[]
    for i in range(56):
        row=dict(actions[5][i])
        for j,x in actions[1][i].items():row[j]=S.expand(row.get(j,0)-2*B*x)
        fB.append({j:x for j,x in row.items() if x})
    K=(B-2*E)*(2*B-E)
    equal_rows(exponential(family,fB,eta),R1(B,E,F0+2*G*eta-K*eta*eta,G-K*eta))
    equal_rows(exponential(family,actions[2],tau),R1(B,E,F0+(B+E)*tau,G))
    assert all(not actions[3][i] for i in set(family)|set(pencil))
    assert not actions[5][7] and actions[6][7]=={7:S.Integer(6)}
    hweights={i:actions[6][i].get(i,0) for i in family}
    zweights={i:actions[7][i].get(i,0) for i in family}
    assert hweights=={7:6,25:3,41:3,42:4,44:0,45:2,54:0}
    assert zweights=={7:0,25:-5,41:-5,42:-10,44:-10,45:-10,54:-10}
    # Rational reconstruction on B*t != 0; the resulting curve is polynomial
    # in all five parameters, so its Jacobi identity also holds at B=0.
    t=S.symbols('t')
    source={u:-16*B*E/t**3,s:-4*(B+2*E)/t,
            w:8*B*E/t**2+2*G/t,
            z:-16*B*(B*B+B*E+8*E*E)/t**4+12*B*G/t**3-4*B*F0/t**2}
    moved={i:rational(x).subs(source,simultaneous=True) for i,x in pencil.items()}
    for j,value in [(0,-E),(1,-4*E/t),(2,-4*B/t**2)]:
        moved=exponential(moved,actions[j],value)
    moved={i:S.cancel((-t*t*x/(4*B)).subs(t,4*B*v)) for i,x in moved.items()}
    equal_rows(moved,curve)
    endpoint={B:2,E:3,F0:0,G:0,v:0}
    point={i:Q(str(rational(x).subs(endpoint))) for i,x in curve.items()}
    q=F.linear_combination(basis,point);tangent=L.Span()
    for j,field in enumerate(fields):
        rem,row=span.solve(P.sparse_column(P.lie_derivative(field,q)));assert not rem
        tangent.add(row,j)
    assert len(tangent)==7
    for j,parameter in enumerate([B,E,F0,G,v]):
        tangent.add({i:Q(str(S.diff(rational(x),parameter).subs(endpoint)))
                     for i,x in curve.items()},10+j)
    assert len(tangent)==9
    return {'R1_family':encode(family),'R1_Pfaffian':str(-B*(a-E)**2*(a+2*E)),
            'R1_rank_four_condition':'B != 0',
            'gauge_unipotent_generator':'f - 2*B*partial_b',
            'gauge_action':{'F':str(F0+2*G*eta-K*eta**2),'G':str(G-K*eta)},
            'translation_c_action_on_F':str(F0+(B+E)*tau),
            'R1_orbit_modulus':'r=E/B',
            'exceptional_ratios':['-1','1/2','2'],
            'exceptional_G_parameters':{'-1':'(F+G^2/((B-2E)*(2B-E)))/B^2 modulo mu3',
                                        '1/2,2':'G/B^2 modulo mu3'},
            'exceptional_H_parameters':'zero or nonzero',
            'cubic_family':encode(pencil),'cubic_Pfaffian':str(S.factor(expected)),
            'all_family_members_fixed_by_translation_d':True,
            'universal_R1_curve':encode(curve),
            'source_cubic_parameters':[[str(p),str(x)] for p,x in source.items()],
            'translation_parameters':['-E','-4*E/t','-4*B/t^2'],
            'overall_scalar':'-t^2/(4*B)','curve_parameter_substitution':'t=4*B*v',
            'all_128_Jacobi_equations_vanish_identically':True,
            'endpoint_G_plus_curve_family_rank':9}


def multiply(left,right,degree):
    result={}
    for m,a in left.items():
        for n,b in right.items():
            if len(m+n)<=degree:L.accumulate(result,{tuple(sorted(m+n)):a*b},1)
    return result


def evaluate(row,substitutions,degree,cache):
    result={}
    for m,a in row.items():
        if not m:term={():Q(1)}
        elif len(m)==1:term=substitutions[m[0]]
        else:
            assert len(m)==2
            if m not in cache:cache[m]=multiply(substitutions[m[0]],substitutions[m[1]],degree)
            term=cache[m]
        L.accumulate(result,term,a)
    return result


def ideal_jet_span(equations,degree):
    monomials=[m for d in range(degree+1) for m in combinations_with_replacement(range(3),d)]
    space=L.Span();generators=[]
    for i,row in enumerate(equations):
        if not row:continue
        minimum=min(map(len,row))
        for m in monomials:
            if len(m)>degree-minimum:break
            value=multiply(row,{m:Q(1)},degree)
            if value:
                space.add(value,len(generators));generators.append((i,m,value))
    return space,generators,monomials


def full_component_certificate(basis,span,fields,original):
    point={i:Q(str(a)) for i,a in cubic(1,1,1,1).items()}
    q=F.linear_combination(basis,point);image=L.Span();family=L.Span();family_rows=[]
    for i,b in enumerate(basis):image.add(P.sparse_column(P.linearized(q,b)),i)
    for j,field in enumerate(fields):
        rem,row=span.solve(P.sparse_column(P.lie_derivative(field,q)));assert not rem
        if family.add(row,j)[0]:family_rows.append(row)
    assert len(family)==7
    if family.add(point,8)[0]:family_rows.append(point)
    assert len(family)==8
    parameters=[{10:1},{22:1,25:Q(-1,2),45:Q(1,2)},
                {17:Q(1,2),41:1,45:Q(1,2)},{42:1}]
    for j,row in enumerate(parameters):
        if family.add(row,10+j)[0]:family_rows.append(row)
    assert len(family)==9 and len(image)==44
    for row in family_rows:
        assert not any(P.linearized(q,F.linear_combination(basis,row)))
    normals=[]
    for row in image.relations:
        if family.add(row,20+len(normals))[0]:normals.append(row)
    assert len(normals)==3
    rows=[{i:Q(1)} for i in image.selected]+normals
    assert L.rank(rows+family_rows)==56
    polynomials=[q]+[F.linear_combination(basis,row) for row in rows]
    equations=[]
    for row in L.reduced_rows(F.coefficient_equations(polynomials)):
        restricted={}
        for m,a in row.items():L.accumulate(restricted,{tuple(i-1 for i in m if i):Q(a)},1)
        if restricted:equations.append(restricted)
    assert len(equations)==128
    images=list(range(44));pivots={};residual=[]
    for equation in equations:
        row=equation.copy()
        while True:
            i=next((i for i in images if row.get((i,),0)),None)
            if i is None:
                if row:residual.append(row)
                break
            a=row[i,]
            if i not in pivots:pivots[i]={m:b/a for m,b in row.items()};break
            L.accumulate(row,pivots[i],-a)
    assert len(pivots)==44 and len(residual)==84
    for i in reversed(images):
        for j in images:
            if i!=j and pivots[j].get((i,),0):
                L.accumulate(pivots[j],pivots[i],-pivots[j][i,])
    for i in images:
        del pivots[i][i,]
        assert all(len(m)==2 for m in pivots[i])
    substitutions={i:({(i-44,):Q(1)} if i>=44 else {}) for i in range(47)}
    jet_data=[]
    for degree in [2,3,4]:
        cache={}
        new={i:{m:-a for m,a in evaluate(pivots[i],substitutions,degree,cache).items()}
             for i in images}
        substitutions.update(new)
        cache={};remaining=[evaluate(row,substitutions,degree,cache) for row in residual]
        space,generators,monomials=ideal_jet_span(remaining,degree)
        top=list(combinations_with_replacement(range(3),degree))
        vanished=all(not space.solve({m:Q(1)})[0] for m in top)
        length=len(monomials)-len(space)
        jet_data.append({'order':degree,'quotient_length':length,'top_power_in_ideal_mod_next_power':vanished})
    assert jet_data==[
        {'order':2,'quotient_length':7,'top_power_in_ideal_mod_next_power':False},
        {'order':3,'quotient_length':10,'top_power_in_ideal_mod_next_power':False},
        {'order':4,'quotient_length':10,'top_power_in_ideal_mod_next_power':True}]
    # Explicit rational membership identities for every degree-four monomial.
    certificates=[]
    for m in top:
        rem,lift=space.solve({m:Q(1)});assert not rem
        restored={}
        terms=[]
        for j,a in lift.items():
            i,multiplier,row=generators[j]
            L.accumulate(restored,row,a)
            terms.append([i,list(multiplier),str(a)])
        assert restored=={m:Q(1)}
        certificates.append({'monomial':list(m),'combination_of_residual_jets':terms})
    cache={}
    for i in images:
        check=dict(substitutions[i])
        L.accumulate(check,evaluate(pivots[i],substitutions,4,cache),1)
        assert not check
    # Independently substitute the image graph into the original 128 Euler
    # quadrics and compare the full truncated ideals, not only linearized data.
    graph={i:({():a} if a else {}) for i,a in point.items()}
    for j,row in enumerate(rows):
        for i,a in row.items():L.accumulate(graph.setdefault(i,{}),substitutions[j],a)
    graph={i:graph.get(i,{}) for i in range(56)}
    cache={};all128=[evaluate(row,graph,4,cache) for row in original]
    fullspace,_,_=ideal_jet_span(all128,4)
    assert len(fullspace)==len(space)==25
    assert all(not fullspace.solve(row)[0] for row in remaining)
    assert all(not space.solve(row)[0] for row in all128)
    assert P.evaluate(V.R.pfaffian(q),[1,0,0,0,0,0])==Q(13,8)
    return {'point':encode(point),'full_Jacobi_rank':44,'full_tangent_dimension':12,
            'G_orbit_dimension':7,'H_orbit_dimension':8,'actual_family_tangent_dimension':9,
            'selected_actual_family_tangent_rows':[encode(row) for row in family_rows],
            'image_Euler_indices':image.selected,'normal_basis':[encode(row) for row in normals],
            'full_56_direct_sum_verified':True,'affine_transverse_slice_dimension':47,
            'restricted_Jacobi_equation_count':128,'image_equations':44,'residual_equations':84,
            'normal_quadratic_ideal':['x0*x2','x1*x2','x2^2'],
            'exact_jet_lengths':jet_data,'fourth_power_membership':certificates,
            'original_128_jet_ideal_equality':True,
            'image_graph_jet_four_sha256':digest([[i,encode_polynomial(row)] for i,row in graph.items()]),
            'residual_jet_four_sha256':digest([encode_polynomial(row) for row in remaining]),
            'complete_transverse_ring_m4_zero_by_Nakayama':True,
            'specified_transverse_local_length':10,'specified_transverse_Hilbert_function':[1,3,3,3],
            'full_local_dimension':9,'new_full_component':'C3_9','general_highest_degree':3,
            'generic_Poisson_rank':4,'Pfaffian_at_1_0_0_0':'13/8',
            'general_G_H_orbit_dimensions':[7,8],'general_G_stabilizer_identity_component':'Ga',
            'generic_multiplicity':'not determined; length ten is the specified closed transverse section'}


def compute():
    basis,span,fields=F.model();original=L.reduced_rows(F.coefficient_equations(basis))
    assert len(original)==128
    actions=euler_actions(basis,span,fields)
    return json.loads(json.dumps({'date':'2026-12-07','version':'v0.22','field':'Q; geometry over C',
        'all_parameter_geometry':all_parameter_geometry(basis,span,fields,actions,original),
        'new_cubic_component':full_component_certificate(basis,span,fields,original)}))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: full cubic C3_9, exact length-ten transverse section, complete R1 orbit normalization and universal R1 inclusion.')
