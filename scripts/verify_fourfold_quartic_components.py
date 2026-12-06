#!/usr/bin/env python3
"""Three full quartic components and an exact cyclic fixed open chart.

The ten-dimensional mu_6-fixed bivector space is computed from the entire
56-dimensional Euler model.  Its z1=1 Poisson chart is the reduced union of
four lines and one quadric cone.  Full Jacobi and group differentials certify
two new eight-dimensional components and one nine-dimensional component.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import json
import sympy as S

import polyvectors as P
import verify_intrinsic_fourfold as F
import verify_mixed_pj_seventh_local as L
import verify_fourfold_open_orbits as O

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'fourfold_quartic_components.json'
SAMPLES=[
    {1:1,14:Q(-1,2),15:1,31:-1,38:1},
    {1:1,14:Q(-1,2),15:1,23:-3,31:2,38:1},
    {1:1,7:1,14:1,15:1,31:-1,38:1,49:9,54:9},
]


def intersection(left,right,variables):
    t=S.Symbol('_intersection_parameter')
    g=S.groebner([t*f for f in left]+[(1-t)*f for f in right],
                 t,*variables,order='lex',domain=S.QQ)
    return [q.as_expr() for q in g.polys if t not in q.as_expr().free_symbols]


def fixed_chart(basis,span,fields):
    weights=[]
    for i,b in enumerate(basis):
        rem,col=span.solve(P.sparse_column(P.lie_derivative(fields[6],b)))
        assert not rem and set(col)<={i}
        weights.append(int(col.get(i,0)))
    fixed=[i for i,w in enumerate(weights) if w%6==0]
    assert fixed==[1,7,14,15,23,31,38,44,49,54]
    a,b,c,d,e=S.symbols('a b c d e')
    v15,v23,v44,v54=S.symbols('v15 v23 v44 v54')
    variables=[v15,v23,v44,v54,a,b,c,d,e]
    values={1:S.Integer(1),7:a,14:b,15:v15,23:v23,31:c,
            38:d,44:v44,49:e,54:v54}
    rows=L.reduced_rows(F.coefficient_equations([basis[i] for i in fixed]))
    equations=[S.expand(sum(S.Rational(str(co))*values[fixed[i]]*values[fixed[j]]
                           for (i,j),co in row.items())) for row in rows]
    alpha=(c+d)*(c-2*d)
    primes=[
        [a,e,c+d,2*b+d],
        [a,e,c,d],
        [a,e,4*c+d,4*b-7*d],
        [a,e,c-2*d,2*b+d],
        [a*e-9*d*d,c+d,b-d],
    ]
    union=primes[0]
    for prime in primes[1:]:union=intersection(union,prime,[a,b,c,d,e])
    graphs=[v15-d,v23+c+d,v44-alpha,v54-3*alpha-a*e]
    target=S.groebner(graphs+union,*variables,order='lex',domain=S.QQ)
    actual=S.groebner(equations,*variables,order='lex',domain=S.QQ)
    assert all(target.reduce(f)[1]==0 for f in equations)
    assert all(actual.reduce(f)[1]==0 for f in graphs+union)
    # Each of the first four ideals is linear and the last is an irreducible
    # rank-three quadric over C; their intersection is therefore radical.
    for prime in primes[:4]:assert S.Matrix([[S.diff(f,v) for v in [a,b,c,d,e]] for f in prime]).rank()==4
    assert S.Matrix([[0,0,1],[0,-18,0],[1,0,0]]).rank()==3
    return {
        'mu6_fixed_Euler_indices':fixed,
        'full_fixed_Jacobi_quadratic_dimension':len(rows),
        'normalized_coordinate':'z1=1',
        'free_coordinates':{'a':7,'b':14,'c':31,'d':38,'e':49},
        'eliminated_coordinates':{'z15':'d','z23':'-c-d',
                                 'z44':str(S.expand(alpha)),
                                 'z54':str(S.expand(3*alpha+a*e))},
        'five_geometric_prime_ideals':[[str(f) for f in p] for p in primes],
        'prime_dimensions':[1,1,1,1,2],
        'whole_ideal_equals_intersection':True,
        'chart_is_reduced':True,
        'union_Groebner_basis':[str(f.as_expr()) for f in S.groebner(union,a,b,c,d,e,order='lex').polys],
        'not_a_classification_of_the_full_quartic_open':True,
    }


def compute():
    basis,span,fields=F.model()
    top=basis[1]
    assert all(not any(P.lie_derivative(v,top)) for v in fields[4:7])
    assert L.rank([P.sparse_column(P.lie_derivative(v,top)) for v in fields[:4]])==4
    constants=[b for b in basis if O.degree(b)==0]
    sl2_image=L.Span()
    for v in fields[4:7]:
        for b in constants:sl2_image.add(P.sparse_column(P.lie_derivative(v,b)),len(sl2_image))
    assert len(sl2_image)==5 and sl2_image.solve(P.sparse_column(basis[54]))[0]
    data=[]
    for k,co in enumerate(SAMPLES):
        beta=F.linear_combination(basis,co)
        assert not any(P.linearized(beta,beta))
        image=L.Span()
        for i,b in enumerate(basis):image.add(P.sparse_column(P.linearized(beta,b)),i)
        orbit=L.Span()
        for i,v in enumerate(fields):orbit.add(P.sparse_column(P.lie_derivative(v,beta)),i)
        gdim=len(orbit);stabilizer=[F.encode(r) for r in orbit.relations]
        orbit.add(P.sparse_column(beta),8)
        expected=8 if k<2 else 9
        assert (56-len(image),gdim,len(orbit))==(expected,expected-1,expected)
        assert stabilizer==([[[6,'1']]] if k<2 else [])
        value=lambda i,j:P.evaluate(P.entry(beta,i,j),[1,2,3,4,0,0])
        pf=value(0,1)*value(2,3)-value(0,2)*value(1,3)+value(0,3)*value(1,2)
        assert pf==[-60,126,-47][k]
        quadratic=F.linear_combination(basis,{i:a for i,a in co.items() if O.degree(basis[i])==2})
        constant=F.linear_combination(basis,{i:a for i,a in co.items() if O.degree(basis[i])==0})
        assert O.family_jacobi([top,quadratic,constant])==[0]*5
        reflection=O.reflection(quadratic,fields)
        if k<2:
            assert reflection==P.badd(F.zero(),quadratic,-1)
            assert not any(constant)
        else:
            # h(s) with s^6=-1/9, composed with the Weyl reflection, negates
            # the quadratic part and fixes the top and constant parts.
            rem,row=span.solve(P.sparse_column(reflection));assert not rem
            result=F.zero()
            for i,a in row.items():
                hrow=span.solve(P.sparse_column(P.lie_derivative(fields[6],basis[i])))[1]
                weight=int(hrow.get(i,0));assert weight in [-6,0,6]
                result=P.badd(result,basis[i],Q(str(a))*Q(-1,9)**(weight//6))
            assert result==P.badd(F.zero(),quadratic,-1)
            assert O.reflection(constant,fields)==constant
        data.append({'Euler_coordinates':F.encode(co),'full_Jacobi_rank':len(image),
                     'full_tangent_dimension':expected,'G_orbit_dimension':gdim,
                     'H_orbit_dimension':len(orbit),'stabilizer_Lie_basis':stabilizer,
                     'Jacobi_selected_columns':image.selected,
                     'H_selected_columns':orbit.selected,
                     'Pfaffian_at_1_2_3_4':str(pf),'generic_rank':4,
                     'generic_scalar_equivalence':['1','-1']})
    return {'date':'2026-12-06','version':'v0.16','field':'Q',
            'components':data,'new_component_dimensions':[8,8,9],
            'full_componenthood_uses_orbit_and_full_tangent_equality':True,
            'leading_quartic_translation_derivative_rank':4,
            'constant_SL2_coinvariant_dimension':1,
            'Theta54_has_nonzero_SL2_coinvariant':True,
            'fixed_chart':fixed_chart(basis,span,fields),
            'exhaustiveness_not_proved':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: three distinct full quartic components of dimensions 8,8,9; '
          'mu6-fixed open equals a reduced five-prime union; generic scalars +/-1.')
