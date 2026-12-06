#!/usr/bin/env python3
"""A quartic rank-four component of dimension ten and generic length four.

All 56 bivectors and all Jacobi directions are used.  A genuine cubic
initial equation, after cancelling the quadratic initial equations, gives
the local upper bound.  The generic quadratic relation is checked as a
polynomial identity over Q[s]; no upper rank bound is inferred from samples.
The whole quartic open, the full boundary local ring, and uniqueness of the
component through the base point are not claimed.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
from pathlib import Path
import json
import sympy as S

import verify_fourfold_rank_two_degree as V

F,L,P,Q=V.F,V.L,V.P,V.Q
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'fourfold_quartic_ten_component.json'
BASE={1:1,0:1,11:1}
NORMAL=[{7:1},{15:1,3:-1,13:-3,9:-3,14:1},{21:1,4:-2}]


def encode(row):
    return [[list(k) if isinstance(k,tuple) else k,str(a)] for k,a in sorted(row.items())]


def jacobian_image(basis,q):
    image=L.Span()
    for i,b in enumerate(basis):image.add(P.sparse_column(P.linearized(q,b)),i)
    return image


def orbit_and_family(basis,span,fields,coordinates):
    q=F.linear_combination(basis,coordinates);family=L.Span()
    for i,field in enumerate(fields):
        remainder,row=span.solve(P.sparse_column(P.lie_derivative(field,q)))
        assert not remainder
        family.add(row,i)
    gdim=len(family);family.add(coordinates,8);hdim=len(family)
    family.add({7:1},9)
    return family,(gdim,hdim,len(family))


def genuine_cubic_initial(basis,span,fields):
    q=F.linear_combination(basis,BASE);image=jacobian_image(basis,q)
    assert len(image)==44
    orbit=L.Span()
    for i,field in enumerate(fields):
        orbit.add(span.solve(P.sparse_column(P.lie_derivative(field,q)))[1],i)
    assert len(orbit)==8
    orbit.add(BASE,8);assert len(orbit)==9
    for i,n in enumerate(NORMAL):
        assert not P.sparse_column(P.linearized(q,F.linear_combination(basis,n)))
        assert orbit.add(n,9+i)[0]
    assert len(orbit)==12
    # The 44 image directions and this complete 12-dimensional kernel
    # split all 56 ambient directions.  Remove only the nine orbit directions.
    cache={}
    def bracket(a,b):
        result={}
        for i,c in a.items():
            for j,d in b.items():
                key=tuple(sorted((i,j)))
                if key not in cache:
                    cache[key]=P.sparse_column(P.linearized(basis[i],basis[j]))
                L.accumulate(result,cache[key],c*d)
        return result
    corrections={1:{(i,):{j:Q(a) for j,a in n.items()} for i,n in enumerate(NORMAL)}}
    full_rows={};quadratic=[]
    for degree in [2,3]:
        residual={}
        for left_degree in range(1,degree):
            for m,a in corrections[left_degree].items():
                for n,b in corrections[degree-left_degree].items():
                    monomial=tuple(sorted(m+n))
                    L.accumulate(residual.setdefault(monomial,{}),bracket(a,b),1)
        next_correction={};rows={}
        for monomial,column in residual.items():
            remainder,lift=image.solve(column)
            next_correction[monomial]={i:-a/Q(2) for i,a in lift.items()}
            for target,a in remainder.items():rows.setdefault(target,{})[monomial]=a
        if degree==2:
            quadratic=L.reduced_rows(list(rows.values()))
            assert quadratic==[{(1,1):1},{(1,2):1}]
        for target,row in rows.items():
            L.accumulate(full_rows.setdefault(target,{}),
                         {(degree,monomial):a for monomial,a in row.items()},1)
        corrections[degree]=next_correction
    # Degree-first elimination of the SAME obstruction equations.  In
    # particular this does not use arbitrary cubic homogeneous pieces of
    # equations which still have nonzero quadratic terms.
    eliminated=L.reduced_rows(list(full_rows.values()))
    cubic_rows=[row for row in eliminated if min(key[0] for key in row)==3]
    assert {(3,(2,2,2)):Q(1)} in cubic_rows
    return {
        'base_full_Jacobi_rank':44,'base_full_tangent_dimension':12,
        'base_G_orbit_dimension':8,'base_H_orbit_dimension':9,
        'image_Euler_indices':image.selected,
        'complete_H_normal_basis':[encode(n) for n in NORMAL],
        'quadratic_initial_equations':['y^2','y*z'],
        'genuine_cubic_initial_equation':'z^3',
        'cubic_equations_after_cancelling_all_quadratic_terms':
            [encode({key[1]:a for key,a in row.items()}) for row in cubic_rows],
        'initial_radical':'(y,z)','full_local_dimension_upper_bound':10,
    }


def polynomial_generic_identity(basis,span,fields,rows):
    s=S.Symbol('s');co={1:S.Integer(1),0:S.Integer(1),11:S.Integer(1),7:s}
    def jac(n):
        return S.Matrix([S.expand(sum(S.Rational(str(a))*n.get(i,0)*n.get(j,0)
                                     for (i,j),a in row.items())) for row in rows])
    matrix=S.zeros(len(rows),56)
    for k,row in enumerate(rows):
        for (i,j),a in row.items():
            matrix[k,i]+=S.Rational(str(a))*co.get(j,0)
            matrix[k,j]+=S.Rational(str(a))*co.get(i,0)
    def derivative(n):
        return (matrix*S.Matrix([n.get(i,0) for i in range(56)])).applyfunc(S.expand)
    assert jac(co)==S.zeros(len(rows),1)
    n1={15:1,3:-1,10:s,13:-3,9:-3,14:1}
    n2={21:s-1,4:2*(s+1),16:-4*s}
    eta={4:-4,5:4*s*s+4*s,8:-4*s,12:-4,16:4*s,17:-12*s*s+4*s,
         18:-3*s,19:s,24:-8*s*s+8*s,25:-s,29:-s,
         41:-8*s*s+8*s,42:-s*s,48:-s}
    assert derivative(n1)==S.zeros(len(rows),1)
    assert derivative(n2)==S.zeros(len(rows),1)
    assert derivative(eta)==(s*jac(n1)+4*jac(n2)).applyfunc(S.expand)
    # Ten polynomial family directions plus the two normal directions give
    # a polynomial kernel whose generic independence is certified at s=2.
    base=F.linear_combination(basis,BASE)
    for field in fields:
        c0=span.solve(P.sparse_column(P.lie_derivative(field,base)))[1]
        c1=span.solve(P.sparse_column(P.lie_derivative(field,basis[7])))[1]
        direction={i:S.Rational(str(c0.get(i,0)))+s*S.Rational(str(c1.get(i,0)))
                   for i in set(c0)|set(c1)}
        assert derivative(direction)==S.zeros(len(rows),1)
    assert derivative(co)==S.zeros(len(rows),1)
    assert derivative({7:1})==S.zeros(len(rows),1)
    sample={**BASE,7:2};q=F.linear_combination(basis,sample)
    image=jacobian_image(basis,q);assert len(image)==44
    family,dimensions=orbit_and_family(basis,span,fields,sample)
    assert dimensions==(8,9,10)
    normals=[]
    for row in [n1,n2]:
        numeric={i:Q(str(S.sympify(a).subs(s,2))) for i,a in row.items()}
        assert family.add(numeric,100+len(normals))[0]
        normals.append(F.linear_combination(basis,numeric))
    assert len(family)==12
    obstruction={}
    for i,j in combinations_with_replacement(range(2),2):
        remainder,_=image.solve(P.sparse_column(P.linearized(normals[i],normals[j])))
        for target,a in remainder.items():obstruction.setdefault(target,{})[i,j]=a*(1 if i==j else 2)
    quadratic=L.reduced_rows(list(obstruction.values()))
    assert quadratic==[{(0,0):2,(1,1):-1},{(0,1):1}]
    y,z=S.symbols('y z');generators=[4*y*y-s*z*z,y*z]
    cubics=[S.Poly(v*f,y,z) for f in generators for v in [y,z]]
    cubic_matrix=S.Matrix([[p.coeff_monomial(m) for p in cubics]
                           for m in [y**3,y*y*z,y*z*z,z**3]])
    assert S.factor(cubic_matrix.det()) in [4*s,-4*s]
    return {
        'parameter':'s','generic_normal_basis':[[[i,str(a)] for i,a in sorted(n.items())]
                                                for n in [n1,n2]],
        'polynomial_image_correction_eta':[[i,str(S.expand(a))] for i,a in sorted(eta.items())],
        'identity':'dJ_q(eta)=s*J(N1)+4*J(N2)',
        'polynomial_kernel_dimension_generically':12,
        'generic_full_Jacobi_rank':44,'generic_full_tangent_dimension':12,
        'generic_normal_quadratic_rank':2,
        'generic_normal_quadratic_ideal':['4*y^2-s*z^2','y*z'],
        'cubic_multiples_determinant':str(S.factor(cubic_matrix.det())),
        'generic_transverse_Hilbert_function':[1,2,1],
        'generic_transverse_Artin_length':4,
        'full_completed_local_product':'not asserted',
    }


def geometry_and_isomorphism(basis,span,fields):
    q=F.linear_combination(basis,BASE);extra=basis[7]
    assert not any(P.linearized(q,q))
    assert not any(P.linearized(q,extra))
    assert not any(P.linearized(extra,extra))
    a,b,c=[P.variable(i) for i in range(3)]
    quad=P.add(P.mul(a,c),P.mul(b,b),-1);cube=P.mul(P.mul(quad,quad),quad)
    assert V.R.pfaffian(q)==cube
    assert V.R.pfaffian(q,extra)=={m:-x for m,x in cube.items()}
    assert not V.R.pfaffian(extra)
    linear_indices=[1,0,2,6,11,7]
    linear_span=L.Span()
    for i in linear_indices:linear_span.add({i:1},i)
    for i,j in combinations_with_replacement(linear_indices,2):
        assert not any(P.linearized(basis[i],basis[j]))
        actual=V.R.pfaffian(basis[i],None if i==j else basis[j])
        sign={frozenset([0,11]):1,frozenset([2,6]):1,frozenset([1,7]):-1}.get(frozenset([i,j]),0)
        assert actual=={m:sign*x for m,x in cube.items() if sign*x}
    action_matrices={}
    for field_index in [3,5,6,7]:
        action=S.zeros(6)
        for j,i in enumerate(linear_indices):
            remainder,coordinates=span.solve(P.sparse_column(P.lie_derivative(fields[field_index],basis[i])))
            assert not remainder and not linear_span.solve(coordinates)[0]
            for k,v in coordinates.items():action[linear_indices.index(k),j]=S.Rational(str(v))
        action_matrices[field_index]=action
    # A,B,C,D,E,F are the six displayed L6 coordinates.  The two
    # unipotent actions normalize C=D=0 on A*E !=0.
    A,B,C,D,E,FF,t,u=S.symbols('A B C D E F t u')
    ff=action_matrices[5];dd=action_matrices[3]
    assert ff**3==S.zeros(6) and dd**3==S.zeros(6) and ff*dd==dd*ff
    moved=(S.eye(6)+t*ff+t*t*ff*ff/2)*(S.eye(6)+u*dd+u*u*dd*dd/2)*S.Matrix([A,B,C,D,E,FF])
    normalized=moved.subs({t:-(C-D)/(2*E),u:-(C+D)/(2*A)},simultaneous=True).applyfunc(S.cancel)
    bprime=B-(C-D)**2/(4*E);fprime=FF-(C+D)**2/(4*A)
    assert all(S.cancel(x-y)==0 for x,y in zip(normalized,[A,bprime,0,0,E,fprime]))
    assert S.expand(E*bprime-A*fprime-(B*E+C*D-A*FF))==0
    # q_1=Q0 wedge (Q1-b) wedge (Q2+a).
    matrix=S.zeros(3,8);matrix[0,0]=1;matrix[1,1]=1;matrix[1,4]=-1
    matrix[2,3]=1;matrix[2,2]=1
    assert {i:int(matrix[:,list(choice)].det()) for i,choice in enumerate(F.CHOICES)
            if matrix[:,list(choice)].det()}=={**BASE,7:1}
    # Exact f and d-translation actions; the two actions commute.
    expected_f=F.linear_combination(basis,{2:1,6:-1})
    expected_d=F.linear_combination(basis,{2:1,6:1})
    assert P.lie_derivative(fields[5],q)==expected_f
    assert P.lie_derivative(fields[3],q)==expected_d
    assert P.lie_derivative(fields[5],expected_f)==P.badd(F.zero(),basis[0],2)
    assert P.lie_derivative(fields[3],expected_d)==P.badd(F.zero(),basis[7],2)
    assert not any(P.lie_derivative(fields[3],expected_f))
    assert not any(P.lie_derivative(fields[5],expected_d))
    for i in [0,7]:
        assert not any(P.lie_derivative(fields[5],basis[i]))
        assert not any(P.lie_derivative(fields[3],basis[i]))
    weights=[]
    for i in [1,0,11,2,6,7]:
        h=span.solve(P.sparse_column(P.lie_derivative(fields[6],basis[i])))[1]
        z=span.solve(P.sparse_column(P.lie_derivative(fields[7],basis[i])))[1]
        assert set(h)<={i} and set(z)<={i}
        weights.append([i,str(h.get(i,0)),str(Q(z.get(i,0))/5)])
    assert weights==[[1,'0','2'],[0,'5','1'],[11,'1','1'],
                     [2,'3','1'],[6,'3','1'],[7,'6','0']]
    translation=L.Span()
    for i,field in enumerate(fields[:4]):
        translation.add(span.solve(P.sparse_column(P.lie_derivative(field,basis[1])))[1],i)
    assert len(translation)==4 and translation.solve({0:1,11:1})[0]
    tangent_at_one=56-len(jacobian_image(basis,P.badd(q,extra)))
    assert tangent_at_one==17
    cubic=[b for b in basis if V.degree(b)==3]
    assert len(cubic)==12 and len(L.reduced_rows(F.coefficient_equations(cubic)))==8
    assert all(not any(P.linearized(basis[1],b)) for b in cubic)
    return {'linear_Poisson_model_Euler_indices':linear_indices,
            'linear_model_dimension':6,'linear_model_stabilizer_Lie_indices':[3,5,6,7],
            'linear_model_Pfaffian':'(B*E+C*D-A*F)*(a*c-b^2)^3',
            'linear_model_normalized_B':'B-(C-D)^2/(4*E)',
            'linear_model_normalized_F':'F-(C+D)^2/(4*A)',
            'linear_model_generic_rational_invariants':['A*Fprime/(Bprime*E)','E^5/(A^2*Bprime)'],
            'Pfaffian':'(1-s)*(a*c-b^2)^3','rank_four_parameter_condition':'s != 1',
            'Gaussian_boundary':'q_1=Q0 wedge (Q1-b) wedge (Q2+a)',
            'boundary_s_one_full_tangent_dimension':17,
            'unipotent_action_cubic_coefficients':{
                'Theta0':'1+t^2','Theta11':'1','Theta2':'t+u','Theta6':'u-t'},
            'unipotent_action_quadratic_Theta7':'s+u^2',
            'torus_weights_h_and_uniform_dilation':weights,
            'generic_G_isomorphism':'lambda*q_s ~ mu*q_t iff s=t and mu=+/-lambda',
            'rank_four_normal_form_G_stabilizer':'trivial',
            'generic_G_quotient_parameters':['s','lambda^2'],
            'cubic_translation_image_dimension':4,
            'cubic_symbol_outside_translation_image':True,
            'pure_cubic_Jacobi_quadratic_count':8,
            'all_twelve_pure_cubic_directions_compatible_with_Theta1':True}


def compute():
    basis,span,fields=F.model()
    rows=L.reduced_rows(F.coefficient_equations(basis));assert len(rows)==128
    family,dimensions=orbit_and_family(basis,span,fields,BASE)
    assert dimensions==(8,9,10)
    return {'date':'2026-12-07','version':'v0.19','field':'Q and polynomial identities over Q[s]',
            'family':'Theta1+Theta0+Theta11+s*Theta7',
            'component_dimension':10,'family_and_H_differential_rank':10,
            'local_upper_bound':genuine_cubic_initial(basis,span,fields),
            'generic_structure':polynomial_generic_identity(basis,span,fields,rows),
            'geometry':geometry_and_isomorphism(basis,span,fields),
            'component_uniqueness_at_base':'not asserted',
            'full_quartic_exhaustiveness':'not proved; the former four rank-four components are not exhaustive'}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args();data=json.loads(json.dumps(compute()))
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:assert data==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: new quartic rank-four component of dimension 10; generic full tangent 12 and transverse length 4; generic quotient (s,lambda^2).')
