#!/usr/bin/env python3
"""Constant-factor rank-two geometry and generic orbits on the fourfold.

The reduced constant-factor locus is determined for all three GL2-orbits
of binary cubic lines.  This is not a classification of all rank-two
Poisson structures: h wedge z is an explicit counterexample to a universal
constant-factor assertion.  C11 receives four rational orbit invariants.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json

import sympy as S
import verify_fourfold_rank_two_local as G

F,L,P,Q=G.F,G.L,G.P,G.Q
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'fourfold_rank_two_geometry.json'


def factor_constraints(basis,vector,invariant):
    matrix=L.Span()
    for j,bivector in enumerate(basis):
        column={}
        for k,(a,b,c) in enumerate(combinations(range(4),3)):
            row={}
            for i,p,q,sign in [(a,b,c,1),(b,a,c,-1),(c,a,b,1)]:
                L.accumulate(row,P.entry(bivector,p,q),sign*vector[i])
            for m,value in row.items():column['w',k,m]=value
        if invariant:
            for k,polynomial in enumerate(bivector):
                row={}
                for i,a in enumerate(vector):L.accumulate(row,P.diff(polynomial,i),a)
                for m,value in row.items():column['d',k,m]=value
        matrix.add(column,j)
    return matrix.relations


def common_factor(bivector):
    matrix=L.Span()
    for ell in range(4):
        column={}
        for k,(a,b,c) in enumerate(combinations(range(4),3)):
            row={}
            for i,p,q,sign in [(a,b,c,1),(b,a,c,-1),(c,a,b,1)]:
                if i==ell:L.accumulate(row,P.entry(bivector,p,q),sign)
            for m,value in row.items():column[k,m]=value
        matrix.add(column,ell)
    return matrix.relations


def support_rank(coefficients):
    columns=[]
    for a,b in combinations(range(8),2):
        row={}
        for i,value in coefficients.items():
            triple=F.CHOICES[i]
            if a in triple and b in triple:
                remaining=next(j for j in triple if j not in [a,b])
                row[remaining]=(-1)**(triple.index(a)+triple.index(b)-1)*value
        columns.append(row)
    return L.rank(columns)


def equal_spans(left,right):
    space=L.Span()
    for j,row in enumerate(left):space.add(row,j)
    return len(space)==L.rank(right) and all(not space.solve(row)[0] for row in right)


def factor_fibers(basis,span,fields):
    specifications=[
        ('cube',[1,0,0,0],[0,1,2,3,4],15,10,46),
        ('double',[0,1,0,0],[0,1,3,7,2,9],11,5,35),
        ('simple',[1,0,0,1],[0,1,2,3],8,4,19),
    ]
    result={};spaces={}
    for name,vector,nilpotents,kdim,ldim,number in specifications:
        kernel=factor_constraints(basis,vector,False)
        invariant=factor_constraints(basis,vector,True)
        assert (len(kernel),len(invariant))==(kdim,ldim)
        polynomials=[F.linear_combination(basis,row) for row in kernel]
        equations=L.reduced_rows(F.coefficient_equations(polynomials))
        assert len(equations)==number
        previous=set()
        for i in nilpotents:
            projected=[{m:a for m,a in row.items() if not any(j in previous for j in m)}
                       for row in equations]
            equation_span=L.Span()
            for j,row in enumerate(projected):equation_span.add(row,j)
            assert not equation_span.solve({(i,i):Q(1)})[0]
            previous.add(i)
        assert all(any(i in previous for i in m) for row in equations for m in row)
        reduced=[row for i,row in enumerate(kernel) if i not in previous]
        assert equal_spans(reduced,invariant)
        inv_bivectors=[F.linear_combination(basis,row) for row in invariant]
        assert all(not any(P.linearized(a,b)) for a in inv_bivectors for b in inv_bivectors)
        sample={}
        for j,row in enumerate(invariant):L.accumulate(sample,row,j+1)
        q=F.linear_combination(basis,sample)
        orbit=[P.sparse_column(P.lie_derivative(v,q)) for v in fields]
        result[name]={
            'constant_vector':vector,'factor_space_dimension':kdim,
            'invariant_space_dimension':ldim,
            'factor_basis':[G.encode(row) for row in kernel],
            'invariant_basis':[G.encode(row) for row in invariant],
            'full_restricted_Jacobi_generators':[G.encode(row) for row in equations],
            'successive_radical_coordinate_indices':nilpotents,
            'sample_Euler_coordinates':G.encode(sample),
            'sample_Euler_support_rank':support_rank(sample),
            'sample_common_constant_factor':[G.encode(row) for row in common_factor(q)],
            'sample_full_Jacobi_tangent_dimension':56-L.rank(
                [P.sparse_column(P.linearized(q,b)) for b in basis]),
            'sample_G_orbit_dimension':L.rank(orbit),
            'sample_family_and_G_rank':L.rank(orbit+[P.sparse_column(b) for b in inv_bivectors]),
        }
        assert equal_spans(common_factor(q),[{i:Q(a) for i,a in enumerate(vector) if a}])
        spaces[name]=invariant
    assert [result[n]['sample_Euler_support_rank'] for n, *_ in specifications]==[5,8,3]
    assert [result[n]['sample_family_and_G_rank'] for n, *_ in specifications]==[11,7,7]
    # The simple-root fiber is Lambda^3 of a four-dimensional section space.
    vectors=[{4:1},{2:1,5:1},{6:1},{7:1}]
    exterior=[]
    for triple in combinations(vectors,3):
        row={}
        for i,choice in enumerate(F.CHOICES):
            coefficient=F.det3([[v.get(j,0) for j in choice] for v in triple])
            if coefficient:row[i]=coefficient
        exterior.append(row)
    assert equal_spans(exterior,spaces['simple'])
    simple_vector=[P.add(fields[0][i],fields[3][i]) for i in range(6)]
    euler_family=[span.solve(P.sparse_column(P.wedge(simple_vector,fields[j])))[1]
                  for j in [0,1,2,3,7]]
    assert equal_spans(euler_family,spaces['simple'])
    result['simple']['Gaussian_four_space_basis']=[G.encode(v) for v in vectors]
    return result,spaces


def double_boundary(basis,span,fields,spaces):
    cartan=F.linear_combination(basis,dict(zip(F.TORUS_INDICES,F.CARTAN_DIRECTION)))
    u={48:Q(1),35:Q(2),19:Q(1,2)}
    u_bivector=F.linear_combination(basis,u)
    dc=P.lie_derivative(fields[1],cartan)
    assert dc==F.linear_combination(basis,{43:2,48:2,35:4,19:1})
    assert not any(P.lie_derivative(fields[1],dc))
    for index in [0,4]:
        ray=F.linear_combination(basis,dict(zip(F.TORUS_INDICES,F.TORUS_RAYS[index])))
        assert not any(P.linearized(cartan,ray)) and not any(P.linearized(ray,ray))
        derivative=P.lie_derivative(fields[1],ray)
        assert derivative==P.badd(F.zero(),basis[43],-1)
        assert not any(P.lie_derivative(fields[1],derivative))
    # This Lie description also supplies all constants after generic translation.
    vh=span.solve(P.sparse_column(P.wedge(fields[1],fields[6])))[1]
    vz=span.solve(P.sparse_column(P.wedge(fields[1],fields[7])))[1]
    assert vh=={43:Q(1,3),48:Q(4,3),35:Q(8,3),19:Q(2,3)}
    assert vz=={43:Q(-5)}
    sample=P.badd(basis[43],u_bivector,4)
    tangent=[P.sparse_column(basis[43]),P.sparse_column(u_bivector)]
    tangent += [P.sparse_column(P.lie_derivative(fields[i],sample)) for i in [0,2,3]]
    assert L.rank(tangent)==5
    return {
        'boundary_dimension':7,'containing_Torus_plane_indices':[0,4],
        'first_derivative_of_Cartan':G.encode(span.solve(P.sparse_column(dc))[1]),
        'first_derivative_of_each_ray':[[43,'-1']],
        'second_derivatives_zero':True,
        'generic_translation_and_two_parameter_rank':5,
        'generic_normal_form':'partial_b wedge (h+rho*z)',
        'excluded_rho_for_translation_normalization':['-3/5','1/5','3/5'],
        'generic_isomorphism_condition':'rho=rho_prime',
        'full_Poisson_component':False,
    }


def generic_C11_orbits(basis,span,fields):
    indices=list(range(46,56));actions={}
    for j in [1,2,3,4,6,7]:
        matrix=S.zeros(10,10)
        for k,i in enumerate(indices):
            remainder,row=span.solve(P.sparse_column(P.lie_derivative(fields[j],basis[i])))
            assert not remainder and all(46<=n<56 for n in row)
            for n,a in row.items():matrix[n-46,k]=S.Rational(str(a))
        actions[j]=matrix
    A,B,D,C,E,FF,GG,H,I,J=S.symbols('A B D C E F G H I J')
    variables=[A,B,D,C,E,FF,GG,H,I,J];column=S.Matrix(variables)
    delta=B*C-A*A;xi=B*E-A*FF-C*D;s=A/B
    cp=delta/B;ep=E-s*FF-s*s*D;fp=FF+2*s*D
    hp=H-s*I;jp=J-2*s*H+s*s*I;e0=xi/B
    rb=(fp-GG)/(2*B);rc=-D/B;rd=-(fp+GG)/(2*cp)
    h0=hp-D*GG/B+rd*e0
    i0=I-D*D/B-(fp+GG)**2/(4*cp)
    j0=jp-(fp-GG)**2/(4*B)-2*D*ep/B+cp*D*D/B**2
    e_matrix=actions[4]
    assert e_matrix**3==S.zeros(10)
    after_e=(S.eye(10)+s*e_matrix+s*s*e_matrix**2/2)*column
    expected_e=S.Matrix([0,B,D,cp,ep,fp,GG,hp,I,jp])
    assert all(S.cancel(a-b)==0 for a,b in zip(after_e,expected_e))
    translation=rb*actions[1]+rc*actions[2]+rd*actions[3]
    assert translation**3==S.zeros(10)
    after_translation=(S.eye(10)+translation+translation**2/2)*expected_e
    expected_translation=S.Matrix([0,B,0,cp,e0,0,0,h0,i0,j0])
    assert all(S.cancel(a-b)==0 for a,b in zip(after_translation,expected_translation))
    invariants=[S.factor(delta/B**4),S.factor(B**4*h0/e0**2),
                S.factor(B**5*i0/e0**2),S.factor(B**3*j0/e0**2)]
    for action in actions.values():
        variation=action*column
        for invariant in invariants:
            assert S.cancel(sum(S.diff(invariant,x)*dx for x,dx in zip(variables,variation)))==0
    kappa,hh,ii,jj=S.symbols('kappa eta_H eta_I eta_J')
    representative={A:0,B:1,D:0,C:kappa,E:1,FF:0,GG:0,H:hh,I:ii,J:jj}
    assert [S.cancel(invariant.subs(representative)) for invariant in invariants]==[kappa,hh,ii,jj]
    scalar=S.symbols('lambda',nonzero=True)
    scalar_weights=[-2,3,4,2]
    for invariant,weight in zip(invariants,scalar_weights):
        assert S.cancel(invariant.subs({x:scalar*x for x in variables},simultaneous=True)
                        -scalar**weight*invariant)==0
    sample=dict(zip(variables,[2,4,1,3,5,2,3,4,5,6]))
    before_t=[S.cancel(p.subs(sample)) for p in expected_translation]
    h_parameter=S.Rational(2);center_parameter=S.cancel(e0.subs(sample)/h_parameter**5)
    h_weights=[int(actions[6][j,j]) for j in range(10)]
    center_weights=[int(actions[7][j,j]/5) for j in range(10)]
    normalized=[S.cancel(p*h_parameter**h*center_parameter**z)
                for p,h,z in zip(before_t,h_weights,center_weights)]
    values=[S.cancel(p.subs(sample)) for p in invariants]
    assert normalized==[0,1,0,values[0],1,0,0,values[1],values[2],values[3]]
    normal_q=F.linear_combination(basis,{47:1,49:1,50:1,53:2,54:3,55:4})
    assert common_factor(normal_q)==[{0:1}]
    assert support_rank({47:1,49:1,50:1,53:2,54:3,55:4})==5
    return {
        'coefficient_order':['A','B','D','C','E','F','G','H','I','J'],
        'Euler_indices':indices,'open_condition':'B*(B*C-A^2)*(B*E-A*F-C*D) != 0',
        'delta':'B*C-A^2','xi':'B*E-A*F-C*D',
        'unipotent_normalizing_parameters':[str(S.factor(p)) for p in [s,rb,rc,rd]],
        'constant_coefficients_after_unipotent_normalization':[str(S.factor(p)) for p in [h0,i0,j0]],
        'rational_invariants':[str(p) for p in invariants],
        'normal_form':'Theta47+kappa*Theta49+Theta50+eta_H*Theta53+eta_I*Theta54+eta_J*Theta55',
        'normal_form_condition':'kappa != 0',
        'generic_isomorphism_condition':'the four parameters agree exactly',
        'additional_scalar_action_weights':scalar_weights,
        'residual_finite_action':'trivial; the two square-root choices differ by the ineffective common mu2',
        'infinitesimal_invariant_checks':24,
        'rational_sample_input':[2,4,1,3,5,2,3,4,5,6],
        'rational_sample_invariants':[str(v) for v in values],
        'h_weights':h_weights,'uniform_scaling_weights':center_weights,
    }


def compute():
    basis,span,fields=F.model()
    fibers,spaces=factor_fibers(basis,span,fields)
    counterexample=P.wedge(fields[6],fields[7])
    coefficients=span.solve(P.sparse_column(counterexample))[1]
    assert not any(P.linearized(counterexample,counterexample))
    assert not common_factor(counterexample) and support_rank(coefficients)==8
    result={
        'date':'2026-12-06','version':'v0.17','field':'Q',
        'constant_factor_fibers':fibers,
        'reduced_constant_factor_locus':{
            'irreducible_component_names':['C11','D7','E7'],
            'dimensions':[11,7,7],
            'E7':'closed image of v wedge (c*z+t), [v] in P(Lie Ga4), c in C, t in Lie Ga4',
            'E7_containment':'Gaussian component',
            'unique_full_Poisson_component_with_generic_constant_factor':'C11'},
        'double_root_boundary':double_boundary(basis,span,fields,spaces),
        'C11_generic_orbits':generic_C11_orbits(basis,span,fields),
        'counterexample_to_universal_constant_factor':{
            'bivector':'h wedge z','Euler_coordinates':G.encode(coefficients),
            'Euler_support_rank':8,'common_constant_factor_dimension':0},
        'scope':'complete reduced constant-factor locus and generic C11/D7 orbits; full rank-two exhaustiveness remains open',
    }
    return json.loads(json.dumps(result))


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: three constant-factor types, D7 common boundary, and four generic C11 orbit invariants')


if __name__=='__main__':main()
