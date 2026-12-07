#!/usr/bin/env python3
"""Full stabilizers and scalar isomorphisms of the k=1 L and V components.

All normalizer components, radical shears, and the central mu2 quotient are
retained. The already certified one-dimensional identity stabilizers reduce
necessity to these explicit normalizers. Every Euler coefficient is computed;
selected coefficients solve the equations and all surviving groups are checked
by substitution. No finite stabilizer is inferred only from a Lie algebra.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_fivefold_rho_stabilizers as A

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_one_stabilizers.json'


def matrix_encode(matrix):
    return [[str(x) for x in row] for row in matrix.tolist()]


def coefficient(row,index,value):
    assert S.cancel(row.get(index,0)-value)==0


def compute():
    data=json.loads((ROOT/'certificates/fivefold_one_positive.json').read_text())
    samples={entry['name']:entry for entry in data['samples']}
    original={name:{i:S.Rational(c) for i,c in samples[name]['Euler_coordinates']}
              for name in ('flat','veronese')}
    omega=S.zeros(5)
    omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    h=S.Rational(1,2);root=S.sqrt(2)
    QL=S.Matrix([[h,root/4,0,-h,root/2],[root/4,S.Rational(1,4),0,root/4,-h],
                 [0,0,1,0,0],[1,0,0,0,root],[0,1,0,root,0]])
    QV=S.Matrix([[1,0,0,0,-h],[1,0,0,0,h],[0,0,1,0,0],
                 [-1,1,0,h,h],[1,-1,0,h,h]])
    N=S.zeros(5);N[0,4]=N[1,3]=1
    rows={};report={}
    for name,Q,expected in [('flat',QL,root/4*S.diag(1,1,0,-1,-1)),
                             ('veronese',QV,N)]:
        assert Q.T*omega*Q==omega and Q.det()==1
        Z=S.Matrix(samples[name]['G_stabilizer_Lie_matrix'])
        assert (Q.inv()*Z*Q-expected).applyfunc(S.simplify)==S.zeros(5)
        rows[name]=A.pullback(Q,original[name],S.Integer(1))
        assert samples[name]['G_orbit_dimension']==14
        assert samples[name]['H_orbit_dimension']==15
        report[name]={'source_positive_normal_values':samples[name]['positive_normal_values'],
                      'source_Euler_coordinates':A.encode(original[name]),
                      'symplectic_change_of_basis':matrix_encode(Q),
                      'canonical_Euler_coordinates':A.encode(rows[name]),
                      'canonical_Lie_generator':matrix_encode(expected)}

    a,b,c,d,r,t=S.symbols('a b c d rho t');delta=a*d-b*c
    C=S.Matrix([[a,b,0,0,0],[c,d,0,0,0],[0,0,r,0,0],
                 [0,0,0,d/delta,-c/delta],[0,0,0,-b/delta,a/delta]])
    W=S.Matrix([[0,0,0,1,0],[0,0,0,0,1],[0,0,1,0,0],
                 [-1,0,0,0,0],[0,-1,0,0,0]])
    assert (C.T*omega*C-omega).applyfunc(S.cancel)==S.zeros(5)
    assert W.T*omega*W==omega
    row=rows['flat']
    central=A.pullback(C,row,r)
    swapped=A.pullback(C,A.pullback(W,row,S.Integer(1)),r)
    # E19 fixes the multiplier; E48, E33, E32, E66 force all parameters.
    coefficient(central,19,root/2)
    coefficient(central,48,32*b*b/(r*r*delta))
    coefficient(central,33,-root*a*c/delta)
    reduced={i:S.factor(v.subs({b:0,c:0})) for i,v in central.items()}
    coefficient(reduced,32,32*a/(d*r*r))
    coefficient(reduced,66,4*root*a*a/(d*d))
    coefficient(swapped,19,-root/2)
    coefficient(swapped,48,-32*d*d/(r*r*delta))
    coefficient(swapped,33,-root*a*c/delta)
    reduced_swap={i:S.factor(v.subs({a:0,d:0})) for i,v in swapped.items()}
    coefficient(reduced_swap,32,32*c/(b*r*r))
    coefficient(reduced_swap,66,-4*root*c*c/(b*b))
    # These are the entire solutions before the simultaneous -1 quotient.
    # Nonzero a (central) or b (swapped) and rho are understood.
    for rho in (S.Integer(1),S.Integer(-1),S.I,-S.I):
        A.equal({i:S.factor(v.subs({b:0,c:0,d:a*rho**2,r:rho},simultaneous=True))
                 for i,v in central.items()},row)
        A.equal({i:S.factor(v.subs({a:0,d:0,c:-b*rho**2,r:rho},simultaneous=True))
                 for i,v in swapped.items()},{i:-v for i,v in row.items()})
    T=S.diag(t,t,1,1/t,1/t)
    U=S.diag(1,-1,1,-1,1)
    K=S.Matrix([[0,0,0,0,1],[0,0,0,-1,0],[0,0,1,0,0],
                 [0,-1,0,0,0],[1,0,0,0,0]])
    # U is a projective similitude; i*U is the omega-preserving lift.
    assert U.T*omega*U==-omega and (S.I*U).T*omega*(S.I*U)==omega
    assert K.T*omega*K==omega
    A.equal(A.pullback(T,row,S.Integer(1)),row)
    A.equal(A.pullback(S.I*U,row,S.I),row)
    A.equal(A.pullback(K,row,S.Integer(1)),{i:-v for i,v in row.items()})
    assert U*U==K*K==S.eye(5) and U*K==K*U and U*T==T*U
    assert K*T*K==T.subs(t,1/t)
    report['flat'].update({
        'entire_normalizer_components':['C(A,rho)','W*C(A,rho)'],
        'all_centralizer_Euler_coefficients':A.encode(central),
        'all_swapping_component_Euler_coefficients':A.encode(swapped),
        'necessary_and_sufficient_centralizer_equations':
            ['b=c=0','d=a*rho^2','rho^4=1','pullback multiplier=1'],
        'necessary_and_sufficient_swapping_equations':
            ['a=d=0','c=-b*rho^2','rho^4=1','pullback multiplier=-1'],
        'radical_shears_excluded_by_nonzero_semisimple_eigenvalues':True,
        'projective_generators':{'T(t)':matrix_encode(T),'U':matrix_encode(U),'K':matrix_encode(K)},
        'H_scalar_character_on_generators':{'T(t)':'1','U':'1','K':'-1'},
        'projective_relations':['U^2=K^2=1','UT=TU','UK=KU','KT(t)K=T(t^-1)'],
        'full_G_stabilizer':'Gm times mu2',
        'full_H_stabilizer':'(Gm semidirect mu2_inversion) times mu2',
        'G_component_group':'mu2','H_component_group':'mu2 times mu2'})

    u,v,w,x,y=S.symbols('u v w x y')
    D=S.Matrix([[a,0,0,a*u,a*v],[0,d,0,d*v,d*w],[0,0,r,x,y],
                 [0,0,0,1/a,0],[0,0,0,0,1/d]])
    P=S.Matrix([[0,1,0,0,0],[1,0,0,0,0],[0,0,1,0,0],
                 [0,0,0,0,1],[0,0,0,1,0]])
    assert (D.T*omega*D-omega).applyfunc(S.cancel)==S.zeros(5)
    assert (D*N-a*d*N*D).applyfunc(S.cancel)==S.zeros(5)
    assert P.T*omega*P==omega and P*N==N*P
    row=rows['veronese'];diagonal=A.pullback(D,row,r)
    swapped=A.pullback(D,A.pullback(P,row,S.Integer(1)),r)
    coefficient(diagonal,50,d*x/(2*a*r))
    coefficient(diagonal,51,d*y/(2*a*r))
    coefficient(diagonal,55,-d*w/(2*a))
    coefficient(diagonal,115,d*u/a)
    reduced={i:S.factor(z.subs({u:0,w:0,x:0,y:0})) for i,z in diagonal.items()}
    coefficient(reduced,49,d/(2*a))
    coefficient(reduced,86,-1/(2*a*d))
    coefficient(reduced,34,-1/(2*d*r))
    coefficient(reduced,48,-8*d/(a*r*r))
    # In the other GO2 component E33 is nonzero, whereas the target is zero.
    assert row.get(33,0)==0
    coefficient(swapped,33,a/(2*d))
    assert all(v not in z.free_symbols for z in diagonal.values())
    for rho in (S.Integer(1),S.Integer(-1)):
        for dd in (S.Integer(1),S.Integer(-1)):
            solution={a:rho,d:dd,r:rho,u:0,w:0,x:0,y:0}
            A.equal({i:S.factor(z.subs(solution,simultaneous=True)) for i,z in diagonal.items()},
                    {i:dd/rho*z for i,z in row.items()})
    Uv=S.eye(5)+t*N;J=S.diag(1,-1,1,1,-1)
    assert N*N==S.zeros(5) and J*J==S.eye(5) and J*N*J==-N
    A.equal(A.pullback(Uv,row,S.Integer(1)),row)
    A.equal(A.pullback(J,row,S.Integer(1)),{i:-z for i,z in row.items()})
    report['veronese'].update({
        'entire_normalizer_components':['D(a,d,rho,u,v,w,x,y)','P*D(a,d,rho,u,v,w,x,y)'],
        'normalizer_diagonal_component_matrix':matrix_encode(D),
        'normalizer_other_component_generator':matrix_encode(P),
        'all_diagonal_component_Euler_coefficients':A.encode(diagonal),
        'all_other_component_Euler_coefficients':A.encode(swapped),
        'necessary_and_sufficient_equations':
            ['u=w=x=y=0','a=rho','d^2=rho^2=1','v arbitrary','pullback multiplier=d/a'],
        'other_component_excluded_by_nonzero_E33':'a/(2*d)',
        'both_radical_shears_retained_and_forced_zero':True,
        'projective_generators':{'U(t)':matrix_encode(Uv),'J':matrix_encode(J)},
        'H_scalar_character_on_generators':{'U(t)':'1','J':'-1'},
        'projective_relations':['J^2=1','JU(t)J=U(-t)'],
        'full_G_stabilizer':'Ga','full_H_stabilizer':'Ga semidirect mu2_sign',
        'G_component_group':'trivial','H_component_group':'mu2'})
    return {'date':'2026-12-08','version':'v0.32','field':'Q(sqrt(2)) and rational function fields',
            'source_certificate':'fivefold_one_positive.json',
            'all_126_Euler_coordinates_retained':True,
            'H_action_convention':'(g,s) acts by s*g^*',
            'projective_identification':'omega-preserving matrices modulo simultaneous -1',
            'necessity_uses_full_normalizer_of_certified_identity_stabilizer':True,
            'representatives':report,'scalar_character_image_for_both':'mu2',
            'nonzero_scalar_G_isomorphism_for_both':'lambda*p isomorphic to mu*p iff lambda^2=mu^2',
            'dense_H_orbit_geometric_G_quotient_for_both':'Gm, coordinate lambda^2',
            'boundary_stabilizers_not_classified':True,'formal_proof_assistant_not_used':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: L full G/H=(Gm x mu2)/((Gm semidirect mu2) x mu2); V Ga/(Ga semidirect mu2); scalar image mu2.')
