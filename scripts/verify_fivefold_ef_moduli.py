#!/usr/bin/env python3
"""All G/H transporters and full stabilizers on the E/F affine planes.

The full, constant Ga2 identity stabilizers force every transporter into
their normalizers.  We evaluate the full 126-coordinate Euler action of
complete normalizer slices and retain coefficients proving necessity.
The manuscript proves the normalizer exhaustion and the rational quotients.
No generic-v division is made: every exceptional v and u=0 are retained.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_ef_global as G

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_ef_moduli.json'
STRATA = ROOT/'certificates/fivefold_ef_strata.json'
A = G.A


def equal_matrix(left,right):
    assert left.shape == right.shape
    assert all(S.cancel(value) == 0 for value in left-right)


def pencil(name):
    data = G.DATA[name]
    Q = S.diag(*map(S.Rational,data['S_diagonal']))
    r = S.Matrix([list(map(S.Rational,data['r']))])
    N,M = S.zeros(5),S.zeros(5)
    N[:2,3:5],M[2,3:5] = Q,r
    return Q,r,N,M


def normalizer_slice(name,epsilon,a,b,rho,h,k,l,m):
    T = S.Matrix([[3,1],[4,1]]) if name == 'E' else S.Matrix([[1,1],[1,-1]])
    Q,r,_,_ = pencil(name)
    block = (T*S.diag(a,epsilon*a if name == 'E' else b)*T.inv()).applyfunc(S.factor)
    alpha = a*a if name == 'E' else a*b
    radical_row = (h*r*block.T.inv()*Q.inv()).applyfunc(S.factor)
    shear = S.Matrix([[0,k],[k,l]])
    matrix = S.zeros(5)
    matrix[:2,:2],matrix[:2,3:5] = block,block*shear
    matrix[2,:2],matrix[2,2],matrix[2,4] = radical_row,rho,m
    matrix[3:5,3:5] = block.T.inv()
    equal_matrix(block*Q*block.T,alpha*Q)
    equal_matrix(r*block.T,a*r)
    equal_matrix(radical_row*Q*block.T,h*r)
    return matrix,block,alpha


def compute():
    a,b,rho,scalar = S.symbols('a b rho scalar',nonzero=True)
    h,k,l,m,u,v,up,vp = S.symbols('h k l m u v up vp')
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    strata = json.loads(STRATA.read_text())
    for name in ('E','F'):
        assert strata['families'][name]['all_parameter_G_orbit_dimension'] == 13
        assert strata['families'][name]['H_orbit_dimension_u_zero_nonzero'] == [13,14]
    reports = {}
    for name,epsilon in [('E',1),('E',-1),('F',1)]:
        matrix,block,alpha = normalizer_slice(name,epsilon,a,b,rho,h,k,l,m)
        Q,r,N,M = pencil(name)
        equal_matrix(matrix.T*omega*matrix,omega)
        assert S.cancel(matrix.det()-rho) == 0
        equal_matrix(matrix*N*matrix.inv(),alpha*N+h*M)
        equal_matrix(matrix*M*matrix.inv(),rho*a*M)
        # All normalizers can be moved into this slice by the fixed Ga2.
        s0,d0 = S.symbols('s0 d0')
        general = matrix.copy()
        general[:2,3:5] = block*S.Matrix([[s0,k],[k,l]])
        general[2,3] = d0
        gauge = S.eye(5)-alpha*s0*N-a*d0/r[0]*M
        normalized = gauge*general
        equal_matrix(block.inv()*normalized[:2,3:5],
                     S.Matrix([[0,k],[k,l-s0*Q[1,1]]]))
        assert S.cancel(normalized[2,3]) == 0
        assert S.cancel(normalized[2,4]-(m-d0*r[1]/r[0])) == 0
        row = G.family(name,u,v)
        output = A.pullback(matrix,row,rho)
        target = G.family(name,up,vp)
        equations = {i:S.factor(scalar*output.get(i,0)-target.get(i,0))
                     for i in set(output)|set(target)}
        # Units are only nonzero group parameters; no u,v factor is inverted.
        if name == 'E':
            necessary = {110:-96*k*scalar/a**2,125:72*l*scalar/a**2,
                         67:-72*h*scalar/(a**3*rho)}
            reduced_m = -24*scalar*m/(a*rho**2)
            assert S.cancel(equations[69]+48*(a*a-scalar)/(a*a)) == 0
            assert S.cancel(equations[83]-12*(a*rho-scalar)/(a*rho)) == 0
            branches = [epsilon]
        else:
            necessary = {110:-2*k*scalar/(a*b),125:2*l*scalar/(a*b),
                         101:-h*scalar/(a*a*b*rho)}
            reduced_m = -scalar*m/(a*rho**2)
            assert S.cancel(equations[83]-scalar*(a*a-b*b)/(2*a*b*b*rho)) == 0
            assert S.cancel(equations[69]+(a*b-scalar)/(a*b)) == 0
            branches = [1,-1]
        for index,expected in necessary.items():
            assert S.cancel(equations[index]-expected) == 0
        assert S.cancel(equations[103].subs({h:0,k:0,l:0})-reduced_m) == 0
        solved = []
        for sign in branches:
            value_scalar = a*a if name == 'E' else sign*a*a
            value_rho = a if name == 'E' else sign*a
            target_v = sign*(v+24)-24 if name == 'E' else v
            target_u = u/value_scalar
            substitution = {h:0,k:0,l:0,m:0,scalar:value_scalar,rho:value_rho,
                            b:sign*a,up:target_u,vp:target_v}
            assert all(S.cancel(value.subs(substitution,simultaneous=True)) == 0
                       for value in equations.values())
            reduced = {i:S.factor(value.subs({h:0,k:0,l:0,m:0,
                       scalar:value_scalar,rho:value_rho,b:sign*a},simultaneous=True))
                       for i,value in equations.items()}
            assert S.cancel(reduced[108]-(up-target_u)) == 0
            expected_v = S.Rational(4,3)*(target_v-vp) if name == 'E' else v-vp
            assert S.cancel(reduced[35]-expected_v) == 0
            if name == 'F':
                before_rho = equations[64].subs({h:0,scalar:value_scalar,b:sign*a},simultaneous=True)
                assert S.cancel(before_rho-(1-sign*a/rho)) == 0
            transport = matrix.subs(substitution,simultaneous=True)
            A.equal(A.pullback(transport,row,value_rho),
                    {i:c/value_scalar for i,c in G.family(name,target_u,target_v).items()})
            equal_matrix(transport*N*transport.inv(),value_scalar*N)
            equal_matrix(transport*M*transport.inv(),value_scalar*M)
            solved.append({'epsilon':sign,'matrix':G.matrix_encode(transport),
                           'rho':str(value_rho),'H_scalar':str(value_scalar),
                           'target_u':str(target_u),'target_v':str(target_v),
                           'all_126_equations_after_substitution_zero':True,
                           'Ga2_conjugation_weight_equals_H_scalar':True})
        reports[name+('_plus' if epsilon == 1 else '_minus')] = {
            'complete_normalizer_slice_matrix':G.matrix_encode(matrix),
            'Ga2_slice_gauge':G.matrix_encode(gauge),
            'all_nonzero_Euler_coefficients':A.encode(output),
            'all_transporter_equations':A.encode(equations),
            'successive_forcing_coefficients':A.encode(necessary),
            'E103_after_h_k_l_zero':str(reduced_m),
            'four_slice_parameters_forced_zero_for_every_u_v':['h','k','l','m'],
            'solved_branches':solved,
        }
    finite = {}
    JE = S.Matrix([[-7,6],[-8,7]])
    JF = S.Matrix([[0,1],[1,0]])
    for name,block,radical,lower in [('E',JE,S.Integer(1),JE.T),
                                   ('F',S.I*JF,-S.I,-S.I*JF)]:
        matrix = S.zeros(5)
        matrix[:2,:2],matrix[2,2],matrix[3:5,3:5] = block,radical,lower
        _,_,N,M = pencil(name)
        equal_matrix(matrix.T*omega*matrix,omega)
        equal_matrix(matrix*N*matrix.inv(),N)
        equal_matrix(matrix*M*matrix.inv(),M)
        equal_matrix(matrix*matrix,S.eye(5) if name == 'E' else -S.eye(5))
        target_v = -v-48 if name == 'E' else v
        A.equal(A.pullback(matrix,G.family(name,u,v),radical),G.family(name,u,target_v))
        finite[name] = {'matrix':G.matrix_encode(matrix),'rho':str(radical),
                        'matrix_square':'I' if name == 'E' else '-I',
                        'projective_order':2,'centralizes_Ga2':True,
                        'target_parameters':['u',str(target_v)],
                        'fixes_exactly':'v=-24' if name == 'E' else 'all u,v'}
    dependencies = [Path(__file__),Path(G.__file__),Path(A.__file__),STRATA]
    return {'date':'2026-12-08','version':'v0.40','field':'C; exact Q and Q(i) identities',
            'input_and_direct_source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest()
                                              for p in dependencies},
            'projective_identification':'omega-preserving representatives modulo simultaneous -I',
            'all_126_Euler_coordinates_used':True,
            'normalizer_exhaustion_uses_constant_full_G_identity_stabilizer_Ga2':True,
            'no_parameter_u_or_v_factor_inverted':True,
            'normalizer_slices':reports,'finite_generators':finite,
            'G_isomorphism_conditions':{'E':"u'=u; v'+24=+(v+24) or -(v+24)",
                                       'F':"u'=u; v'=v"},
            'H_isomorphism_conditions':{'E':"u and u' vanish together; v'+24=+-(v+24)",
                                       'F':"u and u' vanish together; v'=v"},
            'E_and_F_planes_have_no_cross_type_G_or_H_isomorphism':True,
            'full_G_stabilizers':{'E_v_not_minus24':'Ga2','E_v_minus24':'Ga2 times mu2','F_all':'Ga2 times mu2'},
            'H_stabilizer_u_nonzero_equals_G_stabilizer':True,
            'H_stabilizer_u_zero':'replace Ga2 by Ga2 semidirect Gm of weight one; retain same finite factor',
            'rational_quotient_fields':{'E_G':'C(u,(v+24)^2)','E_H':'C((v+24)^2)',
                                        'F_G':'C(u,v)','F_H':'C(v)'},
            'formal_proof_assistant_used':False}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: all E/F plane G/H transporters, full stabilizers and exact finite generators.')
