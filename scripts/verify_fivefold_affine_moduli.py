#!/usr/bin/env python3
"""Full isomorphism classification on p*q*t*(q-p) != 0 of the affine family.

Checks all rational covariance identities, actual odd-symplectic lifts,
base-divisor recovery calculation, normal forms, invariant formulas, and
the polynomial Casimir coordinates at t=0.  Exhaustion of automorphisms
uses the geometric proof in the manuscript, not a family-only ansatz.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_affine_moduli.json'
a,b,c,d,e = X = S.symbols('a b c d e')
p,q,s,t,gamma = PARAMETERS = S.symbols('p q s t gamma')
h,beta,delta,epsilon = S.symbols('h beta delta epsilon')


def tensor(x,pp,qq,ss,tt,gg):
    aa,bb,cc,dd,ee=x
    matrix=S.zeros(5)
    entries={(0,2):1,(1,3):1,(1,4):1,
             (0,3):-pp*aa,(0,4):-qq*aa,(2,3):pp*cc,(2,4):qq*cc,
             (3,4):tt*(qq-pp)*(aa*cc-bb*bb)+ss*bb+tt*(ee-dd)+gg}
    for (i,j),v in entries.items():matrix[i,j]=v;matrix[j,i]=-v
    return matrix


def zero(matrix):
    return all(S.cancel(v)==0 for v in matrix)


def chart(five):
    standard=S.Matrix([[a,b],[b,c],[d,e],[1,0],[0,1]])
    image=five*standard
    affine=image*image[3:5,:].inv()
    return S.Matrix([affine[0,0],affine[0,1],affine[1,1],affine[2,0],affine[2,1]])


def lift(exchange=False):
    if not exchange:
        return S.Matrix([[h,0,0,0,beta],[0,h,0,beta,0],
                         [0,0,h,delta,epsilon],[0,0,0,1,0],[0,0,0,0,1]])
    return S.Matrix([[0,h,0,beta,0],[h,0,0,0,beta],
                     [0,0,-h,epsilon,delta],[0,0,0,0,1],[0,0,0,1,0]])


def compute():
    pi=tensor(X,*PARAMETERS)
    for i,j,k in combinations(range(5),3):
        jacobi=sum(pi[r,z]*S.diff(pi[u,v],X[z])
                   for r,u,v in [(i,j,k),(j,k,i),(k,i,j)] for z in range(5))
        assert S.expand(jacobi)==0

    # Q3 has homogeneous coordinates [F:A:B:C:Z], FZ=AC-B^2.
    # On A != 0 use (u,v,w)=(B/A,Z/A,F/A).
    sigma=pi[:3,:3]
    coordinates=S.Matrix([b/a,1/a,c-b*b/a])
    u,v,w=coordinates
    expected=S.Matrix([[0,0,-u*v],[0,0,-v*v],[u*v,v*v,0]])
    assert zero(coordinates.jacobian([a,b,c])*sigma*coordinates.jacobian([a,b,c]).T-expected)
    # For S' = P S P^T + R the Casimir b' has the displayed coefficients.
    x11,x12,x21,x22=S.symbols('x11 x12 x21 x22')
    P=S.Matrix([[x11,x12],[x21,x22]])
    base=P*S.Matrix([[a,b],[b,c]])*P.T
    assert S.expand(base[0,1]-(x11*x21*a+(x11*x22+x12*x21)*b+x12*x22*c))==0
    # Hence invertibility and centrality force P diagonal or anti-diagonal.
    xx,yy,rho=S.symbols('x y rho')
    for exchange in [False,True]:
        pp=S.Matrix([[0,xx],[yy,0]]) if exchange else S.diag(xx,yy)
        bb=pp*S.Matrix([[a,b],[b,c]])*pp.T
        vv=rho*S.Matrix([[d,e]])*pp.T
        psi=S.Matrix([bb[0,0],bb[0,1],bb[1,1],vv[0],vv[1]])
        transformed=psi.jacobian(X)*pi*psi.jacobian(X).T
        sign=-1 if exchange else 1
        assert S.expand(transformed[0,2]-sign*xx**2*yy**2)==0
        assert S.expand(transformed[1,3]-rho*xx**2*yy)==0
        assert S.expand(transformed[1,4]-rho*xx*yy**2)==0
        # Equality with one common multiplier gives x=y and rho=sign*x.

    # After those anchor equations, all remaining translations of a,c and
    # all fiber-linear translations vanish when p*q != 0.
    alpha,chi,ll,mm=S.symbols('alpha chi ell m')
    psi=S.Matrix([h*a+alpha,h*b+beta,h*c+chi,
                  h*d+ll*a+mm*b+delta,h*e+ll*b+mm*c+epsilon])
    transformed=psi.jacobian(X)*pi*psi.jacobian(X).T
    target=h*h*tensor(psi,p/h,q/h,s,t,gamma)
    mixed=[S.expand((transformed-target)[i,j]) for i,j in [(0,3),(2,4),(0,4),(2,3)]]
    assert zero(S.Matrix(mixed)-S.Matrix([alpha*h*p,-chi*h*q,h*(alpha*q+mm),-h*(chi*p+ll)]))
    anti=S.Matrix([h*c+alpha,h*b+beta,h*a+chi,
                   -h*e+ll*c+mm*b+delta,-h*d+ll*b+mm*a+epsilon])
    transformed=anti.jacobian(X)*pi*anti.jacobian(X).T
    target=-h*h*tensor(anti,-q/h,-p/h,s,t,gamma)
    mixed_anti=[S.expand((transformed-target)[i,j]) for i,j in [(0,3),(2,4),(0,4),(2,3)]]
    assert zero(S.Matrix(mixed_anti)-S.Matrix([alpha*h*q,-chi*h*p,h*(alpha*p-mm),h*(ll-chi*q)]))

    kappa=q-p
    new_s=s/h+2*t*kappa*beta/h**2
    new_gamma=gamma-s*beta/h-t*kappa*beta**2/h**2-t*(epsilon-delta)/h
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    maps=[]
    for exchange in [False,True]:
        five=lift(exchange)
        assert zero(five.T*omega*five-h*omega)
        assert S.factor(five.det())==(-1 if exchange else 1)*h**3
        psi=chart(five)
        if exchange:
            desired=S.Matrix([h*c,h*b+beta,h*a,-h*e+delta,-h*d+epsilon])
            parameters=[-q/h,-p/h,new_s,t/h,new_gamma]
            multiplier=-h*h
        else:
            desired=S.Matrix([h*a,h*b+beta,h*c,h*d+delta,h*e+epsilon])
            parameters=[p/h,q/h,new_s,t/h,new_gamma]
            multiplier=h*h
        assert zero(psi-desired)
        assert zero(psi.jacobian(X)*pi*psi.jacobian(X).T-multiplier*tensor(psi,*parameters))
        maps.append({'exchange':exchange,'matrix':[[str(v) for v in row] for row in five.tolist()],
                     'multiplier':str(multiplier),'target_parameters':[str(S.factor(v)) for v in parameters]})

    normal_H={h:t,beta:-s/(2*kappa),delta:0,epsilon:gamma+s*s/(4*kappa*t)}
    normal_G={h:1,beta:-s/(2*t*kappa),delta:0,epsilon:gamma/t+s*s/(4*kappa*t*t)}
    params=[p/h,q/h,new_s,t/h,new_gamma]
    assert all(S.cancel(f.subs(normal_H)-g)==0 for f,g in zip(params,[p/t,q/t,0,1,0]))
    assert all(S.cancel(f.subs(normal_G)-g)==0 for f,g in zip(params,[p,q,0,t,0]))

    difference=(q-p)/t
    square=(p+q)**2/t**2
    A=t*(p+q);B=t**4
    exchange_H={p:-q,q:-p}
    generator_G={p:S.I*q,q:S.I*p,t:-S.I*t}
    assert all(S.cancel(f.subs(exchange_H,simultaneous=True)-f)==0 for f in [difference,square])
    assert all(S.cancel(f.subs(generator_G,simultaneous=True)-f)==0 for f in [difference,A,B])
    assert S.expand(A*A-difference*difference*B-4*p*q*t*t)==0
    reflection=lift(True).subs({h:1,beta:0,delta:0,epsilon:0})
    additive=S.zeros(5);additive[2,3]=additive[2,4]=1
    assert reflection**2==S.eye(5)
    assert reflection*additive*reflection.inv()==-additive
    order4=lift(True).subs({h:S.I,beta:0,delta:0,epsilon:0})
    assert order4**4==S.eye(5)
    assert order4**2==lift(False).subs({h:-1,beta:0,delta:0,epsilon:0})
    # On the normal form, t != 0 forces h=1 for a stabilizer; then beta=0
    # and epsilon=delta.  The exchange branch exists exactly at p+q=0.
    assert S.cancel(new_s.subs({s:0,h:1})-2*beta*t*(q-p))==0
    assert S.cancel(new_gamma.subs({s:0,gamma:0,h:1,beta:0})-t*(delta-epsilon))==0

    # The complete t=0 Casimir field has a polynomial coordinate generator.
    D=d+p*a*c
    f0=e-d+kappa*a*c+s*b*b/2+gamma*b
    zero_coordinates=S.Matrix([a,c,b,D,f0])
    jacobian=zero_coordinates.jacobian(X)
    assert S.factor(jacobian.det())==-1
    zero_tensor=S.zeros(5)
    zero_tensor[0,1]=zero_tensor[2,3]=1
    zero_tensor[1,0]=zero_tensor[3,2]=-1
    assert zero(jacobian*pi.subs(t,0)*jacobian.T-zero_tensor)

    return {'version':'v0.27','date':'2026-12-07','field':'Q',
            'open_condition':'p*q*t*(q-p) != 0',
            'base_Poisson_tensor':'partial_a wedge partial_c',
            'base_unique_zero_divisor':'Z=0 in Q3: FZ=AC-B^2',
            'base_tensor_on_A_nonzero_chart':'-v*(u*partial_u+v*partial_v) wedge partial_w',
            'all_isomorphisms_exhaustion_uses_manuscript_proof':True,
            'mixed_translation_residuals':[str(v) for v in mixed],
            'mixed_translation_residuals_exchange':[str(v) for v in mixed_anti],
            'full_covariance_maps':maps,
            'H_normal_form':'pi(p/t,q/t,0,1,0)',
            'H_complete_invariants':[str(difference),str(square)],
            'H_normal_form_involution':'(P,Q) -> (-Q,-P)',
            'G_normal_form':'pi(p,q,0,t,0)',
            'G_normal_form_order_four_action':'(p,q,t) -> (i*q,i*p,-i*t)',
            'G_complete_invariants':[str(difference),str(A),str(B)],
            'all_G_stabilizers_on_open':'Ga',
            'H_stabilizer_when_p_plus_q_nonzero':'Ga',
            'H_stabilizer_when_p_plus_q_zero':'Ga semidirect mu2; inversion action',
            'exceptional_H_scalar_projection':'{1,-1}',
            't_zero_Casimir':str(f0),
            't_zero_polynomial_coordinate_Jacobian':'-1',
            't_zero_complete_center_uses_coordinate_proof':'C(f0)',
            't_zero_chart_fibers':'A4, single leaves of restricted Poisson structure',
            'excluded_p_q_q_minus_p_zero_isomorphisms_not_classified':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: affine-family full H/G moduli, Ga and exceptional Ga semidirect mu2 stabilizers, t=0 center.')
