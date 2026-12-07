#!/usr/bin/env python3
"""Complete isomorphisms and finite stabilizers on c*r*s != 0 of P17.

Exact rational identities reduce the full tensor to an sl2-base model.
The manuscript proves the intrinsic recovery of the ordered base points,
which is essential for the necessity of the orbit invariants and exhaustion
of the finite stabilizers. No classification of the excluded boundary is
inferred from these calculations.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S
from flint import fmpq as FQ, fmpq_mat
import verify_fivefold_kernel_stabilizers as R

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_kernel_moduli.json'
A,B,C,D,E,r,s = S.symbols('A B C D E r s')
X = [A,B,C,D,E]
PAIRS = list(combinations(range(5),2))


def zero(matrix):
    return all(S.cancel(v) == 0 for v in matrix)


def canonical_tensor(values,u,k):
    a,b,c,d,e = values
    coefficients = [-a/4,-b/2,S.Integer(0),-d/4,-c/4,d/8,-e/8,e/4,
                    S.Integer(0),-4*u*(a*c-b*b)-k/16]
    matrix = S.zeros(5)
    for (i,j),v in zip(PAIRS,coefficients):
        matrix[i,j],matrix[j,i] = v,-v
    return matrix


def correction(values):
    a,b,c = values[:3]
    return S.Matrix([[-4*a+(4-2*r)*b+(r+2)/4,
                       (2*s-4)*b+4*c-(s+2)/4]])


def discriminant(coefficients):
    a,b,c,d=coefficients
    return b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d


def compute():
    euler,_,family = R.reconstruct_family()
    original=[(r-1)/2,(1-s)/2,S.Integer(1)]
    source={}
    for monomial,row in family.items():
        for i,value in row.items():
            source[i]=source.get(i,0)+S.Rational(str(value))*S.prod(original[j] for j in monomial)
    source={i:S.expand(v) for i,v in source.items() if S.expand(v)}
    transform=S.Matrix([[0,2,0,-S.Rational(1,4),0],
                        [2,0,0,0,-S.Rational(1,4)],
                        [0,0,1,0,0],
                        [1,0,0,0,S.Rational(3,8)],
                        [0,1,0,S.Rational(3,8),0]])
    omega=S.zeros(5)
    omega[0,3]=omega[1,4]=1
    omega[3,0]=omega[4,1]=-1
    assert transform.T*omega*transform==omega and transform.det()==1
    chart=S.Matrix([[A,B],[B,C],[D,E],[1,0],[0,1]])
    image=transform*chart
    denominator=S.factor(image[3:5,:].det())
    affine=image*image[3:5,:].inv()
    phi=S.Matrix([affine[0,0],affine[0,1],affine[1,1],affine[2,0],affine[2,1]])
    assert S.cancel(phi.jacobian(X).det()-denominator**-4)==0
    sections=[A*C-B*B,A*E-B*D,A,B*E-C*D,-C,B,-E,D,S.Integer(1)]
    plucker=[(0,1),(0,2),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
    pulled=[S.expand(image.extract([i,j],[0,1]).det()) for i,j in plucker]
    extracting=[A*C,A*E,A,B*E,C,B,E,D,S.Integer(1)]
    coeff=lambda f,m:S.Poly(f,*X).coeff_monomial(S.Poly(m,*X).monoms()[0])
    action=S.Matrix([[coeff(f,m)/coeff(sections[j],m) for j,m in enumerate(extracting)] for f in pulled])
    assert action*S.Matrix(sections)==S.Matrix(pulled)
    assert S.expand(pulled[0]+4*pulled[5]-4*pulled[8])==1
    action_q=[[FQ(str(v)) for v in row] for row in action.tolist()]
    choices=list(combinations(range(9),4))
    transformed={}
    for j,J in enumerate(choices):
        terms=[]
        for i,value in source.items():
            I=choices[i]
            minor=fmpq_mat([[action_q[k][l] for l in J] for k in I]).det()
            if minor:terms.append(S.Rational(str(minor))*value)
        value=S.expand(sum(terms))
        if value:transformed[j]=value
    bivector=R.V.combine(transformed,euler)
    matrix=S.zeros(5)
    for (i,j),polynomial in zip(R.P.pairs,bivector):
        if j<5:
            matrix[i,j]=S.expand(sum(value*S.prod(t**k for t,k in zip(X,m)) for m,value in polynomial.items()))
            matrix[j,i]=-matrix[i,j]
    assert [matrix[0,1],matrix[0,2],matrix[1,2]]==[-A/4,-B/2,-C/4]
    shifted=S.Matrix([A,B,C,D+correction(X)[0],E+correction(X)[1]])
    jacobian=shifted.jacobian(X)
    u=r*s
    k=r*s+4*r+4*s-32
    assert zero(jacobian*matrix*jacobian.T-canonical_tensor(shifted,u,k))
    # Check the whole simplified Jacobi identity, with arbitrary u and k.
    uu,kk=S.symbols('u k')
    normal=canonical_tensor(X,uu,kk)
    for i,j,l in combinations(range(5),3):
        expression=sum(normal[a,z]*S.diff(normal[b,c],X[z])
                       for a,b,c in [(i,j,l),(j,l,i),(l,i,j)] for z in range(5))
        assert S.expand(expression)==0
    z,w=S.symbols('z w')
    linear=correction([z*z,z*w,w*w])-correction([0,0,0])
    cubic=S.expand(z*linear[1]-w*linear[0])
    assert cubic==2*s*z*z*w+2*r*z*w*w
    delta=discriminant([0,2*s,2*r,0])
    assert delta==16*r*r*s*s
    invariant=S.cancel(u*k/delta)
    J=(8-r)*(8-s)/(r*s)
    assert S.cancel(invariant-(3-J)/32)==0
    # Universal GL2/radical-scaling covariance of the full normal tensor.
    p11,p12,p21,p22,rho=S.symbols('p11 p12 p21 p22 rho')
    p=S.Matrix([[p11,p12],[p21,p22]]);det=p.det()
    base=p*S.Matrix([[A,B],[B,C]])*p.T
    fiber=rho*S.Matrix([[D,E]])*p.T
    psi=S.Matrix([base[0,0],base[0,1],base[1,1],fiber[0],fiber[1]])
    assert zero(psi.jacobian(X)*normal*psi.jacobian(X).T-
                det*canonical_tensor(psi,rho*rho*uu/det**2,rho*rho*kk))
    # The cubic quotient kills precisely the two global linear translations.
    l0,l1,l2,m0,m1,m2=S.symbols('l0 l1 l2 m0 m1 m2')
    ell=lambda a,b,c:S.Matrix([[l0*a+l1*b+l2*c,m0*a+m1*b+m2*c]])
    pinv=p.inv();inverse_base=pinv*S.Matrix([[z*z,z*w],[z*w,w*w]])*pinv.T
    transformed_ell=rho*ell(inverse_base[0,0],inverse_base[0,1],inverse_base[1,1])*p.T
    pcubic=m0*z**3+(m1-l0)*z*z*w+(m2-l1)*z*w*w-l2*w**3
    target=rho*det*pcubic.subs(dict(zip([z,w],pinv*S.Matrix([z,w]))),simultaneous=True)
    assert S.cancel(z*transformed_ell[1]-w*transformed_ell[0]-target)==0
    # Binary discriminant covariance, checked on GL2 generators.
    ca,cb,cc,cd,t=S.symbols('ca cb cc cd t')
    generic=ca*z**3+cb*z*z*w+cc*z*w*w+cd*w**3
    for change in [S.diag(t,1),S.Matrix([[1,t],[0,1]]),S.Matrix([[0,1],[1,0]])]:
        value=S.Poly(generic.subs(dict(zip([z,w],change*S.Matrix([z,w]))),simultaneous=True),z,w)
        coefficients=[value.coeff_monomial(z**i*w**(3-i)) for i in [3,2,1,0]]
        assert S.expand(discriminant(coefficients)-change.det()**6*discriminant([ca,cb,cc,cd]))==0
    # Actual generators of the complete stabilizer, on the original fivefold.
    p0=S.diag(s,r)
    generators=[('cycle',S.Matrix([[0,1],[-1,-1]]),1),
                ('transposition',S.Matrix([[0,-1],[-1,0]]),-1)]
    actual=[]
    for name,g0,sign in generators:
        g=p0.inv()*g0*p0
        gp=g*S.Matrix([[A,B],[B,C]])*g.T
        vnew=(S.Matrix([[D,E]])+correction(X))*g.T-correction([gp[0,0],gp[0,1],gp[1,1]])
        coordinates=S.Matrix([gp[0,0],gp[0,1],gp[1,1],vnew[0],vnew[1]])
        assert zero(coordinates.jacobian(X)*matrix*coordinates.jacobian(X).T-
                    sign*matrix.subs(dict(zip(X,coordinates)),simultaneous=True))
        # Recover its linear 5 x 5 action and check the odd symplectic form.
        correction_difference=correction(X)*g.T-correction([gp[0,0],gp[0,1],gp[1,1]])
        invbase=g.inv()*S.Matrix([[A,B],[B,C]])*g.inv().T
        translation=correction_difference.subs({A:invbase[0,0],B:invbase[0,1],C:invbase[1,1]},simultaneous=True)
        constant=translation.subs({A:0,B:0,C:0})
        linear=translation-constant
        eta=S.Matrix([[S.diff(linear[0],A),S.diff(linear[1],C)]])
        assert zero(linear-eta*S.Matrix([[A,B],[B,C]]))
        five=S.zeros(5);five[2,2]=1
        for i in range(2):
            for j in range(2):
                five[i,j]=g[i,j];five[i+3,j+3]=g.inv().T[i,j]
        midleft=eta*g;midright=constant*g.inv().T
        for j in range(2):five[2,j]=S.cancel(midleft[j]);five[2,j+3]=S.cancel(midright[j])
        assert zero(five.T*omega*five-omega)
        actual.append((name,sign,five))
    cycle,transposition=actual[0][2],actual[1][2]
    assert zero(cycle**3-S.eye(5)) and zero(transposition**2-S.eye(5))
    assert zero(transposition*cycle*transposition-cycle**2)
    return {'version':'v0.26','date':'2026-12-07','field':'Q',
            'open_condition':'c*r*s != 0','full_Euler_dimension':126,
            'base_chart_transform':[[str(v) for v in row] for row in transform.tolist()],
            'linear_section_action':[[str(v) for v in row] for row in action.tolist()],
            'chart_Jacobian_determinant_equals_denominator_minus_four':True,
            'transformed_full_tensor_upper_triangle':[str(S.factor(matrix[i,j])) for i,j in PAIRS],
            'canonical_fiber_correction':[str(v) for v in correction(X)],
            'normal_tensor_full_identity':True,'normal_tensor_full_Jacobi':True,
            'binary_cubic':str(cubic),'binary_cubic_discriminant':str(delta),
            'u':str(u),'k':str(k),'H_invariant_uk_over_discriminant':str(invariant),
            'J':str(J),'invariant_equals_3_minus_J_over_32':True,
            'universal_GL2_radical_scaling_covariance':True,
            'binary_cubic_quotient_covariance':True,'discriminant_covariance':True,
            'stabilizer_generators_in_transformed_ambient_basis':[
                {'name':name,'Poisson_multiplier':sign,'matrix':[[str(S.cancel(v)) for v in row] for row in m.tolist()]}
                for name,sign,m in actual],
            'stabilizer_relations_S3':True,'full_polynomial_generator_identities':True,
            'complete_H_isomorphism_invariant_uses_intrinsic_recovery_proof':'J',
            'complete_G_isomorphism_invariants_uses_intrinsic_recovery_proof':['J','c^4'],
            'full_G_stabilizer_uses_exhaustion_proof':'mu_3',
            'full_H_stabilizer_uses_exhaustion_proof':'S_3',
            'H_scalar_projection':'sign; image {1,-1}',
            'J_minus_one_representative_r_s_c':[2,12,1],
            'excluded_c_r_s_zero_boundaries_not_classified':True}


def main():
    parser=ArgumentParser();parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full P17 model, J invariant, S3 generators; exhaustion uses manuscript proof')

if __name__=='__main__':main()
