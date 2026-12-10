#!/usr/bin/env python3
"""Complete rational invariants of the distinct-root Ga Artin algebra locus.

2026-12-10 / v0.59. Uses the certified relative relation matrix. All sample
computations are over Q; reduction modulo1009 is an extra inequality witness.
The intrinsic filtration and completeness are proved in the manuscript.
This verifier does not assert isomorphism classification of full Poisson
completed local rings, or full Poisson model validity at a=3.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_ga_artin_variation as V

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_ga_artin_invariants.json'
a,x,y,z=V.a,V.x,V.y,V.z


def binary_invariants(F,p,q):
    """Return root-free trace invariants in the separable cubic algebra."""
    F,p,q=map(S.expand,(F,p,q))
    assert S.Poly(F,x,y).total_degree()==3
    assert all(i+j==3 for f in (F,p,q) for (i,j),c in S.Poly(f,x,y).terms() if c)
    T=S.expand(y*p-x*q)
    H=S.expand(S.det(S.hessian(F,(x,y))))
    f=S.Poly(F.subs(y,1),x,domain=S.QQ)
    assert f.degree()==3
    h=S.Poly(H.subs(y,1),x,domain=S.QQ)
    tt=S.Poly(T.subs(y,1),x,domain=S.QQ)
    disc=f.discriminant();assert disc
    inv=S.invert(h*h,f)
    assert S.rem(inv*h*h,f)==S.Poly(1,x,domain=S.QQ)
    rho=S.rem(tt*inv,f)
    columns=[]
    for degree in range(3):
        image=S.rem(rho*S.Poly(x**degree,x,domain=S.QQ),f)
        columns.append(S.Matrix([image.nth(i) for i in range(3)]))
    M=S.Matrix.hstack(*columns)
    s1=S.trace(M);assert s1
    s2=S.cancel((s1*s1-S.trace(M*M))/2)
    s3=M.det()
    I,J=S.cancel(s2/s1**2),S.cancel(s3/s1**3)
    u=S.Symbol('u')
    assert S.expand(M.charpoly(u).as_expr()-(u**3-s1*u*u+s2*u-s3))==0
    return {'F':F,'p':p,'q':q,'T':T,'H':H,'discriminant':disc,
            'rho':rho.as_expr(),'multiplication_matrix':M,
            's1':s1,'s2':s2,'s3':s3,'I':I,'J':J}


def transform(F,p,q,g,lam,mu,r):
    """New generators (X,Y)=g(x,y), Z=lam*z+r; then rename X,Y to x,y."""
    X,Y=g*S.Matrix([x,y]);inverse=g.inv()*S.Matrix([x,y])
    sub={x:inverse[0],y:inverse[1]}
    ff=S.expand(mu*F.subs(sub,simultaneous=True))
    pp=S.expand((lam*(g[0,0]*p+g[0,1]*q)+X*r).subs(sub,simultaneous=True))
    qq=S.expand((lam*(g[1,0]*p+g[1,1]*q)+Y*r).subs(sub,simultaneous=True))
    assert S.expand(y*pp-x*qq-lam*g.det()*(y*p-x*q).subs(sub,simultaneous=True))==0
    return ff,pp,qq


def quotient_map_check(F):
    """Check the cubic-pair to quartic quotient and its quadratic kernel."""
    f=S.Poly(F,x,y)
    c=f.coeff_monomial(x**3);assert c
    F=S.expand(F/c)
    cubic=[x*x*y,x*y*y,y**3]
    quartic=[x*x*y*y,x*y**3,y**4]
    gb=S.groebner([F],x,y)
    def vector(poly):
        rem=S.Poly(gb.reduce(S.expand(poly))[1],x,y)
        return S.Matrix([rem.coeff_monomial(m) for m in quartic])
    mapping=S.Matrix.hstack(*[vector(y*m) for m in cubic],
                            *[vector(-x*m) for m in cubic])
    assert mapping.rank()==3
    shifts=[]
    for r in (x*x,x*y,y*y):
        pair=[]
        for t in (x*r,y*r):
            rem=S.Poly(gb.reduce(S.expand(t))[1],x,y)
            pair.extend(rem.coeff_monomial(m) for m in cubic)
        shifts.append(S.Matrix(pair))
    kernel=S.Matrix.hstack(*shifts)
    assert kernel.rank()==3 and mapping*kernel==S.zeros(3)
    return {'quotient_map_shape':[3,6],'rank':3,'quadratic_shift_rank':3,
            'composite_zero':True}


def mod(value,prime=1009):
    value=S.Rational(value);assert value.q%prime
    return int(value.p%prime)*pow(int(value.q%prime),-1,prime)%prime


def compute():
    raw=V.INPUT.read_bytes();data=json.loads(raw)
    matrix=[[S.sympify(c,locals={'a':a}) for c in row]
            for row in data['relative_elimination']['weight_three_relation_matrix']]
    reports=[]
    for value in (2,3):
        M=S.Matrix([[V.specialize(c,S.Integer(value)) for c in row] for row in matrix])
        assert M[:,:3]==S.eye(3)
        R=M*S.Matrix(V.MONOMIALS)
        F,p,q=R[2],S.expand(x*z-R[0]),S.expand(y*z-R[1])
        result=binary_invariants(F,p,q)
        invariants=(result['I'],result['J'])
        transforms=[]
        for g in (S.Matrix([[1,2],[1,3]]),S.Matrix([[0,1],[1,0]]),S.diag(2,1)):
            ff,pp,qq=transform(F,p,q,g,S.Integer(7),S.Integer(5),x*x+2*x*y-3*y*y)
            moved=binary_invariants(ff,pp,qq)
            assert (moved['I'],moved['J'])==invariants
            transforms.append({'GL2':[[str(c) for c in row] for row in g.tolist()],
                               'z_scale':'7','F_scale':'5','z_quadratic_shift':'x^2+2*x*y-3*y^2',
                               'both_invariants_preserved':True})
        # Adding either multiple of F has no effect on the quartic class.
        adjusted=binary_invariants(F,p+2*F,q-3*F)
        assert (adjusted['I'],adjusted['J'])==invariants
        record={'parameter':value,'all_relation_denominators_nonzero':True,
                'F_coefficients_x3_x2y_xy2_y3':[str(S.Poly(F,x,y).coeff_monomial(m)) for m in (x**3,x*x*y,x*y*y,y**3)],
                'discriminant':str(result['discriminant']),
                'rho_in_cubic_algebra':str(result['rho']),
                'rho_multiplication_matrix':[[str(c) for c in row] for row in result['multiplication_matrix'].tolist()],
                'trace_s1':str(result['s1']),'I':str(invariants[0]),'J':str(invariants[1]),
                'prime':1009,'I_J_mod_prime':[mod(v) for v in invariants],
                'quotient_map':quotient_map_check(F),'coordinate_transform_checks':transforms,
                'adding_F_multiples_preserves_invariants':True}
        reports.append(record)
    assert reports[0]['I_J_mod_prime']==[397,317]
    assert reports[1]['I_J_mod_prime']==[489,455]
    assert reports[0]['I']!=reports[1]['I']
    return {'date':'2026-12-10','version':'v0.59','scope':'Artin fibers on distinct-cubic-root and nonzero-trace open',
            'input_certificate':str(V.INPUT.relative_to(ROOT)),'input_sha256':sha256(raw).hexdigest(),
            'input_producer':'scripts/verify_fivefold_qstar_negative_local.py',
            'samples':reports,'A2_not_isomorphic_to_A3':True,
            'complete_isomorphism_criterion':'I(a)=I(b) and J(a)=J(b), where all relation denominators, disc(F), trace(rho) are nonzero',
            'manuscript_proofs':['intrinsic multiplicative weight filtration','complete quartic quotient',
                                 'unordered projective triple classification','elementary symmetric invariant completeness'],
            'new_full_Poisson_open_membership_at_a3_claimed':False,
            'full_completed_Poisson_ring_classification_claimed':False,
            'formal_proof_assistant_used':False}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert json.loads(CERTIFICATE.read_text())==result
    print('Ga Artin invariant certificate: PASS; two complete invariants on the specified open.')


if __name__=='__main__':main()
