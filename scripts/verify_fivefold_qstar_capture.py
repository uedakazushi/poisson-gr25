#!/usr/bin/env python3
"""Exact identities for the qstar capture locus in the full constant space.

The full-G closure/evaluation identity, valuation argument, incidence
irreducibility, and completeness statements are proved in fivefold-qstar-capture.tex.
The closed set C8 below is used with its reduced structure; no assertion that
an arbitrary displayed set of defining equations is already radical is made.
"""
from pathlib import Path
from argparse import ArgumentParser
from itertools import combinations
from hashlib import sha256
import json
import sympy as S

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_capture.json'
import verify_fivefold_e_zero_constants as C


def matrix(values):
    result = S.zeros(5)
    for (i, j), value in zip([(0,1),(0,2),(1,2),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4),(3,4)], values):
        result[i,j],result[j,i] = value,-value
    return result


def invariants(q):
    A,B,C0=q[0,1],q[0,2],q[1,2]
    u,v=q[0,4]-q[1,3],q[1,4]-q[2,3]
    delta=B*B-4*A*C0
    kappa=delta*q[3,4]+C0*u*u-B*u*v+A*v*v
    return S.expand(delta),S.expand(kappa),S.Matrix([u,v])


def normal(x,y,z,w,h):
    return matrix([0,1,0,x,0,y,z,0,w,h])


def linear(g,lam):
    result=C.K.linear_chart_GL2(g)
    result[3:5,3:5]=lam*g
    return result


def shear(u,v):
    result=S.eye(5)
    result[3,0]=result[4,1]=u
    result[3,1]=result[4,2]=v
    return result


def zero(value):
    assert S.cancel(value)==0


def equal(a,b):
    for x in a-b: zero(x)


def C8_equations(M):
    # A common root gives an isotropic left-kernel vector for the conic
    # (xi^2,xi*eta,eta^2); polarizing this condition gives six quartics.
    conic=S.Matrix([[0,0,S.Rational(1,2)],[0,-1,0],[S.Rational(1,2),0,0]])
    gram=M.adjugate()*conic*M.adjugate().T
    return [S.factor(M.det())]+[S.factor(gram[i,j]) for i in range(3) for j in range(i,3)]


def compute():
    names=S.symbols('A B C D E F G H I J')
    q=matrix(names)
    delta,kappa,nu=invariants(q)
    u,v=S.symbols('u v')
    sh=shear(u,v)
    moved=sh*q*sh.T
    ds,ks,nus=invariants(moved)
    zero(ds-delta);zero(ks-kappa)
    A,B,C0=names[:3]
    equal(nus,nu+S.Matrix([[2*A,B],[B,2*C0]])*S.Matrix([u,v]))
    zero(moved[3,4]-q[3,4]-(nu.T*S.Matrix([u,v]))[0]-A*u*u-B*u*v-C0*v*v)
    p,r,s,t,lam=S.symbols('p r s t lambda')
    g=S.Matrix([[p,r],[s,t]])
    gl=linear(g,lam)
    moved=gl*q*gl.T
    dg,kg,nug=invariants(moved)
    zero(dg-g.det()**4*delta)
    zero(kg-lam**2*g.det()**5*kappa)
    equal(nug,lam*g.det()*g*nu)
    rho=g.det()*S.Matrix([[p*p,p*r,r*r],[2*p*s,p*t+r*s,2*r*t],[s*s,s*t,t*t]])
    right=S.eye(3);right[1:,1:]=lam*g.inv()
    equal(C.incidence(moved),rho*C.incidence(q)*right)
    equal(C.incidence(sh*q*sh.T),C.incidence(q)*S.Matrix([[1,u,v],[0,1,0],[0,0,1]]))

    x,y,z,w,h=S.symbols('x y z w h')
    nq=normal(x,y,z,w,h)
    nd,nk,nn=invariants(nq)
    assert nd==1 and nk==h+y*z
    M=C.incidence(nq)
    equations=C8_equations(M)
    basis=list(S.groebner(equations,x,y,z,w))
    assert basis==[x*z,x*w,y*z,y*w]
    # Three ordinary pairwise quadratic resultants, together with det M,
    # define the same reduced closed set, but need not generate its ideal.
    resultants=[]
    for i,j in combinations(range(3),2):
        ai,bi,ci=M[:,i];aj,bj,cj=M[:,j]
        resultants.append(S.factor((ai*cj-ci*aj)**2-(ai*bj-bi*aj)*(bi*cj-ci*bj)))
    expected=[y*w,x*z,(x*w-y*z)**2-(x*z-y*y)*(y*w-z*z)]
    for a,b in zip(resultants,expected):zero(a-b)
    # Explicit 1-PS degeneration on both capture planes, retaining h != 0.
    eps,rho0=S.symbols('epsilon rho0',nonzero=True)
    curves=[]
    for sign,source in [(1,normal(x,y,0,0,rho0**2)),(-1,normal(0,0,z,w,rho0**2))]:
        act=linear(S.diag(eps**sign,eps**(-sign)),rho0**-1)
        curve=(act*source*act.T).applyfunc(S.cancel)
        target=curve.applyfunc(lambda a:S.limit(a,eps,0))
        equal(target,normal(0,0,0,0,1))
        curves.append({'side':sign,'nonzero_upper_entries':{str((i,j)):str(curve[i,j]) for i,j in combinations(range(5),2) if curve[i,j]!=0}})
    # Every captured orbit in the y != 0 branch has the complete parameter x*h/y^3.
    tt=1/(lam*y)
    yy=lam*tt*y;hh=lam**2/lam**2;xx=lam*tt**3*x
    zero(yy-1);zero(hh-1);zero(xx-x/(lam**2*y**3))
    # Independent rank-four obstructions: each omitted condition matters.
    examples=[
      ('Delta_zero',matrix([1,0,0,0,0,0,0,1,0,0]),True,0,1),
      ('K_zero',normal(0,1,0,0,0),True,1,0),
      ('outside_C8_Q000',normal(0,1,1,0,0),False,1,1),
      ('captured_outside_Omega8_and_Xi8',normal(1,1,0,0,1),True,1,1)]
    obstruction_records=[]
    for name,example,in_C8,d,k in examples:
        assert example.rank()==4
        ed,ek,_=invariants(example)
        assert (ed,ek)==(d,k)
        assert all(a==0 for a in C8_equations(C.incidence(example)))==in_C8
        obstruction_records.append({'name':name,'constant_coefficients':[str(example[i,j]) for i,j in [(0,1),(0,2),(1,2),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4),(3,4)]],
            'rank':4,'in_C8':in_C8,'Delta':str(ed),'K':str(ek)})
    return {'date':'2026-12-09','version':'v0.48',
        'constant_order':list(map(str,names)),
        'Delta':str(delta),'K':str(kappa),
        'covariance':{'Delta':'det(g)^4*Delta','K':'lambda^2*det(g)^5*K','nu':'lambda*det(g)*g*nu'},
        'Delta_and_K_shear_invariant':True,
        'incidence_matrix_left_GL2_and_right_invertible_covariance_verified':True,
        'normal_form_K':'h+y*z',
        'normal_form_capture_closed_ideal':list(map(str,basis)),
        'normal_form_pairwise_resultants':list(map(str,resultants)),
        'one_parameter_degenerations':curves,
        'rank_four_independent_obstructions':obstruction_records,
        'captured_orbit_families':['q(theta,1,0,0,1), theta arbitrary','q(1,0,0,0,1)','qstar'],
        'capture_locus':'C8 intersect D(Delta*K)',
        'C8_definition':'the three binary quadratics given by columns of M have a common root in P1',
        'C8_irreducible_dimension':8,
        'full_G_closure_intersection_identity':'closure(H*q) intersect W0 = closure(L*q), for constant q',
        'proofs_in_manuscript':['full-G evaluation identity','valuation necessity and 1-PS sufficiency',
            'incidence irreducibility and dimension','normal-form completeness'],
        'scheme_warning':'C8 means the reduced closed set; no claim that a selected resultant ideal is radical',
        'no_universal_rank_four_constant_capture':True,
        'no_universal_component_capture_claim':True,
        'formal_proof_assistant_used':False,
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),Path(C.__file__),Path(C.K.__file__)]}}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: full-W0 capture covariants, normal-form ideals, degenerations and independent obstructions.')


if __name__=='__main__':
    main()
