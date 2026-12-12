#!/usr/bin/env python3
"""Check all six-parameter C18 transporter charts, including exceptional strata.

2026-12-12 / v0.62. Input is compared to the p12 affine chart in the previous
Euler-based calculation. Intrinsic recovery of the divisor and exhaustiveness
of the component group list are proved in the accompanying paper section.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

import sympy as S

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'certificates/fivefold_s_zero_moduli.json'
OUTPUT = ROOT / 'certificates/fivefold_s_zero_full.json'
x, y, z, w, q = Z = S.Matrix(S.symbols('xi eta zeta tau q'))
t, a, b, c, k, u, v, L, O, M, N, r, i, j, s = S.symbols('t a b c k u v L O M N r i j s')
pairs = list(combinations(range(5),2))
e = [S.eye(5)[:,index] for index in range(5)]


def skew(entries):
    out = S.zeros(5)
    assert len(entries) == len(pairs)
    for (row, col), value in zip(pairs,entries):
        out[row,col], out[col,row] = value, -value
    return out


def bivector(point=Z, t=t, a=a, b=b, c=c, k=k, u=u):
    x0,y0,z0,w0,q0 = point
    return skew([0,-u,-1,-u*k*y0, -t,-c,b+c*k*x0-k*(t+1)*y0,
                 0,k*((t+1)*z0-u*w0),a+c*k*z0])


def equal(lhs, rhs):
    assert lhs.shape == rhs.shape
    for f in lhs-rhs:
        assert S.cancel(f)==0, S.factor(f)


def push(point, matrix):
    J = point.jacobian(Z)
    return J*matrix*J.T


def wedge(first, second):
    return first*second.T-second*first.T


def frame(point):
    x0,y0,z0,w0,q0 = point
    return S.Matrix([[x0,y0],[0,1],[1,0],[z0,w0],[x0*w0-y0*z0,q0]])


def rank_two():
    # Central affine linear forms for the two pieces of k=b=au=0, t=cu.
    functions = S.Matrix([y-c*x,z-u*w,q-a*x])
    matrix = bivector(t=c*u,k=0,b=0)
    for special in ({a:0},{u:0}):
        equal((functions.jacobian(Z)*matrix).subs(special),S.zeros(3,5))
    p = {(m,n):wedge(e[m],e[n]) for m,n in pairs}
    sections = [p[1,2],p[0,2]+c*p[0,1],p[1,3]+u*p[2,3],p[2,4]-a*p[0,1]]
    vals = [(frame(Z).T*form*frame(Z))[0,1] for form in sections]
    equal(S.Matrix(vals),S.Matrix([-1,-functions[0],-functions[1],functions[2]]))
    image = S.Matrix.hstack(*(form*e[2] for form in sections))
    equal(image,S.Matrix.hstack(e[1],e[0],-u*e[3],-e[4]))
    # For t=0,1 and u != 0 the unique rank-one presentation.
    for val in (0,1):
        alpha = e[2]+val*e[1]/u
        for index, form in enumerate(sections):
            rem = form.subs({a:0,c:val/u})-wedge(image[:,index],alpha)
            expected = (p[1,3] if (val,index)==(0,2) else
                        -p[1,4]/u if (val,index)==(1,3) else S.zeros(5))
            equal(rem,expected)
    equal(p[1,3]*e[3],e[1])
    equal((p[1,4]-p[0,3])*e[4],e[1])
    # For u=0, test that gamma wedge B0 = 0 modulo the indicated span
    # forces gamma=0, by a scalar matrix of coefficients.
    def vec(F):
        return S.Matrix([F[m,n] for m,n in pairs])
    base = S.Matrix.hstack(*map(vec,[p[0,1],p[1,3],p[0,3]+p[1,4]]))
    quotient = S.Matrix.hstack(*base.T.nullspace()).T
    linear = S.Matrix.hstack(*[S.Matrix.vstack(*[
        quotient*vec(wedge(e[m],e[n])) for n in (0,1,4)]) for m in (0,1,3,4)])
    assert linear.rank()==4
    return {'central_linear_system':list(map(str,vals)),
            'contraction_columns':image.tolist(), 'u_zero_shear_rank':4,
            'rank_one_presentations':[0,1]}


def group_action():
    d = L*O-M*N
    g = S.Matrix([[L,i,0,M,0],[0,1,0,0,0],[0,r*s,r,0,0],
                  [N,j,0,O,0],[j*L-i*N,v,0,j*M-i*O,d]])
    omega = wedge(e[0],e[3])+wedge(e[1],e[4])
    equal(g.T*omega*g,d*omega)
    shifted = S.Matrix([x,y-s*x,z,w-s*z,q-s*(x*w-y*z)])
    linear = S.Matrix([(L*x+M*z)/r,L*y+M*w,(N*x+O*z)/r,N*y+O*w,d*q])
    translated = S.Matrix([x,y+i,z,w+j,q+j*y-i*w+v])
    target = translated.xreplace(dict(zip(Z,linear))).xreplace(dict(zip(Z,shifted)))
    equal(g*frame(Z)*S.Matrix([[1/r,-s],[0,1]]),frame(target))
    P = bivector()
    delta = skew([0,0,0,(1+k*u)*i,0,0,0,0,(t+k*u)*j,0])
    equal(push(translated,P), bivector(translated,a=a+c*j,b=b+(c+k*(t+1))*i)+delta)
    # Symmetric part and t=1 vertical derivative.
    moved = push(shifted,P)
    XY = moved.extract([0,2],[1,3])
    equal(XY+XY.T,S.Matrix([[0,t-1],[t-1,0]]))
    in_new = moved.xreplace({y:y+s*x,w:w+s*z}).subs(t,1)
    equal(in_new.extract([0,2],[4]).jacobian([x,z]),
          S.diag(0,2*k)+s*(1-u*(k+s))*S.eye(2))
    equal(push(linear,P.subs({t:1,k:0})),
          d/r*bivector(linear,1,r*(N*b+O*a),r*(L*b+M*a),r*c,0,u/r))
    diag = linear.subs({M:0,N:0})
    equal(push(diag,P), L*O/r*bivector(diag,t,r*O*a,r*L*b,r*c,r*k,u/r))
    residuals = []
    for eps,(f,h,aa,bb) in enumerate(((1,t,a,b),(t,1,-b,a))):
        n = f-u*s
        target = shifted if not eps else S.Matrix([shifted[2],shifted[3],-x,-shifted[1],shifted[4]])
        goal = n*bivector(target,(h-u*s)/n,aa/n,bb/n,(c-(1+t)*s+u*s*s)/n,k+s,u/n)
        E = (k+s)*n-(-1)**eps*k
        xx,yy,zz,ww,qq = target
        equal(push(target,P)-goal,E*skew([0,0,0,xx,0,0,yy,0,-zz,-ww]))
        residuals.append(str(E))
    return {'general_matrix_similitude_and_chart':True,'translation_checked':True,
            't_one_GL2_checked':True,'monomial_ten_bracket_residual_factors':residuals}


def components():
    # Verify complete tensor identities for representatives of nontrivial
    # components over the full indicated strata, including the fourth roots.
    outcomes = []
    def test(name, point, params):
        P = bivector(**params)
        equal(push(point,P),bivector(point,**params))
        outcomes.append(name)
    test('ku=-1, rho=-1', S.Matrix([-x,y-2*x/u,-z,w-2*z/u,q-2*(x*w-y*z)/u]),
         dict(t=1,k=-1/u))
    for n in [S.I,-S.I]:
        shift = (1-n)/u
        # L=-1, O=1, rho=-n; solve for both translation constants.
        aa,bb = b,a
        ii,jj = u*(bb-b),u*(a-aa)
        Y1,W1 = -w+shift*z,-y+shift*x
        target = S.Matrix([z/n,Y1+ii,x/n,W1+jj,
                           -q+shift*(x*w-y*z)+jj*Y1-ii*W1])
        test(f'ku=-1, cu=1, rho={-n}', target, dict(t=1,k=-1/u,c=1/u))
    for zero in (False,True):
        l,o = (-1,1) if zero else (-b/a,a/b)
        target = S.Matrix([-l*z,l*(w+2*k*z),o*x,-o*(y+2*k*x),-q-2*k*(x*w-y*z)])
        test(f'u=0, c=-2k, zero_pair={zero}',target,
             dict(t=1,k=k,c=-2*k,u=0,a=0 if zero else a,b=0 if zero else b))
    # For rho^3=1 the scalar becomes 1 and both coefficients are fixed.
    point = S.Matrix([x/r**2,y/r,z/r**2,w/r,q/r**2])
    diff = push(point,bivector(u=0,k=0,c=0))-bivector(point,u=0,k=0,c=0)
    for entry in diff:
        numerator,denominator = S.cancel(entry).as_numer_denom()
        assert S.rem(numerator,r**3-1,r)==0
        assert S.gcd(denominator,r**3-1,r)==1
    outcomes.append('t != 1, u=k=c=0, rho^3=1')
    return outcomes


def affine_closure():
    d,e0,m = S.symbols('d e m')
    def exceptional(point,d,e0,m,a,b):
        xx,yy,zz,ww,qq = point
        return skew([0,0,-1,-m*yy,1,0,b+e0*xx-d*yy,0,d*zz-m*ww,a+e0*zz])
    P = exceptional(Z,d,e0,m,a,b)
    scaled = S.Matrix([L*x/r,L*y,O*z/r,O*w,L*O*q])
    equal(push(scaled,P), L*O/r*exceptional(scaled,r*d,r**2*e0,m,r*O*a,r*L*b))
    shifted = S.Matrix([x,y+i,z,w+j,q+j*y-i*w])
    equal(push(shifted,P),exceptional(shifted,d,e0,m,a,b+d*i)+
          skew([0,0,0,(1+m)*i,0,0,0,0,(m-1)*j,0]))
    for eps in [0,1]:
        if eps:
            point = S.Matrix([z,w-s*z,-x,s*x-y,q-s*(x*w-y*z)])
            params = ((m-1)*s,s**2-e0,-m,b,-a)
            obstruction = d-(1+m)*s
        else:
            point = S.Matrix([x,y-s*x,z,w-s*z,q-s*(x*w-y*z)])
            params = (d-(1+m)*s,e0-s*d+m*s**2,m,a,b)
            obstruction = (1-m)*s
        residual = push(point,P)-(-1)**eps*exceptional(point,*params)
        assert S.cancel(residual[0,4]-obstruction*point[0])==0
        for entry in residual:
            assert S.div(S.expand(entry),obstruction,d,m,s,x,y,z,w)[1]==0
    # The two generators for the order-six component group, with ab nonzero.
    P = exceptional(Z,0,0,0,a,b)
    swap = S.Matrix([-b*z/a,-b*w/a,-a*x/b,-a*y/b,-q])
    equal(push(swap,P),exceptional(swap,0,0,0,a,b))
    assert swap.xreplace(dict(zip(Z,swap))).applyfunc(S.cancel)==Z
    return {'extended_vertex_shift_constraints':['(1-m)*s=0','d=(1+m)*s'],
            'all_ten_residuals_in_principal_ideals':True,
            'mu6_reversing_involution':list(map(str,swap))}


def compute():
    P = bivector()
    assert [str(P[m,n]) for m,n in pairs] == json.loads(INPUT.read_text())['leaf_checks']['p12_ten_brackets']
    return {'date':'2026-12-12','version':'v0.62','domain':'entire displayed family and its affine closure',
            'input_sha256':sha256(INPUT.read_bytes()).hexdigest(),
            'source_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'rank_two':rank_two(),'transporters':group_action(),
            'disconnected_representatives':components(), 'affine_closure':affine_closure()}


if __name__ == '__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write:
        OUTPUT.write_text(json.dumps(result,indent=2,default=str)+'\n')
    else:
        assert json.loads(json.dumps(result,default=str)) == json.loads(OUTPUT.read_text())
    print('PASS: full C18 transporter charts, rank-two linear system, disconnected strata')
