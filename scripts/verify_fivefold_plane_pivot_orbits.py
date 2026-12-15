#!/usr/bin/env python3
"""Compare seven shear-plane orbits. Verify charts and the marked quartic."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sympy as S
import verify_fivefold_plane_comparison as old
import verify_fivefold_plane_pivots as P
from verify_fivefold_b_geometry import base, a, b, c, d, e, chart
from verify_fivefold_jump_sextics import FRAME, w as exchange
from verify_fivefold_nonvertical_e5 import at, evaluate, orbit
from verify_fivefold_quintic_local import span

DEST = P.DEST.with_name("fivefold_plane_pivot_orbits.json")
SETTINGS = {
    (66,0,0): {8:1,23:1,66:0},
    (66,2,1): {8:1,23:-1,56:5},
    (66,2,8): {8:1,23:-5,56:9},
    (66,2,9): {32:1,56:5,61:0},
    (66,2,11): {32:1,56:1,61:0},
    (66,2,16): {30:1,56:1,61:0},
    (74,1,4): {39:-5,46:5,97:-2},
}
PAIRS = [(0,1),(0,2),(1,2),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4),(3,4)]
A,B,C,D,E,F,G,H,I,J = S.symbols("A B C D E F G H I J")
U = A,B,C,D,E,F,G,H,I,J
s,t,l,m,mu,rho = S.symbols("s t l m mu rho")
x,y,z,w,h = S.symbols("x y z w h")


def matrix(row):
    M = S.zeros(5)
    for (i,j),f in zip(PAIRS,row,strict=True):
        M[i,j] = f
    return M-M.T


def unpack(M):
    return tuple(S.expand(M[i,j]) for i,j in PAIRS)


def move(row, a, b, c, d, v=1):
    L = S.Matrix([[a*a,2*a*b,b*b,0,0],[a*c,a*d+b*c,b*d,0,0],
                  [c*c,2*c*d,d*d,0,0],[0,0,0,v*a,v*b],[0,0,0,v*c,v*d]])
    return unpack(L*matrix(row)*L.T)


def shear(row, u, v):
    L = S.eye(5)
    L[3,0] = L[4,1] = u
    L[3,1] = L[4,2] = v
    return tuple(S.cancel(f) for f in unpack(L*matrix(row)*L.T))


def test(expr):
    assert S.cancel(expr) == 0, expr


def canonical(i,Q):
    if i == 0:
        T = 1/e
        u = d/e
        v = c/e-d/e**2
        P0 = a-u**2/(8*T)
        Q0 = T
        R0 = b+12*a*T-v*u/T
        Y = u
        centre = (v-S.Rational(1,8))*u**2
    else:
        P0,Q0 = c,e
        if i == 1:
            v,u = a+d*e+8*e**3/3, d+4*e**2
        elif i == 2:
            v,u = a+d*e, d
        else:
            v,u = a+16*c*d-16*c**3/3, d-c**2/2
        R0 = b-4*c*e+e**2/2 if i != 3 else b+4*c*e
        Y = v/u
        n = 4 if i == 2 else 2
        centre = Y**n/u
    coords = S.Matrix([P0,Q0,R0/(4*Y),Y,centre])
    L = coords.jacobian(base)
    M = L*Q*L.T
    for r,j in PAIRS:
        test(M[r,j]-int((r,j) in [(0,1),(2,3)]))
    return list(map(str,coords))


def points():
    assert P.TAU_ONE == set(SETTINGS)
    graphs = P.graphs()
    for key,vals in SETTINGS.items():
        row = graphs[key]
        v = {P.X[i]:S.Integer(q) for i,q in vals.items()}
        assert set(v) == set().union(*(f.free_symbols for f in row.values()))
        yield key,old.clean(P.fpoint(row,v))


def compare():
    old_rows = old.source()
    tags = {name:old.plane(row)[1] for name,row in old_rows.items()}
    assert len(tags) == 25
    standard = S.Matrix([S.Rational(-3,4),S.Rational(-1,4),S.Rational(1,4)])
    Y = S.diag(*standard,-standard[0],-standard[1])
    unit = lambda i,j: S.SparseMatrix(5,5,{(i,j):1})
    X = unit(3,1)+unit(4,0)
    N = unit(2,4)
    assert Y*X-X*Y == X and N*X-X*N == unit(2,0)
    assert FRAME.inv()*X*FRAME == -unit(0,4)-unit(1,3)
    covered = {(66,2,11):"J12", (66,2,16):"J7", (74,1,4):"J10"}
    results = []
    for i,(key,p) in enumerate(points()):
        Y0,tag = old.plane(p)
        n = key[0]
        assert Y0 == (tuple(standard) if n == 66 else tuple(2*f for f in standard[:2])+(
            S.Rational(3,2),))
        matches = sorted(name for name,t0 in tags.items() if t0 == tag)
        assert matches == (["J12","J7"] if n == 66 else ["J10"])
        tangent = orbit(at(p))
        profile = [len(span(tangent)),len(span(evaluate(tangent)))]
        assert profile == [14,10 if n == 66 else 9]
        info = dict(key=key,point=P.encode(p),profile=profile,compatible=matches)
        if key in covered:
            name = covered[key]
            r = old_rows[name]
            if name == "J10":
                r = {j:-5*f for j,f in old.A.pullback(5,exchange(0),r).items()}
            assert r == p
            info["identified"] = name
        else:
            v = S.SparseMatrix(126,1,{(i,0):f for i,f in p.items()})
            assert not any(old.A.lie_action(5,X)*v)
            weights = sorted(set(P.W[j] for j in p))
            assert (1,1,0) in weights and len(weights) == 3
            abc = S.symbols("a b r")
            ratios = [S.prod(t**k for t,k in zip(abc,wt))/(abc[0]*abc[1]) for wt in weights]
            b0 = abc[1]
            for eps in ([1,-1] if i==3 else [1]):
                assert all(S.cancel(f.subs({abc[0]:eps*b0**3,abc[2]:eps/b0})-1)==0
                           for f in ratios)
                T = S.diag(eps*b0**3,b0,eps/b0,eps/b0**3,1/b0)
                assert FRAME.inv()*T*FRAME == S.diag(eps/b0**3,1/b0,eps/b0,eps*b0**3,b0)
                assert all(not S.cancel(f) for f in T*X*T.inv()-X/(eps*b0**4))
            Q = chart(old.A.pullback(5,FRAME,p))
            expected = [
                (-12*a-c*d,d-c*e,4*c+e,-d*e,-e**2,16*d,12*e,0,0,0),
                (-12*a,d,e-4*c,0,0,8*d,4*e,-8*e,1,0),
                (-20*a,d,e-4*c,0,0,16*d,4*e,0,1,0),
                (-12*a,0,4*c,0,-16*d,8*d,-4*e,0,1,c),
            ]
            assert Q == matrix(expected[i])
            info.update(weights=weights,chart=list(map(str,expected[i])),
                        coordinates=canonical(i,Q))
        results.append(info)
    return dict(earlier={k:list(map(str,v)) for k,v in tags.items()},orbits=results)



def mark(row):
    a,b,c,d,e,f,g,h,i,j = row
    return S.expand(a*a*j+a*d*(h-g)+a*e*f-b*d*f+c*d*d)


def recover():
    # First remove D,E by the shear. The mark is its remaining J times A^2.
    V = shear(U,(B*D-A*E)/A**2,-D/A)
    assert V[3:5] == (0,0)
    test(V[-1]*A**2-mark(U))
    test(mark(shear(U,s,t))-mark(U))
    test(mark(move(U,1,0,t,1))-mark(U))
    test(mark(move(U,l,0,0,m,rho))-l**7*m**3*rho**2*mark(U))
    P = mark(move(U,1,s,0,1))
    assert S.degree(P,s) == 4
    test(P.subs(s,0)-mark(U))
    test(P.coeff(s,4)+mark(move(U,0,1,1,0)))
    # Chart 4. Pfaffian covector, orthogonal complement, shear, final scales.
    V0 = move(U,1,s,t,1+s*t)
    a,b,c,d,e,f,g,h,i,j = V0
    test(a*h-b*f+c*d-((A*H-B*F+C*D)-s*(-A*I+B*G-C*E)))
    test(b-(B+2*s*C+2*t*(A+s*B+s**2*C)))
    V4 = shear((A,0,C,D,E,F,G,-C*D/A,I,J),E/A+2*F/A,-D/A)
    for idx in (1,3,7):
        assert V4[idx] == 0
    test(V4[4]+2*V4[5])
    r4 = m*S.sqrt(C/(4*J))
    m4 = 1/(r4*m**3*I)
    test(m4*r4*m**3*I-1)
    test(4*m4*r4**2*l*m*J-m4*l*m**3*C)
    # Charts 2,3. Rotate the other row and fix two scales.
    L = move((A,B,C,0,0,F,G,H,I,0),1,0,t,1)
    assert L[3:6] == (0,0,F)
    test(L[6]-G-t*F)
    test(L[7]-H-2*t*F)
    test(L[8]-I-t*(2*G+H)-2*t*t*F)
    for n,k in [(8,2),(16,0)]:
        test((L[7]+k*L[6]).subs(t,-(H+k*G)/((2+k)*F)))
        r = n*m*B/F
        u = 1/(r*m**3*I)
        test(u*r*l**2*m*F-n*u*l**2*m**2*B)
        test(u*r*m**3*I-1)
    # Chart 1. Exchange the two rows after moving the other row.
    V1 = move(L,0,1,1,0)
    d,e,f,g = V1[3:7]
    poly = S.expand(4*d*g-3*e*f)
    test(poly-(2*F**2*t**2+F*(H+2*G)*t+4*F*I-3*H*G))
    disc = (H+2*G)**2-32*F*I+24*H*G
    test(S.discriminant(poly,t)-F**2*disc)
    T = -144*E/G**2
    u = T*(3*F-12*E)/(m**4*(48*B+T*C*G))
    r = T/(u*m**3)
    v = tuple(u*z for z in move((A,B,C,D,E,F,G,0,0,0),l,0,0,m,r))
    test(144*v[4]+v[6]**2)
    test(48*v[1]-3*v[5]+v[2]*v[6]+12*v[4])
    test(4*v[3]*v[6]-3*v[4]*v[5]-u**2*r**2*l**4*m**2*(4*D*G-3*E*F))
    return dict(mark=str(P),second_row=str(poly),discriminant=str(disc))


def branches():
    q = (0,1,0,x,0,y,z,0,w,h)
    L = move(q,1,s,0,1)
    a0,b0,c0,d0,e0 = L[:5]
    R = shear(L,(b0*d0-a0*e0)/a0**2,-d0/a0)
    V = y+2*s*z+s**2*w
    N = h-2*s*z**2-s**2*w*z
    p = mark(L)
    test(p-s**2*N+(x+2*s*y)*V)
    for f,g in zip(R[5:9],[y+s*z+s*R[7],z+s*w,s*w-(x+2*s*y)/s**2,w]):
        test(f-g)
    star = {x:0,y:0,z:0,w:0,h:1}
    fixed = {x:0,y:1,z:1,w:0,h:0}
    assert p.subs(star) == s**2
    test(p.subs(fixed)+2*s*(s+1)**2)
    u = s*w-N/V
    r = y+s*z+s*u
    g = z+s*w
    disc = (u+2*g)**2+24*u*g-32*w*r
    for pt,s0,bound in [(fixed,0,4),(fixed,-1,64),({**fixed,y:-1,z:-1},0,4)]:
        assert S.cancel(disc).subs(pt).subs(s,s0) == bound
    assert S.cancel(disc/u**2).subs(star).subs(s,0) == 1
    assert tuple(-f for f in move(q,0,1,1,0)) == (0,1,0,-w,0,-z,-y,0,-x,h)

    def branch_counts(pt):
        f = S.Poly(p.subs(pt),s)
        # The preceding unit calculations give two lifts at every root.
        n = f.sqf_part().degree()+int(f.degree()<4)
        return [2*n,n,n,1]

    assert branch_counts(star) == [4,2,2,1]
    assert branch_counts(fixed) == [6,3,3,1]
    return dict(normalized=str(p),qstar=branch_counts(star),Q000=branch_counts(fixed))


def main():
    parser = ArgumentParser()
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--certificate",type=Path,default=DEST)
    args = parser.parse_args()
    data = dict(comparison=compare(),recovery=recover(),branches=branches())
    text = json.dumps(data,indent=2,sort_keys=True)+"\n"
    if args.write:
        args.certificate.write_text(text)
    assert args.certificate.read_text() == text
    print("Verified seven orbits, four new components and their evaluation equations.")


if __name__ == "__main__":
    main()
