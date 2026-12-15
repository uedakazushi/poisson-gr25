#!/usr/bin/env python3
"""Two rank-two surfaces on lines 8 and 9, including the pure rulings.

Use global matrix fields after a symplectic chart change. The group
calculation is on the full chart, not only at a general evaluation point.
"""

from argparse import ArgumentParser
from itertools import combinations
import json
import sympy as S

from verify_fivefold_b_geometry import chart, check, wedge, base, a, b, c, d, e
from verify_fivefold_b_orbits import ROOTS
import verify_fivefold_projective_lines as C

CERTIFICATE = C.DEST.with_name("fivefold_mixed_geometry.json")
u, v, r, s = S.symbols("u v r s")
w = u+v
SOURCE = {
    8: {12:(v-u)*r, 20:-u*s, 33:v*s, 40:2*v*r, 60:u*s,
        63:-w*s/2, 65:u*s, 71:(3*u+v)*r, 96:v*s},
    9: {12:-u*r/2, 34:-u*s/2, 40:-(u+v)*r, 54:v*s, 64:-u*s/2,
        71:(u-v)*r, 97:u*s, 102:v*s},
}
LAM = {8: (w, 4*u), 9: (u, u/2-v)}
DIAG = {8: (3*w/2, w/2, 4*u-3*w/2), 9: (-v, u/2, 3*u/2)}
N = {8: r*ROOTS[2]+s*ROOTS[11]/2, 9: r*ROOTS[2]-s*ROOTS[4]}


def diagonal(A, B, D):
    return S.diag(A, B, D, -A, -B)


def project(A):
    phi = S.Matrix([[a,b], [b,c], [d,e], [1,0], [0,1]])
    f = A*phi
    y = f[:3, :] - phi[:3, :]*f[3:, :]
    assert S.expand(y[0, 1]-y[1, 0]) == 0
    return S.Matrix([y[0, 0], y[0, 1], y[1, 1], y[2, 0], y[2, 1]])


def surface(j):
    k = j-8
    original = SOURCE[j]
    cols = S.Matrix(list(original.values()))
    rank = S.Matrix.hstack(*[cols.diff(i).diff(l)
                             for i in (u,v) for l in (r,s)]).rank()
    assert rank == 4
    rels = C.split(j, C.IDEALS[str(j)][k])[0]
    assert all(S.expand(f.subs({x:original.get(i, 0) for i,x in enumerate(C.x)})) == 0
               for f in rels)
    Q = chart(original)
    L, M = LAM[j]
    T = diagonal(*DIAG[j])
    check(T*N[j]-N[j]*T-L*N[j])
    assert (N[j]**4).is_zero_matrix
    assert S.Matrix([L,M]).jacobian([u,v]).det()
    result = wedge(project(N[j]), project(T))
    delta = a*c-b*b
    transformed = (-c/delta, b/delta, -a/delta,
                   (c*d-b*e)/delta, (a*e-b*d)/delta)
    J = S.Matrix(transformed).jacobian(base)
    check(J*Q*J.T - result.subs(dict(zip(base, transformed)), simultaneous=True))
    return result, dict(N=str(N[j]), T=str(T), L=str(L), M=str(M), rank=rank)


def birational(j, pi, nonzero_r):
    L, M = LAM[j]
    if nonzero_r:
        t = c/r
    else:
        pi = pi.subs(r, 0)
        t = 2*d/(s*e) if j == 8 else -e/(s*c)
    if j == 8:
        a1 = a-s*b*t+s*s*c*t**2/4
        b1 = b-s*c*t/2
        if nonzero_r:
            a1 -= s*s*r*t**3/12
            b1 += s*r*t**2/4
            d1 = d-s*e*t/2
            x, y = d1/e, d1
        else:
            x, y = c, c*e
        z = [t, x, y, a1/x**3, b1/x**2]
    else:
        d1 = d+s*b*t
        x, y = (d1/b, b) if nonzero_r else (c, b)
        last = (e+s*c*t-s*r*t**2/2)/x**2 if nonzero_r else d1/(x*y)
        z = [t, x, y, a*x/y**2, last]
    target = S.zeros(5)
    target[0, 1], target[0, 2] = L*x, M*y
    jac = S.Matrix(z).jacobian(base)
    check(jac*pi*jac.T - target + target.T)
    # A rational inverse, including r=0 and s=0 individually.
    A, B, D, F, G = S.symbols("A B D F G")
    if j == 8:
        cc, ee = (r*A, D/B) if nonzero_r else (B, D/B)
        bb = G*B**2+s*cc*A/2-(s*r*A**2/4 if nonzero_r else 0)
        aa = F*B**3+s*bb*A-s*s*cc*A**2/4+(s*s*r*A**3/12 if nonzero_r else 0)
        dd = (D if nonzero_r else 0)+s*ee*A/2
    else:
        aa, bb = F*D**2/B, D
        cc = r*A if nonzero_r else B
        dd = (B*D if nonzero_r else G*B*D)-s*D*A
        ee = G*B**2-s*cc*A+s*r*A**2/2 if nonzero_r else -s*cc*A
    back = S.Matrix([aa,bb,cc,dd,ee])
    check(back.subs(dict(zip([A,B,D,F,G], z)), simultaneous=True)-S.Matrix(base))
    return list(map(str, z))


def gcd(fs):
    fs = [p for p in fs if p]
    return S.Poly(S.gcd_list(fs), u, v, domain=S.QQ).monic().as_expr() if fs else S.Integer(0)


def generators(pi, j, par):
    Q = pi.subs({r:par[0], s:par[1]})
    eqs = {}
    for k, psi in enumerate(map(project, ROOTS)):
        J = psi.jacobian(base)
        out = sum((Q.diff(z)*w for z,w in zip(base, psi)), S.zeros(5))-J*Q-Q*J.T
        for i,l in combinations(range(5), 2):
            for mon,y in S.Poly(out[i,l], base).terms():
                if y:
                    assert not S.Poly(Q[i,l], base).coeff_monomial(mon)
                    eqs.setdefault((i,l,mon), {})[k] = y
    A = S.Matrix([[row.get(i,0) for i in range(12)] for row in eqs.values()])
    fac = {k:gcd(A[:,k]) for k in range(12)}
    fac = {k:y for k,y in fac.items() if y != 1}
    vals = {
        (8,(1,0)): {0:w, 1:w, 2:0, 3:u-3*v, 5:u, 6:u-v/3, 7:w, 8:w},
        (8,(0,1)): {0:w, 4:u-v, 5:u, 10:w, 11:0},
        (9,(1,0)): {0:v, 1:u-2*v, 2:0, 3:u+2*v/3, 5:u-2*v/3, 6:u, 7:v, 8:u+2*v},
        (9,(0,1)): {0:v, 3:u+2*v/3, 4:0, 5:u-2*v/3, 6:u, 7:v, 9:u-2*v, 10:u, 11:u+2*v},
        (9,(1,1)): {0:v, 3:u+2*v/3, 5:u-2*v/3, 6:u, 7:v},
    }
    assert fac == vals[j,par]
    overlap = set(tuple(row) for row in eqs.values() if len(row)>1)
    if par == (1,1):
        assert overlap == {(2,4)} and A[:,2] == A[:,4]
    else:
        assert not overlap
    return {str(k):str(y) for k,y in fac.items()}


def reflections():
    # Symplectic representatives of a -> a^{-1} and
    # (a,b) -> (b^{-1},a^{-1}) on the diagonal torus.
    flip = S.eye(5)
    flip[0,0] = flip[3,3] = 0
    flip[0,3], flip[3,0] = 1, -1
    swap = S.eye(5)[:, [4,3,2,1,0]]*S.diag(1,-1,1,-1,1)
    form = ROOTS[0]+ROOTS[2]-ROOTS[7]-ROOTS[10]
    for A in (flip,swap):
        assert A.T*form*A == form
    assert swap*ROOTS[11] == ROOTS[11]*swap
    assert flip*ROOTS[2] == ROOTS[2]*flip
    assert flip*ROOTS[4] == ROOTS[4]*flip
    A, B, D = S.symbols("A B D")
    Z = diagonal(A,B,D)
    for i in (2,4,11):
        q = wedge(project(ROOTS[i]), project(Z))
        coeff = [p for j,k in combinations(range(5),2)
                 for p in S.Poly(q[j,k], base).coeffs()]
        assert S.Matrix(coeff).jacobian([A,B,D]).rank() == 3
    assert flip*Z == diagonal(-A,B,D)*flip
    assert swap*Z == diagonal(-B,-A,D)*swap
    return dict(flip=str(flip), swap=str(swap))


def compute():
    data = dict(reflections=reflections())
    for j in (8,9):
        pi, out = surface(j)
        out["coordinates"] = [birational(j,pi,w) for w in (True,False)]
        for par in [(1,0),(0,1)] + ([(1,1)] if j==9 else []):
            out[str(par)] = generators(pi,j,par)
        data[str(j)] = out
    return data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: two rank-two surfaces, their orbit generators and birational coordinates")
