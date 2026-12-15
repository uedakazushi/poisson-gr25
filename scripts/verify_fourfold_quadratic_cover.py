#!/usr/bin/env python3
"""Reduced covering of the fourfold locus of chart degree two.

Only Python's standard library. All Jacobi equations come from the Euler map.
The pure problem uses exact row reductions through degree three only.
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as pairs
from math import gcd, lcm
from pathlib import Path
import json

from verify_fourfold_component_slices import (
    CHOICES, POINTS, Space, exterior, lie, linear, pack, plus, schouten, sign, unit, unpack,
)
from verify_fourfold_gaussian_lifts import B, V, W, Poly, X, J, bracket

HERE = Path(__file__).resolve().parent
OUTPUT = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "fourfold_quadratic_cover.json"
KAPPA = [5,14,29]
Y = [j for j in W[2] if j not in KAPPA]
co = Space(B)
Act = [[co.coordinates(lie(v,unpack(b))) for b in B] for v in V]


def scaled(x, c):
    return plus({}, x, c)


def jac(coords):
    """Equations of [sum p_i Theta_i, sum p_i Theta_i]."""
    rows = defaultdict(Poly)
    for i,j in pairs(coords,2):
        term = coords[i]*coords[j]*(1 if i==j else 2)
        for t,c in bracket(i,j).items():
            plus(rows[t], term, c)
    return list(rows.values())


def same(rows, goals):
    s = Space(rows)
    assert len(s) == len(Space(goals)) and all(not s.reduce(p)[0] for p in goals)
    return len(s)


def primitive(v):
    d = gcd(*v.values())
    return {m:a//d for m,a in v.items()} if d>1 else v


class IntegerSpan:
    """Fraction-free elimination, monomials involving u come last."""
    def __init__(self, rows):
        self.pivots = {}
        for v in rows:
            z = self.reduce(v)
            if z:
                self.pivots[min(z)] = primitive(z)

    def reduce(self, x):
        v = x.copy()
        while v and (k:=min(v)) in self.pivots:
            w = self.pivots[k]
            a,b = v[k],w[k]
            d = gcd(a,b)
            v = primitive(plus(scaled(v,b//d),w,-a//d))
        return v

    def basis(self):
        out = {}
        for k in sorted(self.pivots,reverse=True):
            v = self.pivots[k]
            for j,w in out.items():
                if j in v:
                    v = primitive(plus(scaled(v,w[j]), w,-v[j]))
            out[k] = v
        return list(out.values())


def cube(rows, variables):
    return IntegerSpan({tuple(sorted(m+(i,),reverse=True)):c for m,c in p.items()}
                       for p in sorted(rows,key=len) for i in variables)


def pure(k=None):
    # 99 is the extra coordinate u. Sort each monomial with u first.
    letters = {j:X[j] for j in Y}
    if k is not None:
        letters[k] = Poly(unit((99,)))
    rows = jac(letters)
    return IntegerSpan({tuple(reversed(m)):c for m,c in p.items()} for p in rows).basis()


def nonzero(k):
    rows = pure(k)
    log = []
    assert len(rows)==40
    for i in range(2):
        cubics = cube(rows, Y+[99])
        quotient = [{m[1:]:c for m,c in p.items()}
                    for key,p in cubics.pivots.items() if key[0]==99]
        rows = IntegerSpan(quotient).basis()
        log.append([len(cubics.pivots),len(rows)])
    if k==14:
        cols = {14:X[0],15:X[1],23:X[2],31:X[3],38:X[4]}
        u,a,b,c,d = X[:5]
        residual = [(4*u+c)*(a-d), b*(2*u+d), (2*u+a)*(c-2*d), b*(a-d), b*(c-2*d)]
    else:
        u,a,b,c,d,e = X[:6]
        cols = {5:u,7:a,8:F(1,3)*(c+e),9:b,16:c,22:d,24:F(1,2)*e,36:e}
        residual = [d*(e+c+6*u),3*b*e+4*c*d+d*e,c*d-2*b*u,
                    2*b*d-a*e-4*a*u,(c+2*u)*(2*c-e)]
    cols[99] = cols.pop(k)
    # The new quadrics divisible by u after the final step give the linear space.
    rels = [v for v in rows if min(v)[0]==99]
    assert len(rels)==19-len(Space(cols.values()))
    assert all(not sum((c*cols.get(j,Poly()) for (_,j),c in v.items()),Poly()) for v in rels)
    # Restrict the original equations to the resulting linear space.
    cols[k] = cols.pop(99)
    assert same(jac(cols),residual) == len(residual)
    return log


P = [{8:1,16:1,24:1,36:2}, {15:1,31:2,38:1}, {18:-2,30:-1,37:-1,47:1}]
R = [{8:2,24:3,36:6}, {15:6,23:-1,31:9,38:6}, {18:6,30:3,37:2}]


def gaussian_equations():
    def entry(i,j):
        w = (i,)+j
        return sign(w)*X[CHOICES.index(tuple(sorted(w)))]
    M = [[entry(i,j) for j in combinations([2,4,5,6],2)] for i in (0,1,3)]
    for x,y in combinations(M,2):
        for i,j in combinations(range(6),2):
            yield x[i]*y[j]-x[j]*y[i]
    for x,y in pairs(M,2):
        yield sum(((x[i]*y[5-i]+y[i]*x[5-i])*(-1)**i for i in range(3)),Poly())


def zero():
    rows = pure()
    cubics = cube(rows,Y)
    lin = Space([{j:w[i] for j,w in enumerate(P+R) if i in w} for i in Y])
    goals = list(gaussian_equations())
    assert len(lin)==6 and len(Space(goals))==51
    for h in lin.kernel:
        d = lcm(*(F(a).denominator for a in h.values()))
        f = Poly({(Y[j],):int(d*a) for j,a in h.items()})
        for q in goals:
            assert not cubics.reduce({tuple(reversed(m)):c for m,c in (f*q).items()})
    # Restriction to the six-space: p r^t = (3/2) delta M.
    cols = {i:sum((X[j]*v.get(i,0) for j,v in enumerate(P+R)),Poly()) for i in Y}
    delta = X[3]*X[5]+X[4]*X[4]
    M = [[0,0,-1],[0,-1,0],[1,0,0]]
    assert same(jac(cols),[2*X[i]*X[j+3]-3*M[i][j]*delta
                           for i in range(3) for j in range(3)])==9
    for bases,e,f in [(P,[2,1],[1,2]),(R,[1,-2],[2,-1])]:
        for i,v in enumerate(bases):
            assert linear(Act[4],v)==(scaled(bases[i+1],e[i]) if i<2 else {})
            assert linear(Act[5],v)==(scaled(bases[i-1],f[i-1]) if i else {})
            assert linear(Act[6],v)==scaled(v,2-2*i)
    return [len(rows),len(cubics.pivots)]


K0={14:1,15:-2,31:-4,38:-2}
rays=[unit(23),{15:1,31:2,38:1},unit(31),unit(15)]
pencils={f"S{i}":(K0,z) for i,z in enumerate(rays)}
pencils.update({
 "N0":({5:1,8:-2,16:-2,24:-2,36:-4},unit(7)),
 "N1":(unit(5),{8:F(1,2),16:F(1,2),24:F(1,2),36:1}),
 "N2":({5:1,8:F(-2,3),16:-2},{8:F(1,3),24:F(1,2),36:1})})


def matrices(q):
    return [J(q, i) for i in [0, 1]] + [[linear(A, q) for A in Act[:4]]]


def det(A):
    out = 1
    n = len(A)
    for i in range(n):
        k = next((k for k in range(i, n) if A[k][i]), None)
        if k is None:
            return 0
        if k != i:
            A[k], A[i] = (A[i], A[k])
            out = -out
        c = A[i][i]
        out *= c
        for k in range(i + 1, n):
            if A[k][i]:
                r = F(A[k][i], c)
                for j in range(i + 1, n):
                    A[k][j] -= r * A[i][j]
    return out


def minor(A, B, r, t):
    M = Space((plus(u.copy(), v, t) for u, v in zip(A, B)))
    if len(M) != r:
        return
    rows = list(M.pivots)
    cols = [max(w) for v, w in M.pivots.values()]

    def value(a):
        return det([[A[j].get(i, 0) + a * B[j].get(i, 0) for j in cols] for i in rows])
    p = Poly()
    g = Poly(1)
    for i in range(r + 1):
        val = value(i) - p.sub({0: Poly(i)}).get((), 0)
        p = p + g * F(val, g.sub({0: Poly(i)})[()])
        g = g * (X[0] - i)
    return [p.get((0,) * i, 0) for i in range(r + 1)]


def mon(f):
    while f and (not f[-1]):
        f.pop()
    return [F(x, f[-1]) for x in f]


def rootlist(p):
    p = mon(p)
    roots = []
    for t in sorted({F(x, y) for x in range(-16, 17) for y in range(1, 14)}):
        while len(p) > 1:
            q = p.copy()
            for i in range(len(q) - 1, 0, -1):
                q[i - 1] += t * q[i]
            if q[0]:
                break
            p = q[1:]
            roots.append(t)
    assert len(p) == 1
    return roots


def at(name,t):
    q,r=pencils[name]
    return plus(q.copy(),r,t)


def combine(*pieces):
    out={}
    for coord,poly in pieces:
        for i,c in coord.items():
            out[i] = out.get(i,Poly())+poly*c
    return out


def poisson(*pieces):
    assert not any(jac(combine(*pieces)))


def num(parts,*xs):
    args={i:Poly(t) for i,t in enumerate(xs)}
    return {i:p.sub(args)[()] for i,p in combine(*parts).items() if p.sub(args)}


A0={44:1,54:3}
c=unit(42)
xi=unit(10)
gamma={39:1,32:1,20:-1}
zeta={25:1,17:-2}
eta={52:1,34:F(1,10),51:F(1,2)}
aff={52:1,51:F(1,3)}
s,r,u=X[:3]
EXTRAS={
    ("S0",F(3,2)): [( {54:1,44:F(1,6)}, u)],
    ("S1",F(9,5)): [(A0,u)],
    ("S1",3): [(unit(54),u)],
    ("S2",F(9,2)): [({54:1,44:F(2,3)},u)],
    ("N1",F(-10,7)): [(eta,s)],
    ("N1",F(-2,5)): [(A0,u)],
    ("N1",2): [(xi,s),(gamma,r),(A0,F(1,4)*r*r),(c,u)],
    ("N2",-1): [(aff,s)],
    ("N2",2): [(gamma,s),(A0,s*s)],
    ("N2",5): [(xi,s),(zeta,r),(c,F(-8,3)*r*r)],
    ("N2",F(8,7)): [(A0,u)],
    ("N2",F(16,5)): [(c,u)]
}


def special(name,t,mat):
    j0,j1,tr=mat
    d0,d1,d2=map(lambda p:len(Space(p)),mat)
    if (name,t) in [("S1",2),("N1",0)]:
        assert (d0,d1,d2)==(6,8,4)
        return
    extra=EXTRAS[name,t]
    assert len(Space(tr+[v for v,p in extra if p in [s,r]]))==16-d1
    assert len(Space([v for v,p in extra if p==u]))==6-d0
    pieces=[(at(name,t),Poly(1))]+extra
    if (name,t)==("N1",2):
        # Only the two axes can survive the second order obstruction.
        assert Space(j0).reduce(schouten(unpack(linear(B,xi)),unpack(linear(B,gamma))))[0]
        for j in [0,1]:
            poisson(*[(v,p.sub({j:Poly()})) for v,p in pieces])
    else:
        poisson(*pieces)


def ranks():
    info={}
    for name,(q0,q1) in pencils.items():
        poisson((q0,Poly(1)),(q1,s))
        roots=[rootlist(minor(a,b,n,7)) for a,b,n in
               zip(matrices(q0),matrices(q1),[6,12,4])]
        special_values={}
        for t in sorted(set().union(*roots)):
            mat=matrices(at(name,t))
            dims=[len(Space(j)) for j in mat]
            if dims!=[6,12,4]:
                special(name,t,mat)
                special_values[str(t)]=dims
        assert set(special_values)=={str(t) for k,t in list(EXTRAS)+[("S1",2),("N1",0)] if k==name}
        info[name]={"roots":[list(map(str,p)) for p in roots],"special":special_values}
    for v in [P[0],P[1],R[0]]:
        assert [len(Space(M)) for M in matrices(v)]==[6,12,4]
    return info


def act(j,v,n=1):
    for _ in range(n):
        v=linear(Act[j],v)
    return v


def arc_degree(p):
    assert not any(jac(p))
    x,y,z=[p.get(i,Poly()) for i in KAPPA]
    assert y*y-x*z
    return max(len(m) for f in p.values() for m in f)


def crossing():
    # Both arcs have semisimple nonzero covariant generically.
    n=at("N1",2)
    g=pencils["N1"][1]
    p=act(4,n,2)
    h=act(4,g,2)
    assert not act(3,n) and not act(3,g,2)
    base=plus(n.copy(),xi)
    plus(base,c)
    assert scaled(act(3,g),-2)==xi and scaled(act(3,p,2),F(1,12))==c
    one=combine((base,Poly(1)),(g,-2*s),(p,F(1,6)*s*s),(h,F(-1,3)*s*s*s),
                (act(3,p),F(1,6)*s),(act(3,h),F(-1,3)*s*s),(act(3,h,2),F(-1,6)*s))
    # Exp((partial_b+partial_d/t)/6)(n+t*p) + (1-1/(6t))*W(t).
    k={44:-2,54:-2}
    l={55:4}
    two=combine((n,Poly(1)),(p,s),(act(1,n),Poly(F(1,6))),
                (act(1,p),F(1,6)*s),(act(3,p),Poly(F(1,6))),
                (act(1,n,2),Poly(F(1,72))),(act(1,p,2),F(1,72)*s),
                (act(1,act(3,p)),Poly(F(1,36))),(c,Poly(1)),
                (k,s-F(1,6)),(l,s*s-F(1,6)*s))
    assert {i:v[()] for i,v in two.items() if () in v} == num(
        [(n,Poly(1))]+EXTRAS["N1",2],0,1,1)
    return [arc_degree(p) for p in (one,two)]


def incidences():
    reps={}
    for line in POINTS:
        name,*words=line.split()
        reps[name]={int(i):F(a) for i,a in (x.split("=") for x in words)}
    for key,name in [(("S0",F(3,2)),"eta0"),(("S1",3),"eta1"),
                     (("S2",F(9,2)),"eta2"),(("N1",F(-10,7)),"NA"),
                     (("N2",2),"NB"),(("N2",5),"NC"),(("N2",F(16,5)),"ND")]:
        assert num([(at(*key),Poly(1))]+EXTRAS[key],1,1,1)==reps[name]
    assert plus(A0.copy(),at("S1",F(9,5)),-5)==reps["C2"]
    assert act(5,K0)==at("N0",0) and not act(5,K0,2)
    assert act(5,rays[0],3)=={7:-36} and not act(5,rays[0],4)
    assert act(5,unit(14))==unit(5) and act(5,rays[1])==P[0]
    def wedge(v,w):
        return co.coordinates(pack(exterior(v,w)))
    e,f,h,z=V[4:]
    for t in [0,1]:
        q=scaled(wedge(f,h),F(-t-4,12))
        assert plus(q,wedge(f,z),F(8-7*t,60))==at("N2",t)
    assert scaled(wedge(e,[plus(a.copy(),b,F(-7,5)) for a,b in zip(h,z)]),F(1,2))==R[2]
    zh=[plus(a.copy(),b,-1) for a,b in zip(z,h)]
    assert scaled(wedge(f,zh),F(1,4))==at("N2",-1)
    assert scaled(wedge(V[0],zh),F(1,6))==aff
    assert arc_degree(combine((at("N1",F(-2,5)),Poly(1)),(A0,Poly(1)),
                               (at("S1",F(9,5)),s)))==1
    poisson((at("N2",F(8,7)),Poly(1)),(A0,Poly(1)),
            (scaled(wedge(e,f),F(3,4)),s),({1:F(-27,16)},s*s))
    return crossing()


def main():
    if not __debug__:
        raise RuntimeError("Verification requires enabled assertions")
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    info={"zero":zero(),"semisimple":nonzero(14),"nilpotent":nonzero(5),
          "pencils":ranks(),"crossing_degrees":incidences()}
    encoded=json.dumps(info,indent=2,sort_keys=True)+"\n"
    if args.write:
        OUTPUT.write_text(encoded,encoding="utf-8")
    assert OUTPUT.read_text(encoding="utf-8")==encoded
    print("OK: degree-three linear algebra for pure quadratics and all non-Gaussian corrections")


if __name__=="__main__":
    main()
