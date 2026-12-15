#!/usr/bin/env python3
"""Covering of reduced fourfold Poisson points with non-Gaussian cubic symbol.

All calculations are over Q using the standard library. Pencils are treated
by univariate minors. No prior certificate or polynomial ideal package.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as pairs
from pathlib import Path
import json

from verify_fourfold_quadratic_cover import (
    Act, B, J, POINTS, Poly, Space, W, X, combine, det, jac, linear, mon, plus,
    scaled, schouten, unit, unpack,
)
from verify_fourfold_gaussian_lifts import Fiber, sub

HERE = Path(__file__).resolve().parent
OUTPUT = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "fourfold_cubic_cover.json"


def qr(r):
    return plus(unit(2),unit(6),r)


def pt(t):
    return plus({0:1,11:1},qr(1),t)


def A(r):
    return plus({5:F(-1,3),16:1},unit(8),F(r,3))


def Br(r):
    return plus(unit(31),unit(14),-r)


def N(t):
    return plus({9:3,14:-1,15:-1},{5:-1,8:1,16:3},t)


def T(q):
    return [linear(M,q) for M in Act[:4]]


def br(q,p):
    return schouten(unpack(linear(B,q)),unpack(linear(B,p)))


@lru_cache(None)
def matrices(name,s):
    if name=="t":
        q,n=pt(s),N(s)
        assert not br(q,n)
        return J(q,2),T(q)+[n],J(q,1)+[br(n,n)],J(q,0)
    q,a,b=qr(s),A(s),Br(s)
    assert not br(q,a) and not br(q,b)
    assert linear(Act[6],a)==scaled(a,2) and not linear(Act[6],b)
    # Top block degree 3 and bottom block degree 2 have disjoint row indices.
    block=[plus(scaled(x,2),y) for x,y in zip(J(q,1),J(a,1))]
    return J(q,2),T(q)+[a,b],J(q,1)+[br(b,b)],block+J(q,0)+[br(a,a)]


def gcd_monic(a,b):
    while b:
        while len(a)>=len(b):
            c=a[-1]
            for i,d in enumerate(b):
                a[i-len(b)]-=c*d
            a=mon(a)
        a,b=b,a
    return a


def minor(name,k,rank,t,reverse):
    # Choose indices at t. Recover the whole minor, of degree <= rank+1.
    def matrix(s):
        cols=matrices(name,s)[k]
        if not reverse:
            return cols
        # A final 1 reverses prefix comparisons on variable-length monomials.
        return [{tuple(tuple(-m for m in z)+(1,) for z in key):c for key,c in col.items()}
                for col in reversed(cols)]
    M=Space(matrix(t))
    assert len(M)==rank
    rows=list(M.pivots)
    cols=[max(w) for v,w in M.pivots.values()]
    p=Poly()
    g=Poly(1)
    for j in range(rank+2):
        mat=matrix(j)
        val=det([[mat[l].get(a,0) for l in cols] for a in rows])-p.sub({0:Poly(j)}).get((),0)
        p=p+g*F(val,g.sub({0:Poly(j)})[()])
        g=g*(X[0]-j)
    return mon([p.get((0,)*n,0) for n in range(rank+2)])


def pencils():
    result={}
    for name,ranks in (("t",[16,5,17,6]),("r",[15,6,17,23])):
        result[name]=[]
        for k,rank in enumerate(ranks):
            tests=[(7,False)]
            if k!=1:
                tests.append((7,True))
            if name=="r" and k in (0,3):
                tests.append((3 if k==0 else F(3,2),False))
            d=[]
            for t,rev in tests:
                d=gcd_monic(d,minor(name,k,rank,t,rev))
            assert d
            # Factor exactly. I denotes the irreducible polynomial t^2+1.
            original=list(map(str,d))
            factors=[]
            for a in ([0,"I"] if name=="t" else [0,-1,1,F(1,4),F(4,7),F(3,8),-2,2]):
                b=[1,0,1] if a=="I" else [-a,1]
                while len(d)>=len(b):
                    rem=d.copy()
                    quotient=[]
                    for j in range(len(d)-len(b),-1,-1):
                        c=rem[j+len(b)-1]
                        quotient.insert(0,c)
                        for i,e in enumerate(b):
                            rem[j+i]-=c*e
                    if any(rem):
                        break
                    d=quotient
                    factors.append(str(a))
            assert d==[1]
            result[name].append({"rank":rank,"minors":len(tests),"gcd":original,"factors":factors})
    return result


def point(g,values):
    xs={i:Poly(c) for i,c in values.items()}
    assert set(xs)==set(g.log["free"])
    return {k:f.sub(xs)[()] for k,f in enumerate(g.rep) if f.sub(xs)}


def check_arc(q,*terms):
    parts=[(q,Poly(1))]
    s=X[0]
    for term in terms:
        parts.append((term,s))
        s=s*X[0]
    assert not any(jac(combine(*parts)))
    return len(terms)


def tangent(q):
    return 56-len(Space(br(q,unit(i)) for i in range(56)))


def orbit(q):
    return len(Space([linear(M,q) for M in Act]+[q]))


def recurrence(p,kind,first,top=16,test=False):
    # Use only weights that are positive integral multiples of the chosen step.
    def weight(i,j):
        h=Act[6][i].get(i,0)
        return {"-1":F(3-h,3),"-2":F(12-j-3*h,4),"1":F(j-h,4)}[kind]
    wt={i:weight(i,j) for j in range(5) for i in W[j]}
    assert all(wt[i]==0 for i in p)
    limit={"-1":3,"-2":7,"1":2}[kind]
    assert max(wt.values())==limit
    terms=[p]
    residual=[]
    for n in range(1,(5 if test else limit)+1):
        indices=[i for i in wt if wt[i]==n]
        y={}
        if n==1 and first:
            y=first
            assert set(y)<=set(indices)
            indices=[]
        elif (n==1 and kind=="1") or (n==2 and kind=="-2"):
            y=scaled(unit(1),1 if kind=="1" else top)
            indices.remove(1)
        if kind=="-2" and n>=2:
            assert len(indices)==(4,5,5,3,2,1)[n-2]
        if kind=="1":
            assert len(indices)==(12,2)[n-1]
        rhs=br(p,y)
        for j in range(1,n):
            plus(rhs,br(terms[j],terms[n-j]),F(1,2))
        im=Space(br(p,unit(i)) for i in indices)
        assert not im.kernel
        rem,pre=im.reduce(rhs)
        assert not rem or (test and n>=4)
        residual.append(rem)
        terms.append(y|{indices[k]:c for k,c in pre.items()})
    if test:
        return residual
    check_arc(*terms)
    return terms


def base():
    assert all(set(h)<={i} for i,h in enumerate(Act[6]))
    assert all(not br(unit(i),unit(j)) for i,j in pairs([0,1,2,6,7,11],2))
    for i,f,h in [(0,{},5),(2,unit(0),3),(6,{0:-1},3),(11,qr(-1),1)]:
        assert Act[5][i]==f and Act[6][i]=={i:h}
    q=qr(-1)|{12:1,28:-1}
    assert check_arc(q,unit(1))==1
    assert [len(Space(J(q,i))) for i in range(3)]==[6,16,17]
    assert len(Space(T(q)))==4 and orbit(q|unit(1))==9
    p=qr(-1)|{17:1,41:1}
    _,_,b,c=recurrence(p,"-1",{14:1,31:1})
    assert tangent(p)==9 and not c
    assert b==scaled({12:1,28:-1,51:1,52:-1},F(-1,4))
    z=qr(-2)|unit(42)
    first=scaled(A(-2),3)
    # Residual equations at orders four and five have degree <= 2 in top.
    trials=[recurrence(z,"-2",first,t,True) for t in range(3)]
    for j,r in ((3,1),(4,2)):
        assert len(Space(v[j] for v in trials))==r
    a=recurrence(z,"-2",first)
    return [{str(i):str(c) for i,c in row.items()} for row in a]


def symmetric(g):
    logs=[]
    u,v,w,e=X[16],X[24],X[31],X[47]
    g.check({},[e*e,(u-2*v)*w,(u-11*v)*(u-2*v)*(4*u+v)*(4*u+37*v)])
    for a,c,d in [(F(-1,4),F(27,8),8),(F(-37,4),F(-729,8),8),(2,0,9)]:
        g.branch(sub([16,47],[a*v,0]) | ({} if a==2 else sub([31],[0])),str(a))
        p=point(g,{16:a,24:1,31:0,47:0})
        _,z,y=recurrence(p,"1",{})
        assert y==scaled(unit(49),c)
        assert tangent(p)==orbit(plus(plus(p.copy(),z),y))==d
        logs.append({"ratio":str(a),"tangent":d,"quadratic":str(c),
                     "linear":{str(i):str(b) for i,b in z.items()}})
    return logs


def fibers():
    reps={}
    for line in POINTS:
        name,*words=line.split()
        reps[name]={int(i):F(a) for i,a in (x.split("=") for x in words)}
    log={}
    def new(name,q,norm,free):
        g=Fiber(q,3,norm,free)
        assert len(Space(T(q)))==len(norm)
        log[str(name)]=g.log
        return g
    g=new("t=0",pt(0),[5,16,22],[7,15])
    g.check({},[X[15]*X[15]*X[15]])
    g.branch(sub([15],[0]),"L6",pt(0)|{7:X[7]})
    g=new("E",qr(1)|unit(11),[5,7,9,14],[36])
    g.check({},[X[36]*X[36]])
    g=new("B",qr(1)|unit(0),[5,7,8,9],[36,38])
    y,z=X[36],X[38]
    g.check({},[y*y*y*y*y,z*z*z*z*z],[a*p for a in (y,z) for p in g.rr])
    u,w=X[16],X[31]
    def special(a,extra):
        return new(a,qr(a),[9,15,36]+([] if a==-1 else [7]),[16,31]+extra)
    g=special(-1,[7,41])
    g.check({},[u*u*u,w*w])
    g.branch(sub([16,31],[0,0]),"plane",qr(-1)|{7:X[7],17:X[41],41:X[41]})
    g=special(2,[41])
    g.check({},[w*w])
    g.check(sub([31],[0]),[u*u*u])
    g.branch(sub([16,31,41],[0,0,1]),"C3_8_a",reps["C3_8_a"])
    g=special(F(3,8),[39])
    g.check({},[u*u,w*w,X[39]*X[39]])
    g=special(F(4,7),[37])
    g.check({},[u*u*u,w*w,X[37]*X[37]])
    g=special(-2,[42])
    g.check({},[u*u*u,w*w])
    g.branch(sub([16,31],[0,0]),"degree-seven arc",qr(-2)|{42:X[42]})
    g=special(F(1,4),[])
    g.check({},[u*u*u])
    g.branch(sub([16,31],[0,1]),"C3_8_b",reps["C3_8_b"])
    g=special(1,[24,47])
    g.branch(sub([16,24,31,47],[11,1,0,0]),"C3_7_ng",reps["C3_7_ng"])
    log["arcs"]=symmetric(g)
    return log


def main():
    if not __debug__:
        raise RuntimeError("Verification requires enabled assertions")
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    info={"pencils":pencils(),"arc_minus_two":base(),"fibers":fibers()}
    encoded=json.dumps(info,indent=2,sort_keys=True)+"\n"
    if args.write:
        OUTPUT.write_text(encoded,encoding="utf-8")
    assert OUTPUT.read_text(encoding="utf-8")==encoded
    print("OK: non-Gaussian cubic symbols, all corrections, reduced covering")


if __name__=="__main__":
    main()
