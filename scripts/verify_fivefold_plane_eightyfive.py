#!/usr/bin/env python3
"""Cubic and linear strata of plane 85. Exact covers and transverse arcs."""
from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
import subprocess
import verify_fivefold_binary_cubic as C
import verify_fivefold_plane_diagonal as D
from verify_fivefold_plane_diagonal import W, S, U, Q
import verify_fivefold_plane_pivots as P
from verify_fivefold_plane_regular import X
from functools import lru_cache
I=lambda n:D.CASES[n][-1]
z=C.z
@lru_cache(None)
def blocks():
 w,i=C.lines()[2]
 _,rep=C.binary(2,C.direc(*w[:2]),i)
 return [{i:S.Rational(a)for i,a in e}for group in rep["binary_forms"]for e in group["columns"]]
def euler(a):
 r={}
 for c,v in zip(a,blocks(),strict=True):C.A.add(r,v,c)
 return C.A.tidy(r)
def vs(p):return sorted(set().union(*(v.free_symbols for v in p.values())),key=str)
def restrict(p,s):return {k:t for k,v in p.items()if (t:=S.cancel(v.xreplace(s)))}
def eq(n,p):
 sub={X[k]:p.get(k,S.S.Zero)for k in I(n)}
 return [h for f in D.system(n)if(h:=S.expand(f.xreplace(sub)))]
def rows():
 for mode in [[0,1,1,0],[0,1,0,0],[1,0,0,0],[0]*4]:
    yield euler(mode+list(z[4:]))
def g(n,t):return [i for i in I(n)if W[i][2]==t]
def param(e,x):
 a,=S.linsolve([S.sympify(z) for z in e.split(',')],x)
 return dict(zip(x,a))
def p0():
 for j,p in enumerate(rows()):
  for i,cut in enumerate(BASE[j]):
    if j==3:cut=','.join(f for f in cut.split(',') if '*' not in f or not f.startswith("z7*z8"))+',z5,z7,z9,z11,z13'
    sub={}
    x=list(z[4:])
    if j==1 and i==1:
      sub={z[10]:-1/(4*z[6])}
      x.remove(z[10]);x.remove(z[6]);cut=cut.rsplit(',',1)[0]
    sub.update(param(cut,x))
    yield f'{j}_{i}',restrict(p,sub)
def rows1(n):
 for k,p in p0():
    extra={i:X[i]for i in I(n)if W[i][2]<0}
    if k.startswith('3'):
        v=vs(p)
        for l,a in enumerate(v):
            q=restrict(p,dict.fromkeys(v[:l],S.S.Zero)|{a:S.S.One})
            yield k+'_'+str(l),q,extra
    else:yield k,p,extra
def pos(n):
 if n==85:return [{43:1,80:0,87:0,98:0,23:0},{43:0,73:1,75:0,80:0,87:0,98:0,13:0},{43:0,73:0,75:1,80:0,87:0,98:0,15:0}]
def solve(cut,Xs):
 todo=[S.sympify(f)for f in cut.split(',')];sub={}
 while todo:
    choices=[]
    for j,f in enumerate(todo):
        for t in sorted(f.free_symbols,key=str):
            c=f.coeff(t,1)
            if c and f.diff(t)==c:choices.append(((bool(c.free_symbols),len(str(f)),str(t),j),t,c))
    if not choices:return sub,todo
    (_,_,_,i),t,c=min(choices)
    v=S.cancel(-todo[i].subs(t,0)/c)
    sub[t]=v
    todo=[p for f in todo if (p:=S.expand(f.xreplace({t:v}).as_numer_denom()[0]))]
 r={x:x for x in Xs if x not in sub}
 for t,f in reversed(sub.items()):r[t]=S.cancel(f.xreplace(r))
 return r,None
def higher(n,h):
 l=I(n)
 c=S.Matrix([h.get(i,0)for i in l])
 M=S.diag(*c)*S.Matrix([W[i] for i in l])
 for k in {85:[2,12,3],86:[2,12,6],87:[2,12,4,7]}[n]:M=M.row_join(P.lie_actions(5)[k].extract(l,l)*c)
 for row in M.to_DM().nullspace().to_Matrix().tolist():
    a,b,r,x,u=row[:5]
    if a or r or S.cancel(b*b+x*u):return list(map(str,row))
BASE = [
    ['2*z8+1,z7-z9,2*z6+1,3*z5-3*z9-1,6*z4-1,6*z13-6*z9-1,3*z12-1,z11-z9-1,2*z10-1', '2*z8+1,z7-z9,2*z6+1,3*z5-3*z9-1,6*z4-1,3*z13-3*z9-2,3*z12-1,z11-z9,2*z10-1', 'z8-z9,z7-z9,z6-z9,3*z5-3*z9-1,3*z4-3*z9-2,3*z13-3*z9-2,3*z12-3*z9-1,z11-z9,z10-z9', '2*z8-2*z9-1,z7-z9,2*z6-2*z9-1,3*z5-3*z9-1,6*z4-6*z9-1,6*z13-6*z9-1,6*z12-6*z9+1,z11-z9-1,2*z10-2*z9-1', '2*z8-2*z9-1,z7-z9,2*z6-2*z9-1,3*z5-3*z9-1,6*z4-6*z9-1,3*z13-3*z9-2,3*z12-3*z9-1,z11-z9,2*z10-2*z9+1', 'z8,z7-z9,z6,3*z5-3*z9-1,3*z4+1,3*z13-3*z9-2,3*z12-1,z11-z9,z10', 'z9,z7,z6-z8,3*z5-1,3*z4-3*z8-2,3*z13+1,3*z12-3*z8-1,z11,z10-z8', 'z9,z7,z6-z8,3*z5-1,3*z4-3*z8+1,3*z13+1,3*z12-3*z8+2,z11,z10-z8', 'z8,z7-z9,z6,3*z5-3*z9+2,3*z4+1,3*z13-3*z9+1,3*z12-1,z11-z9,z10', 'z8-z9,z7-z9,z6-z9,3*z5-3*z9+2,3*z4-3*z9+1,3*z13-3*z9+1,3*z12-3*z9+2,z11-z9,z10-z9', '2*z9-1,2*z7-1,z6-z8,6*z5+1,3*z4-3*z8+1,3*z13+1,6*z12-6*z8+1,2*z11+1,z10-z8+1', '2*z9-1,2*z7-1,z6-z8,6*z5+1,3*z4-3*z8+1,3*z13+1,3*z12-3*z8+2,2*z11+1,z10-z8'],
    ['z9,z7,z5,3*z4-3*z8-2,z13,6*z12-3*z6-3*z8-2,z11,z10-z8', 'z9,2*z8+1,z7,z5,6*z4-1,z13,3*z12-1,z11,4*z10*z6+1', 'z9,z7,z5,3*z4-3*z6+1,z13,6*z12-9*z6+3*z8+4,z11,z10-z8', 'z9,z7,z5,3*z4-3*z6+1,z13,6*z12-6*z6+1,z11,z10-z6+1', '2*z8+1,z7-z9,2*z6+1,z5-z9,6*z4-1,z13-z9,3*z12-1,z11-z9,2*z10-1', 'z8,z7-z9,z6,z5-z9,3*z4+1,z13-z9,3*z12-1,z11-z9,z10'],
    ['z9,z8,z7,z6,z5,z4,z13,z12,z11', 'z9,z7,z5,z4-z6,z13,2*z12-3*z6+z8,z11,z10-z8', 'z9,z7,z5,z4-z6,z13,z12-z6,z11,z10-z6', 'z9,z7,z5,z4-z8,z13,2*z12-z6-z8,z11,z10-z8', 'z9,z8,z7,z5,z4,z13,z12,z11,z10'],
    ['z5-z9,z4-z8,2*z13-z7-z9,2*z12-z6-z8,z11-z9,z10-z8,z7*z8-z6*z9', 'z9,z8,z7,z6,z5,z4,z13,z12', 'z9,z8,z5,z4,z13,z12,z11,z10', 'z5-z7,z4-z6,2*z13-3*z7+z9,2*z12-3*z6+z8,z11-z9,z10-z8,z7*z8-z6*z9', 'z5-z7,z4-z6,z13-z7,z12-z6,z11-z7,z10-z6,z7*z8-z6*z9'],
]
CUTS = {
    "U0": ['x96,x75,x73,x70,x65,x63,x60,x56,x33,x31,x22,x20,x15,x13,x10,x5,x1', 'x96,x75,x73,x70,x65,x63,x60,x56,x22,x20,x15,x13,x10,x6,x5,x1,x33*x41-x31', 'x96,x75,x70,x65,x63,x60,x56,x41,x33,x31,x22,x20,x15,x13,x10,x5,x1', '2*x75-1,x73+1,x70,4*x65-x96,2*x63+x96,2*x60-x96,x41+3*x56,2*x33-x96,x20,x15-x56,x13+2*x56,x10-x56,x5+x31,x1,x56*x96-2*x31,x6*x96+2*x22,2*x56^2+x22,4*x31*x56+x22*x96,x6*x31+x22*x56,x22*x96^2+8*x31^2', 'x75-1,x73+1,x70,x65-x96,x63+x96,x60-2*x96,x41+x56,x33-x96,x31,x20,x15-x56,x13+x56,x10-x56,x1-x22,x56*x96+x5,x6*x96+3*x22,x56^2+4*x22,x5*x56-4*x22*x96,x5*x6-3*x22*x56,4*x22*x96^2+x5^2', 'x96,x73+1,x70,x65,x63,x60,x56,x41,x33,x31,x22,x20,x15,x13,x10,x5,x1', 'x96,x75+2,x73+1,x70,x65,x63,x60,x41-2*x56,x33,x31,x20,x15-x56,2*x13-x56,x10-x56,x5,2*x1+x22,x56^2+x22', 'x96,x75+1,x73+1,x70,x65,x63,x60,2*x41-3*x56,x33,x31,x20,2*x15-x56,2*x13-x56,2*x10-x56,x5,x1+x22', 'x96,x75+1,x73+1,x70,x65,x63,x60,x33,x31,x20,3*x15-x41,3*x13-x41,3*x10-x41,x5,3*x41*x56-6*x1+2*x22,x41^2+4*x22,3*x1*x41-x22*x41+6*x22*x56,9*x22*x56^2+9*x1^2-6*x1*x22+x22^2'],
    "U1": ['x96,x70,x65,x63,x60,x33,x31,x23-x41,x22,x20,3*x15+x41,3*x10-2*x41,x5,x41^2-3*x41*x56-9*x1', 'x96,x70,x65,x60,x41,x33,x31,x23,x22,x20,x15,x10,x5,x6*x63-x1'],
    "U2": ['x96,x70,x65,x63,x60,x56,x41,x33,x31,x23,x22,x20,x13,x10,x5,x1', 'x96,x70,x63,x60,x56,x41,x33,x31,x23,x22,x20,x13,x10,x6,x5,x1'],
    "0_0": ['x22-x31,2*x1+x31,12*x31*z13+x31-6*x5', '3*z13-2,3*x31-2*x5,2*x1+x22'],
    "0_1": ['x31,2*x1+x22,6*x22*z13-x22-3*x5', '3*z13+1,2*x22-3*x31+2*x5,4*x1+3*x31-2*x5'],
    "0_10": ['3*z12+2,x31-2*x5,2*x1+3*x22', 'x31-2*x5,x22-2*x5,12*x5*z12-3*x1-x5'],
    "0_11": ['3*z12-1,x31-2*x5,2*x1+3*x22-4*x5', 'x31-2*x5,x22,12*x5*z12-3*x1+2*x5'],
    "0_2": ['x31,x22,x1+x5'],
    "0_3": ['3*z13-2,3*x31-2*x5,6*x1+3*x22+4*x5', 'x22,2*x1-x31+2*x5,12*x31*z13+x31-6*x5'],
    "0_4": ['x31,2*x1+x22+2*x5,6*x22*z13-x22+3*x5', '3*z13+1,2*x22+x31-2*x5,4*x1-3*x31+6*x5'],
    "0_5": ['x31,x22,x1'],
    "0_6": ['x5,x31,x22'],
    "0_7": ['x5,x31,x22'],
    "0_8": ['x31,x22,x1'],
    "0_9": ['x31,x22,x1+x5'],
    "1_0": ['12*z12-1,4*z10+3,x5,x31', '12*z12+5,4*z10+5,x31-2*x5,x22', '3*z12-1,z10-1,x31+x5,x22', 'x5,x31,x22'],
    "1_1": ['2*z6+1,3*x31-2*x5,2*x1+x22', 'z6+1,2*x31-x5,3*x1+2*x22', 'x5,x31,2*x1*z6+2*x22*z6-x1'],
    "1_2": ['3*z10-21*z12-5,x31-2*x5,x22', '3*z10-21*z12+4,x5,x31', 'x5,x31,x22'],
    "1_3": ['6*z12+2*z8+5,x31-2*x5,8*x1*z8+4*x22*z8+10*x1+11*x22', 'x5,x31,6*x1*z12+12*x22*z12-6*x1*z8-5*x1-x22'],
    "1_4": ['x31,2*x1+x22,2*x22*z13-x5', 'z13,3*x31-2*x5,2*x1+x22'],
    "1_5": ['x31,x22,x1'],
    "2_0": ['z10,x5,x31', 'x5,x31,x1'],
    "2_1": ['z10-7*z12,x5,x31', 'x5,x31,x22'],
    "2_2": ['x5,x31,x1*z12+2*x22*z12-x1*z8', '3*z12+z8,x31-2*x5,2*x1*z8+x22*z8-3*x5'],
    "2_3": ['z12,z10,x5,x31', 'x5,x31,x22'],
    "2_4": ['z6,x5,x31', 'x5,x31,x1+x22'],
    "3_0_0": ['x5,x31,x22'],
    "3_0_1": ['x5,x31,x22'],
    "3_1_0": ['x5,x1'],
    "3_2_0": ['x5,x31,x1+x22'],
    "3_3_0": ['7*z12-1,x31-2*x5', 'x5,x31,x22'],
    "3_3_1": ['x5,x31,x22'],
    "3_4_0": ['z8+3,x31-2*x5,2*x1+x22', 'x5,x31,x1*z8-x1-2*x22'],
    "3_4_1": ['x5,x31,x1'],
}

DEST = D.DEST.with_name("fivefold_plane_eightyfive.json")


def forms(n):
    for j,s in enumerate(pos(n)):
        yield "U"+str(j), {i:S.sympify(s.get(i,X[i])) for i in I(n) if s.get(i,1)}, [S.S.One]
    for name,p,e in rows1(n):
        if name=="1_1":
            p = {i:S.cancel(v*4*z[6]) for i,v in p.items()}
        yield name, p|e, list(e.values())


def integral(fs,x):
    return D.formula([S.Poly(f,*x).clear_denoms()[1].as_expr() for f in fs])


def cover(n,key,h,ext,cuts,raw=False,extra=None):
    x = vs(h)
    e = eq(n,h) if extra is None else extra
    g = integral(e,x)
    original = g
    if key=="1_1":
        g += ",1-w*z6"
    code = [f"ring r=0,({D.formula(x)},u,w),dp;",
            "option(redSB);",f"ideal J=std(ideal({g}));", f"ideal H={original};",f"ideal K=ideal({D.formula(ext)});"]
    result = []
    for cut in cuts:
        if raw:
            body = "ideal("+cut+")"
        else:
            sub,todo = solve(cut,x)
            assert not todo and set(sub)==set(x), (n,key,cut)
            p = restrict(h,sub)

            result.append(p)
            pol,den = [],set()
            for t,v in sub.items():
                a,b = S.cancel(t-v).as_numer_denom()
                if a:
                    pol.append(a)
                if b.free_symbols:
                    den.add(b)
            s = D.formula(pol)
            prod = D.formula([S.prod(sorted(den,key=str))])
            body = f"eliminate(ideal({s},1-u*({prod})),u)" if den else "ideal("+s+")"
        if raw:
            code.append(f"K=intersect(K,{body});")
        else:
            graph = f"graph{len(result)}"
            code.append(f"ideal {graph}=std({body});")
            code.append(f'if(size(reduce(H,{graph}))>0){{"FAIL";}}')
            code.append(f"K=intersect(K,{graph});")
    code += ["K=std(K); int i;int j;poly t;",
             "for(i=1;i<=size(K);i++){t=reduce(K[i],J);",
             'for(j=1;j<=12;j++){if(t==0){break;} t=reduce(t*K[i],J);}',
             '"POWER",j;}', '"FIN";quit;']
    r = subprocess.run(["Singular","-q"],input="\n".join(code)+"\n",capture_output=True,text=True,check=True)
    lines = [a.split() for a in (r.stdout+r.stderr).splitlines() if a and not a.startswith("//")]
    assert lines[-1]==["FIN"] and all(a[0]=="POWER" for a in lines[:-1]), (key,lines[:5])
    powers = [int(a[1]) for a in lines[:-1]]
    assert max(powers)<=12,(key,max(powers))
    return powers,result


def top():
    # Coordinates of the two raising/lowering operators and the central shear.
    l = I(85)
    top = g(85,1)
    f,e,u = [P.lie_actions(5)[k].extract(l,l) for k in (2,12,3)]
    H = S.diag(*(W[i][1] for i in l))
    assert e*f-f*e==H and u*f==f*u and u*e==e*u
    p = {i:X[i] for i in top}
    V = S.Matrix([X[i] for i in l])
    report = []
    for M in (f,e,u):
        report.append(P.encode({i:v for i,v in zip(l,M*V) if v}))
    # On the top layer the three doublets have joint rank at most one.
    u0 = ["x43*x80-x73*x98,x43*x87+x75*x98,x73*x87+x75*x80"]
    w,_ = cover(85,"top",p,[1],u0,True)
    return dict(actions=report,powers=w)


def classify(n,h):
    ans = dict(point=P.encode(h))
    if not D.spans_plane(h):
        return ans | dict(status="line")
    w = higher(n,h)
    if w is not None:
        return ans | dict(status="torus",witness=w)
    g,d,J,basis,shifts,weights,q = P.point(n,h)
    assert g==d==P.rank_section(h),(n,h,g,d)
    for i,(v,t) in enumerate(zip(basis,shifts)):
        arc = P.lift(J,v,t,weights)
        if not arc:
            continue
        coeff = {0:q}|arc
        for r in range(2*max(coeff)+1):
            total = {}
            for j,c in coeff.items():
                if r-j in coeff:
                    P.L.accumulate(total,P.bracket2(c,coeff[r-j]),P.F(1))
            assert not total
        assert len(P.span(P.raw(q)+[arc[1]]))==g+1
        return ans | dict(status="arc",sample=P.encode(q),dimension=d,
                          direction=i,arc={str(j):P.encode(a) for j,a in arc.items()})
    raise AssertionError((n,h,shifts))


def compute():
    out = dict(upper=top(),base=[],strata=[])
    for j,h in enumerate(rows()):
        powers,_ = cover(85,"base",h,[1],BASE[j],True)
        out["base"].append(dict(cuts=BASE[j],powers=powers))
    status = Counter()
    for k,h,e in forms(85):
        powers,ps = cover(85,k,h,e,CUTS[k])
        graphs = [classify(85,p) for p in ps]
        status.update(g["status"] for g in graphs)
        out["strata"].append(dict(key=k,initial=P.encode(h),powers=powers,graphs=graphs))
    out["summary"] = dict(status)
    out.update(compute_more())
    return out


SIMPLE = {
    (87,5): ["12*z13-5,x67,x61,x35,x32,x30,x28,x21,x11","6*z13-1,x67,x61,x35,x30,x28,x26-x32,x21,x11"],
    (86,5): ['3*z13-2,x97,x91,x64,x48,x47,x42-x54,x36,x34,x27,x109,x103,x102', '12*z13-5,x97,x91,x64,x54,x48,x47,x42,x36,x34,x27,x109,x102', '6*z13-1,x91-x97,2*x64+x97,2*x54+3*x97,x47-2*x97,x42,x36,2*x34+3*x97,x27+x97,x109,x103-x48,2*x102-x97,3*x97^2-x48', '6*z13-7,x91-x97,2*x64+x97,2*x54+3*x97,x47-2*x97,x42+2*x97,x36,2*x34-x97,x27+x97,x109,x103-x48,2*x102-x97,x97^2-x48'],
    (86,0): ['12*z13+1,x97,x91,x64,x54,x48,x42,x36,x34,x27,x14,x109,x102', '6*z13-1,x91,2*x64+x97,x54,x48,x42,x36,x34,x27,x14,x109,x102-x97,x97^2-x103', '3*z13-2,x91,2*x64+x97,2*x54+x97,x48,2*x42-x97,x36,4*x34-x97,4*x27-x97,4*x14+x97,x109,x102-x97,5*x97^2-8*x103'],
    (86,1): ['12*z13-5,x97,x91,x64,x54,x48,x42,x36,x34,x27,x14,x109,x102', '6*z13-1,x91,2*x64+x97,x54,x48,x42,x36,x34,x27,x14,x109,x102-x97,x97^2+x103', '3*z13+1,x91,2*x64+3*x97,x54+2*x97,x48,x42+x97,x36,x34,2*x27+x97,2*x14-x97,x109+2*x97,x102-2*x97,5*x97^2+2*x103'],
    (87,0): ['3*z13-2,x67,x61,3*x28-x35,2*x26+x32,3*x25-x35,x21,3*x17+2*x35,4*x35^2+9*x32', '12*z13+1,x67,x61,x35,x28,x26-x32,x25,x21,x17', '6*z13-1,x67,x61,x35,x32,x28,x25,x21,x17'],
    (87,1): ['3*z13+1,x61,2*x35+3*x67,2*x28-x67,3*x26-x32,2*x25-x67,x21,x17+x67,3*x67^2+2*x32', '12*z13-5,x67,x61,x35,x32,x28,x25,x21,x17', '6*z13-1,x67,x61,x35,x28,x26-x32,x25,x21,x17'],
}

def permutation():
    # The two substitutions preserve XY(X+Y). Their determinants act on the linear forms.
    A = S.Matrix([[0,1],[1,0]])
    B = S.Matrix([[-1,-1],[0,1]])
    orbit = [S.eye(2),A,B,A*B,B*A,A*B*A]
    out = []
    for i,cut in enumerate(BASE[0]):
        p = param(cut,list(z[4:]))
        for g0 in orbit:
            v = {}
            for a,b in zip(z[4::2],z[5::2]):
                v[a],v[b] = g0.det()*g0.T*S.Matrix([p[a],p[b]])
            ok = [j for j in (0,1,5) if all(not S.expand(S.sympify(f).xreplace(v)) for f in BASE[0][j].split(","))]
            if ok:
                out.append(dict(index=i,matrix=list(map(str,g0)),target=ok[0]))
                break
        else:
            continue
    assert len(out)==12
    return out


def simple(n,i):
    k,p,e = next(a for a in rows1(n) if a[0]=="0_"+str(i))
    pivots = ([14] if i==5 else [47]) if n==86 else ([17,25] if i==5 else [11,30])
    ops = [6] if n==86 else [4,7]
    l = I(n)
    T = [P.lie_actions(5)[j].extract(l,l) for j in ops]
    # The shear-subgroup action on the -1 layer is affine translation.
    assert all(not any(M.extract([l.index(i) for i in g(n,-1)],
                                 [l.index(i) for i in g(n,-2)+g(n,-1)])) for M in T)
    q = S.Matrix([p.get(j,0) for j in l])
    M = S.Matrix.hstack(*(m*q for m in T)).as_mutable()
    if (n,i)==(87,5):
        M[l.index(17),:] -= 2*M[l.index(28),:]
        p[17]=2*X[28]
    det = S.expand(M[[l.index(j) for j in pivots],:].det())
    assert det in (1,-1)
    extra = {a:v for a,v in e.items() if a not in pivots}
    powers,ps = cover(n,k,p|extra,list(extra.values()),SIMPLE[n,i])
    graphs = [classify(n,h) for h in ps]
    assert all(g["status"]=="arc" for g in graphs)
    return dict(n=n,index=i,determinant=str(det),powers=powers,graphs=graphs)


def compute_more():
    return dict(permutation=permutation(),simple=[simple(n,i) for n in (86,87) for i in (0,1,5)])


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--certificate",type=Path,default=DEST)
    parser.add_argument("--write",action="store_true")
    arg = parser.parse_args()
    assert __debug__
    data = json.dumps(compute(),sort_keys=True,indent=2)+"\n"
    if arg.write:
        arg.certificate.write_text(data)
    assert data==arg.certificate.read_text()
    print("PASS",arg.certificate.name)
