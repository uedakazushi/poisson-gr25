#!/usr/bin/env python3
"""Shear planes. Stratify outside an affine line and certify all graph covers."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sympy as S

import verify_fivefold_plane_diagonal as D
import verify_fivefold_plane_shear as R
from verify_fivefold_projective_planes import W, spans_plane, dot, action
from verify_fivefold_plane_regular import X
from verify_fivefold_plane_negative import span, pair as pp
from verify_fivefold_nonvertical_e5 import F

from verify_intrinsic_orbit_action import lie_actions
from verify_fivefold_quintic_local import L
from functools import lru_cache
from itertools import combinations_with_replacement

DEST = D.DEST.with_name("fivefold_plane_pivots.json")
PIVOTS = {
    63: [72,37],
    65: [66,35,67],
    66: [59,66,36],
    72: [72,12,38,40,71,11,21],
    74: [8,12,38,40,71,39,46],
}
SPECIAL = (72,2,1)
GRAPHS = """

65,0,0;9,41,67;10=x67*x9,13=x67*x9,14=x67**2*x9,42=x41*x67,47=x41*x67,48=x41*x67**2,66=1
65,1,1;47,48;35=1
65,1,2;56,91;10=x56/2,13=x56/2,14=x91,15=x56/2,23=x56/2,27=x91/2,35=1,41=3*x56/2,42=2*x91,47=2*x91,48=5*x91**2/(2*x56),67=2
65,1,3;48,91;14=-10*x91/7,27=-x91/2,35=1,42=-2*x91,47=x91,67=2/7
65,1,4;48,91;14=-x91/4,35=1,42=-x91/2,47=-x91/2,67=-2/3
65,1,5;48,91;14=-x91/4,27=-2*x91,35=1,42=-x91/2,47=-x91/2,67=2
65,1,6;48,91;14=-x91,27=x91,35=1,42=x91,47=8*x91/5,67=5
65,1,7;48,91;14=x91/2,27=-x91/2,35=1,42=x91,47=x91,67=2
65,1,8;47,48,91;14=x47/2,27=-x47/2,35=1,42=5*x47/2,67=-1
65,2,0;14,48;67=1
66,0,0;8,23,66;10=-2*x23+x66*x8,13=5*x23-5*x66*x8,15=5*x23-4*x66*x8,17=-7*x23*x66+6*x66**2*x8,25=-3*x23*x66+2*x66**2*x8,28=5*x23*x66-5*x66**2*x8,30=6*x23*x66-5*x66**2*x8,32=-8*x23*x66**2+7*x66**3*x8,41=x23-x66*x8,56=11*x23-11*x66*x8,59=1,61=-11*x23*x66+11*x66**2*x8
66,0,1;8,56,66;10=2*x56-x66*x8,13=-x56,15=-x56+x66*x8,17=3*x56*x66-x66**2*x8,23=-x56+x66*x8,25=3*x56*x66-x66**2*x8,28=-x56*x66,30=-2*x56*x66+x66**2*x8,32=4*x56*x66**2-x66**3*x8,41=3*x56,59=1,61=-x56*x66
66,0,2;56,66;10=-4*x56,17=-4*x56*x66,23=2*x56,25=-6*x56*x66,30=2*x56*x66,32=-6*x56*x66**2,36=-25*x56**2/3,41=x56/3,59=1,61=-x56*x66
66,0,3;41,56,66;10=x41-x56,13=-x41+2*x56,15=-x41+2*x56,17=2*x41*x66-3*x56*x66,23=-x41/2+x56/2,25=3*x41*x66/2-3*x56*x66/2,28=-x41*x66+2*x56*x66,30=-3*x41*x66/2+5*x56*x66/2,32=5*x41*x66**2/2-7*x56*x66**2/2,59=1,61=-x56*x66
66,0,4;41,56,66;10=-2*x41,13=5*x41,15=5*x41,17=-7*x41*x66,23=x41,25=-3*x41*x66,28=5*x41*x66,30=6*x41*x66,32=-8*x41*x66**2,59=1,61=-x56*x66
66,0,5;41,66;59=1
66,1,1;30,32,61;17=-x30/2,25=x30/4-x61/2,28=x30/4-x61/2,66=1
66,1,2;30,32,61;17=-x30/2,25=-x30/2,28=-x30/2,66=1
66,2,0;8,23,30;10=-x23,15=x30*x8/x23,17=-x30,25=-x23**2/x8,32=-x23*x30/x8,36=1
66,2,1;8,23,56;10=-x23-7*x56/5,13=3*x56/5,15=x23+12*x56/5,17=(-25*x23**2-95*x23*x56-18*x56**2)/(25*x8),25=(-25*x23**2-35*x23*x56-6*x56**2)/(25*x8),28=(15*x23*x56+3*x56**2)/(25*x8),30=(25*x23**2+60*x23*x56+11*x56**2)/(25*x8),32=(-125*x23**3-475*x23**2*x56-175*x23*x56**2-17*x56**3)/(125*x8**2),36=1,41=-x56/5,61=(-5*x23*x56-x56**2)/(5*x8)
66,2,2;8,23,56;10=-x23-3*x56,13=-x56,15=x23+4*x56,17=(-x23**2-7*x23*x56-10*x56**2)/x8,25=(-x23**2-3*x23*x56+10*x56**2)/x8,28=(-x23*x56-5*x56**2)/x8,30=(x23**2+4*x23*x56-5*x56**2)/x8,32=(-x23**3-7*x23**2*x56+5*x23*x56**2+75*x56**3)/x8**2,36=1,41=3*x56,61=(-x23*x56-5*x56**2)/x8
66,2,3;25,32,61;17=x61/5,28=-3*x61/5,30=6*x61/5,36=1
66,2,4;30,32,61;17=-2*x30/3+x61,25=x30/3-x61,28=x30/3-x61,36=1
66,2,5;30,32,61;17=x30-x61,25=-x30/2,28=2*x30-3*x61,36=1
66,2,6;30,32,61;17=-3*x30/2+2*x61,25=-x30/2,28=-x30/2,36=1
66,2,7;30,32,61;15=(-x30**2+4*x30*x61+12*x61**2)/x32,17=-x30+3*x61,25=x61,28=x61,36=1
66,2,8;8,23,56;10=-x23-11*x56/9,13=7*x56/9,15=x23+4*x56/3,17=(-9*x23**2-23*x23*x56-10*x56**2)/(9*x8),25=(-27*x23**2-33*x23*x56-10*x56**2)/(27*x8),28=(63*x23*x56+35*x56**2)/(81*x8),30=(81*x23**2+108*x23*x56+35*x56**2)/(81*x8),32=(-729*x23**3-1863*x23**2*x56-1395*x23*x56**2-325*x56**3)/(729*x8**2),36=1,41=-5*x56/9,61=(-9*x23*x56-5*x56**2)/(9*x8)
66,2,9;32,56,61;10=2*x56/5,13=3*x56/5,15=3*x56/5,17=x61/5,23=-9*x56/5,25=-11*x61/5,28=-3*x61/5,30=6*x61/5,36=1,41=7*x56/5
66,2,10;41,56,61;10=x41-x56,13=-x41+2*x56,15=-x41+2*x56,17=(-2*x41*x61+3*x56*x61)/x56,23=-2*x41+x56,25=(-3*x41*x61+2*x56*x61)/x56,28=(x41*x61-2*x56*x61)/x56,30=(3*x41*x61-3*x56*x61)/x56,32=(4*x41*x61**2-4*x56*x61**2)/x56**2,36=1
66,2,11;32,56,61;10=-2*x56/3,13=-x56/9,15=-x56/9,17=5*x61/9,23=-13*x56/9,25=-7*x61/9,28=x61/9,30=14*x61/9,36=1,41=-13*x56/9
66,2,12;41,56,61;10=-2*x56/3,13=x41+4*x56/3,15=x41+4*x56/3,17=(x41*x61+2*x56*x61)/x56,23=x41,25=(3*x41*x61+2*x56*x61)/(3*x56),28=(-3*x41*x61-4*x56*x61)/(3*x56),30=(-6*x41*x61-4*x56*x61)/(3*x56),32=(-2*x41*x61**2-2*x56*x61**2)/x56**2,36=1
66,2,13;30,56,61;10=-2*x56/3,13=-x56,15=-x56,17=-x30+3*x61,23=-7*x56/3,25=-x30/2,28=x61,32=(3*x30**2-12*x61**2)/(8*x56),36=1,41=-7*x56/3
66,2,14;32,56,61;10=-2*x56,13=-x56,15=3*x56,17=5*x61,23=-x56,25=x61,28=x61,30=-2*x61,36=1,41=-x56
66,2,15;41,56,61;10=x41-x56,13=2*x41+x56,15=-x41+2*x56,17=(-2*x41*x61+3*x56*x61)/x56,23=x41,25=x61,28=(-2*x41*x61-x56*x61)/x56,30=-2*x61,32=(x41*x61**2-3*x56*x61**2)/x56**2,36=1
66,2,16;30,56,61;10=-10*x56/7,13=x56/7,15=17*x56/7,17=-x30+13*x61/7,23=-3*x56/7,25=-x30/2,28=-x61/7,32=(-49*x30**2+84*x30*x61-20*x61**2)/(112*x56),36=1,41=-3*x56/7
72,1,3;11,71,96;5=-2*x11*x96/(x71+3),12=1,20=(-x71*x96+x96)/(x71+3),33=x96,40=x71/2+3/2,60=(x71*x96-x96)/(x71+3),63=(-x71*x96-x96)/(x71+3),65=(x71*x96-x96)/(x71+3)
72,2,1;21,71,98;5=x21**2*x98*(x71-1)/2,11=x21*x71,20=x21*x98*(x71-1)/2,31=-x21**2*x98,33=x21*x98,38=1,40=x71,60=-x21*x98*(x71-1)/2,80=x98*(x71-1)/2,96=-x21*x98
72,3,2;11,96;5=-x11*x96,20=-x96,33=x96,40=1,60=x96,63=-x96,65=x96,71=2
72,5,1;31,96;5=3*x31/2,11=1,20=2*x96/3,21=-1/2,33=x96/3,60=-x96/3,63=-x96/3,65=-x96/3
74,0,0;40,59,71;8=1,12=x40-x71/3,20=2*x59*x71/3,46=x40**2-x40*x71/3,54=-2*x40*x59*x71/3,60=x40*x59-2*x59*x71/3,63=x40*x59+x59*x71/3,64=x40**2*x59-x40*x59*x71/3,65=-2*x59*x71/3,96=-x40*x59,97=-x40**2*x59+2*x40*x59*x71/3,102=-x40**2*x59-x40*x59*x71/3,103=-x40**3*x59+x40**2*x59*x71/3
74,1,3;46,64;12=1,34=x64,38=2/3,39=x46/3,40=1,54=-x64,71=-1,97=4*x64,102=x64,103=2*x46*x64
74,1,4;39,46,97;12=1,34=-x97/2,40=-3,54=-5*x97/2,64=-x97/2,71=-7,102=-5*x97/2,103=x39*x97/2+x46*x97/2
74,1,5;46,71,97;12=1,34=-x97/2,40=x71+4,54=x71*x97/2+x97,64=-x97/2,102=x71*x97/2+x97,103=x46*x97/2
74,1,6;39,71,97;12=1,34=-x97/2,38=2,40=x71+2,46=x39*x71/2+3*x39/2,54=x71*x97/2,64=-x97/2,102=x71*x97/2+x97,103=x39*x71*x97/4+5*x39*x97/4
74,1,7;71,96,97;12=1,20=(-x71*x96+x96)/(x71+3),33=x96,34=x71*x97/4+3*x97/4,40=x71/2+3/2,46=(x71**2*x97+8*x71*x97+15*x97)/(8*x96),54=x71*x97/4-x97/4,60=(x71*x96-x96)/(x71+3),63=(-x71*x96-x96)/(x71+3),64=-x97/2,65=(x71*x96-x96)/(x71+3),102=x71*x97/2+x97,103=(x71**2*x97**2+8*x71*x97**2+15*x97**2)/(16*x96)
74,3,1;46,96;20=-x96,33=x96,34=x46*x96,40=1,54=x46*x96,60=x96,63=-x96,65=x96,71=2,102=2*x46*x96,103=x46**2*x96
74,3,2;46,97,102;40=1,54=x102,71=(x102-x97)/(x102+x97),103=x102*x46+x46*x97
74,4,0;46,97;54=-x97,71=1,102=-x97,103=-2*x46*x97
74,5,1;64,96;20=2*x96/3,39=1,46=1,54=x64,60=-x96/3,63=-x96/3,65=-x96/3,97=-2*x64,102=-2*x64,103=15*x64**2/(4*x96)
74,5,2;64,103;34=-20*x64/7,39=1,46=2/7,54=-4*x64,97=-2*x64,102=-2*x64
74,5,3;97,103;34=-x97/2,39=1,46=2,54=-x97,64=-x97/2,102=x97
74,5,4;97,103;34=-x97/2,39=1,46=-2/3,54=-x97,102=-2*x97
74,5,5;97,103;34=-x97/2,39=1,46=2,54=-x97,64=4*x97,102=-2*x97
74,5,6;97,103;39=1
74,5,7;64,103;34=x64,39=1,46=5,54=-x64,97=8*x64/5,102=x64
74,5,8;97,102,103;34=-x97/2,39=1,46=-1,54=-5*x97/2,64=-x97/2
74,6,0;34,103;46=1
"""


def graphs():
    result = {}
    for row in GRAPHS.split():
        key,free,body = row.split(";")
        key = tuple(map(int,key.split(",")))
        h = {i:X[i] for i in map(int,free.split(","))}
        h.update(R.pairs(body))
        assert all(v for v in h.values()) and spans_plane(h)
        assert set().union(*(f.free_symbols for f in h.values())) == {
            X[i] for i,f in h.items() if f == X[i]
        }
        # After fixing the pivot, all graph coordinates have the expected
        # character for the torus followed by scalar renormalization.
        m = W[PIVOTS[key[0]][key[1]]]
        for i,v in h.items():
            for k in range(3):
                q = sum((W[j][k]-m[k])*X[j]*v.diff(X[j])
                        for j in h if X[j] in v.free_symbols)
                assert not S.cancel(q-(W[i][k]-m[k])*v)
        assert key not in result
        result[key] = h
    return result


def fmt(expressions):
    return ",".join(str(S.expand(f)).replace("**","^") for f in expressions) or "0"


def cover(n,k,rows):
    I = D.CASES[n][3]
    piv = PIVOTS[n]
    assert not spans_plane(set(I)-set(piv)) and set(piv) <= set(I)
    fixed = dict.fromkeys(piv[:k], S.Integer(0)) | {piv[k]:S.Integer(1)}
    ids = [j for j in I if j not in fixed]
    eq = [f.xreplace({X[i]:v for i,v in fixed.items()}) for f in D.system(n)]
    mon = [X[i]*X[j] for i,j in combinations(ids,2) if spans_plane([i,j,piv[k]])]
    code = [
        f"ring r=0,({fmt(X[i] for i in ids)},u),dp;",
        "option(redSB);",
        f"ideal J=std(ideal({fmt(eq)}));",
        f"ideal K=ideal({fmt(mon)});",
    ]
    for key,h in rows.items():
        if key[:2] != (n,k):
            continue
        assert set(h) <= set(I) and all(h.get(i,0)==v for i,v in fixed.items())
        cuts,den = [],set()
        for i in ids:
            f,g = S.cancel(X[i]-h.get(i,0)).as_numer_denom()
            if f:
                cuts.append(f)
            if g.free_symbols:
                den.add(g)
        if key == SPECIAL:
            cuts.append(X[71]**2+3)
            assert not den
        d = S.prod(sorted(den,key=str))
        formula = fmt(cuts)
        body = (f"eliminate(ideal({formula},u*({fmt([d])})-1),u)" if den
                else f"ideal({formula})")
        name = f"H{key[2]}"
        code.append(f"ideal {name}=std({body});")
        code.append(f'if(size(reduce(J,{name}))>0){{"FAIL";}}')
        code.append(f"K=intersect(K,{name});")
    code += [
        "K=std(K);int j;int b;poly t;",
        "for(j=1;j<=size(K);j++){",
        "t=reduce(K[j],J);",
        "for(b=0;b<=8;b++){if(t==0){break;}t=reduce(t^2,J);}",
        '"SQUARE",b;',
        '}"DONE";quit;',
    ]
    p = subprocess.run(["Singular","-q"], input="\n".join(code)+"\n",
                       capture_output=True, text=True, check=True)
    out = [line.split() for line in (p.stdout+p.stderr).splitlines()
           if line and not line.startswith("//")]
    assert out[-1] == ["DONE"] and all(r[0]=="SQUARE" for r in out[:-1]), (n,k,out[:6])
    powers = [int(r[1]) for r in out[:-1]]
    assert all(j<=8 for j in powers), (n,k,powers)
    return powers


@lru_cache(None)
def matrices():
    return [{(i,j):F(str(v)) for (i,j),v in M.todok().items()}for M in lie_actions(5)]
def raw(h):
    C=[]
    for M in matrices():
        v={}
        for (i,j),a in M.items():
            if j in h:v[i]=v.get(i,0)+a*h[j]
        C.append({i:a for i,a in v.items() if a})
    return C
def bracket2(p,q):
    out={}
    for i,x in p.items():
        for j,y in q.items():
            L.accumulate(out,pp(*sorted([i,j])),x*y)
    return out
def fpoint(h,vals):
    return {i:F(str(x.xreplace(vals))) for i,x in h.items()if x.xreplace(vals)}
def point(n,h):
    Xs=sorted(set().union(*(v.free_symbols for v in h.values())),key=str)
    vals={x:S.Integer(7+11*j)for j,x in enumerate(Xs)}
    if n == 74 and 96 in h and 97 in h and X[71] in vals:
        vals[X[71]] = S.Integer(11)
    z=fpoint(h,vals);assert not bracket2(z,z)
    g=raw(z)
    T=span(g+[fpoint({i:v.diff(x)for i,v in h.items()},vals)for x in Xs])
    d0=len(span(g));d=len(T)
    J=span([bracket2(z,{i:F(1)})for i in range(126)])
    Y=D.CASES[n][2];shifts=[Y[3]-dot(w,Y[:3])for w in W]
    basis=[]
    for u in J.relations:
        if T.add(u,100+len(basis))[0]:basis.append(u)
    deg=[shifts[max(u)]for u in basis]
    assert all({shifts[i] for i in u}=={r}for u,r in zip(basis,deg))
    assert len(T)+len(J)==126
    return d0,d,J,basis,deg,shifts,z
def lift(J,r,deg,shifts):
    if not deg:return
    m=max(s//deg for s in shifts)
    terms={1:r}
    for i in range(2,2*m+1):
        rhs={}
        for j in range(1,i):
            if j in terms and i-j in terms:L.accumulate(rhs,bracket2(terms[j],terms[i-j]),F(-1,2))
        if not rhs:continue
        rem,z=J.solve(rhs)
        if rem:return
        if z:terms[i]=z
    return terms
def slice(key,h):
    vars=sorted(set().union(*(g.free_symbols for g in h.values())),key=str)
    p=PIVOTS[key[0]][key[1]]
    idx={X[i]:i for i in h}
    a,b=next((a,b)for a,b in combinations(vars,2)if spans_plane([p,idx[a],idx[b]]))
    vals={x:S.Integer(7+11*j)for j,x in enumerate(vars)}
    q={i:S.cancel(g.xreplace({a:vals[a],b:vals[b]}))for i,g in h.items()}
    return q
def special(h):
    z = X[71]
    point = {i:f.xreplace({X[21]:S.Integer(1),X[98]:S.Integer(1)}) for i,f in h.items()}
    # The two conjugate graphs have a common calculation over Q[z]/(z^2+3).
    a,b = (z+1)/4,(z+5)/4
    first = {78:1,2:a,3:-b,6:-1,18:1,57:-a,58:b}
    second = {0:a/2,9:-a/2}
    def reduce(f):
        return S.rem(S.expand(f), z*z+3, z)
    data = [point, first, second]
    for k in range(1,5):
        out = {}
        for s in range(3):
            if 0 <= k-s <= 2:
                for i,x in data[s].items():
                    for j,y in data[k-s].items():
                        for t,r in pp(*sorted([i,j])).items():
                            out[t] = out.get(t,0)+S.Rational(str(r))*x*y
        assert all(not reduce(f) for f in out.values())
    v = S.SparseMatrix(126,1,{(i,0):f for i,f in point.items()})
    columns = [M*v for M in lie_actions(5)]
    columns.append(S.SparseMatrix(126,1,{(i,0):f for i,f in first.items()}))
    U = S.Matrix.hstack(*columns)
    A = U.subs(z,0)
    B = U.diff(z)
    assert not any(B.diff(z))
    T = S.Matrix.vstack(A,B)
    N = S.Matrix.vstack(-3*B,A)
    assert T[:,:15].row_join(N[:,:15]).to_DM().rank() == 28
    assert T.row_join(N).to_DM().rank() == 30
    return dict(status="conjugate_arc",ranks=[14,15])


EASY = {(65, 1, 1): 123, (65, 2, 0): 2, (66, 0, 5): 0, (66, 2, 3): 48, (66, 2, 4): 48, (66, 2, 5): 48, (66, 2, 6): 48, (74, 5, 2): 26, (74, 5, 3): 26, (74, 5, 4): 26, (74, 5, 5): 26, (74, 5, 6): 22, (74, 5, 7): 26, (74, 5, 8): 26, (74, 6, 0): 26}

REGULAR = [(74,1,7),(66, 0, 2), (66, 0, 3), (66, 2, 9), (66, 2, 11), (66, 2, 15), (66, 2, 16), (72, 1, 3), (74, 1, 4)]

QUADRATIC = [(66, 0, 0), (66, 2, 1), (66, 2, 8), (66, 2, 12), (74, 1, 5)]

POINTS = {(65, 0, 0): 0, (65, 1, 2): 0, (65, 1, 3): 0, (65, 1, 4): 0, (65, 1, 5): 1, (65, 1, 6): 0, (65, 1, 7): 0, (66, 0, 1): 0, (66, 2, 0): 0, (66, 2, 2): 0, (66, 2, 7): 0, (66, 2, 13): 0, (66, 2, 14): 0, (72, 3, 2): 1, (72, 5, 1): 0, (74, 0, 0): 0, (74, 1, 3): 1, (74, 3, 1): 1, (74, 4, 0): 3, (74, 5, 1): 0}

FAMILIES = {(65, 1, 8): '32', (66, 0, 4): '19,34,45,52,54,62,64,68,70,77,82,93,95,97:55,86,88,99,104,106,119', (66, 1, 2): '5', (66, 2, 10): '19,34,39,45,46,52,54,62,64,77,82,93,95,97:50,55,86,88,99,104,106,108,113,119:122', (74, 1, 6): '19,37,45,51,52,53,62,77,82,83,93,94:44,49,50,69,74,81,89,92,100,106,107,108,112:55,86,88,99,104,105,119:110'}

def rank_section(q, extra=None):
    variables = sorted(set().union(*(g.free_symbols for g in q.values())), key=str)
    v = S.SparseMatrix(126,1,{(i,0):f for i,f in q.items()})
    cols = [M*v for M in lie_actions(5)]
    cols.extend(v.diff(x) for x in variables)
    if extra:
        cols.append(S.SparseMatrix(126,1,{(i,0):f for i,f in extra.items()}))
    return S.Matrix.hstack(*cols).to_DM().rank()


def encode(t):
    return {str(i):str(f) for i,f in t.items() if f}


TAU_ONE = {(66,0,0), (66,2,1), (66,2,8), (66,2,9), (66,2,11), (66,2,16), (74,1,4)}
HIGHER = (set(REGULAR+QUADRATIC) | {(66,1,1),(74,3,2)}) - TAU_ONE


def centralizer(key,h):
    n = key[0]
    Y,I = D.CASES[n][2:]
    C = S.Matrix([h.get(i,0) for i in I])
    sh = R.shear(Y,tuple(I))*C
    T = S.diag(*list(C))*S.Matrix([W[i] for i in I])
    assert any(sh) and T.to_DM().rank() == 3
    M = T.row_join(sh)
    variables = sorted(set().union(*(v.free_symbols for v in h.values())),key=str)
    if key in TAU_ONE:
        assert len(variables) == 3 and M.to_DM().rank() == 4
        assert M.row_join(C.jacobian(variables)).to_DM().rank() == 4
    else:
        assert M.to_DM().rank() == 3



def verify(key, h):
    n,k,j = key
    if key == SPECIAL:
        assert spans_plane([38,21,98])
        return special(h)
    if key in EASY:
        i = EASY[key]
        assert i not in h and not pp(i,i)
        assert all(not pp(*sorted([i,t])) and not action()[i,t] for t in h)
        return dict(status="Euler", direction=i)

    if key in TAU_ONE or key in HIGHER:
        centralizer(key,h)
        if key in HIGHER:
            return dict(status="higher_torus")
    g,d,J,basis,degrees,shifts,z = point(n,h)
    ans = dict(sample=encode(z), ranks=[g,d,len(J)], shifts=degrees)
    if key in REGULAR:
        assert g <= d == 14 and not basis
        return ans | dict(status="regular")
    if key in QUADRATIC:
        assert d == 14 and len(basis) in (1,2)
        # Independence in the cokernel forces all normal quadratics.
        cols = [J.solve(bracket2(u,v))[0] for u,v in combinations_with_replacement(basis,2)]
        assert len(span(cols)) == len(cols)
        return ans | dict(status="component",normal=[encode(v) for v in basis])

    q = slice(key,h)
    assert rank_section(q) == d
    ans.update(section=encode(q))
    if key in POINTS:
        idx = POINTS[key]
        assert g == d
        arc = lift(J,basis[idx],degrees[idx],shifts)
        assert arc and arc[1] == basis[idx]
        # Recheck even the equations outside the range of shifts.
        curve = {0:z} | arc
        for i in range(1,2*max(curve)+1):
            out = {}
            for r in curve:
                if i-r in curve:
                    L.accumulate(out,bracket2(curve[r],curve[i-r]),F(1))
            assert not out
        return ans | dict(status="point_arc",arc={str(i):encode(v) for i,v in arc.items()})
    if key in FAMILIES:
        curve = R.transverse(q,FAMILIES[key])
        assert rank_section(q,curve[0]) == d+1
        return ans | dict(status="family_arc",arc=[encode(v) for v in curve])
    raise AssertionError(key)


def check():
    rows = graphs()
    assert TAU_ONE | HIGHER <= set(rows)
    powers, status = {}, {}
    for n,pivots in PIVOTS.items():
        for k in range(len(pivots)):
            powers[f"{n},{k}"] = cover(n,k,rows)
        for key,h in rows.items():
            if key[0] != n:
                continue
            outcome = verify(key,h)
            status[",".join(map(str,key))] = outcome
    return dict(powers=powers, graphs=status)


def main():
    cli = ArgumentParser()
    cli.add_argument("--write",action="store_true")
    cli.add_argument("--certificate",type=Path,default=DEST)
    args = cli.parse_args()
    result = check()
    data = json.dumps(result,indent=2,sort_keys=True)+"\n"
    if args.write:
        args.certificate.write_text(data)
    assert args.certificate.read_text() == data
    print("Verified five shear planes:",dict(Counter(row["status"] for row in result["graphs"].values())))


if __name__ == "__main__":
    main()
