#!/usr/bin/env python3
"""Complete the two shear planes 75 and 78 with a second, additive normalization."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import subprocess
import sympy as S

import verify_fivefold_plane_diagonal as D
import verify_fivefold_plane_shear as R
from verify_fivefold_projective_planes import W, spans_plane, action
from verify_fivefold_projective_roots import unit
from verify_fivefold_plane_regular import X
from verify_fivefold_plane_negative import span, pair as pp
from verify_fivefold_plane_pivots import (point, rank_section, encode, bracket2, lift)
from verify_intrinsic_orbit_action import pullback
import verify_fivefold_plane_comparison as C
from verify_fivefold_b_constants import chart, pfaffians
from verify_fivefold_nonvertical_e5 import F, P, symtensor, at, orbit, evaluate, rank
from verify_fivefold_quintic_local import L

DEST = D.DEST.with_name("fivefold_plane_last_shear.json")
PIVOTS = {75:[18,58,76,12,38,40,71,35,67,29],78:[78,43,73,75,12,38,40,71,36]}
FIX = {75:20,78:43}
GRAPHS = """
75,0,0;12,33;18=1,27=x12*x33
75,2,0;40,71,96;12=-x40,14=x40*x96,27=-x40*x96,29=x40*x96**2,42=-x40*x96,76=1,91=x71*x96
75,3,8;71,91,96;12=1,14=-x91/x71,20=(-x71*x96+x96)/(x71+3),27=x91/x71,29=-x91**2/x71**2,33=x96,35=4*x91*x96/(x71**2+3*x71),40=x71/2+3/2,42=(-x71*x91-3*x91)/(2*x71),60=(x71*x96-x96)/(x71+3),63=(-x71*x96-x96)/(x71+3),65=(x71*x96-x96)/(x71+3)
75,5,5;91,96;20=-x96,33=x96,40=1,42=-x91/2,60=x96,63=-x96,65=x96,71=2
75,7,0;29,33;27=-x29*x33,35=1
75,7,1;29,47;35=1
75,7,3;29,65,96;14=x29*x65/2+x29*x96/2,20=-x65/2+x96/2,27=-x29*x65/2-x29*x96/2,33=3*x65/2+x96/2,35=1,42=2*x29*x65,47=5*x29*x65/2+x29*x96/2,60=x65,63=-x65/2-x96/2,91=-3*x29*x65-x29*x96
75,7,4;29,65,96;14=x29*x65/2+x29*x96/2,20=-x65/2+x96/2,27=-2*x29*x96/3,33=x65+2*x96/3,35=1,42=2*x29*x65,47=x29*x65+x29*x96,60=x65,63=-x65/2-x96/2,91=-3*x29*x65-x29*x96
75,7,5;29,91;14=-x91,27=x91,35=1,42=x91,47=8*x91/5,67=5
75,7,6;29,91;14=x91/2,27=-x91/2,35=1,42=x91,47=x91,67=2
75,7,7;29,47,91;14=x47/2,27=-x47/2,35=1,42=5*x47/2,67=-1
75,7,8;29,91;14=-10*x91/7,27=-x91/2,35=1,42=-2*x91,47=x91,67=2/7
75,7,9;29,91;14=-x91/4,35=1,42=-x91/2,47=-x91/2,67=-2/3
75,7,10;29,91;14=-x91/4,27=-2*x91,35=1,42=-x91/2,47=-x91/2,67=2
75,7,11;29,96;35=1,67=1
75,7,15;20,29,96;14=x20*x29+x29*x96/3,27=-2*x29*x96/3,33=x96,35=1,42=2*x29*x96/3,47=4*x29*x96/3,60=x96/3,63=-2*x96/3,65=x96/3,91=-2*x29*x96
75,7,16;29,65,96;14=-x29*x65+x29*x96,20=-2*x65+x96,27=x29*x65-x29*x96,33=x96,35=1,42=2*x29*x65,47=-2*x29*x65+2*x29*x96,60=x65,63=-x65/2-x96/2,91=-3*x29*x65-x29*x96
75,7,17;47,67,96;14=x47/2,20=-3*x96/7,27=-x47/2,29=(7*x47*x67+7*x47)/(4*x96),33=x96,35=1,42=5*x47/2,60=5*x96/7,63=-6*x96/7,65=5*x96/7,91=-11*x47/2
75,7,18;29,96;14=42*x29*x96/13,20=2*x96,27=3*x29*x96/13,33=x96,35=1,42=12*x29*x96/13,47=-6*x29*x96/13,60=x96/3,63=x96,65=-3*x96,67=10/9,91=-6*x29*x96/13
75,7,19;67,91,96;14=(x67*x91+x91)/(5*x67-3),20=(-x67*x96-x96)/(x67-3),27=(-x67*x91-x91)/(5*x67-3),29=(-x67**2*x91+2*x67*x91+3*x91)/(10*x67*x96-6*x96),33=x96,35=1,42=(x67*x91+x91)/(5*x67-3),47=(2*x67*x91+2*x91)/(5*x67-3),60=(-x67*x96-x96)/(x67-3),63=(-2*x67*x96+2*x96)/(x67-3),65=(3*x67*x96-x96)/(x67-3)
75,8,0;14,29;67=1
75,8,1;29,96;14=-2*x29*x96,20=-x96,27=2*x29*x96,33=x96,42=-2*x29*x96,47=-4*x29*x96,60=-x96,63=-2*x96,65=3*x96,67=1,91=-10*x29*x96
75,8,3;29,96;14=2*x29*x96/7,20=-3*x96/7,27=-2*x29*x96/7,33=x96,42=10*x29*x96/7,47=4*x29*x96/7,60=5*x96/7,63=-6*x96/7,65=5*x96/7,67=1,91=-22*x29*x96/7
75,8,5;29,65;67=1
75,9,5;47,91,96;14=x47/2,27=-x47/2,29=1,42=x47/2
78,0,2;68,73,75;61=-x68*x73*x75,63=x68*x73,65=x68*x75,71=-x73*x75,78=1
78,0,4;68,96;20=-3*x96/7,33=x96,60=5*x96/7,63=-6*x96/7,65=5*x96/7,78=1
78,0,5;71,96;12=x71/7,20=-3*x96/5,33=x96,40=5*x71/7,60=3*x96/5,63=-4*x96/5,65=3*x96/5,78=1
78,0,6;68,75;25=-4*x68*x75**2/9,26=-4*x68*x75**3/9,28=4*x68*x75**2/9,30=-2*x68*x75**2/9,36=-4*x75**3/9,38=4*x75**2/9,40=-2*x75**2/9,60=2*x68*x75/3,61=10*x68*x75**2/9,63=-4*x68*x75/3,65=x68*x75,71=10*x75**2/9,73=-4*x75/3,78=1,96=4*x68*x75/3
78,0,7;68,75;17=-x68*x75**2/8,20=x68*x75/4,25=x68*x75**2/8,26=-x68*x75**3/16,28=x68*x75**2/4,30=-x68*x75**2/4,33=-3*x68*x75/4,36=-x75**3/8,38=x75**2/8,40=-3*x75**2/8,60=-x68*x75/4,63=-x68*x75/4,65=x68*x75/4,71=3*x75**2/8,73=-3*x75/4,78=1,96=-x68*x75/4
78,1,0;33,38,40;26=-x33*x38*x40,28=x33*x38,30=x33*x40,36=-x38*x40,43=1
78,1,2;36,40,61;17=x61,25=-x61,28=-x61,43=1,73=-1,75=-1
78,1,3;71,96;25=-x71*x96/3,26=-x71**2*x96/9,30=x71*x96/6,33=x96/2,36=-2*x71**2/9,40=x71/3,43=1,60=x96/2,61=x71*x96/2,63=-x96/2,65=x96/4,73=-1,75=1/2
78,1,4;71,96;25=-x71*x96,26=-x71**2*x96/4,33=x96,36=-x71**2/4,43=1,60=2*x96,61=x71*x96,63=-x96,65=x96,73=-1,75=1
78,2,1;38,63,71;26=x38*x63*x71,28=x38*x63,36=x38*x71,61=x63*x71,73=1
78,3,0;40,65,71;26=x40*x65*x71,30=x40*x65,36=x40*x71,61=x65*x71,75=1
78,4,0;26,61,71;12=1,17=x61/x71,25=-x61,28=(-x61*x71-x61)/(2*x71),30=(x61*x71+x61)/x71,36=x26*x71/x61,38=1/2-x71/2,40=x71+2
78,4,1;26,36,61;12=1,17=x61/5,25=-x61,28=-3*x61/5,30=6*x61/5,38=-2,40=7,71=5
78,4,2;26,61,71;12=1,17=x61/x71,25=(-x61*x71-x61)/(2*x71),28=(-x61*x71-3*x61)/(4*x71),30=(x61*x71+x61)/x71,36=x26*x71/x61,38=1/4-x71/4,40=x71+2
78,4,3;26,28,36;12=1,17=-3*x28/5,25=7*x28/5,30=-14*x28/5,38=-2/3,40=17/3,61=-11*x28/5,71=11/3
78,4,4;36,38,61;12=1,17=x61,25=-x61,26=(-x36*x38*x61-2*x36*x61)/(x38-2),28=-x38*x61-x61,30=2*x61,40=3,71=1
78,4,5;26,36,71;12=1,38=3-x71,40=x71+2
78,4,7;26,36,40,61;12=1,17=x61,25=(-x26*x40+x26-x36*x61)/(3*x36),28=(-x26*x40+x26-x36*x61)/(3*x36),30=(2*x26*x40-2*x26+2*x36*x61)/(3*x36),71=1
78,4,8;26,36,40,61;12=1,17=x61,25=-x61,28=-x61,30=(x26*x40-x26)/x36,71=1
78,4,9;26,36,61;12=1,17=x61/2,25=-x61/2,28=-x61/2,30=x61,40=3,71=2
78,4,10;30,36,71;12=1,17=x30/2,25=-x30/2,26=x30*x36/2,28=-x30/2,40=3,61=x30*x71/2
78,4,11;26,36,71;12=1,40=2*x71-1
78,4,13;26,36,96;12=1,17=3*x36*x96/14,20=-x96/7,25=-3*x36*x96/14,28=-9*x36*x96/14,30=9*x36*x96/7,33=x96,40=7/3,60=x96/7,61=15*x36*x96/14,63=-4*x96/7,65=x96/7,71=5/3
78,4,14;30,71,96;12=1,17=x30*x71/4-x30/4,20=(-x71*x96+x96)/(x71+3),25=-x30*x71/4+x30/4,26=(-x30**2*x71**2+9*x30**2)/(16*x96),28=-x30/2,33=x96,36=(-x30*x71**2+9*x30)/(8*x96),40=x71/2+3/2,60=(x71*x96-x96)/(x71+3),61=x30*x71/2,63=(-x71*x96-x96)/(x71+3),65=(x71*x96-x96)/(x71+3)
78,4,15;36,61,96;12=1,17=-x36*x96/2+x61,25=-x36*x96/2+x61,26=5*x36**2*x96/2-4*x36*x61,28=-x36*x96+x61,30=2*x36*x96-2*x61,33=x96,40=2,63=-x96/2,71=1
78,5,0;26,36;38=1,40=-1,71=-1
78,5,1;36,61;25=-x61/2,26=-x36*x61/4,28=-x61/4,30=x61,38=1,40=-4,71=-4
78,5,2;36,61;25=-x61,26=-x36*x61/2,28=-x61/2,30=x61,38=1,40=-2,71=-2
78,5,3;28,36;26=x28*x36,38=1
78,6,0;30,36,61;17=x61,25=-x61,26=x30*x36,28=-x61,40=1
78,6,1;30,36,61;17=x61,25=-x30/2,26=3*x30*x36/2-x36*x61,28=-x30/2,40=1
78,6,2;26,36;40=1,71=1/2
78,6,4;36,96;17=-x36*x96,20=-x96,25=x36*x96,26=-x36**2*x96,33=x96,40=1,60=x96,61=-2*x36*x96,63=-x96,65=x96,71=2
78,7,0;36,61;26=x36*x61,71=1
78,8,0;26,30,61;17=-2*x30/3+x61,25=x30/3-x61,28=x30/3-x61,36=1
78,8,1;25,26,61;17=x61/5,28=-3*x61/5,30=6*x61/5,36=1
78,8,2;26,30,61;17=x30-x61,25=-x30/2,28=2*x30-3*x61,36=1
78,8,3;26,30,61;17=-3*x30/2+2*x61,25=-x30/2,28=-x30/2,36=1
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
    if k == 0:
        A = R.shear(D.CASES[n][2], tuple(I))
        assert not any(A[I.index(piv[k]),:])
        assert A[I.index(FIX[n]),:] == S.eye(len(I))[I.index(piv[k]),:]
        fixed[FIX[n]] = S.Integer(0)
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
        "for(b=0;b<=2;b++){if(t==0){break;}t=reduce(t^2,J);}",
        '"SQUARE",b;',
        '}"DONE";quit;',
    ]
    p = subprocess.run(["Singular","-q"], input="\n".join(code)+"\n",
                       capture_output=True, text=True, check=True)
    out = [line.split() for line in (p.stdout+p.stderr).splitlines()
           if line and not line.startswith("//")]
    assert out[-1] == ["DONE"] and all(r[0]=="SQUARE" for r in out[:-1]), (n,k,out[:6])
    powers = [int(r[1]) for r in out[:-1]]
    assert all(j<=2 for j in powers), (n,k,powers)
    return powers


def slice(key,h):
    """Fix two additional torus parameters, retaining all remaining variables."""
    vars=sorted(set().union(*(g.free_symbols for g in h.values())),key=str)
    p=PIVOTS[key[0]][key[1]]
    idx={X[i]:i for i in h}
    a,b=next((a,b)for a,b in combinations(vars,2)if spans_plane([p,idx[a],idx[b]]))
    vals={x:S.Integer(7+11*j)for j,x in enumerate(vars)}
    q={i:S.cancel(g.xreplace({a:vals[a],b:vals[b]}))for i,g in h.items()}
    return q

# Every remaining graph (not named in these four sets) has tau >= 2.
EASY = {(75,7,1):123, (75,7,11):2}
POINT = {(75,0,0), (78,0,4), (78,1,0), (78,1,2), (78,2,1), (78,3,0), (78,4,15)}
FAMILY = (78,0,2)
# (orbit dimension, generic length)
MAXIMAL = {
    (75,7,17):(14,1), (75,8,3):(14,1),
    (78,0,5):(14,1), (78,0,6):(15,2), (78,0,7):(14,1),
    (78,4,1):(14,4), (78,4,3):(14,1), (78,4,9):(14,3), (78,4,13):(14,1),
}


def verify(key, h):
    n,k,j = key
    if key in EASY:
        i = EASY[key]
        assert i not in h and not pp(i,i)
        assert all(not pp(*sorted([i,t])) and not action()[i,t] for t in h)
        return dict(status="Euler", direction=i)
    Y,I = D.CASES[n][2:]
    v = S.Matrix([h.get(i,0) for i in I])
    sh = R.shear(Y, tuple(I))*v
    T = S.diag(*list(v))*S.Matrix([W[i] for i in I])
    assert T.to_DM().rank() == 3
    M = T.row_join(sh)
    if key not in MAXIMAL and key not in POINT and key != FAMILY:
        assert any(sh) and M.to_DM().rank() == 3
        return dict(status="higher_torus")

    g,d,J,basis,degrees,shifts,z = point(n,h)
    ans = dict(sample=encode(z), ranks=[g,d,len(J)], shifts=degrees)
    if key in MAXIMAL:
        # Full rank shows that the scalar torus is maximal. Transitivity
        # on a dense open follows from the two saturation ranks below.
        expected, length = MAXIMAL[key]
        variables = sorted(set().union(*(f.free_symbols for f in h.values())),key=str)
        assert M.to_DM().rank() == M.row_join(v.jacobian(variables)).to_DM().rank() == 4
        assert g == d == expected
        assert len(basis) == (2 if length == 4 else length-1)
        cols = [J.solve(bracket2(a,b))[0] for a,b in combinations_with_replacement(basis,2)]
        if length == 4:
            # Normal equations start with xy and y^2. The x^2 correction
            # to the image variables gives an independent cubic obstruction.
            assert degrees == [-2,2] and not cols[0] and len(span(cols)) == 2
            rem,w = J.solve({i:-c/2 for i,c in bracket2(basis[0],basis[0]).items()})
            assert not rem
            cubic = J.solve(bracket2(basis[0],w))[0]
            assert len(span(cols+[cubic])) == 3
            ans.update(correction=encode(w))
        else:
            assert len(span(cols)) == len(cols)
        return ans | dict(status="component",normal=[encode(v) for v in basis],length=length)

    q = slice(key,h)
    assert rank_section(q) == d
    if key == FAMILY:
        arc = R.transverse(q, "1,3,6,8")
        assert rank_section(q,arc[0]) == d+1
        return ans | dict(status="family_arc", section=encode(q), arc=[encode(v) for v in arc])
    assert key in POINT and g == d
    arc = lift(J,basis[0],degrees[0],shifts)
    assert arc and arc[1] == basis[0]
    curve = {0:z} | arc
    for i in range(1,2*max(curve)+1):
        out = {}
        for r in curve:
            if i-r in curve:
                L.accumulate(out,bracket2(curve[r],curve[i-r]),F(1))
        assert not out
    return ans | dict(status="point_arc",arc={str(i):encode(v) for i,v in arc.items()})


def on_graph(h, u):
    return {i:z for i,v in h.items() if (z:=S.cancel(v.xreplace(u)))}


def compare(rows):
    # Of the 25 candidate open 14-orbits, just these four can have the right
    # torus. Compare directly with the graph equations, not GIT data.
    candidates = {}
    for name,p in C.source().items():
        _,(a,b,c) = C.plane(p)
        if (2*a,2*b,2*abs(c)) == (3,1,1):
            candidates[name] = p
    assert set(candidates) == {"J4","B5","E4","q3"}
    zdata = json.loads(DEST.with_name("fivefold_omega8_small_orbits.json").read_text())
    candidates["Z2"] = {int(i):S.Rational(v) for i,v in zdata["-1"]["sample_euler"].items()}
    I = S.eye(5)
    B = I.copy()
    B[0,0], B[3,3], B[0,3], B[3,0] = 0,0,1,-1
    Z = S.Matrix([[-S.Rational(1,3),0,0,-S.Rational(3,5),0],
                  [0,-S.Rational(3,10),0,0,-1],
                  [S.Rational(1,2),0,1,-S.Rational(9,20),0],
                  [1,0,0,-S.Rational(6,5),0], [0,1,0,0,0]])
    moves = [
        ((75,8,3), "B5", B),
        ((75,7,17), "B5", B*(I+S.Rational(7,20)*unit(2,4))),
        ((78,0,5), "J4", I),
        ((78,0,7), "q3", I+4*unit(2,1)),
        ((78,4,9), "Z2", Z),
        ((78,4,13), "E4", I),
    ]
    result = {}
    for key,name,g in moves:
        p = pullback(5, g, candidates[name])
        scale = p[PIVOTS[key[0]][key[1]]]
        p = {i:S.cancel(v/scale) for i,v in p.items()}
        h = rows[key]
        u = {X[i]:p.get(i,S.S.Zero) for i,f in h.items() if f == X[i]}
        assert on_graph(h,u) == p, (key,p,u,on_graph(h,u))
        result[fmt(key)] = dict(source=name, frame=[list(map(str,row)) for row in g.tolist()],
                                divisor=str(scale), normalized=encode(p))
    return result


SETTINGS = {(78,4,1):{26:1,36:0,61:5}, (78,4,3):{26:1,36:0,28:5},
            (78,0,6):{68:1,75:3}}



def normal_forms(m, j):
    from verify_fivefold_shear_eight import normalize, coefficients
    a,b,c,d,e = chart
    delta, z = a*c-b**2, c*(b*e-c*d)
    A,B,C0,D0,E0,F0,G0,H0,I0,J0 = coefficients(normalize(m))
    assert not any([A,C0,E0,F0,H0])
    r, g, h = G0/D0, I0/D0, I0/D0-B*J0/D0**2
    w = b*c/delta
    if j == 1:
        b0, d0 = 12*c*delta, -12*delta**2/c**2
        alpha, beta, gamma = 12, 3, -S.Rational(4,27)
        r0 = -c**2*(3*delta-b**2+3*z)/(18*delta**2)
        slope = c**4/(3*delta**2)
    else:
        assert j == 3
        b0, d0 = 28*c*delta/3, 28*delta**2/c**2
        alpha, beta, gamma = 84, S.Rational(12,7), 0
        r0 = -c**2*(3*delta+3*b**2-z)/(42*delta**2)
        slope = -S.Rational(2,21)*c**4/delta**2
    assert not any(S.cancel(x) for x in [B-b0,D0-d0,r-r0,
                         h-c**5/(alpha*delta**2)-beta*w*r-gamma*w**3])
    t = S.Symbol("t")
    assert S.cancel(g.subs(d,(b*c*e-t)/c**2).diff(e)-slope) == 0
    u,v,rho,r1,h1 = S.symbols("u v rho r1 h1")
    K = alpha*(h1-beta*u*r1-gamma*u**3)
    C1 = rho*K/v**2
    delta1 = C1**2/(v*rho)
    b1 = u*delta1*rho/C1
    assert S.cancel(b1*C1/delta1-u*rho) == 0
    assert S.cancel(C1**5/(alpha*delta1**2)+beta*u*rho**3*r1+gamma*(u*rho)**3-h1*rho**3) == 0
    return list(map(str,(B,D0,G0,I0,J0)))


def stabilizer(key, row):
    from verify_intrinsic_orbit_action import lie_action
    I = D.CASES[78][3]
    sh = R.shear(D.CASES[78][2],tuple(I))*S.Matrix([row.get(i,0) for i in I])
    if key[1] == 4:
        a = 1 if key[2] == 1 else -3
        generator = a*unit(2,0)+unit(4,1)
        v = S.SparseMatrix(126,1,{(i,0):f for i,f in row.items()})
        assert not any(lie_action(5,generator)*v)
        assert 36 not in row and sh[I.index(36)]
        ids = [12,61,26]
    else:
        assert 43 not in row and sh[I.index(43)]
        ids = [78,75,68]
    assert set(ids) <= set(row) and abs(S.Matrix([W[i] for i in ids]).det()) == 2
    return ids



def constants(rows):
    result = {}
    for key,settings in SETTINGS.items():
        row = on_graph(rows[key], {X[i]:S.Integer(v) for i,v in settings.items()})
        assert len(span(orbit(at(row)))) == MAXIMAL[key][0]
        r = 10 if key[1] == 0 else 9
        data = dict(row=encode(row), minor=rank(evaluate(orbit(at(row))),r))
        data["stabilizer_indices"] = stabilizer(key,row)
        if r == 9:
            m = S.zeros(5)
            for (i,j),poly in zip(P.pairs,symtensor(row)):
                if j < 5:
                    m[i,j] = S.factor(sum(v*S.prod(x**n for x,n in zip(chart,mon))
                                           for mon,v in poly.items()))
                    m[j,i] = -m[i,j]
            p3,p4 = map(S.factor, pfaffians(m)[3:])
            assert p3 and p4 and not S.expand(m[0,1]*p3**2+m[0,2]*p3*p4+m[1,2]*p4**2)
            data["p3_p4"] = list(map(str,(p3,p4)))
            data["normal"] = normal_forms(m, key[2])
        result[fmt(key)] = data
    return result


def check():
    rows = graphs()
    assert set(MAXIMAL) | set(EASY) | POINT | {FAMILY} <= set(rows)
    status = {fmt(key):verify(key,h) for key,h in rows.items()}
    powers = {fmt([n,k]):cover(n,k,rows) for n,pivots in PIVOTS.items() for k in range(len(pivots))}
    return dict(powers=powers,graphs=status,comparison=compare(rows),constants=constants(rows))


def main():
    cli = ArgumentParser()
    cli.add_argument("--write",action="store_true")
    cli.add_argument("--certificate",type=Path,default=DEST)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    result = check()
    data = json.dumps(result,indent=2,sort_keys=True)+"\n"
    if args.write:
        args.certificate.write_text(data)
    assert args.certificate.read_text() == data
    print("Verified the two shear planes",dict(Counter(row["status"] for row in result["graphs"].values())))


if __name__ == "__main__":
    main()
