#!/usr/bin/env python3
"""Plane 81. Exact two-stage covers and comparisons of the remaining families."""
from argparse import ArgumentParser
from itertools import permutations, combinations_with_replacement
import json
from pathlib import Path
import sympy as S

import verify_fivefold_plane_diagonal as D
import verify_fivefold_nonvertical_e5 as E
from verify_fivefold_plane_diagonal import Q, y, W, A
from verify_fivefold_plane_pivots import point, bracket2, span, encode

DEST = D.DEST.with_name("fivefold_plane_eightyone.json")
NEG = {k:y[16+j] for j,k in enumerate(k for k in D.CASES[81][-1] if W[k][2])}
assert len(NEG) == 14
MODES = [[0,1,0,0,0], [0,0,1,0,0], [1,0,0,0,0], [0]*5]

FIRST = [
    ['y15,y14,y13,y12,y10,y9,y7,y6,y5-2*y8+y11+1',
     'y15,y14,y13,y10,y9-y12,4*y8-4*y11-3,y7,y6-y12,2*y5-2*y11-1',
     'y15,y14,y12,y10-y13,y9,4*y8-4*y11-1,y7-y13,y6,2*y5-2*y11+1',
     'y15,y14,y13,y12,y10,y9,y7,y6,4*y5-4*y8-1',
     'y15,y14,y13,y10,y9-y12,4*y8-4*y11-1,y7,y6-y12,2*y5-2*y11-1',
     'y15,y14,y12,y10-y13,y9,4*y8-4*y11+3,y7-y13,y6,2*y5-2*y11+1'],
    ['6*y15-1,y14,y12,y10-y13,2*y9-1,y8-y11,y7-y13,y6,y5-y11',
     '6*y15-1,y14,y13,y12,y10,2*y9+1,y7,y6,y5-y8',
     '6*y15-1,y14,y12,y10-y13,2*y9+1,y8-y11,y7-y13,y6,y5-y11',
     '6*y15-1,y14,y12,y11,2*y9-1,y8,y7-y10,y6,y5',
     '6*y15-1,2*y14-1,y11,y10-y13,2*y9-2*y12+1,y8,y7-y13,y6-y12+1,y5',
     '6*y15-1,2*y14-1,y13,y10,2*y9-2*y12-1,y8-y11,y7,y6-y12-1,y5-y11',
     '12*y15+1,4*y14-1,y11,y10-y13,y9-y12+1,y8,y7-y13,y6-y12+1,y5',
     '3*y15+1,y14,y11,y10-y13,2*y9-2*y12+1,y8,y7-y13,y6-y12+1,y5',
     '3*y15+1,y14,y13,y10,2*y9-2*y12-1,y8-y11,y7,y6-y12-1,y5-y11',
     '12*y15+1,4*y14-1,y13,y10,y9-y12-1,y8-y11,y7,y6-y12-1,y5-y11',
     '12*y15+1,4*y14-1,y13,y11,y10,y8,y7,y6-y9,y5',
     '3*y14-3*y15-1,y13,y11,y10,6*y9-6*y12-12*y15-1,y8,y7,3*y6-3*y12-12*y15-1,y5',
     '3*y14-3*y15-1,y13,y11,y10,6*y9-6*y12+12*y15+1,y8,y7,3*y6-3*y12+12*y15+1,y5',
     '6*y14+6*y15-1,y13,y12,y11,y10,y8,y7,y6,y5,12*y9^2-12*y15-1'],
    ['y15,y14,y13,y10,y9-y12,y8-y11,y7,y6-y12,y5-y11',
     'y15,y14,y13,y12,y10,y9,y7,y6,y5-y8',
     'y15,y14,y13,y12,y10,y9,y7,y6,y5-2*y8+y11',
     'y14+y15,y13,y12,y11,y10,y9,y7,y6,y5,y8^2-y15'],
    ['y14-y15,y7-2*y10+y13,y6-2*y9+y12,y5-2*y8+y11,y10*y12-y9*y13,y10*y11-y8*y13,y9*y11-y8*y12,y9^2-4*y8*y10-2*y9*y12+y12^2+8*y8*y13-4*y11*y13-4*y15^2',
     'y15,y14,y7-y10,y6-y9,y5-y8,y10*y12-y9*y13,y10*y11-y8*y13,y9*y11-y8*y12',
     'y14+y15,y13,y12,y11,y10,y9,y8,y7,y6,y5',
     'y15,y13,y12,y11,y10,y9,y8,y7,y6,y5'],
]
CUT = {
    ("f0", 0): "y29,y28,y27,y26,y25,y23,y22,y21,y20,y19,y18,y17,y16,2*m-1,h-1",
    ("f0", 1): "y29,y28,y27,y26,y24+2*y25,y23,y22,y21,y20,y19+y25,y18,y17,y16,2*m-1,h-2",
    ("f0", 2): "y29,y28,y27,y25,y24,y23,y22,y21,y20,y19,y18,y17,y16,m-1,2*h-1",
    ("f0", 3): "y29,y28,y27,y25,y24,y23,2*y22+y26,y21,y20,y19,y18,y17,2*y16+y26,m-2,2*h-1",
    ("f3", 0): "y29,y28,y27,y26,y25,y24,y23,y22,y19-y21,y18-y20,y17,y16,l,h,d*y21-y20",
    ("f3", 1): "y29,y27-2*y28,y26+2*y28,y25+2*y28,y24-4*y28,y23+y28,y22-y28,y21+y28,y20+6*y28,y19-2*y28,y18,y17-y28,y16-3*y28,l-3,h+1,d-2",
    ("f3", 2): "y29,y27-2*y28,y26+2*y28,y25+2*y28,y24+8*y28,y23+3*y28,y22+5*y28,y21-3*y28,y20-2*y28,y19-2*y28,y18,y17+y28,y16+y28,l-1,h+1,d-2",
    ("f3", 3): "y29,y26-2*y28,y25-y27,y24+2*y27,y23,y22+y28,y21+y28,y20-y27,y19+y27,y18,y17,y16+y28,l-1,2*h+1,d*y28-y27",
    ("f3", 4): "y28,y27+y29,y26,y25+y29,y24-2*y29,y23,y22,y21,y20-y29,y19-y29,y18-y29,y17,y16,l,2*h-1,2*d-1",
    ("f3", 5): "27*y28+2*y29,9*y27+y29,27*y26+8*y29,9*y25+5*y29,9*y24+2*y29,y23,27*y22+2*y29,27*y21-2*y29,3*y20-y29,9*y19-y29,3*y18-y29,y17,27*y16+2*y29,l,2*h+1,2*d-3",
    ("f3", 6): "27*y28-y29,9*y27-y29,27*y26+5*y29,9*y25+4*y29,9*y24+7*y29,9*y23+y29,27*y22+8*y29,27*y21-5*y29,3*y20-y29,9*y19-2*y29,3*y18-y29,27*y17+y29,27*y16+2*y29,l,h+1,d-3",
    ("f3", 7): "y28-y29,y27-y29,y26-y29,y25,y24+3*y29,y23+y29,y22+2*y29,y21+y29,y20-y29,y19,y18-y29,y17-y29,y16,l,h+1,d+1",
    ("f3", 8): "8*y28+y29,y27,4*y26+y29,2*y25+y29,2*y24+y29,y23,8*y22+y29,8*y21-y29,2*y20-y29,4*y19-y29,2*y18-y29,y17,8*y16+y29,l,2*h+1,d-2",
    ("f3", 9): "8*y28-y29,y27,4*y26+y29,2*y25+y29,2*y24+y29,8*y23+y29,4*y22+y29,4*y21-y29,4*y20-y29,8*y19-y29,4*y18-y29,16*y17+y29,y16,l,h+1,d-2",
    ("r0_0", 4): "2*y8+3,4*y5+3,y29,y27,7*y26+6*y28,y25,y24,7*y22-3*y28,7*y21-y28,y20,y19,y18,y17,7*y16-5*y28",
    ("r0_0", 5): "8*y8+7,8*y5+3,y29,y27,9*y26+10*y28,y25,y24,y23,9*y22-5*y28,9*y21+y28,y20,y19,y18,9*y16-7*y28",
    ("r0_3", 0): "4*y8+1,y29,3*y26+2*y28,3*y25+y27,3*y24-2*y27,y23,3*y22-y28,y21+y28,y20+y27,3*y19-y27,y18,y17,3*y16-y28,2*y11+5",
    ("r0_3", 1): "4*y8+1,y29,y26,3*y25+y27,3*y24-2*y27,y23,y22-y28,y21+y28,y20+y27,3*y19-y27,y18,y17,y16-y28,2*y11+5",
    ("r0_3", 5): "4*y8+3,y29,y28,y26,2*y25+y27,y24-y27,y22,y21,y20+y27,2*y19-y27,y18,y16,y11+4",
    ("r0_3", 6): "4*y8+3,y29,y27,y26+2*y28,y25,y24,y22-y28,y21,y20,y19,y18,y16-y28,y11+3",
    ("r1_1", 0): "y8,y29,y27,y26-2*y28,y25,y24,y23,y22+y28,y21+y28,y20,y19,y18,y17,y16+y28",
    ("r1_3", 0): "y7,y29,y28,y26,y25-y27,y24+2*y27,y23,y22,y21,y20-y27,y19+y27,y18,y17,y16",
    ("r1_4", 2): "2*y9-3,y7,y28,y26,2*y25+y27,y24-y27,y23,y22,y21,y20,y19-y27,2*y18-y29,y17,y16",
    ("r1_5", 2): "2*y9+3,y8,y29,y27,y26+y28,y25,y24,2*y22-y28,y21,y20,y19,y18,2*y17-y23,y16-y28",
    ("r1_11", 0): "2*y9+3,y6+1,y29,y27,y26+y28,y25,y24,2*y22-y28,y21,y20,y19,y18,2*y17-y23,y16-y28",
    ("r1_12", 0): "2*y9-3,y6-1,y28,y26,2*y25+y27,y24-y27,y23,y22,y21,y20,y19-y27,2*y18-y29,y17,y16",
    ("r2_0", 0): "y9,y8,y29,y27,y25,y24,y23,2*y22+y26,4*y21+y26+2*y28,y20,y19,y18,2*y16+y26",
    ("r2_0", 1): "y9,y8,y29,y27,y25,y24,y23,2*y22+y26,y21-y26-y28,y20,y19,y18,y16-2*y26-3*y28",
    ("r2_0", 2): "y9,y8,y29,y27,y26+2*y28,y25,y24,y22-y28,y21,y20,y19,y18,y16-y28",
    ("r2_0", 3): "y9,y8,y29,y27,y26+y28,y25,y24,2*y22-y28,y21,y20,y19,y18,y16-y28",
    ("r2_1", 0): "y8,y29,y27,y26-2*y28,y25,y24,y23,y22+y28,y21+y28,y20,y19,y18,y16+y28",
    ("r2_1", 1): "y8,y29,y27,y25,y24,y23,2*y22+y26,4*y21+y26+2*y28,y20,y19,y18,2*y16+y26,y11",
    ("r2_1", 2): "y8,y29,y27,y25,y24,y23,2*y22+y26,y21-y26-y28,y20,y19,y18,y16-2*y26-3*y28,y11",
    ("r2_1", 3): "y8,y29,y28,y27,y26,y25,y24,y22,y21,y20,y19,y18,y16",
    ("r2_1", 4): "y8,y29,y27,y26+2*y28,y25,y24,y22-y28,y21,y20,y19,y18,y16-y28,y11",
    ("r2_1", 5): "y8,y29,y27,y26+y28,y25,y24,2*y22-y28,y21,y20,y19,y18,y16-y28,y11",
    ("r2_1", 6): "y29,y27,y26+2*y28,y25,y24,y23,y22-y28,y21-y28,y20,y19,y18,y16-y28,y11-3*y8,y17*y8-y28",
    ("r2_2", 0): "y8,y5,y29,y27,y25,y24,y23,2*y22+y26,4*y21+y26+2*y28,y20,y19,y18,2*y16+y26",
    ("r2_2", 1): "y8,y5,y29,y27,y25,y24,y23,2*y22+y26,y21-y26-y28,y20,y19,y18,y16-2*y26-3*y28",
    ("r2_2", 2): "y8,y5,y29,y27,y26+2*y28,y25,y24,y22-y28,y21,y20,y19,y18,y16-y28",
    ("r2_2", 3): "y8,y5,y29,y27,y26+y28,y25,y24,2*y22-y28,y21,y20,y19,y18,y16-y28",
    ("r2_2", 4): "y5+y8,y29,y28,y27,y26,y25,y24,y23,y22,y21,y20,y19,y18,y16",
    ("r2_2", 5): "3*y5-y8,y29,y28,y27,y26,y25,y24,y22,y21,y20,y19,y18,y17,y16",
    ("r2_2", 6): "5*y5-3*y8,y29,y27,5*y26+2*y28,y25,y24,y23,5*y22-y28,5*y21-3*y28,y20,y19,y18,5*y16-3*y28,y17*y8-y28",
    ("r2_3", 0): "y8,y29,y27,y25,y24,y23,2*y22+y26,4*y21+y26+2*y28,y20,y19,y18,2*y16+y26",
    ("r2_3", 1): "y8,y29,y27,y25,y24,y23,2*y22+y26,y21-y26-y28,y20,y19,y18,y16-2*y26-3*y28",
    ("r2_3", 2): "y8,y29,y27,y26+2*y28,y25,y24,y22-y28,y21,y20,y19,y18,y16-y28",
    ("r2_3", 3): "y8,y29,y27,y26+y28,y25,y24,2*y22-y28,y21,y20,y19,y18,y16-y28",
    ("z0", 0): "y29,y26+2*y28,y25+y27,y24-2*y27,y23,y22-y28,y21-y28,y20+y27,y19-y27,y18,y17,y16-y28,y11-3",
    ("z4", 0): "y29,y25,y24-y27,y22-y26-y28,y21+y28,y20+y27,y19,y18,y16-y26-y28,3*y17*y27+y23*y27-6*y26*y28-4*y28^2,9*y26^2-4*y23*y27+12*y26*y28+4*y28^2,3*y17*y26+y23*y26+2*y17*y28-2*y23*y28",
    ("z4", 1): "y29,y26,y25,y24-y27,y22-y28,y21+y28,y20+y27,y19,y18,y17-y23,y16-y28",
    ("z4", 2): "y29,y27,y25,y24,y22-y28,y21+y28,y20,y19,y18,y16-y28,y17*y26+2*y17*y28-2*y23*y28",
    ("z4", 3): "y29,y27,y26+6*y28,y25,y24,y22-3*y28,y21+y28,y20,y19,y18,y16-3*y28",
    ("z4", 4): "y29,y27,y25,y24,y23,2*y22+y26,y21+y28,y20,y19,y18,2*y16+y26",
    ("z1", 0): "y29,y26+2*y28,y25+y27,y24-2*y27,y23,y22-y28,y21+y28,y20+3*y27,y19-y27,y18,y16-3*y28,y11-3",
    ("z1", 1): "y29,y27,3*y26+2*y28,y25,y24,3*y22+y28,3*y21-y28,y20,y19,y18,y17,3*y16-y28,3*y11-5",
    ("z2", 0): "y29,y26+2*y28,y25+y27,y24-2*y27,y23,y22-y28,y21-y28,y20+y27,y19-y27,y18,y17,y16-y28,y11-3",
    ("z6", 0): "y29,y28,y27,y26,y24,y23,y21,y20,y19,y18,y17,y16",
}

def variables(p):
    return sorted(set().union(*(f.free_symbols for f in p.values())), key=str)


def restrict(p, sub):
    return {k:g for k,f in p.items() if (g:=S.cancel(f.xreplace(sub)))}


def parse(cut):
    return [S.sympify(s) for s in cut.split(",")]


def solution(eqs, X):
    answer, = S.linsolve(eqs, X)
    sub = dict(zip(X,answer))
    # Check graph elimination even above special parameter values. The sole
    # nonconstant pivot outside the explicitly parameterized cone is y17.
    pivots = [x for x in X if sub[x] != x]
    C = S.Matrix(eqs).jacobian(pivots)
    assert C.rows >= C.cols
    I = list(C.T.rref()[1])
    det = S.factor(C[I,:].det())
    assert det and (det.is_number or (det/y[17]).cancel().is_number), (eqs,det)
    assert not any(S.cancel(f.xreplace(sub)) for f in eqs)
    return sub


def first(a, cut):
    X = sorted(Q.T, key=str)
    sub = {}
    if "^" in cut:
        t = y[9] if a == 1 else y[8]
        sub[y[15]] = t**2 - (S.Rational(1,12) if a==1 else 0)
        X.remove(y[15])
        X.remove(t)
    g = [f.xreplace(sub) for f in parse(cut)]
    sub.update(solution(g,X))
    return restrict(Q.to_euler(MODES[a]+Q.T),sub)


def graphs():
    G = list(D.graphs())
    yield "f0", G[0]
    yield "f3", G[3]
    for a in range(3):
        for j,cut in enumerate(FIRST[a]):
            yield f"r{a}_{j}", first(a,cut)
    q,k = y[8],y[11]
    for a,t in enumerate([0,(q-k)/2]):
        for b,(p,s) in enumerate([(q,0),(2*q-k,t)]):
            B = [1-a,a,0]
            g = Q.to_euler([0]*5+[f*x for f in (p,q,k) for x in B]+[s,s])
            yield f"z{2*a+b}", restrict(g,{q:S.Integer(1)})
            yield f"z{4+2*a+b}", restrict(g,{q:S.Integer(0),k:S.Integer(1)})
    for j,v in enumerate([[-1,1],[1,0]]):
        yield f"z{8+j}", restrict(Q.to_euler([0]*14+v),{})


def cover(n,p):
    cuts = [c for (m,j),c in CUT.items() if m==n]
    if not n.startswith("f"):
        # The support lies on a line if each layer is supported at a single weight.
        t = {"r0":2,"r1":0,"r2":4}.get(n[:2],None)
        ts = [W[k] for k in p if t is None or W[k][0]-W[k][1]==t]
        assert len(set(ts)) == 1
        extra = [f for k,f in p.items() if W[k]!=ts[0]]
        for w in sorted(set(W[k] for k in NEG)):
            cuts.append(D.formula(extra+[v for k,v in NEG.items() if W[k]!=w]))
    return D.cover(81,0,p|NEG,list(NEG.values()),cuts)


def mixed(n,j,p):
    cut = CUT[n,j]
    eq = parse(cut)
    X = variables(p|NEG)
    if n=="f3" and j in (0,3):
        X.remove(Q.d)
    if n in ("r2_1","r2_2") and j==6:
        X.remove(y[8])
        X.remove(y[17])
    if (n,j)==("z4",0):
        a,b,c = y[26:29]
        sub = solution(eq[:9],X)
        sub.update({y[23]:(3*a+2*c)**2/(4*b), y[17]:(3*a+2*c)*(2*c-a)/(4*b)})
    elif (n,j)==("z4",2):
        sub = solution(eq,[v for v in X if v not in (y[17],y[23],y[28])])
    else:
        sub = solution(eq,X)
    assert not any(S.cancel(f.xreplace(sub)) for f in eq)
    h = restrict(p|NEG,sub)
    assert D.spans_plane(h)
    if (n,j) in [("z4",0),("z4",2)]:
        # Polynomial parametrizations after clearing denominators by layer scaling.
        z = y[27] if j==0 else y[17]
        h = {k:S.cancel(v*z) if k in NEG else v for k,v in h.items()}
    assert not D.U.A.pair(h,h)
    return h


ARC = {
    "f0": {0:[7,46], 1:[7,46], 2:[7,31], 3:[7,31]},
    "f3": {0:[19,20], 3:[0,7,27,28,30,31,46,47],
           8:[69,85,88,89,99,104,107,116,118,119,121],
           9:[69,85,86,88,99,104,107,116,118,119,121]},
    "r0_3": {0:[31,103], 1:[31,103]},
    "r1_1": {0:[31]}, "r1_3": {0:[46]},
    "r1_4": {2:[37]}, "r1_5": {2:[4]}, "r1_11": {0:[4]}, "r1_12": {0:[37]},
    "r2_0": {j:[26] for j in range(4)},
    "r2_1": {0:[31],1:[26],2:[26],3:[24],4:[26],5:[26],6:[66]},
    "r2_2": {0:[26],1:[26],2:[26],3:[26],4:[2],5:[59,70],6:[20,33,60,63,65,96]},
    "r2_3": {j:[26] for j in range(4)},
    "z0": {0:[65,66]}, "z1": {0:[29],1:[0,5,7,17,25,42]},
    "z2": {0:[62,63,92,93]},
    "z4": {0:[31,103],1:[31,103],2:[31],3:[31],4:[31]},
    "z6": {0:[60]},
}


def entries():
    for n,p in graphs():
        for m,j in CUT:
            if m==n:
                yield (m,j),mixed(m,j,p)


def line(n,j,h):
    return D.line(h,ARC[n][j])


def transform(q,B):
    return A.pullback(5,S.diag(B,1,B.inv().T),q)


def four():
    G = list(D.graphs())
    d,h,l,m = Q.d,Q.h,Q.l,Q.m
    for j,B,s,c in [
        (1,S.Matrix([[0,1],[1,0]]),{d:1/d,h:-m/d,l:2*h},-1/d),
        (2,S.Matrix([[-1,1],[0,1]]),{d:1-d,h:h,l:-2*h-l},1)]:
        p = transform(G[j],B)
        q = restrict(G[3],s)
        assert p.keys()==q.keys() and all(not S.cancel(c*f-q[k]) for k,f in p.items())


def candidates(d,e):
    forms = [S.Matrix([a,b]).T for a,b in [(1,0),(0,1),(1,-1),(1,-e)]]
    for a,b,c,f in permutations(forms):
        x,z = a.col_join(b).T.inv()*c.T
        B = (x*a).col_join(-z*b)
        if not (B[0,:]-d*B[1,:]).col_join(f).det():
            yield B


def compare(rows):
    ds = {1:2, 2:2, 4:S.Rational(1,2), 5:S.Rational(3,2), 6:3, 7:-1}
    out = []
    for i,j in combinations_with_replacement(ds,2):
        p,q = rows["f3",i],rows["f3",j]
        for B in candidates(ds[i],ds[j]):
            m = transform(p,B)
            if m.keys()!=q.keys():
                continue
            ratios = [{q[k]/m[k] for k in q if W[k][2]==a} for a in (0,-1)]
            if all(len(v)==1 for v in ratios):
                out.append(dict(pair=[i,j],matrix=list(map(str,B)),
                                scale=[str(next(iter(v))) for v in ratios]))
    assert [v["pair"] for v in out if len(set(v["pair"]))==2] == [[4,7],[5,6]]
    from verify_fivefold_jump_plane import plane,u,v
    from verify_fivefold_mixed_triple import w
    B = S.Matrix([[0,1],[1,0]])
    left = A.pullback(5,w(0)*S.diag(B,1,B),plane(u,v))
    right = rows["r0_3",5]
    assert {k:(-1 if k in NEG else 2)*f.subs({u:1,v:-y[23]}) for k,f in left.items()} == right
    return out


def reduced(key,h):
    if key[0]=="f3":
        return restrict(h,{variables(h)[0]:S.Integer(1)})
    if key[0]=="r0_0":
        return restrict(h,dict.fromkeys(variables(h),S.Integer(1)))
    a = y[27] if key[1]==5 else y[28]
    return restrict(h,{y[17]:S.Integer(1),a:S.Integer(1)})


def shifted(q):
    # Shift two corresponds to the weight zero block for this plane.
    t = y[23]
    I = [i for i,w in enumerate(W) if w[0]+w[1]-3*w[2]==0]
    def rank(x):
        v = {i:E.F(str(f.subs(t,x))) for i,f in q.items()}
        return len(span([bracket2(v,{i:E.F(1)}) for i in I]))
    r = rank(7)
    assert all(rank(j)<=r for j in range(r+2))
    return dict(columns=I,rank=r)


def obstruction(key,q):
    g,d,J,basis,degrees,_,v = point(81,q)
    n = len(basis)
    assert g==14 and d==14+int(key[0]=="r0_3")
    expected = {("f3",2):1,("r0_0",4):1,("r0_3",6):3}.get(key,0)
    assert n==expected and d+n==126-len(J)
    obs = [J.solve(bracket2(a,b))[0] for a,b in combinations_with_replacement(basis,2)]
    assert len(span(obs))==len(obs)
    data = dict(point=encode(q),sample=encode(v),orbit=g,dimension=d,jacobi=len(J),
                shifts=degrees,normal=[encode(a) for a in basis],quadratics=len(obs))
    if key==("r0_3",6):
        assert degrees==[2,2,2]
        data["block"]=shifted(q)
    return data


HYPER = {("f3",1): "Lambda81", ("f3",4): "Upsilon", ("f3",5): "r",
         ("r0_0",4): "Theta"}


def evaluation(cols):
    result = []
    for row in cols:
        col = {}
        for (i,m),c in row.items():
            for a,r in zip((3,7,11,13,17),m):
                c *= a**r
            col[i,()] = col.get((i,()),0)+c
        result.append({i:c for i,c in col.items() if c})
    return result


def constants(key, q):
    from verify_fivefold_plane_constants import tensor_matrix, coefficients, chart, pfaffians
    import verify_fivefold_qstar_capture as K
    import flint
    typ = HYPER.get(key,"W0")
    z = restrict(q,{y[23]:S.Integer(7)})
    cols = E.orbit(E.at(z))
    if variables(q):
        cols.append(E.col(E.at({k:v.diff(y[23]) for k,v in q.items()})))
    test = E.rank(evaluation(cols),10 if typ=="W0" else 9)
    if key in (("r0_0",5),("r0_3",6)):
        V = tensor_matrix(q)
        a,b,c,_,_ = chart
        r = 3 if key[1]==6 else S.Rational(5,2)
        assert not S.expand(V[0,2]**2-4*V[0,1]*V[1,2]-(r*a*(a*c-b*b))**2)
    M = tensor_matrix(z)
    pf = pfaffians(M)
    assert any(pf)
    if typ=="Theta":
        assert not S.expand(M[0,1]*pf[3]**2+M[0,2]*pf[3]*pf[4]+M[1,2]*pf[4]**2)
    elif typ!="W0":
        a,b,c,_,_ = chart
        G = K.linear(S.Matrix([[c,-b],[b-c,b-a]]),1)
        ctx = flint.fmpq_mpoly_ctx.get(("a","b","c","d","e"))
        def poly(f):
            return ctx.from_dict({m:flint.fmpq(str(v)) for m,v in S.Poly(f,*chart).terms()})
        A0,B,C0,x,e,y0,z0,f,w,j = map(poly,coefficients(G*M*G.T))
        assert not A0 and not C0 and B
        L = B*j+e*f-e*z0-f*y0+y0*z0-x*w
        R,T,V = x*w,y0*z0,x*z0**3+y0**3*w
        if typ=="Lambda81":
            assert not (L**3+3*T*L**2-27*R*T*L+9*V*L-27*R*V+27*R*T**2)
        elif typ=="Upsilon":
            assert not (4*y0*L+3*x*z0**2)
        else:
            assert typ=="r" and not R
    return dict(intersection=typ,evaluation=test)


def compute():
    four()
    first_data = []
    for a,cuts in enumerate(FIRST):
        row = Q.to_euler(MODES[a]+Q.T)
        first_data.append(dict(cuts=cuts,powers=Q.cover(row,Q.T,[parse(c) for c in cuts])))
    rows = {}
    layers = []
    for n,p in graphs():
        entry = dict(name=n,positive=encode(p),powers=cover(n,p),pieces=[])
        for m,j in CUT:
            if m!=n:
                continue
            key = n,j
            h = mixed(n,j,p)
            rec = dict(number=j,cut=CUT[key],mixed=encode(h))
            if j in ARC.get(n,{}):
                rec.update(line(n,j,h))
            else:
                q = reduced(key,h)
                rows[key] = q
                rec.update(obstruction(key,q))
                if key not in [("f3",6),("f3",7)]:
                    rec.update(constants(key,q))
            entry["pieces"].append(rec)
        layers.append(entry)
    return dict(first=first_data,charts=layers,comparison=compare(rows))


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--certificate",type=Path,default=DEST)
    arg = parser.parse_args()
    DEST = arg.certificate
    assert __debug__
    data = json.dumps(compute(),sort_keys=True,indent=2)+"\n"
    if arg.write:
        DEST.write_text(data)
    assert data==DEST.read_text()
    print("PASS",DEST.name)
