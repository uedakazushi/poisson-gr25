#!/usr/bin/env python3
"""Diagonal-centralizer planes. Verify exact covers, transverse lines and orbits."""
from argparse import ArgumentParser
import json
from functools import lru_cache
from pathlib import Path
import subprocess
import sympy as S

import verify_fivefold_binary_quartic as Q
import verify_fivefold_shear_exclusions as U
from verify_fivefold_projective_planes import CERTIFICATE as SOURCE, spans_plane, W
from verify_fivefold_torus_exhaustion import jacobi
from verify_fivefold_nonvertical_e5 import A, E, at, orbit, bracket, rank, evaluate
from verify_fivefold_jump_sextics import FRAME
from verify_fivefold_cubic_thickness import family

DEST = SOURCE.with_name("fivefold_plane_diagonal.json")
y = S.symbols("y0:32")
def kind(i, j, k, m):
    return (i == j) + (j == 0) + (abs(k) == i) + (abs(k) == j)


CASES = sorted(
    (kind(*r["plane"]), len(r["indices"]), tuple(r["plane"]), r["indices"])
    for r in json.loads(SOURCE.read_text())["planes"] if not r["excluded"]
)

CUTS = {
    (67, 0): ['4*m-1,4*h-1'],
    (67, 1): ['4*h-1,d-4*m'],
    (67, 2): ['l,4*h+1'],
    (67, 3): ['2*l-1,4*h+1'],
    (67, 4): ['y13,4*y11-1'],
    (67, 5): ['4*y11+4*y8+1'],
    (67, 6): ['y13,4*y11-1'],
    (67, 7): ['y13,4*y11+1'],
    (67, 8): ['y13,4*y11+1'],
    (67, 9): ['2*y12-1,4*y11+1'],
    (67, 10): ['y13,2*y12+1'],
    (67, 11): ['y13,2*y12+1'],
    (67, 12): ['2*y12-1,4*y11+1'],
    (67, 13): ['2*y12-1,4*y11+1'],
    (67, 14): ['2*y12-1,4*y11+1'],
    (67, 15): ['y12-1'],
    (67, 16): ['0'],
    (80, 1): ['y22,y21-y23,y20,y19,y18,y17,y16,m,h'],
    (80, 2): ['y22,y21,y20+y23,y19,y18,y17,y16,l,h'],
    (80, 3): ['y23,y22,y21,y19-y20,y18,y17,y16,l,h'],
    (80, 4): ['y23,y22,y21,y19,y18,y17,y16+y20,y13,y11'],
    (80, 5): ['4*y8+3,y22,y21-y23,y20,y19,y18,y17,y16,y11', '4*y8-1,y22,y21,y20+y23,y19,y18,y17,y16,y11'],
    (80, 6): ['y22,y21-y23,y20,y19,y18,y17,y16,y13,y11'],
    (80, 7): ['y23,y22,y21,y19,y18,y17,y16,y13,y11'],
    (80, 8): ['y22,y21,y20+y23,y19,y18,y17,y16,y13,y11'],
    (80, 10): ['y23,y22,y20,y19,y18,y17,y16,y13,y12'],
    (80, 11): ['y23,y22,y20,y19,y18,y17,y16-y21,y13,y12'],
    (80, 12): ['y23,y22,y21,y19-y20,y18,y17,y16,y12,y11'],
    (81, 4): ['y29,y28,y27,y26,y25,y24,y23,y22,y21,y19,y18,y17,y16+y20,y13,y11', 'y29,y28,y26,y25-y27,y24+2*y27,y23,y22,y21,y20-y27,y19+y27,y18,y17,y16,y13,2*y11-1', 'y29,y27-y28,y26-2*y28,y25-y28,y24+2*y28,y23,y22+y28,y21+3*y28,y20+y28,y19+y28,y18,y17-2*y28,y16-y28,y13,2*y11+1'],
    (81, 5): ['4*y8+1,y29,y27,y26-2*y28,y25,y24,y23,y22+y28,y21+y28,y20,y19,y18,y17,y16+y28', '4*y8+3,y29,y28,y27,y26,y25,y24,y23,y22,y20,y19,y18,y17+y21,y16,y11', '4*y8-1,y29,y28,y27,y26,y25,y24,y23,y22,y20,y19,y18,y17,y16,y11'],
    (81, 6): ['y29,y27,y26-2*y28,y25,y24,y23,y22+y28,y21+y28,y20,y19,y18,y17,y16+y28,y13,2*y11-1', 'y29,y28,y27,y26,y25,y24,y23,y22,y20,y19,y18,y17+y21,y16,y13,y11'],
    (81, 7): ['y29,y28,y27,y26,y25,y24,y23,y22,y20-y21,y19,y18,y17,y16,y13,y11', 'y29,y28,y26,y25-y27,y24+2*y27,y23,y22,y21,y20+y27,y19+y27,y18,y17,y16,y13,2*y11-1', 'y29,y27-y28,y26-2*y28,y25-y28,y24+2*y28,y23,y22+y28,y21+y28,y20-y28,y19+y28,y18,y17,y16+y28,y13,2*y11+1'],
    (81, 8): ['y29,y27,y26-2*y28,y25,y24,y23,y22+y28,y21+y28,y20,y19,y18,y17,y16+y28,y13,2*y11+1', 'y29,y28,y27,y26,y25,y24,y23,y22,y20,y19,y18,y17,y16,y13,y11'],
    (81, 9): ['y29,y27,y26+y28,y25,y24,2*y22-y28,y21,y20,y19,y18,2*y17-y23-y28,y16-y28,y12-2,y11+1', 'y29,y27,y26,y25,y24,y23-2*y28,y22-y28,y21+y28,y20,y19,y18,y17-2*y28,y16-y28,2*y12-3,y11+1', 'y29,y27,y26,y25,y24,y23,y22-y28,y21+y28,y20,y19,y18,y17,y16-y28,2*y12-3,2*y11+1'],
    (81, 10): ['y29,y28,y27,y26,y25,y24,y23,y22,y21,y20,y19,y18,y16-y17,y13,y12', 'y29,y27-y28,y26-2*y28,y25-y28,y24+2*y28,y23,y22+y28,y21+y28,y20-y28,y19+y28,y18,y17,y16+y28,y13,y12+1'],
    (81, 11): ['y29,y28,y27,y26,y25,y24,y23,y22,y21,y20,y19,y18,y17,y13,y12', 'y29,y28,y26,y25-y27,y24+2*y27,y23,y22,y21,y20-y27,y19+y27,y18,y17,y16,y13,y12+1'],
    (81, 12): ['y29,y28,y27,y26,y25,y24,y23,y22,y20,y19-y21,y18,y17,y16,y12,y11', 'y29,y28,y26,y25,y24+y27,y23,y22,y21,y20+y27,y19,y18,y17,y16,y12-1,y11', 'y29,y27-y28,y26,y25,y24+y28,y23+y28,y22+y28,y21+y28,y20+y28,y19,y18,y17-y28,y16-y28,y12-1,y11+1', 'y29,2*y27-9*y28,y26-y28,y25,y24,y23,y22-y28,y21+y28,2*y20+9*y28,2*y19-3*y28,y18,y17,y16-y28,2*y12-3,2*y11+1', 'y29,7*y27-9*y28,7*y26+2*y28,y25,y24,7*y23+6*y28,7*y22+2*y28,7*y21+y28,7*y20+9*y28,7*y19-3*y28,y18,7*y17-2*y28,y16-y28,2*y12-3,y11+1', 'y29,y27,y26-2*y28,y25,y24,y23,y22+y28,y21+y28,y20,y19,y18,y17,y16+y28,y12-1,2*y11+1'],
    (81, 13): ['y29,y27,y26+6*y28,y25,y24,y23+4*y28,y22-3*y28,y21+y28,y20,y19,y18,y17,y16-3*y28,4*y12-7,4*y11+3', 'y29,y27,y26+6*y28,y25,y24,y23,y22-3*y28,y21+y28,y20,y19,y18,y17-4*y28,y16-3*y28,4*y12-7,4*y11+5', 'y29,y27,y26-2*y28,y25,y24,y23,y22+3*y28,y21-3*y28,y20,y19,y18,y17,y16+y28,4*y12-5,4*y11+1', 'y29,y27-3*y28,y26+2*y28,y25+y28,y24-2*y28,y23+4*y28,y22+y28,y21+y28,y20+5*y28,y19-y28,y18,y17,y16-3*y28,4*y12-5,4*y11+3', 'y29,y27-y28,3*y26+2*y28,3*y25+y28,3*y24-2*y28,y23,3*y22-y28,3*y21+11*y28,3*y20+5*y28,3*y19-y28,y18,y17-4*y28,3*y16-5*y28,4*y12-5,4*y11+5'],
    (81, 14): ['y29,y28,y26,3*y25+y27,3*y24-2*y27,y23,y22,3*y21-8*y27,3*y20+5*y27,3*y19-y27,y18,y17,y16,4*y12-5,y11', 'y29,y27,y26+6*y28,y25,y24,y23-4*y28,y22-3*y28,y21+y28,y20,y19,y18,y17-4*y28,y16-3*y28,4*y12-7,y11+1', 'y29,y27,y26+6*y28,y25,y24,y23,y22-3*y28,y21+y28,y20,y19,y18,y17,y16-3*y28,4*y12-7,2*y11+1', 'y29,y27,y26-2*y28,y25,y24,y23+4*y28,y22+3*y28,y21-3*y28,y20,y19,y18,y17+4*y28,y16+y28,4*y12-5,y11+1', 'y29,2*y27-3*y28,y26,2*y25+y28,y24-y28,y23,y22-y28,y21+y28,2*y20+5*y28,2*y19-y28,y18,y17,y16-y28,4*y12-5,2*y11+1'],
    (81, 15): ['y29,y27-2*y28,5*y26+6*y28,5*y25+6*y28,5*y24-12*y28,5*y23+6*y28,5*y22-3*y28,5*y21+y28,5*y20+14*y28,5*y19-6*y28,y18,y17,5*y16-7*y28,4*y12-11', 'y29,y27,3*y26+10*y28,y25,y24,y23,3*y22-5*y28,3*y21-y28,y20,y19,y18,3*y17-2*y28,3*y16-5*y28,4*y12-13'],
}
ARCS = {
    (67, 0, 0) : [7] ,
    (67, 1, 0) : [0, 6] ,
    (67, 2, 0) : [29] ,
    (67, 3, 0) : [0, 6] ,
    (67, 4, 0) : [0] ,
    (67, 6, 0) : [0] ,
    (67, 7, 0) : [0] ,
    (67, 8, 0) : [0] ,
    (67, 9, 0) : [0] ,
    (67, 10, 0) : [32] ,
    (67, 11, 0) : [32] ,
    (67, 12, 0) : [0] ,
    (67, 13, 0) : [0] ,
    (67, 14, 0) : [0] ,
    (80, 1, 0) : [33, 52] ,
    (80, 2, 0) : [52] ,
    (80, 3, 0) : [49, 52] ,
    (80, 4, 0) : [18] ,
    (80, 5, 0) : [23, 40] ,
    (80, 5, 1) : [15, 40] ,
    (80, 6, 0) : [23, 40] ,
    (80, 7, 0) : [18] ,
    (80, 8, 0) : [15, 40] ,
    (80, 10, 0) : [21, 92] ,
    (80, 11, 0) : [8, 78] ,
    (80, 12, 0) : [12, 15] ,
    (81, 4, 0) : [19] ,
    (81, 4, 1) : [7, 46] ,
    (81, 4, 2) : [69, 88, 89, 107] ,
    (81, 5, 0) : [31] ,
    (81, 5, 1) : [45] ,
    (81, 5, 2) : [9, 20] ,
    (81, 6, 0) : [4] ,
    (81, 6, 1) : [45] ,
    (81, 7, 0) : [19, 20] ,
    (81, 7, 1) : [36] ,
    (81, 7, 2) : [12, 40, 41, 71] ,
    (81, 8, 0) : [4] ,
    (81, 8, 1) : [9, 20] ,
    (81, 9, 0) : [33, 60, 63, 65, 66, 96] ,
    (81, 9, 1) : [0, 31] ,
    (81, 9, 2) : [0, 31] ,
    (81, 10, 0) : [44, 45] ,
    (81, 10, 1) : [37, 38, 40, 41] ,
    (81, 11, 0) : [8, 19] ,
    (81, 11, 1) : [6, 7, 46] ,
    (81, 12, 0) : [20] ,
    (81, 12, 1) : [18, 58, 76] ,
    (81, 12, 2) : [18, 58, 59, 76] ,
    (81, 12, 5) : [0, 31] ,
    (81, 13, 0) : [0, 31] ,
    (81, 13, 1) : [0, 31] ,
    (81, 13, 2) : [19, 45, 52, 62, 77, 82, 93, 95] ,
    (81, 13, 3) : [0, 28, 30, 31, 103] ,
    (81, 13, 4) : [0, 28, 30, 31, 103] ,
    (81, 14, 0) : [0, 28, 30, 103] ,
    (81, 14, 1) : [0, 31] ,
    (81, 14, 2) : [0, 31] ,
    (81, 14, 3) : [19, 20, 33, 45, 52, 60, 62, 63, 65, 66, 77, 82, 93, 95, 96] ,
    (81, 14, 4) : [0, 28, 30, 31, 103] ,
}

def formula(seq):
    return ",".join(str(S.expand(x)).replace("**", "^") for x in seq) or "0"


@lru_cache(None)
def system(n):
    return jacobi(CASES[n][-1])


def cover(n, i, p, extra, cuts):
    vals = {Q.X[k]: p.get(k, S.S.Zero) for k in CASES[n][-1]}
    variables = sorted(set().union(*(f.free_symbols for f in p.values())), key=str)
    es = [S.expand(f.xreplace(vals)) for f in system(n)]
    polys = [S.Poly(f, *variables).clear_denoms()[1].as_expr() for f in es if f]
    unit = ",v*d*(d-1)-1" if Q.d in variables else ""
    lines = [
        f"ring r=0,({formula(variables)},v),dp;",
        "option(redSB);",
        f"ideal J=std(ideal({formula(polys)}{unit}));",
        f"ideal K=ideal({formula(extra)});",
    ]
    if (n,i)==(76,4) and any(v in variables for v in y[5:8]):
        lines.append("K=intersect(K,ideal(y5,y6,y7,y8,y9,y10,y11,y12,y13,y14,y15));")
    for c in cuts:
        lines.append(f"K=intersect(K,ideal({c}));")
    lines += [
        "K=std(K);int j;int b;poly t;",
        "for(j=1;j<=size(K);j++){",
        "t=reduce(K[j],J);",
        "for(b=1;b<=12;b++){if(t==0){break;}t=reduce(t*K[j],J);}",
        '"POWER",b;',
        '}"DONE";quit;',
    ]
    ans = subprocess.run(["Singular", "-q"], input="\n".join(lines)+"\n",
                         capture_output=True, text=True, check=True)
    out = [z.split() for z in (ans.stdout+ans.stderr).splitlines()
           if z and not z.startswith("//")]
    assert out[-1] == ["DONE"] and all(z[0]=="POWER" for z in out[:-1]), out[:6]
    powers = [int(z[1]) for z in out[:-1]]
    assert all(j<=12 for j in powers), (n,i,powers)
    return powers


def graphs():
    for name,row,variables,gs in Q.charts():
        for g in gs:
            yield Q.graph(row, variables, g)


def points(n, i, row):
    extra = [k for k in CASES[n][-1] if W[k][2]]
    p = row | {k:y[16+j] for j,k in enumerate(extra)}
    cuts = CUTS.get((n,i), [])
    X = sorted(set().union(*(v.free_symbols for v in p.values())) - {Q.d}, key=str)
    for j, cut in enumerate(cuts):
        eq = [S.sympify(v) for v in cut.split(",")]
        s, = S.linsolve(eq,X)
        sub = dict(zip(X,s))
        assert not any(S.expand(v.xreplace(sub)) for v in eq)
        pp = {k:S.expand(v.xreplace(sub)) for k,v in p.items() if v.xreplace(sub)}
        assert not U.A.pair(pp,pp)
        # Independent central scalings on the two layers.
        t = next(v for v in y[16:] if any(v in f.free_symbols for f in pp.values()))
        assert all(not w.coeff(t,2) and not w.coeff(t,1).free_symbols
                   for k,w in pp.items() if k in extra)
        yield j, {k:v.xreplace({t:S.Integer(1)}) for k,v in pp.items()}


def high():
    for i,row in enumerate(graphs()):
        for n in [67,76,80,81]:
            if n==81 and i<4:
                continue
            extra = [k for k in CASES[n][-1] if W[k][2]]
            f = {k:y[16+j] for j,k in enumerate(extra)}
            yield n,i,row|f,list(f.values()),CUTS.get((n,i),[])


def line(p, support):
    a = U.A.solve(p, support, {max(support):S.Integer(1)}, {})
    assert not U.A.pair(p,a) and not U.A.pair(a,a)
    ranks = U.rank(p,a)
    assert ranks[1]+1 == ranks[2], ranks
    return dict(ranks=ranks, arc=encode(a))


def encode(p):
    return {str(i):str(v) for i,v in p.items() if v}


LOW = {
    (67, 1): ['y15,y14,y13,y12,y10,y9,4*y8+4*y11+1,y7,y6,y5+y11', 'y15,y14,y13,y12,y10,y9,2*y8-1,y7,y6,y5+y11'],
    (67, 2): ['12*y15+1,4*y14-1,y13,y11,y10,y9+y12,y8,y7,y6+y12,y5', '3*y14-3*y15-1,y13,6*y12+12*y15+1,y11,y10,y9,y8,y7,6*y6-12*y15-1,y5', '3*y14-3*y15-1,y13,6*y12-12*y15-1,y11,y10,y9,y8,y7,6*y6+12*y15+1,y5', '6*y15-1,y14,y13,y12,y10,2*y9+1,y8+y11,y7,y6,y5+y11', '6*y15-1,y14,y12,y11,y10+y13,2*y9-1,y8,y7+y13,y6,y5', '6*y14+6*y15-1,y13,y12,y11,y10,y8,y7,y6,y5,12*y9^2-12*y15-1'],
    (67, 3): ['y15,y14,y13,y12,y10,y9,y8+y11,y7,y6,y5+y11', 'y15,y14,y13,y12,y10,y9,y8,y7,y6,y5+y11', 'y14+y15,y13,y12,y11,y10,y9,y7,y6,y5,y8^2-y15'],
    (67, 4): ['y15,y14,y10+y13,y9+y12,y8+y11,y7+y13,y6+y12,y5+y11', 'y14-y15,y10,y9,y8,y7+y13,y6+y12,y5+y11,y12^2-4*y11*y13-4*y15^2', 'y14+y15,y13,y12,y11,y10,y9,y8,y7,y6,y5', 'y15,y13,y12,y11,y10,y9,y8,y7,y6,y5'],
    (76, 1): ['y21,y20,y18,y17,y16,y15,y14,y13,y12,y10,y9,12*y8-4*y11+5,y7,y6,6*y5-2*y11+1'],
    (76, 2): ['y21,y20,y19,y17+y18,y16,3*y15-2,y14-1,y13,y12+4,y11,y10,2*y9+5,y8,y7,y6+1,y5', 'y20,y19,y18,y17,y16+y21,3*y15-2,y14-1,y13,y12-4,y11,y10,2*y9-5,y8,y7,y6-1,y5'],
    (76, 3): ['y21,y20,y18,y17,y16,y15,y14,y13,y12,y10,y9,3*y8-y11,y7,y6,3*y5-y11'],
    (76, 4): ['y17-y18,y16-y21,y15,y14,3*y10-y13,3*y9-y12,3*y8-y11,3*y7-y13,3*y6-y12,3*y5-y11,y19*y20-y18*y21,y18*y20-y21^2,y12*y20+2*y13*y21,2*y11*y20+y12*y21,y13*y19-y11*y21,y18^2-y19*y21,2*y13*y18+y12*y21,y12*y18+2*y11*y21,2*y11*y18+y12*y19,y12^2-4*y11*y13'],
}


def low_rows(n):
    J = [k for k in CASES[n][-1] if W[k][2]]
    extra = {k:y[16+j] for j,k in enumerate(J)}
    for i,mode in enumerate(([0,1,0,0,0],[0,0,1,0,0],[1,0,0,0,0],[0]*5),1):
        row = Q.to_euler(mode+list(y[5:16])) | extra
        yield i,row,list(extra.values()),LOW[n,i]


def lowpoint(n,i,j,p,cut):
    eq = [S.sympify(x) for x in cut.split(",")]
    if i==4:
        # Residual pure-square locus or one quadratic plus scalars.
        return dict(cut=cut)
    sub = {}
    X = sorted(set().union(*(f.free_symbols for f in p.values())),key=str)
    if (n,i,j)==(67,2,5):
        sub = {y[15]:y[9]**2-S.Rational(1,12)}
    if (n,i,j)==(67,3,2):
        sub = {y[15]:y[8]**2}
    fs = [S.expand(f.xreplace(sub)) for f in eq]
    free = set().union(*(v.free_symbols for v in sub.values()))
    X = [x for x in X if x not in sub and x not in free]
    s, = S.linsolve(fs, X)
    sub.update(dict(zip(X,s)))
    assert not any(S.expand(f.xreplace(sub)) for f in eq)
    v = {k:S.expand(f.xreplace(sub)) for k,f in p.items() if f.xreplace(sub)}
    assert not U.A.pair(v,v)
    if not spans_plane(v):
        return dict(cut=cut, point=encode(v), collinear=True)
    a = next(x for x in y[16:] if any(x in f.free_symbols for f in v.values()))
    v = {k:f.xreplace({a:S.Integer(1)}) for k,f in v.items()}
    ans = dict(cut=cut, point=encode(v))
    if (n,i,j)==(67,3,2):
        p0 = {k:f.xreplace({y[8]:S.Integer(1)}) for k,f in v.items()}
        u = S.Symbol("u")
        t = u-u**2
        w = u/(1-u)
        q = {38:t,12:u,15:-u-w,10:-u,16:w,3:-w,4:w,37:t*u,40:-u**2}
        assert not U.A.pair(U.A.add(p0.copy(),q),U.A.add(p0.copy(),q))
        dim = U.rank(v,{})[1]
        ranks = U.rank(p0,{k:f.diff(u).subs(u,0) for k,f in q.items()})
        assert dim==14 and ranks==[14,14,15]
        ans.update(ranks=ranks,arc=encode(q))
    else:
        supp = {(67,2,3):[2], (67,2,4):[30], (67,3,0):[5],
                (67,3,1):[3,16,24], (76,3,0):[59]}
        ans.update(line(v,supp[n,i,j]))
    return ans



def small():
    import verify_fivefold_projective_roots as R
    out = {}
    for n, supp in [(43,[5,14,17]), (46,[0,6,7])]:
        p = {i:Q.X[i] for i in CASES[n][-1]}
        assert not system(n)
        a = U.A.solve(p,supp,{max(supp):S.Integer(1)},{})
        assert not U.A.pair(p,a) and not U.A.pair(a,a)
        # Project off the freely varying coefficient space before elimination.
        J = [i for i in range(126) if i not in p]
        v = S.SparseMatrix(126,1,{(i,0):w for i,w in p.items()})
        M = S.Matrix.hstack(*(g*v for g in A.lie_actions(5)))
        b = S.SparseMatrix(126,1,{(i,0):w for i,w in a.items()})[J,:]
        d = len(p) + M[J,:].to_DM().rank()
        assert len(p) + M[J,:].row_join(b).to_DM().rank() == d+1
        out[str(n)] = dict(ranks=[M.to_DM().rank(),d,d+1],arc=encode(a))
    I = [k for k in CASES[56][-1] if W[k][2]==-1]
    J = [k for k in CASES[56][-1] if W[k][2]==1]
    blocks = R.binary(45,(1,-1,0),I)[1]["binary_forms"]
    columns = [c for b in blocks for c in b["columns"]]
    modes = [[1,0,0,1],[0,1,0,0],[1,0,0,0],[0,0,0,0,1,0]]
    out["56"] = []
    for i,m in enumerate(modes):
        p = {k:y[j+6] for j,k in enumerate(J)}
        for x,c in zip(m+list(y[len(m):6]),columns):
            for k,w in c:
                p[k] = p.get(k,0)+S.Rational(w)*x
        c = ["y13,y12,y11,y10,y9,y8,y7,y5,y4"] if i==2 else []
        powers = cover(56,i,p,list(y[6:14]),c)
        if c:
            assert not spans_plane([k for k,w in p.items() if w.subs(
                dict.fromkeys([y[4],y[5],*y[7:14]],0))])
        out["56"].append(dict(mode=m,cuts=c,powers=powers))
    return out


def hypersurface(q):
    import flint
    from verify_fivefold_jump_smooth import pfaffians, P
    z = at(q)
    p = pfaffians(z)
    chart = flint.fmpq_mpoly_ctx.get(("a","b","c","d","e")).gens()
    m = {(i,j):sum(c*S.prod(x**k for x,k in zip(chart,a)) for a,c in f.items())
         for (i,j),f in zip(P.pairs,z) if j<5}
    assert (m[0,2]**2-4*m[0,1]*m[1,2])
    assert (m[0,1]*p[3]**2 + m[0,2]*p[3]*p[4] + m[1,2]*p[4]**2)
    assert p[0]*p[4]**2 - p[1]*p[3]*p[4] + p[2]*p[3]**2


    a,b,c,e,f = chart
    A0,B,C = m[0,1],m[0,2],m[1,2]
    D,L,F,G,H,I,J = [m[i,j] for i,j in [(0,3),(0,4),(1,3),(1,4),(2,3),(2,4),(3,4)]]
    assert (B**2-4*A0*C)*J+C*(L-F)**2-B*(L-F)*(G-H)+A0*(G-H)**2
    assert A0*(-(H+G)*G+I*(L+F))+F*(B*G-C*(L+F))+D*(-B*I+C*(H+G))
    if q.get(16)==S.Rational(1,2):
        # The chart evaluation has a common root (c,-b).
        assert not (A0*c*c-B*b*c+C*b*b)
        assert not (D*c**3-(L+2*F)*c**2*b+(2*G+H)*c*b**2-I*b**3)
        assert (A0,B,C) == (-a*b*(a-b), -a*(a*c+b**2-2*b*c), -a*c*(b-c))


def checks(rows):
    hypersurface(rows[81,12,3])
    hypersurface(rows[81,12,4])
    z = rows[67,16,0]
    a = S.Symbol("a")
    B0 = S.Matrix([[1/(2*a),-1/a],[a,0]])
    B = S.diag(B0,1,B0.inv().T)
    p4 = family(S.Rational(3,2)) | {70:S.Integer(1)}
    b = A.pullback(5, FRAME*B,p4)
    for k in set(z)|set(b):
        f = S.cancel(b.get(k,0)-(8 if k==26 else S.Rational(2,3)*z.get(k,0)))
        num,den = S.fraction(f)
        assert S.rem(num,6*a**4+1,a)==0 and S.gcd(den,6*a**4+1,a)==1
    R = S.diag(S.Matrix([[1,0],[1,-1]]),1,S.Matrix([[-1,-1],[0,1]]))
    r = A.pullback(5,R,rows[81,12,3])
    assert r=={k:(-S.Rational(7,2) if W[k][2] else 1)*w
               for k,w in rows[81,12,4].items()}
    for key,t in [((67,15,0),1), ((81,15,0),S.Rational(11,4)),
                  ((81,15,1),S.Rational(13,4))]:
        assert {k:w for k,w in rows[key].items() if not W[k][2]}==Q.quartic(S.Rational(t))


def report():
    highrows = []
    rows = {}
    for n,i,p,extra,cuts in high():
        report = dict(plane=n,graph=i,powers=cover(n,i,p,extra,cuts),pieces=[])
        for j,q in points(n,i,{k:f for k,f in p.items() if not W[k][2]}):
            rec = dict(cut=cuts[j],point=encode(q))
            key = n,i,j
            if key in ARCS:
                rec.update(line(q,ARCS[key]))
            elif key==(67,5,0):
                a,b,_ = U.A.arc(n,j,q,[[9,11,21],[6]])
                ranks = U.rank(q,a)
                assert ranks==[14,15,16]
                rec.update(ranks=ranks,arc=encode(a),second=encode(b))
            else:
                assert not any(w.free_symbols for w in q.values())
                rows[key] = q
                z = at(q)
                dim = 15 if i==16 else 14
                rec.update(orbit=rank(orbit(z),dim),jacobi=rank([bracket(z,e) for e in E],126-dim),
                           evaluation=rank(evaluate(orbit(z)),9 if i==12 else 10))
            report["pieces"].append(rec)
        highrows.append(report)
    assert len(rows)==6
    checks(rows)
    low = []
    for n in (67,76):
        for i,p,x,cuts in low_rows(n):
            low.append(dict(plane=n,mode=i,powers=cover(n,i,p,x,cuts),
                            pieces=[lowpoint(n,i,j,p,c) for j,c in enumerate(cuts)]))
    return dict(high=highrows,low=low,small=small())


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--write",action="store_true")
    arg = parser.parse_args()
    data = json.dumps(report(),sort_keys=True,indent=2)+"\n"
    if arg.write:
        DEST.write_text(data)
    assert data==DEST.read_text()
    print("OK",DEST.name)
