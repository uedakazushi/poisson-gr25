#!/usr/bin/env python3
"""The seventeen nonregular planes with normal (i,0,k), 0<|k|!=i."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from functools import lru_cache
import json
import re
import subprocess

import sympy as S
import verify_fivefold_projective_roots as R
import verify_fivefold_plane_regular as M
from verify_fivefold_shear_exclusions import X
from verify_fivefold_projective_planes import W, spans_plane
from verify_fivefold_torus_exhaustion import jacobi
from verify_fivefold_mixed_triple import w

DEST = M.CERTIFICATE.with_name("fivefold_plane_axis.json")
A = M.A


def cases_list():
    def kind(i, j, k, m):
        return (i == j) + (j == 0) + (abs(k) == i) + (abs(k) == j)

    data = json.loads(M.P.CERTIFICATE.read_text())
    all_cases = sorted(
        (kind(*r["plane"]), len(r["indices"]), tuple(r["plane"]), r["indices"])
        for r in data["planes"]
        if not r["excluded"]
    )
    return {n: r for n, r in enumerate(all_cases) if r[0] == 1 and r[2][1] == 0}


cases = cases_list()


@lru_cache(None)
def blocks(I):
    root = R.unit(1, 4)
    e, f = R.restriction(I, root.T), R.restriction(I, root)
    h = e * f - f * e
    C, D = [], []
    for m in range(3, -1, -1):
        for v in e.col_join(h - m * S.eye(len(I))).nullspace():
            C.append(v)
            for j in range(m):
                C.append(f * C[-1] / (m - j))
            D.append(m)
    basis = S.Matrix.hstack(*C)
    assert (
        basis.is_square
        and basis.det()
        and not (h - S.diag(*(W[i][1] for i in I))).todok()
    )
    return D, basis


def groups(n):
    I = cases[n][-1]
    return [tuple(i for i in I if W[i][0] == a) for a in sorted({W[i][0] for i in I})]


first = {
    41: [1],
    42: [0],
    44: [0],
    47: [0],
    48: [1],
    50: [0],
    53: [2, 0],
    58: [1],
    59: [1],
    60: [0],
    61: [1],
    64: [0],
    68: [1, 0],
    69: [0],
    70: [1, 0],
    73: [0, 1],
    79: [0, 1],
}


def slices(n):
    G = groups(n)
    sub = {}
    for k in first[n]:
        I = G[k]
        D, C = blocks(I)
        v = S.zeros(len(I), 1)
        t = 0
        for ix, m in enumerate(D):
            if m == 0:
                break
            for a in range(m + 1 + t, len(I)):
                v[a] = X[I[a]]
            for vals in [[1], [0, 1], [0, 1, -1]][:m]:
                for j in range(m + 1):
                    v[t + j] = vals[j] if j < len(vals) else 0
                u = {**sub, **{X[i]: w for i, w in zip(I, C * v)}}
                yield (k, ix, len(vals)), u
            for j in range(m + 1):
                v[t + j] = 0
            t += m + 1
        if t < len(I) and k == first[n][-1]:
            yield (k, ix, 0), {**sub, **{X[i]: w for i, w in zip(I, C * v)}}
        sub.update({X[i]: w for i, w in zip(I, C * v)})


def prep(n):
    I = cases[n][-1]
    eq = jacobi(I)
    xs = tuple(X[i] for i in I)
    for s, (desc, sub) in enumerate(slices(n)):
        es = [z for f in eq if (z := S.expand(f.xreplace(sub)))]
        p = [x.xreplace(sub) for x in xs]
        while any(S.total_degree(f) <= 1 for f in es):
            lin = [f for f in es if S.total_degree(f) <= 1]
            if any(not f.free_symbols for f in lin):
                break
            sol = list(S.linsolve(lin, xs))
            if not sol:
                break
            u = dict(zip(xs, sol[0]))
            p = [x.xreplace(u) for x in p]
            es = [z for f in es if (z := S.expand(f.xreplace(u)))]
        v = sorted(set().union(*(x.free_symbols for x in p)), key=str)
        yield s, desc, {i: y for i, y in zip(I, p) if y}, es, v


# Auxiliary data: (plane, slice, graph), dependent variables, additional
# specializations, arc supports or M (maximal) / ? (not decided).
GRAPHS = """
41_0_0;;22=1,29=1,31=1;7
42_0_0;;1=1,22=1,5=1;11,21
44_0_0;16=-x24-2*x57;57=1,7=1;41
44_0_1;16=2*x24-x57;57=1,7=1;9,11,21:6
50_0_0;16=-x24,3=0,66=0,75=1,80=0,87=0,98=0;57=1,7=1;9
50_2_0;;57=1,7=1;9
53_0_0;25=-x28/2+x30/2+x61/2,67=0,103=-3*x28**2/2+7*x28*x30/2+2*x28*x61-x30**2-3*x30*x61/2-x61**2/2,48=-3*x11*x28/2+x11*x30/2+x11*x61/2+x21*x30-2*x21*x61;;?
53_0_1;28=-x30/2,67=0,103=-5*x25*x30/2-x25*x61-5*x30**2/4-x30*x61/2,48=x11*x25+x11*x30/2+x21*x30-2*x21*x61;;7,14,36,42:6,39
53_0_2;25=3*x28-3*x30-4*x61,103=4*x21*x67+16*x28**2-14*x28*x30-24*x28*x61-x30**2+2*x30*x61+4*x61**2,11=(-6*x21*x67-14*x28**2+7*x28*x30+18*x28*x61+7*x30**2+9*x30*x61)/(2*x67),48=(-12*x21*x28*x67+20*x21*x30*x67+20*x21*x61*x67-28*x28**3+56*x28**2*x30+92*x28**2*x61-7*x28*x30**2-64*x28*x30*x61-72*x28*x61**2-21*x30**3-55*x30**2*x61-36*x30*x61**2)/(2*x67);;?
53_1_0;25=(-x11*x30-x21*x30+2*x21*x61)/(2*x11),28=(-x11*x30+x21*x30-2*x21*x61)/(2*x11),35=(x21*x30**2-4*x21*x30*x61+4*x21*x61**2)/(4*x11**2),67=(-2*x17*x30+4*x17*x61+x30**2-2*x30*x61)/(4*x11);;?
53_1_1;17=(-2*x11*x28-x11*x61+x21*x30-2*x21*x61)/x11,25=(x11*x28-x21*x30+2*x21*x61)/x11,35=(x21*x30**2-4*x21*x30*x61+4*x21*x61**2)/(4*x11**2),67=(4*x11*x28*x30-8*x11*x28*x61+x11*x30**2-4*x11*x61**2-2*x21*x30**2+8*x21*x30*x61-8*x21*x61**2)/(4*x11**2);;?
53_1_2;17=x30-x61,25=(x11*x28-x21*x30+2*x21*x61)/x11,35=(-4*x11*x28**2-4*x11*x28*x30-x11*x30**2+4*x21*x28*x30-8*x21*x28*x61+2*x21*x30**2-4*x21*x30*x61)/(4*x11*x21),67=(4*x11*x28**2+4*x11*x28*x30+x11*x30**2-4*x21*x28*x30+8*x21*x28*x61-2*x21*x30**2+4*x21*x30*x61)/(4*x21**2);;?
53_1_3;35=0,28=-x30/2,25=-x30/2,21=0;;14
53_1_4;35=0,25=x28,21=0,17=-2*x28-x61;;?
58_0_0;101=x94,108=0,24=-2*x66,46=x94/x66,53=x94,57=x66,83=-2*x94;66=1,94=1;15
58_0_2;101=0,108=0,24=0,46=2*x94/x66,53=0,57=x66/2,83=-2*x94;66=1,94=1;66,108
58_0_3;101=0,108=0,24=0,46=-x83/x66,53=0,57=0,94=0;66=1,83=1;66,108
61_0_5;20=x70/3,23=0,33=x70/3,41=0,56=-x70,60=0,63=-x70,65=0,96=0;70=1,78=1;73
69_0_2;10=-2*x56,113=1,123=0,13=x56,15=3*x56,20=2*x96,23=x56,33=x96,41=x56,6=x56**2/x96,60=0,63=x96,65=-3*x96,70=0;56=1,96=1;37,44,49,81,92,112
70_0_0;102=0,109=0,14=0,24=-x27/x36,34=0,42=0,47=0,54=0,57=0,64=0,66=0,91=0,97=0;27=1,36=1;12
70_0_2;102=0,109=0,14=0,24=-x66/2,27=-x91/2,34=0,36=-x91/x66,42=-x91,47=0,54=0,57=x66,64=0,97=0;66=1,91=1;12
70_0_3;102=0,109=0,14=-x91,24=-x66,27=0,34=0,36=-x91/x66,42=-x91,47=0,54=0,57=x66,64=0,97=0;66=1,91=1;12
70_0_4;102=0,109=0,14=-x42/2-x91/2,24=0,27=x42/2+x91/2,34=0,47=2*x91,54=0,57=0,64=0,66=0,97=0;36=1,91=1;2,32
70_0_5;102=0,109=0,14=x91,24=0,27=-x91,34=0,47=2*x91,54=0,57=0,64=0,66=0,97=0;36=1,91=1;21
70_0_6;102=0,109=0,14=x91/3,24=0,27=-x91/3,34=0,36=-x91/x66,42=-x91/3,47=2*x91/3,54=0,57=x66/3,64=0,97=0;66=1,91=1;12
70_0_8;102=0,109=0,14=x91,24=0,27=-x91,34=0,42=x91,47=2*x91,54=0,57=-x66,64=0,97=0;66=1,91=1;12
70_0_9;102=0,109=0,14=-x91,24=0,27=x91,34=0,42=x91,47=2*x91,54=0,57=-x66,64=0,97=0;66=1,91=1;12
70_1_0;102=0,109=0,14=x91,24=0,27=-x91,34=0,42=-x91,47=2*x91,54=0,57=1/2,64=0,66=1,97=0;36=1,91=1;41
70_1_11;102=0,109=0,14=0,24=0,27=0,34=0,36=0,42=x91,47=0,57=0,64=0,66=1/2,97=0;54=1,91=1;22,29
70_1_12;102=0,109=0,14=0,24=0,27=0,34=0,36=0,42=0,57=0,64=0,66=1/2,91=0,97=0;47=1,54=1;41
70_1_13;102=-x54,109=0,14=0,24=0,27=0,34=0,36=0,42=0,47=0,57=0,64=0,66=-1/2,97=0;54=1,91=1;29,31
70_1_14;102=3*x97/2,109=0,14=-x91,24=-1/2,27=-x91,34=x97/2,36=0,42=-3*x91,47=2*x91,54=5*x97/2,57=3/4,64=-x97/2,66=3/4;91=1,97=1;11,48
70_1_15;102=-x97/2,109=0,14=0,24=0,27=0,34=-x97/2,42=0,47=0,54=-7*x97/2,57=1/4,64=-x97/2,66=5/4,91=0;36=1,97=1;M
70_1_19;102=-x97/2,14=0,24=0,27=0,34=-x97/2,36=0,42=0,47=0,54=-x97/2,57=-1/2,64=-x97/2,66=-1,91=0;109=1,97=1;96
70_1_22;102=0,109=0,14=0,24=0,27=0,34=0,36=0,42=0,47=0,54=0,57=0,64=0,66=-1/2;91=1,97=1;95
70_1_24;102=-3*x97/2,109=0,14=-x91/5,24=1/2,27=-x91/5,34=-x97/2,36=0,42=-3*x91/5,47=-2*x91/5,54=-x97/2,57=-3/4,64=x97/2,66=-3/4;91=1,97=1;19,45,52,62,77,82,93,95
70_1_6;102=0,14=x91/7,24=0,27=-x91/7,34=0,36=0,42=-x91/7,47=2*x91/7,54=0,57=-1/4,64=0,66=-5/4,97=0;109=1,91=1;M
70_2_5;102=x91/2,109=0,42=x91/2,47=0,54=-x91/2,64=0,97=0;66=1,91=1;7
70_2_6;102=x91/2,109=0,42=-x91/2,47=0,54=x91/2,64=0,97=0;66=1,91=1;7
70_3_5;102=5/12,109=x97/2,42=1/4,47=-x97/2,54=-1/4,64=x97/2,91=5/6;66=1,97=1;109
70_3_7;102=-1/3,109=x97/2,42=0,47=x97/2,54=0,64=-x97/2,91=-2/3;66=1,97=1;31
70_4_14;102=1/3-x97/2,109=x97/2,42=1/6-x97/2,47=x97/2-1/6,54=x97/2-1/6,64=1/6-x97/2,91=2/3-x97;66=1;22,31
70_4_15;102=x91/2,109=5/12,42=-x91/2-1/3,47=1/4,54=x91/2+1/3,64=-1/4,97=5/6;66=1;22,31
70_4_16;102=-1/3,109=x97/2,42=0,47=x97/2-1/6,54=0,64=1/6-x97/2,91=-2/3;66=1;31
70_4_17;102=x91/2,109=-1/3,42=x91/2-1/6,47=0,54=1/6-x91/2,64=0,97=-2/3;66=1;22
70_4_18;102=5/12,109=x97/2,42=1/4,47=-x97/2-1/3,54=-1/4,64=x97/2+1/3,91=5/6;66=1;22,31
70_4_19;102=-x97/2-5/12,109=x97/2,42=x97/2+1/12,47=-x97/2-1/3,54=-x97/2-1/12,64=x97/2+1/3,91=-x97-5/6;66=1;22,31
73_0_0;10=0,117=x41/x6,13=0,15=0,2=0,20=0,23=0,33=0,56=0,60=0,63=0,65=0,70=0,90=0,96=0;41=1,6=1;40
73_0_1;10=0,117=0,13=0,2=0,20=0,23=0,33=0,41=0,56=0,60=0,63=0,65=0,70=0,90=0,96=0;15=1,6=1;11
73_0_2;10=4*x56,117=0,13=2*x56,15=x56/3,2=-25*x56**2/3,20=0,23=0,33=0,41=0,60=0,63=0,65=0,70=0,90=0,96=0;56=1,6=1;M
73_0_3;10=x41-x56,117=0,13=x41/2-x56/2,15=-x41+2*x56,2=0,20=0,23=x41,33=0,60=0,63=0,65=0,70=0,90=0,96=0;56=1,6=1;M
73_0_4;10=2*x41/5,117=0,13=x41/5,15=x41/5,2=0,20=0,23=x41,33=0,60=0,63=0,65=0,70=0,90=0,96=0;6=1,41=1;1,12,19,38,45,52,62,77,82,93,95:11,17,21,25,28,30,44,49,61,74,81:14,27,34,36,42,47,54,64,85,91,97,102,116,118:26,32,39,46,51,53,83,94,101,115:29,50,105,113,123:48,103,122
73_1_8;117=0,13=0,15=0,2=0,20=0,23=0,33=0,41=0,56=0,6=0,63=0,65=0,70=0,90=1/2,96=0;10=1,60=1;0,8
73_1_9;10=0,117=0,15=0,2=0,20=0,23=0,33=0,41=0,56=0,6=0,60=0,65=0,70=0,90=-1/2,96=0;13=1,63=1;1,12
73_2_0;20=x70,23=0,33=x70,41=0,56=3*x70,60=0,63=x70,65=0,96=0;2=1,70=1;11,37
73_2_1;20=0,23=0,33=0,41=0,56=0,60=0,65=0,70=0,96=0;2=1,63=1;0
73_2_2;20=0,23=0,41=0,56=0,60=0,63=0,65=0,70=0,96=0;2=1,33=1;0
73_2_3;20=5*x70/3,23=0,33=5*x70/3,41=0,56=3*x70,60=0,63=3*x70,65=0,96=0;2=1,70=1;13,15,23,41
73_2_4;20=3*x70,23=0,33=-x70,41=0,56=3*x70,60=0,63=3*x70,65=0,96=0;2=1,70=1;22,40
79_0_10;10=-x41/3,101=0,106=0,108=0,13=x41,15=x41/3,20=2*x96/3,23=0,33=0,53=1,56=0,6=2*x41**2/(3*x96),60=-x96/3,63=-x96/3,65=-x96/3,70=0,94=0;41=1,96=1;37,44,74,81,92,112
79_0_2;101=0,106=0,108=0,13=0,15=0,20=0,23=0,33=0,41=0,53=0,56=0,60=0,63=0,65=0,70=0,94=0,96=0;10=1,6=1;26
79_0_3;10=x41,101=0,106=0,108=0,13=-x41,15=-x41,20=0,23=-2*x41,33=0,53=-1,56=0,60=0,63=0,65=0,70=0,94=0,96=0;41=1,6=1;2,26
79_0_4;10=-x41/2,101=0,106=0,108=0,13=x41/2,15=-x41/4,20=0,23=-x41/2,33=0,53=1/2,56=0,60=0,63=0,65=0,70=0,94=0,96=0;41=1,6=1;26
79_0_5;10=-x41,101=0,106=0,108=0,13=x41,15=-x41,20=0,23=-x41,33=0,53=2/3,56=0,60=0,63=0,65=0,70=0,94=0,96=0;41=1,6=1;26
79_0_6;10=-2*x56/5,101=(2*x53*x56-4*x56)/(5*x6),106=(x53*x56-2*x56)/(5*x6),108=(-x53*x56+2*x56)/(5*x6),13=-x56/5,15=7*x56/5,20=0,23=3*x56/5,33=0,41=3*x56/5,60=0,63=0,65=0,70=0,94=0,96=0;53=1,56=1,6=1;72,115
79_0_7;10=-x41/2-x56/2,101=0,106=0,108=0,13=2*x41+x56,15=2*x41+x56,20=0,23=x41,33=0,53=2,60=0,63=0,65=0,70=0,94=0,96=0;56=1,6=1;12,19,38,40,45,52,62,77,82,93,95:37,44,49,74,81,92:111,116,121:115
79_0_8;10=x41-x56,101=0,106=0,108=0,13=-7*x41+4*x56,15=-x41+2*x56,20=0,23=x41,33=0,53=2,60=0,63=0,65=0,70=0,94=0,96=0;56=1,6=1;12,19,38,40,45,52,62,77,82,93,95:37,44,49,74,81,92:111,116,121:115
79_0_9;10=-x56/2,101=(-x53*x56+2*x56)/x6,106=(x53*x56-2*x56)/(2*x6),108=(-x53*x56+2*x56)/(4*x6),13=x56,15=x56,20=0,23=0,33=0,41=0,60=0,63=0,65=0,70=0,94=0,96=0;6=1,53=3,56=1;9,12,19,38,40,45,50,62,77,82,105,123:8,18,37,44,49,55,58,74,76,81,86,88,92,99,112,119:43,73,75,85,111,116,118,121:72,79,84,115,117,124:78,114,120
79_1_2;10=0,101=0,106=-1/2,108=0,15=0,23=0,33=0,41=0,56=0,6=0,60=0,63=0,65=0,70=0,83=0,96=0;13=1,20=1;9,38
79_1_6;10=0,101=0,106=1/2,108=0,13=0,15=0,20=0,23=0,33=0,41=0,6=0,63=0,65=0,70=0,83=0,96=0;56=1,60=1;74
79_2_1;10=-2*x56/3,101=0,106=x56/(3*x6),108=-x56/(3*x6),13=x56/3,15=5*x56/3,20=0,23=x56/3,33=0,41=x56/3,60=0,63=0,65=0,70=0,96=0;56=1,6=1;12,40,71
79_2_2;10=0,101=0,106=0,108=0,13=0,20=0,23=0,33=0,41=0,56=0,60=0,63=0,65=0,70=0,96=0;15=1,6=1;2
79_2_4;10=0,101=-2*x108,106=x108,13=0,20=0,23=0,33=0,41=0,56=0,6=0,60=0,63=0,65=0,70=0,96=0;108=1,15=1;26
79_2_5;10=0,101=-2*x56/x6,106=x56/x6,108=x56/x6,13=x56,15=x56,20=0,23=-x56,33=0,41=x56,60=0,63=0,65=0,70=0,96=0;56=1,6=1;37
79_2_6;10=-2*x56/7,101=-6*x56/(7*x6),106=3*x56/(7*x6),108=-x56/(7*x6),13=5*x56/7,15=5*x56/7,20=0,23=x56/7,33=0,41=x56/7,60=0,63=0,65=0,70=0,96=0;56=1,6=1;12,38,40,50:37
"""


def read_graphs():
    for line in GRAPHS.split():
        key, deps, section, arc = line.split(";")
        n, s, k = map(int, key.split("_"))
        yield (n, s, k), {X[i]: v for i, v in M.pairs(deps).items()}, {
            X[i]: v for i, v in M.pairs(section).items()
        }, arc


def verify(key, p, es, params, rows):
    def val(f):
        return re.sub(r"(x\d+\^\d+)/", r"(\1)/", str(f).replace("**", "^"))

    def spec(v):
        return ",".join(val(f) for f in v) or "0"

    triples = {
        S.factor(p[i] * p[j] * p[k])
        for i, j, k in combinations(p, 3)
        if spans_plane((i, j, k))
    }
    tags = ",".join(map(str, params))
    text = [
        f'ring r{key}=0,({tags+"," if tags else ""}u),dp;',
        f"ideal J=std(ideal({spec(es)}));",
        f"ideal K=std(ideal({spec(sorted(triples,key=str))}));",
        "int b;",
    ]
    for j, (index, sub) in enumerate(rows):
        left = set(sub)
        free = set(params) - left
        assert left <= set(params) and all(v.free_symbols <= free for v in sub.values())
        pairs = [(a - v).as_numer_denom() for a, v in sub.items()]
        den = S.prod(sorted(set(v for f, v in pairs), key=str))
        I = f"P{j}"
        text.extend(
            [
                f"ideal {I}=std(eliminate(ideal({spec(S.expand(f)for f,v in pairs)},u*({val(den)})-1),u));",
                f'if(size(reduce(J,{I}))>0||dim({I})!={len(free)+1}){{"FAIL graph {key} {j}";}}',
                f"K=intersect(K,{I});",
            ]
        )
    text.extend(
        [
            "K=std(K);",
            f'for(b=1;b<=size(K);b++){{if(reduce(reduce(reduce(K[b],J)^2,J)^2,J)!=0){{"FAIL {key}";print(K[b]);break;}}}}',
            f'"DONE {key}";',
        ]
    )
    return "\n".join(text)


def fastcurve(h, desc):
    xs = sorted(set().union(*(v.free_symbols for v in h.values())), key=str)
    K = S.QQ.frac_field(*xs) if xs else S.QQ

    @lru_cache(None)
    def bracket(i, j):
        return {k: K.from_sympy(x) for k, x in A.comm(i, j).items()}

    def add(a, b, t):
        for k, v in b.items():
            w = a.get(k, K.zero) + v * t
            if w:
                a[k] = w
            else:
                a.pop(k, None)

    def pair(p, q):
        y = {}
        for i, a in p.items():
            for j, b in q.items():
                add(y, bracket(*sorted((i, j))), a * b)
        return y

    p = {i: K.from_sympy(x) for i, x in h.items()}
    seq = [p]
    for d, part in enumerate(desc.split(":"), 1):
        I = list(map(int, part.split(",")))
        fixed = {max(I): K.one} if d == 1 else {}
        goal = pair(p, fixed)
        for j in range(1, d):
            add(goal, pair(seq[j], seq[d - j]), K.one / 2)
        cols = {}
        for i in sorted(set(I) - set(fixed)):
            col = pair(p, {i: K.one})
            row = {i: K.one}
            while col and min(col) in cols:
                k = min(col)
                u, v = cols[k]
                t = -col[k] / u[k]
                add(col, u, t)
                add(row, v, t)
            assert col, (d, i)
            cols[min(col)] = (col, row)
        while goal:
            k = min(goal)
            u, v = cols[k]
            t = -goal[k] / u[k]
            add(goal, u, t)
            add(fixed, v, t)
        seq.append(fixed)

    for d in range(len(seq), 2 * len(seq) - 1):
        rem = {}
        for i in range(d - len(seq) + 1, len(seq)):
            add(rem, pair(seq[i], seq[d - i]), K.one)
        assert not rem
    return [{i: K.to_sympy(x) for i, x in row.items()} for row in seq[1:]]


def examine(label, z, h, arc):
    g, d, _ = M.U.rank(z, {})
    if arc in ("M", "?"):
        seq = []
    elif label == (73, 0, 4) or label[:2] == (79, 0):
        seq = fastcurve(h, arc)
    else:
        seq = M.curve(h, arc)
    if seq or h != z:
        assert M.U.rank(h, seq[0] if seq else {}) == [g, d, d + bool(seq)], label
    report = dict(
        label=label, graph=A.encode(z), section=A.encode(h), orbit=g, dimension=d
    )
    if seq:
        report["arc"] = [A.encode(v) for v in seq]
    elif arc == "M":
        assert d == 14
        info = M.maximal(label, h, g, d, 2 if label[0] == 70 else 0)
        assert info["evaluation"] == (9 if label[0] == 70 else 10)
        report.update(info)
    else:
        assert label[0] == 53 and (g, d) == (14, 16)
        report["undecided"] = True
    return report


def compute():
    assert set(cases) == set(first)
    graphs = list(read_graphs())
    assert len(graphs) == len({key for key, *_ in graphs}) == 75
    program = []
    pending = []
    planes = []
    for n in cases:
        pieces = []
        for s, desc, p, es, params in prep(n):
            key = f"{n}_{s}"
            rows = []
            for (m, t, k), sub, ss, arc in graphs:
                if (m, t) != (n, s):
                    continue
                rows.append((k, sub))
                z = {i: y for i, v in p.items() if (y := S.cancel(v.xreplace(sub)))}
                assert spans_plane(z)
                assert set(ss) <= set(params) - set(sub)
                h = {i: y for i, v in z.items() if (y := S.cancel(v.xreplace(ss)))}
                assert all(not v.has(S.zoo, S.nan) for v in h.values())
                pending.append(((n, s, k), z, h, arc))
            pieces.append(
                dict(chart=desc, linear=A.encode(p), graphs=[k for k, _ in rows])
            )
            program.append(verify(key, p, es, params, rows))
        planes.append(
            dict(
                index=n,
                plane=cases[n][2],
                groups=groups(n),
                order=first[n],
                slices=pieces,
            )
        )
    assert len(pending) == len(graphs)
    proc = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(program) + "\nquit;\n",
        capture_output=True,
        text=True,
        check=True,
    )
    log = proc.stdout + proc.stderr
    assert not any(x in log for x in ["FAIL", "?", "error", "halt", "ERROR"]), log[
        -2000:
    ]
    assert log.count("DONE ") == len(program)
    result = [examine(*row) for row in pending]
    sections = {key: h for key, z, h, arc in pending}
    a, b = [sections[70, 1, i] for i in [6, 15]]
    assert R.A.pullback(5, w(1), a) == {
        i: (-1 if i in [16, 24, 36, 57] else S.Rational(2, 7)) * v for i, v in b.items()
    }
    N = R.A.lie_action(5, R.unit(4, 1))
    for i, v in [(2, -3), (3, -(X[41] + 1) / 2)]:
        h = sections[73, 0, i]
        u = S.SparseMatrix(126, 1, {(a, 0): x for a, x in h.items()})
        assert (N * u).applyfunc(S.expand).todok() == {(6, 0): v}
        assert not (N * N * u).applyfunc(S.expand).todok()
        assert not spans_plane(set(h) - {6})
    assert sum("arc" in row for row in result) == 65
    assert Counter(row["length"] for row in result if "length" in row) == {1: 2, 3: 2}
    return dict(planes=planes, graphs=result)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    doc = compute()
    payload = json.dumps(doc, indent=2) + "\n"
    if args.write:
        DEST.write_text(payload)
    assert DEST.read_text() == payload
    print("Verified 17 axis planes, 75 graphs, 3 distinct maximal saturations.")
