#!/usr/bin/env python3
"""Trivial character, n=17, and all intrinsic deformations of its new orbit."""

from argparse import ArgumentParser
from itertools import combinations_with_replacement as comb
from pathlib import Path
import json, random, subprocess
import sympy as S
import flint
from verify_fivefold_fixed_planes import (
    X,
    W,
    NN,
    indices,
    jacobi,
    vec,
    span,
    F,
    bracket2,
    raw,
    lie_actions,
    evaluate,
    orbit,
    at,
    rk,
    prove,
    spans_plane,
    DEST as BASE,
)
from verify_fivefold_plane_fermat import minor, ctx, convert, context
from verify_fivefold_plane_pivots import L, fpoint

DEST = BASE.with_name("fivefold_fixed_113.json")
I = indices(NN[17])
Y = [X[i] for i in I if not W[i][2]]
U, V = X[1], X[21]
half = S.Rational(1, 2)


def cut(a, b, c, d):
    return {90: 0, 120: 0, 2: a, 22: b - 2 * U, 11: c - 2 * V, 36: -d}


cuts = [
    {90: 1, 120: 0},
    cut(1, 0, 0, 1),
    cut(0, 1, 0, 0),
    cut(1, 0, 0, 0),
    cut(0, 0, 0, 0) | {1: 1, 21: 0, 22: -2, 11: 0},
]
cases = [
    (3, {V: 1, U: 0}),
    (3, {V: 0, U: 1}),
    (3, {V: 0, U: 0}),
    (2, {V: 1}),
    (2, {V: 0}),
    (1, {}),
    (1, {V: half - U}),
    (1, {V: -1 - U}),
]
cases += [
    (2, {U: a, V: b})
    for b in [0, 1]
    for a in ([0, 1, -1, half] if b == 0 else [0, half])
]
cases += [
    (1, {U: a, V: b}) for a, b in [(0, 0), (-half, -half), (1, 1), (-1, 0), (1, -2)]
]
cases.insert(8, None)


def read(row):
    return {int(k): S.sympify(x) for k, x in [term.split("=") for term in row]}


def tests(pgm):
    p = subprocess.run(
        ["Singular", "-q"],
        input=pgm + "\nquit;\n",
        text=True,
        check=True,
        capture_output=True,
    )
    assert "?" not in p.stdout + p.stderr and "VERIFIED" in p.stdout.splitlines(), (
        p.stdout,
        p.stderr,
    )


def matrix(j, A):
    z = {X[i]: S.sympify(w) for i, w in cuts[j].items()}
    M, b = S.linear_eq_to_matrix([f.xreplace(z) for f in A[-1]], Y)
    assert not any(b)
    return M


def get():
    a = {n: [] for n in [-2, -1, 0, 1, 2]}
    for f in jacobi(I):
        ts = {
            sum(
                W[int(str(t)[1:])][2] * e
                for t, e in m.as_powers_dict().items()
                if t.is_Symbol
            )
            for m in S.Add.make_args(f)
        }
        (n,) = ts
        a[n].append(f)
    assert not a[-2] and len(a[-1]) == 24
    a[0] = [f.xreplace({X[90]: 0, X[120]: 0}) for f in a[0]]
    return a


def minors(M, r, n):
    p = 65521
    B = M.xreplace({U: 7, V: 15})
    A = [[convert(f, [U, V], ctx) for f in row] for row in M.tolist()]
    G = ctx.constant(0)
    out = []
    for num in range(n):
        rng = random.Random(7 + num)
        R = rng.sample(range(M.rows), M.rows)
        C = rng.sample(range(M.cols), M.cols)
        z = flint.nmod_mat([[int(B[j, k]) for k in C] for j in R], p)

        def piv(M):
            A, r = M.rref()
            return [next(j for j in range(A.ncols()) if A[i, j]) for i in range(r)]

        rows = [R[j] for j in piv(z.transpose())]
        cols = [C[j] for j in piv(z)]
        assert len(rows) == len(cols) == r
        f = minor(A, rows, cols)
        G = G.gcd(f)
        out.append((rows, cols, f))
    return G, out


def general(A):
    # Use transposition to avoid the unwanted minor 2u^2+v on the Fermat chart.
    report = []
    for line in KERNELS.strip().splitlines():
        i, d, *entries = line.split()
        i = int(i)
        j, z = cases[i]
        M = matrix(j, A).xreplace(z)
        n = [20, 18, 21, 20, 20][i - 3]
        H, rows = minors(M, n, 10)
        h = S.sympify(str(H), locals={"x58": U, "x73": V})
        if i == 5:
            a = 8 * U**3 + 8 * V**3 + 12 * U * V - 1
            b = U**3 + V**3 - 3 * U * V + 1
            assert S.cancel(h / (a * b)) == half / 4
            tests(f"""ring A=0,(x58,x73),dp;
ideal J=std(ideal({','.join(str(f//H) for _,_,f in rows)}));
poly a=8*x58^3+8*x73^3+12*x58*x73-1;
ideal K=(x58*a)^4,(x73*a)^4;
if(size(reduce(K,J))==0){{"VERIFIED";}}""")
        d = S.sympify(d)
        expected = [
            U * (2 * U - 1),
            U * (U - 1) * (U + 1) * (2 * U - 1),
            a * b * (2 * U**2 + V) if i == 5 else 0,
            4 * U**2 - 2 * U + 1,
            (U**2 - 1) * (2 * U + 1) * (U**2 + U + 1),
        ][i - 3]
        assert (
            S.Poly(d * h, U, V).sqf_part().monic()
            == S.Poly(expected, U, V, domain=S.QQ).monic()
        )
        r = {X[k]: f for k, f in read(entries).items()}
        free = [x for x in Y if r.get(x) == x]
        assert len(free) + n == 22
        sy = free + [U] + ([V] if i == 5 else [])
        ring = context(sy)
        N = {x: convert(S.cancel(d * r.get(x, 0)), sy, ring) for x in Y}
        assert all(
            not sum(convert(f, sy, ring) * N[y] for y, f in zip(Y, row) if f)
            for row in M.tolist()
        )
        eq = []
        for f in A[0]:
            q = ring.constant(0)
            for m, c in S.Poly(f, *Y).terms():
                p = ring.constant(int(c))
                assert int(c) == c
                for k, e in enumerate(m):
                    if e:
                        p *= N[Y[k]] ** e
                q += p
            if q:
                eq.append(q)
        targets = free
        if i == 4:
            P = [X[19], X[45]]
            Q = [X[33], X[60]]
            assert set(P + Q) == set(free)
            targets = [x * y for x in P for y in Q]
            for block in [P, Q]:
                ind = {
                    int(str(x)[1:])
                    for x, f in r.items()
                    if f.xreplace(dict.fromkeys(block, 0))
                }
                assert not spans_plane(ind | {1, 22})
        tests(f"""ring A=0,({','.join(map(str,sy))}),dp;
ideal J=std(ideal({','.join(map(str,eq))}));
ideal K={','.join(map(str,targets))};
poly d={str(d).replace('**','^')};
ideal E=d*K;
if(size(reduce(E^2,J))==0){{"VERIFIED";}}""")
        report.append(
            dict(case=i, rank=n, free=list(map(str, free)), bad=str(expected))
        )
    return report


KERNELS = """
3 12*x1*(2*x1-1)**3 19=x19 33=x33 49=-2*x33/(x1*(2*x1-1)) 52=-2*(x1*x19-x33)/x1 60=-x1*(6*x1**2*x19-7*x1*x19+2*x19-2*x33)/(4*(2*x1-1)) 62=(42*x1**3*x19-105*x1**2*x19+66*x1*x19-6*x1*x33-12*x19+8*x33)/(12*(2*x1-1)**2) 63=-(6*x1**4*x19-19*x1**3*x19+16*x1**2*x19+6*x1**2*x33-4*x1*x19+4*x1*x33-4*x33)/(12*(2*x1-1)**2) 65=-(6*x1**3*x19-7*x1**2*x19+2*x1*x19-2*x1*x33+4*x33)/(4*(2*x1-1)) 74=-(6*x1**2*x19-3*x1*x19-2*x33)/(2*(2*x1-1)**2) 77=(6*x1**2*x19-7*x1*x19+2*x19-2*x33)/(2*(2*x1-1)) 81=-2*(6*x1**3*x19-3*x1**2*x19-x33)/(3*x1*(2*x1-1)**2) 82=(6*x1**4*x19-19*x1**3*x19+16*x1**2*x19+6*x1**2*x33-4*x1*x19+4*x1*x33-4*x33)/(6*x1*(2*x1-1)**2) 92=(6*x1**3*x19-3*x1**2*x19+6*x1*x33-4*x33)/(12*x1*(2*x1-1)**2) 93=-(42*x1**4*x19-79*x1**3*x19+49*x1**2*x19-6*x1**2*x33-10*x1*x19-14*x1*x33+8*x33)/(12*x1*(2*x1-1)**2) 95=-(6*x1**3*x19-27*x1**2*x19+12*x1*x19+6*x1*x33-4*x33)/(12*x1*(2*x1-1)) 96=(24*x1**4*x19-22*x1**3*x19+x1**2*x19+2*x1*x19-14*x1*x33+8*x33)/(12*x1*(2*x1-1)) 112=-(6*x1**2*x19-3*x1*x19-2*x33)/(2*(2*x1-1)**2)
4 3*x1**2*(2*x1-1)**3 19=x19 33=x33 45=x45 52=-2*x19+x45 60=x60 62=-(4*x1*x19-4*x1*x45-x19+4*x45)/(3*(2*x1-1)) 63=-(2*x1**2*x33-2*x1**2*x60+5*x1*x60-x33-2*x60)/(3*(2*x1-1)**2) 65=(2*x1*x60-x33-x60)/(2*x1-1) 77=x45 82=x45 93=-x45 95=(4*x1*x19-x1*x45-x19-2*x45)/(3*x1) 96=(2*x1**2*x33-8*x1**2*x60-3*x1*x33+2*x1*x60+2*x33+x60)/(3*x1*(2*x1-1))
5 (2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1) 33=x33 49=-x33*(x1+2*x21**2)/(2*x1**2+x21) 52=x33*(4*x1*x21-1)/(2*x1**2+x21) 60=2*x33*(x1+x21+1)*(x1**2-x1*x21-x1+x21**2-x21+1)/((2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 62=-2*x33*(x1**4*x21-6*x1**3-9*x1**2*x21**2+x1*x21**4-5*x1*x21-9*x21**3)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 63=-x33*(2*x1**5-4*x1**3*x21+2*x1**2*x21**3-4*x1**2-12*x1*x21**2-10*x21**4-x21)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 65=x33*(4*x1**5-12*x1**3*x21+4*x1**2*x21**3-2*x1**2-24*x1*x21**2+3*x21)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 66=-2*x33*(11*x1**4+9*x1**2*x21+11*x1*x21**3-x1-3*x21**2)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 74=2*x33*(x1+2*x21**2)*(x1+x21+1)*(x1**2-x1*x21-x1+x21**2-x21+1)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 77=-2*x33*(4*x1*x21-1)*(x1+x21+1)*(x1**2-x1*x21-x1+x21**2-x21+1)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 81=-x33*(2*x1**4+18*x1**2*x21+26*x1*x21**3-7*x1-12*x21**2)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 82=x33*(4*x1**4*x21+10*x1**3+12*x1**2*x21**2+4*x1*x21**4-2*x1*x21-2*x21**3+1)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 92=-x33*(10*x1**4-2*x1**3*x21**2+12*x1**2*x21+4*x1*x21**3+x1-2*x21**5+4*x21**2)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 93=2*x33*(x1**4*x21-9*x1**3-9*x1**2*x21**2+x1*x21**4-5*x1*x21-6*x21**3)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 95=-x33*(4*x1**4*x21-2*x1**3+12*x1**2*x21**2+4*x1*x21**4-2*x1*x21+10*x21**3+1)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 96=x33*(26*x1**3*x21-12*x1**2+18*x1*x21**2+2*x21**4-7*x21)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 111=-2*x33*(11*x1**3*x21-3*x1**2+9*x1*x21**2+11*x21**4-x21)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1)) 112=x33*(4*x1**3*x21**2-24*x1**2*x21-12*x1*x21**3+3*x1+4*x21**5-2*x21**2)/((2*x1**2+x21)*(2*x1+2*x21-1)*(4*x1**2-4*x1*x21+2*x1+4*x21**2+2*x21+1))
6 18*(4*x1**2-2*x1+1) 19=x19 33=-x19*(2*x1+1)/3 45=x19 49=2*x19*(x1-1)/3 52=x19*(4*x1-1)/3 60=x60 62=(4*x1**3*x19-2*x1**2*x19+42*x1**2*x60-20*x1*x19-33*x1*x60+15*x19+18*x60)/(9*(4*x1**2-2*x1+1)) 63=(4*x1**3*x19+16*x1**2*x19+6*x1**2*x60-2*x1*x19-6*x1*x60-3*x19+9*x60)/(9*(4*x1**2-2*x1+1)) 65=-(8*x1**2*x19-36*x1**2*x60+56*x1*x19+48*x1*x60-7*x19-12*x60)/(9*(4*x1**2-2*x1+1)) 66=2*(14*x1**2*x19+8*x1*x19-15*x1*x60-x19+6*x60)/(9*(4*x1**2-2*x1+1)) 74=x19+x60 77=x19+2*x60 81=2*(4*x1**3*x19+20*x1**2*x19+24*x1**2*x60-x1*x19-9*x1*x60+16*x19+12*x60)/(9*(4*x1**2-2*x1+1)) 82=(8*x1**3*x19+40*x1**2*x19+12*x1**2*x60-38*x1*x19+18*x1*x60+5*x19+6*x60)/(9*(4*x1**2-2*x1+1)) 92=-(8*x1**3*x19-32*x1**2*x19+12*x1**2*x60+34*x1*x19+14*x19+15*x60)/(18*(4*x1**2-2*x1+1)) 93=-(4*x1**3*x19+38*x1**2*x19+42*x1**2*x60-28*x1*x19-9*x1*x60+7*x19+12*x60)/(9*(4*x1**2-2*x1+1)) 95=-(8*x1**3*x19-40*x1**2*x19+12*x1**2*x60-22*x1*x19-30*x1*x60+21*x19+18*x60)/(9*(4*x1**2-2*x1+1)) 96=-(8*x1**3*x19-4*x1**2*x19+48*x1**2*x60+14*x1*x19-30*x1*x60-15*x19+27*x60)/(9*(4*x1**2-2*x1+1)) 111=-(28*x1**2*x19-74*x1*x19-30*x1*x60+16*x19+3*x60)/(9*(4*x1**2-2*x1+1)) 112=(44*x1**2*x19+36*x1**2*x60-52*x1*x19+12*x1*x60+20*x19-3*x60)/(9*(4*x1**2-2*x1+1))
7 3*(x1-1)**2*(x1+1)*(2*x1+1)**4 19=x19 20=-x19/(x1+1) 33=x33 44=x19/(x1+1) 45=x1*x19/(x1+1) 49=-(x1**2*x19+x1**2*x33+x1*x19+3*x1*x33+4*x19+2*x33)/((x1-1)*(x1+1)) 52=-(x1**2*x19+2*x1**2*x33+4*x1*x19+3*x1*x33+x19+x33)/((x1-1)*(x1+1)) 60=-x19*(x1-1)*(x1+1)/(2*x1+1) 62=-(7*x1**4*x19+5*x1**3*x19+2*x1**3*x33+11*x1**2*x19+2*x1**2*x33-20*x1*x19-10*x1*x33-15*x19-6*x33)/(3*(x1-1)*(2*x1+1)**2) 63=-(x1**4*x19-x1**3*x19+2*x1**3*x33-4*x1**2*x19+8*x1**2*x33+19*x1*x19+11*x1*x33+9*x19+3*x33)/(3*(x1-1)*(2*x1+1)**2) 65=-(6*x1**5*x19-2*x1**4*x19-6*x1**3*x19-4*x1**3*x33-14*x1**2*x19-11*x1**2*x33-9*x1*x19-8*x1*x33+x19-x33)/(3*(x1-1)*(x1+1)*(2*x1+1)**2) 66=(5*x1**4*x19+3*x1**3*x19-14*x1**3*x33-31*x1**2*x19-22*x1**2*x33-21*x1*x19-10*x1*x33-4*x19-2*x33)/(3*(x1-1)*(x1+1)*(2*x1+1)**2) 74=-x1**2*x19*(x1+2)/((x1+1)*(2*x1+1)) 77=-x19*(x1**2+x1+2)/(x1+1) 81=-(8*x1**5*x19+17*x1**4*x19+4*x1**4*x33-13*x1**3*x19+18*x1**3*x33+8*x1**2*x19+25*x1**2*x33+32*x1*x19+15*x1*x33+14*x19+4*x33)/(3*(x1-1)*(x1+1)*(2*x1+1)**2) 82=-(2*x1**5*x19-4*x1**4*x19+4*x1**4*x33+23*x1**3*x19+12*x1**3*x33+20*x1**2*x19+10*x1**2*x33-7*x1*x19+3*x1*x33-4*x19+x33)/(3*(x1-1)*(x1+1)*(2*x1+1)**2) 92=(x1**5*x19+4*x1**4*x19+2*x1**4*x33-8*x1**3*x19-2*x1**2*x19-x1**2*x33+7*x1*x19+3*x1*x33+4*x19+2*x33)/(3*(x1-1)*(x1+1)*(2*x1+1)**2) 93=(7*x1**5*x19+4*x1**4*x19+2*x1**4*x33+13*x1**3*x19+6*x1**3*x33-5*x1**2*x19-4*x1**2*x33-23*x1*x19-12*x1*x33-8*x19-4*x33)/(3*(x1-1)*(x1+1)*(2*x1+1)**2) 95=(2*x1**5*x19+12*x1**4*x19+4*x1**4*x33+29*x1**3*x19+8*x1**3*x33-6*x1**2*x19+2*x1**2*x33-22*x1*x19-5*x1*x33-9*x19-3*x33)/(3*(x1-1)*(x1+1)*(2*x1+1)**2) 96=(8*x1**5*x19+3*x1**4*x19+4*x1**4*x33-28*x1**3*x19+2*x1**3*x33-3*x1**2*x19-7*x1**2*x33+8*x1*x19-8*x1*x33-3*x33)/(3*(x1-1)*(x1+1)*(2*x1+1)**2) 111=-(5*x1**3*x19-17*x1**2*x19-14*x1**2*x33-20*x1*x19-20*x1*x33-10*x19-8*x33)/(3*(x1-1)*(2*x1+1)**2) 112=-(6*x1**5*x19+14*x1**4*x19+6*x1**3*x19+4*x1**3*x33-x1**2*x19+5*x1**2*x33-12*x1*x19-x1*x33-7*x19-2*x33)/(3*(x1-1)*(x1+1)*(2*x1+1)**2)
"""
GRAPHS = """
P.0 2=-75*x65**2 20=-3*x65 60=6*x65 63=12*x65 65=x65 66=x66 90=1
P.1 65=x65 66=x66 90=1
P.2 20=3*x96/5 33=x96 60=-x96/5 63=-2*x96/5 65=-x96/5 66=x66 96=x96 90=1
P.3 19=(5*x20*x95-2*x95*x96)/x96 20=x20 33=x96 45=-2*x95 52=-5*x95 60=-x96/5 62=-x95 63=-2*x96/5 65=-x96/5 77=-x95 82=-3*x95 93=2*x95 95=x95 96=x96 90=1
P.4 20=-x65/2+x96/2 33=x96 60=-x65/4-x96/4 63=-x65/2-x96/2 65=x65 96=x96 90=1
Z.0 19=(-x65*x93-x93*x96)/(2*x65) 20=-x65/2+x96/2 33=5*x65+2*x96 45=-x93 52=(5*x65*x93+2*x93*x96)/x65 60=x65 62=(x65*x93+x93*x96)/(2*x65) 63=-x65/2-x96/2 65=x65 77=-x93 82=-x93 93=x93 95=(-2*x65*x93-x93*x96)/x65 96=x96 22=-2 1=1
Z.1 19=(-3*x65*x93-x93*x96)/x65 20=2*x65+x96 33=x96 45=-x93 52=x93*x96/x65 60=x65 62=(x65*x93+x93*x96)/(2*x65) 63=-x65/2-x96/2 65=x65 77=-x93 82=-x93 93=x93 95=(-2*x65*x93-x93*x96)/x65 96=x96 22=-2 1=1
Z.2 19=x95 20=2*x96/3 33=x96/3 44=2*x112 45=-x95 49=x112 52=-x95 60=-x96/3 62=-x95 63=-x96/3 65=-x96/3 74=x112 77=-x95 81=3*x112 82=-x95 92=-x112 93=x95 95=x95 96=x96 112=x112 22=-2 1=1
0.0 2=1 11=-2 21=1
1.0 20=-3*x60 33=-5*x60 60=x60 63=2*x60 65=x60 96=-5*x60 2=1 22=-2 1=1
2.0 20=3*x65/4+3*x96/4 33=x96 60=x65 63=-x65/2-x96/2 65=x65 96=x96 2=1
2.1 19=-2*x52/3+x77/3 20=x96*(2*x52-x77)/(3*x52) 33=x96 52=x52 60=-x77*x96/x52 62=2*x52/3-x77/3 63=-x96*(x52+x77)/(3*x52) 65=-x96*(x52-2*x77)/(3*x52) 77=x77 82=-x52/3+2*x77/3 95=-x52 96=x96 2=1
2.2 20=-x65/2+x96/2 33=-5*x65/2+x96/2 60=x65 63=-x65/2-x96/2 65=x65 96=x96 2=1
2.3 65=x65 66=x66 2=1
2.4 19=-x77*(3*x65**2-x66*x77)/x65**2 20=-(3*x65**2-x66*x77)/x65 33=-(5*x65**2-2*x66*x77)/x65 52=x77*(5*x65**2-2*x66*x77)/x65**2 60=x65 62=x77*(3*x65**2-x66*x77)/x65**2 63=2*x65 65=x65 66=x66 77=x77 82=-x77*(x65**2-x66*x77)/x65**2 95=-x77*(5*x65**2-2*x66*x77)/x65**2 96=-(5*x65**2-2*x66*x77)/x65 2=1
2.5 66=x66 96=x96 2=1
9.0 19=2*x93 45=-x93 52=-5*x93 62=-2*x93 77=-x93 82=-x93 93=x93 95=x95 22=1
9.1 66=x66 96=x96 22=1
9.2 95=x95 96=x96 22=1
10.0 19=-x93+x95 45=-x93 52=x93-2*x95 62=x93-x95 77=-x93 82=-x93 93=x93 95=x95 22=-1 1=1
11.0 19=2*x95/3 45=-x95/3 52=-5*x95/3 62=-2*x95/3 77=-x95/3 82=-x95/3 93=x95/3 95=x95 22=3 1=-1
12.0 62=x62 63=x63 1=1/2
12.1 19=2*x95/3 45=-x95/3 52=-5*x95/3 77=-x95/3 82=-x95/3 62=x62 93=x95/3 95=x95 1=1/2
13.0 22=1 11=-2 21=1
14.0 11=-2 1=1/2 21=1
15.0 52=-x95 77=-2*x95 82=-x95 95=x95 2=1 36=-1
16.0 62=x111/2 63=x112/2 65=-x111 66=-x112 81=-x111 82=-x112 92=x111/2 93=x112/2 95=-x111 96=-x112 111=x111 112=x112 2=1 22=1 11=1 36=-1 1=-1/2 21=-1/2
17.0 19=x111 20=-x111 33=-x111 44=-x111 45=x111 49=-x111 60=x111 63=x111 66=-x111 74=-x111 81=-2*x111 82=x111 92=x111 95=x111 96=-2*x111 111=x111 2=1 22=-2 11=-2 36=-1 1=1 21=1
18.0 2=1 22=2 36=-1 1=-1
19.0 2=1 22=-2 11=4 36=-1 1=1 21=-2
"""


def graphs():
    return {
        k: read(row) for k, *row in [s.split() for s in GRAPHS.strip().splitlines()]
    }


def cover(A, gs):
    records = []
    allj = jacobi(I)
    for key in ["P", "Z", 0, 1, 2, *range(9, 20)]:
        ps = [h for k, h in gs.items() if k.split(".")[0] == str(key)]
        if key in ["P", "Z"]:
            fix = {X[i]: S.sympify(v) for i, v in cuts[0 if key == "P" else 4].items()}
            vv = [X[i] for i in I if X[i] not in fix]
            eq = [f.xreplace(fix) for f in allj]
        else:
            j, z = cases[key]
            h0 = {X[i]: S.sympify(v).xreplace(z) for i, v in cuts[j].items()} | z
            order = Y[::-1] if key in [0, 1, 2] else Y
            M, piv = matrix(j, A).xreplace(z)[:, [Y.index(x) for x in order]].rref()
            vv = [x for k, x in enumerate(order) if k not in piv]
            vals = {
                order[k]: -sum(
                    (M[l, b] * order[b] for b in range(22) if b not in piv),
                    S.Integer(0),
                )
                for l, k in enumerate(piv)
            }
            fix = h0 | vals
            eq = [S.expand(f.xreplace(vals)) for f in A[0]]
        rr = []
        for h in ps:
            full = {X[i]: h.get(i, S.Integer(0)) for i in I}
            assert all(
                not S.cancel(full[x] - S.sympify(y).xreplace(full))
                for x, y in fix.items()
            )
            rr.append({x: full[x] for x in vv if full[x] != x})
        power = prove(vv, eq, rr)
        records.append(dict(key=key, size=len(ps), power=power))
    return records


def torus(h):
    Z = vec(h)
    L = lie_actions(5)
    for i in [10, 13]:
        D = S.Matrix.hstack(Z, *[L[k] * Z for k in [5, 9, 14, i]])
        r = rk(D)
        e = int(any(D[:, 4]))
        if 4 + e - r >= 2:
            return dict(status="higher", root=i, ranks=[e, r])


lines = {
    "Z.2": {7: 54, 6: -21, 0: 29},
    "9.1": {0: 1},
    "9.2": {59: 18, 58: 7, 0: 1},
    "12.0": {59: 36, 58: 14, 0: 1},
    "16.0": {73: X[112], 58: -X[111], 59: -X[112], 0: 1, 72: X[111], 6: -1},
    "17.0": {76: 1, 18: 1, 43: -1, 59: 1, 72: -1, 75: -1},
    "1.0": {19: -2, 45: 1, 52: 5, 62: 2, 77: 1, 82: 1, 93: -1, 95: -3, 22: 1},
}


def P():
    return {20: -3, 33: -5, 60: 1, 63: 2, 65: 1, 96: -5, 66: 1, 90: 1}


def evaluate_one(k, h):
    if not spans_plane(h):
        return dict(status="collinear")
    if guess := torus(h):
        return guess
    p = vec(h)
    xs = sorted(p.free_symbols, key=str)
    C = S.Matrix.hstack(*(L * p for L in lie_actions(5)), p, p.jacobian(xs))
    d = rk(C)
    vals = {x: S.Integer(7 + 11 * j) for j, x in enumerate(xs)}
    if k == "1.0":
        vals = {X[60]: S.Integer(1)}
    if k == "P.2":
        vals = {X[96]: S.Integer(-5), X[66]: S.Integer(1)}
    z = fpoint(h, vals)
    assert not bracket2(z, z)
    g = raw(z)
    D = span(g + [z])
    assert len(D) + (k == "16.0") == d, (k, d, len(D))
    T0 = span(
        g + [z] + [fpoint({i: v.diff(x) for i, v in h.items()}, vals) for x in xs]
    )
    assert len(T0) == d
    if k not in lines:
        assert k in ["P.2", "15.0"]
        if k == "P.2":
            assert z == P() and d == 14
        else:
            assert d == 15
        return dict(status="component", dim=d)
    A = {i: S.sympify(x) for i, x in lines[k].items()}
    w = fpoint(A, vals)
    assert not bracket2(z, w) and not bracket2(w, w)
    assert T0.add(w, 500)[0]
    if k == "16.0":
        for a in range(3):
            for b in range(3):
                sub = {X[111]: S.Integer(a), X[112]: S.Integer(b)}
                z = fpoint(h, sub)
                w = fpoint(A, sub)
                assert not bracket2(z, w) and not bracket2(w, w)
    return dict(status="line", dim=d)


def local():
    z = {k: F(v) for k, v in P().items()}
    assert not bracket2(z, z)
    g = raw(z)
    T0 = span(g + [z])
    assert len(span(g)) == 13 and len(T0) == 14 and not g[10]
    assert len(span(evaluate(orbit(at(z))))) == 10
    J = span([bracket2(z, {i: F(1)}) for i in range(126)])
    b = []
    for c in J.relations:
        if T0.add(c, 200 + len(b))[0]:
            b.append(c)
    assert len(J) == 110 and len(b) == 2
    r = span([J.solve(bracket2(x, y))[0] for x, y in comb(b, 2)])
    assert len(r) == 2 and r.relations == [{2: F(1), 1: F(-4, 3), 0: F(44, 75)}]
    assert {W[k] for k in z} == {(1, -1, 0), (2, -2, 0), (-1, -2, 1)}
    return dict(
        evaluation=10,
        jacobi=110,
        orbit=[13, 14],
        length=4,
        basis=[{i: str(c) for i, c in v.items()} for v in b],
        relation=[str(r.relations[0][i]) for i in range(3)],
    )


def action():
    assert NN[17] == (1, 1, 3)
    assert [k for k in I if W[k][2]] == [1, 2, 11, 21, 22, 36, 90, 120]
    A, B, C, D, u, v = [
        X[2],
        2 * U + X[22],
        X[11] + 2 * V,
        -X[36],
        U - X[22],
        X[11] - V,
    ]
    M = lie_actions(5)
    ys = S.Matrix([A, B, C, D, u, v, X[90], X[120]])
    mat = ys.jacobian([X[i] for i in I])
    for k, out in [
        (10, [B, 2 * C, 3 * D, 0, v, 0, -X[120], 0]),
        (13, [0, 3 * A, 2 * B, C, 0, u, 0, -X[90]]),
    ]:
        assert (
            (mat * M[k].extract(I, I) * S.Matrix([X[i] for i in I]) - S.Matrix(out))
            .applyfunc(S.expand)
            .is_zero_matrix
        )


def compute():
    action()
    A = get()
    gs = graphs()
    assert len(gs) == 30
    report = {k: evaluate_one(k, h) for k, h in gs.items()}
    counts = {
        s: sum(int(o["status"] == s) for o in report.values())
        for s in ["collinear", "higher", "line", "component"]
    }
    assert list(counts.values()) == [12, 9, 7, 2]
    return dict(
        generic=general(A),
        fixed=cover(A, gs),
        graphs=report,
        counts=counts,
        orbit=local(),
    )


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--certificate", type=Path, default=DEST)
    a = cli.parse_args()
    assert __debug__
    s = json.dumps(compute(), sort_keys=True, indent=2) + chr(10)
    if a.write:
        a.certificate.write_text(s)
    assert a.certificate.read_text() == s
    print("Verified the fixed torus plane (1,1,3).")
