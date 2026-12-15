#!/usr/bin/env python3
"""Regular reductive weights with one shear: graphs and weighted obstructions."""

from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations
from math import gcd
import json
import subprocess
import sympy as S
from flint import fmpq_poly as Poly, fmpq as F

import verify_fivefold_projective_planes as P
import verify_fivefold_projective_roots as R
import verify_fivefold_shear_exclusions as U
from verify_fivefold_plane_regular import section, pairs, curve, X
from verify_fivefold_plane_negative import weighted_equations, finite

DEST = P.CERTIFICATE.with_name("fivefold_plane_shear.json")
COVERED = (40, 45, 49, 51, 52, 54, 55, 57, 62)
# free coordinates, graph, optional extra normalization, transverse supports
GRAPHS = """

40,0;2,4,6,8;;8;1,3
45,0;9,24,31,36,57;16=x24+2*x57;31;41
49,0;6,9,21,24,57;3=(3*x21*x9-3*x24*x6+3*x57*x6)/x6,5=(-3*x21**2*x9+3*x21*x24*x6-3*x21*x57*x6)/x6**2,11=-x21,16=(-x21*x9+2*x24*x6-x57*x6)/x6,26=-x21**2/x6,31=(-2*x21**2*x9+3*x21*x24*x6-x21*x57*x6)/x6**2;24;L
49,1;6,9,21,24,57;11=-x21,16=(2*x21*x9-x24*x6+2*x57*x6)/x6,26=-x21**2/x6,31=(x21**2*x9+2*x21*x57*x6)/x6**2;24;41
49,4;6,9,21,24,57;3=-2*x57,5=2*x21*x57/x6,11=(2*x21*x9-3*x24*x6+5*x57*x6)/x9,16=(-x21*x9+2*x24*x6-x57*x6)/x6,26=(2*x21**2*x9-3*x21*x24*x6+5*x21*x57*x6)/(x6*x9),31=(-2*x21**2*x9+3*x21*x24*x6-x21*x57*x6)/x6**2;24;M
49,5;3,5,6,31,57;9=(x3**2*x31-x3**2*x5-2*x3*x5*x57)/x5**2,11=(-x31*x5*x6+2*x5**2*x6)/(-x3*x31+x3*x5+2*x5*x57),16=(-3*x3*x31+x3*x5+x5*x57)/(3*x5),21=x31*x5*x6/(-x3*x31+x3*x5+2*x5*x57),24=(-3*x3*x31+2*x3*x5+5*x5*x57)/(3*x5),26=(-x31**2*x5**2*x6+2*x31*x5**3*x6)/(x3**2*x31**2-2*x3**2*x31*x5+x3**2*x5**2-4*x3*x31*x5*x57+4*x3*x5**2*x57+4*x5**2*x57**2);31;M
49,6;6,9,16,21,24;3=(-4*x16*x6+2*x21*x9+2*x24*x6)/x6,5=(4*x16**2*x6**2-6*x16*x21*x6*x9+2*x16*x24*x6**2+2*x21**2*x9**2-2*x24**2*x6**2)/(x6**2*x9),11=(-x16*x6+x21*x9-x24*x6)/x9,26=(-x16*x21*x6+x21**2*x9-x21*x24*x6)/(x6*x9),31=(x16*x21*x6-x21**2*x9+x21*x24*x6)/x6**2,57=(-2*x16*x6+x21*x9+x24*x6)/x6;21;L
49,7;5,21,24,26,31;11=(2*x21*x31-4*x21*x5+3*x24*x26)/(2*x31),16=x24/2;26;M
49,8;5,6,11,24,31;3=3*x24*x5/(-3*x31+2*x5),9=(9*x24**2*x31-9*x24**2*x5)/(9*x31**2-12*x31*x5+4*x5**2),16=(-3*x24*x31+x24*x5)/(-3*x31+2*x5),21=(3*x11*x24+6*x31*x6-4*x5*x6)/(3*x24),26=(-9*x11*x24*x31*x5+6*x11*x24*x5**2+9*x31**3*x6-30*x31**2*x5*x6+28*x31*x5**2*x6-8*x5**3*x6)/(-9*x24**2*x31+9*x24**2*x5);24;M
49,9;6,9,16,21,24,31;11=(-x16*x6+x21*x9-x24*x6)/x9,26=-x31*x6/x9;21;8,10,13,15,17,23,25,28,30,32:12,14,27,29,38,47:37,39,46,48
51,0;66,75,78;31=-x66*x75/x78,36=-x75**3/x78**2,38=x75**2/x78,40=-x75**2/x78,43=-x75,71=x75**2/x78,73=-x75;0;0
52,0;6,36,57,61;3=-6*x57,16=5*x57,17=(-4*x36*x57+x6*x61)/x6,24=3*x57,25=(-2*x36*x57+x6*x61)/x6,28=(-2*x36*x57+x6*x61)/x6,29=(x36**2*x57-2*x36*x6*x61)/x6**2,30=(4*x36*x57-2*x6*x61)/x6;61;2
52,1;6,30,57,61;3=x30*x57/x61,16=(-2*x30*x57+3*x57*x61)/(3*x61),17=-2*x30/3+x61,24=(-x30*x57+3*x57*x61)/(3*x61),25=-x30/3+x61,28=-x30/3+x61,29=(-x30*x61+3*x61**2)/(3*x57),36=-x6*x61/x57;0;8,12,20,33,34,38,39,40,46,54,59,60,63,64,65,71,96,102:43,44,49,50,68,69,74,75,81,89,100,106,107,108,112,113:79,85,110,116,117,118,121,122:120,124
52,2;6,36,57,61;3=6*x57/5,16=x57/5,17=x61/5,24=3*x57/5,25=(-6*x36*x57-3*x6*x61)/(5*x6),28=(6*x36*x57+9*x6*x61)/(5*x6),29=(-3*x36**2*x57-6*x36*x6*x61)/(5*x6**2),30=6*x61/5;61;M
52,3;6,36,57,61;3=-6*x57/7,16=11*x57/7,17=11*x61/7,24=9*x57/7,25=(-6*x36*x57+3*x6*x61)/(7*x6),28=(-6*x36*x57+3*x6*x61)/(7*x6),29=(3*x36**2*x57-6*x36*x6*x61)/(7*x6**2),30=-6*x61/7;61;M
52,4;30,36,57,61;16=-x57,17=-x30-x61,24=-3*x57,25=-3*x61,28=-3*x61,29=(x30**2-36*x61**2)/(12*x57);61;2
52,5;6,36,57,61;16=-x57,17=(2*x36*x57+x6*x61)/x6,24=3*x57,25=(-2*x36*x57+x6*x61)/x6,28=(-2*x36*x57+x6*x61)/x6,29=(x36**2*x57-2*x36*x6*x61)/x6**2,30=(-2*x36*x57-2*x6*x61)/x6;61;2
52,6;6,29,57,61;16=(-x29*x57**2+2*x57*x61**2)/x61**2,17=(-x29*x57+2*x61**2)/x61,24=x29*x57**2/x61**2,25=x29*x57/x61,28=x29*x57/x61,36=-x6*x61/x57;0;9,10,13,14
52,7;29,36,57,61;16=(x29*x57**2+2*x57*x61**2)/x61**2,17=(x29*x57+2*x61**2)/x61,24=x29*x57**2/x61**2,25=x29*x57/x61,28=x29*x57/x61;0;9,10,13,14
52,8;29,36,57,61;16=-x57,17=-x61,24=-3*x57,25=x29*x57/x61,28=-3*x61;61;2
52,9;29,36,57,61;16=x57,17=x61,24=-x57,25=-x61,28=-x61;61;7,11
52,10;6,36,57,61;16=-x57,17=-x61,24=3*x57,25=-3*x36*x57/x6,28=3*x61,29=-3*x36*x61/x6;61;2
52,11;6,36,57,61;16=2*x57,17=2*x61;61;9,10,13,14
52,17;29,30,36,61;17=-3*x30/2+2*x61,25=-x30/2,28=-x30/2;0;14
52,18;6,30,36,61;17=x30/2+2*x61,25=-x30/2,28=-x30/2,29=x30*x36/x6;0;14
52,19;29,30,36,61;17=-2*x30/3+x61,25=x30/3-x61,28=x30/3-x61;0;48
52,20;25,29,36,61;17=x61/5,28=-3*x61/5,30=6*x61/5;0;48
52,21;6,30,36,61;17=x30-x61,25=-x30/2,28=-x30+3*x61,29=(3*x30*x36-6*x36*x61)/(2*x6);0;48
52,22;29,30,36,61;17=x30-x61,25=-x30/2,28=2*x30-3*x61;0;48
54,5;22,41,66;;0;0
55,0;70,75,78;32=x70*x75**2/x78**2,35=-x70*x75/x78,36=-x75**3/x78**2,38=x75**2/x78,40=-x75**2/x78,43=-x75,67=-x70*x75/x78,71=x75**2/x78,73=-x75;0;0
57,3;56,58,66;11=x56**2/x58,13=x56,15=-x56,18=x58,21=x56**2/x58,23=x56,31=x56*x66/x58;0;0
57,6;21,31,41;5=2*x31,10=-2*x41,11=-3*x21,13=2*x41,15=-4*x41,23=-2*x41;0;26
57,7;21,31,41;5=3*x31/2,10=-x41,11=-2*x21,13=x41,15=-x41,23=-x41;0;26
57,8;21,31,41;5=-x31,10=x41,11=3*x21,13=2*x41,15=-x41,23=x41;0;26,36
57,12;31,41,66,76;;76;0
57,16;21,31,41,56;5=x31/2,10=x41-x56,13=-x41+2*x56,15=-x41+2*x56,23=7*x41-10*x56;0;19,27,32,35,42,45,52,62,67,77,93:48,51,53,55,83,86,88,94,99,101,104,119:105
57,17;21,31,41,56;5=x31/2,10=x41/4+x56/4,13=x41/2-x56/2,15=x41/2-x56/2,23=x41;0;14,19,27,32,35,42,45,47,52,62,67,77,93:48,51,53,55,83,86,88,94,99,101,104,119:105
62,4;48,67,96;33=-x96,35=x67/2,60=-x96,63=x96,65=x96;0;1,22
62,5;46,48,96;20=2*x96/3,35=-x48*x96/(3*x46),39=x46,60=-x96/3,63=-x96/3,65=-x96/3;0;44,51,53,70,74,81,83,92,94,101,112:55,86,88,99,104,106,108:110,115,122:124
62,7;48,65,67;18=-x65**2/(2*x67),20=x65/2,33=x65/2,35=-x67/2,37=x48*x65**2/x67**2,39=x48*x65/x67,46=x48*x65/x67,58=-x65**2/x67,60=-x65;0;0,2
"""

def planes():
    rows = []
    for a, b, c, m in json.loads(P.CERTIFICATE.read_text())["remaining"]:
        s = int(a == b) + int(b == 0) + int(abs(c) == a) + int(abs(c) == b)
        I = [i for i, w in enumerate(P.W) if P.dot((a, b, c), w) == m]
        rows.append((s, len(I), (a, b, c, m), I))
    rows.sort()
    out = {}
    for n in COVERED:
        s, _, w, I = rows[n]
        a, b, c, m = w
        assert s == 1 and a > b > 0 and abs(c) in (a, b)
        out[n] = (w, I)
    return out


def graphs():
    for row in GRAPHS.split():
        nk, free, dep, extra, arc = row.split(";")
        p = {int(i): X[int(i)] for i in free.split(",")}
        p.update(pairs(dep))
        yield tuple(map(int, nk.split(","))), dict(sorted(p.items())), int(extra), arc


def cover(rows, cases):
    code = []
    for n, (_, I) in cases.items():
        ps = [p for (j, k), p, a, b in rows if j == n]
        assert ps and all(P.spans_plane(p) and set(p) <= set(I) for p in ps)
        mon = ",".join("x%d*x%d*x%d" % u for u in combinations(I, 3) if P.spans_plane(u))
        program = U.cover(n, I, ps)
        assert program.count("ideal K=1;") == 1 and mon
        code.append(program.replace("ideal K=1;", f"ideal K={mon};"))
    proc = subprocess.run(
        ["Singular", "-q"], input="\n".join(code) + "\nquit;\n",
        capture_output=True, text=True, check=True,
    )
    log = proc.stdout + proc.stderr
    assert not any(s in log for s in ("FAIL", "?", "error", "ERROR", "halt")), log[:900]
    assert [s for s in log.splitlines() if s.startswith("DONE")] == [
        f"DONE{n}" for n in cases
    ]


@lru_cache(None)
def shear(w, indices):
    a, b, c, m = w
    j = [a, b, 0, -a, -b].index(c)
    return R.restriction(list(indices), R.unit(2, j))


def representative(p, extra, w, I):
    h = section(p)
    if extra:
        assert h[extra] == X[extra]
        h = {i: S.cancel(v.subs(X[extra], 3)) for i, v in h.items()}
    assert all(v and not v.has(S.zoo, S.nan) for v in h.values())
    params = sorted(set().union(*(v.free_symbols for v in h.values())), key=str)
    q = S.Matrix([h.get(i, 0) for i in I])
    C = S.diag(*list(q)) * S.Matrix([P.W[i] for i in I])
    if extra:
        C = C.row_join(shear(w, tuple(I)) * q)
    if params:
        C = C.row_join(q.jacobian(params))
    size = sum(v == X[i] for i, v in p.items())
    assert C.to_DM().rank() == size == 3 + int(bool(extra)) + len(params)
    return h



def transverse(h, desc):
    """Solve for each coefficient in the function field and check all brackets."""
    ts = sorted(set().union(*(v.free_symbols for v in h.values())), key=str)
    K = S.QQ.frac_field(*ts) if ts else S.QQ
    zero = K.zero

    def pair(a, b, out, sign=1):
        for i, x in a.items():
            for j, y in b.items():
                z = sign*x*y
                if not z:
                    continue
                for k, c in U.A.comm(*sorted((i, j))).items():
                    out[k] = out.get(k, zero) + z * K.convert(c)
        return out

    seq = [{i: K.from_sympy(v) for i, v in h.items()}]
    for d, spec in enumerate(desc.split(":"), 1):
        supp, fixed = [], {}
        for part in spec.split(","):
            if "=" in part:
                i, v = part.split("=")
                fixed[int(i)] = K.from_sympy(S.sympify(v))
            else:
                supp.append(int(part))
        if d == 1 and not fixed:
            fixed[max(supp)] = K.one
            supp.remove(max(supp))
        rhs = {}
        for j in range(1, d):
            pair(seq[j], seq[d-j], rhs, -K.one/2)
        pair(seq[0], fixed, rhs, -1)
        cols = [pair(seq[0], {j: K.one}, {}) for j in supp] + [rhs]
        indices = sorted(set().union(*cols))
        if supp:
            mat = S.polys.matrices.DomainMatrix(
                [[c.get(i, zero) for c in cols] for i in indices],
                (len(indices), len(cols)), K,
            )
            reduced, pivots = mat.rref()
            assert tuple(pivots) == tuple(range(len(supp))), (supp, pivots)
            fixed.update({i: row[-1] for i, row in zip(supp, reduced.to_list())})
        else:
            assert not any(rhs.values())
        seq.append(fixed)
    for d in range(len(seq), 2 * len(seq) - 1):
        out = {}
        for i in range(d+1-len(seq), len(seq)):
            pair(seq[i], seq[d-i], out)
        assert not any(out.values())
    return [{i: K.to_sympy(v) for i, v in c.items() if v} for c in seq[1:]]



SUPPORTS = {
    0: [
        [8, 10, 13, 15, 17, 23, 25, 28, 30, 32, 41, 59],
        [12, 14, 18, 20, 27, 29, 33, 35, 38, 40, 42, 47, 58, 60, 63, 65, 67, 71, 76, 91],
        [19, 34, 37, 39, 43, 45, 46, 48, 52, 54, 62, 64, 68, 70, 73, 75, 77, 82, 93, 95, 97],
        [44, 49, 51, 53, 69, 72, 74, 80, 81, 83, 87, 89, 92, 94, 98, 100, 101, 103, 107, 109, 112],
        [55, 79, 84, 86, 88, 99, 104, 106, 108, 111, 113, 117, 119],
        [85, 90, 105, 110, 114, 116, 118, 121, 123],
        [115, 120, 122, 125],
        [124],
    ],
    6: [
        [8, 10, 13, 15, 17, 23, 25, 28, 30, 32, 36, 41, 59],
        [12, 14, 18, 20, 27, 29, 33, 35, 38, 40, 42, 47, 58, 60, 63, 65, 67, 71, 76, 91],
        [19, 34, 37, 39, 43, 45, 46, 48, 52, 54, 62, 64, 68, 70, 73, 75, 77, 82, 93, 95, 97],
        [44, 49, 51, 53, 69, 72, 74, 78, 80, 81, 83, 87, 89, 92, 94, 98, 100, 101, 103, 107, 109, 112],
        [50, 55, 79, 84, 86, 88, 99, 104, 106, 108, 111, 113, 117, 119],
        [85, 90, 105, 110, 114, 116, 118, 121, 123],
        [115, 120, 122, 125],
        [124],
    ],
}

ONE = Poly([1])


def poly_pair(out, a, b, factor=1):
    U.L.accumulate(out, U.bracket(U.co(a), U.co(b)), factor)
    return out


def square_solution(cols, rhs):
    # Select a nonsingular minor at t=11. Solve it over QQ[t].
    M = U.L.Span()
    piv = []
    for row in sorted(set().union(*cols)):
        a = [col.get(row, Poly([])) for col in cols]
        if M.add({j: f(11) for j, f in enumerate(a)}, len(piv))[0]:
            piv.append(a + [rhs.get(row, Poly([]))])
            if len(piv) == len(cols):
                break
    assert len(piv) == len(cols), (len(piv),len(cols))
    prev = ONE
    for k in range(len(cols)):
        h = next(i for i in range(k, len(cols)) if piv[i][k])
        piv[k], piv[h] = piv[h], piv[k]
        x = piv[k][k]
        for i, row in enumerate(piv):
            if i != k:
                y = row[k]
                piv[i] = [(x*w-y*z)//prev for w,z in zip(row, piv[k])]
        prev = x
    assert prev
    return prev, [row[-1] for row in piv]


def long_arc(key, h):
    k = key[1]
    supp = SUPPORTS[k]
    x = next(iter(set().union(*(v.free_symbols for v in h.values()))))
    def poly(v):
        return Poly([F(str(a)) for a in reversed(S.Poly(v,x).all_coeffs())])

    t = Poly([0,1])
    den = t*(t-6) if k==0 else t-2
    seq = [{i:poly(v)*den for i, v in h.items()}]
    for start, stop in [(1,1),(2,3)]+[(d,d) for d in range(4,9)]:

        if start == 2:
            for part in seq:
                for j in part:
                    part[j] *= den
        z = seq[0][6]//den
        for d in range(start,stop+1):
            if d == 1:
                seq.append({41:den*z,59:(-2*(t-2)*den if k==0 else -2*(t-1))*z})
            elif d == 2 and k==0:
                seq.append({91:(5*t-14)*z})
            else:
                seq.append({})
        unknown = [(d,i) for d in range(start,stop+1) for i in supp[d-1] if i not in seq[d]]
        cols, rhs = [], {}
        for d,i in unknown:
            col = {}
            for e in range(d,stop+1):
                for row, v in poly_pair({},seq[e-d],{i:ONE}).items():
                    col[e,row]=v
            cols.append(col)
        for d in range(start,stop+1):
            rec={}
            for j in range(d+1):
                poly_pair(rec,seq[j],seq[d-j],F(-1,2))
            rhs.update({(d,r):v for r,v in rec.items()})
        det, sol = square_solution(cols,rhs)
        for u in seq:
            for i in u:
                u[i]*=det
        for (d,i),v in zip(unknown,sol):
            seq[d][i]=v
        U.primitive(*seq)
    piv=seq[0][6]
    assert all(poly(v)*piv==seq[0][i] for i,v in h.items())
    for d in range(1,17):
        out={}
        for i in range(max(0,d-8), d//2+1):
            poly_pair(out,seq[i],seq[d-i],1 if 2*i==d else 2)
        assert not any(out.values()),(key,d)
    def exp(v):
        return sum(S.Rational(str(a))*x**i for i,a in enumerate(v.coeffs()))
    return {i:S.cancel(exp(y)/exp(piv))for i,y in seq[1].items()}




# cutoff, upper bound, evaluation lower bound
BOUNDS = {
    (49,4): (4,11,10), (49,5): (4,10,10),
    (49,7): (6,31,9), (49,8): (4,11,10),
    (52,2): (4,10,10), (52,3): (4,13,10),
}


def maximal(key, h, w, d):
    params = sorted(set().union(*(v.free_symbols for v in h.values())), key=str)
    vals = dict.fromkeys(params, S.Integer(11))
    q = U.get(h, vals)
    assert not U.bracket(q, q)
    T = U.orbit(q)
    assert len(U.span(T)) == 14
    for x in params:
        T.append(U.col(U.get({i: v.diff(x) for i,v in h.items()}, vals)))
    M = U.span(T)
    assert len(M) == d == 14+len(params)
    D = U.span([U.bracket(q, e) for e in U.E])
    shift = [w[3] - P.dot(w[:3], v) for v in P.W]
    unit = gcd(*shift)
    basis, degrees = [], []
    for u in D.relations:
        if M.add(U.col(U.co(u)), 100+len(basis))[0]:
            assert len({shift[i] for i in u}) == 1
            degree = shift[max(u)]//unit
            assert degree > 0
            basis.append(u)
            degrees.append(degree)
    assert len(M) == 126-len(D)
    cutoff, bound, ev = BOUNDS[key]
    assert len(U.span(U.evaluate(T))) == ev
    assert any(U.pfaffian(q, *a) for a in combinations(range(5),4))
    vs, eq, counts = weighted_equations(D, basis, degrees, cutoff, shift, unit)
    finite(vs, degrees, eq, bound, cutoff)
    return dict(
        evaluation_sample=ev,
        tangent=len(M),
        free_columns=[max(u) for u in basis],
        degrees=degrees,
        equations_from_weight_two=counts,
        slice_length=bound,
    )


def ninth_image(h):
    from verify_fivefold_jump_sextics import tensor_matrix, chart, coefficients
    from verify_fivefold_b_constants import CAP

    a, b, c, d, e = chart
    m = tensor_matrix(h)
    y = S.Matrix([[-b, a], [a*c - 2*b*b, a*b]])
    L = CAP.linear(y, 1)
    q = (L*m*L.T).applyfunc(S.factor)
    R = CAP.shear(S.cancel(q[2,3]/q[0,2]), S.cancel(-q[0,4]/q[0,2]))
    q = (R*q*R.T).applyfunc(S.factor)
    A, B, C, D, E, F, G, H, I, J = coefficients(q)
    assert A == C == D == E == H == 0
    assert S.cancel(B - a**3*(a*c-b*b)**3/2) == 0


    delta = a*c - b*b
    t = X[31]
    assert S.cancel(F - a*delta**3) == 0
    assert S.cancel(G - a*delta**2*(a*a*t+(4*t+5)*b*delta)/t) == 0
    assert all(not S.expand(v.diff(i,j)) for v in [I,J] for i in [d,e] for j in [d,e])
    det = S.Matrix([I,J]).jacobian([d,e]).det()
    assert S.cancel(det - 5*a**3*delta**5/(2*t)) == 0
    rho, nu = S.symbols("rho nu")
    x, f, g, i, j = S.symbols("x f g i j")
    y = CAP.matrix([0,x,0,0,0,f,g,0,i,j])
    L = CAP.linear(S.diag(1, rho), nu)
    z = CAP.matrix([0,rho**2*x,0,0,0,nu*rho*f,nu*rho**2*g,0,nu*rho**3*i,nu**2*rho*j])
    assert (L*y*L.T-z).applyfunc(S.expand) == S.zeros(5)


def comparison():
    from verify_fivefold_plane_comparison import plane, source
    from verify_fivefold_qstar_boundary_negative_geometry import family
    from verify_fivefold_mixed_triple import w

    prior = source()
    assert len(prior) == 25
    assert all(plane(p)[1][1] != S.Rational(1,6) for p in prior.values())
    a = S.Symbol("a")
    y = R.A.pullback(5, w(0)*w(1), family(a, S.Integer(1)))
    n, I = planes()[49]
    assert {P.dot(n[:3], P.W[i]) for i in y} == {6,8}
    low = {i:y[i] for i in I if i in y}
    assert U.rank(low, {})[:2] == [14,15]
    N = shear(n,tuple(I))
    assert N**3 == S.zeros(len(I))
    v = (S.eye(len(I)) + N + N**2/2)*S.Matrix([low.get(i,0) for i in I])
    sub = {X[i]:v[j] for j,i in enumerate(I)}
    p = next(p for key,p,_,_ in graphs() if key == (49,5))
    assert all(S.cancel(sub[X[i]]-p[i].xreplace(sub))==0 for i in I)


def compute():
    comparison()
    cases = planes()
    rows = list(graphs())
    assert len(rows) == len(set(k for k,p,e,a in rows)) == 41
    cover(rows, cases)
    doc = []
    for key, p, extra, arc in rows:
        print('Verifying', key, flush=True)
        w, I = cases[key[0]]
        h = representative(p, extra, w, I)
        row = dict(
            label=list(key),
            graph=U.A.encode(p),
            section=U.A.encode(h),
        )
        if key == (49, 7):
            ninth_image(h)
        if key in BOUNDS:
            assert extra and arc == "M"
            g,d,_ = U.rank(h, {})
            assert g == 14
            row.update(maximal(key, h, w, d))
        else:
            if key in ((49,0), (49,6)):
                assert arc == "L"
                v = long_arc(key, h)
                row["arc_degree"] = 8
            else:
                seq = transverse(h, arc) if len(arc)>32 else curve(h,arc)
                v = seq[0]
                row["arc_degree"] = len(seq)
            g,d,r = U.rank(h,v)
            assert r == d+1
            row["first"] = U.A.encode(v)
        row.update(orbit=g, saturation=d)
        doc.append(row)
    return doc


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        DEST.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(DEST.read_text()) == result
    print("PASS: nine shear planes, 41 graphs, 35 transverse arcs and six components.")
