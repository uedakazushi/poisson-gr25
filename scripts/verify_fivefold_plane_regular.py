#!/usr/bin/env python3
"""Full-support graphs in the forty regular projective weight planes of Y5."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, combinations_with_replacement
import json
import subprocess

import sympy as S

import verify_fivefold_projective_planes as P
import verify_fivefold_shear_exclusions as U
from verify_fivefold_shear_exclusions import A, X, E, F, bracket, orbit, col, span, evaluate, pfaffian

CERTIFICATE = P.CERTIFICATE.with_name("fivefold_plane_regular.json")
# Plane and graph label, free indices, dependent coefficients, arc or normal count.
GRAPHS = """

0,0;0,11,21,32;;16,24
1,0;1,4,6,9,22;;5,10,13,26:14
2,0;5,11,21,29,31;0=(-x11*x31+x21*x31-2*x21*x5)/(2*x29);36,48
3,0;32,36,57;16=x57/3,24=-5*x57/3;29,41
4,0;8,21,57;3=2*x57,24=x57/2;1,4,6
4,2;8,11,57;3=-2*x57,24=x57/2;1,4,6
4,8;8,11,21,24;16=-2*x24;1,4,6
6,0;21,32,57;3=2*x57,16=-7*x57/5,24=-x57/5;6,9,17,25,30,66:10,15,23,59:8
6,1;11,32,57;3=-2*x57,16=x57/5,24=3*x57/5;?
6,8;11,21,24,32;16=-x24/2;6,9,17,25,30:10,15,23:8
7,0;8,36,57;3=-5*x57/2,24=x57/2,26=-5*x36*x57/(2*x8);4,9,11:1,6
7,1;26,36,57;24=-2*x57;41
7,2;8,36,57;16=5*x57/3,24=-x57/3;9
9,2;6,30,48,61;17=x30/2+2*x61,25=-x30/2,28=-x30/2;14
9,5;6,30,48,61;4=(-35*x30**2-60*x30*x61+20*x61**2)/(16*x48),17=-3*x30/4-x61/2,25=-x30/2,28=3*x30/4+5*x61/2;?
9,8;6,30,48,61;17=x30-x61,25=-x30/2,28=-x30+3*x61;39,46,103
11,0;30,36,61,103;17=-3*x30/2+2*x61,25=-x30/2,28=-x30/2;11
11,1;30,36,61,103;17=-2*x30/3+x61,25=x30/3-x61,28=x30/3-x61;11
11,2;25,36,61,103;17=x61/5,28=-3*x61/5,30=6*x61/5;5,11
11,3;30,36,61,103;17=x30-x61,25=-x30/2,28=2*x30-3*x61;11,21
11,10;28,30,36,103;0=(-3*x28**2+7*x28*x30-2*x30**2)/(2*x103),17=x28-x30,25=-x28/2+x30/2;11,21
11,11;25,30,36,103;0=(-10*x25*x30-5*x30**2)/(4*x103),17=-3*x30/2,28=-x30/2;5,11
14,0;48,57,67;24=-2*x57,35=-2*x67,36=-x48*x57/x67;9,20,33,39,46,60,65:18,37,50,58,69,76,89,100,113:80,87,98,110,111,122:78,90,115
17,0;7,36,48,61;4=(-16*x36*x61*x7+4*x48*x7**2)/(7*x36**2),17=(-5*x36*x61+3*x48*x7)/(7*x36),25=(-x36*x61+2*x48*x7)/(7*x36),28=(-17*x36*x61+6*x48*x7)/(7*x36),30=(2*x36*x61-4*x48*x7)/(7*x36);14,16,24,27,35,42,47,91,103:34,54,64,97,102
17,1;30,36,48,61;17=-3*x30/2+2*x61,25=-x30/2,28=-x30/2;14
17,2;30,36,48,61;17=-2*x30/3+x61,25=x30/3-x61,28=x30/3-x61;103
17,3;7,36,48,61;4=(-16*x36*x61*x7+5*x48*x7**2)/(5*x36**2),17=x61/5,25=(13*x36*x61-5*x48*x7)/(5*x36),28=-3*x61/5,30=(6*x36*x61-5*x48*x7)/(5*x36);?
17,4;25,36,48,61;17=x61/5,28=-3*x61/5,30=6*x61/5;14,42:39
17,5;30,36,48,61;17=x30-x61,25=-x30/2,28=2*x30-3*x61;103
17,6;7,36,48,61;17=(7*x36*x61-2*x48*x7)/(3*x36),25=(-5*x36*x61+x48*x7)/(3*x36),28=(-5*x36*x61+x48*x7)/(3*x36),30=-2*x61;42,103
17,7;7,36,48,61;17=(5*x36*x61-x48*x7)/x36,25=x61,28=x61,30=-2*x61;1
18,4;6,24,75;16=-x24;9
18,7;6,24,73;16=-x24,43=x73;9
22,11;41,46,103;10=-x41,13=x41,15=-x41,23=-x41,39=3*x46/2;26
22,13;10,39,103;;26
23,1;31,56,59;5=x31/2,10=2*x56/5,13=3*x56/5,15=3*x56/5,23=-x56/5,41=7*x56/5;34,54,64,70,97,102
23,2;31,56,59;5=x31/2,10=2*x56/9,13=-5*x56/9,15=-5*x56/9,23=-x56/9,41=-x56/9;M0
23,5;31,41,59;;0
23,7;31,36,56;5=x31/2,10=-2*x56/3,13=-7*x56/3,15=-7*x56/3,23=-11*x56/3,26=x31*x36/(8*x56),41=-11*x56/3;M0
23,8;26,36,56;10=-2*x56/3,13=-x56/3,15=-x56/3,23=-5*x56/3,41=-5*x56/3;M1
23,9;26,36,56;10=2*x56/3,13=x56/3,15=x56/3,23=-7*x56/3,41=5*x56/3;M0
23,10;31,36,56;5=x31/2,10=2*x56/9,13=7*x56/9,15=7*x56/9,23=-13*x56/9,26=-3*x31*x36/(8*x56),41=11*x56/9;M1
23,22;26,36,56;10=-2*x56,13=-x56,15=3*x56,23=-x56,41=-x56;1
23,23;26,31,56;5=x31/2,13=-x56,15=-x56,23=-x56,41=-x56;1
23,24;26,31,56;5=x31/2,13=x56,15=x56,23=-3*x56,41=x56;32
23,25;31,36,41;5=-x31,10=x41,13=2*x41,15=-x41,23=x41,26=x31*x36/(3*x41);M0
23,26;26,31,41;5=2*x31,10=-2*x41,13=2*x41,15=-4*x41,23=-2*x41;M1
23,27;26,31,41;5=3*x31/2,10=-x41,13=x41,15=-x41,23=-x41;103
23,29;15,26,36;;0
23,31;5,10,26;;14
23,32;26,31,36,41;;0
25,17;57,101,109;16=x57/3,24=x57/3,51=x101,53=-x101,83=2*x101,94=-x101;65
25,18;57,101,109;16=x57/2,53=-x101,83=3*x101;19=1,52=-1,62=-1,70=1,77=3,82=3,95=1:18=1,58=-1,76=3
27,15;29,36,41;;2
27,16;15,29,36;;2
29,10;2,66,87;15=x2*x87/x66;16
29,13;2,41,66;;0
30,4;66,71,76;61=x66*x71/x76;63,73
30,5;61,71,76;12=x71,17=x61,40=-x71;8,11
32,0;57,67,91;3=-2*x57/5,14=-x91/5,16=x57/5,24=3*x57/5,27=-x91/5,42=-3*x91/5,47=-2*x91/5,103=-x67*x91/x57;10=-2/5,13=-1/5,15=7/5,23=3/5,39=-4/5,41=3/5,46=-8/5,56=1,64=1:20=1/2,33=3/2,51=-1,53=3,60=-11/2,63=1,65=-15/2,83=-2,94=-7,96=3/2,101=3:19=4,45=6,50=-4,52=2,59=4,70=5,77=-6,82=2,93=-2,95=10,106=-5,108=-10:44=2,49=-2,58=8,69=-20,74=-2,76=16,81=14,89=-20,92=12,105=10,112=-10,123=-20:55=10,68=20,73=16,75=32,86=-5,88=-35,99=55,104=-15,111=-32,119=-15:72=32,80=80,85=40,87=-80,98=-40,110=50,116=-20,118=60,121=-100:79=160,84=-80,115=-80,117=-160,125=-200:90=400,114=-160,124=200:120=800
32,1;57,67,91;3=-6*x57/7,14=-x91,16=3*x57/7,24=5*x57/7,27=x91/7,42=-5*x91/7,47=-2*x91/7,103=-x67*x91/x57;M0
32,2;6,57,91;3=-6*x57/11,14=x91/11,16=15*x57/11,24=13*x57/11,27=-7*x91/11,42=-13*x91/11,47=2*x91/11;M0
32,4;6,57,91;3=-6*x57/5,14=-x91,16=9*x57/5,24=7*x57/5,27=-x91/5,42=-7*x91/5,47=2*x91/5;M0
32,8;6,57,91;14=x91,16=3*x57,24=-x57,27=-x91,42=x91,47=2*x91;22
32,9;6,57,91;14=-x91,16=3*x57,24=-x57,27=x91,42=x91,47=4*x91;22
32,10;6,57,91;14=x91/2,16=3*x57/2,24=x57/2,27=-x91/2,42=-x91/2,47=x91;M1
32,17;6,67,91;14=-3*x91/2,24=-4*x6*x67/(3*x91),35=2*x67,42=-2*x91,57=-2*x6*x67/(3*x91),103=3*x91**2/(2*x6);M0
32,18;67,91,103;14=-x91/4,35=-3*x67/2,42=-x91/2,47=-x91/2;5,21:2
32,19;67,91,103;14=-x91/4,27=-2*x91,35=x67/2,42=-x91/2,47=-x91/2;M1
32,20;67,91,103;14=-10*x91/7,27=-x91/2,35=7*x67/2,42=-2*x91,47=x91;M1
32,21;35,57,91;3=-6*x57/17,14=-5*x91/17,16=-3*x57/17,24=7*x57/17,27=-x91/17,42=-7*x91/17,47=-10*x91/17,103=-x35*x91/x57;M0
32,22;6,57,91;3=6*x57/7,14=-x91/7,16=3*x57/7,24=5*x57/7,27=x91,35=-108*x57*x91/(49*x6),42=-5*x91/7,47=16*x91/7,103=108*x91**2/(49*x6);M0
32,23;35,57,91;3=-6*x57,14=-x91,16=-3*x57,24=-x57,27=-5*x91,42=x91,47=-2*x91,103=-x35*x91/x57;M0
32,24;14,67,103;;2
32,28;47,57,67,91;14=-x91,24=-x57,27=x91,35=(x47*x67-x67*x91)/(3*x91),42=x91,103=(5*x47*x67-8*x67*x91)/(3*x57);M0
32,29;47,57,67,91;14=x47/2,24=-x57,27=-x47/2,35=-x67,42=x91,103=(5*x47*x67-2*x67*x91)/(2*x57);22
32,30;35,57,67,91;103=(-x35*x91-x67*x91)/x57;0,5,21,29:2
32,31;35,57,67,91;14=x91/2,24=-x57,27=-x91/2,42=x91,47=x91,103=(-2*x35*x91+x67*x91)/(2*x57);M2
32,32;47,67,91,103;14=x47/2,27=-x47/2,35=-x67,42=5*x47/2;22
33,10;2,71,96;12=-5*x71,20=3*x96/7,33=x96,40=-7*x71,60=-3*x96/7,63=-2*x96/7,65=-3*x96/7;M0
35,31;41,66,102;34=-x102,54=-x102,64=-x102,97=2*x102;4
36,8;48,71,102;40=x71/2,54=x102,97=-x102/3;39=-3,45=3,46=-3,52=3,77=-1,82=3,93=-3,95=1:37=9,43=9,73=-9,75=3
36,9;48,71,102;12=-x71/9,34=x102/7,40=5*x71/9,54=x102,64=x102/7,97=-2*x102/7;M0
36,19;48,71,102;12=-x71/3,34=x102,38=-2*x71/3,40=x71/3,54=3*x102,64=x102,97=-2*x102;50
37,16;22,40,96;1=-x22/2,12=2*x40/3,20=x96/3,33=x96,60=-x96/3,63=-x96/3,65=-x96/3;M0
37,17;12,63,84;1=x12*x63/x84;13
37,23;22,40,96;117=x40*x96/x22;24,43
38,5;75,91,96;32=-x91*x96/(12*x75),33=x96/2,42=-x91/3,43=2*x75,60=x96/2,63=-x96/2,65=x96/4,73=-2*x75;M0
38,10;32,91,96;14=-2*x91/9,20=-x96/3,27=x91/9,33=7*x96/3,42=-5*x91/9,47=-4*x91/9,60=5*x96/3,63=-4*x96/3,65=5*x96/3;M0
38,11;32,91,96;20=-x96/3,27=x91/3,33=x96,42=-x91/3,47=-2*x91/3,60=x96/3,63=-2*x96/3,65=x96/3;M1
38,13;32,91,96;14=-x91/7,20=-x96/5,27=x91/7,33=x96,42=-3*x91/7,47=-2*x91/7,60=3*x96/5,63=-4*x96/5,65=3*x96/5;M0
38,14;32,91,96;14=x91/5,20=-x96,27=-x91/5,33=x96,42=x91/5,47=2*x91/5,60=-x96,63=-2*x96,65=3*x96;109
38,15;32,91,96;14=-x91/5,20=-x96,27=x91/5,33=5*x96,42=-3*x91/5,47=-4*x91/5,60=3*x96,63=-2*x96,65=3*x96;M0
38,24;37,75,91;42=-x91/2,43=3*x75,73=-3*x75;M1
38,27;33,37,43;27=x33*x37/x43;3,8
38,28;32,47,91,96;14=x47/2,27=-x47/2,42=x47/2;103,109
39,7;96,101,109;20=-9*x96,33=x96,51=5*x101/7,53=-x101/7,60=11*x96,63=-6*x96,65=11*x96,83=10*x101/7,94=-5*x101/7;M0
39,8;96,101,109;20=11*x96,33=x96,51=5*x101/9,53=x101/9,60=-13*x96,63=10*x96,65=-21*x96,83=10*x101/9,94=-7*x101/9;M0
39,15;9,71,96;12=-3*x71/7,20=5*x96,33=x96,40=-x71/7,60=-5*x96,63=2*x96,65=-5*x96;M0
39,25;9,38,51;20=-x51*x9/x38;45
39,36;65,71,101;12=-x71/3,20=-x65,51=x101,60=x65,63=-x65/2,83=2*x101,94=-x101;8=1/3,19=-2,37=1/3,50=2,59=-1/2,62=1,77=1,82=-7/2,93=1/2,113=1:18=1,49=-7/6,58=-1,69=1,74=1/2,76=1/2,81=-11/6,89=1,92=1,100=1/2,105=1,107=-1/2:43=1/6,55=1/2,68=-1/4,75=1/3,86=-1,88=1,99=1/2,104=-1,111=-1/6,119=1/2:72=1/6,80=1/2,85=-5/6,87=-5/4,98=1/4,110=1/2,116=3/4,118=1/2,121=5/12:79=7/12,84=-1/2,115=5/6,117=1/12:90=1/2,114=-1/12,124=-5/12:120=1/24
39,43;65,101,109;51=x101,53=-x101,83=2*x101,94=-x101;32
"""


def planes():
    data = json.loads(P.CERTIFICATE.read_text())
    result = []
    for a, b, c, m in data["remaining"]:
        if a > b > 0 and abs(c) not in (a, b):
            I = [i for i, w in enumerate(P.W) if P.dot((a, b, c), w) == m]
            result.append((len(I), [a, b, c, m], I))
    assert len(result) == 40
    return sorted(result)


def pairs(field):
    if not field:
        return {}
    return {int(i): S.sympify(x) for i, x in (p.split("=") for p in field.split(","))}


def graphs():
    for row in GRAPHS.split():
        nk, free, dep, arc = row.split(";")
        p = {int(x): X[int(x)] for x in free.split(",")}
        p.update(pairs(dep))
        yield tuple(map(int, nk.split(","))), dict(sorted(p.items())), arc


def section(p):
    free = [i for i, v in p.items() if v == X[i]]
    assert {X[i] for i in free} == set().union(*(v.free_symbols for v in p.values()))
    triple = next(u for u in combinations(free, 3) if P.spans_plane(u))
    h = {i: S.cancel(v.subs({X[j]: 1 for j in triple})) for i, v in p.items()}
    assert all(v and not v.has(S.zoo, S.nan) for v in h.values())
    return h


def verify_cover(rows, cases):
    programs = []
    for n, (_, _, I) in enumerate(cases):
        ps = [p for (m, k), p, a in rows if m == n]
        assert all(set(p) <= set(I) and P.spans_plane(p) for p in ps)
        mon = ",".join("x%d*x%d*x%d" % u for u in combinations(I, 3) if P.spans_plane(u))
        prog = U.cover(n, I, ps)
        assert prog.count("ideal K=1;") == 1 and mon
        programs.append(prog.replace("ideal K=1;", f"ideal K={mon};"))
    proc = subprocess.run(
        ["Singular", "-q"], input="\n".join(programs) + "\nquit;\n",
        capture_output=True, text=True, check=True,
    )
    log = proc.stdout + proc.stderr
    assert not any(v in log for v in ("FAIL", "?", "error", "ERROR", "halt")), log[:500]
    assert [v for v in log.splitlines() if v.startswith("DONE")] == [
        f"DONE{i}" for i in range(len(cases))
    ]


def curve(p, desc):
    if "=" in desc:
        seq = [p] + [pairs(v) for v in desc.split(":")]
    else:
        seq = [p]
        for i, field in enumerate(desc.split(":"), 1):
            supp = list(map(int, field.split(","))) if field else []
            fixed = {max(supp): S.Integer(1)} if i == 1 else {}
            rhs = {}
            for j in range(1, i):
                A.add(rhs, A.pair(seq[j], seq[i-j]), S.Rational(-1, 2))
            seq.append(A.solve(p, supp, fixed, A.tidy(rhs)))
    for d in range(2 * len(seq) - 1):
        z = {}
        for i in range(max(0, d + 1 - len(seq)), min(len(seq), d + 1)):
            A.add(z, A.pair(seq[i], seq[d-i]))
        assert not A.tidy(z)
    return seq[1:]


def maximal(key, p, g, d, m):
    params = sorted(set().union(*(v.free_symbols for v in p.values())), key=str)
    assert len(params) == d - g <= 1
    at = {x: 103 for x in params}
    q = U.get(p, at)
    assert not bracket(q, q)
    T = orbit(q)
    assert len(span(T)) == g
    for x in params:
        T.append(col(U.get({i: v.diff(x) for i, v in p.items()}, at)))
    M = span(T)
    D = span([bracket(q, e) for e in E])
    ev = len(span(evaluate(T)))
    assert len(M) == d and len(D) == 126 - d - m
    assert any(pfaffian(q, *t) for t in combinations(range(5), 4))
    extra = []
    for v in D.relations:
        if M.add(col(U.co(v)), len(M) + 30)[0]:
            extra.append(v)
    assert len(extra) == m
    obs = [D.solve(bracket(U.co(v), U.co(w)))[0]
           for v, w in combinations_with_replacement(extra, 2)]
    assert len(span(obs)) == m*(m+1)//2
    if params and m:
        assert key == (32, 31)
        for v in extra:
            a = A.solve(p, sorted(v), {max(v): S.Integer(1)}, {})
            assert not A.pair(p, a)
            assert all(
                S.cancel(a[i].subs(at) - S.Rational(str(v[i]/v[max(v)]))) == 0
                for i in v
            )
    return dict(jacobi=len(D), evaluation=ev, length=1+m,
                parameter={str(x): y for x, y in at.items()},
                normals=[{str(i): str(t) for i, t in v.items()} for v in extra])


def compute():
    cases = planes()
    rows = list(graphs())
    assert len(set(key for key, p, a in rows)) == len(rows) == 102
    verify_cover(rows, cases)
    doc = []
    for key, p, a in rows:
        h = section(p)
        arc = [] if a == "?" or a.startswith("M") else curve(h, a)
        g, d, r = U.rank(h, arc[0] if arc else {})
        assert r == d + int(bool(arc)) and d == g + sum(z == X[i] for i, z in p.items()) - 3
        record = dict(label=key, graph=A.encode(p), section=A.encode(h), orbit=g, dimension=d)
        if arc:
            record["arc"] = list(map(A.encode, arc))
        elif a.startswith("M"):
            record.update(maximal(key, h, g, d, int(a[1:])))
        else:
            record["separate_check"] = True
            at = {X[61]: 2}
            z = U.get(h, at)
            T = orbit(z)
            if key[0] != 6:
                T.append(col(U.get({i: v.diff(X[61]) for i, v in h.items()}, at)))
            assert len(span(T)) == d
            assert any(pfaffian(z, *t) for t in combinations(range(5), 4))
            record["evaluation"] = len(span(evaluate(T)))
            assert record["evaluation"] == {6: 8, 9: 10, 17: 9}[key[0]]
        doc.append(record)
    totals = Counter((r["dimension"], r["length"]) for r in doc if "length" in r)
    assert totals == {(14, 1): 18, (14, 2): 4, (15, 1): 4, (15, 2): 4, (15, 3): 1}
    assert [r["label"] for r in doc if "separate_check" in r] == [(6, 1), (9, 5), (17, 3)]
    return dict(planes=[z[1] for z in cases], pieces=doc)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    doc = compute()
    payload = json.dumps(doc, indent=2) + "\n"
    if args.write:
        CERTIFICATE.write_text(payload)
    assert payload == CERTIFICATE.read_text()
    print("Verified 40 regular planes, 102 graphs, 68 arcs and 31 maximal orbit saturations.")
