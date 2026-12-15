#!/usr/bin/env python3
"""Reduced fourfold affine covering for nonzero modular vector.

Independent of the old affine eliminations. Only Python's standard library.
The 18 arcs given below are input witnesses; each full Schouten identity is
reconstructed from the Euler basis. There is no need to identify the targets.
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement as pairs
import json
from pathlib import Path

from verify_fourfold_component_slices import (
    POINTS, Space, lie, linear, pfaffian, plus, schouten, unit, unpack,
)
from verify_fourfold_gaussian_lifts import B, V, W, Poly, X, sub

HERE = Path(__file__).resolve().parent
OUTPUT = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "fourfold_affine_escapes.json"
assert W[0] == [42, 44, 45, 53, 54, 55]
S, D, T = "SDT"
MODULAR = {S: {0:1, 3:1}, D: unit(1), T: unit(0)}
ORIGIN = {S: {41:F(1,3), 52:F(-1,3)}, D: {43:F(1,3)}, T: {52:F(-1,3)}}
DIRECTIONS = {
    S: [unit(20), {34:1, 25:-1}, {10:1, 19:-1, 35:1}, unit(48),
        {32:-1, 39:1, 50:1}, {17:1, 51:1}],
    D: [unit(17), {20:F(1,2), 32:1}, unit(35), {19:F(1,2), 48:1},
        unit(50), {34:1, 51:1}],
    T: [unit(20), unit(34), {19:-1, 35:1}, unit(39), unit(48), unit(50), unit(51)],
}


def top(kind, args):
    assert len(args) == len(DIRECTIONS[kind])
    return plus(ORIGIN[kind].copy(), linear(DIRECTIONS[kind], dict(enumerate(args))))


def div_and_translation(p, v):
    # p is homogeneous linear. Pack the two outputs with disjoint keys.
    out = {}
    for ((i, j), (k,)), c in p.items():
        if k == i:
            plus(out, {(j,): c})
        if k == j:
            plus(out, {(i,): -c})
        if k in v:
            plus(out, {(i, j): v[k]*c})
    return out


def equations(parts):
    out = defaultdict(Poly)
    for i, j in pairs(range(len(parts)), 2):
        mon = tuple(k-1 for k in (i, j) if k)
        p, q = [unpack(linear(B, parts[k])) for k in (i, j)]
        for key, c in schouten(p, q).items():
            out[key][mon] = c*(1 if i == j else 2)
    return list(out.values())


def same_space(rows, goals):
    reduced = Space(rows)
    assert len(reduced) == len(Space(goals))
    assert all(not reduced.reduce(p)[0] for p in goals)
    return len(reduced)


def model(kind):
    v = MODULAR[kind]
    directions = DIRECTIONS[kind]
    n = len(directions)
    cols = [div_and_translation(B[j], v) for j in W[1]]
    assert len(Space(cols)) == 16-n and len(Space(directions)) == n
    assert div_and_translation(linear(B, ORIGIN[kind]), v) == {(i,): c for i, c in v.items()}
    for k, col in enumerate(directions):
        p = linear(B, col)
        assert not div_and_translation(p, v)
        if kind in (S, D):
            h = [1, -3, -1, -1, -5, -3][k] if kind == S else [3, 1, -1, -1, -5, -3][k]
            for j in col:
                deriv = lie(V[6], unpack(B[j]))
                assert any(lie_w == h or (kind == S and (lie_w-h) % 3 == 0)
                           for lie_w in range(-6,7) if deriv == plus({}, B[j], lie_w))
    a,b,c,d,e,f,g = X[:7]
    i,j,k,l,m,o = X[n:n+6]
    eq = equations([ORIGIN[kind]] + directions + [unit(t) for t in W[0]])
    pure = [p for p in eq if all(t < n for u in p for t in u)]
    mixed = [p for p in eq if p not in pure]
    assert all(sum(t >= n for t in mon) == 1 for p in mixed for mon in p)
    if kind == S:
        goals = [a+15*c*d+(15*f-3)*e, d-15*a*e-(15*f-3)*c,
                 (30*b-1)*a+30*c*c+8*e, (30*b-1)*d+30*e*e-8*c,
                 b*(6*f+1)-6*c*e, a*d-b-f*f+F(1,3)*f]
    elif kind == D:
        goals = [2*a*(3*c+1)-3*b*b, 6*a*f-b*(3*d+2), 15*b*e-f*(15*d-2),
                 (6*c-1)*e-6*f*f, 12*a*e-3*b*f+(3*d-1)*(c-2*d)]
        v = sub([0,1,4,5], [0]*4)
        same_space([p.sub(v) for p in mixed],
                   [(6*c+3*d+4)*i, 6*(c-2*d)*j+(4-3*d)*m, (3*c-2)*l])
    else:
        goals = [a+15*b*d+15*c*e-d, 6*a*b+3*b*d+6*c*c+3*c*e+d,
                 a*d, a*e-5*c*d, 3*a*f-6*b*e+c*(1+3*g), b*(1+6*g)-6*c*f]
        v = sub([0,2,3,4,6], [0,0,0,0,F(-1,6)])
        same_space([p.sub(v) for p in mixed],
                   [(6*b+5)*i, 6*f*i+(2-3*b)*k, j-2*f*k+2*b*m])
        v = sub([0,1,2,3], [0]*4)
        same_space([p.sub(v) for p in mixed],
                   [(2-3*g)*i+3*e*k, 6*f*i-6*e*j+2*k, (3*g+2)*j-3*f*k])
    return [n, same_space(pure, goals), len(Space(mixed))]


def simple():
    # p=a/c. Substitute b=(p*c)^2-f^2+f/3 and f=1/5+p*(c+1/15).
    p, c = X[:2]
    f = F(1,5)+p*(c+F(1,15))
    b = p*p*c*c-f*f+F(1,3)*f
    A = 2*p*p*p+p*p-15
    C = A+p*p+3*p+135
    u = 30*b*p-p-8+30*c
    v = b*(6*f+1)+6*c*c
    assert 15*u == -30*A*c-C
    # Substitute c=-C/(30*A) with denominators cleared.
    res = Poly()
    for m,a in v.items():
        assert m.count(1) <= 2
        r = Poly(a)
        for j in m:
            r = r*(p if j == 0 else -C)
        for _ in range(2-m.count(1)):
            r = r*(30*A)
        res += r
    assert res == 12*(p-2)*(p+3)*(p+7)*(p+13)*A
    points = {}
    for i, (p,c) in enumerate([(2,-1),(-3,F(1,24)),(-13,F(-1,32)),(-7,F(-1,40))], 1):
        f = F(1,5)+p*(c+F(1,15))
        b = p*p*c*c-f*f+F(1,3)*f
        points["S"+str(i)] = top(S, [p*c,b,c,p*c,-c,f])
    for i, f in enumerate([0,F(1,3),F(-1,6)], 5):
        points["S"+str(i)] = top(S, [0,F(1,3)*f-f*f,0,0,0,f])
    return points


def double():
    data = [
        [1,0,F(-1,3),F(1,3),0,0],
        [0,0,2,F(1,3),0,0],
        [F(-1,2),1,F(-4,3),F(-2,3),0,0],
        [1,0,F(-1,3),F(-1,6),0,0],
        [0,0,4,2,0,0],
        [0,0,F(1,6),F(1,12),1,0],
        [0,0,F(1,6),F(1,3),1,0],
        [F(8,27),F(4,27),F(-8,27),F(2,27),F(-2,27),F(5,27)],
        [0,0,F(4,15),F(2,15),F(1,10),F(1,10)],
    ]
    points = {"H"+str(i): top(D,row) for i,row in enumerate(data,1)}
    jumps = [(F(-5,6),F(1,3)), (F(-8,15),F(-4,15)),
             (F(2,3),F(1,3)), (F(8,3),F(4,3))]
    for i,(c,d) in enumerate(jumps,1):
        points["V"+str(i)] = top(D,[0,0,c,d,0,0])
    return points


def triple():
    return {"T0":top(T,[0,2,0,0,0,0,F(-1,6)]),
            "T1":top(T,[0,F(2,3),0,0,0,0,F(-1,6)]),
            "T2":top(T,[0,F(-5,6),0,0,0,0,F(-1,6)]),
            "T3":top(T,[0,0,0,0,1,0,F(2,3)])}


# Each line gives one Euler coefficient vector at t^i r^j in the named arc.
ARCS = """
H1 0 0 17=1 19=1/6 35=-1/3 43=1/3 45=-2/9 48=1/3
H1 1 0 14=-1/2 15=1 31=-1 35=1/3 38=1 41=-2/3
H1 2 0 31=1
H2 0 0 19=1/6 43=1/3 48=1/3
H2 0 1 35=1
H2 1 0 14=-1/2 15=1 38=1
H2 1 1 31=3
H3 0 0 17=-1/2 19=-1/3 20=1/2 32=1 35=-4/3 43=1/3 44=1/18 45=1/36 48=-2/3
H3 1 0 5=-1/2 7=3/4 8=1 9=-3/4 10=-1/24 14=1 15=-2 16=1 22=-3/2 24=5/2 25=1/12 31=-4 36=-1 38=1 39=1/6 40=1/3 41=1/6 43=1/3
H3 2 0 7=1/4 9=-1/4 22=-1/2 24=1/2 36=-1 38=1
H4 0 0 17=1 19=-1/12 35=-1/3 43=1/3 45=4/9 48=-1/6
H4 1 0 14=1/4 15=-1/2 31=-1 38=1 41=4/3 43=1/3
H4 2 0 38=1
H6 0 0 19=1/24 35=1/6 43=1/3 48=1/12 50=1
H6 1 0 14=-1/48 15=1/24 31=1/12 33=-2 38=1/6 46=1
H6 2 0 12=-1/4 28=-1
H7 0 0 19=1/6 35=1/6 43=1/3 48=1/3 50=1 55=1
H7 1 0 5=1 8=-1/2 16=-1/2 18=-2 19=3 24=-1/2 29=-2 30=-1 35=3 36=-1 37=-1 47=1 50=6
H7 2 0 5=9 29=-18
H9 0 0 19=2 34=3 35=8 43=10 48=4 50=3 51=3 55=1
H9 1 0 14=-4/3 15=8/3 18=8/3 29=2/3 30=4/3 31=16/3 37=10/3 38=20/3 43=8/15 46=3 47=14/3 49=1 50=1/3 51=2/3 52=-4/5
H9 2 0 37=8/45 38=16/45 46=4/15 47=8/15 49=4/45
S1 0 0 10=-1 17=-5/3 19=1 20=-2 25=-2/3 32=-1 34=2/3 35=-1 39=1 41=1/3 42=2/3 45=2/3 48=-2 50=1 51=-5/3 52=-1/3 53=-2/3 54=2 55=2/3
S1 1 0 5=1/6 7=1 8=-1/3 9=1 14=1/6 15=-4/3 16=8/3 18=5/3 22=1/2 24=1/6 29=1/6 30=-1/6 31=5/6 33=1/2 36=-5/3 37=1/3 38=-4/3 41=1 46=-1 47=8/3 49=1 52=-1
S1 2 0 7=1 9=1 15=-1 16=3 18=1 22=1/2 24=1/2 30=-1/2 31=3/2 33=1/2 36=-1 38=-1 46=-1 47=3 49=1
S3 0 0 10=-1/32 17=-25/96 19=1/32 20=13/32 25=-1/96 32=-1/32 34=1/96 35=-1/32 39=1/32 41=1/3 42=-1/32 45=1/32 48=13/32 50=1/32 51=-25/96 52=-1/3 53=1/32 55=1/32
S3 1 0 5=1/9 7=-1 8=1/9 10=1/12 16=25/9 17=-1/4 18=-13/9 19=1/12 20=1/4 24=-2/9 29=-1/9 30=-2/9 36=-13/9 37=1/9 39=1/12 40=-1/8 41=3/8 43=-1/8 47=-25/9 48=1/4 49=1 50=-1/12 51=-1/4 52=-3/8
S3 2 0 7=-1 8=1/3 16=3 18=-1 36=-1 37=1/3 47=-3 49=1
S6 0 0 17=1/3 41=1/3 51=1/3 52=-1/3 54=-4/81
S6 1 0 14=4 15=1 17=-1/9 31=2 38=1 41=1/3 51=-1/9 52=-1/3
S6 2 0 15=1 31=2 38=1
S7 0 0 17=-1/6 25=1/12 34=-1/12 41=1/3 51=-1/6 52=-1/3
S7 1 0 14=-1/2 15=1 23=-3/4 31=2 38=1
T0 0 0 51=-1/6 52=-1/3
T0 0 1 34=1
T0 1 0 14=1/18 15=-1/9 31=-2/9 38=-1/9
T0 1 1 23=-1
T1 0 0 34=2/3 45=1 51=-1/6 52=-1/3
T1 1 0 20=4 32=-4 33=4 39=-2 40=-2 46=1
T1 2 0 10=6 14=-9 15=-6 27=6 31=-18 38=-3
T1 3 0 9=36 13=-18 22=-36 26=-18
T1 4 0 2=108 6=-54
T2 0 0 34=-5/6 42=1 51=-1/6 52=-1/3
T2 1 0 19=-40/9 35=20/9 43=10/9 48=1/9
T2 2 0 49=10
T3 0 0 42=1 48=1 51=2/3 52=-1/3
T3 1 0 32=3 39=3 40=-3 46=-3 49=1
T3 2 0 29=9 30=-9 37=-9
T3 3 0 27=-27
V1 0 0 19=1/6 35=-5/6 42=1 43=1/3 48=1/3
V1 1 0 17=-8 18=-2 25=-8 29=-5 30=-1 37=-1 41=-8 47=1
V1 2 0 5=-80 8=16 16=16 24=16 36=32
V3 0 0 19=1/6 35=2/3 43=1/3 48=1/3 53=1
V3 1 0 14=-1/2 15=1 19=3/2 31=2 38=1 48=-3
V3 2 0 14=9/2
V4 0 0 19=2/3 35=8/3 43=1/3 48=4/3 54=1
V4 1 0 14=-1/2 15=1 20=-1/6 23=-3/4 31=2 32=-1/3 38=1 39=-1/12 40=-1/24
"""

def vector(words):
    return {int(j): F(c) for j,c in [x.split("=") for x in words]}


def witnesses(points):
    result = defaultdict(dict)
    for line in ARCS.strip().splitlines():
        name,i,k,*words = line.split()
        result[name][int(i),int(k)] = vector(words)
    fixed = {"S2":points["S2"], "S4":points["S4"],
             "H8":plus({44:4,45:-8,55:1},points["H8"],27),
             "V2":plus(unit(42),points["V2"])}
    for line in POINTS:
        key,*words = line.split()
        name = {"dbl":"S2","cub":"S4","md":"H8","vt":"V2"}.get(key)
        if name:
            assert name not in result
            assert fixed[name] == vector(words)
            result[name][0,0] = fixed[name]
    return result


def check_curve(name, arc, leading):
    # Verify polynomial identities in both parameters, without interpolation.
    data = {key: unpack(linear(B,row)) for key,row in arc.items()}
    eq = defaultdict(dict)
    for (i,k),(j,l) in pairs(arc,2):
        plus(eq[i+j,k+l], schouten(data[i,k],data[j,l]), 1 if (i,k)==(j,l) else 2)
    assert not any(eq.values())
    deg = max(i for i,k in arc)
    order = max(k for i,k in arc)
    assert 0 <= order <= 1 and 0 <= deg <= 4
    assert (order == 1) == (name in ("H2","T0"))
    assert (deg == 0) == (name in ("S2","S4","H8","V2"))
    assert (deg > 0) == any(j not in W[0]+W[1] for row in arc.values() for j in row)
    var = arc.get((0,1), {})
    assert var == (unit(35) if name == "H2" else unit(34) if name == "T0" else {})
    p = plus(arc[0,0].copy(), var, 2)
    scale = {"H8":27, "H9":30}.get(name,1)
    assert {j:c for j,c in p.items() if j not in W[0]} == plus({}, leading,scale)
    if name == "T0":
        assert not any(i in p for i in W[0])
    beta = unpack(linear(B,p))
    assert pfaffian(beta)
    cols = [lie(v,beta) for v in V] + [linear(B,p)]
    hdim = len(Space(cols))
    rank = len(Space(cols+[linear(B,var)]))
    assert rank == (8 if name == "T3" else 7)
    return {"degree":deg, "parameter_degree":order, "H":hdim, "rank":rank}


def check_factor(v, coords):
    # v wedge p = 0 tested on all coefficients.
    beta = unpack(linear(B,coords))
    for i,j,k in ((0,1,2),(0,1,3),(0,2,3),(1,2,3)):
        x = {}
        for l in range(3):
            plus(x,beta[j,k],v.get(i,0))
            i,j,k = j,k,i
        assert not x


def check_table(path, arcs):
    """Independently decode the optional human-readable coefficient table."""
    from re import fullmatch, findall
    text = path.read_text(encoding="utf-8")
    text = text.split(r"\bottomrule\endfoot")[1].split(r"\end{longtable}")[0]
    seen = defaultdict(dict)
    row = None
    label = ""
    for line in text.strip().splitlines():
        if line.startswith(r"\addlinespace"):
            continue
        heading,ij,den,body = line.split("&")
        if heading:
            assert fullmatch(r"\$[SHVT]_[0-9]\$",heading)
            label = heading[1]+heading[3]
        if ij:
            assert fullmatch("[0-9]{2}",ij) and int(den)>0
            key = tuple(map(int,ij))
            assert label and key not in seen[label]
            seen[label][key] = row = {}
            scale = int(den)
        else:
            assert not den and not heading and row is not None
        assert body.startswith("$") and body.endswith("$\\\\")
        expr = body[1:-3].removeprefix(r"\qquad{}")
        terms = findall(r"([+-]?)([0-9]*)\[([0-9]+)\]",expr)
        assert terms and "".join(a+b+"["+c+"]" for a,b,c in terms) == expr
        for sig,c,j in terms:
            assert int(j) not in row
            row[int(j)] = F(int(sig+(c or "1")),scale)
    assert dict(seen) == {name:p for name,p in arcs.items() if len(p)>1}



def main():
    if not __debug__:
        raise RuntimeError("Verification requires enabled assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--check-table",type=Path,
                        help="compare the optional paper table with the exact arc coefficients")
    args = parser.parse_args()
    atlas = {k:model(k) for k in MODULAR}
    points = simple() | double() | triple()
    arcs = witnesses(points)
    assert set(arcs) == set(points) - {"S5","H5"}
    if args.check_table:
        check_table(args.check_table, arcs)
    table = {}
    for name,p in sorted(points.items()):
        beta = unpack(linear(B,p))
        assert not schouten(beta,beta)
        rank = len(Space(schouten(beta,unpack(B[j])) for j in W[0]))
        assert rank == (2 if name[0]=="V" or name in ("T1","T2","T3") else 3)
        table[name] = {"constant_rank":rank}
        if name in arcs:
            table[name].update(check_curve(name,arcs[name],p))
    check_factor(MODULAR[S], points["S5"])
    check_factor(MODULAR[D], ORIGIN[D])
    check_factor(MODULAR[D], points["H5"])
    for p in [ORIGIN[T], *DIRECTIONS[T][4:], *(unit(i) for i in W[0][3:])]:
        check_factor(MODULAR[T], p)
    data = {"models":atlas, "families":table, "arcs":ARCS.strip().splitlines()}
    source = json.dumps(data, indent=2, sort_keys=True) + "\n"
    if args.write:
        OUTPUT.write_text(source,encoding="utf-8")
    assert OUTPUT.read_text(encoding="utf-8") == source
    print("OK: nonzero modular fibers, 18 full Jacobi deformations and 4 remaining families")


if __name__ == "__main__":
    main()
