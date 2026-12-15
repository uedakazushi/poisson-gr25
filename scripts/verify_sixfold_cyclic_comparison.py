"""Check the overlaps with the two-torus families and separate 13 further components."""
from itertools import combinations
from collections import Counter
import json

import sympy as S
from sympy.matrices.normalforms import smith_normal_form
from verify_sixfold_cyclic_all import TARGET, PAIRS, DIHEDRAL
from verify_mixed_finite_stabilizer import COEFFICIENTS
from verify_rank_four_component import INPUTS
import polyvectors as P


def read(name):
    return json.loads((TARGET.parent / ("sixfold_" + name + ".json")).read_text())


data = read("cyclic_all")
rays = [(tuple(x), tuple(map(S.Rational, h))) for _, x, h, _ in data["rays"]]
assert len(set(rays)) == len(rays) == 50
records = {tuple(r["indices"]): r for r in data["classes"] if r["forced_zero"]}
assert Counter(map(len, records)) == {1: 1, 2: 18, 3: 35, 4: 17, 5: 5, 6: 1}
matches = {}


def contraction(w, s):
    h = [S.S.Zero] * 5
    for (i, j), a in zip(PAIRS, s):
        y = S.sympify(a)
        h[j] += y * (w[i] - w[4])
        h[i] -= y * (w[j] - w[4])
    h[4] = -sum(h)
    return tuple(S.expand(y) for y in h)


def match(label, order, ws, s):
    word = tuple(map(int, order[:4] + "4"))
    hs = [contraction(w, s) for w in ws]
    assert len(hs) == 2
    images = []
    for eps, shift in DIHEDRAL:
        p = [word[(eps*j + shift) % 5] for j in range(5)]
        images.append(tuple(sorted(
            rays.index((tuple(w[i] for i in p), tuple(eps*h[i] for i in p)))
            for w, h in zip(ws, hs))))
    k = min(images)
    assert k in records and k not in matches
    matches[k] = label


pairs = read("t2_pair")
for n in ("11", "13"):
    for t in pairs[n]["standard_orbits"]:
        z = t["representative"]
        row = pairs[n]["rows"][z[:2]]
        rec = next(x for x in row["standard"] if x["order"] == z[2:])
        assert rec["rank"] == 4
        match(("P", int(n), z), z[2:], row["weights"], rec["cartan"])

triples = read("t2_triple")["planes"]
for k, (a, b) in {"12": [(-1,1,0,-1,1), (1,-1,1,-1,0)],
                  "14": [(0,0,1,-2,1), (1,1,-1,0,-1)]}.items():
    c = tuple(-x-y for x,y in zip(a,b))
    ws = {z: tuple((1 if z.islower() else -1)*y for y in v)
          for z, v in zip("abcABC", [a,b,c] * 2)}
    for row in triples[k]["ordinary"]:
        if row["rank"] != 4:
            continue
        match(("T", int(k), row["index"]), row["order"],
              [ws[z] for z in row["pair"][:2]], row["coefficients"][6:12])

root = read("torus_one_root")
for n, orders in [("2", ["0213", "0312"]), ("8", ["0123_0", "0123_1", "0213"])]:
    rows = root[n]["-1"]["pairs"]
    for j, tag in enumerate(orders):
        r = next(row for row in rows if row["order"] == tag)
        a = [root[n]["positive"][g[0]] for g in root[n]["groups"]]
        ws = [tuple(int(k==i)+int(k==l)-int(k==u)-int(k==v) for k in range(5))
              for u,i,v,l in a]
        match(("R", int(n), j + (2 if n == "8" else 0)), tag, ws, r["coordinates"])

assert len(matches) == 18
print("Pairs")
for c, v in sorted(matches.items()):
    print(c, v)


def unit(i, j):
    m = S.zeros(5)
    m[i,j] = 1
    if i == j:
        m[4,4] = -1
    return m


basis = [unit(i,j) for i,j in P.labels]


def bracket_lift(z):
    h = S.zeros(5)
    a = []
    for k,w in z.items():
        i,j = P.gpairs[k]
        x,y = basis[i], basis[j]
        a.append((x,y,w))
        h += w*(x*y-y*x)
    return h,a


def pairing(z,v):
    h,a = bracket_lift(z)
    g,b = bracket_lift(v)
    base = sum(2*w*t*((x*k).trace()*(y*u).trace()-(y*k).trace()*(x*u).trace())
               for x,y,w in a for u,k,t in b)
    return base - S.Rational(2,5)*(h*g).trace()


def weight(k, lam):
    return sum(lam[i]-lam[j] for i,j in (P.labels[l] for l in P.gpairs[k]))


# In the six-parameter C4 family every term in the A_i is positive;
# the four terms in q have weights 3,6,2,1.
lam = (3,0,0,0,1)
q_terms = ((0,0,0,1), (0,2,0,3), (4,1,4,3), (4,2,4,4))
assert [lam[i]-lam[j]+lam[k]-lam[l] for i,j,k,l in q_terms] == [3,6,2,1]
assert all(weight(k,(3,0,0,0,1)) > 0 for row in INPUTS for k in row)
# C_{25,fin}
for i, q in enumerate(COEFFICIENTS):
    assert all(weight(k,(0,3,6,1,4)) == -5+2*i for k in q)
pairs_fin = [pairing(COEFFICIENTS[i], COEFFICIENTS[5-i]) for i in range(3)]
assert pairs_fin == [-27337500, 0, 27337500]
print("C25fin", pairs_fin)
print("New components")
table = []
for c,r in records.items():
    if not r["maximal"] or r["cycle"]:
        continue
    x = S.Matrix([rays[i][0][:4] for i in c])
    rank = r["rank"]
    assert x.rank() == rank and rank in (3,4)
    torsion = tuple(abs(n) for n in smith_normal_form(x,domain=S.ZZ).diagonal() if abs(n)>1)
    dim = 21 + len(c)
    st = {P.gpairs.index((P.labels.index((i,j)), P.labels.index((j,i)))): 1
          for i,j in combinations(range(5),2)}
    st.update({P.gpairs.index((20+i,20+j)): S.Rational(s)
               for (i,j),s in zip(PAIRS,r["cartan"])})
    tr = pairing(st,st)
    if dim == 25 and rank == 4:
        assert tr == {(0,1,15,17): S.Rational(5,2), (25,29,35,38): -32}[c]
    if dim == 26:
        assert tr == S.Rational(5,2)
    print(c, dim, 4-rank, torsion, tr)
    table.append((dim,4-rank))
assert Counter(table) == {(24,1):7,(25,1):2,(25,0):2,(26,0):1,(27,0):1}
print("Verified 18 old pairs and 13 distinct additions.")
