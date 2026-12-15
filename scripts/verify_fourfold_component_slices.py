#!/usr/bin/env python3
"""Independent proof of maximality and distinctness of 33 fourfold components.

Only the Python standard library is used. This verifies full local dimension
upper bounds at single points. It does not replace the covering argument.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import gcd, lcm
from itertools import combinations, combinations_with_replacement as multisets, permutations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEST = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "fourfold_component_slices.json"
FOUR = range(4)
PAIRS = list(combinations(FOUR, 2))
TRIPLES = list(combinations(FOUR, 3))
CHOICES = list(combinations(range(8), 3))
GAUSS = [[1, 0, 0, 1, 2, 3, 4, 5],
         [0, 1, 0, 2, 3, 5, 7, 11],
         [0, 0, 1, 3, 5, 7, 11, 13]]

POINTS = """
C2 14=-5 15=1 31=2 38=1 44=1 54=3
C4 1=-27/16 14=7/4 15=1 23=-3/4 31=-1/4 38=1 44=1 54=3
DA 1=1 14=-1/2 15=1 31=-1 38=1
DB 1=1 14=-1/2 15=1 23=-3 31=2 38=1
DC 1=1 7=1 14=1 15=1 31=-1 38=1 49=9 54=9
Q7 1=1 5=19/27 8=-8/27 11=1 16=-56/27 17=7/9 21=1 24=16/27 25=1/9 36=5/27 41=8/27 42=-5/27
E9 1=1 2=1 6=-1 12=1 28=-1
C3_8_a 2=1 6=2 17=-1/2 25=3/4 41=1
C3_8_b 2=1 6=1/4 14=-1/4 31=1 51=-1/2 52=-2
C3_7_ng 2=1 5=-4 6=1 8=3 16=11 20=-6 24=1 32=-9 39=1 40=8 44=-5 54=1
NA 5=1 8=-5/7 16=-5/7 24=-5/7 34=1/10 36=-10/7 51=1/2 52=1
NB 5=1 16=-2 20=-1 24=1 32=1 36=2 39=1 44=1 54=3
NC 5=1 8=1 10=1 16=-2 17=-2 24=5/2 25=1 36=5 42=-8/3
ND 5=1 8=2/5 16=-2 24=8/5 36=16/5 42=1
md 17=8 19=1 20=2 32=4 34=5 35=-8 43=9 44=4 45=-8 48=2 50=-2 51=5 55=1
vt 19=-2/15 35=-8/15 42=1 43=1/3 48=-4/15
dbl 10=1/24 17=-1/8 19=-1/24 20=-1/8 25=1/24 32=1/24 34=-1/24 35=1/24 39=-1/24 41=1/3 48=-1/8 50=-1/24 51=-1/8 52=-1/3
cub 10=-1/40 17=-11/120 19=1/40 20=7/40 25=1/120 32=-1/40 34=-1/120 35=-1/40 39=1/40 41=1/3 48=7/40 50=1/40 51=-11/120 52=-1/3
C3_7_G 0=1 8=2 16=2 19=-1 24=3/2 35=-1/2 36=1 43=5/2 48=1 55=3/2
Z8 7=1 20=1/10 32=2 39=-4 40=1 55=81/10
eta0 14=1 15=-2 23=3/2 31=-4 38=-2 44=1/6 54=1
eta1 14=1 15=1 31=2 38=1 54=1
eta2 14=1 15=-2 31=1/2 38=-2 44=2/3 54=1
""".strip().splitlines()

def plus(v, w, c=1):
    for j, a in w.items():
        v[j] = v.get(j, 0)+c*a
        if not v[j]:
            del v[j]
    return v


def linear(cols, coefs):
    ans = {}
    for j, c in coefs.items():
        if c:
            plus(ans, cols[j], c)
    return ans


def unit(i):
    return {i: 1}


class Space:
    """Sparse column elimination. Keep preimages of pivot vectors."""
    def __init__(self, columns=()):
        self.pivots = {}
        self.kernel = []
        for j, v in enumerate(columns):
            remainder, preimage = self.reduce(v, unit(j))
            if remainder:
                k = min(remainder)
                c = Q(1, remainder[k])
                self.pivots[k] = (plus({}, remainder, c), plus({}, preimage, c))
            else:
                self.kernel.append(preimage)

    def reduce(self, vector, initial=None):
        v = vector.copy()
        w = {} if initial is None else initial
        for k in sorted(self.pivots):
            if k in v:
                y, z = self.pivots[k]
                plus(w, z, -v[k])
                plus(v, y, -v[k])
        return v, w

    def coordinates(self, vector):
        rem, w = self.reduce(vector)
        assert not rem
        return plus({}, w, -1)

    def __len__(self):
        return len(self.pivots)


def sign(indices):
    return (-1)**sum(i > j for i, j in combinations(indices, 2))


# Monomials are sorted multisets of variable indices.
def multiply(*factors):
    q = unit(())
    for v in factors:
        p = defaultdict(int)
        for k, a in q.items():
            for l, b in v.items():
                p[tuple(sorted(k+l))] += a*b
        q = {k: a for k, a in p.items() if a}
    return q


def partial(f, i):
    ans = {}
    for m, c in f.items():
        if i in m:
            j = m.index(i)
            ans[m[:j]+m[j+1:]] = c*m.count(i)
    return ans


def exterior(u, v):
    return {ij: plus(multiply(u[i], v[j]), multiply(u[j], v[i]), -1)
            for ij in PAIRS for i, j in [ij]}


def pack(x):
    return {(ij, m): c for ij, p in x.items() for m, c in p.items()}


def unpack(x):
    ans = {ij: {} for ij in PAIRS}
    for (ij, m), c in x.items():
        ans[ij][m] = c
    for i, j in PAIRS:
        ans[j, i] = plus({}, ans[i, j], -1)
    for i in FOUR:
        ans[i, i] = {}
    return ans


def basis_and_fields():
    a, b, c, d = [unit((i,)) for i in FOUR]
    zero = {}
    sections = [{(0, 2): 1, (1, 1): -1}, {(0, 3): 1, (1, 2): -1}, a,
                {(1, 3): 1, (2, 2): -1}, b, {(3,): -1}, c, unit(())]
    basis = []
    for I in CHOICES:
        q = {}
        for i, j in PAIRS:
            k, l = [n for n in FOUR if n not in (i, j)]
            q[i, j] = {}
            for J in permutations(I):
                f, g, h = [sections[t] for t in J]
                plus(q[i, j], multiply(f, partial(g, k), partial(h, l)),
                     sign((i, j, k, l))*sign(J))
        basis.append(pack(q))
    trans = [[unit(()) if i == j else zero for j in FOUR] for i in FOUR]
    e = [{(1,): 3}, {(2,): 2}, d, zero]
    f = [zero, a, {(1,): 2}, {(2,): 3}]
    h = [{(0,): 3}, b, {(2,): -1}, {(3,): -3}]
    z = [{(j,): 5} for j in FOUR]
    return basis, trans+[e, f, h, z]


def lie(v, p):
    out = {}
    for i, j in PAIRS:
        a = out[i, j] = {}
        for k in FOUR:
            plus(a, multiply(v[k], partial(p[i, j], k)))
            plus(a, multiply(p[k, j], partial(v[i], k)), -1)
            plus(a, multiply(p[i, k], partial(v[j], k)), -1)
    return pack(out)


def schouten(p, q):
    out = {}
    for I in TRIPLES:
        i, j, k = I
        a = out[I] = {}
        for _ in range(3):
            for l in FOUR:
                plus(a, multiply(p[i, l], partial(q[j, k], l)))
                plus(a, multiply(q[i, l], partial(p[j, k], l)))
            i, j, k = j, k, i
    return pack(out)


def pfaffian(p):
    out = {}
    for j in (1, 2, 3):
        a, b = [i for i in (1, 2, 3) if i != j]
        plus(out, multiply(p[0, j], p[a, b]), (-1)**(j+1))
    return out


def plucker(mat):
    out = {}
    for j, I in enumerate(CHOICES):
        value = sum(sign(p)*mat[0][p[0]]*mat[1][p[1]]*mat[2][p[2]]
                    for p in permutations(I))
        if value:
            out[j] = value
    return out


def points(fields, coordinates):
    for line in POINTS:
        name, *terms = line.split()
        yield name, {int(j): Q(c) for j, c in (w.split("=") for w in terms)}, []
    yield "C10", {0: 1, 1: 1, 11: 1, 7: 2}, [unit(7)]
    yield "C11", dict.fromkeys(range(46, 56), 1), [unit(i) for i in range(46, 56)]
    yield "C9", {0: 1, 10: 1, 22: 1, 25: Q(-1, 4), 17: Q(1, 2),
                 41: 1, 45: Q(1, 2), 42: 1}, [{17: 1, 41: 2, 45: 1}]
    e, _, h, z = fields[4:]
    def coordinates_of_wedge(v, w):
        return coordinates.coordinates(pack(exterior(v, w)))
    yield "Lie", coordinates_of_wedge(e, [plus(k.copy(), l, 2) for k, l in zip(h, z)]), [
        coordinates_of_wedge(e, z)]
    left = [plus(k.copy(), l, -1) for k, l in zip(e, fields[3])]
    yield "aff", coordinates_of_wedge(left, [plus(k.copy(), l) for k, l in zip(h, z)]), []
    for i, u in enumerate([(1, -2, 2, -4, -2), (1, 2, 0, 4, 2),
                           (1, -2, 0, 3, -2), (1, 3, 0, -4, -2)]):
        point = {k: v for k, v in zip([14, 15, 23, 31, 38], u) if v}
        yield "Z"+str(i), point, [{14: 1, 15: -2, 31: -4, 38: -2}]
    variations = []
    for i in range(3):
        for j in range(8):
            rows = GAUSS[:]
            rows[i] = [int(j == k) for k in range(8)]
            variations.append(plucker(rows))
    yield "G4", plucker(GAUSS), variations


class Model:
    def __init__(self):
        self.basis, fields = basis_and_fields()
        coord = Space(self.basis)
        assert len(coord) == 56
        self.points = list(points(fields, coord))
        polys = list(map(unpack, self.basis))
        self.action = [[coord.coordinates(lie(v, p)) for p in polys] for v in fields]
        self.rows = {}
        for i, j in multisets(range(56), 2):
            self.rows[i, j] = self.rows[j, i] = schouten(polys[i], polys[j])
        assert len(set().union(*self.rows.values())) == 324
        assert len(Space(self.rows[i, j] for i, j in multisets(range(56), 2))) == 128

    def br(self, x, y):
        ans = {}
        for i, a in x.items():
            for j, b in y.items():
                plus(ans, self.rows[i, j], a*b)
        return ans

    def orbit(self, x):
        return [linear(A, x) for A in self.action]



def normal_slice(model, q, tangent):
    """Choose a complementary affine slice. Eliminate image coordinates
    formally through degree 4, and compute the Hilbert function of the
    maximal-ideal filtration until Nakayama's lemma stops it.
    """
    J = Space(model.br(q, unit(j)) for j in range(56))
    T = Space(tangent)
    assert all(not model.br(q, v) for v in tangent)
    base = len(T)
    normal = []
    for x in J.kernel:
        rem, _ = T.reduce(x)
        if rem:
            k = min(rem)
            T.pivots[k] = plus({}, rem, Q(1, rem[k])), {}
            normal.append(rem)
    assert len(T)+len(J) == 56
    n = len(normal)
    if not n:
        return base, [1]

    # The derivative is twice the linear map J; in degree d the equation is
    # 2 [q, u_d] + sum_{0 < i < d} [u_i, u_{d-i}] = 0.
    coeff = {(i,): v for i, v in enumerate(normal)}
    rows = defaultdict(dict)
    mons = {0: [()], 1: [(i,) for i in range(n)]}
    hf = [1, n]
    for d in range(2, 5):
        mons[d] = list(multisets(range(n), d))
        rhs = defaultdict(dict)
        for i in range(1, d):
            for a in mons[i]:
                for b in mons[d-i]:
                    plus(rhs[tuple(sorted(a+b))], model.br(coeff[a], coeff[b]))
        for m in mons[d]:
            remainder, correction = J.reduce(rhs[m])
            coeff[m] = plus({}, correction, Q(1, 2))
            for k, c in remainder.items():
                rows[k][m] = c
        # Ideal modulo the (d+1)-st power. Order by increasing degree.
        mac = []
        for p in rows.values():
            for i in range(d-1):
                for u in mons[i]:
                    mac.append({(len(m)+i, tuple(sorted(m+u))): c
                                for m, c in p.items() if len(m)+i <= d})
        pivots = Space(mac).pivots
        if all((d, m) in pivots for m in mons[d]):
            return base, hf
        hf.append(sum((d, m) not in pivots for m in mons[d]))
    raise AssertionError("Insufficient order for a local dimension bound")



def primitive(v):
    """Clear denominators and contents in a nonempty rational column."""
    multiple = lcm(*(x.denominator for x in v.values()))
    u = {i: int(c*multiple) for i, c in v.items()}
    common = gcd(*u.values())
    return {i: x//common for i, x in u.items()}


class Hull:
    def __init__(self):
        self.basis = {}

    def reduce(self, v):
        u = v.copy()
        while u:
            j = min(u)
            if j not in self.basis:
                break
            row = self.basis[j]
            a, b = u[j], row[j]
            u = plus({i: c*b for i, c in u.items()}, row, -a)
            if u and abs(b) > 1:
                u = primitive(u)
        return u

    def insert(self, x):
        r = self.reduce(x)
        if r:
            self.basis[min(r)] = r = primitive(r)
        return r

    def __len__(self):
        return len(self.basis)

    def contains(self, other):
        return (self.basis.keys() >= other.basis.keys()
                and all(not self.reduce(v) for v in other.basis.values()))


def lowering():
    # The lower unitriangular group on the eight sections has open orbit
    # through [s0 ^ s1 ^ s2] in Gr(3,8). Use its simple root matrices.
    for i in range(7):
        yield [unit(CHOICES.index(tuple(x+int(x == i) for x in I)))
               if i in I and i+1 not in I else {} for I in CHOICES]


def square(x, y):
    p = defaultdict(int)
    for i, a in x.items():
        for j, b in y.items():
            p[min(i, j), max(i, j)] += a*b
    return {k: c for k, c in p.items() if c}


def representations(model):
    weights = [(len(next(iter(q))[1]), model.action[6][i].get(i, 0))
               for i, q in enumerate(model.basis)]
    for i, (d, w) in enumerate(weights):
        assert all(len(k) == d for ij, k in model.basis[i])
        assert model.action[6][i] == plus({}, unit(i), w)
        assert model.action[7][i] == plus({}, unit(i), 5*(d-2))
    # d/da, e, f generate the translations and sl2.
    return weights, [model.action[j] for j in [0, 4, 5]]


def cyclic(data, seeds, power, gaussian):
    weights, operators = data
    if gaussian:
        operators = list(lowering())
        seeds = [unit(0)]
    todo = []
    for x in multisets(seeds, power):
        mon = {(i,): c for i, c in x[0].items()} if power == 1 else square(*x)
        by_weight = defaultdict(dict)
        for k, c in mon.items():
            w = tuple(sum(weights[i][j] for i in k) for j in (0, 1))
            by_weight[w][k] = c
        todo.extend(primitive(v) for v in by_weight.values())
    M = Hull()
    while todo:
        v = M.insert(todo.pop())
        if not v:
            continue
        for D in operators:
            # Leibniz action on the symmetric power; each vector remains
            # homogeneous as all non-Gaussian operators are weight vectors.
            y = defaultdict(int)
            for I, c in v.items():
                for j, i in enumerate(I):
                    for k, a in D[i].items():
                        y[tuple(sorted(I[:j]+(k,)+I[j+1:]))] += c*a
            if any(y.values()):
                todo.append(primitive({k: a for k, a in y.items() if a}))
    return M



def gradient(q, x, y):
    return sum(c*(x.get(i, 0)*y.get(j, 0)+x.get(j, 0)*y.get(i, 0))
               for (i, j), c in q.items())


def point_rank(model, extras, name, x, directions, hf):
    """The seven extra quadrics as functions on the full Jacobi scheme.
    Measure their differentials on the generic tangent space.
    """
    if len(hf) == 1:
        return 0
    U = [x]+directions
    if name in ("C9", "C10"):
        # Verify a single constant row combination for the entire pencil.
        jac, test = defaultdict(dict), defaultdict(dict)
        for i, u in enumerate(U):
            for j in range(56):
                for key, c in model.br(u, unit(j)).items():
                    jac[key][i, j] = c
                for k, q in enumerate(extras):
                    c = gradient(q, u, unit(j))
                    if c:
                        test[k][i, j] = c
        span = Space(jac.values())
        assert all(not span.reduce(row)[0] for row in test.values())
        return 0
    if name == "C11":
        # Linear polynomial solutions v(t) in the joint kernel along
        # x+t0*Theta46+...+t3*Theta49, homogenized with a fifth parameter.
        U = U[:5]
        assert len(Space(U+model.orbit(x))) == 11
        cols = []
        for i in range(5):
            for j in range(56):
                col = {}
                for k, u in enumerate(U):
                    pair = min(i, k), max(i, k)
                    for z, c in model.br(u, unit(j)).items():
                        col[pair, 0, z] = c
                    for b, q in enumerate(extras):
                        c = gradient(q, u, unit(j))
                        if c:
                            col[pair, 1, b] = c
                cols.append(col)
        values = [{i: c for i, c in v.items() if i < 56} for v in Space(cols).kernel]
        assert len(Space(values)) == 14
        return 0
    assert not directions
    K = Space(model.br(x, unit(j)) for j in range(56)).kernel
    rows = [plus({}, {j: gradient(q, x, u) for j, u in enumerate(K)}) for q in extras]
    return len(Space(rows))


def extra_quadrics(model, span, weights):
    # Work in coordinates of actual polynomial coefficients. For i<j
    # the coordinate of p*p in Sym^2 has a factor 2; include it here.
    jac = defaultdict(dict)
    for i, j in multisets(range(56), 2):
        for k, c in model.rows[i, j].items():
            jac[k][i, j] = c if i == j else 2*c
    eqs = Hull()
    for v in jac.values():
        eqs.insert(v)
    assert len(eqs) == 128
    extras = []
    mult = Counter()
    for key in multisets(range(56), 2):
        if key in span.basis:
            continue
        q = unit(key)
        for j in sorted(span.basis, reverse=True):
            row = span.basis[j]
            val = sum(c*q.get(k, 0) for k, c in row.items())
            if val:
                q[j] = -Q(val, row[j])
        r = eqs.insert({k: c if k[0] == k[1] else 2*c for k, c in q.items()})
        if r:
            weight, = {tuple(sum(weights[i][t] for i in k) for t in range(2)) for k in r}
            mult[weight] += 1
            extras.append(r)
    assert mult == {(4, -2): 1, (4, 0): 1, (4, 2): 1, (5, -1): 2, (5, 1): 2}
    assert len(eqs) == 135
    image = Hull()
    for v in jac.values():
        image.insert(v)
    for q in extras:
        for A in model.action[:4]:
            v = defaultdict(int)
            for (i, j), c in q.items():
                for k in range(56):
                    v[min(i, k), max(i, k)] += c*A[k].get(j, 0)
                    v[min(j, k), max(j, k)] += c*A[k].get(i, 0)
            v = {k: c for k, c in v.items() if c}
            assert not eqs.reduce(v)
            image.insert(v)
    assert len(image) == 130
    return extras



def check_two_larger_families(model):
    """The sample pencils belong to the two larger irreducible families L6
    and Psi in the covering proof. Recheck all their Jacobi coefficients."""
    assert all(not model.br(unit(i), unit(j)) for i, j in multisets([0, 1, 2, 6, 7, 11], 2))
    psi = {(): unit(0), (0,): unit(10), (1,): unit(22),
           (1, 1): {25: Q(-1, 4)}, (2,): {17: Q(1, 2), 41: 1},
           (1, 2): {45: Q(1, 2)}, (3,): unit(42)}
    coefficients = defaultdict(dict)
    for k, a in psi.items():
        for l, b in psi.items():
            plus(coefficients[tuple(sorted(k+l))], model.br(a, b))
    assert not any(coefficients.values())
    x, e = next((p, ds) for name, p, ds in model.points if name == "C9")
    assert linear(psi, dict.fromkeys(psi, 1)) == x
    assert linear(psi, {k: 2*k.count(2) for k in psi}) == e[0]



def certificate():
    m = Model()
    check_two_larger_families(m)
    data = representations(m)
    table, spans = {}, [{}, {}]
    combined = Hull()
    for name, p, additions in m.points:
        gauss = name == "G4"
        assert not m.br(p, p)
        if not gauss:
            assert all(not m.br(v, w) for v, w in multisets([p]+additions, 2))
        g = m.orbit(p)
        d, hf = normal_slice(m, p, g+[p]+additions)
        gdim, hdim = len(Space(g)), len(Space(g+[p]))
        if not additions:
            assert d == hdim
        assert d == len(Space(g+[p]+additions))
        rank = 4 if pfaffian(unpack(linear(m.basis, p))) else 2
        if not gauss and rank == 2:
            for x, y in multisets([p]+additions, 2):
                assert not pfaffian(unpack(linear(m.basis, plus(x.copy(), y))))
        degree = max(len(key) for q in [p]+additions for _, key in linear(m.basis, q))
        for power in (1, 2):
            spans[power-1][name] = cyclic(data, [p]+additions, power, gauss)
        for v in spans[1][name].basis.values():
            combined.insert(v)
        table[name] = dict(sample=[[i, str(c)] for i, c in sorted(p.items())],
                           degree=degree, rank=rank, dimension=d, orbit=gdim, scaled=hdim,
                           slice=hf, spans=[len(X[name]) for X in spans])
    assert len(combined) == 1461
    assert Counter(a["dimension"] for a in table.values()) == {16:1, 11:1, 10:1, 9:3, 8:14, 7:13}
    assert Counter(a["degree"] for a in table.values()) == {4:8, 3:5, 2:16, 1:4}
    assert {n for n, a in table.items() if a["rank"] == 2} == {"C11", "G4", "Lie", "aff"}
    collisions = []
    for X in spans:
        collisions.append(sorted([sorted([a, b]) for a, b in combinations(X, 2)
                                  if len(X[a]) == len(X[b]) and X[a].contains(X[b])]))
    assert collisions == [[["C10", "G4"], ["cub", "dbl"], ["cub", "md"], ["dbl", "md"]], []]
    extras = extra_quadrics(m, combined, data[0])
    for name, p, e in m.points:
        r = point_rank(m, extras, name, p, e, table[name]["slice"])
        assert r == int(name == "C3_7_G")
    return dict(components=table, sum_squares=len(combined), collisions=collisions,
                nilpotent_quadrics=[[[i, j, c] for (i, j), c in sorted(q.items())] for q in extras],
                translation_image=2, detected=["C3_7_G"])


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(certificate(), sort_keys=True, indent=2)+"\n"
    if args.write:
        DEST.write_text(data)
    assert DEST.read_text() == data
    print("Verified 33 component slices, 33 distinct quadratic spaces and seven nilpotent classes.")
