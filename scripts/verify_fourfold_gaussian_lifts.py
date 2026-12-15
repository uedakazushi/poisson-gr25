#!/usr/bin/env python3
"""Reduced lower terms of every Gaussian quadratic or cubic leading term.

Only exact rational linear algebra. Reuse the Euler and Schouten conventions
of verify_fourfold_component_slices, without reading any old certificate.
"""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations_with_replacement as pairs, permutations
from pathlib import Path
import json

from verify_fourfold_component_slices import (
    CHOICES, Space, basis_and_fields, lie, linear, multiply, plus, schouten,
    sign, unit, unpack,
)

HERE = Path(__file__).resolve().parent
OUTPUT = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "fourfold_gaussian_lifts.json"
B, V = basis_and_fields()
W = [[i for i, b in enumerate(B) if len(next(iter(b))[1]) == j] for j in range(5)]
assert [len(w) for w in W] == [6, 16, 21, 12, 1]


@lru_cache(None)
def bracket(i, j):
    return schouten(unpack(B[i]), unpack(B[j]))


def J(q, d):
    return [linear({k: bracket(k, i) for k in q}, q) for i in W[d]]


def fixed_points():
    ranks = {}
    for i in [0, 2, 3, 4, 6, 11, 12, 13, 7, 8, 9, 15, 16, 18, 22, 23, 24, 30, 31, 33]:
        ranks[str(i)] = [len(Space(J(unit(i), d))) for d in range(3 if i in W[3] else 2)]
    ranks["11+13"] = [len(Space(J({11: 1, 13: 1}, d))) for d in range(3)]
    assert all(ranks[str(i)] == [5, 12] for i in (8, 15, 18, 23, 24, 30, 31))
    assert all(ranks[str(i)] == [6, 14, 14] for i in (2, 3, 4, 6, 12, "11+13"))
    assert ranks["11"] == ranks["13"] == [6, 14, 13]
    assert ranks["22"] == ranks["33"] == [5, 11]
    # Single surviving extra tangent direction at Theta_11.
    k = [unit(i) for i in (7, 14, 15, 16, 36, 46, 47)] + [{22: 1, 9: -2}]
    j2 = J(unit(11), 2)
    assert len(Space(k)) == 8 and all(not linear(dict(zip(W[2], j2)), v) for v in k)
    row = ((0, 1, 3), (0, 0, 0))
    assert all(row not in c for c in J(unit(11), 1))
    for i, j in pairs(range(8), 2):
        value = schouten(unpack(linear(B, k[i])), unpack(linear(B, k[j]))).get(row, 0)
        assert value == (4 if i == j == 7 else 0)
    return ranks


def semisimple():
    # Theta_22 + R = Q_1 wedge (a-xd+yc) wedge (b-zd+wc).
    terms = {(0,): (30, -1), (1,): (31, -1), (2,): (23, 1),
             (3,): (24, 1), (0, 3): (33, 1), (1, 2): (33, -1)}
    weight = (3, 2, 2, 1)

    def deg(m):
        return sum(weight[j] for j in m)

    def monomials(d, low=0):
        if d == 0:
            yield ()
        for i in range(low, 4):
            if weight[i] <= d:
                for n in monomials(d - weight[i], i):
                    yield (i,) + n

    # Solve for the eleven image columns in the formal neighborhood, to weight five.
    im = Space(J(unit(22), 1))
    free = [W[1][max(k)] for k in im.kernel]
    assert free == [10, 25, 32, 40, 41] and im.kernel[0] == unit(0)
    j = {i: J(unit(i), 1) for i, _ in terms.values()}
    lift = {(): unit(0)}
    residual = defaultdict(dict)
    for d in range(1, 6):
        r = defaultdict(dict)
        for m, c in lift.items():
            for t, (i, a) in terms.items():
                if deg(m + t) == d:
                    plus(r[tuple(sorted(m + t))], linear(j[i], c), a)
        for m, col in r.items():
            rem, lift[m] = im.reduce(col, {})
            for k, c in rem.items():
                residual[k][m] = c
    rows = defaultdict(list)
    for p in residual.values():
        d, = set(map(deg, p))
        rows[d].append(p)
    assert {d: len(Space(v)) for d, v in rows.items()} == {4: 2, 5: 4}
    mac = Space(multiply(p, unit(m)) for d, v in rows.items()
                for p in v for m in monomials(8 - d))
    assert len(mac) == len(list(monomials(8))) == 24
    return {"free": free, "ranks": [2, 4, len(mac)]}


class Poly(dict):
    """Sparse polynomials, with Euler indices naming the variables."""
    def __init__(self, a=0):
        super().__init__(a if isinstance(a, dict) else ({(): a} if a else {}))

    def __add__(self, y):
        return Poly(plus(self.copy(), Poly(y)))

    __radd__ = __add__

    def __neg__(self):
        return Poly(plus({}, self, -1))

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        return Poly(multiply(self, Poly(y)))

    __rmul__ = __mul__

    def sub(self, xs):
        out = Poly()
        for m, c in self.items():
            plus(out, multiply(*(xs.get(i, X[i]) for i in m)), c)
        return out


X = [Poly(unit((i,))) for i in range(56)]


def sub(xs, vals):
    return {i: Poly(c) for i, c in zip(xs, vals, strict=True)}


class Fiber:
    def __init__(self, q, d, norm, expected_free):
        # A translation kills the requested coordinates of degree d-1.
        co = Space(B)
        t = [co.coordinates(lie(v, unpack(linear(B, q)))) for v in V[:4]]
        assert len(Space({i: c[i] for i in norm if i in c} for c in t)) == len(norm)
        free = []
        graph = {0: {(): q}}
        rr = defaultdict(Poly)
        for r in range(1, 2*d):
            cur = graph[r] = {}
            if r <= d:
                indices = [i for i in W[d-r] if i not in norm]
                im = Space(col for i, col in zip(W[d-r], J(q, d-r)) if i in indices)
                for g in im.kernel:
                    j = indices[max(g)]
                    free.append(j)
                    cur[(j,)] = {indices[n]: a for n, a in g.items()}
            # The right side is the coefficient of [pi,pi]/2 at weight r.
            cols = defaultdict(dict)
            for u in range(1, r):
                for m, y in graph[u].items():
                    for n, z in graph[r-u].items():
                        mn = tuple(sorted(m+n))
                        for i, a in y.items():
                            for k, b in z.items():
                                plus(cols[mn], bracket(i, k), a*b*F(1, 2))
            for mn, col in cols.items():
                if r <= d:
                    col, pre = im.reduce(col, {})
                    if pre:
                        cur[mn] = {indices[i]: c for i, c in pre.items()}
                for i, c in col.items():
                    rr[i][mn] = c
        assert sorted(free) == sorted(expected_free)
        self.rr = list(rr.values())
        self.rep = [Poly() for _ in B]
        for part in graph.values():
            for m, p in part.items():
                for i, c in p.items():
                    self.rep[i][m] = c
        self.pivot = min(q)
        self.log = {"norm": norm, "free": free, "residual": len(Space(self.rr)),
                    "linear_checks": [], "branches": []}

    def check(self, xs, goals, extra=()):
        # Only row reduction; extra rows are previous consequences.
        s = Space([p.sub(xs) for p in self.rr] + list(extra))
        for p in goals:
            rem = s.reduce(p)[0]
            assert not rem, (self.pivot, p, rem)
        self.log["linear_checks"].append([len(s), len(goals)])

    def branch(self, xs, tag, expected=None):
        assert all(not f.sub(xs) for f in self.rr)
        p = [f.sub(xs) for f in self.rep]
        if tag == "Gaussian":
            # Reconstruct a decomposable 3-vector using its unit pivot.
            J0 = CHOICES[self.pivot]
            assert p[self.pivot] == Poly(1)
            mat = [[Poly() for i in range(8)] for j in range(3)]
            for j in range(3):
                for i in range(8):
                    l = J0[:j]+(i,)+J0[j+1:]
                    if len(set(l)) == 3:
                        mat[j][i] = sign(l)*p[CHOICES.index(tuple(sorted(l)))]
            for c, l in zip(p, CHOICES):
                assert c == sum(sign(k)*mat[0][k[0]]*mat[1][k[1]]*mat[2][k[2]]
                                for k in permutations(l))
        if tag == "C11":
            assert all(not c or set(l) <= {0, 2, 4, 6, 7} for c, l in zip(p, CHOICES))
        if expected is not None:
            assert p == [Poly(expected.get(i, 0)) for i in range(56)]
        self.log["branches"].append(tag)


def theta0():
    g = Fiber({0: 1}, 3, [5, 7, 9], [8,10,22,23,24,25,36,38,40,41,42])
    a,u,r,p,q,w,v,y,z,t,k = [X[i] for i in (8,10,22,23,24,25,36,38,40,41,42)]
    g.check({}, [y*y])
    g.check(sub([38], [0]), [v*p, v*(11*a-14*q-v)])
    # v nonzero. Scale v to 1. For the two last coordinates take the
    # full cone over this slice when checking the parametrization.
    xs = sub([38,36,23,8], [0,1,0,F(1,11)*(14*q+1)])
    g.check(xs, [2*q-3,r,z])
    xs.update(sub([24,8,22,40], [F(3,2),2,0,0]))
    g.check(xs, [t,w])
    g.check(xs | sub([41], [0]), [k])
    g.branch(sub([38,23,8,24,22,40,41,25,42], [0,0,2*v,F(3,2)*v,0,0,0,0,0]), "P1",
             {0:1,10:u,8:2*v,16:2*v,24:F(3,2)*v,36:v,19:-v*v,35:F(-1,2)*v*v,
              43:F(5,2)*v*v,48:v*v,45:-u*v,55:F(3,2)*v*v*v})
    # v zero. z,k now denote the shifted coordinates.
    xs = sub([38,36,40,42], [0,0,z-a*r,k-u*r])
    g.check(xs, [a*z,p*z,q*z,p*t])
    g.check(xs, [z*z], [r*p*t,r*q*z,a*r*z])
    xs[40] = -a*r
    g.check(xs, [p*t,q*q*t,(4*a-q)*t])
    g.check(xs | sub([23,24,8,40], [0,0,0,0]), [(r*r+4*w)*t])
    xs[41] = Poly()
    g.check(xs, [p*k,(a+q)*k,a*q*k])
    g.branch(xs | sub([42], [-u*r]), "Gaussian")
    P3 = {0:1,10:u,22:r,25:w,42:k}
    g.branch(sub([38,36,23,24,8,40,41], [0]*7), "P3", P3)
    g.branch(sub([38,36,23,24,8,40,25], [0]*6+[-F(1,4)*r*r]), "P2",
             P3 | {25:-F(1,4)*r*r, 17:F(1,2)*t,41:t,45:F(1,2)*r*t})
    return g.log


def quadratics():
    logs = {}
    g = Fiber({22:1}, 2, [32,25], [10,40,41,42])
    g.check({}, [X[10]*X[40]*X[40]])
    g.branch(sub([10],[0]), "Gaussian")
    g.branch(sub([40],[0]), "C10 family", {22:1,10:X[10],41:X[41],42:X[42]})
    logs["22"] = g.log

    A,B0,C = X[42],X[45],X[54]
    g = Fiber({9:1}, 2, [10,20,41], [17,43,42,45,54])
    g.check({}, [X[43]*f for f in [X[17],A,C]])
    g.branch(sub([43],[0]), "C11")
    g.branch(sub([17,42,54],[0]*3), "Gaussian")
    logs["9"] = g.log

    g = Fiber({7:1,16:1}, 2, [17,20,41], [10,52,42,45,54])
    g.check({}, [X[52]*f for f in [X[10],B0]])
    g.check(sub([10],[0]), [X[52]*(A-C)])
    g.branch(sub([52],[0]), "C11")
    g.branch(sub([10,45,42],[0,0,C]), "Gaussian")
    logs["7+16"] = g.log

    g = Fiber({16:1}, 2, [17,20], [10,40,41,48,52,42,45,54])
    u,v,w,x,s = [X[i] for i in (10,40,41,48,52)]
    g.check({}, [v*x,v*v+2*w*x,x*x+2*v*s])
    g.check(sub([40,48],[0,0]), [s*u])
    g.check(sub([40,48],[0,0]), [s*u, s*A, s*B0], [s*s*u,s*u*w])
    g.branch(sub([40,48,52],[0]*3), "C11")
    g.branch(sub([40,48,10,42,45],[0]*5), "Gaussian")
    logs["16"] = g.log

    g = Fiber({7:1}, 2, [10,17], [20,25,39,40,41,48,42,45,54])
    A,B0,C,D,E,N,F0,G,H = [X[i] for i in (20,25,39,40,41,48,42,45,54)]
    K = H+2*E*E
    g.check({}, [N*N])
    eq = 2*A*B0-B0*D-C*E
    g.check(sub([48],[0]), [eq])
    g.check(sub([48],[0]), [eq,40*A*D-18*C*C-71*C*D,
            10*A*C-2*C*C-9*C*D, G*(C+4*D)+2*B0*K,
            4*A*B0*E+2*B0*B0*D+2*B0*C*E+4*B0*D*E+2*C*E*E-2*C*H+4*D*H],
            [B0*eq,E*eq])
    g.branch(sub([48,25,39,40],[0]*4), "C11")
    g.branch(sub([48,20,39,40,54],[0,0,0,0,-2*E*E]), "R1",
             {7:1,25:B0,41:E,42:F0,44:-B0*E,45:G,54:-2*E*E})
    g.branch(sub([48,20,25,39,45,54],[0]*6), "Gaussian")
    base = {7:1,40:D,41:E,42:F0,54:-2*E*E}
    g.branch(sub([48,20,39,25,45,54],[0,D,F(1,2)*D,F(1,2)*E,0,-2*E*E]), "R2",
             base | {20:D,25:F(1,2)*E,39:F(1,2)*D,32:F(-1,4)*D,
                     44:F(-1,2)*E*E,53:F(-3,4)*D*E})
    g.branch(sub([48,20,39,25,54],[0,F(1,10)*D,-4*D,5*E,-2*E*E]), "R3",
             base | {20:F(1,10)*D,25:5*E,39:-4*D,32:2*D,
                     44:-5*E*E,45:G,53:-3*D*E,55:F(81,10)*D*D})
    logs["7"] = g.log
    return logs



def transitions():
    co = Space(B)
    action = [[co.coordinates(lie(v, unpack(b))) for b in B] for v in V]
    def exp(p, j, x):
        y = p.copy()
        for r in range(1,100):
            p = {i: F(x,r)*c for i,c in linear(action[j],p).items()}
            if not p:
                return y
            plus(y,p)
        raise ValueError

    def limit(p, c, f):
        y = {}
        for j,k in p.items():
            degree = 3 + (c*action[7][j].get(j,0)-action[6][j].get(j,0))*F(1,2)
            assert degree >= 0 and int(degree)==degree
            if not degree: y[j] = k
        assert y == f, (y,f)

    def rank(p,more):
        return len(Space([linear(a,p) for a in action]+[p]+more))
    # Polynomial identity in E of degree <= 6, checked by interpolation.
    for E in range(7):
        u,r,t,k=-F(E,4),-1-2*E,F(E,2),-F(1+E+8*E*E,16)
        p={0:1,10:u,22:r,25:-F(1,4)*r*r,17:F(1,2)*t,41:t,45:F(1,2)*r*t,42:k}
        p = plus({},p,-4)
        for j,x in enumerate([-E,-E,F(-1,4)]):
            p = exp(p,j,x)
        f=plus({}, {7:1,25:1,41:E,44:-E,54:-2*E*E})
        limit(p,F(3,5),f)
        if E==0: assert rank(f,[{41:1,44:-1}]) == 8

    p={5:-F(4,9),7:1,8:F(5,9),16:-F(19,9),18:F(25,9),20:1,24:F(8,9),
       29:F(4,9),30:F(8,9),32:-F(1,4),34:-F(1,4),36:F(25,9),37:F(5,9),
       39:F(1,2),40:1,47:F(19,9),49:-1,51:-F(1,2),52:-1}
    beta=unpack(linear(B,p))
    assert not schouten(beta,beta)
    q=exp(exp({j:c for j,c in p.items() if j in W[2]},4,1),5,-F(1,2))
    assert plus({},q,-F(9,8))=={14:1,15:-2,23:F(3,2),31:-4,38:-2}
    f={7:1,20:1,39:F(1,2),32:-F(1,4),40:1}
    limit(p,1,f)
    assert rank(f,[]) == 7
    f={7:1,20:F(1,10),39:-4,32:2,40:1,55:F(81,10)}
    assert rank(f,[]) == 8
    return [8,7,8]



def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = {"ranks": fixed_points(), "big_cell": semisimple(),
            "quadratics": quadratics(), "theta0": theta0(), "transition_ranks": transitions()}
    encoded = json.dumps(data, indent=2, sort_keys=True) + "\n"
    if args.write:
        OUTPUT.write_text(encoded, encoding="utf-8")
    assert OUTPUT.read_text(encoding="utf-8") == encoded
    print("OK: all reduced lifts of Gaussian leading terms in degrees two and three")


if __name__ == "__main__":
    main()
