#!/usr/bin/env python3
"""The full weighted germ at (32,0), its sixteen-dimensional branch and open orbits."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
import json
import subprocess

import sympy as S

from verify_fivefold_plane_negative import (
    CERTIFICATE, W, F, L, bracket, col, dot, graphs, jacobian, orbit, pair, section, span,
)
from verify_fivefold_shear_exclusions import co
from verify_fivefold_nonvertical_e5 import A, rank, evaluate

DEST = CERTIFICATE.with_name("fivefold_plane_sixteen.json")
weights = [(6-dot((3, 1, -5), w))//2 for w in W]
x, y, c, d, t, z = S.symbols("x y c d t z")
a, b = (5*x+y)/21, (y-2*x)/7
coords = [a, b, (2*b**2+9*a*b+9*a**2)/6+(c+3*d)/4,
          (-b**2+9*a*b+9*a**2)/3+d]

# Rewriting rules in the variables x,y,c,d, in this order.
RULES = [
    (c*y, 0), (c**2, 0),
    (c*d, (324*d**2+32*c*x**2+45*d*x*y)/432),
    (d*x*y**2, 0), (d**2*y, 0), (c*x**3, -9*d*x**2*y/32),
    (d**2*x, -d*x**2*y/9), (d**3, 0),
]


def terms(p):
    return {m: F(str(q)) for m, q in S.Poly(p, x, y, c, d).terms() if q}


RULE_DATA = [(next(iter(terms(p))), terms(q)) for p, q in RULES]


def add(m, n):
    return tuple(i+j for i, j in zip(m, n))


@lru_cache(None)
def normal(m):
    for u, p in RULE_DATA:
        if all(i >= j for i, j in zip(m, u)):
            h = tuple(i-j for i, j in zip(m, u))
            out = {}
            for v, q in p.items():
                L.accumulate(out, normal(add(h, v)), q)
            return out
    return {m: F(1)}


def poly(row):
    return sum(S.Rational(str(v))*x**i*y**j*c**k*d**l for (i, j, k, l), v in row.items())


def check_ideal(equations):
    def singular(p):
        return str(S.Poly(p, x, y, c, d).clear_denoms()[1].as_expr()).replace("**", "^")

    eqs = ",".join(map(singular, equations))
    gb = ",".join(singular(p-q) for p, q in RULES)
    program = f"""
ring R=0,(c,d,x,y),wp(2,2,1,1);
option(redSB);
ideal I=std(ideal({eqs}));
ideal J=std(ideal({gb}));
ideal P=c,d;
ideal Q=x,c,d2;
ideal U=y2,9*d2+d*x*y,c*y,32*c*x+9*d*y,c*d,c2;
ideal M=y2,x2,d2*y,d2*x,d3,c*y,48*c*d-36*d2-5*d*x*y,c2;
proc same(ideal A,ideal B)
{{
  if(size(reduce(A,std(B)))+size(reduce(B,std(A)))>0){{print("FAIL");}}
}}
same(I,J);
same(I,intersect(P,Q,U,M));
if(size(reduce(intersect(P,Q,U),I))==0){{print("FAIL");}}
if(size(reduce(intersect(P,Q,M),I))==0){{print("FAIL");}}
if(size(reduce(intersect(P,U,M),I))==0){{print("FAIL");}}
if(size(reduce(intersect(Q,U,M),I))==0){{print("FAIL");}}
if(size(reduce(quotient(U,ideal(x)),std(U)))!=0){{print("FAIL");}}
print("DONE");
quit;
"""
    out = subprocess.run(["Singular", "-q"], input=program, text=True,
                         capture_output=True, check=True)
    log = out.stdout+out.stderr
    assert "DONE" in log and not any(s in log for s in ["FAIL", "?", "error"]), log[:900]
    return eqs.split(",")


def germ():
    p = next(section(g) for key, g, _ in graphs() if key == (32, 0))
    p = {i: F(str(v)) for i, v in p.items()}
    assert all(2*h == 6-dot((3, 1, -5), w) for h, w in zip(weights, W))
    assert max(weights) == 9 and all(not weights[i] for i in p)
    assert not bracket(co(p), co(p))
    T, D = span(orbit(co(p))), jacobian(p)
    assert len(T) == 14 and len(D) == 108
    basis = [v for v in D.relations if T.add(col(co(v)), 100+len(T))[0]]
    assert [max(r) for r in basis] == [64, 66, 96, 101]
    table = defaultdict(lambda: defaultdict(dict))
    for r, h in zip(basis, coords):
        degree = weights[max(r)]
        assert all(weights[i] == degree for i in r)
        for m, q in terms(h).items():
            assert sum(m)+sum(m[2:]) == degree
            L.accumulate(table[degree][m], r, q)

    eqs, counts, seen = [], [], set()
    for degree in range(2, 19):
        rhs = defaultdict(dict)
        # Through degree five retain every monomial. Thereafter work modulo
        # the established ideal, reducing products before projecting onto D.
        for i in range(1, degree//2+1):
            for u, v in table[i].items():
                for m, r in table[degree-i].items():
                    if 2*i == degree and u > m:
                        continue
                    k = add(u, m)
                    mult = F(-1, 2) if 2*i == degree and u == m else F(-1)
                    factors = normal(k) if degree > 5 else {k: F(1)}
                    if not factors:
                        continue
                    values = {}
                    for j, q in v.items():
                        for l, w in r.items():
                            L.accumulate(values, pair(min(j, l), max(j, l)), q*w)
                    for mon, q in factors.items():
                        L.accumulate(rhs[mon], values, q*mult)
        rows = defaultdict(dict)
        for mon, vec in rhs.items():
            rem, lift = D.solve(vec)
            if lift:
                assert all(weights[j] == degree for j in lift)
                L.accumulate(table[degree][mon], lift, F(1))
            for j, q in rem.items():
                rows[j][mon] = q
        if degree <= 5:
            assert seen.isdisjoint(rows)
            seen.update(rows)
            data = list(rows.values())
            eqs.extend(poly(data[i]) for i in span(data).selected)
            counts.append(len(span(data)))
        else:
            assert not rows
        if degree == 5:
            equations = check_ideal(eqs)
            for h in range(1, 6):
                reduced = defaultdict(dict)
                for m, r in table[h].items():
                    for n, q in normal(m).items():
                        L.accumulate(reduced[n], r, q)
                table[h] = reduced

    # Reduced family, restricted to (a,b)=(1,t). Recover the homogeneous
    # expression by giving Euler coefficient i total degree weights[i].
    q = defaultdict(lambda: S.Integer(0))
    for i, v in p.items():
        q[i] += S.Rational(str(v))
    for h in range(1, 10):
        for (k, l, u, v), r in table[h].items():
            if not u and not v:
                for i, value in r.items():
                    assert weights[i] == h == k+l
                    q[i] += S.Rational(str(value))*(3-t)**k*(6+5*t)**l
    return {i: S.factor(v) for i, v in q.items() if S.expand(v)}, dict(
        point={str(i): str(v) for i, v in p.items()},
        basis=[{str(i): str(v) for i, v in r.items()} for r in basis],
        low_ranks=counts, low_equations=equations,
        higher_equations_zero_modulo_rules_through=18,
    )


def unit(i, j):
    m = S.zeros(5)
    m[i, j] = 1
    return m


def vector(row):
    return S.SparseMatrix(126, 1, {(i, 0): v for i, v in row.items()})


def act(g, q):
    """Exponential of a nilpotent derivative on the Euler module."""
    mat = A.lie_action(5, g)
    result = q
    for i in range(1, 18):
        q = (mat*q/i).applyfunc(S.expand)
        if not q.todok():
            return result.applyfunc(S.factor)
        result += q
    raise AssertionError("unexpected nilpotence index")


def line(z):
    r = S.Rational
    return {
        10: r(2, 5), 13: r(1, 5), 15: -r(7, 5), 17: -r(216, 25),
        23: -r(3, 5), 25: -r(108, 25), 30: r(216, 25), 32: r(5832, 125),
        39: r(9, 25), 41: -r(3, 5), 46: r(18, 25), 48: r(486, 125),
        51: -r(1, 5), 53: r(1, 5), 56: -S.Integer(1), 72: -5*z/243,
        83: r(2, 5), 92: z/9, 94: r(1, 5), 101: -r(3, 5),
        103: -r(108, 25), 115: 5*z/486,
    }



def exceptional(q):
    cases = []
    for t0 in [3, -S.Rational(1, 2)]:
        u, v, h, j, k, l = S.symbols("u v h j k l")
        r = q.subs(t, t0)
        R = unit(3, 1)+unit(4, 0)
        if t0 == 3:
            r = act(S.Rational(35, 2)*unit(1, 4), r)
            X = unit(3, 0)+unit(2, 1)
            roots = [unit(1, 0)-unit(3, 4)+unit(2, 3), R, unit(4, 1),
                     unit(2, 0), unit(2, 1), unit(2, 4)]
        else:
            s = (t0-3)/3
            r = act(-unit(2, 4)/s**2, r)
            r = vector({i: p*s**(-W[i][1]) for (i, _), p in r.todok().items()})
            P = S.Matrix([[1, S.Rational(1, 2)], [-1, S.Rational(1, 2)]])
            g = S.eye(5)
            g[:2, :2], g[3:, 3:] = P, P.inv().T
            r = A.pullback_matrix(5, g)*r
            X = R
            roots = [unit(3, 0), unit(4, 1), unit(2, 0), unit(2, 1)]
        assert not (A.lie_action(5, X)*r).todok()
        assert all(g*X == X*g for g in roots)
        out = r
        for g, s in zip(roots, [u, v, h, j, k, l]):
            out = act(s*g, out)
        if t0 == 3:
            assert not r[25] and not r[4]
            assert out[25] == 6*u/5 and out[4] == -7*v
            out = out.subs({u: 0, v: 0})
            assert not r[17] and out[17] == -h
            out = out.subs(h, 0)
            assert all(not r[i] for i in [1, 2, 5])
            assert out[1] == -2*k/5 and out[2] == -4*j/5 and out[5] == 2*l/5
            assert all(r[i] for i in [3, 66, 67])
        else:
            swap = S.eye(5).extract([1, 0, 2, 4, 3], list(range(5)))
            assert out[72] and out[72] == r[72] and not (A.pullback_matrix(5, swap)*r)[72]
            assert all(not r[i] for i in [8, 12, 6, 21])
            assert out[8] == -2401*u/648 and out[12] == 2401*h/648
            out = out.subs({u: 0, h: 0})
            assert out[6] == 4*v/5 and out[21].subs(v, 0) == -8*j/5
            assert all(r[i] for i in [10, 17, 39, 92])
        cases.append({str(i): str(v) for (i, _), v in r.todok().items()})
    return cases



def transport(row):
    s = (t-3)/3
    u = 5*s*(2*t+1)/2
    h = (t-3)**2*(2*t+1)
    U = S.zeros(5)
    U[0, 3] = -5*(t**2+15*t+18)/9
    U[0, 4] = U[1, 3] = -5*t*(t+3)/9
    U[1, 4] = -5*(4*t+3)/6
    q = act(U, vector(row))
    q = act((t+3)*(unit(0, 1)-unit(4, 3))/3, q)
    g = unit(3, 0)-s**2*unit(4, 1)+unit(2, 1)+u*unit(2, 3)-5*(2*t+1)*unit(2, 4)/2
    assert not (A.lie_action(5, g)*q).applyfunc(S.cancel).todok()
    boundary = {}
    for t0, ranks in [(3, (2, 1)), (S.Rational(-1, 2), (2, 2))]:
        gen = g.subs(t, t0)
        assert gen**2 == S.zeros(5)
        assert (gen.rank(), gen.extract([0, 1, 3, 4], [0, 1, 3, 4]).rank()) == ranks
        boundary[str(t0)] = list(ranks)
    boundary["representatives"] = exceptional(q)
    q = act(-unit(2, 4)/s**2, q)
    q = vector({i: S.cancel(v*s**(-W[i][1])*u**W[i][2])
                for (i, _), v in q.todok().items()})
    P = S.Matrix([[1, S.Rational(1, 2)], [-1, S.Rational(1, 2)]])
    g = S.eye(5)
    g[:2, :2], g[3:, 3:] = P, P.inv().T
    q = A.pullback_matrix(5, g)*q
    out = {}
    for (i, _), v in q.todok().items():
        k = W[i][0]+W[i][1]-3*W[i][2]
        assert k % 2 == 0
        out[i] = S.cancel(v*h**(k//2-1))
    assert not (vector(out)-vector(line((5*t+6)/(2*t+1)))).applyfunc(S.cancel).todok()
    return boundary


def groups():
    X = unit(3, 1)+unit(4, 0)+unit(2, 3)
    assert X.rank() == 3 and (X**2).rank() == 1 and X**3 == S.zeros(5)
    q = vector(line(z))
    assert not (A.lie_action(5, X)*q).todok()
    roots = [unit(3, 0)+unit(2, 4), unit(4, 1), unit(2, 0), unit(2, 1)]
    assert all(r*X == X*r for r in roots)
    a1, b1, c1, d1 = S.symbols("a1 b1 c1 d1")
    for r, v in zip(roots, [a1, b1, c1, d1]):
        q = act(r*v, q)
    assert q[8] == 5*a1*z/243 and q[12] == -5*c1*z/243
    q0 = q.subs(z, 0)
    assert S.expand(q0[0]+4*a1/5) == 0 and S.expand(q0[1]-4*c1/5) == 0
    q1 = q.subs({a1: 0, c1: 0})
    assert not S.expand(q1[6]-4*b1/5)
    assert not S.expand(q1[11].subs(b1, 0)-8*d1/5)
    assert q1.subs({b1: 0, d1: 0}) == vector(line(z))
    chars = {i: (W[i][0]-2*W[i][2], W[i][1]-W[i][2]) for i in line(z)}
    for i, w in [(13, (1, 1)), (17, (3, 1)), (39, (1, 3)), (92, (-1, 1))]:
        assert chars[i] == w
    return dict(line={str(i): str(v) for i, v in line(z).items()},
                tests={str(i): str(q[i]) for i in [0, 1, 6, 8, 11, 12]})


def compute():
    family, cert = germ()
    cert["family"] = {str(i): str(v) for i, v in family.items()}
    cert["boundary_ranks"] = transport(family)
    cert["groups"] = groups()
    sample = co({i: F(str(v.subs(t, 2))) for i, v in family.items() if v.subs(t, 2)})
    assert not bracket(sample, sample)
    cert["evaluation_at_two"] = rank(evaluate(orbit(sample)), 10)
    return cert


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.dumps(compute(), sort_keys=True, indent=2)+"\n"
    if args.write:
        DEST.write_text(data)
    else:
        assert DEST.read_text() == data
    print("PASS: full plane (32,0) germ, open sixteen-dimensional family and orbits")


if __name__ == "__main__":
    main()
