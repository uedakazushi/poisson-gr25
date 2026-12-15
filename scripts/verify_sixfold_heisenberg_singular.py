#!/usr/bin/env python3
"""Check the singular Schubert sections of the four rank-six H_5 curves."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import json

import sympy as S

import polyvectors as P
import verify_heisenberg_families as H
from verify_genus4_component import coefficients

DEST = Path(__file__).resolve().parents[1] / 'certificates' / 'sixfold_heisenberg_singular.json'
T, W, V, K = S.symbols('t w v k')
V_ON_B = -(W-2)*(W-4)**2/(4*(W-6))
CUSP = V**2 + 11*V - 1
CUSP_B = (W**2-20)*(W**2-10*W+20)**2
CONFIG = {
    'Psi+': [(1, K-1, 3*V+4), (4, S.S(1), V+8)],
    'Psi-': [(4, K**2*V**2-3*K*V+1, 1), (1, K*V+1, 4*V-3)],
    'RGamma': [(2, K*V-1, 4*V-3), (3, K**2*V**2+3*K*V+1, 1)],
    'Bring': [(2, S.S(1), 2*W**3-20*W**2+65*W-70),
              (3, S.S(1), W**4-2*W**3-12*W**2+80)]
}


def curves():
    inv = H.invariant_basis()[2]
    yield 'Psi+', H.pure_family(inv, 1)[0]
    yield 'Psi-', H.pure_family(inv, -1)[0]
    yield 'RGamma', [H.reflection(q) for q in H.gaussian_curve()]
    yield 'Bring', inv


def pfaffian(curve, bring, omit=()):
    """Keep the jets needed on the two coordinate planes, then expand."""
    def keep(m):
        return any(sum(m[:6])-m[1]-m[j] <= int(not bring) for j in (0, 3))

    z = [{} for _ in P.pairs]
    a = coefficients() if bring else [{(i, 0): 1} for i in range(6)]
    assert len(curve) == len(a)
    for u, q in zip(a, curve):
        z = P.badd(z, [{m+n: d*c for m, d in p.items() if keep(m)
                        for n, c in u.items()} for p in q])

    def rec(ii):
        if len(ii) == 2:
            return P.entry(z, *ii)
        out = {}
        for j in range(1, len(ii)):
            out = P.add(out, P.mul(P.entry(z, ii[0], ii[j]),
                                   rec(ii[1:j]+ii[j+1:])), (-1)**(j-1))
        return out

    groups = defaultdict(list)
    for m, d in rec(tuple(i for i in range(6) if i not in omit)).items():
        if keep(m):
            groups[m[:6]].append(d*T**m[6]*W**m[7])
    return {m: sum(c) for m, c in groups.items()}


def restrict(f, j, normal=None):
    return {(m[1], m[j]): p for m, p in f.items()
            if sum(m)-m[1]-m[j] == int(normal is not None)
            and (normal is None or m[normal])}


def reduce_t(poly):
    """Factor off the common residue of the t exponents modulo 5."""
    ts = S.Poly(poly, T).terms()
    r, = {a[0] % 5 for a, _ in ts}
    return T**r * S.factor(sum(z*V**(a[0]//5) for a, z in ts))


def units_only(p, support, variable):
    """All zeros of p must be among the zeros of support."""
    f = S.Poly(p, variable)
    assert not f.is_zero
    g = f.sqf_part()
    assert g.gcd(S.Poly(support, variable)).degree() == g.degree()


def check(name, f, side, curve):
    j = (3, 0)[side]
    s, g, exc = CONFIG[name][side]
    pp = restrict(f, j)
    assert len(pp) == 5
    m = [reduce_t(pp[e]) for e in [(0, 0), (5, 0), (0, 5), (3, 1), (1, 2)]]
    bring = name == 'Bring'
    if bring:
        m = [S.factor(a.subs(V, V_ON_B)) for a in m]
    a, b, c, d, e = m
    u = b + d*T**s*K + e*T**(2*s)*K**2
    # Divide Q by b^2. Each coefficient is rational in v or in w.
    ds, es, cs = [S.cancel(reduce_t(p)/b**l) for p, l in
                  [(d*T**s, 1), (e*T**(2*s), 1), (4*a*c*T**(5*s), 2)]]
    if bring:
        ds, es, cs = [S.cancel(r.subs(V, V_ON_B)) for r in (ds, es, cs)]
    q = S.cancel((1+ds*K+es*K**2)**2 - cs*K**5)
    var = W if bring else V
    assert q.free_symbols <= {K, var}
    num, den = q.as_numer_denom()
    qpoly = S.Poly(num, K)
    assert qpoly.degree() == 5 and not den.has(K)
    support = (W-2)*(W-4)*(W-6) if bring else V
    for p in (den, qpoly.LC(), qpoly.TC()):
        units_only(p, support, var)
    # Q/g has simple roots, and g divides Q/g, also after specialization.
    sf = S.div(num, g, K)
    quotient, remainder = S.div(sf[0], g, K)
    assert sf[1] == remainder == 0
    units_only(S.cancel(quotient).as_numer_denom()[1], support, var)
    sf = S.cancel(sf[0])
    units_only(sf.as_numer_denom()[1], support, var)
    disc = S.factor(S.discriminant(sf.as_numer_denom()[0], K))
    bad = support * exc
    units_only(disc, bad*CUSP_B if bring else bad*CUSP, var)
    remainders = []
    if g != 1:
        assert not bring
        # In each transverse derivative all x+2y agree modulo five.
        # Substitute y=t^s*k*x^2 and x^5=-2A_0/U and clear U.
        normals = [restrict(f, j, n) for n in sorted(set(range(6))-{1, j})]
        # Also project the bivector along the plane and take its 4x4 Pfaffian.
        normals.append(restrict(pfaffian(curve, False, (1, j)), j))
        for z in normals:
            if not z:
                remainders.append(0)
                continue
            assert len({(x+2*y) % 5 for x, y in z}) == 1
            l = max((x+2*y)//5 for x, y in z)
            h = sum(p*T**(s*y)*K**y*(-2*a)**((x+2*y)//5)*u**(l-(x+2*y)//5)
                    for (x, y), p in z.items())
            remainder = S.rem(reduce_t(h), g, K)
            assert remainder == 0
            remainders.append(int(remainder))
    return dict(s=s, repeated=str(g), nodes=5*int(S.degree(g, K)),
                transverse_and_pf4_remainders=remainders,
                coefficients=list(map(str, m)), discriminant=str(disc), exceptional=str(exc))


def run():
    assert S.factor(S.discriminant((W-2)*(W-4)**2+4*V*(W-6), W)+256*V*CUSP) == 0
    assert S.cancel(CUSP.subs(V, V_ON_B)-CUSP_B/(16*(W-6)**2)) == 0
    out = {}
    for name, curve in curves():
        f = pfaffian(curve, name == 'Bring')
        a, b = [check(name, f, j, curve) for j in range(2)]
        out[name] = dict(a=a, b=b, conductor_degree=6*a['nodes']+4*b['nodes'])
    return out


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = run()
    if args.write:
        DEST.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    else:
        assert json.loads(DEST.read_text()) == result
    for key, row in result.items():
        print(key, row['a']['nodes'], row['b']['nodes'], row['conductor_degree'])
