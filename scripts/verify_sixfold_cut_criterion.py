#!/usr/bin/env python3
"""Pluecker normality and exact hyperplane-extension obstructions, v0.82.

The logarithmic Hamiltonian reduces the fifteen correction variables.
For (38,10) we also check a nonzero coefficient directly in all variables.
"""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement as cwr
import json
from pathlib import Path

import sympy as S
from sympy.matrices.normalforms import invariant_factors

import polyvectors as P
from verify_linear_section_restriction import LINEAR_FORMS, substitute
from verify_intrinsic_orbit_action import lie_action
from verify_fivefold_plane_regular import graphs, section
from verify_fivefold_omega8_tori import OMEGA

DEST = Path(__file__).resolve().parents[1]/"certificates"/"sixfold_cut_criterion.json"
ELL = LINEAR_FORMS[0]
CHOICES = list(combinations([i for i in range(10) if i != 2], 4))
EXPECTED_EMPTY = {
    (22, 11), (23, 1), (23, 10), (23, 24), (23, 27),
    (32, 0), (32, 2), (32, 17), (32, 18), (32, 19), (32, 20), (32, 21),
    (38, 10), (39, 8),
}
MAX_PARAMS = {(9, 5), (17, 3), (32, 28), (32, 31)}


def kernel():
    pairs = []
    for i in range(5):
        w = [{} for _ in range(3)]
        if i < 2:
            w = [P.add({}, P.variable(2*j+i), -1) for j in range(3)]
        else:
            w[i-2] = {P.Z: 1}
        pairs.append(([w[0], {}, w[1], {}, w[2], {}], [{}, w[0], {}, w[1], {}, w[2]]))
    names = list(cwr(range(5), 2))
    names.remove((2, 2))
    names.append((2, 2))
    bases, actions = [], []
    for i, j in names:
        y = P.wedge(pairs[i][0], pairs[j][1])
        if i != j:
            y = P.badd(y, P.wedge(pairs[j][0], pairs[i][1]))
        Q = S.zeros(5)
        Q[i, j] = Q[j, i] = 1
        K = [P.mul(ELL, f) for f in y]
        B = Q*OMEGA
        # 5 y(d ell, -) - div(ell y) = 4 rho(Q Omega).
        for h in range(6):
            lhs, rhs = {}, {}
            for l in range(6):
                prod = P.mul(P.diff(ELL, l), P.entry(y, l, h))
                lhs = P.add(P.add(lhs, prod, 5), P.diff(P.entry(K, l, h), l), -1)
            for (r, s), c in B.todok().items():
                rhs = P.add(rhs, P.vf(r, s)[h], 4*int(c))
            assert lhs == rhs
        bases.append(K)
        actions.append(lie_action(5, B))
    return names, bases, actions


NAMES, KERNEL, ACTIONS = kernel()


@lru_cache(None)
def euler(i):
    return P.gaussian([ELL]+[P.plucker[j] for j in CHOICES[i]])


def combine(terms):
    z = [{} for _ in P.pairs]
    for v, y in terms:
        if v:
            z = P.badd(z, y, v)
    return z


def row_string(row):
    return {str(i): str(v) for i, v in sorted(row.items()) if v}


def direct_witness(row):
    point = combine((Fraction(str(v)), euler(i)) for i, v in row.items())
    key = (P.triples.index((0, 2, 4)), (0, 0, 1, 0, 1, 0))

    def coefficient(x, y):
        return P.sparse_column(P.linearized(x, y)).get(key, 0)

    value = coefficient(point, point)
    assert value == Fraction(4, 9)
    assert all(coefficient(point, k) == 0 for k in KERNEL)
    assert all(coefficient(k, l) == 0 for k, l in cwr(KERNEL, 2))
    return dict(triple=[0, 2, 4], monomial=key[1], constant=str(value),
                linear_zero=15, quadratic_zero=120)


def action_matrix(row):
    v = S.SparseMatrix(126, 1, {(i, 0): c for i, c in row.items()})
    return S.Matrix.hstack(*(D*v for D in ACTIONS))


def residual(row, basis):
    x = combine((c, euler(i)) for i, c in row.items())
    vectors = [combine(zip(u, KERNEL)) for u in basis]
    z = S.symbols(f"z:{len(basis)}")
    jac = P.linearized(x, x)
    assert all(not S.cancel(v) for f in jac for v in substitute(f, 1).values())
    equations = P.sparse_column(jac)
    for j, v in enumerate(vectors):
        for i, c in P.sparse_column(P.linearized(x, v)).items():
            equations[i] = equations.get(i, 0)+2*c*z[j]
        for h in range(j, len(vectors)):
            for i, c in P.sparse_column(P.linearized(v, vectors[h])).items():
                equations[i] = equations.get(i, 0)+(1 if j == h else 2)*c*z[j]*z[h]
    return z, sorted({S.cancel(x) for x in equations.values()}-{S.Integer(0)}, key=str)


def encode_basis(basis):
    return [{"".join(map(str, NAMES[i])): str(x) for i, x in enumerate(v) if x} for v in basis]


def exact(row):
    basis = action_matrix(row).nullspace()
    z, eq = residual(row, basis)
    gb = S.groebner(eq, *z, order="lex", domain=S.QQ)
    return dict(basis=encode_basis(basis), ideal=list(map(str, gb)), empty=list(gb) == [1])


def family(key, row, t):
    """Exact fiber over every normalized parameter in four maximal families."""
    den = S.lcm([v.as_numer_denom()[1] for v in row.values()])
    mat = action_matrix({i: S.cancel(x*den) for i, x in row.items()})
    factors = [v for v in invariant_factors(mat, domain=S.QQ[t]) if v]
    assert len(factors) == 13
    f = S.Poly(factors[-1], t).sqf_part().monic().as_expr()
    roots = S.roots(f, t)
    assert sum(roots.values()) == S.degree(f, t)
    exceptional = {}
    for r in roots:
        if den.subs(t, r):
            exceptional[str(r)] = exact({i: x.subs(t, r) for i, x in row.items()})
            assert not exceptional[str(r)]["empty"]
    assert set(exceptional) == {
        (9, 5): {"-1/2", "3/2"}, (17, 3): {"0"}, (32, 28): set(), (32, 31): set(),
    }[key]
    basis = []
    for v in mat.nullspace():
        u = (v*S.lcm([c.as_numer_denom()[1] for c in v])).applyfunc(S.cancel)
        assert S.gcd_list(list(u)).is_number
        basis.append(u)
    assert basis[0][-1] == 0 and basis[1] == S.eye(15)[:, -1]
    (u, v), eq = residual(row, basis)
    s = S.Symbol("s")
    relations = [s*t-1] if den.has(t) else []
    target = {
        (9, 5): [(u-3*t)*(2*u-1)],
        (17, 3): [(5*u-3*t)*(5*u-19*t+10)],
        (32, 28): [(8*t-5)*u+1, v*(2*t+1)],
        (32, 31): [(2*t-4)*u+1, v*(t+1)],
    }[key]

    def groebner(terms):
        return list(S.groebner(terms+relations, s, u, v, t, order="lex", domain=S.QQ))

    given = []
    for g in eq:
        p, q = g.as_numer_denom()
        assert all(not h.has(t) or den.has(t) and S.cancel(h/t).is_number
                   for h, power in S.factor_list(q)[1])
        given.append(p)
    assert groebner(given) == groebner(target)
    return dict(parameter=str(t), denominator=str(den), basis=encode_basis(basis),
                smith=list(map(str, factors)), ideal=list(map(str, target)),
                exceptional=exceptional)


def other_parameters(key, row):
    """One effective lift on all remaining positive-parameter graphs."""
    if key[0] in (9, 11, 17):
        matrix = S.eye(15)[:, NAMES.index((2, 3))]
        (u,), eq = residual(row, [matrix])
        monic = {S.Poly(x, u).monic().as_expr() for x in eq}
        assert len(monic) == 1
        relation = monic.pop()
        assert S.degree(relation, u) == 2
        for x in eq:
            assert S.cancel(x/relation).is_number
        assert S.Poly(relation, *sorted(relation.free_symbols, key=str), domain=S.QQ)
        return dict(lift="Q23=z0", relation=str(relation))
    if key in [(32, 29), (32, 32), (38, 28)]:
        matrix = S.eye(15)[:, NAMES.index((2, 4))]
        (u,), eq = residual(row, [matrix])
        assert all(not S.cancel(g.subs(u, S.Rational(1, 2))) for g in eq)
        return dict(lift="Q24=1/2")
    assert not residual(row, [])[1]
    return dict(lift="Euler")


def compute():
    records = []
    empty, maximal, full = set(), set(), 0
    for key, p, data in graphs():
        max_case = data.startswith("M") or data == "?"
        if max_case:
            maximal.add(key)
        h = section(p)
        params = set().union(*(x.free_symbols for x in h.values()))
        rec = dict(key=list(key), row=row_string(h), maximal=max_case)
        if not params:
            out = exact(h)
            rec["fiber"] = out
            if out["empty"]:
                empty.add(key)
            full += 1
        elif key in MAX_PARAMS:
            assert max_case and len(params) == 1
            rec["fiber"] = family(key, h, next(iter(params)))
            full += 1
        else:
            assert not max_case
            rec["witness"] = other_parameters(key, h)
        if key == (38, 10):
            rec["direct"] = direct_witness(h)
        records.append(rec)
    assert len(records) == 102 and len(maximal) == 34
    assert empty == EXPECTED_EMPTY and len(empty & maximal) == 8
    return dict(rows=records, full_fibers=full, never=[list(x) for x in sorted(empty)])


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    assert __debug__
    doc = compute()
    payload = json.dumps(doc, sort_keys=True, indent=2)+"\n"
    if args.write:
        DEST.write_text(payload)
    assert DEST.read_text() == payload
    print("102 normalized graphs checked, full extension fibers for", doc["full_fibers"])
