#!/usr/bin/env python3
"""All nonzero torus weights, reduced Jacobi loci and their finite identifications.

In the certificate a signed index +/- (i+1) denotes +/- the zero-based i-th
Euler vector. The positions of a,b,c,d,e,f within a weight are lexicographic.
Ideal-theoretic equality is only tested after taking radicals. No external
primary decomposition package or choice of random points is used.
"""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path

import sympy as S
import verify_intrinsic_orbit_test as T

A, P, R = T.action, T.P, T.R
CERTIFICATE = (
    Path(__file__).resolve().parents[1] / "certificates" / "intrinsic_weight_lines.json"
)
a, b, c, d, e, f = S.symbols("a b c d e f")
U = (a, b, c, d, e, f)

# For each nontrivial case these are candidate prime ideals to be verified.
PRIMES = {
    (4, 3): [(a, b), (a, c), (b, c)],
    (4, 5): [
        (a, b, d, e),
        (a, c, d, e),
        (2 * d - e, 2 * c - e, 2 * b - e),
        (2 * d - e, 3 * b - c - e, 2 * a + c),
        (a, b, c, e),
        (a, b, c, d),
    ],
    (4, 9): [(a,), (b,)],
    (4, 17): [(2 * a + c,), (b,)],
    (4, 19): [(c - d, 2 * a - d), (b - 2 * d, 2 * a - d), (b, c, d), (a, b, c)],
    (5, 3): [(b - 2 * c + d,), (a,)],
    (5, 10): [
        (f, e, d, c, b),
        (d * d + c * e, b + d, f, a - d),
        (c + e - 2 * f, b + e - 2 * f, a - e + f),
        (d - e, c + e - 2 * f, a - e + f),
        (d - e, b - c, 2 * a + c - e),
    ],
    (5, 14): [
        (c + d + e, 2 * a - d),
        (c + d + e, 2 * b + d),
        (2 * b - c - e, 2 * a + c + e),
        (2 * b + d, 2 * a - d),
    ],
    (5, 18): [(c,), (a + b,)],
    (6, 10): [
        (c + d - e + f, b + d - e + f),
        (c + d - e + f, a - d + e - f),
        (b + d - e + f, a - d + e - f),
        (b - c, a + c),
    ],
}


def equations(n, J):
    cols = []
    mons = []
    for i, j in combinations(range(len(J)), 2):
        q = P.linearized(T.gaussian(n, J[i]), T.gaussian(n, J[j]))
        cols.append(R.restricted_column(q, 6 - n) if n < 6 else P.sparse_column(q))
        mons.append(U[i] * U[j])
    keys = sorted(set().union(*cols))
    if not keys:
        return []
    M = S.Matrix([[col.get(k, 0) for col in cols] for k in keys])
    B, piv = M.rref()
    return [
        S.expand(sum(v * m for v, m in zip(row, mons)))
        for row in B.tolist()[: len(piv)]
    ]


def gb(gens, variables):
    return S.groebner(gens, *variables, domain=S.QQ, order="lex")


def intersect(I, J, variables):
    t = S.Symbol("t")
    basis = gb([t * p for p in I] + [(1 - t) * q for q in J], (t,) + variables)
    return [g for g in basis if t not in g.free_symbols]


def decompose(n, J, eqs):
    variables = U[: len(J)]
    assert len(J) <= len(U)
    ps = PRIMES.get((n, min(J)), [()])
    dims = []
    for prime in ps:
        linear = [g for g in prime if S.total_degree(g) == 1]
        extra = [g for g in prime if g not in linear]
        if linear:
            M = S.Matrix(linear).jacobian(variables)
            assert M.rank() == len(linear)
            assert all(h.subs(dict.fromkeys(variables, 0)) == 0 for h in linear)
        if extra:
            assert (n, min(J)) == (5, 10)
            assert extra == [d**2 + c * e]
            assert S.hessian(extra[0], (c, d, e)).rank() == 3
            assert set().union(*(h.free_symbols for h in linear)) <= {a, b, d, f}
            assert gb(linear, variables).reduce(d)[1] == d
            assert S.Matrix(linear).jacobian((a, b, f)).rank() == 3
        dims.append(len(J) - len(prime))
        B = gb(prime, variables)
        assert all(B.contains(g) for g in eqs)
        assert all(
            any(not B.contains(h) for h in other) for other in ps if other != prime
        )
    I = list(ps[0])
    for prime in ps[1:]:
        I = intersect(I, prime, variables)
    if not I:
        assert not eqs
    E = gb(eqs, variables)
    powers = []
    for g in I:
        v = g
        for h in range(1, 17):
            v = E.reduce(S.expand(v))[1]
            if not v:
                powers.append(h)
                break
            v *= g
        else:
            raise AssertionError((g, eqs))
    return dict(
        component_dimensions=dims,
        primes=[list(map(str, row)) for row in ps],
        intersection=list(map(str, I)),
        powers=powers,
    )


def record(n):
    wt = T.weights(n)
    spaces = defaultdict(list)
    for j, w in enumerate(wt):
        spaces[w].append(j)
        assert T.check_poisson(n, {j: S.S.One}) and any(T.gaussian(n, j))
    actions = []
    for g in T.normalizer(n):
        cols = A._columns(A.pullback_matrix(n, g))
        assert all(len(z) == 1 and abs(z[0][1]) == 1 for z in cols)
        row = [int((z[0][0] + 1) * z[0][1]) for z in cols]
        assert sorted(map(abs, row)) == list(range(1, len(wt) + 1))
        actions.append(row)
    assert len(actions) == len(set(map(tuple, actions)))
    lines = sorted({min(abs(g[j]) - 1 for g in actions) for j in range(len(wt))})
    seen = set()
    blocks = []
    for w, J in spaces.items():
        if not any(w) or w in seen:
            continue
        maps = {}
        for h, g in enumerate(actions):
            seq = [g[j] for j in J]
            target = wt[abs(seq[0]) - 1]
            assert sorted(abs(t) - 1 for t in seq) == spaces[target]
            maps.setdefault(target, []).append([h, seq])
        assert not set(maps) & seen
        seen.update(maps)
        eqs = equations(n, J)
        data = decompose(n, J, eqs)
        data.update(
            basis=J,
            character=w,
            orbit_size=len(maps),
            stabilizer=maps[w],
            transports=[(k, rows[0]) for k, rows in maps.items()],
            jacobi=list(map(str, eqs)),
        )
        # One lift for each target weight, and one full comparison per representative.
        x = {J[0]: 1}
        for _, (h, seq) in data["transports"]:
            g = T.normalizer(n)[h]
            z = {abs(seq[0]) - 1: 1 if seq[0] > 0 else -1}
            assert A.pullback(n, g, x) == z
        if g.det() == -1:
            g = -g
        assert not any(T.equations(n, x, z, False, g))
        assert T.compare(dict(n=n, x=x, y=T.scale(z, 2)))["answer"] == "yes"
        blocks.append(data)
        print(
            n,
            J,
            len(maps),
            len(maps[w]),
            len(eqs),
            data["component_dimensions"],
            data["powers"],
            flush=True,
        )
    assert seen == {w for w in spaces if any(w)}
    assert (len(seen), len(blocks), len(lines)) == {
        4: (24, 13, 31),
        5: (54, 12, 23),
        6: (110, 4, 6),
    }[n]
    fixed_lines = [i for i in lines if not any(wt[i])]
    return dict(
        weight_lines=blocks, coordinate_line_reps=lines, zero_weight_reps=fixed_lines
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    doc = json.loads(json.dumps({n: record(n) for n in (4, 5, 6)}))
    if args.write:
        CERTIFICATE.write_text(json.dumps(doc, indent=2) + "\n")
    else:
        assert doc == json.loads(CERTIFICATE.read_text())
    print(
        "PASS: all 188 nonzero weights, 29 orbit representatives and all reduced Jacobi loci."
    )
