#!/usr/bin/env python3
"""Four generically smooth mixed components on weight lines 8 and 17.

Check the normal forms, full Jacobi and evaluation ranks, and the
rank stratification and stabilizer generators on the mixed loci.
"""

from argparse import ArgumentParser
from itertools import combinations
import json

import sympy as S

import verify_fivefold_b_local as B
import verify_fivefold_projective_lines as C
from verify_fivefold_nonvertical_e5 import (
    A, E, F, V, at, bracket, col, evaluate, orbit, pfaffian, rank, t,
)

CERTIFICATE = C.DEST.with_name("fivefold_mixed_smooth.json")
u, v = S.symbols("u v")
FORMS = {
    (8, 0): {
        12: v-u, 20: -u, 33: v, 40: 2*v, 60: u,
        63: -(u+v)/2, 65: u, 71: 3*u+v, 96: v,
    },
    (17, 0): {10: -12, 23: 6, 36: -25, 41: 1, 56: 3, 59: 3},
    (17, 1): {
        10: u-v, 13: 2*v-u, 15: 2*v-u, 23: (v-u)/2, 41: u, 56: v, 59: 1,
    },
    (17, 6): {
        10: u-v, 13: 2*u+v, 15: 2*v-u, 23: u, 36: 1, 41: u, 56: v,
    },
}
EXCEPTIONS = {
    (8, 0): {
        111: "-5 -3/7 -1/3 -1/5 0 1/7 1/3 3/5 1 3",
        110: "infty", 104: "-1",
    },
    (17, 1): {111: "-1 15/13", 109: "1/3 1 7/5", 108: "3"},
    (17, 6): {
        111: "-3/7 1/11 3", 110: "-1/5 infty", 109: "1", 106: "1/3", 104: "-1",
    },
}


def e(i, j):
    y = S.zeros(5)
    y[i, j] = 1
    return y


X = e(1, 0) - e(3, 4) + 2*e(4, 1)
Y = e(3, 1) + e(4, 0)
EXTRA = {
    (8, 0): {"-1": [e(3, 0)], "0": [e(2, 0)]},
    (17, 1): {"3": [e(3, 0)]},
    (17, 6): {"-1": [e(2, 0), e(4, 1)], "1": [e(3, 0)]},
}


def kill(row, generators):
    z = S.SparseMatrix(126, 1, {(i, 0): c for i, c in row.items()})
    w = e(0, 3) + e(1, 4)
    w -= w.T
    assert S.Matrix.hstack(*(a.reshape(25, 1) for a in generators)).rank() == len(generators)
    for a in generators:
        assert a.T*w + w*a == S.zeros(5) and a**5 == S.zeros(5)
        assert A.lie_action(5, a)*z == S.zeros(126, 1)
    assert all(a*b == b*a for a, b in combinations(generators, 2))
    return [[[i, j, int(c)] for (i, j), c in sorted(a.todok().items())] for a in generators]


def lines(key, row, info):
    n, k = key
    piece = info["pieces"][k]
    assert piece["index"] == [k, 0] and [k] in info["mixed_orbits"]
    assert piece["dim"] == (2 if key == (17, 0) else 3)
    assert info["size"] == 8 and info["case"] == n
    assert info["ideals"][k] == C.IDEALS[str(n)][k]
    ideal, = C.split(n, info["ideals"][k])
    assert set(row) <= set(info["indices"])
    sub = {C.x[i]: row.get(i, 0) for i in info["indices"]}
    assert all(not S.expand(p.subs(sub)) for p in ideal)
    weights = sorted(set(C.W[i] for i in row))
    assert [list(z) for z in weights] == piece["support"]
    assert len(C.orbit(tuple(tuple(z) for z in info["weights"]))) == 8
    assert S.Matrix(weights).rank() == 2
    a, b, r = S.symbols("a b r")
    diag = S.diag(a, b, r, 1/a, 1/b)
    image = A.pullback(5, diag, dict.fromkeys(row, 1))
    for i in row:
        h, j, m = C.W[i]
        assert S.cancel(image[i] - a**h*b**j*r**m) == 0
        value = image[i].subs({a: b**3} if n == 8 else {r: b**2/a})
        assert S.cancel(value - (b**2 if n == 8 else a*b)) == 0
    return {str(i): str(q) for i, q in row.items()}


def specialize(row, a, b):
    return {i: S.sympify(c).subs({u: a, v: b}) for i, c in row.items()}


def clear(row):
    return V.combine({
        i: B.RING.from_dict({m: F(str(v)) for m, v in S.Poly(c, t).terms() if v})
        for i, c in row.items()
    }, E)


def check_ranks(key, row):
    # Finite chart u/v=t+3. Choose minors at t=1 with two pivot orders.
    q = clear(specialize(row, t+3, 1))
    assert not bracket(q, q)
    if key[0] == 8:
        assert all(not pfaffian(q, *p) for p in combinations(range(5), 4))
    O = B.convert(orbit(q))
    J = B.convert([bracket(q, z) for z in E])
    minors = {}
    candidates = set()
    for name, cols, r in [("G", O, 13), ("J", J, 112)]:
        p, a = B.minor(cols, r)
        h, b = B.minor(cols, r, reverse=True)
        minors[name] = [a, b]
        for f, _ in p.gcd(h).factor()[1]:
            assert f.degree() == 1
            candidates.add(-f[0]/f[1])
    special = {}
    for x in sorted(candidates):
        special[str(x+3)] = [len(B.span(B.sample(cols, x))) for cols in [O, J]]
    infinity = at(specialize(row, 1, 0))
    special["infty"] = [len(B.span(orbit(infinity))),
                        len(B.span([bracket(infinity, z) for z in E]))]
    assert {x: j for x, (_, j) in special.items() if j != 112} == {
        x: j for j, values in EXCEPTIONS[key].items() for x in values.split()
    }
    assert {x: g for x, (g, _) in special.items() if g != 13} == {
        x: 13-len(gen) for x, gen in EXTRA[key].items()
    }
    root = X if key[0] == 8 else Y
    general = kill(row, [root])
    jumps = {x: kill(specialize(row, S.Rational(x), 1), [root]+gen)
             for x, gen in EXTRA[key].items()}
    return dict(minors=minors, special_G_J=special, generic_U=general, special_U=jumps)


def compute():
    cases = json.loads(C.DEST.read_text())["cases"]
    results = []
    for key, row in FORMS.items():
        r = 14 if key == (17, 0) else 13
        form = lines(key, row, cases[key[0]])
        chart = specialize(row, t+3, 1)
        q = at(chart, 1)
        assert not bracket(q, q)
        G = orbit(q)
        family = G + [col(at(chart, 1, derivative=True))]
        record = dict(
            case=key[0], piece=key[1], form=form,
            G=rank(G, r), H=rank(G+[col(q)], r),
            family=rank(family, 14),
            evaluation=rank(evaluate(family), 7 if key[0] == 8 else 10),
            Jacobi=rank([bracket(q, z) for z in E], 112),
        )
        if r == 13:
            record.update(check_ranks(key, row))
        results.append(record)
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print("PASS: four mixed components, constants, ranks and stabilizer generators.")
