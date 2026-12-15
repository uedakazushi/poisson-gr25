#!/usr/bin/env python3
"""Five regular rank-two tori with two lines of nonzero weights on Gr(2,5)."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from pathlib import Path

import sympy as S

import polyvectors as P
from verify_sixfold_q30_dimension import schouten, add_wedge
from verify_sixfold_torus_nonroot import root, tor, sign, label, orders, X, matrix, br

DEST = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_t2_pair.json"
CASES = {
    5: ((0, 1, 0, -2, 1), (0, 2, -1, 0, -1)),
    9: ((0, 0, 1, -2, 1), (1, -2, 1, 0, 0)),
    10: ((0, 0, 1, -2, 1), (1, -2, 0, 1, 0)),
    11: ((0, 0, 1, -2, 1), (1, -1, 1, 0, -1)),
    13: ((0, 0, 1, -2, 1), (1, 1, 0, -1, -1)),
}


def wmul(w, s):
    return tuple(i * s for i in w)


def basis(w):
    plus = [i for i, x in enumerate(w) for _ in range(x)]
    minus = [i for i, x in enumerate(w) for _ in range(-x)]
    return sorted(set(tuple(sorted(zip(plus, a))) for a in permutations(minus)))


def field(pair):
    return P.wedge(P.vf(*pair[0]), P.vf(*pair[1]))


def fields(w):
    return list(map(field, basis(w)))


def combo(coef, vs):
    out = [{} for _ in range(15)]
    for c, Q in zip(coef, vs):
        out = P.badd(out, Q, c)
    return out


def opposite(w, z):
    cols = [br(y, x) for y, x in combinations_with_replacement(root, 2)]
    cols += [br(y, x) for a in (w, z) for y in fields(a) for x in fields(wmul(a, -1))]
    m = matrix(cols)
    ns = [r[21:, :] for r in m.nullspace()]
    r = S.Matrix.hstack(*ns).columnspace()
    assert m[:, :21].rank() == 9
    return m.rank(), r


u, v, t = S.symbols("u v t")
x0, x1, x2, x3, x4, x5 = X


def strings(L):
    return [str(x) for x in L]


def char_check(w, z):
    """Only the two designated lines occur. The kernel is connected."""
    from math import gcd

    assert gcd(*[w[i] * z[j] - w[j] * z[i] for i, j in combinations(range(5), 2)]) == 1
    s = S.Matrix([[j - y[4] for j in y[:4]] for y in (w, z)])
    a, b = s.nullspace()
    for wt in [(1, -1, 0, 0, 0), (2, -1, -1, 0, 0), (1, 1, -1, -1, 0)]:
        for p in set(permutations(wt)):
            line = [p[i] - p[4] for i in range(4)]
            if a.dot(line) == b.dot(line) == 0:
                assert p in [w, z, wmul(w, -1), wmul(z, -1)]
    return tuple(a[i] * b[j] - a[j] * b[i] for i, j in combinations(range(4), 2))


def move(p, w):
    return tuple(w[p.index(i)] for i in range(5))


def normalizer(w, z):
    rays = [w, wmul(w, -1), z, wmul(z, -1)]
    return [p for p in permutations(range(5)) if move(p, w) in rays and move(p, z) in rays]


def quad(ns):
    """Jacobi ideal on the linear kernel after removing pure Cartan direction."""
    vect = [combo(h[6:, :], root) for h in ns[1:]]
    n = len(vect)
    ys = S.symbols("y:" + str(n))
    if not n:
        return []
    pairs = list(combinations_with_replacement(range(n), 2))
    cols = matrix([br(vect[i], vect[j]) for i, j in pairs])
    rhs = S.Matrix([ys[i] * ys[j] * (1 if i == j else 2) for i, j in pairs])
    return [str(f) for f in S.groebner(cols * rhs, *ys)]


def linear(F):
    return matrix([br(x, F) for x in tor + root])


def free_ratio(F, Gs):
    """Plane 13 (--). Smith form of the varying linear condition on the first kernel."""
    from sympy.matrices.normalforms import smith_normal_form

    ns = linear(F).nullspace()
    fields0 = [combo(h, tor + root) for h in ns]
    M = matrix([br(y, g) for y in fields0 for g in Gs])
    mat = M[:, 0::2] * u + M[:, 1::2] * v
    smith = smith_normal_form(mat.subs(u, 1), domain=S.QQ[v])
    factors = [S.Poly(x, v, domain="QQ").monic().as_expr() for x in smith.diagonal() if x]
    assert len(ns) == 8 and factors == [1] * 5 + [v + 1, v + 1]
    assert mat.subs({u: 0, v: 1}).rank() == 7
    return strings(factors)


def biv(w, p):
    out = {}
    for (a, b), r in zip(basis(w), p):
        if r:
            add_wedge(out, P.labels.index(a), P.labels.index(b), S.Rational(r))
    return out


def mixed_lie(w, z, q):
    return {str(k): str(c) for k, c in schouten(biv(w, [1]), biv(z, q)).items() if c}


def cuts(w, z, perm, q, s):
    F, G = biv(w, [1]), biv(z, q)
    assert not mixed_lie(w, z, q)
    out = []
    for j in range(5):
        row = {}
        word = perm + (4,)
        word = word[j:] + word[:j]
        for i, k in combinations(word, 2):
            add_wedge(row, P.labels.index((i, k)), P.labels.index((k, i)), S.Integer(1))
        for (i, k), r in zip(combinations(range(20, 24), 2), s):
            add_wedge(row, i, k, r)
        eq = [S.expand(c) for q0 in [F, G] for c in schouten(row, q0).values()]
        assert all(not x.free_symbols for x in eq)
        if not any(eq):
            out.append(j)
    return out


def compatible_orders(ns):
    """Intersect the projected linear space with each of the twelve standard lines."""
    A = S.Matrix.hstack(*ns)
    R = A[6:, :]
    assert R[:, 0].is_zero_matrix and R.rank() == A.cols - 1
    for perm in orders:
        sig = S.Matrix(sign(perm))
        if R.row_join(sig).rank() > A.cols - 1:
            continue
        y = S.linsolve((R[:, 1:], sig))
        coeff = S.Matrix([0] + list(next(iter(y))))
        cart = (A * coeff)[:6, :]
        j = max(i for i in range(6) if A[i, 0])
        cart += (t - cart[j]) * A[:6, 0] / A[j, 0]
        yield perm, tuple(cart)


def polynomial(Q):
    return S.Poly.from_dict(P.bivector_pfaffian(Q), *X).as_expr()


def witness(Q, rank):
    if not rank:
        assert not any(Q)
        return None
    for point in ([1, 2, 3, 5, 7, 11], [2, 5, 1, 7, 3, 11], [3, 7, 13, 11, 2, 17]):
        mat = S.Matrix(6, 6, lambda i, j: P.evaluate(P.entry(Q, i, j), point))
        if mat.rank() == rank:
            return point
    raise AssertionError("rank witness not found")


def standard_pf(perm, s, F, G):
    def point(x, keep=True):
        coeff = [r.subs(t, x) for r in s] + sign(perm) + [int(keep)] * 2
        return combo(coeff, tor + root + [F, G])

    P0, P1 = point(0), point(1)
    assert not br(P0, P0) and not br(P1, P1) and not br(P0, P1)
    pf = S.factor((1 - t) * polynomial(P0) + t * polynomial(P1))
    zero = S.factor((1 - t) * polynomial(point(0, False)) + t * polynomial(point(1, False)))
    if pf:
        assert zero
        ratio = S.cancel(pf / zero)
        assert t not in ratio.free_symbols
    return dict(
        pfaffian=str(pf),
        standard_pfaffian=str(zero),
        rank=6 if pf else 4,
        witness=witness(P0, 6 if pf else 4),
    )


def pure_pf(K, F, G):
    f0 = polynomial(P.badd(F, G))
    f1 = polynomial(combo(list(K) + [1, 1], tor + [F, G]))
    return S.factor((1 - t) * f0 + t * f1)


def ratio_pf(K, F, Gs):
    assert len(Gs) == 2

    # Degree at most two because a sum of two simple wedges has cube zero.
    def at(a, b):
        return pure_pf(K, F, combo([a, b], Gs))

    assert not at(0, 0)
    assert not at(1, 0) and not at(2, 0)
    assert not at(0, 1) and not at(0, 2)
    return S.factor(u * v * at(1, 1))


def support_key(w, z, perm=()):
    return (tuple(sorted((w, z))), perm)


def permute_key(key, pi):
    weights, perm = key
    moved = tuple(sorted(move(pi, w) for w in weights))
    if not perm:
        return (moved, ())
    word = tuple(pi[i] for i in perm + (4,))
    w = word[word.index(4) + 1 :] + word[: word.index(4)]
    return (moved, min(w, w[::-1]))


def group_orbits(group, keys):
    rest = set(keys)
    orbits = []
    for key, row in keys.items():
        if key not in rest:
            continue
        orb = {permute_key(key, pi) for pi in group}
        assert orb <= rest
        rest -= orb
        orbits.append(dict(representative=row, labels=sorted(keys[r] for r in orb)))
    assert not rest
    return orbits


def orientation(k, w, z, K, tag, keys, zero_keys):
    (F,) = fields(w)
    Gs = fields(z)
    cols = matrix([br(F, G) for G in Gs])
    ker = cols.nullspace()
    out = dict(
        weights=[w, z],
        first=basis(w),
        second=basis(z),
        mixed_rank=cols.rank(),
        mixed_kernel=[strings(col) for col in ker],
    )
    if not ker:
        return out
    arbitrary = len(ker) == 2
    if arbitrary:
        assert k == 13 and tag == "--"
        out["smith"] = free_ratio(F, Gs)
        q = [1, -1]
        lie = [mixed_lie(w, z, h) for h in ker]
        assert list(lie[0].values()) == ["1"] and list(lie[1].values()) == ["-1"]
        assert lie[0].keys() == lie[1].keys()
        out["special_ratio"] = [1, -1]
        out["mixed_lie"] = lie
    else:
        q = list(ker[0] / next(x for x in ker[0] if x))
        assert not mixed_lie(w, z, q)
    G = combo(q, Gs)
    mat = S.Matrix.vstack(linear(F), linear(G))
    ns = mat.nullspace()
    assert tuple(ns[0]) == K + (0,) * 6
    out["linear_basis"] = [strings(x) for x in ns]
    out["ideal"] = quad(ns)
    rows = []
    for perm, s in compatible_orders(ns):
        assert not arbitrary
        lift = cuts(w, z, perm, q, s)
        assert lift == ([0] if k == 9 and label(perm) == "0123" else [])
        data = dict(order=label(perm), cartan=strings(s), cuts=lift)
        data.update(standard_pf(perm, s, F, G))
        rows.append(data)
        keys[support_key(w, z, perm)] = tag + label(perm)
    out["standard"] = rows
    if arbitrary:
        pf = ratio_pf(K, F, Gs)
        assert pf == 15 * t * u * v * x0 * x1
        assert pure_pf(K, F, combo([2, 3], Gs)) == 90 * t * x0 * x1
    else:
        pf = pure_pf(K, F, G)
    out["cartan_pfaffian"] = str(pf)
    out["cartan_rank"] = 6 if pf else 4
    out["cartan_witness"] = witness(combo(list(K) + [1, 1], tor + [F, G]), out["cartan_rank"])
    if not rows:
        zero_keys[support_key(w, z)] = tag
    return out


def plane(k, w, z):
    K = char_check(w, z)
    group = normalizer(w, z)
    rk, rels = opposite(w, z)
    assert rk == {5: 11, 9: 11, 10: 11, 11: 13, 13: 13}[k]
    if rk == 11:
        assert not rels
    else:
        assert rels == [S.Matrix([0, 0, -1, 1, 0])]
    rows = {}
    keys = {}
    zero_keys = {}
    for i, j in product((1, -1), repeat=2):
        tag = "".join("+" if h == 1 else "-" for h in (i, j))
        rows[tag] = orientation(k, wmul(w, i), wmul(z, j), K, tag, keys, zero_keys)
    std = group_orbits(group, keys)
    extra = group_orbits(group, zero_keys)
    assert (len(std), len(extra)) == {5: (2, 1), 9: (5, 0), 10: (0, 2), 11: (2, 1), 13: (1, 1)}[
        k
    ]
    return dict(
        normalizer=list(map(label, group)),
        K=strings(K),
        opposite_rank=rk,
        opposite_relations=[strings(x) for x in rels],
        rows=rows,
        standard_orbits=std,
        additional_orbits=extra,
    )


def compute():
    return {str(k): plane(k, w, z) for k, (w, z) in CASES.items()}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(compute(), ensure_ascii=False, sort_keys=True, indent=2) + "\n"
    if args.write:
        DEST.write_text(data)
    assert DEST.read_text() == data
    print(
        "Verified five two-line planes, eleven 24-dimensional and four 23-dimensional components."
    )
