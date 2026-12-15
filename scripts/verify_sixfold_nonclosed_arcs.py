#!/usr/bin/env python3
"""Positive transverse deformations on axes 13,20 and all monomial comparisons."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import lcm
from pathlib import Path
import json

import sympy as S
from flint import fmpq_mat
from polyvectors import (
    B,
    add,
    badd,
    gpairs,
    labels,
    lie_derivative,
    linearized,
    pairs,
    rank_columns,
    sparse_column,
    vectors,
    vf,
    wedge,
)
from verify_sixfold_axis_linear import (
    ROWS,
    axes,
    index_basis,
    invariant,
    normals,
    point,
    tiny,
    wt2,
    wtparts,
)
from verify_sixfold_axis_quadratic import DEST as QUADRATIC
from verify_sixfold_torus_multiroot import lin, rank, terms

HERE = Path(__file__).resolve().parent
DEST = (
    HERE.parent / "certificates" if HERE.name == "scripts" else HERE
) / "sixfold_nonclosed_arcs.json"
# Linear label, quadratic label, permutation to target (+1), permutation to self (-1).
MATCHES = [
    ("L0", "Q1_1", "04132", "02143"),
    ("L2", "Q158_1", "21304", "10324"),
    ("L5", "Q23_1", "30124", "10324"),
    ("L7", "Q67_2", "01342", "04321"),
    ("L9", "Q259_2", "02413", "10432"),
    ("L10", "Q259_3", "02413", "10432"),
]


def seeds():
    """Integral multiples y=m*pi of the previously certified representatives."""
    for j in (0, 2, 5, 7, 9, 10):
        i, s, t, a = ROWS[j]
        yield f"L{j}", i, a[-1], point(j)
    data = json.loads(QUADRATIC.read_text())
    for i in (13, 20):
        assert data[str(i)]["basis"] == index_basis(i)
        for row in data[str(i)]["solutions"]:
            if row["dimension"] != 26 and row["tag"] != "23_1":
                continue
            m = row["integer_multiplier"]
            a = [S.Rational(t) * m for t in row["solution"]]
            assert all(z.is_integer for z in a)
            yield "Q" + row["tag"], i, m, lin(invariant(i), a)


def coeffs(L, p):
    R, k = fmpq_mat(terms(L + [p])).rref()
    assert k == len(L)
    return [S.Rational(str(R[j, k])) for j in range(k)]


def degree(i, w):
    return sum(a * b for a, b in zip(axes[i], w))


@lru_cache(None)
def coordinates(i, b):
    """Indices of our ascending independent wedge columns in the weight block."""
    js = [j for j in range(len(B)) if degree(i, wt2(j)) == b]
    ks = rank_columns([sparse_column(B[j]) for j in js], keep_certificate=True)[1]
    indices = [js[j] for j in ks]
    assert [B[j] for j in indices] == wtparts(i)[1][b]
    return indices


def arc(tag, i, m, p):
    """Compute the normal line and (when needed) its weight-ten correction."""
    gb, bb = wtparts(i)
    assert not gb[5] and sum(len(u) for u in bb.values()) == 252
    assert not any(linearized(p, p))
    assert rank([lie_derivative(v, p) for v in vectors] + [p]) == 24
    assert all(degree(i, w) == 0 for w in section(p))
    normal = dict(normals(i, p))
    expected = [5] if tag in ("L5", "Q23_1") else [-5, 5]
    assert sorted(normal) == expected and all(len(v) == 1 for v in normal.values())
    (q,) = normal[5]
    a = coeffs(bb[5], q)
    assert not any(linearized(p, q))
    U = bb[10]
    assert len(U) == (2 if i == 20 else 0)
    c = coeffs([linearized(p, v) for v in U], linearized(q, q)) if U else []
    c = [-x / 2 for x in c]
    d = lcm(*(int(x.q) for x in c))
    r = lin(U, [int(y * d) for y in c])
    # r=d*v_10. These identities are coefficientwise in the parameter.
    assert not any(badd(tiny(linearized(q, q), d), linearized(p, r), 2))
    assert not any(linearized(q, r)) and not any(linearized(r, r))
    z = badd(tiny(badd(p, q), d), r)
    assert not any(linearized(z, z))
    G = [lie_derivative(v, z) for v in vectors]
    assert rank(G) == 24 and rank(G + [z]) == 25
    data = dict(
        axis=i,
        m=m,
        v5=list(map(str, a)),
        v10=list(map(str, c)),
        d=d,
        normal=expected,
        orbit=24,
        scaled_orbit=25,
    )
    return z, data


def relabel(g, s):
    a, b = labels[g]
    return (
        vf(s[a], s[b])
        if a != b
        else [add(x, y, -1) for x, y in zip(vf(s[a], s[a]), vf(s[4], s[4]))]
    )


@lru_cache(None)
def wb():
    W = defaultdict(list)
    for j, k in enumerate(B):
        W[wt2(j)].append(j)
    out = {}
    for w, L in W.items():
        inds = rank_columns([sparse_column(B[j]) for j in L], keep_certificate=True)[1]
        out[w] = [L[j] for j in inds]
    assert sum(map(len, out.values())) == 252
    return out


def char(j, m):
    return tuple(
        sum(u // 2 + 2 == i for u in pairs[j])
        - sum(u % 2 == i for u in pairs[j])
        - sum(k * ((u // 2 + 2 == i) - (u % 2 == i)) for u, k in enumerate(m))
        for i in range(5)
    )


def section(p):
    out = {}
    for (j, m), c in sparse_column(p).items():
        w = char(j, m)
        if w not in out:
            out[w] = [{} for _ in pairs]
        out[w][j][m] = c
    return out


def express(p):
    D = {}
    for w, t in section(p).items():
        c = coeffs([B[j] for j in wb()[w]], t)
        D[w] = [(j, z) for z, j in zip(c, wb()[w]) if z]
    return D


O = (0,) * 5


def relabel_weight(w, s):
    u = [0] * 5
    for j, k in enumerate(s):
        u[k] = w[j]
    return tuple(u)


@lru_cache(None)
def pair_move(k, s):
    return wedge(*(relabel(j, s) for j in gpairs[k]))


def move(d, s):
    out = {}
    for w, C in d.items():
        q = [{} for j in pairs]
        for j, c in C:
            q = badd(q, pair_move(j, s), c)
        out[relabel_weight(w, s)] = q
    return out


def coeff_ratio(X, Y):
    t = None
    for x, y in zip(X, Y):
        if x.keys() != y.keys():
            return
        for k in x:
            if t is None:
                t = S.Rational(y[k], x[k])
            if t * x[k] != y[k]:
                return
    return t


def basis(w):
    for I in combinations(range(len(w)), 4):
        D = S.Matrix([w[j][:-1] for j in I])
        if abs(D.det()) == 5:
            A = S.Matrix([a[:-1] for a in w]) * D.inv()
            if all(x.is_integer for x in A):
                return I, A
    raise ValueError("basis not found")


def test(target, moved, I, A, ratio):
    """Return the multiplier and basis character values or a failed weight."""
    W = sorted(target)
    R = []
    for w in W:
        r = coeff_ratio(moved[w], target[w])
        if r is None:
            return {"not_proportional": w}
        R.append(r)
    scale = R[W.index(O)]
    values = [R[j] / scale for j in I]
    for k, r in enumerate(R):
        assert r == scale * S.prod(v**a for v, a in zip(values, A[k, :]))
    return (
        dict(multiplier=int(scale * ratio), characters=list(map(str, values)))
        if scale * ratio in [-1, 1]
        else None
    )


def compare(points, data):
    """All ordered pairs and all 120 permutations (pushforward convention)."""
    D = {tag: express(p) for tag, p in points.items()}
    W = {tag: section(p) for tag, p in points.items()}
    A = {tag: basis(sorted(d)) for tag, d in W.items()}
    for tag, (I, L) in A.items():
        i = data[tag]["axis"]
        assert O in W[tag] and all(degree(i, w) % 5 == 0 for w in W[tag])
        assert len({a % 5 for a in axes[i]}) == 5
        data[tag].update(support=sorted(W[tag]), basis=[sorted(W[tag])[k] for k in I])
    ok = []
    failed = []
    rejected = 0
    mapperm = defaultdict(dict)
    for tag, d in D.items():
        for s in permutations(range(5)):
            E = {relabel_weight(w, s) for w in d}
            candidates = [u for u, e in W.items() if E == e.keys()]
            rejected += len(W) - len(candidates)
            if not candidates:
                continue
            moved = move(d, s)
            for u in candidates:
                # z_tag = d_tag * x_tag for the integral representatives.
                r = test(W[u], moved, *A[u], S.Rational(data[tag]["d"], data[u]["d"]))
                assert r is not None
                perm = "".join(map(str, s))
                rec = dict(source=tag, target=u, permutation=perm, **r)
                if "not_proportional" in r:
                    failed.append(rec)
                    continue
                ok.append(rec)
                sign = r["multiplier"]
                assert sign not in mapperm[tag, u]
                mapperm[tag, u][sign] = perm
                if tag == u and sign == -1:
                    h = axes[data[tag]["axis"]]
                    assert all(s[s[j]] == j for j in range(5))
                    assert len({(h[s[j]] + h[j]) % 5 for j in range(5)}) == 1
    assert rejected == 17216 and len(ok) == 48 and len(failed) == 16
    assert all(f["not_proportional"] == (-1, -1, 1, 0, 1) for f in failed)
    for (a, b, t, s), size in zip(MATCHES, (14, 12, 11, 12, 16, 16), strict=True):
        assert len(W[a]) == len(W[b]) == size
        for x in [a, b]:
            for y in [a, b]:
                assert set(mapperm[x, y]) == {1, -1}
            assert mapperm[x, x][1] == "01234"
        assert mapperm[a, b][1] == t and mapperm[a, a][-1] == s
    return dict(support_mismatch=rejected, failed_weights=failed, solutions=ok)


def compute():
    points = {}
    records = {}
    for tag, i, m, p in seeds():
        print("Checking", tag, flush=True)
        points[tag], records[tag] = arc(tag, i, m, p)
    assert len(points) == 12 and set(points) == {
        k for a, b, _, _ in MATCHES for k in [a, b]
    }
    basis_data = {
        str(i): {str(b): coordinates(i, b) for b in [5, 10]} for i in [13, 20]
    }
    return dict(basis=basis_data, arcs=records, comparison=compare(points, records))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    data = json.dumps(compute(), indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(data)
    assert DEST.read_text() == data
    print("Verified 12 transverse arcs and six monomial-equivalence classes.")


if __name__ == "__main__":
    main()
