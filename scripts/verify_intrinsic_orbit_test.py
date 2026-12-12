#!/usr/bin/env python3
"""Exact orbit tests on Y4/Y5/Y6 Euler coordinates over C (rational input).

No options: verify the examples and all maximal-torus normalizer actions.
--compare FILE: JSON with n, x, y and optional group ("G" or "H"), g, s.
x,y are zero-based sparse dictionaries; enter fractions as strings.
Example: {"n":4,"x":{"23":1},"y":{"23":2},"group":"G"}.

First check Jacobi and any supplied group witness. For maximal-torus eigenvectors
in the standard coordinates the finite test decides the full question. Else try orbit dimension,
monomial witnesses and low-degree separation. Only the optional --complete
runs an unrestricted Groebner calculation on undecided cases. Its runtime
and memory can be prohibitive. A matching pair of truncated spans alone is
never accepted as proof of equivalence.
"""

from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
import json
from pathlib import Path

import sympy as S
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
import polyvectors as P
import verify_intrinsic_orbit_action as action
import verify_linear_section_restriction as R

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / "certificates" / "intrinsic_orbit_test.json"
FIXED = {4: 23, 5: 19, 6: 99}
RAYS = {
    4: (55, (-2, 0, 2, 1, -1), 4),
    5: (103, (1, 1, -4, 1, 1), 10),
    6: (0, (1, 0, 0, 0, -1), 3),
}


def rational(v):
    if type(v) not in (int, str):
        raise ValueError("use integers or fraction strings")
    q = Fraction(v)
    return S.Rational(q.numerator, q.denominator)


def parse(n, row):
    out = {}
    for key, value in row.items():
        j = int(key)
        if not (0 <= j < len(action.euler_indices(n))) or str(j) != str(key):
            raise ValueError("invalid Euler index")
        a = rational(value)
        if a:
            out[j] = a
    return out


@lru_cache(None)
def gaussian(n, j):
    pairs = action.section_pairs(n)
    columns = [action.PAIRS.index(pairs[h]) for h in action.euler_indices(n)[j]]
    return P.gaussian(R.LINEAR_FORMS[: 6 - n] + [P.plucker[i] for i in columns])


def check_poisson(n, row):
    if not row:
        return True
    q = [{} for _ in P.pairs]
    for j, v in row.items():
        q = P.badd(q, gaussian(n, j), Fraction(int(v.p), int(v.q)))
    return (
        not any(R.restricted_column(P.linearized(q, q), 6 - n).values())
        if n < 6
        else not any(P.linearized(q, q))
    )


@lru_cache(None)
def weights(n):
    """Characters in free diagonal coordinates before removing the center."""
    diag = []
    for (a, b), (c, d) in action.EQUATIONS[: 6 - n]:
        diag.append([int(j in (a, b)) - int(j in (c, d)) for j in range(5)])
    basis = (S.Matrix(diag) if diag else S.zeros(0, 5)).nullspace()
    mats = [action.lie_action(n, S.diag(*row)) for row in basis]
    assert all(M.is_diagonal() for M in mats)
    assert all(a.is_Integer for M in mats for a in M.todok().values())
    return tuple(
        tuple(int(M[j, j]) for M in mats) for j in range(len(action.euler_indices(n)))
    )


def fixed_indices(n):
    return tuple(j for j, w in enumerate(weights(n)) if not any(w))


def diagonal(n, x, y, H):
    """Solve all character equations on the diagonal subgroup over C."""
    if set(x) != set(y):
        return False
    chars = []
    values = []
    for (a, b), (c, d) in action.EQUATIONS[: 6 - n]:
        chars.append(
            [int(j in (a, b)) - int(j in (c, d)) for j in range(5)] + ([0] if H else [])
        )
        values.append(S.S.One)
    pairs = action.section_pairs(n)
    for i in sorted(x):
        line = [-2] * 5
        for (a, b), _ in action.EQUATIONS[: 6 - n]:
            line[a] += 1
            line[b] += 1
        for t in action.euler_indices(n)[i]:
            for j in pairs[t]:
                line[j] += 1
        assert sum(line) == 0
        chars.append(line + ([1] if H else []))
        values.append(S.Rational(y[i]) / S.Rational(x[i]))
    if not chars:
        return True
    A = DomainMatrix.from_Matrix(S.Matrix(chars)).convert_to(S.ZZ)
    D, U, V = smith_normal_decomp(A)
    assert (U * A * V).to_Matrix() == D.to_Matrix()
    r = D.rank()
    for row in U.to_Matrix().tolist()[r:]:
        if S.prod(t**a for t, a in zip(values, row) if a) != 1:
            return False
    return True


def signed_matrix(p, signs):
    g = S.zeros(5)
    for i, j in enumerate(p):
        g[i, j] = signs[i]
    return S.ImmutableMatrix(g)


@lru_cache(None)
def normalizer(n):
    """One representative per permutation; differences are diagonal."""
    forms = action.EQUATIONS[: 6 - n]
    supports = {frozenset(eq) for eq in forms}
    out = []
    for p in permutations(range(5)):
        images = [[(p[i], p[j]) for i, j in eq] for eq in forms]
        if {frozenset(tuple(sorted(z)) for z in eq) for eq in images} != supports:
            continue
        for signs in product((1, -1), repeat=5):

            def value(i, j):
                return signs[i] * signs[j] * (1 if p[i] < p[j] else -1)

            if all(value(*a) == value(*b) for a, b in forms):
                out.append(signed_matrix(p, signs))
                break
        else:
            raise AssertionError("missing representative")
    return tuple(out)


def scale(x, s):
    return {i: s * a for i, a in x.items() if s * a}


def tangent_rank(n, x, H):
    v = S.SparseMatrix(
        len(action.euler_indices(n)), 1, {(j, 0): v for j, v in x.items()}
    )
    cols = [M * v for M in action.lie_actions(n)]
    if H:
        cols.append(v)
    return S.SparseMatrix.hstack(*cols).rank()


def add(row, i, a):
    z = row.get(i, 0) + a
    if z:
        row[i] = z
    else:
        row.pop(i, None)


def power(x, d):
    """Coefficients of (e_const + sum x_j e_j)^d; -1 denotes e_const."""
    out = {(): S.S.One}
    for _ in range(d):
        new = {}
        for mon, v in out.items():
            for j, w in [(-1, 1), *x.items()]:
                add(new, tuple(sorted((*mon, j))), v * w)
        out = new
    return out


def derive(columns, v):
    out = {}
    for mon, a in v.items():
        for i, j in enumerate(mon):
            if j < 0:
                continue
            for k, w in columns[j]:
                add(out, tuple(sorted((*mon[:i], k, *mon[i + 1 :]))), a * w)
    return out


def remainder(pivots, v):
    w = v.copy()
    while w and (m := min(w)) in pivots:
        a = w[m]
        for j, c in pivots[m].items():
            add(w, j, -a * c)
    return w


def span(n, x, H, d):
    """Echelon basis of the full degree d cyclic span, including lower degrees."""
    if d < 1:
        raise ValueError("positive degree required")
    gens = [action._columns(M) for M in action.lie_actions(n)]
    if H:
        gens.append([[(j, 1)] for j in range(len(action.euler_indices(n)))])
    rows = {}
    queue = []

    def insert(u):
        v = remainder(rows, u)
        if v:
            m = min(v)
            w = {i: c / v[m] for i, c in v.items()}
            rows[m] = w
            queue.append(w)

    insert(power(x, d))
    for v in queue:
        for M in gens:
            insert(derive(M, v))
    return rows


def equations(n, x, y, H, g, s=1, u=1):
    """Unexpanded SL5 equations using the quotient splitting of the Pluecker space."""
    c = 6 - n
    base, inv = action._splitting(n)
    block = inv * action._plucker(g, False) * base
    eq = [g.det() - 1, *block[c:, :c]]
    if H:
        eq.append(s * u - 1)
    f = block[:c, :c].det() * (s if H else 1)
    columns = action._columns(block[c:, c:])
    basis = action.euler_indices(n)
    image = {}
    for j, a in x.items():
        for k, b in action._wedge_image(basis[j], columns, a).items():
            add(image, k, b)
    return eq + [f * image.get(k, 0) - y.get(j, 0) for j, k in enumerate(basis)]


def groebner_test(n, x, y, H):
    variables = S.symbols("g0:25")
    s, u = S.symbols("s u")
    eq = equations(n, x, y, H, S.Matrix(5, 5, variables), s, u)
    if H:
        variables += s, u
    gb = S.groebner(eq, *variables, domain=S.QQ, order="grevlex")
    return not gb.contains(S.S.One)


def encode(g):
    return [[str(z) for z in row] for row in g.tolist()]


def compare(data, degree=1, complete=False):
    n = data["n"]
    group = data.get("group", "G")
    if type(n) != int or n not in FIXED or group not in ("G", "H"):
        raise ValueError("expected n=4,5,6 and group G or H")
    H = group == "H"
    x, y = [parse(n, data[key]) for key in ("x", "y")]
    if not all(check_poisson(n, v) for v in (x, y)):
        raise ValueError("Jacobi failure")
    if "g" in data or "s" in data:
        g = (
            S.Matrix([[rational(a) for a in row] for row in data["g"]])
            if "g" in data
            else S.eye(5)
        )
        s = rational(data.get("s", 1))
        if not s or (not H and s != 1) or scale(action.pullback(n, g, x), s) != y:
            raise ValueError("invalid isomorphism witness")
        return dict(answer="yes", reason="witness", g=encode(g), s=str(s))
    if not x or not y:
        return dict(answer="yes" if x == y else "no", reason="zero")
    fixed = set(fixed_indices(n))
    torus = all(set(v) <= fixed for v in (x, y))
    eigen = all(len({weights(n)[i] for i in v}) == 1 for v in (x, y))
    movable = eigen and not set(x) <= fixed
    if not torus and diagonal(n, x, y, H):
        return dict(answer="yes", reason="diagonal characters")
    for g in normalizer(n):
        z = action.pullback(n, g, x)
        i = next(iter(z))
        s = y.get(i, 0) / z[i] if H or movable else S.S.One
        if s and scale(z, s) == y:
            if not H and s != 1:
                assert movable and diagonal(n, z, y, False)
                return dict(
                    answer="yes",
                    reason="normalizer then diagonal",
                    normalizer=encode(g),
                    character_value=str(s),
                )
            return dict(answer="yes", reason="normalizer", g=encode(g), s=str(s))
    if eigen:
        return dict(
            answer="no", reason="all normalizer cosets", count=len(normalizer(n))
        )
    ranks = [tangent_rank(n, v, H) for v in (x, y)]
    if ranks[0] != ranks[1]:
        return dict(answer="no", reason="orbit dimension", dimensions=ranks)
    for d in range(1, degree + 1):
        for v, w, label in [(x, y, "x"), (y, x, "y")]:
            basis = span(n, v, H, d)
            res = remainder(basis, power(w, d))
            if res:
                key = min(res)
                return dict(
                    answer="no",
                    reason="cyclic span",
                    source=label,
                    degree=d,
                    rank=len(basis),
                    pivot=list(key),
                    value=str(res[key]),
                )
        if d >= 2 ** (24 - len(action.lie_basis(n))) * 10 ** len(action.lie_basis(n)):
            return dict(answer="yes", reason="uniform degree reached")
    if complete:
        return dict(
            answer="yes" if groebner_test(n, x, y, H) else "no", reason="Groebner basis"
        )
    return dict(answer="undecided", dimensions=ranks, through_degree=degree)


def compute():
    out = {}
    for n in (4, 5, 6):
        indices = fixed_indices(n)
        j = FIXED[n]
        i, weight, p = RAYS[n]
        assert j in indices and i not in indices
        assert len(indices) == {4: 5, 5: 8, 6: 12}[n]
        fixed = {j: S.S.One}
        ray = {i: S.S.One}
        normal = normalizer(n)
        assert len(normal) == {4: 2, 5: 8, 6: 120}[n]
        assert all(check_poisson(n, {h: S.S.One}) for h in (*indices, i))
        assert all(any(gaussian(n, h)) for h in (*indices, i))
        assert action.pullback(
            n, S.diag(*(S.Integer(2) ** a for a in weight)), ray
        ) == {i: 2**p}
        assert (
            action.lie_action(n, S.diag(*weight))[:, i]
            == S.eye(len(action.euler_indices(n)))[:, i] * p
        )
        # Record every finite action on the full weight-zero space.
        signed = []
        for g in normal:
            images = []
            for h in indices:
                r = action.pullback(n, g, {h: 1})
                assert len(r) == 1
                ((k, v),) = r.items()
                assert k in indices and abs(v) == 1
                images.append(int(v) * (k + 1))
            assert sorted(map(abs, images)) == [h + 1 for h in indices]
            signed.append([encode(g), images])
        trial = dict(n=n, x={j: 1}, y={j: 2})
        G = compare(trial)
        H = compare(dict(trial, group="H"))
        assert G["answer"] == "no" and H["answer"] == "yes"
        assert not diagonal(n, fixed, scale(fixed, 2), False)
        assert diagonal(n, fixed, scale(fixed, 2), True)
        assert diagonal(n, ray, scale(ray, 2), False)
        assert not check_poisson(n, {0: S.S.One, (17 if n == 6 else 12): S.S.One})
        assert compare(dict(n=n, x={i: 1}, y={i: 2}))["reason"] == "diagonal characters"
        line = {i: S.S.One, j: S.S.One}
        assert diagonal(n, line, {i: S.Integer(2), j: S.S.One}, False)
        assert not diagonal(n, line, scale(line, 2), False)
        assert diagonal(n, line, scale(line, 2), True)
        assert compare(dict(trial, group="H", s=2))["answer"] == "yes"
        assert compare(dict(n=n, x={i: 1}, y={}))["answer"] == "no"
        # A degree-one cyclic span contains the origin for a contracting orbit,
        # but inclusion in the other direction fails at every positive degree.
        b = span(n, ray, False, 1)
        assert not remainder(b, power({}, 1))
        assert remainder(span(n, {}, False, 1), power(ray, 1))
        # Verify both SL5 systems at actual group matrices.
        g = normal[-1]
        if g.det() == -1:
            g = -g
        z = action.pullback(n, g, ray)
        assert not any(equations(n, ray, z, False, g))
        assert not any(equations(n, ray, scale(z, 3), True, g, 3, S.Rational(1, 3)))
        assert any(equations(n, ray, scale(z, 3), False, g))
        if n == 6:
            assert groebner_test(n, {}, {}, False)
            assert not groebner_test(n, {}, ray, True)
        # Check the symmetric power implementation on degree two.
        w = {i: S.S.One, j: S.Rational(2, 3)}
        test = power(w, 2)
        assert test[(i, j) if i < j else (j, i)] == S.Rational(4, 3)
        D = action.lie_action(n, S.diag(*weight))
        expected = {m: a * p * m.count(i) for m, a in test.items() if i in m}
        assert derive(action._columns(D), test) == expected
        a, b0, t, dim = {4: (0, 1, 5, 44), 5: (8, 12, 9, 112), 6: (0, 6, 9, 127)}[n]
        pt, other = ({k: S.S.One} for k in (a, b0))
        assert tangent_rank(n, pt, False) == tangent_rank(n, other, False) == t
        cyclic = span(n, pt, False, 1)
        assert len(cyclic) == dim and remainder(cyclic, power(other, 1))
        assert compare(dict(n=n, x={a: 1}, y={b0: 1}))["answer"] == "no"
        out[n] = dict(
            linear_separation=[a, b0, t, dim],
            fixed_indices=indices,
            normalizer=signed,
            G=G,
            H=H,
            contraction=[i, weight, p],
            span_dimension=len(b),
            orbit_dimensions=[
                tangent_rank(n, row, Hflag)
                for row in (fixed, ray)
                for Hflag in (False, True)
            ],
        )
        print(n, len(indices), len(normal), len(b), flush=True)
    return out


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--compare", type=Path)
    mode.add_argument("--write", action="store_true")
    ap.add_argument("--degree", type=int, default=1)
    ap.add_argument("--complete", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    if args.compare:
        if args.degree < 0:
            ap.error("degree must be nonnegative")
        result = compare(
            json.loads(args.compare.read_text()), args.degree, args.complete
        )
        print(json.dumps(result, indent=2))
    else:
        if args.complete or args.degree != 1:
            ap.error("use --compare with --complete or --degree")
        result = json.loads(json.dumps(compute()))
        if args.write:
            CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
        else:
            assert result == json.loads(CERTIFICATE.read_text())
        print(
            "PASS: intrinsic G and H tests, all maximal-torus normalizers, and six example points."
        )
