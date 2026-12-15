#!/usr/bin/env python3
"""Exact Heisenberg deformation, cusp and trace calculations for Gr(2,5)."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path
from random import Random
import json

from flint import fmpq_poly, fmpz_mat, fmpz_poly
import sympy as S

import polyvectors as P
import verify_heisenberg_families as H
import verify_sixfold_heisenberg_orbits as O
import verify_sixfold_mixed_projection as M
from verify_genus4_component import coefficients

DEST = Path(__file__).resolve().parents[1] / 'certificates' / 'sixfold_heisenberg_regular.json'
T, W = S.symbols('t w')
X = -(W-2)*(W-4)**2
Y = 4*(W-6)


def linear(curve, basis):
    cols = [M.brackets([w], basis) for w in curve]
    keys = sorted(set().union(*(c for m in cols for c in m)))
    return [fmpz_mat([[c.get(k, 0) for c in row] for k in keys]) for row in cols]


def minor(ms, seed):
    rng = Random(seed)

    def binary(a, b):
        return fmpz_mat(a, b, [rng.randrange(2) for _ in range(a*b)])

    left, right = binary(36, ms[0].nrows()), binary(40, 36)
    cols = [left * a * right for a in ms]
    # Newton interpolation at all integers up to the rigorous degree bound.
    f, g = fmpq_poly([]), fmpq_poly([1])
    for x in range(36*(len(cols)-1)+1):
        u = cols[-1]
        for v in reversed(cols[:-1]):
            u = u*x + v
        f += g*((u.det() - f(x))/g(x))
        g *= fmpq_poly([-x, 1])
    return f


def bring_matrix(h, basis):
    """Multiply rows and columns by powers of t to descend the rank test to w."""
    ms, p = linear(h, basis), coefficients()
    w = fmpz_poly([0, 1])
    x, y = -(w-2)*(w-4)**2, 4*(w-6)
    nr = ms[0].nrows()
    rows = [[] for i in range(nr)]
    edges = [{} for i in range(40)]
    for i, a in enumerate(ms):
        assert len({q % 5 for q, u in p[i]}) == 1
        d = next(iter(p[i]))[0] % 5
        for q in range(nr):
            for j in range(40):
                if a[q, j]:
                    rows[q].append((j, d, i, a[q, j]))
    for row in rows:
        j, d, _, _ = row[0]
        for k, e, _, _ in row:
            edges[j][k] = (d-e) % 5
            edges[k][j] = (e-d) % 5
    c = {}

    def walk(j, d):
        if j in c:
            assert c[j] == d
            return
        c[j] = d
        for k, u in edges[j].items():
            walk(k, (d+u) % 5)

    for j in range(40):
        if j not in c:
            walk(j, 0)
    out = [fmpz_mat(nr, 40) for i in range(7)]
    for q, row in enumerate(rows):
        j, d, _, _ = row[0]
        a = (d + c[j]) % 5
        for j, d, i, z in row:
            for (k, l), b in p[i].items():
                n, s = divmod(k+c[j]-a, 5)
                assert s == 0 and 0 <= n <= 2
                f = x**n * y**(2-n) * w**l * b * z
                for e, value in enumerate(f):
                    out[e][q, j] += value
    return out, [c[j] for j in range(40)]


def rank_test(ms, bring=False):
    minors = [minor(ms, seed) for seed in (0, 1)]
    h = minors[0].gcd(minors[1])
    x = fmpq_poly([0, 1])
    assert h == ((x-2)**16 * (x-4)**12 * (x-6)**24 if bring else x**4)
    return dict(rows=ms[0].nrows(), degree_bound=36*(len(ms)-1),
                degrees=[d.degree() for d in minors], gcd=str(h),
                hashes=[sha256(','.join(map(str, list(d))).encode()).hexdigest()
                        for d in minors])


def det_at_fixed_point(basis, cs):
    def entry(i, j):
        if i == j:
            return S.S(0)
        return S.factor(sum(k*P.entry(p, i, j).get(P.Z, 0)
                            for k, p in zip(cs, basis)))
    return S.factor(S.Matrix(6, 6, entry).det())


def monomial_data(tag, cs):
    """Parametrize by t on quintics, by t at P2, by (w-4)/t^2 at P4."""
    if tag not in ('P2', 'P4'):
        return cs, T**5, 0
    if tag == 'P2':
        return [c/T**2 for c in cs], X/Y, 2
    r = -(W-2)/(4*(W-6))
    return [(c/T**2).subs(T, r*T**2) for c in cs], (W-4)/r**2, 4


def principal_coefficients(tag, cs, lengths):
    """Divide by u^|m| and certify regularity in w (or t^5)."""
    cs, value, w0 = monomial_data(tag, cs)
    answer = []
    for a, length in zip(cs, lengths):
        terms = defaultdict(int)
        top, low = S.cancel(a/T**length).as_numer_denom()
        for z in S.Add.make_args(S.expand(top)):
            coeff,m = S.factor(z/low).as_independent(T, as_Add=False)
            terms[m] += coeff
        f = 0
        for m, coeff in terms.items():
            if not coeff:
                continue
            j = int(m.as_powers_dict()[T])
            assert m == T**j and j % 5 == 0 and not coeff.has(T)
            f += coeff*value**(j//5)
        z = S.cancel(f).subs({W: w0, T: 0})
        assert z.is_Rational
        answer.append(z)
    return answer


def weight(a, b, c, d):
    return tuple((a, c).count(i) - (b, d).count(i) for i in range(5))


def weight_basis():
    blocks = defaultdict(list)
    for (i, j), q in zip(P.gpairs, P.B):
        blocks[weight(*P.labels[i], *P.labels[j])].append(q)
    for a, u in list(blocks.items()):
        blocks[a] = [u[i] for i in M.independent(u)]
    assert sum(map(len, blocks.values())) == 252
    return blocks


def character_data(ch, lifts):
    a = S.Matrix([ch[-i:]+ch[:-i] for i in range(5)])
    for k in range(1, 5):
        for inds in combinations(range(5), k):
            ds = [int(a.extract(inds, cols).det()) for cols in combinations(range(4), k)]
            assert gcd(*ds) == (5 if k == 4 else 1)
    ms = []
    for lift in lifts:
        b = weight(*lift[0][:4])
        raw = list(S.linsolve((a.T[:, :4], S.Matrix(b))))[0] + (S.S(0),)
        m = [int(i-min(raw)) for i in raw]
        assert list(a.T*S.Matrix(m)) == list(b)
        ms.append(m)
    return ms


def traces(cs):
    a, b, c, d = cs
    m = S.Matrix(5, 5, lambda i, j: [0, a, b, -b, -a][(j-i) % 5])
    return [int(S.trace(m**n)+10*(c**n+d**n)) for n in (2, 4, 6)]


def cusp(tag, cs, data, h, lifts, blocks):
    ch_idx = {'Psi+': 4, 'Psi-': 2, 'P2': 6, 'P4': 2,
              '10 Gamma': 6, '10 R Gamma': 6}[tag]
    ch = weight(*lifts[ch_idx][0][:4])
    ms = character_data(ch, lifts)
    lengths = [sum(m) for m in ms]
    principal = principal_coefficients(tag, cs, lengths)
    y = [{} for _ in P.pairs]
    q = [{} for _ in P.pairs]
    for u, lift, length, c in zip(h, lifts, lengths, principal):
        if length == 0:
            y = P.badd(y, u, int(c))
        if length == 1:
            for a, b, d, e, v in lift:
                if weight(a, b, d, e) == ch:
                    q = P.badd(q, P.wedge(P.vf(a, b), P.vf(d, e)), int(c)*v)
    coords = data[tag]['coordinates']
    assert [c for c, n in zip(principal, lengths) if n == 0] == coords
    assert all(c.is_integer for c, n in zip(principal, lengths) if n <= 1)
    assert any(q) and not any(P.linearized(y, q))
    tangent = []
    for a, u in sorted(blocks.items()):
        if a != min(a[j:]+a[:j] for j in range(5)):
            continue
        rank = P.rank_columns(M.brackets([y], u))
        expect = (7 if not any(a) else int(sum(map(abs, a)) == 2) +
                  int(a == min(ch[j:]+ch[:j] for j in range(5))))
        assert len(u)-rank == expect
        tangent.append([list(a), len(u), rank])
    cartan = [P.B[P.gpairs.index((i, j))] for i, j in combinations(range(20, 24), 2)]
    cols = M.brackets([y], blocks[ch])
    rank = P.rank_columns(cols)
    inc = P.rank_columns(cols + M.brackets([q], cartan))-rank
    assert inc == 3
    return dict(character=list(ch), exponents=ms,
                coefficients_at_cusp=list(map(str, principal)),
                derivative_blocks=tangent, mixed_rank_increment=inc,
                traces=traces(coords))


def compute():
    labels, lifts, h, _ = H.invariant_basis()
    curves = {'Psi+': H.pure_family(h, 1)[0], 'Psi-': H.pure_family(h, -1)[0],
              '10 Gamma': [O.scale(a, 10) for a in H.gaussian_curve()]}
    curves['10 R Gamma'] = [H.reflection(q) for q in curves['10 Gamma']]
    data = O.compute()['cusps']
    aug = M.cyclic(1)[1] + M.cyclic(-1)[1]
    blocks = weight_basis()
    tests, fixed, cusps = {}, {}, {}
    for tag, curve in curves.items():
        tests[tag] = rank_test(linear(curve, aug))
        point = det_at_fixed_point(curve, [T**i for i in range(6)])
        assert point == (0 if tag == '10 Gamma' else 10**6*T**20)
        fixed[tag] = str(point)
        # Express the entire curve in the twelve invariant coordinates over Q.
        a, rank = M.coefficient_matrix([P.sparse_column(p) for p in h+curve]).rref()
        assert rank == 12
        cs = [sum(S.Rational(str(a[i, 12+j]))*T**j for j in range(6)) for i in range(12)]
        cusps[tag] = cusp(tag, cs, data, h, lifts, blocks)
        assert cusps[tag]['traces'] == [0, 5320, -205200]
    ms, shifts = bring_matrix(h, aug)
    tests['Bring'] = rank_test(ms, True)
    tests['Bring']['column_shifts'] = shifts
    cs = [sum(T**i * W**j * c for (i, j), c in p.items()) for p in coefficients()]
    point = det_at_fixed_point(h, cs)
    expected = (4000000*T**12*(W-2)**2*(4*T**5 + W**2-4*W)**2 *
                (8*T**5 + W**2 - 6*W+8)**2)
    assert S.expand(point-expected) == 0
    fixed['Bring'] = str(point)
    for tag in ('P2', 'P4'):
        cusps[tag] = cusp(tag, cs, data, h, lifts, blocks)
    assert cusps['P2']['traces'][:2] == [-6400, 16721920]
    assert cusps['P4']['traces'][:2] == [3200, 6430720]
    return dict(invariant_basis=labels, rank_tests=tests,
                fixed_point_determinants=fixed, cusps=cusps, prime=65521)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    result = compute()
    if parser.parse_args().write:
        DEST.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    assert json.loads(DEST.read_text()) == result
    print('Heisenberg regularity, cusp charts and determinants verified.')
