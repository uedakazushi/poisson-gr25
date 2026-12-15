"""All deformations with nonzero standard limit in Gr(2,5), over Q.

Regenerate the 50 pairs from the nonroot calculation. Enumerate the
simultaneous loci and give independent polynomial coordinates on every
positive support, including those with dependent characters.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import sympy as S

import polyvectors as P
from verify_bd_components import add_torus, affine_solve

from itertools import combinations_with_replacement
from verify_sixfold_cyclic_forests import W, mirror, negate, incidence, dot, chart, bracket, solve

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'certificates/sixfold_torus_nonroot.json'
OLD = ROOT / 'certificates/sixfold_cyclic_forests.json'
TARGET = ROOT / 'certificates/sixfold_cyclic_all.json'
PAIRS = list(combinations(range(4), 2))
DIHEDRAL = list(product([1, -1], range(5)))


def resonances():
    rays = []
    for case in json.loads(SOURCE.read_text())['cases'].values():
        for row in case['reps']:
            perm = list(map(int, row['order']+'4'))
            w = {'A': [2, -1, -1, 0, 0], 'B': [-2, 1, 1, 0, 0],
                 'D': [1, 1, -1, -1, 0]}[row['key'][0]]
            diag = [F(0)]*5
            for (i, j), y in zip(PAIRS, row['cartan']):
                c = F(S.sympify(y, locals=dict(d=0, e=0, f=0)))
                diag[j] += c*(w[i]-w[4])
                diag[i] -= c*(w[j]-w[4])
            diag[4] = -sum(diag)
            x = tuple(w[j] for j in perm)
            h = tuple(diag[j] for j in perm)
            for eps, shift in DIHEDRAL:
                rec = mirror((row['key'], x, h, incidence(x, h)), eps, shift)
                assert incidence(*rec[1:3]) == rec[3]
                if rec not in rays:
                    rays.append(rec)
    assert len(rays) == 50
    assert len({min(x+h, negate(x+h)) for _, x, h, _ in rays}) == 50
    return sorted(rays)


def compatible(v, w):
    _, x, h, g = v
    _, y, k, f = w
    return dot(x, k)+dot(h, y) == 0 and x != y and x != negate(y)


def candidates(rays):
    bigger = [{j for j in range(i+1, len(rays)) if compatible(v, rays[j])}
              for i, v in enumerate(rays)]

    def search(choices):
        yield ()
        for i in sorted(choices):
            for rest in search(choices & bigger[i]):
                yield (i,)+rest

    moves = [[rays.index(mirror(r, *g)) for r in rays] for g in DIHEDRAL]
    groups = Counter()
    for c in search(set(range(len(rays)))):
        groups[min(tuple(sorted(p[i] for i in c)) for p in moves)] += 1
    good = {}
    for c, count in groups.items():
        if c:
            x, h = [S.Matrix([rays[i][j] for i in c]) for j in (1, 2)]
            if x.rank() != x.row_join(h).rank():
                continue

        good[c] = count
    return good, moves


def cartan(rays, c):
    rows = []
    for i in c:
        _, x, h, _ = rays[i]
        for k in range(4):
            rows.append([int(k == b)*(x[a]-x[4])-int(k == a)*(x[b]-x[4])
                         for a, b in PAIRS] + [h[k]])
    sols = affine_solve(rows, 6)
    d = S.Matrix([rays[i][1] for i in c]).rank()
    assert len(sols) == 1+(4-d)*(3-d)//2
    u = S.symbols('u:6')
    a, b, z, v, w, f = [p[0]+sum(t*h for t, h in zip(u, p[1:])) for p in zip(*sols)]
    q = S.expand(1+a+3*b+z+3*v+3*w+f-5*(a*f-b*w+z*v))
    return sols[0], sols[1:], q == 0, d


def heights(x):
    # Every entry of a short positive vector in im X is 1 or 2.
    relations = x.T.nullspace()
    for t in product([1, 2], repeat=x.rows):
        if all(dot(t, r) == 0 for r in relations):
            return t
    assert x.shape == (5, 5) and len(relations) == 1
    assert all(sum(a) == 0 for a in zip(*x.tolist()))
    return None


def polynomial(rays, c, s, hom, ht):
    base = add_torus(P.standard(), s)
    X = [rays[i][1] for i in c]
    if X:
        # Bound the height of every root before clearing denominators.
        h = next(iter(S.linsolve((S.Matrix(X), S.Matrix(ht)))))
        h = [u.subs({v: 0 for v in u.free_symbols}) for u in h]
        assert max(h)-min(h) <= 6
        for n in range(2, 7):
            for a in combinations_with_replacement(X, n):
                assert sum(abs(sum(t)) for t in zip(*a)) != 2
    # Heights <=2, so only sums of two can be decompositions of generators.
    for a, b in combinations_with_replacement(X, 2):
        assert tuple(i+j for i, j in zip(a, b)) not in X
    terms, records = {}, []

    def extend(z, rhs):
        w = tuple(dot(z, col) for col in zip(*X))
        ind = W.get(w, [])
        assert 0 < len(ind) <= 2
        sols = solve([bracket(base, P.B[i]) for i in ind], rhs)
        assert len(sols) == 1+int(sum(z) == 1)
        rec = {i: v for i, v in zip(ind, sols[-1]) if v}
        assert rec
        terms[z] = chart(rec)
        records.append([list(z), [[i, str(v)] for i, v in rec.items()]])

    for j in range(len(c)):
        extend(tuple(int(i == j) for i in range(len(c))), {})
    n = 1
    while n < 2*max(map(sum, terms), default=0):
        n += 1
        assert n <= 12
        rhs = {}
        for a, b in combinations_with_replacement(terms, 2):
            if sum(a)+sum(b) != n:
                continue
            z = tuple(i+j for i, j in zip(a, b))
            row = rhs.setdefault(z, Counter())
            for k, v in bracket(terms[a], terms[b]).items():
                row[k] -= F(v, 2 if a == b else 1)
        for z, row in sorted(rhs.items()):
            if any(row.values()):
                extend(z, row)
    assert not bracket(base, base)
    for h in hom:
        torus = add_torus([{} for _ in P.pairs], h)
        assert not bracket(base, torus)
        assert all(not bracket(t, torus) for t in terms.values())
    return records


def compute():
    rays = resonances()
    sets, moves = candidates(rays)
    old = json.loads(OLD.read_text())
    old_sets = {tuple(rec['indices']) for rec in old['classes']}
    table = [[key, list(w), list(map(str, h)), list(map(str, edge))]
             for key, w, h, edge in rays]
    assert table[:45] == old['rays']
    assert Counter(map(len, sets)) == dict(enumerate([1, 8, 50, 56, 23, 10, 1]))
    classes = []
    for c in sorted(sets, key=lambda c: (len(c), c)):
        s, hom, zero, rank = cartan(rays, c)
        assert zero == (c not in old_sets)
        ht = heights(S.Matrix([rays[i][1] for i in c]))
        maximal = not any(len(e) > len(c) and set(c) <= {p[i] for i in e}
                          for p in moves for e in sets)
        r = dict(indices=list(c), orbit_size=sets[c], forced_zero=zero, cycle=ht is None,
                 rank=rank, maximal=maximal, cartan=list(map(str, s)),
                 homogeneous=[list(map(str, v)) for v in hom])
        if ht is not None:
            r['heights'] = list(ht)
            r['corrections_including_rays'] = polynomial(rays, c, s, hom, ht)
        else:
            assert maximal and sets[c] == 1 and rank == 4
            assert len({p[c[0]] for p in moves[:5]}) == 5
            assert all(dot(range(5), rays[i][1]) % 5 == 0 for i in c)
        assert rank == len(c) or rank >= 3
        assert rank >= min(len(c), 3)
        classes.append(r)
    assert sum(r['cycle'] for r in classes) == 6
    assert sum(r['forced_zero'] for r in classes) == 77
    inp = [Path(__file__).resolve(), SOURCE, OLD, ROOT/'scripts/polyvectors.py',
           ROOT/'scripts/verify_bd_components.py', ROOT/'scripts/verify_sixfold_cyclic_forests.py']
    return {'source_sha256': {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest()
                              for p in inp}, 'rays': table, 'classes': classes}


if __name__ == '__main__':
    ap = ArgumentParser()
    ap.add_argument('--write', action='store_true')
    result = compute()
    if ap.parse_args().write:
        TARGET.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    assert result == json.loads(TARGET.read_text())
    print('Verified 50 resonances, 143 polynomial families and six cycles.')
