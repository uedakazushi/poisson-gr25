"""Cyclic limit for Gr(2,N). Exact finite checks for the directed edges,
and the full positive-weight recursion for every admissible forest, 5 <= N <= 8.

All linear systems are rational. No sample Cartan parameter is needed.
For any monoid weight chi = sum b_r chi_r, contraction against s is
sum b_r H_r, independently of the remaining free parameters of s.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import gcd
from pathlib import Path

TARGET = Path(__file__).resolve().parents[1] / 'certificates/sixfold_cyclic_two.json'


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def incidence(x, h):
    n = len(x)
    row = [sum(x[l+2:])-sum(x[:l])-h[l]-h[l+1] for l in range(n-1)]
    row.append(x[-1]-x[0]-h[-1]-h[0])
    assert sum(row) % n == 0
    return [v-sum(row)//n for v in row]


def ray_data(n):
    for i, j in permutations(range(n), 2):
        x, h = [0]*n, [0]*n
        for a, sign in ((i, -1), (j, 1)):
            x[a] += sign
            x[(a+1) % n] -= sign
            h[a] += 1
            h[(a+1) % n] -= 1
        yield ('M', i, j), x, h, ((i+1) % n, (j-1) % n, 2)
    for a in range(n):
        for gap in range(1, n-1):
            b, c = (a+gap) % n, (a+gap+1) % n
            x = [0]*n
            x[a], x[b], x[c] = 2, -1, -1
            h = [-1 if 0 < (j-a) % n < gap else int((j-a) % n > gap+1) for j in range(n)]
            yield ('A', a, b), x, h, (a, (a-1) % n, 1)
        b = (a+1) % n
        for gap in range(2, n-1):
            c, d = (a+gap) % n, (a+gap+1) % n
            x = [0]*n
            x[a], x[b], x[c], x[d] = 1, 1, -1, -1
            h = [-1 if 1 < (j-a) % n < gap else int((j-a) % n > gap+1) for j in range(n)]
            h[a], h[b] = 2, -2
            yield ('D', a, c), x, h, (b, (a-1) % n, 2)
        c, d = (a+2) % n, (a-1) % n
        x, h = [0]*n, [0]*n
        x[a], x[b], x[c], x[d] = 1, 1, -1, -1
        h[a], h[b], h[c], h[d] = 3, -3, -1, 1
        yield ('E', a, c), x, h, (b, d, 4)


def ray_vector(n, tag):
    kind, a, b = tag
    if kind == 'M':
        return {(((a+1) % n, a), (b, (b+1) % n)): 1}
    if kind == 'A':
        return {((a, b), (a, (b+1) % n)): 1}
    c, d = b, (b+1) % n if kind == 'D' else (a-1) % n
    j = (a+1) % n
    return {((a, c), (j, d)): 1,
            ((a, d), (j, c)): -1 if kind == 'D' else Fraction(-1, 2)}


def rays(n):
    data = list(ray_data(n))
    assert len(data) == n*(3*n-5)
    for tag, x, h, (u, v, w) in data:
        assert sum(x) == dot(x, h) == 0
        assert incidence(x, h) == [w*((l == u)-(l == v)) for l in range(n)]
        for (a, c), (b, d) in ray_vector(n, tag):
            assert x == [(l == a)+(l == b)-(l == c)-(l == d) for l in range(n)]
    kept = [r for r in data if r[-1][0] != r[-1][1]]
    assert len(kept) == len({tuple(r[1]) for r in kept}) == 3*n*(n-2)
    return list(zip(*kept))


def common_source():
    out = defaultdict(set)
    for n in range(5, 10):
        tags, x, h, e = rays(n)
        for i, j in combinations([r for r, (u, v, w) in enumerate(e) if u == 0], 2):
            if e[i][1] != e[j][1]:
                out[tags[i][0]+tags[j][0]].add(dot(x[i], h[j])+dot(x[j], h[i]))
    assert all(max(values) < 0 for values in out.values())
    return {name: sorted(values) for name, values in out.items()}


def permutations_of_rays(n, x, h):
    index = {tuple(v): i for i, v in enumerate(x)}
    for eps, a in product((1, -1), range(n)):
        result = []
        for weight, diag in zip(x, h):
            perm = [(a+eps*i) % n for i in range(n)]
            t = index[tuple(weight[i] for i in perm)]
            assert len({h[t][j]-eps*diag[i] for j, i in enumerate(perm)}) == 1
            result.append(t)
        yield result


def primitive(row):
    d = gcd(*row)
    return [v//d for v in row] if d > 1 else row


def append_pivot(pivots, row):
    for pos, old in pivots:
        if row[pos]:
            row = primitive([old[pos]*x-row[pos]*y for x, y in zip(row, old)])
    if not any(row):
        return None
    return pivots+[(next(i for i, x in enumerate(row) if x), row)]


def forests(n, x, h, edges):
    """Pairing-compatible cliques, pruning cycles and dependent rows."""
    neighbors = [set() for _ in x]
    for i, j in combinations(range(len(x)), 2):
        if dot(x[i], h[j])+dot(x[j], h[i]) == 0:
            neighbors[i].add(j)

    def extend(chosen, candidates, components, pivots):
        for i in sorted(candidates):
            u, v, w = edges[i]
            if components[u] == components[v]:
                continue
            new = append_pivot(pivots, x[i])
            if new is None:
                continue
            group = [components[v] if g == components[u] else g for g in components]
            key = chosen+(i,)
            yield key
            yield from extend(key, candidates & neighbors[i], group, new)

    yield from extend((), set(range(len(x))), list(range(n)), [])


@lru_cache(None)
def weights(n):
    # The list of the positive and negative entries, with repetitions.
    pairs = list(combinations_with_replacement(range(n), 2))
    out = [(a, b, u, u) for a, b in permutations(range(n), 2) for u in (0,)]
    out.extend((a, b, c, d) for (a, c), (b, d) in product(pairs, repeat=2)
               if not {a, c} & {b, d} and not (a == c and b == d))
    return out


def monoid_weights(n, rows):
    """Integer Gauss-Jordan elimination in [X|1] for the coordinate test."""
    m = len(rows)
    table = [v + [int(i == j) for j in range(m)] for i, v in enumerate(rows)]
    pivots = []
    for i in range(m):
        p = next(j for j in range(n) if table[i][j])
        a = table[i]
        for l, b in enumerate(table):
            if i != l and b[p]:
                table[l] = primitive([a[p]*y-b[p]*z for y, z in zip(b, a)])
        pivots.append(p)
    scale = 1
    for i, p in enumerate(pivots):
        scale *= abs(table[i][p])
    # The value for coordinate e_j is the pair (residual, coefficients).
    R = [[-scale*int(i == j) for j in range(n)] + [0]*m for i in range(n)]
    for v, p in zip(table, pivots):
        R[p] = [x+scale//v[p]*y for x, y in zip(R[p], v)]
    matches = []
    free_cols = [i for i in range(n) if i not in pivots]
    for a, b, c, d in weights(n):
        A, B, C, D = R[a], R[b], R[c], R[d]
        if any(A[i]+C[i] != B[i]+D[i] for i in free_cols):
            continue
        vals = [A[i]+C[i]-B[i]-D[i] for i in range(n, n+m)]
        if any(y < 0 or y % scale for y in vals):
            continue
        assert c != d, 'root in the positive monoid'
        key = tuple(y//scale for y in vals)
        weight = tuple((j == a)+(j == c)-(j == b)-(j == d) for j in range(n))
        assert weight == tuple(dot(key, v) for v in zip(*rows))
        bases = [((a, b), (c, d))]
        if a != c and b != d:
            bases.append(((a, d), (c, b)))
        matches.append((key, bases))
    assert sum(sum(b) == 1 for b, bases in matches) == m
    return sorted(matches, key=lambda v: sum(v[0]))



def signed(m):
    if len(set(m)) < len(m):
        return (), 0
    return tuple(sorted(m)), (-1)**sum(a > b for a, b in combinations(m, 2))


def increment(d, i, v):
    if v:
        w = d.get(i, 0)+v
        if w:
            d[i] = w
        else:
            del d[i]


def add(d, a, k=1):
    if k:
        for key, v in a.items():
            increment(d, key, v*k)


def wedge3(d, i, j, k, z=1):
    key, sign = signed((i, j, k))
    increment(d, key, z*sign)


@lru_cache(None)
def bracket(x, y):
    out = {}
    for (a, b), i, si in [(x[0], x[1], 1), (x[1], x[0], -1)]:
        for (c, d), j, sj in [(y[0], y[1], 1), (y[1], y[0], -1)]:
            if b == c:
                wedge3(out, (a, d), i, j, si*sj)
            if a == d:
                wedge3(out, (c, b), i, j, -si*sj)
    return out


@lru_cache(None)
def field(n, i, j):
    """Field of E_ij on the big cell with rows 0,1 fixed."""
    out = []
    for a in range(2):
        if j < 2 and j != a:
            continue
        monomial = (2*j+a,) if j >= 2 else ()
        if i >= 2:
            out.append((1, 2*i+a, monomial))
        else:
            for r in range(2, n):
                out.append((-1, 2*r+a, (2*r+i,)+monomial))
    return out


@lru_cache(None)
def project(n, key):
    out = {}
    for (a, i, f), (b, j, g), (c, k, h) in product(*(field(n, *x) for x in key)):
        rows, sign = signed((i, j, k))
        if sign:
            increment(out, (rows, tuple(sorted(f+g+h))), a*b*c*sign)
    return out


def projected(n, v):
    out = {}
    for x, z in v.items():
        add(out, project(n, x), z)
    return out


@lru_cache(None)
def derivative(n, h, x):
    out = {}
    for a, b in combinations(range(n), 2):
        add(out, bracket(((a, b), (b, a)), x))
    for j, value in enumerate(h):
        wedge3(out, (j, j), *x, -value)
    return projected(n, out)


def solve(cols, rhs):
    """Return the unique solution, verifying every polynomial coefficient."""
    coeff = {}
    pivots = []
    for i, column in enumerate(cols):
        q = column.copy()
        vec = {i: 1}
        for j, w, u in pivots:
            c = Fraction(-q.get(j, 0), w[j])
            add(q, w, c)
            add(vec, u, c)
        assert q
        j = next(iter(q))
        pivots.append((j, q, vec))
        c = Fraction(rhs.get(j, 0), q[j])
        add(rhs, q, -c)
        add(coeff, vec, c)
    assert not rhs
    return coeff


def test(n, tags, h, chosen, terms):
    sol = {}
    residual = {}
    for b, bases in terms:
        diag = tuple(dot(b, v) for v in zip(*(h[i] for i in chosen)))
        if sum(b) == 1:
            z = ray_vector(n, tags[chosen[b.index(1)]])
            rhs = {}
            for y, a in z.items():
                add(rhs, derivative(n, diag, y), a)
            assert not rhs
        else:
            rhs = projected(n, residual.pop(b, {}))
            if not rhs:
                continue
            coeff = solve([derivative(n, diag, m) for m in bases], rhs)
            z = {bases[i]: c for i, c in coeff.items()}
        # Distinct nonzero terms each contribute once after dividing [p,p] by 2.
        # All factors for a single nonroot weight commute, as checked below.
        entries = {v for pair in z for v in pair}
        assert not {a for a, c in entries} & {c for a, c in entries}
        for c, r in sol.items():
            exp = tuple(i+j for i, j in zip(c, b))
            target = residual.setdefault(exp, {})
            for u, d in z.items():
                for v, e in r.items():
                    add(target, bracket(u, v), -d*e)
        sol[b] = z
    assert not any(projected(n, f) for f in residual.values())
    return sol


def enumerate_and_check(n):
    tags, x, h, edges = rays(n)
    dihedral = list(permutations_of_rays(n, x, h))
    raw, canonical = Counter(), Counter()
    count, max_degree, max_candidate = 0, 0, 0
    checksum = sha256()
    for key in forests(n, x, h, edges):
        raw[len(key)] += 1
        if any(tuple(sorted(perm[i] for i in key)) < key for perm in dihedral):
            continue
        canonical[len(key)] += 1
        terms = monoid_weights(n, [x[j] for j in key])
        sol = test(n, tags, h, key, terms)
        max_degree = max(max_degree, max(sum(b) for b in sol))
        max_candidate = max(max_candidate, max(sum(b) for b, v in terms))
        count += len(sol)
        rec = [key, [[b, sorted((m, str(v)) for m, v in z.items())]
                     for b, z in sorted(sol.items())]]
        checksum.update(json.dumps(rec, separators=(',', ':')).encode())
    for f in (bracket, field, project, derivative):
        f.cache_clear()
    return dict(N=n, forests=[1]+[raw[i] for i in range(1, n)],
                orbits=[1]+[canonical[i] for i in range(1, n)],
                nonzero_terms=count, max_degree=max_degree,
                max_monoid_degree=max_candidate, solutions_sha256=checksum.hexdigest())


def verify():
    values = common_source()
    checks = [enumerate_and_check(n) for n in range(5, 9)]
    assert checks[0]['orbits'] == [1, 7, 32, 21, 6]
    return dict(common_source=values, forests=checks)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    data = verify()
    if args.write:
        TARGET.write_text(json.dumps(data, indent=2, sort_keys=True)+'\n')
    else:
        assert json.loads(TARGET.read_text()) == data
    print('Verified all directed edge checks and Gr(2,N) forests for N=5,6,7,8.')
