#!/usr/bin/env python3
"""Full Jacobi slice at p0. Exact Koszul lifting and closed torsion tests."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from flint import fmpq_mat

import verify_fourfold_ten_boundary as D

Q = D.Q
CERT = Path(__file__).resolve().parents[1]/'certificates'/'fourfold_closed_torsion.json'
ORDER = tuple(range(5, -1, -1))


def model():
    basis, euler, fields = D.F.model()
    equations = D.L.reduced_rows(D.F.coefficient_equations(basis))
    actions = D.R.euler_actions(basis, euler, fields)
    assert len(equations) == 128
    point = {0: 1, 22: 1, 25: Q(-1, 4), 42: -3}
    a = {25: 1}
    b = {2: -1, 24: Q(-1, 2), 5: Q(1, 4), 17: -3, 41: -6}
    c = {17: Q(1, 2), 41: 1, 45: Q(1, 2)}
    for z in [point, a, c]:
        assert not any(D.pair(equations, z, z))
    for z in [a, b, c]:
        assert not any(D.pair(equations, point, z))

    def mat(vectors):
        return fmpq_mat([[v.get(i, 0) for i in range(56)] for v in vectors]).transpose()

    X = mat([a, b, c, {40: 1}, {41: 1}, {54: 1}])
    E = mat([{i: 1} for i in D.COLS])
    orbit = D.frame(actions, point, [])
    assert fmpq_mat(orbit).rank() == 8
    assert fmpq_mat(orbit+X.transpose().tolist()+E.transpose().tolist()).rank() == 56
    M = fmpq_mat(D.jacobian(equations, point))
    J = M*E
    rows = D.pivots(J.transpose())
    G = (fmpq_mat([J.tolist()[i] for i in rows]).inv()
         * fmpq_mat([[int(i == j) for j in range(128)] for i in rows]))
    assert (G*J).tolist() == [[int(i == j) for i in range(42)] for j in range(42)]
    phi = X-E*G*M*X
    assert M.rank() == 42 and (M*phi).rank() == 0
    return equations, G.tolist(), J.tolist(), phi.tolist(), rows


def combine(terms):
    out = {}
    for coef, vector in terms:
        if coef:
            for i, v in vector.items():
                out[i] = out.get(i, 0)+coef*v
    return {i: v for i, v in out.items() if v}


def sparse(matrix):
    return [[(j, a) for j, a in enumerate(row) if a] for row in matrix]


def apply(matrix, vectors):
    return [combine((a, vectors[j]) for j, a in row) for row in matrix]


def insert(pivots, vector):
    row = vector.copy()
    while row:
        k = min(row)
        if k not in pivots:
            pivots[k] = {m: Q(v)/Q(row[k]) for m, v in row.items()}
            return
        s = row[k]
        for m, c in pivots[k].items():
            v = row.get(m, 0)-s*c
            if v:
                row[m] = v
            else:
                row.pop(m, None)


def monomial(m, i):
    return tuple(sorted(m+(i,)))


def sort_key(m):
    return (len(m),)+tuple(-m.count(i) for i in ORDER)


def jets(equations, G, J, phi):
    """B is a list of monomials, T[i][m] is the normal form of x_i*m."""
    g, jac = sparse(G), sparse(J)
    B = [()]+[(i,) for i in ORDER]
    linear = [{(i,): a for i, a in enumerate(row) if a} for row in phi]
    var = linear.copy()
    T = [{m: ({} if m else {(i,): 1}) for m in B} for i in range(6)]
    hist = [1, 6]
    data = []
    for d in range(2, 12):
        space = sorted({()} | {monomial(m, i) for i in range(6) for m in B}, key=sort_key)
        ids = {m: j for j, m in enumerate(space)}
        maps = [{m: ids[monomial(m, i)] for m in B} for i in range(6)]
        pivots = {}

        def shift(w, i):
            return {maps[i][m]: v for m, v in w.items()}

        # Koszul relations in six copies of the previous quotient.
        # Equal monomials have already been identified in "space".
        for m in reversed(B):
            if len(m) >= d-1:
                continue
            for i, j in combinations(range(6), 2):
                x, y = T[j][m], T[i][m]
                if x == {monomial(m, j): 1} and y == {monomial(m, i): 1}:
                    continue
                insert(pivots, combine([(1, shift(x, i)), (-1, shift(y, j))]))
        free = len(space)-len(pivots)

        @lru_cache(None)
        def times_monomial(k, m):
            if not m:
                return var[k]
            if len(m) == d-1:
                return {}
            return combine((c, T[m[0]][b]) for b, c in times_monomial(k, m[1:]).items())

        @lru_cache(None)
        def lifted_product(u, k):
            if len(var[k]) < len(var[u]):
                u, k = k, u
            return combine((a, shift(times_monomial(k, m[1:]), m[0]))
                           for m, a in var[u].items())

        quadratic = [combine((c, lifted_product(i, j)) for (i, j), c in eq.items())
                     for eq in equations]
        times_monomial.cache_clear()
        lifted_product.cache_clear()
        y = apply(g, quadratic)
        for a, b in zip(quadratic, apply(jac, y)):
            insert(pivots, combine([(1, a), (-1, b)]))

        new = [m for i, m in enumerate(space) if i not in pivots]
        assert new[:len(B)] == B
        hist.append(len(new)-len(B))
        nf = {i: {m: 1} for i, m in enumerate(space) if i not in pivots}
        for i, row in reversed(sorted(pivots.items())):
            nf[i] = combine((-v, nf[j]) for j, v in row.items() if i != j)
        var = linear.copy()
        for i, w in zip(D.COLS, y):
            corr = combine((v, nf[j]) for j, v in w.items())
            var[i] = combine([(1, var[i]), (-1, corr)])
        T = [{m: nf[ids[monomial(m, i)]] if len(m) < d else {} for m in new}
             for i in range(6)]
        B = new
        data.append([d, len(space), free, len(B)])
        print('order, columns, after Koszul, after Jacobi', data[-1], flush=True)
    return B, T, hist, data


def echelon(vectors, ids, track=False):
    """Return an image basis and, if requested, a kernel basis."""
    pivots, relations = {}, []
    for m, w in vectors.items():
        row, label = w.copy(), {m: 1} if track else {}
        while row:
            k = min(row, key=ids.__getitem__)
            if k not in pivots:
                c = Q(1)/Q(row[k])
                pivots[k] = ({n: b*c for n, b in row.items()},
                             {n: b*c for n, b in label.items()})
                break
            c = -row[k]
            target, other = pivots[k]
            row = combine([(1, row), (c, target)])
            if track:
                label = combine([(1, label), (c, other)])
        if not row and label:
            relations.append(label)
    return {k: r for k, (r, _) in pivots.items()}, relations


def diagnostics(B, T):
    ids = {m: i for i, m in enumerate(B)}
    X = {m: combine([(1, T[0][m]), (1, T[2][m])]) for m in B}

    def mul(w, table):
        return combine((c, table[m]) for m, c in w.items())

    def cut(w, d):
        return {m: c for m, c in w.items() if len(m) <= d}

    def kernel(n, t, graded=False, track=False):
        # lambda^t from R/m^n to R/m^(n+t), or just its top homogeneous part.
        assert n+t <= 12
        rows = {m: {m: 1} for m in B if len(m) < n and (not graded or len(m) == n-1)}
        for i in range(t):
            rows = {m: cut(mul(w, X), n+t-1) for m, w in rows.items()}
        image, rel = echelon(rows, ids, track)
        return len(rows)-len(image), rel

    graded = [kernel(n, t, True)[0] for n, t in [(10, 1), (9, 1), (8, 2)]]
    kernels = [kernel(9, 1)[0]]+[kernel(7, t)[0] for t in range(2, 6)]
    assert graded == [0, 4, 5] and kernels == [11, 8, 12, 13, 13]
    k, lifts = kernel(8, 4, track=True)
    assert k == len(lifts) == 18
    H, _ = echelon(dict(enumerate(lifts)), ids)
    orders = [sum(len(m) == i for m in H) for i in range(8)]
    assert orders == [0, 0, 0, 0, 1, 5, 7, 5]
    powers = []
    for i in range(4):
        H, _ = echelon({(m, j): cut(mul(w, tab), 8)
                        for m, w in H.items() for j, tab in enumerate(T)}, ids)
        powers.append(len(H))
    assert powers == [14, 7, 1, 0]

    # Simultaneous multiplication by the six variables in degree <= 9.
    target = {(m, j): i+j*len(B) for i, m in enumerate(B) for j in range(6)}
    rows = {m: {(n, j): v for j, tab in enumerate(T) for n, v in tab[m].items()
                if len(n) <= 9} for m in B if len(m) <= 8}
    socle = len(rows)-len(echelon(rows, target)[0])
    assert socle == 9

    # (d,e,f,ab,ac,b^2,bc)^6 modulo m^9.
    gens = [(3,), (4,), (5,), (0, 1), (0, 2), (1, 1), (1, 2)]
    tests = {tuple(sorted(sum(g, ()))) for g in combinations_with_replacement(gens, 6)}
    tests = {m for m in tests if len(m) <= 8}
    for m in tests:
        w = {(): 1}
        for i in m:
            w = cut(mul(w, T[i]), 8)
        assert not w
    return {'graded_kernel_dimensions': graded, 'truncated_kernel_dimensions': kernels,
            'annihilator_lengths': [kernels[0]]+[9+k for k in kernels[1:]],
            'closed_torsion_induced_grades': orders+[4],
            'closed_torsion_m_powers': [22]+powers, 'socle_length': socle,
            'nil_tests': len(tests), 'nil_index': 6}


def compute():
    equations, G, J, phi, rows = model()
    B, T, hist, data = jets(equations, G, J, phi)
    assert hist == [1, 6, 17, 32, 45, 63, 71, 75, 78, 78, 82, 86]
    return {'version': '0.64', 'date': '2026-12-12', 'projection_rows': rows,
            'koszul_jacobi': data, 'hilbert': hist, **diagnostics(B, T)}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    data = compute()
    if args.write:
        CERT.write_text(json.dumps(data, indent=2)+'\n')
        print('WROTE', CERT)
    else:
        assert data == json.loads(CERT.read_text())
        print('PASS p0 full slice, closed torsion 22 and nil index 6')
