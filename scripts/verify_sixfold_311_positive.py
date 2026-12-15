#!/usr/bin/env python3
"""Maximum-dimensional (3,1,1)-fixed components over the pure Cartan line.

The triple block has indices 0,1,2. The permutation i -> i+2 mod 5
identifies the chart of the two singletons with the chart of polyvectors.
"""
import sympy as s
import polyvectors as P
import verify_sixfold_torus_nonroot as N
from itertools import combinations_with_replacement as cwr, combinations
from itertools import permutations, product
from verify_sixfold_t2_pair import combo
import subprocess

def vf(i, j):
    f = P.vf((i + 2) % 5, (j + 2) % 5)
    if i != j:
        return f
    return [P.add(a, b, -1) for a, b in zip(f, P.vf(1, 1))]

def wedge(i, j, k, l):
    return P.wedge(vf(i, j), vf(k, l))

def root(i, j):
    return [(i, j, k, k) for k in range(4)] + [(i, k, k, j) for k in range(4) if k not in (i, j)]

def t(i, j, k):
    return [(i, j, i, k)]

def b(i, j, k):
    return [(i, k, j, k)]
A = root(0, 1) + root(1, 2) + root(0, 2) + t(0, 1, 2) + b(0, 1, 2)
C = t(1, 0, 2)
D = b(0, 2, 1)
x = s.symbols('x0:21')

def fmt(L):
    return ','.join((str(z).replace('**', '^') for z in L))

def equations(labels):
    f = [wedge(*ij) for ij in labels]
    assert P.rank_columns([P.sparse_column(p) for p in f]) == len(f)
    pairs = list(cwr(range(len(f)), 2))
    m = N.matrix([N.br(f[i], f[j]) for i, j in pairs])
    r, piv = m.rref()
    return list(r[:len(piv), :] * s.Matrix([(1 if i == j else 2) * x[i] * x[j] for i, j in pairs]))

def top(t):
    X = list(x)
    for i in range(6):
        X[i] = 0
    if t == 0:
        X[16] = -(x[7] - x[8] + x[11]) * (x[10] - x[11])
    else:
        X[11] = 0
    X[20] = 1
    X[6] = x[8] - x[10]
    X[13] = X[14] - X[16]
    X[17] = X[11] * (X[7] - X[8] + X[11])
    X[12] = 2 * X[13] - X[14] + X[16] - X[10] * (X[7] - X[8] + X[10])
    X[18] = -(X[6] - X[7] + X[10]) * (X[13] - X[14]) + (X[7] - X[8] + X[10]) * X[16]
    return list(map(s.expand, X))

def tr(Q):
    return [Q[j] for j in [8, 7, 6, 9]] + [-Q[10], -Q[11]] + [Q[j] for j in [2, 1, 0, 3]] + [-Q[4], -Q[5]] + [Q[j] for j in [14, 13, 12, 15]] + [-Q[16], -Q[17], -Q[19], -Q[18], -Q[20]]

def ground():
    neg = [(j, i, l, k) for i, j, k, l in A]
    return tor + roots + [wedge(*a) for a in A + C + D + neg]

def sample(q):
    return [int(s.sympify(f).xreplace({x[i]: z for i, z in enumerate([3, 5, 7, 23, 11, 13, 11, 7, 3, 5, 11, 13, 17, 23, 5, 7, 17, 23, 11, 19, 17])})) for f in q]

def basis(n):
    return [wedge(*a) for a in A + [C, D][n]]

def eqs(n, t):
    X = top(t)
    if n:
        X = tr(X)
    return X

def tau():
    return combo([1, 1, 1], [tor[i] for i in [2, 4, 5]])
tor = [wedge(i, i, j, j) for i, j in combinations(range(4), 2)]
roots = [wedge(i, j, j, i) for i, j in combinations(range(4), 2)]

def choices(a, b, c, d, e, f):
    A, B, C, D, E, F = ['x' + str(i) for i in (a, b, c, d, e, f)]
    for u, v in product([0, 1], repeat=2):
        yield [A + '-' + B + '-1', E + '+' + str(u), F + '+' + str(v)]
    X = [A, C, D]
    for m in range(3):
        yield ([A + '-' + B, E, F] + X[:m] + [X[m] + '-1'])

def checks():
    for i, p in enumerate(choices(0, 1, 2, 3, 4, 5)):
        for j, q in enumerate(choices(7, 8, 6, 9, 10, 11)):
            yield f"""K=std(J+ideal(x20,{','.join(p + q)}));"DIM {i} {j} "+string(dim(K));"""

def sing(code):
    out = subprocess.run(['Singular', '-q'], input=code + '\n"END";quit;\n', text=True, capture_output=True, check=True)
    assert not out.stderr, out.stderr
    v = [r for r in out.stdout.splitlines() if r and (not r.startswith('//'))]
    assert v[-1] == 'END' and (not any(('?' in r for r in v))), v[:5]
    return v[:-1]

def degree(F):
    result = sing(f'ring r=0,({fmt(x)}),dp;\n ideal K=std(ideal({fmt(F)}));dim(K);mult(K);')
    return list(map(int, result))

def run():
    assert P.rank_columns([P.sparse_column(q) for q in ground()]) == 54
    info = []
    for n in range(2):
        J = equations(A + [C, D][n])
        print('equations', n, len(J), flush=True)
        assert all((not N.br(g, tau()) for g in ground()))
        if n == 0:
            assert all((s.expand(2 * x[g] * (x[g] + x[a] - x[b])) in [f.subs(x[20],0) for f in J] for a, b, d in [(0, 1, 4), (7, 8, 10)] for g in (d, d + 1)))
            out = sing(f'ring r=0,({fmt(x)}),dp;\n ideal J={fmt(J)};\n ideal K;\n ' + '\n'.join(checks()))
            dims = [int(v.split()[-1]) for v in out]
            assert sorted(dims) == [-1] * 43 + [3] + [4] * 4 + [5]
        block = x[6 * n:6 * (n + 1)]
        assert all((2 * z * x[20] in J for z in block))
        data = degree(J + list(block))
        print('degree', data, flush=True)
        assert data == [9, 9]
        for j in range(2):
            X = eqs(n, j)
            assert all((not s.expand(f.xreplace(dict(zip(x, X)))) for f in J))
            if n == 0:
                assert degree([x[i] - f for i, f in enumerate(X[:-1]) if f != x[i]]) == [9, 6 - 3 * j]
            U = sample(X)
            B = basis(n)
            p = P.badd(combo(U, B), tau(), 31)
            obs = [P.sparse_column(P.lie_derivative(vf(i, k), p)) for i, k in permutations(range(3), 2)]
            L = sorted(set().union(*(z.free_symbols for z in X)), key=str)
            base = [P.sparse_column(combo(sample([z.diff(y) for z in X]), B)) for y in L] + [P.sparse_column(p), P.sparse_column(tau())]
            assert len(L) == 8
            assert P.rank_columns(obs + base) == 12
            assert P.rank_columns([P.sparse_column(P.lie_derivative(u, p)) for u in P.vectors]) == 20
            rad = [[(0, 2), (1, 2)], [(0, 1), (0, 2)]][n]
            for i, k in rad:
                deriv = [P.sparse_column(P.lie_derivative(vf(i, k), q)) for q in B]
                assert not any((s.expand(sum((z.get(m, 0) * v for z, v in zip(deriv, X)))) for m in set().union(*deriv)))
            has_pf = bool(P.bivector_pfaffian(p))
            assert has_pf == (n * j == 0)
            if not has_pf:
                assert any((P.add(P.add(P.mul(P.entry(p, i, a), P.entry(p, b, c)), P.mul(P.entry(p, i, b), P.entry(p, a, c)), -1), P.mul(P.entry(p, i, c), P.entry(p, a, b))) for i, a, b, c in combinations(range(6), 4)))
                sy = P.badd(combo(X, B), tau(), s.Symbol('z'))
                assert not any((s.expand(f) for f in P.bivector_pfaffian(sy).values()))
            info.append(dict(n=n, j=j, sample=U, positive_dimension=9, degree=6 - 3 * j, orbit=20, invariant_dimension=12, rank_six_sample=has_pf, radical=rad))
    return dict(mixed=dims, models=info)
if __name__ == '__main__':
    from pathlib import Path
    import json
    from argparse import ArgumentParser
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--certificate', type=Path, default=Path(__file__).resolve().parents[1] / 'certificates' / 'sixfold_311_positive.json')
    assert __debug__
    args = parser.parse_args()
    data = json.dumps(run(), indent=2) + '\n'
    if args.write:
        args.certificate.write_text(data)
    assert data == args.certificate.read_text()
    print('PASS', args.certificate)
