"""Exact action kernel and Lie homology maps for the first axis of Gr(2,5)."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from pathlib import Path
import sympy as S

from polyvectors import add, badd, entry, linearized, mul, sparse_column, triples, vf, wedge

DEST = Path(__file__).resolve().parents[1] / "certificates/sixfold_axis_one.json"
E = list(product(range(4), repeat=2))
E2 = list(combinations(E, 2))
E3 = list(combinations(E, 3))


def matrix(columns, column, rows=()):
    keys = {k: i for i, k in enumerate(rows)}
    values = {}
    for j, c in enumerate(columns):
        for k, x in column(c).items():
            if x:
                values[keys.setdefault(k, len(keys)), j] = x
    return S.SparseMatrix(len(keys), len(columns), values)


def action(t):
    f, g, h = (vf(*x) for x in t)
    d = wedge(g, h)
    return sparse_column([
        add(add(mul(f[i], entry(d, j, k)), mul(f[j], entry(d, k, i))), mul(f[k], entry(d, i, j)))
        for i, j, k in triples])


def bracket(p):
    (i, j), (k, l) = p
    out = defaultdict(int)
    if j == k:
        out[i, l] += 1
    if i == l:
        out[k, j] -= 1
    return out


def lie_maps(t):
    d, z = defaultdict(int), defaultdict(int)
    for j in range(3):
        x, y, w = t[j:] + t[:j]
        if x[0] == x[1]:
            z[tuple(sorted((y, w)))] += 1 if y < w else -1
        for p, c in bracket((x, y)).items():
            if p != w:
                d[tuple(sorted((p, w)))] += c if p < w else -c
    return d, z


def evaluation(t):
    (a, b), (c, d) = t
    if a == c:
        return {}
    return {tuple(sorted((a, c)) + sorted((b, d))): 1 if a < c else -1}


def quartic(ids):
    # Coefficients of u^4 -> wedge^3(u tensor u^perp), after fixing a volume.
    d = defaultdict(int)
    for i, j, k, l in set(permutations(ids)):
        a, b, c = sorted(set(range(4)) - {l})
        seq = [(i, a), (j, b), (k, c)]
        sign = (-1)**(l + sum(z > y for z, y in combinations(seq, 2)))
        d[tuple(sorted(seq))] += sign
    return d


def extension(x):
    u, t = x
    d = defaultdict(int)
    for q, c in quartic(t).items():
        if u not in q:
            d[tuple(sorted((u,) + q))] += c * (-1)**sum(z < u for z in q)
    return d


def jacobi_columns(T):
    """The linear map r -> [r,T] for a given trivector T."""
    columns = {}
    for X in E:
        out = defaultdict(int)
        for q, c in T.items():
            for i, x in enumerate(q):
                for y, b in bracket((X, x)).items():
                    a = q[:i] + (y,) + q[i+1:]
                    if len(set(a)) == 3:
                        out[tuple(sorted(a))] += b*c*(-1)**sum(u > v for u, v in combinations(a, 2))
        columns[X] = out

    def make(p):
        out = defaultdict(int)
        for x, y in [p, p[::-1]]:
            for q, c in columns[y].items():
                if x not in q:
                    out[tuple(sorted((x,) + q))] += c*(-1)**sum(z < x for z in q)*(1 if x < y else -1)
        return out

    return make


def pencil():
    T = {}
    for i in range(4):
        u = quartic((i,)*4)
        assert set(u).isdisjoint(T)
        T.update(u)
    f, g = jacobi_columns(T), jacobi_columns(quartic((0, 1, 2, 3)))
    N = matrix(list(product([0, 1], E2)), lambda p: (f, g)[p[0]](p[1]))
    A, B = N[:, :120], N[:, 120:]
    ranks = [X.to_DM().rank() for X in [A, B, N, A.col_join(B)]]
    assert ranks == [117, 114, 231, 120]
    for row in A.to_DM().nullspace().to_Matrix().tolist():
        for i, c in enumerate(row):
            (a, b), (d, e) = E2[i]
            assert not c or sorted((a, d)) == sorted((b, e))
    return ranks



def compute():
    A = matrix(E3, action)
    K = S.SparseMatrix(A.to_DM().nullspace().to_Matrix().T)
    assert K.shape == (560, 96) and (A*K).is_zero_matrix
    d = matrix(E3, lambda t: lie_maps(t)[0], E2)
    z = matrix(E3, lambda t: lie_maps(t)[1], E2)
    b = matrix(E2, bracket, E)
    G = matrix(E, lambda x: {x[::-1]: 1}, E)
    H = matrix(E2, lambda p: {tuple(sorted([x[::-1] for x in p])):
                               1 if p[0][::-1] < p[1][::-1] else -1}, E2)
    L = matrix(E, lambda y: {tuple(sorted((x, y))): 1 if x < y else -1
                             for x in E if x[0] == x[1] and x != y}, E2)
    delta = H*b.T*G
    assert (b*delta*b + 4*b).is_zero_matrix
    assert ((4*d - 8*z - 2*delta*b*z + L*b*z)*K).is_zero_matrix
    C = (4*S.eye(120) + delta*b)*z*K
    assert (matrix(E2, evaluation)*C).is_zero_matrix
    assert (z*K).to_DM().rank() == 60 and C.to_DM().rank() == 45
    Q = list(combinations_with_replacement(range(4), 4))
    U = matrix(Q, quartic, E3)
    assert (A*U).is_zero_matrix and (z*U).is_zero_matrix and U.to_DM().rank() == 35
    W = matrix(list(product(E, Q)), extension)
    assert W.cols == 560 and W.to_DM().rank() == 371
    P = wedge(vf(0, 0), vf(0, 0))
    for j, (x, y) in enumerate(E2):
        if delta[j, 1]:
            P = badd(P, wedge(vf(*x), vf(*y)), int(delta[j, 1]))
    test = sparse_column(linearized(P, P))
    key = (3, (2, 0, 0, 0, 1, 0))
    assert test[key] == 2
    return dict(pencil_ranks=pencil(), action_size=list(A.shape), kernel=96, contraction=60, primitive=45,
                boundary_identity=True, vanishing_evaluation=True, quartic=35,
                wedge_size=list(W.shape), wedge_rank=371, root_test=[*key, test[key]])


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(compute(), indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text() == result
    print("Verified the action kernel and boundary identities for axis 1.")
