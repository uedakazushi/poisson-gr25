#!/usr/bin/env python3
"""Two non-principal affine Lie algebra families on Gr(2,5), over Q."""

from itertools import combinations_with_replacement
import sympy as S
from verify_sixfold_plane_rigid import P, rank


def combine(pairs):
    coefficients, columns = zip(*pairs)
    return [P.linear_combination(coefficients, row) for row in zip(*columns)]


def point(a, t):
    d = list(range(0, -a, -1)) + [t-i for i in range(5-a)]
    H = combine([(d[i], P.vf(i, i)) for i in range(5)])
    N = combine([(1, P.vf(i, i+1)) for i in range(4) if i+1 != a])
    return P.wedge(H, N)


def normal(t):
    def term(label):
        i, j, k, l = map(int, label)
        return P.wedge(P.vectors[P.labels.index((i, j))],
                       P.vectors[P.labels.index((k, l))])

    def vector(rows):
        return combine([(c, term(label)) for c, labels in rows for label in labels.split()])

    return [vector([(2, "2431 0330 0220 1430"), (1, "0110 1221 1342 0341"),
                    (-2, "2332")]),
            vector([(2*t+1, "1122 0011"), (4*t+2, "0022"),
                    (6*t+3, "2134 1034"), (5, "0110 0121 1221"), (-5, "1012"),
                    (3*t+4, "0143 1243")])]


def verify(a):
    q = point(a, 9)
    col = P.sparse_column
    bracket = P.linearized
    assert not any(bracket(q, q))
    extras = normal(9) if a == 3 else []
    if a == 3:
        for t in range(3):
            assert all(not any(bracket(point(a, t), w)) for w in normal(t))
    J = [col(bracket(q, w)) for w in P.B]
    G = [col(P.lie_derivative(X, q)) for X in P.vectors]
    B = G + [col(point(a, 10))]
    ob = [col(bracket(w, z)) for w, z in combinations_with_replacement(extras, 2)]
    stats = (rank(G), rank(B), rank(B+list(map(col, extras))), rank(J), rank(J+ob))
    assert stats == ((22, 23, 23, 229, 229) if a == 4 else (22, 23, 25, 227, 230))
    print((a, 5-a), stats)


def larger_partitions():
    U = S.Matrix([[1, 2], [3, 7], [11, 17], [23, 37], [47, 67]])
    for parts in [(3, 1, 1), (2, 2, 1), (2, 1, 1, 1)]:
        H = S.diag(*[9*i-j for i, a in enumerate(parts) for j in range(a)])
        N = S.diag(*[S.Matrix.jordan_block(a, eigenvalue=0) for a in parts])
        A, B = [S.diag(*[int(i == b) for i, a in enumerate(parts) for j in range(a)])
                for b in (0, 1)]
        assert H*N-N*H == N
        cols = [(M*U).reshape(10, 1) for M in [H, N, A, B]]
        cols.extend((U*S.eye(4)[:, i].reshape(2, 2)).reshape(10, 1) for i in range(4))
        assert S.Matrix.hstack(*cols).rank() == 8
        print(parts, "rank four")


if __name__ == "__main__":
    verify(4)
    verify(3)
    larger_partitions()
