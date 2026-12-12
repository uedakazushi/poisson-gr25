#!/usr/bin/env python3
"""Intrinsic generic Poisson ranks for every point of the 29 weight blocks.

Run verify_intrinsic_weight_lines.py first for the Jacobi decomposition.
Here the prime numbers are one-based in the order printed in the paper.
For each prime we compare the entire Pfaffian coefficient ideal, not only
its radical. Further checks certify the indicated root degenerations from
weight-zero planes. Run with --write to refresh the certificate.
"""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

import sympy as S
import verify_intrinsic_weight_lines as W
from verify_intrinsic_weight_lines import A, P, R, T, U, a, b, c, d, e, f

CERTIFICATE = Path(__file__).resolve().parents[1] / "certificates/intrinsic_weight_ranks.json"
FREE = {4: [0, 1, 4, 5], 5: [0, 1, 2, 4, 5], 6: list(range(6))}


def times(x, *ys):
    return [S.expand(x*y) for y in ys]


# Additional generators on the individual reduced Jacobi components.
RANK_TWO = {
    (4, 2, 1): [a*b],
    (4, 5, 5): [e*(4*a+e)],
    (4, 17, 1): [b*c],
    (4, 19, 1): [d*(b-2*d)],
    (4, 44, 1): [a*b],
    (5, 1, 1): [a*b],
    (5, 3, 1): times(a, c, d),
    (5, 10, 2): times(d, c+d, d-e),
    (5, 10, 3): times(d-e, e, f),
    (5, 10, 4): times(b+e-2*f, e, f),
    (5, 14, 1): times(2*b+d, d, e),
    (5, 14, 2): times(2*a-d, d, e),
    (5, 14, 3): times(c+d+e, c, e),
    (5, 18, 1): [a*b],
    (5, 18, 2): times(b, b, c),
    (6, 7, 1): [a*b],
    (6, 10, 1): times(a-d+e-f, d, e, f),
    (6, 10, 2): times(b+d-e+f, d, e, f),
    (6, 10, 3): times(c+d-e+f, d, e, f),
}

# (source plane, successive root generators by zero-based Lie index).
PATHS = {
    (4, 5, 5): (1, 5),
    (4, 17, 1): (0, 3), (4, 17, 2): (1, 3),
    (4, 19, 1): (2, 1), (4, 19, 2): (0, 1),
    (4, 44, 1): (0, 0, 3),
    (5, 1, 1): (0, 3, 11),
    (5, 3, 1): (1, 8), (5, 3, 2): (0, 8),
    (5, 10, 3): (3, 11), (5, 10, 4): (6, 11), (5, 10, 5): (4, 11),
    (5, 14, 1): (4, 4), (5, 14, 2): (1, 4),
    (5, 14, 3): (0, 4), (5, 14, 4): (2, 4),
    (6, 0, 1): (0, 14, 20, 4), (6, 6, 1): (0, 14, 20, 22),
    (6, 7, 1): (0, 14, 20),
    (6, 10, 1): (2, 19), (6, 10, 2): (0, 19),
    (6, 10, 3): (1, 19), (6, 10, 4): (4, 19),
}

EXCEPTIONS = {
    (4, 2, 1): "C10,4",
    (4, 5, 6): "C7,Lie",
    (5, 10, 2): "C15,ab and C15,rho",
    (5, 18, 1): "C18,z",
    (5, 18, 2): "C18,z",
}


def pfaffians(n, J):
    free = FREE[n]
    mat = {}
    for i, j in combinations(free, 2):
        entry = {}
        for coef, k in zip(U, J):
            expr = P.entry(T.gaussian(n, k), i, j)
            if n < 6:
                expr = R.substitute(expr, 6-n)
            entry = P.add(entry, expr, coef)
        mat[i, j] = entry

    def pf(I):
        if len(I) == 2:
            return mat[I]
        q = {}
        for j in range(1, len(I)):
            q = P.add(q, P.mul(mat[I[0], I[j]], pf(I[1:j]+I[j+1:])), (-1)**(j+1))
        return q

    def coeff(k):
        polys = {S.expand(g) for I in combinations(free, k) for g in pf(I).values()}
        return sorted(polys - {S.S.Zero}, key=str)

    assert not coeff(6)
    return coeff(4)


def simple_weights(n):
    basis = [x for x in A.lie_basis(n) if x.is_diagonal()]
    assert len(basis) == n-2
    weights = [tuple(h[i,i]+h[j,j] for h in basis) for i,j in A.section_pairs(n)]
    assert len(set(weights)) == len(weights)
    return [list(map(str, row)) for row in weights]


@lru_cache(None)
def planes(n):
    # The common Cartan subspace is the radical of the polarized Jacobi
    # equations on the weight-zero space. In n=6 we use a fixed Euler line
    # modulo this radical. The 12 resulting planes are distinct.
    I = T.fixed_indices(n)
    rows = {}
    for i, j in combinations(range(len(I)), 2):
        q = P.linearized(T.gaussian(n, I[i]), T.gaussian(n, I[j]))
        col = R.restricted_column(q, 6-n) if n < 6 else P.sparse_column(q)
        for h, x in col.items():
            rows.setdefault((h,i), {})[j] = x
            rows.setdefault((h,j), {})[i] = x
    M = S.Matrix([[row.get(j, 0) for j in range(len(I))] for row in rows.values()])
    C = S.Matrix.hstack(*M.nullspace())
    assert C.cols == {4: 1, 5: 3, 6: 6}[n]
    if n == 4:
        rays = S.Matrix([[0,0,1,0,0], [0,1,0,2,1], [0,0,0,1,0],
                         [0,1,0,0,0], [0,0,0,0,1]]).T
    elif n == 5:
        rays = S.Matrix([[0,0,1,0,0], [1,0,0,0,0], [0,1,0,0,0],
                         [-1,0,2,1,0], [0,0,0,1,0], [-1,1,2,1,2],
                         [-1,0,0,1,2], [0,0,0,0,1]]).T.col_join(S.zeros(3,8))
    else:
        rays = S.eye(12)
    result = [C.row_join(rays[:,r]) for r in range(rays.cols)]
    assert len({tuple(B.T.rref()[0]) for B in result}) == len(result)
    for B in result:
        assert B.rank() == B.cols
        assert T.check_poisson(n, {j: x for j, x in zip(I, B[:,-1]) if x})
    return result


def transport(key, J, prime):
    n, _, _ = key
    ix, *path = PATHS[key]
    I = T.fixed_indices(n)
    B = S.eye(len(A.euler_indices(n)))[:,list(I)] * planes(n)[ix]
    steps = []
    for r in path:
        X = A.lie_basis(n)[r]
        assert X**5 == S.zeros(5)
        D = A.lie_actions(n)[r]
        V = D*B
        M = D*V
        assert not any(M)
        image = V
        B = S.Matrix.hstack(*image.columnspace())
        assert not any(D*B)
        steps.append(dict(
            X=[[i,j,int(v)] for (i,j),v in sorted(X.todok().items())],
            second_derivative_rank=M.rank(), image_rank=B.cols,
        ))
    assert all(i in J for i,j in B.todok())
    assert B.cols == len(J)-len(prime)
    if prime:
        assert all(S.total_degree(q) == 1 for q in prime)
        assert not any(S.Matrix(prime).jacobian(U[:len(J)])*B[J,:])
    return dict(source=ix, steps=steps)


def verify_block(n, block):
    J = block["basis"]
    j = J[0]
    primes = W.PRIMES.get((n,j), [()])
    assert [list(map(str, row)) for row in primes] == block["primes"]
    if (n,j) == (4,5):   # Move the two planes behind the four axes, as printed.
        primes = [primes[i] for i in (0,1,4,5,2,3)]
    coeff = pfaffians(n, J)
    variables = U[:len(J)]
    result = []
    for i, prime in enumerate(primes, 1):
        key = n, j, i
        extra = RANK_TWO.get(key, [])
        L = list(W.gb([*prime, *coeff], variables))
        assert L == list(W.gb([*prime, *extra], variables)), (key, L, extra)
        assert (L != list(W.gb(prime, variables))) == bool(extra)
        row = dict(prime=list(map(str, prime)), rank_two_extra=list(map(str, extra)),
                   rank_two_GB=list(map(str, L)), generic_rank=4 if extra else 2)
        if key in PATHS:
            row["degeneration"] = transport(key, J, prime)
        elif key in EXCEPTIONS:
            row["separate_argument"] = EXCEPTIONS[key]
        else:
            # Every remaining component is a single coordinate line.
            assert len(prime) == len(J)-1 and set(prime) <= set(variables)
            row["separate_argument"] = "decomposable"
        result.append(row)
    return dict(basis=J, pf4_coefficients=list(map(str, coeff)), pf6_zero=True,
                components=result)


def record(n, blocks):
    rows = [verify_block(n, block) for block in blocks]
    rank_four = [row["basis"][0] for row in rows
                 if any(x["generic_rank"] == 4 for x in row["components"])]
    assert rank_four == {4: [2,5,17,19,44], 5: [1,3,10,14,18], 6: [7,10]}[n]
    return dict(section_weights=simple_weights(n), zero_weight_indices=T.fixed_indices(n),
                rank_four_blocks=rank_four, blocks=rows)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    original = json.loads(W.CERTIFICATE.read_text())
    doc = {n: record(n, original[str(n)]["weight_lines"]) for n in (4, 5, 6)}
    data = json.loads(json.dumps(doc))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: 29 intrinsic weight blocks, 12 with rank four, no rank six.")
