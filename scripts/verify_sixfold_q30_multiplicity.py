#!/usr/bin/env python3
"""Multiplicity at q30 by a 3-section of the full transversal germ.

Generate relations up to degree 8 for a quotient of the power series
ring in five variables. A subset of Jacobi consequences suffices.
"""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
import os
import json

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import flint
import verify_sixfold_q30_completion as C

FILE = (
    Path(__file__).resolve().parents[1]
    / "certificates"
    / "sixfold_q30_multiplicity.json"
)
P = 101
N = 230
EXTRA = 64


def red(w):
    return int(w.numerator) * pow(int(w.denominator), -1, P) % P


def matrix(M):
    return flint.nmod_mat(M.astype(np.int32).tolist(), P)


def arr(M):
    return np.asarray(M.tolist(), np.int32).astype(np.float64)


def dot(x, y):
    assert x.shape[-1] == y.shape[0] <= N**2
    assert x.dtype == y.dtype == np.float64
    assert np.abs(x).max(initial=0) < P and np.abs(y).max(initial=0) < P
    # Every partial sum has absolute value <= 52900 * 100^2 < 2^53.
    return (x @ y) % P


def jacobian():
    base, basis, proj, normals, _ = C.setup()
    V = [basis[i] for i in proj.selected] + normals
    assert len(V) == N
    for q in [base] + V:
        for w in q.column().values():
            red(w)
    # Keep the 222 independent image rows. Group the other chart
    # monomials by a deterministic map to 64 rows.
    rows = {k: i for i, k in enumerate(proj.rows)}
    assert len(rows) == 222

    def idx(k):
        if k not in rows:
            rows[k] = 222 + (int(sha256(str(k).encode()).hexdigest(), 16) % EXTRA)
        return rows[k]

    A = np.zeros((222 + EXTRA, N), np.float64)
    for i, X in enumerate(V):
        for k, w in base.bracket(X).items():
            A[idx(k), i] += red(w)
    A %= P
    assert not A[:, 222:].any()
    assert matrix(A[:222, :222]).rank() == 222
    J = np.zeros((222 + EXTRA, N, N), np.float64)
    for i, j in combinations_with_replacement(range(N), 2):
        for k, w in V[i].bracket(V[j]).items():
            J[idx(k), i, j] += red(w)
        J[:, j, i] = J[:, i, j]
    return A, J.reshape(len(A), N * N) % P, len(rows)


def jets(A, J, depth=8):
    inverse = arr(matrix(A[:222, :222]).inv())
    # Impose u1=u2=u4=0, keeping (x0,u3,x5,x6,x7).
    table = np.zeros((8, 5), dtype=np.float64)
    table[:5, 0] = [1, 2, 3, 4, 5]
    table[3, 1] = 1
    table[5:, 2:] = np.eye(3)
    assert matrix(table).rank() == 5
    words = [list(combinations_with_replacement(range(5), d)) for d in range(depth + 1)]
    lifts = [None, np.vstack([np.zeros((222, 5)), table])]
    parts = [np.zeros((EXTRA, 6), np.float64)]
    for d in range(2, depth + 1):
        index = {w: i for i, w in enumerate(words[d])}
        splits = [[] for _ in index]
        for i in range(1, d):
            for j, x in enumerate(words[i]):
                for k, y in enumerate(words[d - i]):
                    splits[index[tuple(sorted(x + y))]].append((i, j, d - i, k))
        # Coefficient of each monomial in L(x) tensor L(x).
        tensor = np.empty((len(index), N * N), np.float64)
        for l, terms in enumerate(splits):
            x = np.stack([lifts[i][:, j] for i, j, _, _ in terms])
            y = np.stack([lifts[i][:, j] for _, _, i, j in terms])
            tensor[l] = dot(x.T, y).reshape(-1)
        rhs = (51 * dot(J, tensor.T)) % P
        U = (-dot(inverse, rhs[:222])) % P
        rhs = (rhs + dot(A[:, :222], U)) % P
        assert not rhs[:222].any()
        parts.append(rhs[222:])
        lifts.append(np.vstack([U, np.zeros((8, len(index)))]))
        print("jet", d, len(index), flush=True)
    return table, words, np.hstack(parts)


def digest(M):
    return sha256(M.astype(np.uint8).tobytes()).hexdigest()


def stages(words, F):
    hilbert = [1, 5]
    ranks = []
    basis = np.empty((0, 6), np.float64)
    old = words[0] + words[1]
    for d in range(2, 9):
        new = old + words[d]
        index = {w: i for i, w in enumerate(new)}
        assert len(new) == comb(d + 5, 5)
        rows = np.zeros((len(F) + 5 * len(basis), len(new)), dtype=np.float64)
        rows[: len(F)] = F[:, : len(new)]
        for j in range(5):
            ids = [index[tuple(sorted(w + (j,)))] for w in old]
            rows[len(F) + j * len(basis) : len(F) + (j + 1) * len(basis), ids] = basis
        R, r = matrix(rows).rref()
        basis = arr(R)[:r].copy()
        hilbert.append(len(new) - r - sum(hilbert))
        ranks.append([r, digest(basis)])
        print("degree", d, "rank", r, "Hilbert", hilbert[-1], flush=True)
        old = new
    # gr^8 modulo the initial form of u3. Only linear combinations
    # with zero terms in all lower degrees may be used.
    initials = basis[
        np.argmax(basis != 0, axis=1) >= len(old) - len(words[8]), -len(words[8]) :
    ]
    ids = [j for j, m in enumerate(words[8]) if 1 not in m]
    pure = initials[:, ids]
    assert pure.shape == (487, 165) and matrix(pure).rank() == 165
    pivots = np.argmax(initials != 0, axis=1)
    free = [i for i in range(495) if i not in pivots]
    reduction = np.eye(495, dtype=np.float64)[:, free]
    reduction[pivots] = -initials[:, free] % P
    assert not dot(initials, reduction).any()
    images = [
        matrix(
            reduction[[j for j, m in enumerate(words[8]) if m.count(1) >= 8 - d]]
        ).rank()
        for d in range(8)
    ]
    assert images == [1, 4, 5, 6, 7, 8, 8, 8] and sum(images) == 47
    return hilbert, ranks, digest(pure), images


def compute():
    A, J, n = jacobian()
    assert n == 5656 and J.shape == (286, 52900)
    T, words, F = jets(A, J)
    assert F.shape == (64, 1287)
    hilbert, ranks, pure, images = stages(words, F)
    assert hilbert == [1, 5, 13, 17, 20, 16, 12, 10, 8]
    assert [v[0] for v in ranks] == [2, 20, 70, 180, 378, 698, 1185]
    return dict(
        prime=P,
        source_directions=N,
        chart_rows=n,
        selected_rows=len(A),
        image_rank=222,
        linear_sha256=digest(A),
        quadratic_sha256=digest(J),
        normal_matrix=T.astype(int).tolist(),
        projected_jet_sha256=digest(F),
        image_ranks_to_degree_eight=images,
        degree_eight_mod_s=dict(sha256=pure, rank=165, rows=487),
        ranks_and_rref_sha256=ranks,
        hilbert_for_selected_relations=hilbert,
    )


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write-certificate", action="store_true")
    args = parser.parse_args()
    data = compute()
    if args.write_certificate:
        FILE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(FILE.read_text()) == data
    print("PASS: q30 three-section, degree-eight upper bound 8")
