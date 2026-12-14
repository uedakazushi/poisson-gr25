#!/usr/bin/env python3
"""Upper bounds on the lengths of M/(s^k), k=3,...,6, at q30."""

from argparse import ArgumentParser
from math import comb
import json
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
import verify_sixfold_q30_multiplicity as Q

FILE = Q.FILE.with_name("sixfold_q30_power_six.json")


def next_quotient(F, old, new, projection):
    """Pass from S/(I+m^d) to S/(I+m^(d+1)) retaining all filtered terms."""
    n, r = projection.shape
    assert n == len(old)
    # 1 and x_i times the old quotient basis span S/(m I+m^(d+1)).
    # All choices of the first factor of a monomial must agree.
    index = {w: i for i, w in enumerate(new)}
    N = 1 + 5 * r
    lifts = np.zeros((len(new), N), np.float64)
    lifts[0, 0] = 1
    seen = np.zeros(len(new), bool)
    relations = []
    for i in range(5):
        ids = np.array([index[tuple(sorted(w + (i,)))] for w in old])
        cols = slice(1 + i * r, 1 + (i + 1) * r)
        known = seen[ids]
        rows = -lifts[ids[known]]
        rows[:, cols] += projection[known]
        relations.append(rows % Q.P)
        lifts[ids[~known], cols] = projection[~known]
        seen[ids] = True
    assert seen.sum() == len(new) - 1
    # Add the constant multiples of the projected Jacobi equations.
    relations.append(Q.dot(F[:, : len(new)], lifts))
    rows = np.vstack(relations)
    assert len(rows) == 5 * n - len(new) + 1 + len(F)
    R, rank = Q.matrix(rows).rref()
    piv = Q.arr(R)[:rank]
    p = np.argmax(piv != 0, axis=1)
    free = sorted(set(range(N)) - set(p))
    Y = np.eye(N, dtype=np.float64)[:, free]
    Y[p] = (-piv[:, free]) % Q.P
    assert not Q.dot(rows, Y).any()
    Z = Q.dot(lifts, Y)
    assert Q.matrix(Z).rank() == len(free)
    return Z, dict(symbols=N, relation_rank=rank, reduction_sha256=Q.digest(Z))


def powers(words, F):
    old = words[0] + words[1]
    Z = np.eye(6, dtype=np.float64)
    steps = []
    for d in range(2, 11):
        new = old + words[d]
        assert len(new) == comb(d + 5, 5)
        Z, record = next_quotient(F, old, new, Z)
        # Quotient by the span of all monomials divisible by s^k.
        record["degree"] = d
        record["uncut_length"] = Z.shape[1]
        lengths = []
        for k in range(3, 7):
            cols = [j for j, w in enumerate(new) if w.count(1) >= k]
            lengths.append(Z.shape[1] - (Q.matrix(Z[cols]).rank() if cols else 0))
        record["lengths"] = lengths
        print(d, Z.shape[1], lengths, flush=True)
        steps.append(record)
        old = new
    assert steps[-1]["lengths"] == steps[-2]["lengths"] == [62, 75, 85, 93]
    return steps


def compute():
    A, J, n = Q.jacobian()
    previous = json.loads(Q.FILE.read_text())
    assert n == previous["chart_rows"]
    assert (
        Q.digest(A) == previous["linear_sha256"]
        and Q.digest(J) == previous["quadratic_sha256"]
    )
    table, words, F = Q.jets(A, J, 10)
    assert table.astype(int).tolist() == previous["normal_matrix"]
    assert Q.digest(F[:, :1287]) == previous["projected_jet_sha256"]
    return dict(
        prime=Q.P, orders=[3, 4, 5, 6], jet_sha256=Q.digest(F), stages=powers(words, F)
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
    print("PASS: length bounds through the sixth power at q30")
