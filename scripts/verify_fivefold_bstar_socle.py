#!/usr/bin/env python3
"""Check the depth test at b_* using only the absolute nine-jet table.

The lifting to the full socle is proved in the companion manuscript.
"""

import json
import verify_fivefold_bstar_cone as C


def compute():
    _, _, b, rows = C.absolute()
    cert = json.loads(C.CERTIFICATE.read_text())
    assert json.loads(json.dumps(rows)) == cert["minimal_residual_jacobi_rows"]
    assert b.steps == cert["absolute_steps"]
    # All coefficients are exact rationals.
    X = C.X
    deg = C.deg
    basis = [m for m in b.basis if deg(m) < 8]
    multiplication = C.B.L.Span()
    for m in basis:
        row = {
            (i, k): a
            for i, v in enumerate(X)
            for k, a in b.table[m + v].items()
            if deg(k) < 9
        }
        assert all(C.wt(k) - C.W[i] == C.wt(m) for i, k in row)
        multiplication.add(row, m)
    kernel = multiplication.relations
    assert len(kernel) == len(basis) - len(multiplication)
    weights = []
    for r in kernel:
        assert len({C.wt(m) for m in r}) == 1
        weights.append(C.wt(next(iter(r))))
    # In the associated graded ring, degree eight maps to degree nine.
    # First take multiples of l, then add multiples of k.
    span = C.B.L.Span()
    i = 0
    ranks = []
    for coeff in [[1, 1, 0, 1, 0, 0, 1, 0, 1], [2, 3, 0, 5, 0, 0, 1, 0, 7]]:
        for m in b.basis:
            if deg(m) != 8:
                continue
            row = {}
            for j, v in enumerate(X):
                C.add(row, b.table[m + v], coeff[j])
            assert all(deg(t) == 9 for t in row)
            span.add(row, i)
            i += 1
        ranks.append(len(span))
    assert ranks == [127, 140]
    return len(basis), len(multiplication), sorted(weights)


if __name__ == "__main__":
    assert __debug__
    data = compute()
    assert data == (451, 448, [1, 4, 4])
    print("PASS: bstar transverse socle, dimension three, weights 1, 4, 4")
