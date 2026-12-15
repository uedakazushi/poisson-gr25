#!/usr/bin/env python3
"""Polynomial Poisson curves transverse to five 14-dimensional H-orbits.

All calculations use the full Schouten bracket over Q. A relation in
the kernel gives a transverse tangent and two image lifts close the
bracket table. Verify all powers of the resulting cubic or shorter curve.
"""

from argparse import ArgumentParser
import json

import flint

from verify_fivefold_omega8_samples import E, F, L, P, Q, V, lie, sample

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_transverse.json")
# Jacobi rank, dependent Euler column giving X, bracket coefficient, curve degree.
CASES = {
    "Z3": (109, 105, F(0), 1),
    "Z9": (110, 105, F(64, 15), 3),
    "P1": (110, 108, F(0), 2),
    "P6": (111, 106, F(8, 17), 3),
    "E5": (111, 106, F(0), 2),
}


def bracket(x, y):
    return P.sparse_column(P.linearized(x, y))


def lift(D, target):
    remainder, row = D.solve(target)
    assert not remainder
    return row


def encode(row):
    return [[i, str(v)] for i, v in sorted(row.items()) if v]


def minor(columns):
    """A nonzero minor on the infinitesimal action plus curve derivative."""
    span = L.Span()
    for j, col in enumerate(columns):
        span.add(col, j)
    rows = list(span.pivots)
    assert len(rows) == 15 and span.selected[-1] == len(columns) - 1
    determinant = flint.fmpq_mat(
        [[columns[j].get(key, 0) for j in span.selected] for key in rows]
    ).det()
    assert determinant
    return dict(
        rows=[[i, list(m)] for i, m in rows],
        columns=span.selected,
        determinant=str(determinant),
    )


def verify(label):
    rank, index, c, degree = CASES[label]
    pi = sample(label)
    assert not bracket(pi, pi)
    orbit = [P.sparse_column(P.lie_derivative(field, pi)) for field in lie]
    orbit.append(P.sparse_column(pi))
    assert L.rank(orbit) == 14

    D = L.Span()
    dependent = []
    for j, tensor in enumerate(E):
        if not D.add(bracket(pi, tensor), j)[0]:
            dependent.append(j)
    assert len(D) == rank
    for j, x in zip(dependent, D.relations, strict=True):
        X = V.combine(x, E)
        if L.rank(orbit + [P.sparse_column(X)]) == 15:
            break
    else:
        raise AssertionError("No transverse kernel element")
    assert j == index and x[j] == 1 and not bracket(pi, X)
    y = lift(D, bracket(X, X))
    Y = V.combine(y, E)
    z = lift(D, bracket(X, Y))
    Z = V.combine(z, E)

    assert bracket(X, X) == bracket(pi, Y)
    assert bracket(X, Y) == bracket(pi, Z)
    expected = {}
    L.accumulate(expected, bracket(pi, Z), c)
    assert bracket(X, Z) == expected
    assert not bracket(Y, Y) and not bracket(Y, Z) and not bracket(Z, Z)

    # Coefficients of (1+c*t)(pi+t*X-t^2*Y/2)+t^3*Z/2.
    curve = [
        pi,
        P.badd(X, pi, c),
        V.combine({0: c, 1: F(-1, 2)}, [X, Y]),
        V.combine({0: F(1, 2), 1: -c / 2}, [Z, Y]),
    ]
    assert max(i for i, b in enumerate(curve) if P.sparse_column(b)) == degree
    jacobi = [{} for _ in range(7)]
    for i, b in enumerate(curve):
        for j in range(i + 1):
            L.accumulate(jacobi[i + j], bracket(b, curve[j]), 1 if i == j else 2)
    assert not any(jacobi)

    return dict(
        jacobi_rank=rank,
        orbit_rank=14,
        dependent_column=index,
        X=encode(x),
        Y=encode(y),
        Z=encode(z),
        c=str(c),
        degree=degree,
        bracket_terms_by_degree=[len(row) for row in jacobi],
        transverse_minor=minor(orbit + [P.sparse_column(curve[1])]),
    )


def compute():
    return {label: verify(label) for label in CASES}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: polynomial curves transverse to five 14-dimensional H-orbits")
