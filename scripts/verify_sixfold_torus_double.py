#!/usr/bin/env python3
"""The triangular 25-fold: a global tangent section and a quadratic obstruction."""
from argparse import ArgumentParser
import json
from pathlib import Path

import polyvectors as P
from verify_components import minor_certificate, PRIME
from verify_sixfold_torus_nonroot import basis, root, tor


def combine(columns, coefficients):
    assert len(columns) == len(coefficients)
    ans = [{} for _ in range(15)]
    for w, c in zip(columns, coefficients):
        ans = P.badd(ans, w, c)
    return ans


def normal(t):
    w = t*t - 1
    return combine(root+tor[:3], [t*t+4*t+1, w, -w, w, -w, -w, (t-1)**2, -w, w])


def compute():
    d0, d1 = basis("D")
    params = [combine(tor, c) for c in (
        [-1, -1, 0, 1, 0, 0], [-1, 0, -1, 0, 1, 0], [0, -1, 1, 0, 0, 1]
    )]
    family = params+[d0, d1]
    assert all(not any(P.linearized(b, c)) for b in family for c in family)
    # Degree at most 3 after multiplying the degree-2 vector by d0+t*d1.
    for t in [0, 1, 2, 3]:
        for q in params+[P.badd(d0, d1, t)]:
            assert not any(P.linearized(normal(t), q))
    vals = [3, 11, 17, 1, 3]
    pi, eta = combine(family, vals), normal(3)
    orbit = [P.sparse_column(P.lie_derivative(x, pi)) for x in P.vectors]
    base = orbit+list(map(P.sparse_column, family))
    derivative = [P.sparse_column(P.linearized(pi, x)) for x in P.B]
    obstruction = P.sparse_column(P.linearized(eta, eta))
    matrices = {
        "orbit": orbit, "base": base, "ribbon": base+[P.sparse_column(eta)],
        "jacobi": derivative, "augmented": derivative+[obstruction]
    }
    tests = {k: minor_certificate(cols) for k, cols in matrices.items()}
    assert [t["rank_mod_prime"] for t in tests.values()] == [21, 25, 26, 226, 227]
    return dict(prime=PRIME, parameters=vals, tests=tests)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    dest = Path(__file__).resolve().parents[1]/"certificates"/"sixfold_torus_double.json"
    contents = json.dumps(compute(), indent=2, sort_keys=True)+"\n"
    if args.write:
        dest.write_text(contents)
    assert dest.read_text() == contents
    print("Verified the triangular family, square-zero thickening, and full obstruction.")
