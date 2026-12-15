#!/usr/bin/env python3
"""Check the Gr(2,5) cyclic tangencies in all 252 directions over Q.

The test uses *linear* contractions, without a Poisson or symmetry
ansatz. Each coordinate Schubert divisor has an affine chart obtained
from p12=1, p23=0 by a permutation of rows.
"""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import fmpz_mat
import sympy as sp

from verify_torus import vector_field, z


ROOT = Path(__file__).resolve().parents[1]
CERT = ROOT / "certificates" / "sixfold_divisor_recovery.json"
PAIRS = tuple(combinations(range(25), 2))
INDEX = {pair: i for i, pair in enumerate(PAIRS)}
CYCLE = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 0))


def coefficient_rows():
    """Rows for a full bivector and for its contraction with dx3 at x3=0."""
    fields = [vector_field(*divmod(i, 5)) for i in range(25)]
    full, normal = {}, {}
    for col, (a, b) in enumerate(PAIRS):
        for i, j in combinations(range(6), 2):
            p = fields[a][i]*fields[b][j] - fields[a][j]*fields[b][i]
            if not p:
                continue
            for monomial, c in sp.Poly(p, *z).terms():
                if not c:
                    continue
                key = i, j, monomial
                if key not in full:
                    full[key] = [0]*len(PAIRS)
                full[key][col] = int(c)
                if i == 0 and monomial[0] == 0:
                    normal[key] = full[key]
    return list(full.values()), list(normal.values())


def permute(rows, edge):
    rest = [i for i in range(5) if i not in edge]
    perm = (rest[0], *edge, *rest[1:])
    letters = [5*perm[i//5]+perm[i % 5] for i in range(25)]
    out = [[0]*len(PAIRS) for _ in rows]
    for col, (i, j) in enumerate(PAIRS):
        a, b = letters[i], letters[j]
        sign = 1 if a < b else -1
        target = INDEX[tuple(sorted((a, b)))]
        for r, source in zip(out, rows):
            r[target] = sign*source[col]
    return out


def generators():
    cols = [[0]*7 for _ in PAIRS]
    for i, j in combinations(range(5), 2):
        cols[INDEX[5*i+j, 5*j+i]][0] = 1
    for c, (i, j) in enumerate(combinations(range(4), 2), 1):
        cols[INDEX[6*i, 6*j]][c] = 1
        cols[INDEX[6*i, 24]][c] = -1
        cols[INDEX[6*j, 24]][c] = 1
    return fmpz_mat(cols)


def compute():
    full, normal = coefficient_rows()
    action = fmpz_mat(full)
    gen = generators()
    assert action.rank() == 252 and (action*gen).rank() == 7
    rows, ranks = [], []
    for edge in CYCLE:
        rows.extend(permute(normal, edge))
        ranks.append(fmpz_mat(rows).rank())
    assert ranks[-1] == 245
    assert (fmpz_mat(rows)*gen).is_zero()
    # A second upper bound from the differential of the Pfaffian line:
    # at pi_a the Poisson tangent dimension is 27 and the moving
    # cyclic divisor has orbit dimension 24-4 (prop:std-component).
    assert 27-(24-4) == 252-ranks[-1]
    return {
        "source_sha256": {
            p: sha256((ROOT/p).read_bytes()).hexdigest()
            for p in ["scripts/verify_torus.py", "scripts/verify_sixfold_divisor_recovery.py"]
        },
        "field": "Q",
        "gl5_exterior_square": len(PAIRS),
        "full_rows": len(full),
        "full_rank": action.rank(),
        "rows_per_edge": len(normal),
        "ordered_edges_zero_based": [list(e) for e in CYCLE],
        "cumulative_tangency_ranks": ranks,
        "cyclic_tangent_dimension": 252-ranks[-1],
        "standard_and_six_cartan_rank": (action*gen).rank(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = compute()
    if args.write:
        CERT.write_text(json.dumps(data, indent=2, sort_keys=True)+"\n")
    assert json.loads(CERT.read_text()) == data
    print("verified cyclic tangencies", data["cumulative_tangency_ranks"])
