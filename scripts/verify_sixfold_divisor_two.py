#!/usr/bin/env python3
"""Two log canonical boundary components on Gr(2,5): the character obstruction."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

import sympy as S

from verify_sixfold_torus_weights import lines
from verify_sixfold_t2_pair import (
    br, combo, fields, matrix, polynomial, root, tor, wmul,
)

DEST = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_divisor_two.json"


def compute():
    axes = {}
    for i, line in enumerate(lines, 1):
        w = line["axis"]
        if sum(w) % 5 == 0:
            axes[i] = [a - sum(w) // 5 for a in w]
    assert list(axes) == [5, 9, 13, 19, 20]
    assert axes[19] == [-3, -2, -1, 1, 5]
    weights = lines[18]["weights"]
    assert len(weights) == S.Matrix(weights).rank() == 3
    rays = [{s: fields(wmul(w, s)) for s in (1, -1)} for w in weights]
    assert all(len(xs) == 1 for ray in rays for xs in ray.values())
    cols = [br(x, y) for x, y in combinations_with_replacement(root, 2)]
    ranks = [matrix(cols).rank()]
    cols.extend(br(r[1][0], r[-1][0]) for r in rays)
    ranks.append(matrix(cols).rank())
    assert ranks == [9, 12]

    cases = []
    for signs in product([1, -1], repeat=3):
        basis = [r[s][0] for r, s in zip(rays, signs, strict=True)]
        assert not any(br(y, y) for y in basis)
        incompatible = [bool(br(x, y)) for x, y in combinations(basis, 2)]
        record = dict(signs=signs, incompatible_pairs=incompatible)
        if not any(incompatible):
            # A single weight-zero bivector must commute with all three terms.
            system = matrix([
                {(j, key): value for j, y in enumerate(basis)
                 for key, value in br(x, y).items()}
                for x in tor + root
            ])
            assert system.rank() == 12
            pf = polynomial(combo([1, 1, 1], basis))
            assert pf == 0
            record.update(rank=12, pfaffian=0)
        cases.append(record)
    assert [c["signs"] for c in cases if "rank" in c] == [(1, -1, 1), (-1, 1, -1)]
    return dict(integral_axes=axes, weights=weights, ranks=ranks, cases=cases,
                remaining=[i for i in axes if i != 19])


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.dumps(compute(), indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(data)
    assert DEST.read_text() == data
    print("Two boundary components: four possible torus types remain.")
