"""Finite stabilizers on nonclosed semistable orbits, using the certified cyclic families."""
from collections import Counter
from pathlib import Path
import json
import sympy as S
from sympy.matrices.normalforms import smith_normal_form

from polyvectors import labels, gpairs
from verify_sixfold_cyclic_all import DIHEDRAL, resonances, mirror

ROOT = Path(__file__).resolve().parents[1] / "certificates"


def action(row, permutation, shift):
    """Multipliers on the actual rays, including the minus sign of reflection."""
    rays = {e.index(1): {k: S.Rational(a) for k, a in values}
            for e, values in row['corrections_including_rays'] if sum(e) == 1}

    def image(i):
        a, b = labels[i]
        assert a != b
        return labels.index(((shift-a) % 5, (shift-b) % 5))

    for j, target in enumerate(permutation):
        pushed = {}
        for index, coefficient in rays[j].items():
            a, b = map(image, gpairs[index])
            pushed[gpairs.index(tuple(sorted((a, b))))] = (-1 if a < b else 1)*coefficient
        key = next(iter(pushed))
        factor = pushed[key]/rays[target][key]
        assert pushed == {k: v*factor for k, v in rays[target].items()}
        yield factor


def main():
    data, ranks = [json.loads((ROOT / f"sixfold_cyclic_{suffix}.json").read_text())
                   for suffix in ("all", "ranks")]
    rays = resonances()
    assert [list(r[1]) for r in rays] == [r[1] for r in data['rays']]
    moves = {g: [rays.index(mirror(r, *g)) for r in rays] for g in DIHEDRAL}
    totals = Counter()
    assert len(data['classes']) == len(ranks['classes']) == 149
    for row, record in zip(data['classes'], ranks['classes']):
        ids = row['indices']
        assert ids == record['indices'] and row['cycle'] == record['cycle']
        weights = S.Matrix([rays[i][1][:4] for i in ids])
        if row['cycle'] or weights.rank() != 4:
            continue
        assert not row['homogeneous']
        diag = smith_normal_form(weights, domain=S.ZZ)
        divisors = [abs(diag[i, i]) for i in range(4) if abs(diag[i, i]) > 1]
        fixes = [g for g, p in moves.items() if sorted(p[i] for i in ids) == ids]
        assert [g for g in fixes if g[0] == 1] == [(1, 0)]
        assert len(fixes)*row['orbit_size'] == 10
        rank = record['generic_rank']
        totals[rank, len(ids)] += 1
        print(rank, ids, divisors, len(fixes) == 2)
        if len(fixes) == 2 and len(ids) > 4:
            reflection = fixes[-1]
            perm = [ids.index(moves[reflection][i]) for i in ids]
            scalars = list(action(row, perm, reflection[1]))
            if len(ids) == 5:
                assert ids == [0, 4, 10, 12, 23]
                basis = S.Matrix([[-1, -1, 1, 1, 0]])
                expected, factors = basis, [1]
            else:
                assert ids == [20, 23, 25, 26, 40, 42]
                basis = S.Matrix([[1, 1, -1, -1, 1, 1], [1, 0, 2, -3, -1, 2]])
                expected = S.Matrix([[1, 0], [1, -1]]) * basis
                factors = [1, 8]
            assert basis * weights == S.zeros(len(ids)-4, 4)
            assert abs(basis[:, :basis.rows].det()) == 1
            assert basis[:, perm] == expected
            assert [S.prod(c**e for c, e in zip(scalars, row))
                    for row in expected.tolist()] == factors
    assert totals == {(6, 4): 6, (4, 4): 13, (2, 4): 1, (4, 5): 4, (4, 6): 1}


if __name__ == "__main__":
    main()
