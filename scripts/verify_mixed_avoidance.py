#!/usr/bin/env python3
"""Bound mixed normal modules from the four simple positive root operators.

Run from the repository root after verify_mixed_fixed_directions.py.
Uses only the standard library. This does not test component existence.
"""
from fractions import Fraction
from pathlib import Path
import json

data = json.loads((Path(__file__).resolve().parents[1] /
                   'certificates/mixed_fixed_directions.json').read_text())
deg = data['normal_degrees']
wt = data['normal_T0_characters']
roots = [[{int(k): Fraction(v) for k, v in col.items()} for col in m]
         for m in data['simple_positive_root_actions_on_normals']]
assert data['U_positive_invariant_normal_indices'] == list(range(7))
assert data['normal_B_coefficients'][:7] == [
    {str(j): '1'} for j in (2, 23, 28, 48, 53, 72, 123)]
assert deg[:7] == [2]*7 and min(deg[7:]) == 3 and max(deg) == 8
assert len(roots) == 4 and all(len(m) == 94 for m in roots)
for m in roots:
    assert all(deg[j] - deg[k] == 1 for j, col in enumerate(m) for k in col)


def echelon(rows, indices):
    """Row basis with leftmost pivots, over Q."""
    basis = {}
    for row in rows:
        v = {j: Fraction(row[j]) for j in indices if row.get(j)}
        while v:
            i = min(v)
            if i not in basis:
                basis[i] = {j: x / v[i] for j, x in v.items()}
                break
            c = v[i]
            for j, x in basis[i].items():
                v[j] = v.get(j, 0) - c*x
                if not v[j]:
                    del v[j]
    return basis


def maximal_module(forbidden):
    """Cut by coordinates, then pull back all annihilators along simple roots."""
    sizes = []
    free = []
    rows = []
    for d in range(2, 9):
        indices = [j for j, w in enumerate(deg) if w == d]
        rows.extend({j: 1} for j in indices if j in forbidden)
        basis = echelon(rows, indices)
        assert all(len({tuple(wt[j]) for j in row}) == 1 for row in basis.values())
        sizes.append(len(indices) - len(basis))
        free.extend(j for j in indices if j not in basis)
        rows = [{j: sum(r.get(k, 0)*v for k, v in col.items())
                 for j, col in enumerate(m) if deg[j] == d+1}
                for m in roots for r in basis.values()]
    return tuple(sizes), free


cases = {
    'I': ({1, 2}, (5, 7, 9, 3, 0, 0, 0)),
    'J': ({4, 5}, (5, 7, 9, 4, 2, 0, 0)),
    'I and J': ({1, 2, 4, 5}, (3, 2, 0, 0, 0, 0, 0)),
}
for name, (avoid, expected) in cases.items():
    sizes, free = maximal_module(avoid)
    assert sizes == expected, (name, sizes)
    print(f'{name}: {sizes}, dim = {len(free)}')
    if name == 'I and J':
        assert all(wt[j][2] == 0 for j in free)
        print('All surviving weights are trivial on the c-torus.')
