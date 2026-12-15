"""Integrate all possible minimal supports in ranks 5 through 12.

Formal amplitude exponents, rather than characters, label the terms.
In particular the support need not be linearly independent.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from verify_sixfold_low_interval import setup, candidates, rank
from verify_sixfold_cyclic_two import bracket, derivative, dot, field, project
from verify_sixfold_cyclic_two import add, projected, solve, ray_vector


def integrate(n, tags, x, h, chosen):
    sol = {}
    residual = {tuple(int(i == j) for j in chosen): {} for i in chosen}
    while residual:
        b = min(residual, key=lambda u: (sum(u), u))
        rhs = projected(n, residual.pop(b))

        diag = tuple(dot(b, v) for v in zip(*(h[i] for i in chosen)))
        if sum(b) == 1:
            z = ray_vector(n, tags[chosen[b.index(1)]])
            assert not rhs
            for y, a in z.items():
                add(rhs, derivative(n, diag, y), a)
            assert not rhs
        else:
            if not rhs:
                continue
            w = tuple(dot(b, v) for v in zip(*(x[i] for i in chosen)))
            a, c = [i for i, y in enumerate(w) for _ in range(y)]
            j1, d = [i for i, y in enumerate(w) for _ in range(-y)]
            bases = [((a, j1), (c, d))]
            if a != c and j1 != d:
                bases.append(((a, d), (c, j1)))
            coeff = solve([derivative(n, diag, m) for m in bases], rhs)
            z = {bases[i]: c for i, c in coeff.items()}
        # Each unordered pair contributes once to the half bracket.
        # All factors for a single nonroot weight commute, as checked below.
        entries = {v for pair in z for v in pair}
        assert not {a for a, c in entries} & {c for a, c in entries}
        for c, r in sol.items():
            exp = tuple(i+j for i, j in zip(c, b))
            target = residual.setdefault(exp, {})
            for u, d in z.items():
                for v, e in r.items():
                    add(target, bracket(u, v), -d*e)
        sol[b] = z
    assert len([b for b in sol if sum(b) == 1]) == len(chosen)
    return sol


TARGET = Path(__file__).resolve().parents[1] / "certificates/sixfold_low_small.json"


def check(n):
    data, neighbors, o = setup(n)
    tags, x, h, _ = data
    stats, lengths = Counter(), Counter()
    digest = sha256()
    dependent = max_degree = 0
    for k in range(3, n+1):
        for J, _ in sorted(candidates(n, k, data, neighbors, o, stats, limit=None)):
            dependent += int(rank([x[i] for i in J]) < len(J))
            sol = integrate(n, tags, x, h, J)
            max_degree = max(max_degree, max(map(sum, sol)))
            lengths[len(J)] += 1
            terms = [[b, sorted((u, str(c)) for u, c in z.items())] for b, z in sorted(sol.items())]
            record = [k, [tags[i] for i in J], terms]
            digest.update(json.dumps(record, separators=(',', ':')).encode())
    assert stats['supports'] == sum(lengths.values())
    for f in (bracket, field, project, derivative):
        f.cache_clear()
    return dict(N=n, supports=stats['supports'], dependent=dependent, max_degree=max_degree,
                support_sizes=dict(sorted(lengths.items())), sha256=digest.hexdigest())


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    rows = []
    for n in range(5, 13):
        rows.append(check(n))
        print(rows[-1], flush=True)
    text = json.dumps(rows, indent=2)+'\n'
    if args.write:
        TARGET.write_text(text)
    else:
        assert TARGET.read_text() == text
