"""Exact comparison of the A4 Belavin--Drinfeld Pfaffians and Cartan limits.

For nonempty domains the parameter space translates wedge^2 of a space
of dimension <=3, hence the Pfaffian is affine in these parameters.
We compare full chart polynomials, using origin and basis evaluations.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import polyvectors as P
from verify_bd_components import admissible_maps, add_torus, bd_bivector, family

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / 'certificates/sixfold_lc_lifts.json'


def moves(tau):
    """Cyclic changes of cut and reversed inverse, with edges 0,...,4."""
    for u in [tau, {3-j: 3-i for i, j in tau.items()}]:
        for k in range(5):
            v = tuple(sorted(((i+k) % 5, (j+k) % 5) for i, j in u.items()))
            if all(max(pair) < 4 for pair in v):
                yield v


def display(tau):
    return [[i+1, j+1] for i, j in tau]


def forest(tau):
    """Pluecker indices are 1,...,5, internal simple roots are 0,...,3."""
    edges = {(i+1) % 5 + 1: (j-1) % 5 + 1 for i, j in tau.items()}
    starts = set(range(1, 6)) - set(edges.values())
    paths = []
    for vertex in sorted(starts):
        path = [vertex]
        while path[-1] in edges:
            path.append(edges[path[-1]])
        paths.append(path)
    assert len(paths) == 5-len(tau)
    return paths if sum(map(len, paths)) == 5 else None


def pfaffians(tau):
    coeff = family(tau)[2]
    origin = coeff[0]
    base = bd_bivector(tau)[0]
    assert len(coeff) == 1+(4-len(tau))*(3-len(tau))//2
    # The empty datum already coincides with its Cartan limit.
    tests = [origin]
    if tau:
        tests.extend([a+b for a, b in zip(origin, v)] for v in coeff[1:])
    full = [P.bivector_pfaffian(add_torus(base, s)) for s in tests]
    limit = [P.bivector_pfaffian(add_torus(P.standard(), s)) for s in tests]
    cyc = P.bivector_pfaffian(P.standard())
    pt = [1, 2, 3, 5, 7, 11]
    assert P.evaluate(cyc, pt) == 44
    q = [Fraction(P.evaluate(f, pt), 44) for f in limit]
    assert all(not P.add(f, cyc, -a) for f, a in zip(limit, q))
    # One fixed quintic per nonempty nonzero family.
    assert bool(q[0]) == any(q)
    if q[0]:
        assert full[0]
        assert all(not P.add(f, full[0], -a/q[0]) for f, a in zip(full, q))
    else:
        assert not any(full)
    paths = forest(tau)
    assert bool(paths) == bool(q[0])
    return {'cyclic_paths_when_acyclic': paths, 'tau': display(tau.items()), 'representative': display(min(moves(tau))),
            'cuts': 5-len(set(tau) | set(tau.values())),
            'cartan_origin_and_directions': [[str(c) for c in s] for s in coeff],
            'Q_origin_and_increments': [str(q[0])] + [str(a-q[0]) for a in q[1:]],
            'samples': len(tests), 'maximal_rank_possible': bool(q[0]),
            'chart_terms_at_origin': len(full[0])}


def compute():
    rows = []
    classes = {}
    for tau in admissible_maps():
        row = pfaffians(tau)
        rows.append(row)
        key = min(moves(tau))
        paths = row['cyclic_paths_when_acyclic']
        val = row['maximal_rank_possible'], row['cuts'], tuple(sorted(map(len, paths or [])))
        assert classes.setdefault(key, val) == val
    assert len(rows) == 33
    counts = Counter(len(k) for k in classes)
    good = Counter(len(k) for k in classes if classes[k][0])
    lifts = Counter((len(k), c) for k, (ok, c, _) in classes.items() if ok)
    assert counts == {0: 1, 1: 4, 2: 12, 3: 4}
    assert good == {0: 1, 1: 3, 2: 7, 3: 3}
    partitions = Counter(part for ok, _, part in classes.values() if ok)
    assert partitions == {(1,)*5: 1, (1, 1, 1, 2): 3, (1, 1, 3): 3, (1, 2, 2): 4,
                          (1, 4): 1, (2, 3): 2}
    files = ['scripts/'+s+'.py' for s in
             ['verify_sixfold_lc_lifts', 'verify_bd_components', 'polyvectors']]
    return {'source_sha256': {f: sha256((ROOT/f).read_bytes()).hexdigest() for f in files},
            'counts_by_domain': [counts[d] for d in range(4)],
            'maximal_by_domain': [good[d] for d in range(4)],
            'domain_lifts_count': [[d, c, n] for (d, c), n in sorted(lifts.items())],
            'partitions': [[list(part), n] for part, n in sorted(partitions.items())],
            'rows': rows}


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        TARGET.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    assert result == json.loads(TARGET.read_text())
    print('OK', len(result['rows']), result['maximal_by_domain'], result['domain_lifts_count'])
