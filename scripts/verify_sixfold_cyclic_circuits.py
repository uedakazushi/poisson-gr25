"""Compare the full-rank circuit theorem with the independent path search, N=5,...,10."""

from math import gcd

from verify_sixfold_cyclic_two import append_pivot, dot, rays


def circuits(n):
    """Grow an oriented path from 0 using compatibility and exact rank."""
    tags, weights, values, edges = rays(n)
    indices = range(len(tags))
    by_source = [{i for i in indices if edges[i][0] == u} for u in range(n)]
    partners = [
        {
            j for j in indices
            if edges[i][0] != edges[j][0] and edges[i][1] != edges[j][1]
            and dot(weights[i], values[j]) + dot(weights[j], values[i]) == 0
        }
        for i in indices
    ]
    found = set()

    def extend(u, path, candidates, pivots):
        for i in by_source[u] & candidates:
            target = edges[i][1]
            new = append_pivot(pivots, weights[i])
            if target == 0:
                if len(path) + 1 == n and new is None:
                    found.add(tuple(sorted(tags[j] for j in path + [i])))
            elif new is not None:
                extend(target, path + [i], candidates & partners[i], new)

    extend(0, [], set(indices), [])
    return found


def expected(n):
    kinds = [('M', q) for q in range(1, n) if gcd(q, n) == gcd(q-2, n) == 1]
    if n % 2:
        kinds.extend([('A', (n-1)//2), ('E', 2)])
    return {tuple((k, a, (a+shift) % n) for a in range(n)) for k, shift in kinds}


if __name__ == '__main__':
    assert __debug__
    for n in range(5, 11):
        result = circuits(n)
        assert result == expected(n), (n, result ^ expected(n))
        print(f'Gr(2,{n}) verified {len(result)} labelled full circuits.')
