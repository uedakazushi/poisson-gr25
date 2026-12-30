#!/usr/bin/env python3
"""Enumerate the branch degrees and multiplicities for a smooth quotient."""
from math import gcd


def cases(target, budget, pairs=(), index=3, order=1):
    # index / order = 3 - sum_i (1-1/e_i)b_i over the prefix.
    if not budget:
        if index == target:
            yield pairs
        return
    first = 1 + pairs[-1][0] if pairs else 2
    residual = index - budget*order
    if residual < 0:
        last = (budget*order-1)//(-residual)
    elif residual > 0:
        last = target//residual
    else:
        # A single remaining term would give target = budget*order,
        # impossible for 1 or 5 with this prefix and zero residual.
        assert budget*order != target
        last = target//order
    for mult in range(first, last+1):
        if gcd(mult, order) != 1:
            continue
        for degree in range(1, budget+1):
            new = mult*index - order*degree*(mult-1)
            if new <= 0:
                break
            yield from cases(target, budget-degree, pairs+((mult, degree),),
                             new, mult*order)


if __name__ == '__main__':
    for r in (1, 5):
        results = [v for b in range(6) for v in cases(5//r, b)]
        assert len(set(results)) == len(results) == (6 if r == 1 else 13)
        linear = [v for v in results if len(v) == 1 and v[0][1] == 1 and r == 1]
        assert linear == ([((2, 1),)] if r == 1 else [])
        print(r, len(results))
        for row in results:
            print(row)
