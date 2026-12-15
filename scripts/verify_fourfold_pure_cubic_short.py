#!/usr/bin/env python3
"""Five elementary matrix checks for the reduced pure cubic locus."""
from itertools import combinations
from verify_fourfold_component_slices import Space
from verify_fourfold_gaussian_lifts import Poly, X
from verify_fourfold_quadratic_cover import jac


def test(n, indices, cols, kernels):
    # indices = surviving rows; cols = coordinates of a basis of their common ambient space.
    rows = list(indices)
    basis = [[0,2,3,4],[6,11,12,13],[21,26,27,28]]
    x = [[X[n*i+j] for j in range(n)] for i in range(len(rows))]
    entries = {}
    for i,l in enumerate(rows):
        for j,k in enumerate(cols):
            entries[basis[l][j]] = Poly() if k is None else x[i][k]*(-1 if l and j==0 else 1)
    eq = jac(entries)
    minors = [x[i][a]*x[j][b]-x[i][b]*x[j][a]
              for i,j in combinations(range(len(rows)),2) for a,b in combinations(range(n),2)]
    span = Space(minors)
    reduced = [span.coordinates(p) for p in eq]
    assert len(Space(reduced))+len(kernels) == len(minors)
    assert len(Space(kernels))==len(kernels)
    assert all(sum(a*w.get(i,0) for i,a in row.items())==0 for row in reduced for w in kernels)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Verification requires enabled assertions")
    test(4,[0,1],range(4),[{0:1}])
    test(4,[0,2],range(4),[{1:-1,4:1}])
    test(3,range(3),[None,0,1,2],[{5:-1,6:2},{2:1,7:2},{8:1}])
    test(3,range(3),[0,None,1,2],[{8:1}])
    test(3,range(3),[0,1,0,2],[{0:1,5:1,7:1}])
    assert not any(jac({2:Poly(1),6:Poly(-1),12:Poly(1),28:Poly(-1)}))
    print("OK: pure cubic ranks 5, 5, 6, 8, 8")
