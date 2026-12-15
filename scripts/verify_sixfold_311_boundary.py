#!/usr/bin/env python3
"""The four maximal-dimensional positive (3,1,1) families are toric limits."""
from itertools import permutations
from verify_sixfold_311_positive import P, N, vf, tor, roots, combo, basis, tau, ground, sample, eqs

def check(n, j):
    order = (0, 1, 2, 3) if j else (0, 1, 3, 2)
    pairs = [[(0, 2), (1, 2)], [(0, 1), (0, 2)]][n]
    U = [P.add(a, b) for a, b in zip(*(vf(i,k) for i,k in pairs))]
    def deriv(q):
        return P.lie_derivative(U, q)
    def mat(vs):
        return N.matrix(list(map(P.sparse_column, vs)))
    M = tor + [combo(N.sign(order), roots)]
    R = [deriv(z) for z in M]
    D = [deriv(z) for z in R]
    assert all(not P.sparse_column(deriv(z)) for z in D)
    assert mat(D[:6]).rank() == mat(D).rank() == 1
    V = mat(D).nullspace()
    F = [combo(list(z), R) for z in V]
    A = combo([1,2,3,5,7,11], F)
    levi = [vf(i,k) for i,k in permutations(([0,1],[1,2])[n],2)]
    levi += [vf(i,i) for i in range(3)]
    orbit = [P.lie_derivative(v, A) for v in levi]
    assert mat(F+orbit).rank() == 8
    assert mat(F+orbit+D).rank() == 9
    # At every generic boundary point the displayed arc gives an extra
    # tangent direction. There is a second one in the consecutive case.
    k = next(i for i in range(6) if P.sparse_column(D[i]))
    mid = combo([1,2,3,5,7,11], [combo(list(z), M) for z in V])
    q = P.badd(A,D[k])
    dirs = F + D + [tau()] + [P.lie_derivative(vf(i,l),q) for i in range(3) for l in range(3)]
    assert mat(dirs).rank() == 12
    dirs.append(P.badd(mid,R[k],2))
    if j:
        E = combo([1,1,1], [roots[i] for i in (2,4,5)])
        assert all(not N.br(E, v) for v in F+D+[tau()])
        dirs.append(E)
    assert mat(dirs).rank() == 13+j
    B = basis(n)
    columns = [v for i,v in enumerate(B) if i not in (11-6*n, 17)]
    assert (mat(columns+F).rank() == len(columns)) == bool(j)
    p = combo(sample(eqs(n,j)), B)
    assert P.rank_columns([N.br(p,z) for z in ground()]) == 41-j
    print("PASS", n, j, "tangent bound", 13+j)

if __name__ == "__main__":
    assert __debug__
    for n in range(2):
        for j in range(2):
            check(n,j)
