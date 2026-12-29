#!/usr/bin/env python3
"""Exact equations for both tangent-line extension schemes on plane 20."""
from itertools import combinations_with_replacement, combinations

import sympy as S
from flint import fmpz_mat
from verify_fivefold_fixed_001_tangent import tangent_kernel, pars, c, d, P, coord, ad, sp
from verify_sixfold_cut_mixed import chart, combine, coefficients, pf, scalar


def verify(sign, Y):
    r, s, j, k, t, g, l = pars
    f = sign*t
    Y = Y.subs({j: 0, k: 0})
    X = -P*Y[:45, :]/6 + S.Matrix(coord(g*c+l*d))
    H = S.diag(1, -1, -1, 1)
    assert X == S.Matrix(coord((g+f/3)*c+l*d))
    C = S.Matrix.hstack(*[ad(Z)[0]*Y for Z in sp])
    rows = [1, 4, 6, 7, 11, 12, 14]
    assert not any(C[rows, :]*S.Matrix(coord(H)))
    assert C[rows, [2, 3, 4, 5, 7, 8, 9]].det().expand() == -16*f**7
    i, j, v, w, u, a, b, h = S.symbols('i j v w u a b h')
    variables = [r, s, t, g, l, i, j, v, w, u, a, b, h]
    A = S.Matrix(coord(i*c+j*d+h*H))
    D = Y.col_join(X).col_join(A).col_join(S.Matrix([v, w, a, b, u]))
    D[45] /= 2  # column normalisation in the chart
    M = (6*D.jacobian(variables)).T
    assert all(x.is_Integer for x in M)
    _, B = chart()
    pairs = list(combinations_with_replacement(range(len(variables)), 2))
    equations = coefficients(combine(M.tolist(), B), pairs)

    def row(expr):
        F = S.Poly(expr, *variables)
        return [int(F.coeff_monomial(variables[m]*variables[n]))*(2 if m == n else 1)
                for m, n in pairs]

    rank = fmpz_mat(equations).rank()
    assert rank == fmpz_mat(equations+[row(a*t), row(b*t)]).rank()
    keep = [p for p, (m, n) in enumerate(pairs)
            if {variables[m], variables[n]}.isdisjoint({a, b})]
    expected = [i*(i-2*f), l*v+s*w, (i+2*t)*v-j*w, (3*i-6*g-2*f)*u-3*v*w,
                (j-2*l)*u-v**2, w**2] + [h*m for m in [h, i-2*f, j, r, s, l, v, w, u]]
    if sign < 0:
        expected += [t*w, g*w, l*w, i*w, (3*g-i)*v+j*w]
    else:
        expected += [(2*t-i)*w, (6*g+i)*w, i*v-j*w+l*w, (6*g-i)*v+j*w]
    test = list(map(row, expected))

    def projected(L):
        return fmpz_mat([[v[m] for m in keep] for v in L]).rank()

    assert projected(equations) == projected(test) == projected(equations+test) == len(test)
    print(sign, "full and projected ranks", rank, len(test))
    expected_forms = expected
    ctx, B = chart(["r"+str(n) for n in range(7)])
    x, y, z, L, m, n, r, s, t, g, l, i, j = ctx.gens()
    biv = combine(M[:7, :].tolist(), B)
    Z = sum(vec*scalar(val) for vec, val in zip(biv, [r, s, t, g, l, i, j]))
    expected = 144*t*y**2*(y*n-z*m)**2*(m+x*n-z*L)*((4*t-3*g)*j+3*l*i)
    assert pf(Z) == (expected if sign < 0 else 0)
    print(sign, "Pfaffian verified")
    all_ranks(M, expected_forms, sign, variables)


def all_ranks(M, forms, sign, variables):
    """Set t=1, h=w=0. Compare rank ideals over Q on each of the two lines."""
    r, s, t, g, l, i, j, v, w, u, a, b, h = variables
    params = [r, s, g, l, j, v, u]
    ctx, B = chart(["r"+str(n) for n in range(7)])
    R, T, G, L, J, V, U = ctx.gens()[6:]
    biv = combine(M[:10, :].tolist(), B)
    g4, g1 = S.Rational(4, 3), S.Rational(1, 3)
    ideals = {
        (-1, 0): [j*(g-g4), u*(g-g1), l*u, j*u, v],
        (-1, -2): [j*(g-g4)+2*l, v, u],
        (1, 0): [u*(g+g1), l*u, j*u, v],
        (1, 2): [v, u],
    }
    for i0 in [0, 2*sign]:
        Z = sum(vec*scalar(val) for vec, val in zip(biv, [R, T, 1, G, L, i0, J, V, 0, U]))
        minors = [Z[p, q]*Z[k, m]-Z[p, k]*Z[q, m]+Z[p, m]*Z[q, k]
                  for p, q, k, m in combinations(range(6), 4)]
        low = [r, g-g4, l, j, v, u] if (sign, i0) == (-1, 0) else [S.Integer(1)]
        for polys, target in [([pf(Z)], ideals[sign, i0]), (minors, low)]:
            equations = {expr.xreplace({i: i0, t: 1, w: 0, h: 0}) for expr in forms}
            for poly in polys:
                rows = {}
                for powers, coeff in poly.to_dict().items():
                    term = S.prod(x**e for x, e in zip(params, powers[6:]))
                    rows[powers[:6]] = rows.get(powers[:6], 0) + int(coeff)*term
                equations.update(rows.values())
            assert list(S.groebner(equations, *params, domain=S.QQ)) == [
                S.expand(expr) for expr in target]
        print(sign, i0, "rank ideals verified")



if __name__ == "__main__":
    for sign, Y in tangent_kernel().items():
        verify(sign, Y)
