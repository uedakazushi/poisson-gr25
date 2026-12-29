"""Plane 20 secant family: exact extension equations and both Pfaffians."""
from itertools import combinations_with_replacement

import sympy as S

from verify_fivefold_fixed_001_secant import fixed, pars, b, d, coord
from verify_sixfold_cut_mixed import chart, combine, coefficients, pf, scalar


def verify():
    Y, X = fixed()
    alpha, beta, p, q, t, u, g, ell = pars
    i, j, v, w, s = S.symbols("i j v w s")
    variables = [*pars, i, j, v, w, s]
    A = i*S.Matrix(coord(b)) + j*S.Matrix(coord(d))
    A[1] += 2*t
    D = Y.col_join(X).col_join(A).col_join(S.Matrix([v, w, 0, 0, s]))
    D[45] /= 2  # the chart column is twice Psi
    M = (6*D.jacobian(variables)).T
    assert all(x.is_Integer for x in M)
    _, B = chart()
    pairs = list(combinations_with_replacement(range(len(variables)), 2))
    equations = S.Matrix(coefficients(combine(M.tolist(), B), pairs))
    expected = [
        alpha*q-beta*p, j*(alpha+i),
        alpha*v, (alpha+3*g)*w, (2*beta+3*ell)*v, (beta+3*j-3*ell)*w,
        j*w-4*t*v, g*v, i*v, v*w,
        (4*alpha+3*i-6*g)*s-3*w**2, (2*beta+3*j-6*ell)*s-3*v**2,
    ]
    forms = [S.Poly(f, *variables) for f in expected]
    mat = S.Matrix([[f.coeff_monomial(variables[a]*variables[c]) * (2 if a == c else 1)
                     for a, c in pairs] for f in forms])
    assert equations.rank() == mat.rank() == equations.col_join(mat).rank() == 12

    ctx, B = chart(["r" + str(n) for n in range(10)])
    x, y, z, L, m, n, alpha, beta, p, q, t, u, g, ell, i, j = ctx.gens()
    biv = combine(M[:10, :].tolist(), B)
    h = m + x*n - z*L
    for a, c, factor in (
        (i, 0, -4*alpha*beta-3*alpha*ell+3*beta*g-(2*beta+3*ell)*i),
        (-alpha, j, (3*g-2*alpha)*(beta+j)),
    ):
        values = [alpha, beta, p, q, t, u, g, ell, a, c]
        Y = sum(vec*scalar(val) for vec, val in zip(biv, values))
        error = pf(Y) + 72*alpha*z**2*(n*y-m*z)**2*h*factor
        # Substitute q=beta*p/alpha by clearing denominators monomial by monomial.
        residual = {}
        for key, coeff in error.to_dict().items():
            powers = list(key)
            powers[6] -= powers[9]
            powers[7] += powers[9]
            powers[8] += powers[9]
            powers[9] = 0
            k = tuple(powers)
            residual[k] = residual.get(k, 0) + int(coeff)
        assert not any(residual.values())
    print("Secant extension equations: rank 12. Both Pfaffian identities verified.")


if __name__ == "__main__":
    verify()
