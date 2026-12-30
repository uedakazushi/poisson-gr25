"""Exact identities used to exclude the split quintic with first coefficient 5.

The geometric and valuation arguments are in sixfold-split-dual-exclusion.tex.
No point of the putative parameter space is assumed or sampled.
"""
from sympy import Matrix, cancel, diff, expand, hessian, symbols


def check(value):
    assert cancel(value) == 0, value


def main():
    assert __debug__
    x, y, z, w, j, u = symbols("x y z w j u")
    Q = x*z-y**2
    R = x**2+j*y
    S = z**2-w*y
    A = y*R+z*S
    B = -x*R-y*S
    f = cancel((A*B+Q**3)/y)
    assert f.as_numer_denom()[1] == 1
    check(x*A+y*B-Q*S)
    check(y*A+z*B+Q*R)
    sigma = {x: z, z: x, w: -j, j: -w}
    for item, target in ((Q, Q), (A, -B), (B, -A), (f, f), (x/y, (1+Q/y**2)/(x/y))):
        check(item.subs(sigma, simultaneous=True)-target)
    print("Dual identities and involution checked.")

    restricted = f.subs(j, y)
    point = {x: 0, y: 1, z: 0, w: 1}
    check(restricted.subs(point))
    check(diff(restricted, w).subs(point)-1)
    H = hessian(restricted, [x, y, z, w]).subs(point)
    assert H == Matrix([[2, -4, 4, 0], [-4, -8, -2, 4],
                        [4, -2, -2, -2], [0, 4, -2, 0]])
    assert H.det() == 256
    print("Gauss rank of the directional section: Hessian determinant 256.")

    scale = {x: u*x, y: u**2*y, z: u*z}
    for poly, exp, lead in [
            (Q, 2, x*z), (A, 3, z*(z**2-w*y)), (B, 3, -x*(x**2+j*y)),
            (f, 4, x*z*(w*x**2-j*z**2+j*w*y))]:
        d = expand(poly.subs(scale))
        for k in range(exp):
            check(d.coeff(u, k))
        check(d.coeff(u, exp)-lead)
    print("Initial forms in weights (1,2,1,0,0) checked.")

    i, b, c, ell, tau = symbols("i b c ell tau")
    # Coefficients of vertical logarithmic differentials in the residue.
    aT = tau+b-6*ell
    aL = -6*(ell-b)
    aK = 3*(i-b)
    check(aT.subs({tau: 4*ell, b: 2*ell}))
    check((aL+2*aK).subs(i, ell))
    check((3*aT+aK).subs({i: ell, tau: 4*ell})+3*ell)
    check((aL+aK).subs({i: 2*ell-c, b: 2*c})-3*c)
    check(aK.subs({i: 3*c, b: 2*c})-3*c)
    print("Residue coefficients for the central and endpoint cases checked.")

    # Final case, w=1. The constant part of z has order c and its
    # linear part would have order 2c. The quadratic coefficient in
    # order 5c can only be z0*z1**2. Here u models delta**c.
    z0, z1, y0, y1, v = symbols("z0 z1 y0 y1 v")
    j0, j1, x0, x1 = symbols("j0 j1 x0 x1")
    subs = {w: 1, z: z0*u+z1*v*u**2,
            y: z0**2*u**2+2*z0*z1*v*u**3+(y0+y1*v)*u**4,
            j: (j0+j1*v)*u, x: (x0+x1*v)*u**3}
    check(expand(A.subs(subs)).coeff(u, 5).coeff(v, 2)-z0*z1**2)
    print("Endpoint quadratic obstruction checked.")


if __name__ == "__main__":
    main()
