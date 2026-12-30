"""Exact identities in the proof of the common contraction plane.

The dimension, valuation, and residue arguments are in the paper.
All variables used by this script are algebraically independent over Q.
"""

from sympy import Matrix, cancel, diff, hessian, symbols


def check(value):
    assert cancel(value) == 0, value


def main():
    assert __debug__
    x, y, z, w, j, t, u, v = symbols("x y z w j t u v")
    X = [x, y, z, w, j]
    Q = x*z-y**2
    R = x**2+j*y
    S = z**2-w*y
    A = y*R+z*S
    B = -x*R-y*S
    f = cancel((A*B+Q**3)/y)
    check(f.subs({x: z, z: x, w: -j, j: -w}, simultaneous=True)-f)
    check(diff(f, j)-(y*B-x*A))
    check(diff(f, w)-(y*A-z*B))
    check(f.subs({x: u*x, y: u*y, z: u*z}).expand().coeff(u, 3)
          - y*(j*y-w*z)*(-j*x+w*y))

    # The only possible smooth lines of contact satisfy t^5 = 1.
    xx, zz = (1+u)/t, t*(1-u)
    a, b = t**3*u, t**-3*u
    jj = cancel(-a-zz*b-xx**2)
    ww = cancel(zz**2-xx*a-b)
    assert diff(jj, u, 2) == diff(ww, u, 2) == 0
    line = dict(zip(X, [xx, 1, zz, ww, jj]))
    check(f.subs(line))
    check(Q.subs(line)+u**2)
    check(A.subs(line)+a*u**2)
    check(B.subs(line)+b*u**2)
    coeffs = Matrix([[(b-xx*a).expand().coeff(u, n),
                      (a-zz*b).expand().coeff(u, n)] for n in (1, 2)])
    check(coeffs.det()-(t**5-1)**2/t**5)
    contact = {key: value.subs(t, 1) if hasattr(value, "subs") else value
               for key, value in line.items()}
    for key, coef in zip(X, [3, -4, 3, -1, 1]):
        check(diff(f, key).subs(contact)-coef*u**4)
    H = hessian(f, X).subs(contact).subs(u, 1)
    I = [0, 1, 2, 4]
    assert H.rank() == 4 and H.extract(I, I).det() == 80
    print("Contact lines: determinant, Gauss map and Hessian checked.")

    # Slice tangent to Sigma along a generator, and the residue in V'.
    check(Q.subs({y: 1, z: 2*t-t**2*x})+(t*x-1)**2)
    check(f.subs(y, 1)-(-x*A**2+S*Q*A+Q**3).subs(y, 1))
    m, n, q, s = symbols("m n q s")
    a0 = m*v+n
    b0 = s*q-x*a0
    check(diff(a0, v)*b0-diff(b0, v)*a0-m*s*q)
    print("Ruling: transverse square and nonconstant residue ratio checked.")

    # Hyperplane tangent at the double locus: cubic and quartic terms.
    dx, dz, dw = symbols("dx dz dw")
    dj = -2*dx/t-(3*t**2-w)*dz+t*dw
    H = {y: 1, x: 1/t+u*dx, z: t+u*dz, w: w+u*dw,
         j: -t**-2-t*(t**2-w)+u*dj}
    dQ = t*dx+dz/t
    A2 = dx**2+3*t*dz**2-dw*dz
    check(A.subs(H, simultaneous=True).expand().coeff(u, 1))
    check(A.subs(H, simultaneous=True).expand().coeff(u, 2)-A2)
    check(f.subs(H, simultaneous=True).expand().coeff(u, 3)-dQ*((t**2-w)*A2+dQ**2))
    quartic = f.subs(H, simultaneous=True).expand().coeff(u, 4)
    check((quartic+A2**2/t).subs({w: t**2, dx: -dz/t**2}))
    check(hessian(A2.subs(dx, -dz/t**2), [dz, dw]).det()+1)
    end = f.subs({x: u*x, y: u*y, z: u*z, w: 1, j: u*j}).expand()
    check(end.coeff(u, 3)+y**2*z)
    check(end.coeff(u, 4)-(j*x*y*z+j*y**3+x**3*z+x**2*y**2+2*y*z**3))
    print("Point: cubic, quartic and restricted binary quadratic checked.")


if __name__ == "__main__":
    main()
