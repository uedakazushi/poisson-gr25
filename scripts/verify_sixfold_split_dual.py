"""Exact function-field checks for the dual projective model of the quintic.

All calculations use rational functions of independent coefficients.
They check polynomial identities, not the existence of a solution of (*).
"""
from sympy import Matrix, cancel, diff, symbols


def check(expr):
    assert cancel(expr) == 0, expr


def main():
    assert __debug__
    x, y, z, w, j, t, w0 = symbols("x y z w j t w0")
    a, b, c, d = symbols("a b c d", nonzero=True)
    ell = 1/a
    G = t**4+d*t**3+c*t**2+b*t+a
    H = t*(t-ell)
    P = G+a*H*t**3
    Q = x*z-y**2
    R = x**2+j*y
    S = z**2-w*y
    A = y*R+z*S
    B = -x*R-y*S
    f = cancel((A*B+Q**3)/y)
    assert f.as_numer_denom()[1] == 1
    check(f.subs(y, 0)-(w*x**3*z-j*x*z**3-x**5-z**5))
    check(x*A+y*B-Q*S)
    check(z*B+y*A+Q*R)
    jac = Matrix([A, B]).jacobian([j, w])
    check(jac.det()+y**2*Q)
    print("Dual hypersurface and the two syzygies verified.")

    U = -(-w0*y*(z-ell*y)+a*x*x*y+b*x*y*y+c*y**3+d*y**2*z+a*z**3)
    V = -(w0*y*(y-ell*x)-a*x**3-b*x*x*y-c*x*y*y-d*y**3-a*y*z**2)+d*y*Q
    cone = {x: 1, y: t, z: t**2}
    check(U.subs(cone)-t*(w0*H-P))
    check(V.subs(cone)+(w0*H-P))
    C = {**cone, w0: P/H}
    for u in [x, y, z, w0]:
        check((diff(U, u)+t*diff(V, u)-t*G/H*diff(Q, u)).subs(C))
    section = {j: (b*x+c*y+d*z+w)/a}
    check(U.subs(w0, a*w)+a*A.subs(section))
    check(V.subs(w0, a*w)+a*B.subs(section))
    check(S.subs({**cone, w: ell*P/H})+ell*G/(t-ell))
    print("Cone, first derivatives, and projected cubics verified.")

    # Coefficients of d log t_i from differentiating G(t_i) = 0.
    grad = Matrix([b/a, c/a, d/a, 1/a]).jacobian([a, b, c, d])
    cov = -a*Matrix([[1, t, t**2, t**3]])*grad
    expected = Matrix([[-1/t+G/(a*t), -1, -t, -t**2]])
    for value in cov-expected:
        check(value)
    # The horizontal variation annihilates the direction of the quintic.
    X, Y, Z, W = symbols("X Y Z W")
    direction = Matrix([H, H*t, H*t**2, ell*P])
    rate = Matrix([-a*W, X-b*W, Y-c*W, Z-d*W])
    deriv = direction.jacobian([a, b, c, d])*rate
    constraint = {X: -t*Y-t**2*Z-ell*P*W/H}
    for value in deriv+ell*t*W/H*direction:
        check(value.subs(constraint))
    print("Coframe and horizontal derivative verified.")


if __name__ == "__main__":
    main()
