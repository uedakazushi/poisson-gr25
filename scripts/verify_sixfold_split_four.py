"""Check the identities used for the two remaining quartic directions."""
import sympy as sp


def third_row():
    x, y, z = sp.symbols("x y z")
    plus, minus = z-x*y, z+x*y
    def dlog(f):
        return sp.Matrix([sp.diff(f, t)/f for t in (x, y, z)])
    def wedge(a, b):
        return a*b.T - b*a.T
    p, m = dlog(plus), dlog(minus)
    diff = wedge(p-m, dlog(x)+dlog(y))-wedge(p, m)
    assert diff.applyfunc(sp.cancel) == sp.zeros(3)


def sixth_row():
    x = sp.symbols("x:4")
    s = sp.symbols("s:4")
    a = sp.symbols("a:4")
    b = sp.symbols("b:4")
    c, d, mu, L = sp.symbols("c d mu L")
    A = x[0]*x[2]-x[1]**2
    B = x[1]*x[3]-x[2]**2
    C = x[0]*x[3]-x[1]*x[2]
    assert sp.expand(x[2]*C-x[1]*B-x[3]*A) == 0
    assert sp.expand(x[1]*C-x[2]*A-x[0]*B) == 0
    velocity = [L*y + i*A+j*B+k*C
                for y, i, j, k in zip(x, a, b, (c, 0, 0, d))]
    def deriv(F):
        return sum(sp.diff(F, z)*v for z, v in zip(x, velocity))
    quintic = x[1]*A**2-sum(y*t for y, t in zip(x, s))*A*B+x[2]*B**2
    eq = sp.Poly(B*deriv(A)-A*deriv(B)-mu*quintic, *x)
    unknown = (*a, *b, c, d)
    solution, = sp.solve(eq.coeffs(), unknown, dict=True)
    assert all(v in solution for v in unknown)
    assert solution == {
        a[0]: -mu*s[2], a[1]: 0, a[2]: mu*s[0], a[3]: -mu,
        b[0]: mu, b[1]: -mu*s[3], b[2]: 0, b[3]: mu*s[1],
        c: -2*mu*s[3], d: 2*mu*s[0],
    }
    w, t = sp.symbols("w t")
    on_line = {x[1]: 0, x[2]: 0, x[3]: x[0]*w}
    dw = deriv(x[3]/x[0]).subs(solution).subs(on_line)
    assert sp.simplify(dw-2*mu*x[0]*w*(s[0]+w*s[3])) == 0
    on_cubic = {y: t**i for i, y in enumerate(x)}
    assert A.subs(on_cubic) == B.subs(on_cubic) == 0
    assert all(sp.expand((v-L*y).subs(on_cubic)) == 0
               for v, y in zip(velocity, x))


if __name__ == "__main__":
    assert __debug__
    third_row()
    sixth_row()
    print("Local residue and moving frame identities verified.")
