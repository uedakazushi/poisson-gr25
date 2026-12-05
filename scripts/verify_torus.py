#!/usr/bin/env python3
"""Exact certificate for the T-fixed Poisson scheme of Gr(2,5).

Run with Python 3 and SymPy 1.14.0 (the version used for verification). All computations use Q; no floating point,
random samples, numerical Groebner bases, or external algebra system.
The global exhaustion uses the representation-theoretic proposition in
the manuscript; this script verifies its zero-weight chart consequences.
"""
from itertools import combinations, permutations, product
import sympy as sp

z = sp.symbols("x3 y3 x4 y4 x5 y5")
Z = sp.Matrix(3, 2, z)
params = sp.symbols("a b c d e f")
a, b, c, d, e, f = params
ij4 = tuple(combinations(range(4), 2))


def vector_field(i, j):
    A = sp.zeros(5)
    A[i, j] = 1
    return list(A[2:, :2] + A[2:, 2:] * Z - Z * A[:2, :2]
                - Z * A[:2, 2:] * Z)


def wedge(u, v):
    return sp.Matrix(6, 6, lambda i, j: sp.expand(u[i]*v[j]-u[j]*v[i]))


def pfaffian(M):
    if M.rows == 0:
        return sp.Integer(1)
    ans = 0
    for j in range(1, M.rows):
        rest = [i for i in range(M.rows) if i not in (0, j)]
        ans += (-1)**(j+1)*M[0, j]*pfaffian(M.extract(rest, rest))
    return sp.expand(ans)


def chart_bivector(coefficients):
    result = sp.zeros(6)
    for t, (i, j) in zip(coefficients, ij4):
        result += t*wedge(vector_field(i,j), vector_field(j,i))
    return result


def jacobi_coefficients(M):
    coefficients = []
    for i,j,k in combinations(range(6),3):
        J = sp.expand(sum(M[i,l]*sp.diff(M[j,k],z[l])
                          + M[j,l]*sp.diff(M[k,i],z[l])
                          + M[k,l]*sp.diff(M[i,j],z[l])
                          for l in range(6)))
        coefficients.extend(q for q in sp.Poly(J,*z).coeffs() if q)
    return coefficients


def coefficient_matrix(polynomials):
    monomials = [params[i]*params[j] for i in range(6) for j in range(i,6)]
    return sp.Matrix([[sp.Poly(p,*params).coeff_monomial(m)
                       for m in monomials] for p in polynomials])


def main():
    # The four diagonal adjoint-kernel relations.
    for k in range(4):
        zero = sp.zeros(6)
        for i,j in combinations(range(5),2):
            t = int(i==k)-int(j==k)
            zero += t*wedge(vector_field(i,j),vector_field(j,i))
        assert all(sp.expand(v)==0 for v in zero)

    P = chart_bivector(params)
    q = [a*a-f*f, b*b-f*f, c*c-f*f, d*d-f*f, e*e-f*f,
         a*b-a*d+b*d-f*f, a*c-a*e+c*e-f*f,
         b*c-b*f+c*f-f*f, d*e-d*f+e*f-f*f]
    jac = jacobi_coefficients(P)
    J, Q = coefficient_matrix(jac), coefficient_matrix(q)
    assert J.rank()==Q.rank()==J.col_join(Q).rank()==9

    # Equality of the quadratic spans proves equality of the Jacobi ideals.
    gb = sp.groebner(q,*params,order="lex")
    assert set(g.as_expr() for g in gb.polys)==set(q)
    expected_leading = {
        (2,0,0,0,0,0),(1,1,0,0,0,0),(1,0,1,0,0,0),
        (0,2,0,0,0,0),(0,1,1,0,0,0),(0,0,2,0,0,0),
        (0,0,0,2,0,0),(0,0,0,1,1,0),(0,0,0,0,2,0)
    }
    assert {g.LM().exponents for g in gb.polys}==expected_leading

    # f=1 gives twelve reduced points; their orders are transitive tournaments.
    signs = set()
    for entries in product((-1,1),repeat=5):
        v = entries+(1,)
        if all(g.subs(dict(zip(params,v)))==0 for g in q):
            signs.add(v)
    assert len(signs)==12
    order_lines = set()
    for order in permutations(range(4)):
        position = {v:i for i,v in enumerate(order)}
        v = tuple(1 if position[i]<position[j] else -1 for i,j in ij4)
        order_lines.add(tuple(x*v[-1] for x in v))
    assert order_lines==signs

    # Permutations of five labels have a dihedral stabilizer on the standard line.
    line_counts = {v:0 for v in signs}
    for order in permutations(range(5)):
        position = {v:i for i,v in enumerate(order)}
        def coef(i,j):
            return 1 if position[i]<position[j] else -1
        v = tuple(coef(i,j)-coef(i,4)+coef(j,4) for i,j in ij4)
        assert all(x in (-1,1) for x in v)
        line_counts[tuple(x*v[-1] for x in v)] += 1
    assert set(line_counts.values())=={10}

    s = sp.symbols("s12 s13 s14 s23 s24 s34")
    t = sp.symbols("t")
    H = [[u-v for u,v in zip(vector_field(i,i),vector_field(4,4))]
         for i in range(4)]
    std = chart_bivector((1,)*6)
    M = t*std
    for u,(i,j) in zip(s,ij4):
        M += u*wedge(H[i],H[j])
    s12,s13,s14,s23,s24,s34 = s
    discr = t*t+t*(s12+3*s13+s14+3*s23+3*s24+s34) \
            -5*(s12*s34-s13*s24+s14*s23)
    F = z[0]*z[5]*(z[0]*z[3]-z[2]*z[1])*(z[2]*z[5]-z[4]*z[3])
    assert sp.expand(pfaffian(M)-2*t*discr*F)==0

    star = tuple(sp.Rational(i,5) for i in (1,-3,3,1,-3,1))
    shifted = [u-t*v for u,v in zip(s,star)]
    assert sp.expand(discr+5*(shifted[0]*shifted[5]
                   -shifted[1]*shifted[4]+shifted[2]*shifted[3]))==0
    P0 = M.subs({t:1,**dict(zip(s,star))})
    assert P0 != sp.zeros(6)
    for I in combinations(range(6),4):
        assert pfaffian(P0.extract(I,I))==0
    casimirs = [z[0],z[5],z[0]*z[3]-z[2]*z[1],z[2]*z[5]-z[4]*z[3]]
    for v in casimirs:
        assert all(sp.expand(w)==0 for w in P0*sp.Matrix([sp.diff(v,x) for x in z]))
    # A single exact point certifies generic transversality of im(P0) and T-orbits.
    point = dict(zip(z,(1,2,3,5,7,11)))
    Hmat = sp.Matrix.hstack(*(sp.Matrix(v) for v in H))
    assert Hmat.subs(point).rank()==4
    assert P0.subs(point).rank()==2
    assert Hmat.row_join(P0).subs(point).rank()==6

    # Exact normalization of the cyclic Gaussian point.
    fs = [sp.Integer(1),-z[0],casimirs[2],casimirs[3],z[5]]
    for i,j in combinations(range(6),2):
        complement = [k for k in range(6) if k not in (i,j)]
        jet = sp.Matrix([[v]+[sp.diff(v,z[k]) for k in complement] for v in fs])
        gaussian_entry = sp.expand((-1)**(i+j-1)*jet.det())
        assert sp.expand(2*gaussian_entry-P0[i,j])==0

    # Off-diagonal Lie derivatives are nonzero in twenty distinct root weights.
    # Their exact coefficient rank also checks the 20-dimensional PGL5 orbit.
    columns=[]
    for p in range(5):
        for q0 in range(5):
            if p==q0:
                continue
            v = vector_field(p,q0)
            column={}
            for i,j in combinations(range(6),2):
                derivative=sp.expand(sum(v[l]*sp.diff(P0[i,j],z[l])
                              -P0[l,j]*sp.diff(v[i],z[l])
                              -P0[i,l]*sp.diff(v[j],z[l]) for l in range(6)))
                for monomial,coefficient in sp.Poly(derivative,*z).terms():
                    if coefficient:
                        column[(i,j,monomial)]=coefficient
            columns.append(column)
    keys=sorted(set().union(*(set(column) for column in columns)))
    assert sp.Matrix([[column.get(k,0) for column in columns] for k in keys]).rank()==20
    print("PASS: kernel relations; Jacobi ideal = 9 displayed quadrics;")
    print("      lex Groebner basis; 12 reduced line branches; S5 stabilizer order 10;")
    print("      cubic Pfaffian; shifted-Pfaffian rank stratification; 4 rational Casimirs.")
    print("      cyclic Gaussian point = pi_star/2; PGL5 orbit dimension = 20.")
    print("Arithmetic: rational exact. Global exhaustion: manuscript representation proof.")


if __name__ == "__main__":
    main()
