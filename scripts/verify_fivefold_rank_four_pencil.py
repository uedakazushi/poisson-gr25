"""Central linear pencils on Y5, by exact coefficient comparison over Q."""
from functools import lru_cache
from itertools import combinations
import sympy as s

a,b,d,g,h = s.symbols('a b d g h')
A,B,C,D,E,F = params = s.symbols('A B C D E F')
p = s.Matrix([a*d-b**2,a,b,d,1,b*g-a*h,d*g-b*h,g,h])
T = s.Matrix.hstack(p,p.jacobian([a,b,d,g,h])).T
aux = s.symbols('y:6')


def pencil(isotropic):
    return ({7:1,0:A,3:B}, {8:1,0:C,1:D,2:E,3:F} if isotropic else
                          {6:1,0:C,1:D,3:E,4:F})


@lru_cache(None)
def minor(J):
    return s.expand(T[:,list(J)].det())


def evaluate(J):
    if len(set(J)) < 6:
        return 0
    sign = (-1)**sum(i>j for k,i in enumerate(J) for j in J[k+1:])
    return sign*minor(tuple(sorted(J)))


def build(isotropic):
    r,t = pencil(isotropic)
    remaining = sorted(set(range(9))-{7,8 if isotropic else 6})
    indices = sorted(combinations(remaining,4),key=lambda J:-sum(i>=5 for i in J))

    def coefficients(z):
        return s.Poly(z,g,h,a,b,d).as_dict()

    forms = [coefficients(sum(v*w*evaluate((i,j)+J)
                              for i,v in r.items() for j,w in t.items()))
             for J in indices]
    ell = sum(v*p[i] for i,v in r.items())
    m = sum(w*p[j] for j,w in t.items())
    forms += [coefficients(ell**2),coefficients(ell*m),coefficients(m**2)]
    keys = sorted(set.union(*(set(M) for M in forms)))
    assert max(k[0]+k[1] for k in keys) == 2
    M = s.Matrix([[v.get(k,0) for v in forms] for k in keys])
    return indices,[M[[i for i,k in enumerate(keys) if k[0]+k[1]==j],:] for j in range(3)]


def eliminate(rows, first, last, expected):
    """Only invert constant matrices; all remaining equations are kept."""
    part = rows[:,first:last]
    assert not part.free_symbols
    pivot_rows = list(part.T.rref()[1])
    pivot_cols = [k+first for k in part.rref()[1]]
    assert len(pivot_rows) == len(pivot_cols) == expected
    return pivot_cols, rows[pivot_rows,pivot_cols].inv()*rows[pivot_rows,:]


def reduce_linear(isotropic):
    indices,rows = build(isotropic)
    v = s.zeros(38,1)
    # entries 35, 36 and 37 are the right hand sides for a square, a product and the other square
    v[35],v[36],v[37] = s.symbols('r t w')
    blocks = []
    for j,i,k,rank in [(2,0,10,10),(1,10,30,14 if isotropic else 16),(0,30,35,5)]:
        cols,rule = eliminate(rows[j],i,k,rank)
        assert not any(rows[j][:,k:35])
        blocks.append((cols,rule))
        for u in range(j+1):
            rows[u] = (rows[u]-rows[u][:,cols]*rule).applyfunc(s.expand)
        if j:
            assert not any(rows[j])
    free = [i for i in range(10,30) if i not in blocks[1][0]]
    for i,t in zip(free,aux):
        v[i] = t
    for cols,rule in reversed(blocks):
        replacement = -rule*v
        for j,f in zip(cols,replacement):
            v[j] = s.expand(f)
    return indices,v,rows[0]*v


def verify(isotropic):
    indices,v,q = reduce_linear(isotropic)
    for square in (True,False):
        norm = {v[35]: -int(square), v[36]: -int(not square),v[37]:0}
        residual = [s.expand(z.xreplace(norm)) for z in q]
        print('isotropic',isotropic,'square',square,'different residuals',
              len(set(residual)-{0}))
        if isotropic:
            y = aux[1]
            if square:
                # A = 0, then C != 0 forces B = 0.
                assert -A**2 in residual
                residual = [s.expand(z.subs(A,0)) for z in residual]
                assert -3*B*C-C*y in residual
                assert -9*B**2/2+B*y/2 in residual
            else:
                assert -A*C in residual
                assert -2*A*F-A*y-3*B*C in residual
                assert 3*A*D-2*C*E-C*aux[0] in residual
            normal = dict(zip(params,[0,0,1,0,0,0]))
            eq = [z.xreplace(normal) for z in residual]
            assert s.linsolve(eq,*aux) == s.FiniteSet((0,)*6)
            z0 = v.xreplace(norm).xreplace(normal).subs(dict.fromkeys(aux,0))
            result = {J:w for J,w in zip(indices,z0) if w}
            expected = ({(1,4,5,6):-1,(0,1,2,5):1} if square else
                        {(2,4,5,6):-1,(0,1,2,6):-3,(0,1,3,5):2})
            assert result == expected
            continue
        H = s.groebner(residual,*aux[:4],*params,order='grevlex',domain=s.QQ)
        for z in [A*E-B*C,A*F-B*D]+([] if square else [C*F-D*E]):
            assert H.reduce(s.expand(z**2))[1] == 0
        if square:
            normal = dict(zip(params,[0,0,1,0,0,1]))
            eq = [z.xreplace(normal) for z in residual]
            assert s.linsolve(eq,*aux[:4]) == s.FiniteSet((-1,0,0,0))
            z0 = v.xreplace(norm).xreplace(normal).subs(dict(zip(aux,[-1,0,0,0])))
            result = {J:w for J,w in zip(indices,z0) if w}
            assert result == {(1,4,5,8):1,(0,1,2,5):-1,(1,2,4,5):-1}
    if isotropic:
        r,t,w = s.symbols('R T W')
        for E0 in [0,1]:
            ns = dict(zip(params,[0,0,0,0,E0,1])) | {v[35]:-r,v[36]:-t,v[37]:-w}
            rows = [s.expand(z.xreplace(ns)) for z in q]
            zeros = [w,r,t,aux[0],aux[1]] if E0 else [w,aux[0]+5*r,aux[1]-t]
            def rank(eq):
                return s.linear_eq_to_matrix(eq,[r,t,w,*aux])[0].rank()
            assert rank(rows)==len(zeros)==rank(rows+zeros)
            if not E0:
                v0 = v.xreplace(ns).subs({w:0,aux[0]:-5*r,aux[1]:t})
                y,z,k,l = aux[2:]
                expected = {(1,4,5,6):-r,(2,4,5,6):-t,(0,1,4,6):2*r,
                            (0,2,4,5):-4*r,(1,2,3,5):-5*r,(1,2,3,6):t,
                            (1,2,4,5):y,(1,2,4,6):z,(1,3,4,5):z,
                            (1,3,4,6):k,(2,3,4,5):k,(2,3,4,6):l,
                            (0,1,2,3):-4*r,(0,1,2,4):y,(0,1,3,4):z/2}
                assert {J:val for J,val in zip(indices,v0) if val}==expected
    else:
        normal = {B:0,E:0,F:0}
        for square in (True,False):
            ns = normal | {v[35]: -int(square),v[36]: -int(not square),v[37]:0}
            residual = [s.expand(z.xreplace(ns)) for z in q]
            H = s.groebner(residual,*aux[:4],A,C,D,order='grevlex',domain=s.QQ)
            for z in [A,C,D]:
                for y in aux[2:4]:
                    assert H.reduce(z*y)[1]==0
            if square:
                assert H.reduce(A*(aux[1]+A))[1]==0
                assert H.reduce(C*(aux[1]+A))[1]==0
                assert H.reduce(-3*A*D-C**2+D*aux[1])[1]==0
            else:
                assert H.reduce(C*aux[1]-4*A*D)[1]==0
            # Record the coefficients used in the contraction test.
            T0 = dict(zip(indices, v.xreplace(ns).subs({aux[2]:0,aux[3]:0})))
            y = aux[1]
            expected = {(0,1,2,5):aux[0],(1,2,3,5):y}
            if square:
                expected.update({(1,4,5,8):1,(0,1,2,8):4*A-y,(0,2,4,5):3*A-y,
                                 (1,2,4,5):-C})
            else:
                expected.update({(0,4,5,8):s.Rational(1,2),(1,3,5,8):s.Rational(1,2),
                                 (0,1,2,8):3*C/2-y,(0,2,3,5):3*A/2,
                                 (0,2,4,5):C/2-y,(1,2,4,5):3*D/2})
            assert {J:z for J,z in T0.items() if z} == expected
    # Explicit solutions: T = +/-145i, where i is the second free vertical index.
    for D0 in [0,1]:
        r0,t0 = pencil(isotropic)
        H = (1,4,5,6 if isotropic else 8)
        val = sum(z*u*evaluate((i,j)+H) for i,z in r0.items() for j,u in t0.items())
        assert s.expand(val.subs(dict(zip(params,[0,0,0,D0,0,0]))) -
                        (-1 if isotropic else 1)*g**2) == 0
    print('all checks passed')


if __name__ == '__main__':
    verify(False)
    verify(True)
