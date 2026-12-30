"""Linear and quadratic certificates for two central sections of the fivefold.
Run with Python 3, SymPy and python-flint. All calculations are over Q.
"""
from itertools import combinations, product
from random import Random
from flint import fmpz_mat
import sympy as s

I = range(9)
C = {k: list(combinations(I, k)) for k in range(2, 7)}
a, b, d, g, h = s.symbols('a b d g h')
u = a*d-b**2
P = s.Matrix([u,a,b,d,1,b*g-a*h,d*g-b*h,g,h])
x = s.symbols('x:29')

def exterior(form, i):
    out = {}
    for indices, coeff in form.items():
        if i not in indices:
            key = tuple(sorted(indices+(i,)))
            out[key] = coeff*(-1)**sum(j > i for j in indices)
    return out

def linear_checks():
    # Sampling gives lower bounds for linear ranks and hence upper bounds for kernels.
    rng = Random(47)
    M = s.Matrix.hstack(P, P.jacobian([a,b,d,g,h])).T
    rows5, rows6 = [], []
    for _ in range(68):
        A = M.subs({v:rng.randrange(-4,5) for v in [a,b,d,g,h]}).tolist()
        for n, rows in [(5,rows5),(6,rows6)]:
            for B in combinations(A,n):
                rows.append([fmpz_mat([[int(w[i]) for i in J] for w in B]).det() for J in C[n]])
    F = fmpz_mat(rows5)
    assert F.rank() == 111
    def restriction(i):
        return F*fmpz_mat([[exterior({J:1}, i).get(H,0) for J in C[4]] for H in C[5]])
    assert restriction(5).rank() == 70
    assert restriction(2).rank() == 69
    for i in [1,2]:
        R = fmpz_mat(restriction(4).tolist()+restriction(i).tolist())
        basis = central_basis(i)
        B = fmpz_mat([[col.get(J,0) for col in basis] for J in C[4]])
        assert not (R*B).rank() and B.rank() == len(basis) == 126-R.rank()
    T = fmpz_mat(rows6)
    assert T.rank() == 40
    # Dualize six-forms to trivectors.
    def dual(m):
        return [(-1)**(sum(J)-3)*m.get(tuple(j for j in I if j not in J),0) for J in C[6]]
    def check(forms, bound, survivors):
        M = fmpz_mat([dual(v) for v in forms]).transpose()
        N = fmpz_mat([dual(v) for v in survivors]).transpose() if survivors else None
        assert (T*M).rank() == bound
        if survivors:
            assert N.rank() == len(survivors) and (T*N).rank() == 0
    for z in [(2,), (0,8)]:
        def join(J):
            return {k:w for i in z for k,w in exterior({J:1},i).items()}
        check([join(J) for J in C[2] if z[0] not in J],27,
              [dict(join((5,8))) | {key:-v for key,v in join((6,7)).items()}])
    for D, rank, ker in [((1,2,3),12,[]), ((0,1,3),10,[(0,1,5),(0,3,6)])]:
        check([{J+(v,):1} for J in combinations(D,2) for v in range(5,9)],rank,
              [{J:1} for J in ker])
    print('sample ranks: 111, 70, 69, 97, 103, 40, 27, 27, 12, 10')

def central_basis(i):
    # The first 21 columns are all ordinary exterior multiples.
    B = [{J:-1} for J in C[4] if i in J and 4 in J]
    # Columns 21 onwards. Each string is an increasing exterior index.
    if i == 2:
        extra = [{'0123':-1}, {'0134':-1}]
    else:
        extra = [
            {'0123':-1},
            {'0128':2,'0137':-1,'1235':2},
            {'0178':-1,'1258':3,'1267':-1,'1357':-1},
            {'0234':1},
            {'0138':-1,'0237':2,'0246':-2,'0345':1,'1236':-2},
            {'0248':2,'0347':-1,'2345':-2},
            {'0278':1,'0458':-1,'0467':1,'1268':-1,'1358':-1,
             '1367':1,'2357':1,'2456':-1},
            {'0478':1,'2458':3,'2467':-1,'3457':-1},
        ]
    return B + [{tuple(map(int,j)):v for j,v in col.items()} for col in extra]

def coefficients(i):
    cols = central_basis(i)
    y = [a,b,d,g,h]
    t = y.pop(i-1)
    M = s.Matrix.hstack(P, P.jacobian([t]+y)).T
    G = s.zeros(4)
    for j,k in combinations(range(4),2):
        v = 0
        for r,col in enumerate(cols):
            v += x[r]*sum(c*M[[0,1,j+2,k+2],list(J)].det() for J,c in col.items())
        G[j,k] = s.expand(v)
        G[k,j] = -G[j,k]
    pf = s.Poly(G[0,1]*G[2,3]-G[0,2]*G[1,3]+G[0,3]*G[1,2],g,h,a,b,d)
    R = [[val for (m,n,*_),val in pf.terms() if m+n==j] for j in range(3)]
    return G,R

def test_top(G,R):
    X = [x[i] for i in [15,16,17,18,19,20,23,27,28]]
    assert s.expand(G[2,3] - ((x[15]+x[23])*u+x[16]*a+(x[17]+x[18])*b+
                            (x[19]-x[28])*d+x[20])) == 0
    # Prove containment in each finite list using products of linear equations.
    for D, choices in [
        (4*u, [(3,0,0,0,0,0,1,0,0),(4,0,0,0,0,0,0,0,0)]),
        (u+1, [(1,0,1,-1,0,1,0,0,0),(1,0,-1,1,0,1,0,0,0)]),
        (b, [(0,0,1,0,0,0,0,0,0),(0,0,0,1,0,0,0,0,0)]),
        (1, [(0,0,0,0,0,1,0,0,0)])]:
        H = s.groebner(R[2]+s.Poly(G[2,3]-D,a,b,d).coeffs(),*X,domain=s.QQ)
        for coords in product(range(9),repeat=len(choices)):
            v = s.prod(X[j]-t[j] for j,t in zip(coords,choices))
            assert H.reduce(s.expand(v**4))[1] == 0

def eliminate(Q, variables):
    B,w = s.linear_eq_to_matrix(Q,variables)
    assert not B.free_symbols
    _, J = B.rref()
    _, K = B.T.rref()
    V = [v if j not in J else 0 for j,v in enumerate(variables)]
    ans = B[list(K),list(J)].inv()*(w-B*s.Matrix(V))[list(K),:]
    sub = dict(zip([variables[j] for j in J],ans))
    return sub,[s.expand(q.xreplace(sub)) for q in Q if s.expand(q.xreplace(sub)) != 0]

def test_case(i,G,R,idx,top):
    Z = [15,16,17,18,19,20,23,27,28] if i == 1 else list(range(15,21))
    Y = [0,1,6,21,24] if i == 1 else [0,1,6,21,22]
    M = [j for j in range(29 if i == 1 else 23) if j not in Z+Y]
    sub = dict(zip([x[j] for j in Z],top))
    assert all(q.xreplace(sub)==0 for q in R[2])
    lin=[q.xreplace(sub) for q in R[1]]
    variables=sorted([x[j] for j in M],key=str)
    s1,Q = eliminate(lin,variables)
    assert not Q
    sub.update(s1)
    s0,Q = eliminate([q.xreplace(sub) for q in R[0]], [x[j] for j in Y])
    assert len(s0) == 5
    sub.update(s0)
    print('pair',i,'case',idx,'mixed rank',len(s1),'horizontal rank',len(s0))
    def tangent(field, zero=()):
        Z0 = dict.fromkeys([x[j] for j in zero],0)
        v = s.Matrix(field).xreplace(sub).xreplace(Z0)
        assert all(s.expand(w)==0 for w in G.xreplace(sub).xreplace(Z0)*v)
        # Verify that the field extends to a projective linear field.
        variables = [a,b,d,g,h]
        variables.pop(i-1)
        for value in P.jacobian(variables)*v:
            f = s.Poly(value,a,b,d,g,h)
            top = (f.coeff_monomial(a*d)*u + f.coeff_monomial(b*g)*P[5]
                   + f.coeff_monomial(d*g)*P[6])
            assert s.Poly(value-top,a,b,d,g,h).total_degree() <= 1
    def ordinary(zero=()):
        Z0 = dict.fromkeys([x[j] for j in zero],0)
        assert all(s.expand(s.sympify(x[j].xreplace(sub)).xreplace(Z0))==0
                   for j in range(21,29 if i == 1 else 23))
    def follows(*equations):
        H = s.groebner(Q,*x,domain=s.QQ)
        assert all(H.reduce(s.expand(v.xreplace(sub)**3))[1]==0 for v in equations)
    if (i,idx) == (1,0):
        tangent([a,2*b,x[3]*a/3,g+x[3]*b/3-x[8]/4])
    elif (i,idx) == (1,6):
        follows(x[26]**2,x[8]*x[5],(x[8]*x[4])**2)
        ordinary([8,26])
        tangent([0,1,x[14]-x[8]*a,-x[13]-x[8]*b],[4,5,26])
    elif (i,idx) == (2,0):
        follows(*(x[k]*x[j] for k in [4,5] for j in [7,12]))
        ordinary([7,12])
        tangent([1,0,-x[10]+x[7]*a,x[9]+x[7]*b],[4,5])
    elif (i,idx) == (2,1):
        follows(x[13]*x[8],x[13]*x[10])
        ordinary([13])
        tangent([1,0,-x[5]+x[3]*b,x[3]*d],[8,10])
    else:
        ordinary()

def main():
    linear_checks()
    for i,cases in [(1,[(3,0,0,0,0,0,1,0,0),(4,0,0,0,0,0,0,0,0),
                       (1,0,1,-1,0,1,0,0,0),(1,0,-1,1,0,1,0,0,0),
                       (0,0,1,0,0,0,0,0,0),(0,0,0,1,0,0,0,0,0),
                       (0,0,0,0,0,1,0,0,0)]),
                    (2,[(0,0,0,0,0,1),(0,0,0,0,1,0),
                        (0,0,0,1,0,0),(0,0,0,1,1,0)])]:
        G,R = coefficients(i)
        if i == 1:
            test_top(G,R)
        for j,t in enumerate(cases):
            test_case(i,G,R,j,t)

if __name__ == '__main__':
    main()
