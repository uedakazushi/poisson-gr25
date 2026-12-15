"""All extensions, including the scheme fibers, from the eight open orbits on planes 18 and 19."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
import json
import sympy as S
from sympy.matrices.normalforms import smith_normal_form

import polyvectors as P
import verify_fivefold_fixed_100 as F
import verify_fivefold_fixed_111 as Z
from verify_sixfold_cut_criterion import KERNEL, NAMES, action_matrix, combine, euler

DEST = Path(__file__).resolve().parents[1] / "certificates/sixfold_cut_fixed.json"
alpha = F.X[75]
ROOTS = [['-1','1'], ['-1','1/3'], ['0'], ['-5/7','-1/7'], ['-5/3','-1/3'],
         ['-7/2','1/2'], ['0'], ['0']]
SCALES = ['1','2/3',None,'2/7','2/3','2','1','I']


def rows():
    for k in F.K:
        yield F.point(k,S.sympify(F.GRAPHS[k]))
    for k in ['1.3','4.0']:
        sub = {Z.X[j]:S.Integer(j != 95) for j in (81,95,96,74)}
        yield {int(a):b for a,v in S.sympify(Z.GRAPHS[k]).items() if (b := v.xreplace(sub))}


def fiber(i, row):
    u, v = S.symbols('u v')
    L = [NAMES.index((2,2))]
    variables = [v]
    if i < 6:
        L.append(NAMES.index((0,3)))
        variables.append(u)
    M = action_matrix(row)
    assert M[:, L] == S.zeros(126,len(L))
    if i == 2:
        # A nonzero minor after specialization lower bounds the rank at both conjugates.
        a = finite_root()
        W = [dict() for _ in range(15)]
        for (s,j), c in M.subs(alpha,a).todok().items():
            W[j][s] = residue(c)
        assert P.rank_columns(W) == 13
    else:
        assert M.rank() == 15-len(L)
    y = combine((c,euler(j)) for j,c in row.items())
    for k,x in zip(L,variables):
        y = P.badd(y,KERNEL[k],x)
    eq = set(S.expand(a) for a in P.sparse_column(P.linearized(y,y)).values())
    if i == 2:
        variables.append(alpha)
        eq.add(F.rel(1))
    basis = list(S.groebner(eq,*variables,domain=S.QQ,order='lex'))
    if i == 2:
        assert basis == [v,u**2,alpha**2+alpha+S.Rational(1,3)]
    elif i < 6:
        assert basis == [v,S.expand(S.prod(u-S.Rational(a) for a in ROOTS[i]))]
    else:
        assert basis == [v]
    # The Pfaffian vanishes even on the nonreduced fiber.
    gb = S.groebner(basis,*variables,domain=S.QQ,order='lex')
    pf = P.bivector_pfaffian(y)
    infinitesimal = [S.expand(gb.reduce(S.expand(c))[1]) for c in pf.values()]
    assert not any(infinitesimal)
    points = [[{m:S.sympify(c).subs({u:S.Rational(r),v:0}) for m,c in f.items()} for f in y]
              for r in ROOTS[i]]
    return list(map(str,basis)), points, sum(bool(c) for c in infinitesimal)


def finite_root():
    return next(k for k in range(65521) if (3*k*k+3*k+1)%65521 == 0)


def residue(c):
    q = S.Rational(c)
    return int(q.p) * pow(int(q.q),-1,65521) % 65521


def matrix_unit(i,j):
    m = S.zeros(5)
    m[i,j] = 1
    if i == j:
        m[4,4] = -1
    return m


U = [matrix_unit(i,j) for i,j in P.labels]


@lru_cache(None)
def inverse():
    """Left inverse of the pair (chart action, Lie bracket)."""
    col = [P.sparse_column(t) for t in P.B]
    keys = {k:i for i,k in enumerate(sorted(set().union(*(v.keys() for v in col))))}
    A = S.SparseMatrix(len(keys),len(col),{(keys[k],j):c for j,d in enumerate(col) for k,c in d.items()})
    B = S.Matrix.hstack(*[(U[i]*U[j]-U[j]*U[i]).reshape(25,1) for i,j in P.gpairs])
    M = A.col_join(B)
    piv = M.T.to_DM().rref()[1]
    assert len(piv) == 276
    return keys, M, M[piv,:].inv(), piv


def canonical(x):
    keys, M, I, piv = inverse()
    A = S.SparseMatrix(len(keys)+25,1,{(keys[k],0):c for k,c in P.sparse_column(x).items() if c})
    y = I*A[piv,:]
    assert (M*y-A).applyfunc(S.expand) == S.zeros(M.rows,1)
    out = S.zeros(25)
    for c,(i,j) in zip(y,P.gpairs):
        if c:
            X = U[i].reshape(25,1)
            Y = U[j].reshape(25,1)
            out += c*(X*U[j].T.reshape(1,25)-Y*U[i].T.reshape(1,25))
    return out


def change(A,W):
    B = W.inv()
    return S.kronecker_product(B,W.T)*A*S.kronecker_product(W,B.T)


def weight(i,j):
    return tuple(int(t==i//5)-int(t==i%5)-int(t==j//5)+int(t==j%5) for t in range(5))


def characters(A):
    return sorted({w for i,j in A.todok() if any(w:=weight(i,j))})


def dot(a,b):
    return sum(i*j for i,j in zip(a,b))


def smith(chars):
    sm = smith_normal_form(S.Matrix([w[:4] for w in chars]),domain=S.ZZ)
    return [int(abs(sm[i,i])) for i in range(min(sm.shape)) if sm[i,i]]


FRAMES = {
    (0, 0): 'Matrix([[1, 0, 0, 0, 0], [0, 0, 18, 0, 9], [0, 0, -6, 0, -6], [0, 1, 0, 0, 0], [0, 0, 1, 1, 1]])',
    (0, 1): 'Matrix([[1, 0, 0, 0, 0], [0, 18, 0, 9, 0], [0, -6, 0, -6, 0], [0, 0, 0, 0, 1], [0, 1, 1, 1, 0]])',
    (1, 0): 'Matrix([[0, 0, 0, 1, 0], [-8/3, -2, -8, 0, 0], [8/3, 1, 8/3, 0, 0], [0, 0, 0, 0, 1], [1, 0, 1, 0, 0]])',
    (1, 1): 'Matrix([[1, 0, 0, 0, 0], [0, -8/3, -2, -8, 0], [0, 8/3, 1, 8/3, 0], [0, 0, 0, 0, 1], [0, 1, 0, 1, 0]])',
    (3, 0): 'Matrix([[1, 0, 0, 0, 0], [0, 0, -18/7, 0, 0], [0, 0, 12/7, -12/7, 0], [0, 1, 0, 0, 0], [0, 0, 1, 1, 1]])',
    (3, 1): 'Matrix([[1, 0, 0, 0, 0], [0, -18/7, 0, 0, 0], [0, 12/7, -12/7, 0, 0], [0, 0, 0, 0, 1], [0, 1, 1, 1, 0]])',
    (4, 0): 'Matrix([[1, 0, 0, 0, 0], [0, 0, 0, 0, 1], [0, 0, 0, -4/3, 0], [0, 1, 0, 0, 0], [0, 0, 1, 1, 0]])',
    (4, 1): 'Matrix([[1, 0, 0, 0, 0], [0, 0, 0, 1, 0], [0, 0, -4/3, 0, 0], [0, 0, 0, 0, 1], [0, 1, 1, 0, 0]])',
    (5, 0): 'Matrix([[0, 1, 0, 0, 0], [0, 0, 0, 0, 1], [-5/2, 0, 0, 3/2, 0], [0, 0, 1, 0, 0], [1, 0, 0, 1, 0]])',
    (5, 1): 'Matrix([[0, 0, 1, 0, 0], [0, 0, 0, 0, 1], [-5/2, 0, 0, 3/2, 0], [0, 1, 0, 0, 0], [1, 0, 0, 1, 0]])',
    (6, 0): 'Matrix([[1, 0, 1/2, 0, -1], [1, 0, 0, 0, 1], [0, 0, 1, 0, 0], [0, 1, 0, -1, 0], [0, 1, 0, 1, 0]])',
    (7, 0): 'Matrix([[1/2, I, 0, 0, -I], [0, 1, 0, 0, 1], [1, 0, 0, 0, 0], [0, 0, -I, I, 0], [0, 0, 1, 1, 0]])',
}

def nonzero(i,j,x):
    lam = S.sympify(SCALES[i])
    V = S.sympify(FRAMES[i,j])
    A = change(canonical(x),V).applyfunc(lambda c:S.cancel(c/lam))
    L = [6*k for k in range(5)]
    C = A.extract(L,L)
    D = A.as_mutable()
    for k in L:
        D[k,:] = S.zeros(1,25)
        D[:,k] = S.zeros(25,1)
    assert all(not A[k,s] and not A[s,k] for k in L for s in range(25) if s not in L)
    for s in range(25):
        a,b = divmod(s,5)
        if a != b:
            assert D[s,s] == S.Rational(5-2*((b-a)%5),5)
    ws = characters(A)
    positive = next(w for w in product(range(6),repeat=4) if all(dot(w,v)>0 for v in ws))
    snf = smith(ws)
    assert all(c==1 for c in snf) or (i,j,snf)==(5,0,[1,1,2])
    l = S.Symbol('l')
    q = C.charpoly(l).as_expr()
    a,b = q.coeff(l,3), q.coeff(l,1)
    assert S.expand(q-l**5-a*l**3-b*l)==0
    assert all(q.subs(l,S.Rational(j,5)) for j in [-3,-1,1,3])
    assert max(d for _,d in S.Poly(q,l).sqf_list()[1]) < 5
    changes = []
    for e,k in product((1,-1),range(5)):
        perm = [(e*t+k)%5 for t in range(5)]
        if e*C.extract(perm,perm)==C and sorted(tuple(v[z] for z in perm) for v in ws)==ws:
            changes.append([e,k])
    assert changes[0]==[1,0] and len(changes)==1+int(i in (0,5,6,7))
    return dict(frame=FRAMES[i,j], scale=str(lam), quartic=[str(a),str(b)], characters=ws,
                positive=list(positive)+[0], smith=snf, permutations=changes)


def nil(x):
    a = finite_root()
    y = [{m:residue(S.sympify(c).subs(alpha,a)) for m,c in f.items()} for f in x]
    cols = [P.sparse_column(P.lie_derivative(v,y)) for v in P.vectors]
    assert P.rank_columns(cols) == 23
    V = S.Matrix([[0,0,0,1,0],[3*alpha,0,0,0,-3-3*alpha],[1,0,0,0,1],
                  [0,0,1,0,0],[0,1,0,0,0]])
    assert S.gcd(V.det(),F.rel(1),alpha)==1
    # Common scalar denominator det(V)^2.
    W = V.adjugate()
    A = S.kronecker_product(W,V.T)*canonical(x)*S.kronecker_product(V,W.T)
    red = lambda c: S.rem(S.expand(c),F.rel(1),alpha)
    A = A.applyfunc(red)
    ws = characters(A)
    assert all(dot(w,[-6,-1,0,3,4])==5 for w in ws)
    assert smith(ws)==[1,1,1]
    perms = []
    for p in permutations(range(5)):
        if sorted(tuple(v[z] for z in p) for v in ws)!=ws:
            continue
        B = change(A,S.eye(5)[:,p])
        test = [(i,j) for i,j in A.todok() if weight(i,j)==(-1,1,0,0,0)]
        if all(not red(A[i,j]*B[k,l]-A[k,l]*B[i,j]) for i,j in test for k,l in test):
            perms.append(p)
    assert perms==[tuple(range(5))]
    return dict(family=nil_family(A),finite_root=a,frame=str(V),characters=ws,smith=smith(ws))


H = (-6,-1,0,3,4)
K = (0,0,1,-1,0)


def colmatrix(cols):
    d = [P.sparse_column(v) for v in cols]
    keys = {}
    return S.SparseMatrix(len(set().union(*(v.keys() for v in d))),len(d),
                          {(keys.setdefault(k,len(keys)),j):c for j,v in enumerate(d) for k,c in v.items()})


def torweight(k):
    a,b = P.gpairs[k]
    i,j = P.labels[a]
    c,d = P.labels[b]
    return tuple(int(t==i)-int(t==j)+int(t==c)-int(t==d) for t in range(5))


def weightbasis(m):
    L = [i for i in range(276) if (dot(torweight(i),H),dot(torweight(i),K))==(5-5*m,0)]
    return [L[j] for j in colmatrix([P.B[i] for i in L]).rref()[1]]


def nil_family(A):
    from flint import nmod_mat
    I,J,L = [weightbasis(j) for j in range(3)]
    assert (len(I),len(J),len(L)) == (16,18,16)
    basis = [canonical(P.B[i]) for i in I]
    M = S.Matrix.hstack(*(c.reshape(625,1) for c in basis))
    y = M.gauss_jordan_solve(A.reshape(625,1))[0]
    w = [torweight(i) for i in I]
    assert smith([w[j] for j in (0,1,7)]) == [1,1,1]
    s = S.Symbol('s')
    r = (2*s-7)/(2*s+8)
    f = S.Matrix([1,1,-S.Rational(2,3),(2*s+1)/3,-2*s/3,0,0,1,3*(r+1)/4,
                  -S.Rational(1,4),r,-S.Rational(1,4),-S.Rational(1,4),-s-S.Rational(1,2),s,0])
    Z = S.Matrix.hstack(*(S.Matrix(w[j]) for j in (0,1,7)))
    def normalize(y):
        z = []
        for v,c in zip(w,y):
            if not c:
                z.append(0)
                continue
            m,n,l = Z.gauss_jordan_solve(S.Matrix(v))[0]
            z.append(S.cancel(c/y[0]**m/y[1]**n/y[7]**l))
        return S.Matrix(z)
    def checkzero(c):
        a,b = S.cancel(c).as_numer_denom()
        return S.gcd(b,F.rel(1),alpha)==1 and not S.rem(a,F.rel(1),alpha)
    s0 = -15*alpha/2-4
    assert all(checkzero(c) for c in normalize(y)-f.subs(s,s0))
    G = change((M*f).reshape(25,25), S.eye(5)[:,[0,1,3,2,4]])
    yr = M.gauss_jordan_solve(G.reshape(625,1))[0]
    assert all(not S.cancel(c) for c in normalize(yr)-f.subs(s,-s-S.Rational(1,2)))
    poly = combine((S.cancel((2*s+8)*c),P.B[i]) for c,i in zip(f,I))
    assert all(not S.expand(c) for c in P.sparse_column(P.linearized(poly,poly)).values())
    assert all(not S.expand(c) for c in P.bivector_pfaffian(poly).values())
    Q = colmatrix([P.linearized(poly,P.B[i]) for i in J])
    assert Q.applyfunc(S.expand).to_DM().rank()==15

    p = 65521
    def mk(cols):
        D = colmatrix(cols)
        R = nmod_mat(*D.shape,p)
        for (i,j),c in D.todok().items():
            R[i,j] = int(c) % p
        return R
    a = int(((-15*finite_root()*pow(2,-1,p))-4)%p)
    def special(j):
        vals = [residue(c.diff(s,j).subs(s,a)) for c in f]
        return combine((c,P.B[i]) for c,i in zip(vals,I))
    g = special(0)
    full = P.rank_columns([P.sparse_column(P.linearized(g,b)) for b in P.B])
    orbit = [P.sparse_column(P.lie_derivative(v,g)) for v in P.vectors]
    assert P.rank_columns(orbit)==23 and P.rank_columns(orbit+[P.sparse_column(special(1))])==24
    C,k = mk([P.linearized(g,P.B[i]) for i in J]).nullspace()
    assert k==3 and full==227
    directions = [combine((int(C[i,j]),P.B[b]) for i,b in enumerate(J)) for j in range(k)]
    image = [P.linearized(g,P.B[i]) for i in L]
    assert mk(image).rank()==15
    # One Lie algebra orbit column of weight (-10,0) is nonzero.
    assert wt_root(0,4)==(-10,0)
    assert P.rank_columns([P.sparse_column(P.lie_derivative(P.vf(0,4),g))])==1
    assert mk(image+[P.linearized(v,v) for v in directions]).rank()==16
    return dict(basis=I, first=J, second=L,parameter=str(s0),special=a,
                orbit=23,with_parameter=24,full=full,blocks=[15,15,16])


def wt_root(i,j):
    return H[i]-H[j],K[i]-K[j]



def compute():
    data = []
    seen = set()
    for i,row in enumerate(rows()):
        key = [18,i] if i<6 else [19,i-6]
        basis,points,infinitesimal = fiber(i,row)
        for j,x in enumerate(points):
            if i == 2:
                result = nil(x)
            else:
                result = nonzero(i,j,x)
                key2 = tuple(result['quartic']) + (len(result['smith']),)
                assert key2 not in seen
                seen.add(key2)
            data.append(dict(key=key,z=ROOTS[i][j],basis=basis,infinitesimal=infinitesimal,result=result))
    return data


if __name__=='__main__':
    cli = ArgumentParser()
    cli.add_argument('--write', action='store_true')
    args = cli.parse_args()
    data = compute()
    txt = json.dumps(data,sort_keys=True,indent=2)+'\n'
    if args.write:
        DEST.write_text(txt)
    assert DEST.read_text()==txt
    print('OK: 8 fibers, 13 orbits')
