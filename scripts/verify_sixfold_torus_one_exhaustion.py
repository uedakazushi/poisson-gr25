#!/usr/bin/env python3
"""Exhaust the two-torus components with exactly one root direction."""
from pathlib import Path
from functools import lru_cache
import json
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
import verify_nonreduced_component as NR
import sympy as S
import polyvectors as P
import verify_sixfold_torus_one_root as O
import verify_sixfold_torus_nonroot as N
from verify_sixfold_torus_root import wedge

ROOT = Path(__file__).resolve().parents[1]

SRC = ROOT / Path('certificates/sixfold_torus_one_root.json')
DEST = ROOT / Path('certificates/sixfold_torus_one_exhaustion.json')
D = json.loads(SRC.read_text())
x, b, a = O.x[:3], O.b, O.a

def span(A):
    return A[:, list(A.rref()[1])].T.rref()[0].T

def ker(A):
    cols=A.nullspace()
    return S.Matrix.hstack(*cols) if cols else S.zeros(A.cols,0)

@lru_cache(None)
def ann(A):
    return ker(A.T).T


def fits(left,right):
    return all((ann(S.ImmutableMatrix(right[k]))*left[k]).is_zero_matrix for k in (0,1))

def charts(n,sg):
    m = len(D[str(n)]['positive'])
    tab = D[str(n)][str(sg)]
    out = {}
    for block in tab['nilpotent']:
        j=block['index']
        for i,cut in enumerate(block['ideals']):
            equations = S.Matrix([S.sympify(f) for f in cut.split(',')])
            A = equations.jacobian(x+(a,))
            B = equations.jacobian(b[:m])
            assert all(not A.row(k).norm() or not B.row(k).norm() for k in range(A.rows))
            E = S.eye(4)[:3,:].col_join(S.Matrix([[0,0,0,(-1 if l==j else 1)] for l in range(3)]))
            U = span(E*ker(A))
            V = span(ker(B))
            if not U.cols or not V.cols:
                continue
            F = raising(n,sg)
            assert V.row_join(F*V).rank()==V.cols
            out[f'{j}.{i}']=(U,V)
    return out

def raising(n,sg):
    m=len(D[str(n)]['positive'])
    if n==7: return S.zeros(1)
    e = S.Matrix([[0,1],[0,0]])
    if n==4:
        r=e if sg<0 else -e.T
        return S.kronecker_product(r,S.eye(2))+S.kronecker_product(S.eye(2),r)
    r=e if sg>0 else -e.T
    return S.kronecker_product(r,S.eye(m//2))

def flat(V,F):
    t=S.Symbol('t')
    E=S.eye(V.rows)+t*F+t**2*F**2/2
    A=E*V
    # Choose a maximal-degree Pluecker minor as the pivot.
    from itertools import combinations
    best=max(combinations(range(V.rows),V.cols),key=lambda I:S.degree(A[list(I),:].det(),t))
    B=(A*A[list(best),:].inv()).applyfunc(S.cancel)
    C=B.applyfunc(lambda p:S.limit(p,t,S.oo))
    assert C.rank()==V.cols and all(c.is_Rational for c in C)
    return span(C)

@lru_cache(None)
def middle():
    z=list(map(P.sparse_column,O.base[6:12]+O.base[18:]))
    h=list(map(P.sparse_column,N.tor+N.root))
    M,p=N.matrix(z+h).rref()
    assert p==tuple(range(12))
    return M[:6,12:]

def limits(n,sg):
    m=len(D[str(n)]['positive'])
    tab=D[str(n)][str(sg)]
    W=O.extras(n)[int(sg<0)]
    @lru_cache(None)
    def base(g,slope):
        R=S.zeros(m,1)
        for k,c in zip(O.GROUPS[n][g],slope):R[k]=c
        r=O.combine(W,list(R))
        C=N.matrix([N.br(r,v) for v in N.tor+N.root])
        return R, C.rref()[0][:C.rank(),:]
    def add(tag,o,groups):
        L=[base(g,tuple(r)) for g,r in groups]
        V=S.Matrix.hstack(*[r for r,c in L])
        Z=S.Matrix.vstack(*[c for r,c in L])
        B=S.eye(12)[:,:6]
        if o:
            B=B.row_join(S.zeros(6,1).col_join(S.Matrix(N.sign(tuple(map(int,o))))))
        A=B*ker(Z*B)
        assert A.cols==((4 if len(groups)==1 else 2) if o else 3)
        U=span(middle()*A)
        out[tag]=(U,flat(V,raising(n,sg)))
    out={}
    for i,(o,g,r) in enumerate(tab['single']):
        add('s'+str(i),o,[(g,r)])
    for i,r in enumerate(tab['pairs']):
        add('d'+str(i),r['order'].split('_')[0],r['groups'])
    for g,idx in enumerate(O.GROUPS[n]):
        add('t'+str(g),None,[(g,r) for r in S.eye(len(idx)).tolist()])
    if n==4:
        for sign in [1,-1]:
            mvars=S.symbols('l:6')
            i,j,k,l,h,r=mvars
            for p in [1,-1]:
                U=ker(S.Matrix([j+k+h+r,h-sign*r,l-p*r]).jacobian(mvars))
                out[f'm{sign}/{p}']=U,S.eye(4)[:,[0 if sg<0 else 3]]
    return out

def flip(n,U,V):
    I={2:[0,1,2],4:[0,2,1],7:[2,1,0],8:[0,2,1]}[n]
    J={2:[0,1],4:[0,2,1,3],7:[0],8:[1,0,3,2]}[n]
    return U[I+[i+3 for i in I],:],V[J,:]

def solve(n,sg):
    C=charts(n,sg)
    L=limits(n,sg)
    cut={}
    good={}
    for key,(U,V) in C.items():
        cont=[j for j,Y in L.items() if fits(C[key],Y)]
        cont += [j for j,Y in C.items() if j!=key and fits(C[key],Y) and (not fits(Y,C[key]) or j<key)]
        if cont:
            cut[key]=cont
            continue
        good[key]=U,V
    result={}
    for key,(U,V) in good.items():
        other,=[j for j,Y in good.items() if fits(flip(n,U,V),Y)]
        assert fits(good[other],flip(n,U,V))
        if other<key:
            continue
        rank,stab=profile(n,sg,U,V)
        result[key]=dict(other=other,dimension=20+U.cols+V.cols,rank=rank,stabilizer=stab,
                         L=[[str(x) for x in row] for row in U.T.tolist()],
                         R=[[str(x) for x in row] for row in V.T.tolist()])
    return dict(containment=cut,representatives=result)


def profile(n,sg,U,V):
    i,j,k=O.CASES[n][2:]
    z=O.combine(O.base[21:],[k,-j,i])
    layer=O.extras(n)[int(sg<0)]
    cols=[z]+[O.combine(O.base[:6],list(v)) for v in U.columnspace()]+[O.combine(layer,list(v)) for v in V.columnspace()]
    from itertools import combinations_with_replacement,combinations
    assert all(not N.br(u,v) for u,v in combinations_with_replacement(cols,2))
    value=O.combine(cols,[1,7,11,3,5,13,17][:len(cols)])
    mat=S.Matrix(6,6,lambda i,j:P.evaluate(P.entry(value,i,j),[2,3,5,7,11,13]))
    rank=mat.rank()
    if rank<6:
        # Encode parameter monomials by adding extra exponent slots.
        vals=[{m+tuple(int(i==u) for u in range(len(cols))):c for i,col in enumerate(cols) for m,c in col[j].items()} for j in range(15)]
        old=P.Z
        P.Z=(0,)*(len(cols)+6)
        try:
            pf=P.bivector_pfaffian(vals)
            if pf:rank=6
            else:
                assert rank==4
        finally:P.Z=old
    return rank, 2+int((raising(n,sg)*V).is_zero_matrix)

def nr_identify():
    U=[NR.from_B(row) for row in json.loads(NR.HIGH_CERTIFICATE.read_text())['verified_results']['normal_B_coefficients']]
    q=P.badd(NR.PLUS,NR.MINUS)
    for i,c in [(6,2),(7,-1),(8,6),(9,-3),(10,2)]:
        q=P.badd(q,U[i],c)
    t=(-1,-3,6,0,-2)
    s=(1,-3,0,3,-1)
    K=P.wedge(O.combine(P.vectors[20:],t[:4]),O.combine(P.vectors[20:],s[:4]))
    i,j,k,l,m=2,0,3,4,1
    v=wedge(j,l,m,l)
    u=wedge(j,k,j,l)
    assert not any(O.combine([K,v,u,q],[1,3,3,-3]))
    return dict(permutation=[i,j,k,l,m],first=t,second=s,coefficients=['1/3','1','1'])


def compute():
    from collections import Counter
    out = {f'{n}/{sg}':solve(n,sg) for n in (2,4,7,8) for sg in (1,-1)}
    reps = [r for group in out.values() for r in group['representatives'].values()]
    assert Counter(r['rank'] for r in reps)=={4:3,6:8}
    assert Counter(r['dimension'] for r in reps)=={23:2,24:3,25:6}
    sources=[SRC,NR.HIGH_CERTIFICATE]
    return dict(source_sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
                long_component=nr_identify(),one_root=out)


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    text=json.dumps(compute(),indent=2,sort_keys=True)+'\n'
    if args.write:
        DEST.write_text(text)
    assert DEST.read_text()==text
    print('Verified 11 one-root components and the row 6 identification of C_23,nr.')
