#!/usr/bin/env python3
"""Lie algebra reduction for plane 90 and the top complex for plane 89."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import sympy as S

from verify_fivefold_plane_diagonal import CASES, W, DEST as BASE
from verify_fivefold_jump_sextics import A, FRAME, tensor_matrix
from verify_fivefold_plane_constants import chart

DEST = BASE.with_name("fivefold_plane_ninety.json")
a,b,c,d,e = chart
X = S.symbols("x0:126")
PAIRS = list(combinations(range(5),2))
CHARS = [(0,1,0,0,0),(1,0,0,0,1),(1,0,0,0,0),(0,0,0,1,0)]


def field(ids):
    return tensor_matrix(A.pullback(5,FRAME,{i:X[i] for i in ids}))


def rows(M):
    return S.Matrix([M[i,j] for i,j in PAIRS])


def columns(M):
    return S.Matrix(list(rows(M).jacobian(chart)))


def action(V,M):
    J = V.jacobian(chart)
    return (M.applyfunc(lambda f: S.Matrix([f.diff(x) for x in chart]).dot(V))
            -J*M-M*J.T).applyfunc(S.expand)


def riccati(r,s,t):
    H = S.Matrix([[a,b],[b,c]])
    U = S.Matrix([[r,s],[s,t]])
    B = H*U*H
    return S.Matrix([B[0,0],B[0,1],B[1,1],*(H*U*S.Matrix([d,e]))])


def second(M):
    return S.Matrix([M[i,j].diff(x,y) for i,j in PAIRS
                     for x,y in combinations_with_replacement(chart,2)])


def check90():
    _,_,n,I=CASES[90]
    assert n==(1,1,-1,2) and len(I)==35
    M=field(I)
    assert not any((rows(M)-rows(M).jacobian(chart)*S.Matrix(chart)).applyfunc(S.expand))
    U=[X[i] for i in I]
    L=columns(M).jacobian(U)
    assert L.rank()==35
    deps=[[int(2*c) for c in col] for col in L.T.nullspace()]
    assert S.Matrix(deps).rank()==15 and not any(S.Matrix(deps)*L)
    res=[]
    for k,ch in enumerate(CHARS):
        p=S.Matrix(ch)
        # The output is annihilated by ch. The bracket on ker ch vanishes
        # exactly when its three-fold exterior product with ch vanishes.
        cond=rows(M).jacobian(chart)*p
        ab=S.Matrix([p[i]*M[j,l]+p[j]*M[l,i]+p[l]*M[i,j]
                     for i,j,l in combinations(range(5),3)])
        P=cond.jacobian(U)
        Q=P.col_join(S.Matrix(list(ab.jacobian(chart))).jacobian(U))
        N=S.Matrix.hstack(*Q.nullspace())
        assert (35-P.rank(),N.cols)==[(25,3),(25,4),(26,7),(26,8)][k]
        rec=dict(character=ch,dimension=35-P.rank(),abelian=N.cols)
        if k<2:
            # Dial the torus so that the character vector is fixed.
            V=S.Matrix([2*a,0,-2*c,d,-e]) if k==0 else S.Matrix([0,b,2*c,-d,0])
            assert not any(V.jacobian(chart)*p)
            Z=columns(action(V,M)).jacobian(U)*N
            K=S.Matrix.hstack(*Z.nullspace())
            assert K.cols==[3,2][k]
            J=N*K
            if k:
                Y=[S.Matrix([2*b,c,0,e-a,-b]), S.Matrix([0,0,0,b,c])]
                F=M.xreplace(dict(zip(U,J*S.Matrix([7,18]))))
                B=S.Matrix.hstack(*(columns(action(y,F)) for y in Y))
                assert all(not any(y.jacobian(chart)*p) for y in Y)
                assert (L*J).row_join(B).rank()==4
                assert (L*N).row_join(B).rank()==4
            rec["torus_fixed"]=K.cols
        else:
            z=N*S.Matrix([7+11*i for i in range(N.cols)])
            F=M.xreplace(dict(zip(U,z)))
            Bs=[riccati(1,0,0),riccati(0,1,0),riccati(0,0,1)]
            T=S.Matrix.hstack(*(second(action(y,F)) for y in Bs))
            B=Bs[-1]
            assert not any(B.jacobian(chart)*p)
            assert T.rank()==3 and T.row_join(second(p*B.T-B*p.T)).rank()==4
            rec["sample"]={str(i):str(x) for i,x in zip(I,z) if x}
            rec["transverse"]=[3,4]
        res.append(rec)
    return dict(constraints=deps,characters=res)


def check89():
    _,_,n,I=CASES[89]
    assert n==(1,1,1,2) and len(I)==31
    M=field(I)
    assert not M[3,4]
    for i,j in PAIRS:
        assert sum(x*M[i,j].diff(x) for x in (a,b,c)).expand()==(
            M[i,j].expand() if j<3 else 0)
    J=[i for i,v in enumerate(W) if sum(v)==4]
    assert J==[0,6,7,8,9]
    B=field(J)
    assert all(
        not S.expand(v-u) for v,u in zip(rows(B),[
        X[0]-d*X[9],-X[7]+d*X[8]-e*X[9],0,0,X[6]+e*X[8],0,0,0,0,0]))
    z=0
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        for t in range(5):
            z+=M[i,t]*B[j,k].diff(chart[t])+B[i,t]*M[j,k].diff(chart[t])
    z=S.expand(z)
    V=S.Matrix([z.subs({d:0,e:0}),z.diff(d),z.diff(e)])
    assert not S.expand(z-S.Matrix([1,d,e]).dot(V))
    T=V.jacobian([X[i] for i in J])
    U=[X[i] for i in I]
    C=[
         v for f in M[:3,3:] for v in S.Poly(f,d,e).coeffs()]
    kernel=S.Matrix(C).jacobian(U).nullspace()
    return dict(differential=[[str(v) for v in r] for r in T.tolist()],
                anchor_zero=[{str(i):str(t) for i,t in zip(I,v) if t} for v in kernel])


def main():
    cli=ArgumentParser()
    cli.add_argument("--write",action="store_true")
    cli.add_argument("--certificate",type=Path,default=DEST)
    opts=cli.parse_args()
    assert __debug__
    data=json.dumps({"90":check90(),"89":check89()},sort_keys=True,indent=2)+"\n"
    if opts.write:
        opts.certificate.write_text(data)
    assert opts.certificate.read_text()==data
    print("Verified planes 89 and 90: necessary conditions and abelian exclusions.")


if __name__=="__main__":
    main()
