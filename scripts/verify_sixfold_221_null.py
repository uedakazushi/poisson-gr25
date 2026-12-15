#!/usr/bin/env python3
"""Positive Jacobi supports for S_{221} on Gr(2,5)."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path
import subprocess

import sympy as S
from verify_sixfold_torus_multiroot import (
    w, act, raw, un, terms, rank, linearized,
)
from verify_sixfold_torus_221 import polynomials

HERE = Path(__file__).resolve().parent
DEST = ((HERE.parent / "certificates") if HERE.name == "scripts" else HERE) / "sixfold_221_null.json"


def root(i, j, k, l):
    return [w(i, j, m, m) for m in range(4)] + [w(i, m, m, j) for m in (k, l)]


V = root(0, 1, 2, 3) + root(2, 3, 0, 1) + [
    w(0, 1, 2, 3), w(0, 3, 2, 1), w(0, 1, 3, 2), w(0, 2, 3, 1),
]
X = S.symbols("a0:6 b0:6 x y z u")
P = S.symbols("t0:7")
A, B, C, D, E, F, H = P
IJ = list(combinations(range(4), 2))
Q = [w(i, i, j, j) for i, j in IJ] + [w(i, j, j, i) for i, j in IJ]
XX, YY = S.eye(14)[:, 12], S.eye(14)[:, 13]


def coords(u, v):
    mat, piv = S.Matrix(terms(u+v)).rref()
    assert piv == tuple(range(len(u)))
    return mat[:len(u), len(u):]


def left(v):
    return [act(0, 1, p) for p in v]


def right(v):
    return [act(2, 3, p) for p in v]


def zeros(v):
    assert all(not S.expand(x) for x in v)


def sign(word):
    return [1 if word.index(str(i)) < word.index(str(j)) else -1 for i, j in IJ]


def jacobi():
    assert rank(V) == 16
    # Track the lower triangular group for the simultaneous root test.
    W = V[:6]+V[12:]
    f = coords(W, [act(3,2,v) for v in W])
    v = S.Matrix(X[:6]+X[12:])
    q = S.Symbol("q")
    assert f**3 == S.zeros(10)
    assert list((v+q*f*v+q*q*f*f*v/2)[-2:,0].applyfunc(S.expand)) == [
        S.expand(X[14]+q*(X[2]-X[3])-q*q*X[12]),
        S.expand(X[15]+q*(X[4]-X[5])-q*q*X[13])]
    eq = un(raw(V), X)
    assert len(eq) == 29
    a0,a1,a2,a3,a4,a5 = X[:6]
    x,y,z,u = X[12:]
    r,t,m,n = a0-a1,a2-a3,a4+a5,a4-a5
    for b in X[6:12]:
        for v in (z,u):
            assert 2*b*v in eq
    sl = [2*r*m+m**2+n**2+4*u*y, n*(r+m)+2*(u*x-y*z),
          (r+t+m)*y-n*x, (r-t+m)*u+n*z]
    def matrix(forms):
        return S.Matrix([S.Poly(p,*X).coeff_monomial(v*w) for p in forms
                         for i,v in enumerate(X) for w in X[i:]]).reshape(len(forms),136)
    sub = [f for f in eq if not set(X[6:12]).intersection(f.free_symbols)]
    assert len(sub)==4 and matrix(sub+sl).rank()==4
    return list(dict.fromkeys(f.subs({z:0,u:0}) for f in eq if f.subs({z:0,u:0})))


def families():
    L, R = left(Q), right(Q)
    assert not any(any(v) for v in left(L)+right(R))
    m = coords(V[:14], L+R+left(R))
    l,r,g = [m[:,i:i+12] for i in (0,12,24)]
    e = coords(V[:14],left(V[:14]))
    assert e[:12,:] == S.zeros(12,14)
    assert list(e*S.Matrix(X[:14]))[12:] == [X[6]-X[7],X[10]-X[11]]
    f = coords(V[:14],right(V[:14]))
    assert f[:12,:] == S.zeros(12,14)
    assert list(f*S.Matrix(X[:14]))[12:] == [X[3]-X[2],X[5]-X[4]]
    assert g[:12,:] == S.zeros(12,12)
    assert g[:,:6].rank() == 1 and not any(g[13,:6])
    jac = S.Matrix(terms([linearized(z,k) for k in V[12:14] for z in Q]))
    t = S.Matrix(P[:6])
    def std(word):
        return t.col_join(S.Matrix(sign(word)))
    def zeroU(word):
        a = std(word)
        sol = next(iter(S.linsolve(g*a, list(t))))
        q = a.xreplace(dict(zip(t,sol)))
        piv = ((l+r)*q).jacobian(t).rref()[1]
        assert len(piv) == 4
        return q.xreplace({z:P[piv.index(i)] if i in piv else 0 for i,z in enumerate(t)})
    rows = {}
    for word in ["0123","0231","2013"]:
        q = zeroU(word)
        zeros(g*q)
        rows["S"+word]=(F*l+H*r)*q + E*XX
    q = zeroU("0123")
    q[6:,0] = S.zeros(6,1)
    zeros(g*q)
    rows["S0213"] = (l+r)*q + F*g*std("0213").xreplace(dict.fromkeys(t,S.Integer(0)))+H*XX
    for i in (0,1):
        for j in (0,1):
            p = S.Matrix([0]*6+[A,B,C,D,i*(D-C),j*(D-C),0,0])
            rows[f"R{i}{j}"]=p+E*e*p
    for word,i,j,once in [
        ("0132",1,0,False), ("0213",1,-1,False), ("1302",1,-1,False),
        ("0312",0,1,False), ("1203",0,1,False), ("1203",2,-1,False),
        ("0231",1,-1,True), ("2013",1,-1,True),
    ]:
        M = i*jac[:,:12]+j*jac[:,12:]
        v = std(word)
        sol = next(iter(S.linsolve(M*v,list(t))))
        p = v.xreplace(dict(zip(t,sol)))
        zeros(M*p)
        dav = i*XX+j*YY
        # The auxiliary parameters are free of the Cartan coordinates.
        p = p.xreplace(dict(zip(sorted(set().union(*(f.free_symbols for f in p)),key=str),P)))
        if once:
            h=E*r*p
            row=h+F*e*h+H*dav
        else:
            zeros(j*g[12,:]*p-i*g[13,:]*p)
            row=(E*l+F*r)*p + H*dav
        rows[f"D{word}_{i}_{abs(j)}"]=row.xreplace({B:0})
    for name,row in list(rows.items()):
        if not any(row[:6]):
            rows["W"+name]=S.Matrix(row[8:10]+row[6:8]+row[10:12]+row[:6]+[-row[12],-row[13]])
    assert len(rows)==22
    return rows



def compute():
    rows = families()
    eq = jacobi()
    lines = [
        f"ring r=0,({polynomials(list(X[:14])+list(P))}),dp;",
        "option(redSB);",
        f"ideal J=std(ideal({polynomials(eq)}));",
        "ideal K=1;",
    ]
    payload = {}
    for name,row in rows.items():
        y = [S.factor(f) for f in row]
        ma = S.Matrix([[y[6]-y[7],y[3]-y[2]],[y[10]-y[11],y[5]-y[4]]])
        assert not S.expand(ma.det())
        if name.startswith("S"):
            assert ma.is_zero_matrix
        else:
            assert any(ma)
        if not any(y[:6]):
            assert y[6]!=y[7]
            assert bool(S.expand((y[6]-y[7])*y[13]-(y[10]-y[11])*y[12])) == name.startswith("D")
        variables = sorted(set().union(*(f.free_symbols for f in y)), key=str)
        polys = [x-f for x,f in zip(X[:14],y)]
        jac = S.Matrix(y).jacobian(variables)
        dim = jac.to_DM().rank()
        assert len(variables)==dim and dim in (5,6,7)
        payload[name] = dict(dimension=dim, coordinates=list(map(str,y)))
        lines.extend([
            f"ideal {name}=std(eliminate(ideal({polynomials(polys)}),{polynomials([S.prod(P)])}));",
            f'if(size(reduce(J,{name}))>0){{"FAIL";}}',
            f"K=std(intersect(K,{name}));",
        ])
    block = {n:n for n in rows}
    for n,k in [("S0231","S2013"), ("D0213_1_1","D1302_1_1")]:
        block[n],block[k]=k,n
    for n in rows:
        if n.startswith("W"):
            block[n],block[n[1:]]=n[1:],n
    lines.append("map exch=r,b2,b3,b0,b1,b4,b5,a2,a3,a0,a1,a4,a5,-x,-y,t0,t1,t2,t3,t4,t5,t6;")
    for n,k in block.items():
        lines.append(f'if(size(reduce(exch({n}),{k}))>0){{"FAIL";}}')
    for n1 in rows:
        for n2 in rows:
            if n1!=n2:
                lines.append(f'if(size(reduce({n1},{n2}))==0){{"FAIL";}}')
    lines.extend([
        'K=std(K);int i;int b;poly p;',
        'for(i=1;i<=size(K);i++){',
        'p=reduce(K[i],J);for(b=0;b<5;b++){if(p==0){break;}p=reduce(p^2,J);}',
        '"POWER",b;}',
        '"DONE";quit;',
    ])
    run = subprocess.run(["Singular","-q"],input="\n".join(lines)+"\n",capture_output=True,
                         text=True,check=True)
    out = [s.split() for s in (run.stdout+run.stderr).splitlines() if s and not s.startswith("//")]
    assert out[-1]==["DONE"] and all(s[0]=="POWER" for s in out[:-1]),out[:12]
    powers = [int(s[1]) for s in out[:-1]]
    assert [powers.count(i) for i in range(3)]==[28,30,12] and len(powers)==70
    return dict(rows=payload,powers=powers)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--certificate",type=Path,default=DEST)
    args=parser.parse_args()
    data=json.dumps(compute(),sort_keys=True,indent=2)+"\n"
    if args.write:
        args.certificate.write_text(data)
    assert args.certificate.read_text()==data
    print("Verified all S221 positive supports.")
