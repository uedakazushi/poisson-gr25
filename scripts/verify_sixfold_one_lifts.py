#!/usr/bin/env python3
"""Yang--Baxter lifts on Gr(2,5) with a two-torus having one root pair."""
from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import sympy as S

import polyvectors as P
import verify_sixfold_torus_one_exhaustion as E
import verify_sixfold_torus_one_root as O
from verify_sixfold_q30_dimension import add_wedge, structure

HERE = Path(__file__).resolve().parent
DEST = ((HERE.parent / "certificates") if HERE.name == "scripts" else HERE) / "sixfold_one_lifts.json"
x, y, z, l, h, r, c, a = S.symbols("x y z l h r c a")
u, v, t, q = S.symbols("u v t q")
L = (x, y, z, l, h, r)
B = (u, v, t, q)
PAPER = [
    (2, 1, "1.1", [x, 2*z-a, z], [u,0], []),
    (2, 1, "2.1", [x, 2*z+a, z], [u,0], []),
    (4,-1, "0.0", [x,y,z], [u,0,0,0], [u*(y+z-2*a)]),
    (4,-1, "1.0", [x,y,z], [u,0,0,0], [u*(y+z)]),
    (4,-1, "1.1", [-a,-a,-a], [u,v,0,0], [u*a,v*a,c*v]),
    (4,-1, "1.2", [-a/4,5*a/4,-a/4], [u,v,3*v,0], [u*a,v*a,c*v]),
    (4,-1, "3.0", [x,y,z], [u,0,0,0], [u*(y+z-2*a)]),
    (4,-1, "3.2", [x,y,-y], [u,v,-v,0], [u*a,v*(c+a)]),
    (8, 1, "0.3", [y+z-a,y,z], [u,u,0,0], []),
    (8, 1, "3.1", [y+z-a,y,z], [u,v,0,0], []),
    (8,-1, "3.1", [y+z+a,y,z], [0,0,u,v], []),
]


def wedge(out, i, j, k, m, coef):
    add_wedge(out, P.labels.index((i,j)), P.labels.index((k,m)), S.sympify(coef))


def top(coords=L, shift=c):
    out = {}
    d = [-shift, shift, *coords[:3]]
    mean = S.Add(*d)/5
    for i in range(4):
        wedge(out,0,1,i,i,d[i]-mean)
    for i in range(2,5):
        wedge(out,0,i,i,1,shift+coords[i+1])
    return out


def layer(n, sign, coeffs):
    out = {}
    for (i,j,k,m),coef in zip(O.extras(n)[2], coeffs):
        if sign < 0:
            i,j,k,m = j,i,m,k
        wedge(out,i,j,k,m,coef)
    return out


def br(A,B):
    out = {}
    for i,aa in A.items():
        for j,bb in B.items():
            for k,zz in structure(i,j).items():
                out[k] = out.get(k,0) + aa*bb*zz
    return {k:w for k,f in out.items() if (w:=S.expand(f))}


def equal_spans(F,G):
    F,G = list(F),list(G)
    if not F and not G:
        return
    syms = sorted(set().union(*(p.free_symbols for p in F+G)),key=str)
    polys = [S.Poly(p,*syms) for p in F+G]
    mon = sorted(set().union(*(p.monoms() for p in polys)))
    M = S.Matrix([[p.coeff_monomial(m) for m in mon] for p in polys])
    assert M.rank() == M[:len(F),:].rank() == M[len(F):,:].rank()


def check_subspace(coeffs,rows):
    M = S.Matrix(coeffs).jacobian([x,y,z,a,u,v])
    U = S.Matrix(rows).T
    assert M.rank() == U.cols == U.row_join(M).rank()


def thickening(n,coeffs,coords):
    # Number of additional torus directions over +l and -l. Transposition
    # of all entries of the layer gives the same incidence conditions.
    H = [0,0,*S.symbols("H2:5")]
    equations = []
    for (i,j,k,m),coef in zip(O.extras(n)[2],coeffs):
        if coef != 0:
            equations.extend([H[i]-H[j],H[k]-H[m]])
    result = []
    for root in [coords[3],-coords[3]]:
        eqs = equations + [H[i]*(root+coords[i+1]) for i in range(2,5)]
        result.append(3-S.Matrix(eqs).jacobian(H[2:]).rank())
    return result


def nilpotent():
    rep = json.loads(E.DEST.read_text())["one_root"]
    assert len(PAPER) == sum(len(row["representatives"]) for row in rep.values())
    pure = top()
    equal_spans(br(pure,pure).values(), [l**2-c**2,h**2-c**2,r**2-c**2])
    # All layers are abelian already in the matrix Lie algebra.
    for n in O.CASES:
        for sign in (-1,1):
            R = layer(n,sign,B)
            assert not br(R,R)
            if n==8:
                # Lower SL2 weight implies zero M-top for a lift.
                coeffs = B[(2 if sign>0 else 0):(4 if sign>0 else 2)]
                mixed = list(br(pure,R).values())
                equal_spans(mixed, mixed+[b*w for b in coeffs for w in L+(c,)])
    out = []
    for n,sign,k,first,coeffs,test in PAPER:
        entry = rep[f"{n}/{sign}"]["representatives"][k]
        j = int(k[0])
        coords = first+[(-a if j==i else a) for i in range(3)]
        check_subspace(coords,entry["L"])
        check_subspace(coeffs,entry["R"])
        A = top(coords)
        R = layer(n,sign,coeffs)
        equal_spans(br(A,R).values(),test)
        lengths = []
        for j,root in enumerate([coords[3],-coords[3]]):
            if all(S.expand(t.subs(c,root))==0 for t in test):
                lengths.append(1+thickening(n,coeffs,coords)[j])
        assert lengths == {2:[1,2],4:[],8:[1,1]}[n]
        out.append(dict(n=n,sign=sign,index=k,top=list(map(str,coords)),
                        layer=list(map(str,coeffs)),mixed=list(map(str,test)),
                        generic_lengths=lengths))
    # The two-sided normalization is already moved to the upper line.
    Rp = layer(4,1,[0,0,0,u])
    Rm = layer(4,-1,[v,0,0,0])
    A = pure|Rp|Rm
    assert len(A)==len(pure)+len(Rp)+len(Rm)
    tests = [c**2-l**2,c**2-h**2-u*v,h**2-r**2,
             u*(h+r+y+z),v*(-h-r+y+z)]
    equal_spans(br(A,A).values(),tests)
    # P3 and Q0 together impose the same H3=H4=0.
    thick = thickening(4,[v,0,0,u], [x,y,z,l,-r,r])
    assert thick == [0,1]
    return dict(one_sided=out,both=list(map(str,tests)),
                mixed_generic_lengths={"4,2":[],"4,3":[1+z0 for z0 in thick]})


def rotate(order,k):
    p = order[k:]+order[:k]
    out = {}
    for i,j in combinations(p,2):
        wedge(out,i,j,j,i,1)
    return out


@lru_cache(None)
def coefficients(n,sign,g,slope):
    indices = O.GROUPS[n][g]
    vec = [0]*len(O.extras(n)[2])
    for i,b in zip(indices,slope,strict=True):
        vec[i] = b
    R = layer(n,sign,vec)
    matrix = E.N.matrix([E.N.br(O.combine(O.extras(n)[int(sign<0)],vec),v)
                         for v in E.N.tor+E.N.root])
    return R,matrix.rref()[0][:3,:],matrix.rref()[0][3:,:]


def cuts(n,sign,word,groups):
    order = tuple(map(int,word))+(4,)
    rows = [coefficients(n,sign,g,tuple(sl)) for g,sl in groups]
    U = S.Matrix(E.N.sign(order[:4]))
    assert all((B[:,6:]*U).is_zero_matrix and B[:,:6].is_zero_matrix for _,_,B in rows)
    M = S.Matrix.vstack(*(v for _,v,_ in rows))
    solutions = next(iter(S.linsolve((M[:,:6],-M[:,6:]*U))))
    assert len(set().union(*(v.free_symbols for v in solutions))) == (3 if len(groups)==1 else 1)
    result = []
    for k in range(5):
        A = rotate(order,k)
        for (i,j),coef in zip(combinations(range(4),2),solutions):
            wedge(A,i,i,j,j,coef)
        residual = [w for R,_,_ in rows for w in br(A,R).values()]
        assert all(not p.free_symbols for p in residual)
        if not residual:
            result.append(k)
    return result


def standard():
    out = {}
    for n in O.CASES:
        for sign in (-1,1):
            data = E.D[str(n)][str(sign)]
            single = [cuts(n,sign,word,[(g,r)]) for word,g,r in data["single"]]
            double = [cuts(n,sign,row["order"][:4],row["groups"]) for row in data["pairs"]]
            assert all(len(v) in (0,3) for v in single) and not any(double)
            out[f"{n}/{sign}"] = dict(single=single,pairs=double)
    return out


def compute():
    return dict(triangular=nilpotent(),standard=standard(),
                sources={p.name:sha256(p.read_bytes()).hexdigest() for p in (E.SRC,E.DEST)})


if __name__=="__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--write",action="store_true")
    cli.add_argument("--certificate",type=Path,default=DEST)
    args = cli.parse_args()
    payload = json.dumps(compute(),sort_keys=True,indent=2)+"\n"
    if args.write:
        args.certificate.write_text(payload)
    assert args.certificate.read_text()==payload
    print("Verified one-root lift equations and all standard cuts.")
