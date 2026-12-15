#!/usr/bin/env python3
"""One-root two-tori of Gr(2,5). Verify reductions and nine full components."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, combinations_with_replacement as cwr, product, permutations
from pathlib import Path
import json
import subprocess

import sympy as S

import polyvectors as P
import verify_sixfold_torus_nonroot as N
from verify_sixfold_torus_nonroot import br, matrix
from verify_sixfold_torus_root import basis, wedge
from verify_sixfold_torus_double import combine
from verify_components import minor_certificate, PRIME

DEST = Path(__file__).resolve().parents[1]/"certificates"/"sixfold_torus_one_root.json"
# SL2 acts on coordinates 0 and 1. The remaining indices correspond to old 0,1,2.
CASES = {2:(0,1,0,1,-2), 4:(-2,0,0,1,1), 7:(0,0,1,-2,1), 8:(0,1,1,-1,-1)}
GROUPS = {2:[[0],[1]],4:[[0],[1,2],[3]],7:[[0]],8:[[0,1],[2,3]]}
base = sum(basis(),[])
x = S.symbols("x0:24")
b = S.symbols("b0:4")
a,t = S.symbols("a t")


@lru_cache(None)
def extras(n):
    p, q, labels = [], [], []
    for (i,j),(k,l) in combinations(permutations(range(5),2),2):
        w = tuple(int(i==z)-int(j==z)+int(k==z)-int(l==z) for z in range(5))
        if w[2:]==CASES[n][2:]:
            labels.append((i,j,k,l))
            p.append(wedge(i,j,k,l))
            q.append(wedge(j,i,l,k))
    assert len(p)==sum(map(len,GROUPS[n]))
    assert P.rank_columns(list(map(P.sparse_column,base+p+q)))==24+len(p+q)
    assert not any(br(u,v) for layer in [p,q] for u,v in cwr(layer,2))
    return p,q,labels


@lru_cache(None)
def equations(n):
    p,q,_ = extras(n)
    allcols = base+p+q
    u = list(x)+list(S.symbols("a0:4")[:len(p)])+list(b[:len(q)])
    polys = []
    for i,j in cwr(range(len(allcols)),2):
        polys.append(br(allcols[i],allcols[j]))
    M = matrix(polys)
    ids = M.T.rref()[1]
    terms = S.Matrix([(1 if i==j else 2)*u[i]*u[j] for i,j in cwr(range(len(u)),2)])
    return u[24:24+len(p)],list(M[list(ids),:]*terms)


def normalize(n,c):
    plus,J = equations(n)
    repl = dict(zip(plus,c))
    f = [p.xreplace(repl) for p in J]
    target = list(b[:len(c)])
    if n==4 and c==[1,0,0,0]:
        target = target[:3]+[v*b[3] for v in [
            *x[:12],*x[18:21],x[23],x[21]+x[22],x[13]+x[14]+x[16]+x[17],
            x[16]**2-x[17]**2,b[3]-4*(x[15]**2-x[17]**2)]]
        for sign in (1,-1):
            v = dict.fromkeys(list(x[:12])+list(x[18:21])+[x[23]]+list(b[:3]),0)
            v.update({x[21]:-x[22], x[13]:-x[14]-(1+sign)*x[17], x[16]:sign*x[17],
                      b[3]:4*(x[15]**2-x[17]**2)})
            assert all(not S.expand(h.xreplace(v)) for h in f)
    def fmt(seq):
        return ",".join(str(p).replace("**","^") for p in seq)
    text = f"""ring r=0,({fmt([*x,*b,a])}),dp;
ideal G=std(ideal({fmt(f)}));
ideal C={fmt(target)};
int i;int j;poly g;
for(i=1;i<=size(C);i++){{
 g=reduce(C[i],G);
 for(j=1;j<=8;j++){{if(g==0){{break;}}g=reduce(g*C[i],G);}}
 print("POWER "+string(j));
}}
"END";quit;
"""
    res = subprocess.run(["Singular","-q"],input=text,text=True,capture_output=True,check=True)
    out = [s.split() for s in (res.stdout+res.stderr).splitlines() if s and not s.startswith("//")]
    assert len(out)==len(target)+1 and out[-1]==["END"] and all(s[0]=="POWER" for s in out[:-1])
    powers = [int(s[1]) for s in out[:-1]]
    assert max(powers)<=8,(n,c,powers)
    return dict(positive=list(map(str,c)),targets=list(map(str,target)),powers=powers)



MODES = {2:[[1,0]],4:[[0,1,a,0],[1,1,-1,0],[1,0,0,0]],7:[[1]],8:[[1,0,0,1],[1,a,0,0]]}


@lru_cache(None)
def configs(n,sign):
    layer = extras(n)[int(sign<0)]
    out = []
    for j,g in enumerate(GROUPS[n]):
        slopes = [[1]] if len(g)==1 else [[1,0],[0,1],[1,-1],[1,-2],[2,-1]]
        # In the transposed list the second wedge in a two-column block
        # has the reverse order from D(u,v) for the negative character.
        if sign<0 and len(g)==2:
            slopes = [[1,0],[0,1],[1,1],[1,2],[2,1]]
        for slope in slopes:
            q = combine([layer[k] for k in g],slope)
            M = matrix([br(q,h) for h in N.tor+N.root])
            out.append((j,slope,M[:,:6],M[:,6:],q))
    return out


def pairs(n,sign):
    singles = []
    found = {}
    for o in N.orders:
        eligible = []
        for j,slope,C,R,q in configs(n,sign):
            M,piv = C.row_join(-R*S.Matrix(N.sign(o))).rref()
            if 6 not in piv:
                assert len(piv)==3
                singles.append([N.label(o),j,slope])
                eligible.append((j,slope,M[:3,:],q))
        for k in range(2,len(GROUPS[n])+1):
            for pick in combinations(eligible,k):
                if len(set(v[0] for v in pick))<k:
                    continue
                M = S.Matrix.vstack(*(row for i,s,row,q in pick))
                R,piv = M.rref()
                if 6 in piv:
                    continue
                assert k==2 and piv==tuple(range(5))
                coords = [S.expand(R[i,6]-R[i,5]*t) for i in range(5)]+[t]
                data = [(i,s) for i,s,row,q in pick]
                q = combine(N.root+N.tor,N.sign(o)+coords)
                for _,_,_,z in pick:
                    q = P.badd(q,z)
                assert not any(S.expand(y) for y in br(q,q).values())
                key = (o,tuple((j,tuple(x)) for j,x in data))
                assert key not in found
                found[key] = coords,data,q
    return singles,found


def display(key,found):
    o=key[0]
    matches=[k for k in found if k[0]==o]
    return N.label(o)+("_"+str(matches.index(key)) if len(matches)>1 else "")


def weyl(n,key,found):
    o=key[0]
    coords,slopes,q = found[key]
    ans = []
    for i,j in product((0,1),(0,) if n==2 else (0,1)):
        perm = (i,1-i,2,3+j,4-j)
        word = tuple(perm[z] for z in o+(4,))
        word = word[word.index(4)+1:]+word[:word.index(4)]
        order = min(word,word[::-1])
        tr = []
        for k,slope in slopes:
            h = k if i==0 else len(GROUPS[n])-1-k
            v = slope[::-1] if j else slope
            tr.append((h,v))
        def matches(target):
            return target[0]==order and all(
                h==k and S.Matrix([v,w]).rank()==1
                for (k,v),(h,w) in zip(sorted(tr),target[1],strict=True)
            )
        target,=[k for k in found if matches(k)]
        ans.append([i,j,display(target,found),1 if word==order else -1])
    return ans


def scaled(q,value,deriv=False):
    def coeff(c):
        v = S.sympify(c)
        return (v.diff(t) if deriv else v).subs(t,value)
    p = [{m:coeff(c) for m,c in z.items()} for z in q]
    den = S.lcm([v.q for z in p for v in z.values()])
    return [{m:int(v*den) for m,v in z.items() if v} for z in p]


def witness(n,j,q,sign):
    p = scaled(q,7)
    g = [P.sparse_column(P.lie_derivative(v,p)) for v in P.vectors]
    v = P.sparse_column(scaled(q,7,True))
    orbit = minor_certificate(g+[P.sparse_column(p),v])
    jac = minor_certificate([br(p,c) for c in P.B])
    assert (orbit["rank_mod_prime"],jac["rank_mod_prime"])==(24,228)
    poly = P.bivector_pfaffian(q)
    pf = S.factor(sum(c*S.prod(x**i for x,i in zip(N.X,m)) for m,c in poly.items()))
    if n==2 or (n==8 and sign<0):
        assert not pf
        A = [[sum(z.values()) for z in [P.entry(p,i,k) for k in range(6)]] for i in range(6)]
        assert S.Matrix(A).rank()==4
    else:
        value = {4:[1,2],8:[-9,-3]}[n][j]
        assert pf and not S.expand(pf.subs(t,S.Rational(value,5)))
        assert S.degree(pf,t)==1
    return dict(orbit=orbit,jacobi=jac,pfaffian=str(pf))


NIL = {
    (2,1,0): ['b1,b0', 'b1,x1-2*x2+a', 'a,x2,x1,x0'],
    (2,1,1): ['b1,b0', 'b1,x1-2*x2+a', 'a,x2,x1,x0'],
    (2,1,2): ['b1,b0', 'b1,x1-2*x2-a', 'a,x2,x1,x0'],
    (2,1,3): ['b1,b0', 'b1,x1-2*x2+a', 'a,x2,x1,x0'],
    (2,-1,0): ['b1,b0', 'b0,x1-2*x2-a', 'x2,x1-a,x0-a'],
    (2,-1,1): ['b1,b0', 'b0,x1-2*x2-a', 'x2+a,x1+a,x0+a'],
    (2,-1,2): ['b1,b0', 'b0,x1-2*x2+a', 'a,x2,x1,x0'],
    (2,-1,3): ['b1,b0', 'b0,x1-2*x2-a', 'a,x2,x1,x0'],
    (4,1,0): ['b3,b2,b1,b0', 'b2,b1,b0,x1+x2+2*a', 'b1+b2,b0,a,x1+x2', 'a,x2,x1,x0'],
    (4,1,1): ['b3,b2,b1,b0', 'b2,b1,b0,x1+x2', 'b1+b2,b0,a,x1+x2', 'a,x2,x1,x0'],
    (4,1,2): ['b3,b2,b1,b0', 'b2,b1,b0,x1+x2', 'b1+b2,b0,a,x1+x2', 'a,x2,x1,x0'],
    (4,1,3): ['b3,b2,b1,b0', 'b2,b1,b0,x1+x2+2*a', 'b3,b1+b2,b0,x1+x2', 'b1+b2,b0,a,x1+x2', 'a,x2,x1,x0'],
    (4,-1,0): ['b3,b2,b1', 'b3,b1-b2,2*x2+a,2*x1+a,2*x0-a', 'b3,b1+b2,a,x1+x2', 'a,x2,x1,x0'],
    (4,-1,1): ['b3,b2,b1', 'b3,b2,x2+a,x1+a,x0+a', 'b3,3*b1-b2,4*x2+a,4*x1-5*a,4*x0+a', 'b3,b1+b2,a,x1+x2', 'a,x2,x1,x0'],
    (4,-1,2): ['b3,b2,b1', 'b3,b1+b2,a,x1+x2', 'b3,b1,x2+a,x1+a,x0+a', 'b3,b1-3*b2,4*x2-5*a,4*x1+a,4*x0+a', 'a,x2,x1,x0'],
    (4,-1,3): ['b3,b2,b1', 'b3,b1-b2,2*x2+a,2*x1+a,2*x0+a', 'b3,b1+b2,x1+x2', 'a,x2,x1,x0'],
    (7,1,0): ['b0', 'a,x0-2*x1+x2'],
    (7,1,1): ['b0', 'a,x0-2*x1+x2'],
    (7,1,2): ['b0', 'a,x0-2*x1+x2'],
    (7,1,3): ['b0', 'x0-2*x1+x2'],
    (7,-1,0): ['b0', 'a,x0-2*x1+x2'],
    (7,-1,1): ['b0', 'x0-2*x1+x2+2*a'],
    (7,-1,2): ['b0', 'a,x0-2*x1+x2'],
    (7,-1,3): ['b0', 'x0-2*x1+x2'],
    (8,1,0): ['b3,b2,b1,b0', 'b3,b2,b0+b1,x0-x1-x2-3*a', 'b3,b2,a,x0-x1-x2', 'b3,b2,b0-b1,x0-x1-x2+a', 'b2+b3,b0+b1,x2-a,x1-a,x0-5*a', 'a,x2,x1,x0'],
    (8,1,1): ['b3,b2,b1,b0', 'b3,b2,b1,x0-x1-x2-a', 'b3,b2,2*b0+b1,x0-x1-x2+3*a', 'b3,b2,a,x0-x1-x2', 'a,x2,x1,x0'],
    (8,1,2): ['b3,b2,b1,b0', 'b3,b2,b0,x0-x1-x2-a', 'b3,b2,a,x0-x1-x2', 'b3,b2,b0+2*b1,x0-x1-x2+3*a', 'a,x2,x1,x0'],
    (8,1,3): ['b3,b2,b1,b0', 'b3,b2,x0-x1-x2+a', 'a,x2,x1,x0'],
    (8,-1,0): ['b3,b2,b1,b0', 'b2-b3,b1,b0,x0-x1-x2-a', 'b2-b3,b0-b1,x2+a,x1+a,x0+a', 'b1,b0,a,x0-x1-x2', 'a,x2,x1,x0'],
    (8,-1,1): ['b3,b2,b1,b0', 'b3,b1,b0,x0-x1-x2+a', 'b1,b0,a,x0-x1-x2', 'a,x2,x1,x0'],
    (8,-1,2): ['b3,b2,b1,b0', 'b2,b1,b0,x0-x1-x2+a', 'b1,b0,a,x0-x1-x2', 'a,x2,x1,x0'],
    (8,-1,3): ['b3,b2,b1,b0', 'b1,b0,x0-x1-x2-a', 'a,x2,x1,x0'],
}

def nilpotent(n,sign,j,ideals):
    layer = extras(n)[int(sign<0)]
    coeffs = list(x[:3])+[(-1 if k==j else 1)*a for k in range(3)]
    p = combine(base[:6],coeffs)
    q = combine(layer,b[:len(layer)])
    assert not any(S.expand(c) for c in br(p,p).values())
    eq = sorted(set(S.expand(c) for c in br(p,q).values())-{0},key=str)
    script = [
        "ring r=0,(x0,x1,x2,a,b0,b1,b2,b3),dp;option(redSB);",
        "ideal J=std(ideal("+",".join(map(str,eq))+"));",
        "ideal K=1;",
    ]
    for cut in ideals:
        polynomials = [S.sympify(f) for f in cut.split(",")]
        assert all(S.total_degree(f)==1 for f in polynomials)
        variables = list(x[:3])+[a]+list(b)
        values, = S.linsolve(polynomials,variables)
        sub = dict(zip(variables,values))
        assert all(not S.expand(f.xreplace(sub)) for f in eq)
        script.append("K=intersect(K,ideal("+cut+"));")
    script += [
        "K=std(K); int i;int j;poly g;",
        "for(i=1;i<=size(K);i++){",
        "g=reduce(K[i],J);",
        "for(j=1;j<=6;j++){if(g==0){break;}g=reduce(g*K[i],J);}",
        'print("POWER "+string(j));}',
        '"END";quit;',
    ]
    res = subprocess.run(["Singular","-q"],input="\n".join(script)+"\n",text=True,
                         capture_output=True,check=True)
    out = [s.split() for s in (res.stdout+res.stderr).splitlines() if s and not s.startswith("//")]
    assert out[-1]==["END"] and all(s[0]=="POWER" for s in out[:-1])
    powers = [int(s[1]) for s in out[:-1]]
    assert powers and max(powers)<=6
    return dict(index=j,ideals=ideals,powers=powers)



def compute():
    out = dict(prime=PRIME)
    for n,cuts in MODES.items():
        item = dict(weights=CASES[n],positive=extras(n)[2],groups=GROUPS[n],
                    reductions=[normalize(n,c) for c in cuts])
        out[str(n)] = item
        for sign in [1,-1]:
            singles,found = pairs(n,sign)
            data,seen = [],set()
            for o,(v,s,q) in found.items():
                w = weyl(n,o,found)
                label = display(o,found)
                d = dict(order=label,coordinates=list(map(str,v)),groups=s,weyl=w)
                if label not in seen:
                    j = sum("witness" in row for row in data)
                    d.update(witness=witness(n,j,q,sign))
                    seen.update(row[2] for row in w)
                data.append(d)
            assert sum("witness" in row for row in data)==(3 if n==8 and sign<0 else 2 if data else 0)
            item[str(sign)] = dict(single=singles,pairs=data,
                nilpotent=[nilpotent(n,sign,j,NIL[n,sign,j]) for j in range(4)])
    return out


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    data = json.dumps(compute(),indent=2)+"\n"
    if args.write:
        DEST.write_text(data)
    assert DEST.read_text()==data
    print("Verified sixfold one-root normal forms and nine components.")
