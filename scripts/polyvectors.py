"""Exact polynomial chart calculations on Gr(2,5), using only the standard library.

Chart: columns of [I_2; X], X row-major x0,...,x5.
A polynomial is {exponent_tuple: integer_coefficient}; zero is {}.
The Lie algebra basis consists of E_ij (i != j), in lexicographic order,
followed by H_i=E_ii-E_44 (i=0,...,3). The infinitesimal action vf uses
exp(tA), hence is anti-homomorphic; bivectors and Jacobi zero are unaffected.
Bivector and trivector components use lexicographic coordinate combinations.
All matrix indices in certificates are zero-based.
"""
from itertools import combinations
from collections import defaultdict

N=6
Z=(0,)*N

def add(p,q,scale=1):
    d=p.copy()
    for m,c in q.items():
        d[m]=d.get(m,0)+scale*c
        if not d[m]:del d[m]
    return d

def mul(p,q):
    d=defaultdict(int)
    for m,c in p.items():
        for n,e in q.items():d[tuple(a+b for a,b in zip(m,n))]+=c*e
    return {m:c for m,c in d.items() if c}

def diff(p,i):
    d={}
    for m,c in p.items():
        if m[i]:
            n=list(m);n[i]-=1;d[tuple(n)]=c*m[i]
    return d

def variable(i):
    m=list(Z);m[i]=1;return {tuple(m):1}
X=[[variable(2*a+i) for i in range(2)] for a in range(3)]

def vf(i,j):
    """Infinitesimal exp(t E_ij) action; anti-homomorphic convention."""
    out=[]
    for a in range(3):
        for b in range(2):
            p={}
            if i==a+2 and j==b:p={Z:1}
            if i==a+2 and j>=2:p=add(p,X[j-2][b])
            if j==b and i<2:p=add(p,X[a][i],-1)
            if i<2 and j>=2:p=add(p,mul(X[a][i],X[j-2][b]),-1)
            out.append(p)
    return out

labels=[(i,j) for i in range(5) for j in range(5) if i!=j]+[(i,i) for i in range(4)]
vectors=[]
for i,j in labels:
    F=vf(i,j)
    if i==j:F=[add(a,b,-1) for a,b in zip(F,vf(4,4))]
    vectors.append(F)

pairs=list(combinations(range(N),2))
triples=list(combinations(range(N),3))
gpairs=list(combinations(range(24),2))

def wedge(F,G):return [add(mul(F[a],G[b]),mul(F[b],G[a]),-1) for a,b in pairs]
B=[wedge(vectors[i],vectors[j]) for i,j in gpairs]

def badd(P,Q,scale=1):return [add(p,q,scale) for p,q in zip(P,Q)]

def entry(P,i,j):
    if i==j:return {}
    if i<j:return P[pairs.index((i,j))]
    return {m:-c for m,c in P[pairs.index((j,i))].items()}

def linearized(P,Q):
    """Coefficient of t in coordinate Jacobi(pi+tq)."""
    out=[]
    for i,j,k in triples:
        d={}
        for a,b,c in [(i,j,k),(j,k,i),(k,i,j)]:
            for l in range(N):
                d=add(d,mul(entry(P,a,l),diff(entry(Q,b,c),l)))
                d=add(d,mul(entry(Q,a,l),diff(entry(P,b,c),l)))
        out.append(d)
    return out

def sparse_column(P):return {(a,m):c for a,p in enumerate(P) for m,c in p.items()}

def rank_columns(cols,p=65521,keep_certificate=False):
    piv={};pivcols=[]
    for colnum,col in enumerate(cols):
        v={r:c%p for r,c in col.items() if c%p}
        while v:
            r=min(v)
            if r not in piv:
                v={s:c*pow(v[r],-1,p)%p for s,c in v.items()}
                piv[r]=v;pivcols.append(colnum);break
            scale=v[r]
            for s,c in piv[r].items():
                z=(v.get(s,0)-scale*c)%p
                if z:v[s]=z
                elif s in v:del v[s]
    if keep_certificate:return len(piv),pivcols,list(piv)
    return len(piv)

def lie_derivative(F,P):
    out=[]
    for i,j in pairs:
        d={}
        for l in range(N):
            d=add(d,mul(F[l],diff(entry(P,i,j),l)))
            d=add(d,mul(entry(P,l,j),diff(F[i],l)),-1)
            d=add(d,mul(entry(P,i,l),diff(F[j],l)),-1)
        out.append(d)
    return out

def minor_determinant(cols,rows,colnums,p=65521):
    a=[[cols[j].get(r,0)%p for j in colnums] for r in rows]
    n=len(a);det=1
    for i in range(n):
        k=next((k for k in range(i,n) if a[k][i]),None)
        if k is None:return 0
        if k!=i:a[i],a[k]=a[k],a[i];det=-det
        det=det*a[i][i]%p
        inv=pow(a[i][i],-1,p)
        for j in range(i+1,n):
            if not a[j][i]:continue
            c=a[j][i]*inv%p
            for k in range(i+1,n):a[j][k]=(a[j][k]-c*a[i][k])%p
            a[j][i]=0
    return det

def standard():
    P=[{} for _ in pairs]
    for i in range(5):
        for j in range(i+1,5):P=badd(P,wedge(vf(i,j),vf(j,i)))
    return P



def linear_combination(coefficients, polynomials):
    out={}
    for c,p in zip(coefficients,polynomials):
        out=add(out,p,c)
    return out

# Pluecker sections p_ij, lexicographic 0 <= i < j < 5; p_01 = 1.
plucker_pairs=list(combinations(range(5),2))
chart_rows=[[{Z:1},{}],[{},{Z:1}]]+X
plucker=[add(mul(chart_rows[i][0],chart_rows[j][1]),
             mul(chart_rows[i][1],chart_rows[j][0]),-1)
         for i,j in plucker_pairs]

def gaussian(sections):
    """Five-section Gaussian map, dualized against dx0 wedge ... wedge dx5.

The coefficient of dt in wedge_i(f_i dt + d f_i) is
sum_i (-1)^i f_i df_0 wedge ... omit df_i ... wedge df_4.
Only exact integer arithmetic is used.
"""
    if len(sections)!=5:
        raise ValueError('The Gaussian map requires exactly five sections.')
    form={():{Z:1}}
    for f in sections:
        linear=[f]+[diff(f,j) for j in range(N)]
        out={}
        for inds,v in form.items():
            for j,p in enumerate(linear):
                if j in inds or not p:
                    continue
                ni=tuple(sorted(inds+(j,)))
                sign=(-1)**sum(k>j for k in inds)
                out[ni]=add(out.get(ni,{}),mul(v,p),sign)
        form={k:v for k,v in out.items() if v}
    ans=[]
    for i,j in pairs:
        complement=(0,)+tuple(k+1 for k in range(N) if k not in (i,j))
        ans.append({m:(-1)**(i+j-1)*c
                    for m,c in form.get(complement,{}).items()})
    return ans

def evaluate(polynomial,point):
    from math import prod
    return sum(c*prod(x**e for x,e in zip(point,m))
               for m,c in polynomial.items())

def pfaffian(matrix):
    """Integer Pfaffian of a skew matrix of even size."""
    n=len(matrix)
    if n==0:
        return 1
    out=0
    for j in range(1,n):
        inds=[i for i in range(n) if i not in (0,j)]
        sub=[[matrix[a][b] for b in inds] for a in inds]
        out+=(-1)**(j+1)*matrix[0][j]*pfaffian(sub)
    return out


def polynomial_pfaffian(matrix):
    """Pfaffian with entries in the exact chart polynomial ring."""
    n=len(matrix)
    if n==0:
        return {Z:1}
    out={}
    for j in range(1,n):
        inds=[i for i in range(n) if i not in (0,j)]
        sub=[[matrix[a][b] for b in inds] for a in inds]
        out=add(out,mul(matrix[0][j],polynomial_pfaffian(sub)),(-1)**(j+1))
    return out


def bivector_pfaffian(bivector):
    return polynomial_pfaffian([[entry(bivector,i,j) for j in range(N)]
                                for i in range(N)])
