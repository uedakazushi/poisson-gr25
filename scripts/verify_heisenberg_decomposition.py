#!/usr/bin/env python3
"""Exact decomposition of the full twelve-variable Heisenberg Jacobi ideal.

Requires Singular (tested with 4.4.1); Python uses only its standard library.
Use --singular /path/to/Singular when it is not on PATH.  All polynomial
identities and ideal operations are in characteristic zero.  No primary
decomposition heuristic or numerical algebraic geometry is used.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import shutil
import subprocess

import polyvectors as P
import verify_heisenberg_families as H
import verify_genus4_component as B

CERTIFICATE = Path(__file__).resolve().parents[1]/'certificates'/'heisenberg_decomposition.json'
ZERO = (Q(0),)*4
ONE = (Q(1),Q(0),Q(0),Q(0))


def ka(a,b): return tuple(x+y for x,y in zip(a,b))
def kn(a): return tuple(-x for x in a)
def ks(a,c): return tuple(c*x for x in a)


def km(a,b):
    c=[Q(0)]*7
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    for i in range(6,3,-1):
        for j in range(1,5): c[i-j]-=c[i]
    return tuple(c[:4])


def kp(n):
    n%=5
    return tuple(Q(int(i==n)) for i in range(4)) if n<4 else (-Q(1),)*4


def rref(A,field=False):
    if field:
        zero,one,add,neg,mul,inv=ZERO,ONE,ka,kn,km,ki
    else:
        A=[[Q(x) for x in row] for row in A]
        zero,one=Q(0),Q(1)
        add=lambda x,y:x+y
        neg=lambda x:-x
        mul=lambda x,y:x*y
        inv=lambda x:1/x
    A=[row[:] for row in A];piv=[];r=0
    for j in range(len(A[0])):
        k=next((k for k in range(r,len(A)) if A[k][j]!=zero),None)
        if k is None: continue
        A[k],A[r]=A[r],A[k]
        c=inv(A[r][j]);A[r]=[mul(a,c) for a in A[r]]
        for k in range(len(A)):
            if k==r or A[k][j]==zero: continue
            c=A[k][j];A[k]=[add(a,neg(mul(c,b))) for a,b in zip(A[k],A[r])]
        piv.append(j);r+=1
        if r==len(A):break
    return A,piv


@lru_cache(None)
def ki(a):
    assert a!=ZERO
    columns=[km(a,kp(i)) for i in range(4)]
    A=[[columns[j][i] for j in range(4)]+[ONE[i]] for i in range(4)]
    R,piv=rref(A)
    assert piv==[0,1,2,3]
    b=tuple(R[i][-1] for i in range(4))
    assert km(a,b)==ONE
    return b


def transpose(A): return list(map(list,zip(*A)))


def nullspace(A,field=False):
    R,piv=rref(A,field);zero,one=(ZERO,ONE) if field else (Q(0),Q(1))
    neg=kn if field else lambda x:-x
    out=[]
    for j in range(len(A[0])):
        if j in piv:continue
        v=[zero]*len(A[0]);v[j]=one
        for i,p in enumerate(piv):v[p]=neg(R[i][j])
        out.append(v)
    return out


def ksum(xs):
    s=ZERO
    for a in xs:s=ka(s,a)
    return s


def kmm(A,B):
    return [[ksum(km(a,b) for a,b in zip(row,col)) for col in zip(*B)] for row in A]


def all_planes():
    sine=lambda k:ks(ka(kp(k),kn(kp(-k))),Q(1,5))
    F=[[ZERO]*12 for _ in range(12)]
    for d in (1,2):
        for D in (1,2):
            for r in range(5):F[2+(D-1)*5+r][d-1]=sine(d*D)
    for d in (1,2):
        for r in range(5):
            col=2+(d-1)*5+r
            for k in (1,2):F[k-1][col]=sine(d*k)
            for D in (1,2):
                for R in range(5):F[2+(D-1)*5+R][col]=sine(d*R+D*(r-2*d))
    assert kmm(F,F)==[[ks(ONE,-int(i==j)) for j in range(12)] for i in range(12)]
    phases=[0,0]+[d*(r-d)%5 for d in (1,2) for r in range(5)]
    planes=[]
    for j in (0,1):
        M=[[ZERO]*3 for _ in range(12)]
        M[0][0]=ONE;M[1][1]=ONE
        M[3][2]=ks(ONE,3 if j==0 else -1);M[9][2]=ks(ONE,1 if j==0 else 3)
        planes.append(M);FM=kmm(F,M)
        for k in range(5):
            planes.append([[km(kp(k*phases[i]),c) for c in row] for i,row in enumerate(FM)])
    return planes


def kstr(a):
    return '+'.join('('+str(c)+')'+('*z^'+str(i) if i else '') for i,c in enumerate(a) if c) or '0'


def linear_string(a,labels,field=False):
    return '+'.join('('+ (kstr(c) if field else str(c))+')*'+v
                    for c,v in zip(a,labels) if c!=(ZERO if field else 0)) or '0'


def quadratic_string(a,labels,pairs):
    return '+'.join('('+str(c)+')*'+labels[pairs[k][0]]+'*'+labels[pairs[k][1]]
                    for k,c in sorted(a.items()) if c) or '0'


def curve_coordinates(basis,curves,hcert):
    hs=[P.sparse_column(q) for q in basis]
    keys=hcert['rows']
    A=[[v.get(k,0) for v in hs] for k in keys]
    inv=H.inverse_matrix(A)
    out=[]
    for curve in curves:
        cols=[]
        for q in curve:
            v=P.sparse_column(q)
            c=[sum(a*v.get(k,0) for a,k in zip(row,keys)) for row in inv]
            check={}
            for a,h in zip(c,hs):check=P.add(check,h,a)
            assert check==v
            cols.append(c)
        out.append(transpose(cols))
    return out


def curve_ideal(N,labels,pairs):
    _,piv=rref(transpose(N));assert len(piv)==6
    inv=H.inverse_matrix([N[i] for i in piv])
    u=[[Q(0)]*12 for _ in range(6)]
    for i,row in enumerate(inv):
        for j,c in zip(piv,row):u[i][j]=c
    polys=[linear_string(a,labels) for a in nullspace(transpose(N))]
    for i,j in combinations(range(5),2):
        a=H.linear_product(u[i],u[j+1],pairs)
        b=H.linear_product(u[i+1],u[j],pairs)
        polys.append(quadratic_string(P.add(a,b,-1),labels,pairs))
    assert len(polys)==16
    return polys


def minimal(gs):
    out=[]
    for m in sorted(set(gs),key=lambda g:(sum(g),g)):
        if not any(all(a<=b for a,b in zip(g,m)) for g in out):out.append(m)
    return tuple(sorted(out))


def padd(a,b):
    c=[0]*max(len(a),len(b))
    for i,x in enumerate(a):c[i]+=x
    for i,x in enumerate(b):c[i]+=x
    while c and c[-1]==0:c.pop()
    return tuple(c)


def shift(a,k):return (0,)*k+a if a else ()


@lru_cache(None)
def numerator(gs,n):
    if not gs:return (1,)
    if not any(gs[0]):return ()
    counts=[sum(m[i]>0 for m in gs) for i in range(n)]
    i=max(range(n),key=lambda i:(counts[i],-max(m[i] for m in gs)))
    m=max(g[i] for g in gs)
    slices=[numerator(minimal(g[:i]+g[i+1:] for g in gs if g[i]<=k),n-1)
            for k in range(m+1)]
    ans=()
    for k in range(m):
        h=slices[k];ans=padd(ans,shift(padd(h,tuple(-c for c in shift(h,1))),k))
    return padd(ans,shift(slices[-1],m))


def hilbert_data(polys):
    mons=minimal(tuple(next(iter(f))) for f in polys)
    h=list(numerator(mons,12));n=12
    while h and sum(h)==0:
        a=[];s=0
        for c in h[:-1]:s+=c;a.append(s)
        assert -s==h[-1]
        h=a;n-=1
    return {'numerator':h,'denominator_power':n}


def read_polys(path,rational=True):
    out=[]
    for line in path.read_text().splitlines():
        row={}
        for term in line.split(';'):
            if not term:continue
            c,e=term.split('|')
            # This also checks descent from Q(zeta) to Q for every coefficient.
            row[tuple(map(int,e.split(',')))]=Q(c) if rational else 1
        out.append(row)
    return out


def compute_certificate(binary):
    labels,_,basis,hcert=H.invariant_basis()
    pairs,equations=H.jacobi_quadrics(basis);assert len(equations)==23
    plus,_=H.pure_family(basis,1);minus,_=H.pure_family(basis,-1)
    gaussian=H.gaussian_curve()
    curves=[plus,minus,gaussian,[H.reflection(q) for q in gaussian]]
    coordinates=curve_coordinates(basis,curves,hcert)
    plane_matrices=all_planes()
    plane_ideals=[]
    for M in plane_matrices:
        for equation in equations:
            for u in range(3):
                for v in range(u,3):
                    ans=ZERO
                    for k,c in equation.items():
                        i,j=pairs[k];a=km(M[i][u],M[j][v])
                        if u!=v:a=ka(a,km(M[i][v],M[j][u]))
                        ans=ka(ans,ks(a,c))
                    assert ans==ZERO
        plane_ideals.append(nullspace(transpose(M),True))
    dimensions=Counter()
    for i,j in combinations(range(12),2):
        _,piv=rref(plane_ideals[i]+plane_ideals[j],True)
        dimensions[12-len(piv)]+=1
    assert dimensions=={0:60,2:6}

    with TemporaryDirectory(prefix='gr25-heisenberg-') as directory:
        d=Path(directory)
        script='LIB "primdec.lib";\nring r=(0,z),('+','.join(labels)+'),dp;\n'
        script+='minpoly=z^4+z^3+z^2+z+1;\noption(redSB);\n'
        script+='ideal I='+','.join(quadratic_string(a,labels,pairs) for a in equations)+';\n'
        for i,L in enumerate(plane_ideals):
            script+='ideal P'+str(i)+'='+','.join(linear_string(a,labels,True) for a in L)+';\n'
        script+='ideal K=P0;\n'
        for i in range(1,12):script+='K=intersect(K,P'+str(i)+');\n'
        script+='K=std(K);\n'
        for i,N in enumerate(coordinates):
            script+='ideal C'+str(i)+'='+','.join(curve_ideal(N,labels,pairs))+';\n'
        script+='poly g=c1*b21-3*c2*b21-b20*b23+b24^2;\nideal N=std(sat(I,ideal(g)));\n'
        script+='ideal NN=quotient(N,ideal(g));\nif(size(reduce(NN,N))!=0){ERROR("not g saturated");}\n'
        script+='ideal U=K;\n'
        for i in range(4):script+='U=intersect(U,C'+str(i)+');\n'
        script+='U=std(intersect(U,N));\nideal GI=std(I);\n'
        script+='if(size(reduce(I,U))!=0){ERROR("Jacobi inclusion failed");}\n'
        script+='if(size(reduce(U,GI))!=0){ERROR("reverse inclusion failed");}\n'
        script+='proc emitIdeal(ideal A,string dest){A=std(A);int i;poly a;string s;'
        script+='for(i=1;i<=size(A);i++){a=A[i];s="";while(a!=0){'
        script+='s=s+string(leadcoef(a))+"|"+string(leadexp(a))+";";a=a-lead(a);}write(dest,s);}}\n'
        for name,ideal in [('jacobi','GI'),('planes','K'),('bring','N')]:
            script+='emitIdeal('+ideal+',"'+str(d/(name+'.txt'))+'");\n'
        components=['P'+str(i) for i in range(12)]+['C'+str(i) for i in range(4)]+['N']
        script+='list LL='+','.join(components)+';int i,j;ideal A,BB,J;\n'
        script+='for(i=1;i<=size(LL);i++){for(j=i+1;j<=size(LL);j++){'
        script+='A=LL[i];BB=LL[j];J=std(A+BB);'
        script+='emitIdeal(J,"'+str(d)+'/intersection_"+string(i-1)+"_"+string(j-1)+".txt");}}\n'
        script+='print("EXACT_HEISENBERG_DECOMPOSITION_OK");\nquit;\n'
        source=d/'verify.sing';source.write_text(script)
        result=subprocess.run([binary,'-q',str(source)],capture_output=True,text=True,check=True)
        assert 'EXACT_HEISENBERG_DECOMPOSITION_OK' in result.stdout,result.stdout+result.stderr
        assert '?' not in result.stdout,result.stdout
        jacobi=read_polys(d/'jacobi.txt');planes=read_polys(d/'planes.txt');bring=read_polys(d/'bring.txt')
        intersections={}
        for i,j in combinations(range(17),2):
            intersections[str(i)+','+str(j)]=hilbert_data(read_polys(d/('intersection_'+str(i)+'_'+str(j)+'.txt'),False))

    assert len(jacobi)==96 and len(bring)==51
    degrees=Counter(sum(next(iter(f))) for f in jacobi)
    assert degrees=={2:23,3:37,4:25,5:7,6:4}
    assert all(sum(m)==2 for f in bring for m in f)
    C=B.coefficients();new_quadrics=[]
    for f in bring:
        ans={};encoded={}
        for m,c in f.items():
            indices=[i for i,e in enumerate(m) for _ in range(e)]
            assert len(indices)==2
            i,j=indices
            ans=B.add(ans,B.multiply(C[i],C[j]),c)
            encoded[str(pairs.index((i,j)))]=str(c)
        assert not B.remainder(ans)
        new_quadrics.append(encoded)
    hj=hilbert_data(jacobi);hp=hilbert_data(planes);hb=hilbert_data(bring)
    assert hj=={'numerator':[1,9,22,0,-18,-2],'denominator_power':3}
    assert hp=={'numerator':[1,9,18,-22,3,3],'denominator_power':3}
    assert hb=={'numerator':[1,10,4],'denominator_power':2}
    return {
        'schema_version':1,
        'arithmetic':'Q(zeta_5), with every computed union and Bring ideal coefficient in Q',
        'jacobi_generator_count':23,
        'jacobi_groebner_degrees':{str(k):v for k,v in sorted(degrees.items())},
        'jacobi_groebner_leading_monomials':[list(next(iter(f))) for f in jacobi],
        'plane_count':12,
        'plane_pairwise_intersection_dimensions':{str(k):v for k,v in sorted(dimensions.items())},
        'saturating_polynomial':'c1*b21-3*c2*b21-b20*b23+b24^2',
        'bring_quadrics_in_heisenberg_monomial_order':new_quadrics,
        'bring_g_saturated':True,
        'bring_quadrics_exact_parameter_remainders_zero':51,
        'both_ideal_inclusions_verified':True,
        'jacobi_hilbert_series':hj,
        'plane_union_hilbert_series':hp,
        'bring_hilbert_series':hb,
        'component_order':[str(i) for i in range(12)]+['pure_plus','pure_minus','gaussian','reflected_gaussian','bring'],
        'pairwise_scheme_intersection_hilbert_series':intersections,
        'geometric_component_count':17,
        'radicality_uses_geometric_prime_proof_in_manuscript':True,
        'full_poisson_classification_claimed':False,
    }


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--singular',default=os.environ.get('SINGULAR') or shutil.which('Singular'))
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    if not args.singular:parser.error('Singular is required: specify --singular /path/to/Singular')
    result=json.loads(json.dumps(compute_certificate(args.singular)))
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n');print('wrote',CERTIFICATE)
    else:
        assert result==json.loads(CERTIFICATE.read_text());print('full Heisenberg decomposition certificate verified')
    print('12 affine 3-planes + 4 quintic cones + degree-15 Bring cone; exact ideal equality')
