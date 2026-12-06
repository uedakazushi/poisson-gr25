#!/usr/bin/env python3
"""Fivefold constant normal forms, exact tangent strata, and Bianchi reduction.

All 126 intrinsic directions are constructed on p34 != 0.  Polynomial unit
operations prove the tangent stratification on the entire three-parameter
normal form.  The 127-equation full local presentation is proved in the
manuscript using the checked complex ranks and the Schouten Jacobi identity;
its higher equations are not expanded here.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as cwr
from pathlib import Path
import json
import sympy as S
import verify_fivefold_full_local as C

V,L,P=C.V,C.L,C.P
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'fivefold_constant_strata.json'
PARAMETERS=S.symbols('alpha beta gamma')


def chart_model():
    a,b,c,d,e=[P.variable(i) for i in range(5)]
    sections=[P.add(P.mul(a,c),P.mul(b,b),-1),
        P.add(P.mul(a,e),P.mul(b,d),-1),a,
        P.add(P.mul(b,e),P.mul(c,d),-1),P.add({},c,-1),b,
        P.add({},e,-1),d,{P.Z:1}]
    def gaussian(fs):
        form={():{P.Z:1}}
        for f in fs:
            linear=[f]+[P.diff(f,j) for j in range(5)];out={}
            for inds,v in form.items():
                for j,p in enumerate(linear):
                    if j in inds or not p:continue
                    ni=tuple(sorted(inds+(j,)))
                    out[ni]=P.add(out.get(ni,{}),P.mul(v,p),(-1)**sum(k>j for k in inds))
            form={k:v for k,v in out.items() if v}
        out=[]
        for i,j in P.pairs:
            complement=(0,)+tuple(k+1 for k in range(5) if k not in (i,j))
            out.append({m:(-1)**(i+j-1)*a for m,a in form.get(complement,{}).items()} if j<5 else {})
        return out
    E=[gaussian([sections[i] for i in inds]) for inds in combinations(range(9),4)]
    weights=[]
    for q in E:
        degrees={sum(m) for p in q for m in p};assert len(degrees)==1
        weights.append(degrees.pop())
    assert Counter(weights)=={0:10,1:35,2:45,3:31,4:5}
    assert L.rank([P.sparse_column(q) for q in E])==126
    def const(row):
        return [{P.Z:row[ij]} if row.get(ij,0) else {} for ij in P.pairs]
    Q=[const({(0,2):1,(1,3):1,(1,4):1}),const({(0,3):1}),
       const({(2,4):1}),const({(3,4):1})]
    X=[[a,b],[b,c],[d,e]]
    def vf(matrix):
        out=[]
        for i,j in [(0,0),(0,1),(1,1),(2,0),(2,1)]:
            p={P.Z:matrix[i,j+3]} if matrix.get((i,j+3),0) else {}
            for k in range(3):p=P.add(p,X[k][j],matrix.get((i,k),0))
            for ell in range(2):
                p=P.add(p,X[i][ell],-matrix.get((ell+3,j+3),0))
                for k in range(3):p=P.add(p,P.mul(X[i][ell],X[k][j]),-matrix.get((ell+3,k),0))
            out.append(p)
        return out+[{}]
    matrices=V.POSITIVE_ROOTS+[{(j,i):a for (i,j),a in m.items()} for m in V.POSITIVE_ROOTS]
    matrices += [{(2,j):1} for j in [0,1,3,4]]
    matrices += [{(i,i):a for i,a in enumerate(row)} for row in V.DIAGONALS]
    return E,weights,Q,[vf(m) for m in matrices]


def manufacture_unit(M):
    """A rational elementary row operation, with no parameter inversion."""
    for j in range(len(M[0])):
        for i in range(len(M)):
            if not M[i][j]:continue
            f=S.Poly(M[i][j],*PARAMETERS)
            monomial=next((m for m,a in f.terms() if sum(m)),None)
            if monomial is None:continue
            for k in range(i):
                g=S.Poly(M[k][j],*PARAMETERS);a=g.coeff_monomial(monomial)
                if not a:continue
                ratio=f.coeff_monomial(monomial)/a
                h=S.expand(M[i][j]-ratio*M[k][j])
                if h and h.is_Number:
                    M[i]=[S.expand(x-ratio*y) for x,y in zip(M[i],M[k])]
                    return True
    return False


def unit_reduce(M):
    rank=0
    while M and M[0]:
        rc=[sum(bool(x) for x in row) for row in M]
        cc=[sum(bool(row[j]) for row in M) for j in range(len(M[0]))]
        candidates=[(rc[i]*cc[j],len(str(p)),i,j) for i,row in enumerate(M)
                    for j,p in enumerate(row) if p and p.is_Number]
        if not candidates:
            if manufacture_unit(M):continue
            T=[list(row) for row in zip(*M)]
            if manufacture_unit(T):M=[list(row) for row in zip(*T)];continue
            break
        i,j=min(candidates)[-2:];M[0],M[i]=M[i],M[0]
        for row in M:row[0],row[j]=row[j],row[0]
        pivot=M[0][0];row=[S.expand(a/pivot) for a in M[0][1:]]
        M=[[S.expand(x-a*y) for x,y in zip(r[1:],row)] if (a:=r[0]) else r[1:]
           for r in M[1:]]
        rank+=1
    return rank,[row for row in M if any(row)]


def tangent_strata(E,weights,Q):
    results=[]
    for degree in range(1,5):
        columns=[];keys=set()
        for i,w in enumerate(weights):
            if w!=degree:continue
            column=[P.sparse_column(P.linearized(q,E[i])) for q in Q]
            keys.update(k for c in column for k in c);columns.append(column)
        keys=sorted(keys)
        M=[[S.expand(sum(c.get(k,0)*a for c,a in zip(column,[1,*PARAMETERS])))
            for column in columns] for k in keys]
        shape=[len(M),len(M[0])];rank,remainder=unit_reduce(M)
        if degree!=2:
            assert rank=={1:10,3:31,4:5}[degree] and not remainder
            results.append({'degree':degree,'shape':shape,'constant_unit_rank':rank})
            continue
        assert rank==40
        N=S.Matrix(remainder);minors=set()
        for ii in combinations(range(N.rows),2):
            for jj in combinations(range(N.cols),2):
                p=S.expand(N[ii[0],jj[0]]*N[ii[1],jj[1]]-N[ii[0],jj[1]]*N[ii[1],jj[0]])
                if p:minors.add(S.Poly(p,*PARAMETERS).monic().as_expr())
        G=S.groebner(sorted(minors,key=str),*PARAMETERS,order='grevlex')
        assert list(G)==[PARAMETERS[0]-1,PARAMETERS[1]-1]
        G1=S.groebner(list(N),*PARAMETERS,order='grevlex');assert list(G1)==[1]
        ii,jj=next((ii,jj) for ii in combinations(range(N.rows),2)
                   for jj in combinations(range(N.cols),2)
                   if S.expand(N[ii[0],jj[0]]*N[ii[1],jj[1]]-N[ii[0],jj[1]]*N[ii[1],jj[0]]))
        assert all(S.expand(N.extract([*ii,i],[*jj,j]).det())==0
                   for i in range(N.rows) for j in range(N.cols))
        results.append({'degree':2,'shape':shape,'constant_unit_rank':40,
            'residual_matrix':[[str(p) for p in row] for row in remainder],
            'rank_at_most_one_ideal':[str(p) for p in G],
            'rank_zero_ideal':['1'],'rank_at_most_two_identically':True,
            'generic_rank':42,'rank_on_alpha_beta_equal_one':41})
    return results


def orbit_check(Q,lie):
    x,y,z,w,h,s,t=S.symbols('x y z w h s t')
    general=S.Matrix([[0,0,1,x,s],[0,0,0,y,z],[-1,0,0,t,w],
                      [-x,-y,-t,0,h],[-s,-z,-w,-h,0]])
    shear=S.eye(5);shear[3,0]=t;shear[3,1]=-s
    shear[4,1]=t;shear[4,2]=-s
    transformed=shear*general*shear.T
    normalized=general.subs({s:0,t:0,h:h+s*t-s*z-t*y},simultaneous=True)
    assert all(S.expand(v)==0 for v in transformed-normalized)
    reflection=S.Matrix([[0,0,S.I,0,0],[0,S.I,0,0,0],[S.I,0,0,0,0],
                         [0,0,0,0,-S.I],[0,0,0,-S.I,0]])
    zero_cross=general.subs({s:0,t:0})
    assert reflection*zero_cross*reflection.T==zero_cross.subs({x:w,w:x,y:z,z:y},simultaneous=True)
    q=V.combine(dict(enumerate([1,*PARAMETERS])),Q)
    linear=[0,4,8,9,12,13,14]
    rows=[]
    for v in [lie[i] for i in linear]:
        b=P.lie_derivative(v,q)
        assert all(all(m==P.Z for m in p) for p in b)
        rows.append([p.get(P.Z,0) for ij,p in zip(P.pairs,b) if ij[1]<5])
    rows += [[p.get(P.Z,0) for ij,p in zip(P.pairs,b) if ij[1]<5] for b in Q[1:]]
    determinant=S.factor(S.Matrix(rows).det());assert determinant!=0 and not determinant.free_symbols
    horizontal=lambda b:P.sparse_column([p if ij[1]<3 else {} for ij,p in zip(P.pairs,b)])
    negative=[lie[i] for i in [5,6,7]]
    assert all(not horizontal(P.lie_derivative(v,b)) for v in negative for b in Q[1:])
    assert L.rank([horizontal(P.lie_derivative(v,Q[0])) for v in negative])==3
    assert all(not any(P.lie_derivative(lie[i],b)) for i in [1,2,3,10,11] for b in Q)
    # The (a,b,c,d) Pfaffian is -1 on the whole family.
    pf=lambda i,j:P.entry(q,i,j).get(P.Z,0)
    assert S.expand(pf(0,1)*pf(2,3)-pf(0,2)*pf(1,3)+pf(0,3)*pf(1,2))==-1
    return {'constant_family_and_linear_orbit_determinant':str(determinant),
            'orbit_dimension_everywhere':10,'stabilizer_identity_component':'Ga5',
            'Poisson_rank_everywhere':4,
            'normal_form_equivalence':'(alpha,beta,gamma) ~ (beta,alpha,gamma)',
            'semisimple_horizontal_torus_weights':[[3,1],[1,1],[-1,1],[-3,1],[0,2]],
            'semisimple_horizontal_reflection':[3,2,1,0,4],
            'unipotent_normalized_last_coordinate':'h+s*t-s*z-t*y'}


def bianchi_data(E,weights,Q,lie):
    q=Q[0];D=L.Span();coordinates=L.Span()
    for i,b in enumerate(E):
        D.add(P.sparse_column(P.linearized(q,b)),i)
        coordinates.add(P.sparse_column(b),i)
    O=L.Span();orbit=[]
    for v in lie:
        rem,row=coordinates.solve(P.sparse_column(P.lie_derivative(v,q)));assert not rem
        if O.add(row,len(orbit))[0]:orbit.append(row)
    normal=[]
    for b in Q[1:]:
        rem,row=coordinates.solve(P.sparse_column(b));assert not rem
        assert O.add(row,len(orbit)+len(normal))[0];normal.append(row)
    for row in D.relations:
        if O.add(row,len(orbit)+len(normal))[0]:normal.append(row)
    assert (len(D),len(orbit),len(normal))==(88,10,28)
    N1=[row for row in normal if weights[next(iter(row))]==1]
    basis=[V.combine(row,E) for row in N1];coefficient_rows={}
    for i,j in cwr(range(22),2):
        rem,_=D.solve(P.sparse_column(P.linearized(basis[i],basis[j])))
        for k,a in rem.items():coefficient_rows.setdefault(k,{})[i,j]=a*(1 if i==j else 2)
    quadrics=L.reduced_rows(list(coefficient_rows.values()))
    assert len(quadrics)==3
    targets={s:L.Span() for s in range(9)};polynomials={s:[] for s in range(9)}
    for n,(i,j) in enumerate(cwr(range(126),2)):
        b=P.linearized(E[i],E[j]);s=weights[i]+weights[j]
        if targets[s].add(P.sparse_column(b),n)[0]:polynomials[s].append(b)
    def differential(t):
        out=[]
        for inds in combinations(range(5),4):
            p={}
            for j,k in enumerate(inds):
                ti=P.triples.index(inds[:j]+inds[j+1:])
                for ell in range(5):
                    p=P.add(p,P.mul(P.entry(q,k,ell),P.diff(t[ti],ell)),(-1)**j)
            out.append(p)
        return out
    assert all(not any(differential(P.linearized(q,b))) for b in E)
    counts=[]
    for s in range(9):
        rank=L.rank([P.sparse_column(differential(t)) for t in polynomials[s]])
        image=sum(weights[i]==s for i in D.selected)
        counts.append([len(polynomials[s]),image,rank,len(polynomials[s])-image-rank])
    assert counts==[[0,0,0,0],[10,10,0,0],[50,42,5,3],[104,31,24,49],
                    [139,5,70,64],[105,0,94,11],[39,0,39,0],[3,0,3,0],[0,0,0,0]]
    return {'base_parameters':[0,0,0],'full_tangent_dimension':38,
            'normal_basis_chart_Euler_coordinates':[C.encode(row) for row in normal],
            'weight_one_normal_basis_chart_Euler_coordinates':[C.encode(row) for row in N1],
            'first_three_quadrics':[C.encode(row) for row in quadrics],
            'complex_dimensions_target_image_next_cohomology':counts,
            'full_local_generating_equation_counts':[3,49,64,11],
            'full_local_generating_equation_bound':127,'maximum_positive_weight':5,
            'higher_generators_not_expanded':True,'component_exhaustiveness_not_claimed':True}


def compute():
    E,weights,Q,lie=chart_model()
    return {'version':'v0.17','date':'2026-12-06','field':'Q',
            'chart':'p34 != 0; coordinates a,b,c,d,e',
            'chart_Euler_sections':['ac-b^2','ae-bd','a','be-cd','-c','b','-e','d','1'],
            'chart_Euler_weights':weights,'orbit_normal_form':orbit_check(Q,lie),
            'full_tangent_strata':tangent_strata(E,weights,Q),
            'full_Bianchi_reduction':bianchi_data(E,weights,Q,lie)}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,separators=(',',':'))+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: constant A3/S2 normal forms; tangent 38/39 strata; full 127-equation Bianchi reduction.')
