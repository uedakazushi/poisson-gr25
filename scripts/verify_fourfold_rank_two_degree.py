#!/usr/bin/env python3
"""Every non-Gaussian rank-at-most-two fourfold structure has degree <=2.

The rank condition and Jacobi condition are imposed in all 56 directions.
The quartic open is exactly the Gaussian big cell.  Every nonzero pure cubic
rank-two point is smooth in the full rank-two scheme, uniformly on eight
strata, by polynomial left inverses with determinant one.  Degree contraction
then proves the global reduction in the accompanying manuscript.  The two
nonzero SL2 types in the Gaussian pure-quadratic A3 are also smooth in the
full rank-two scheme, excluding this highest-term type for non-Gaussian points.
"""
from argparse import ArgumentParser
from itertools import combinations, permutations
from pathlib import Path
import json

import verify_fourfold_residual as R

F,L,P,Q=R.F,R.L,R.P,R.Q
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fourfold_rank_two_degree.json'
QUADRATIC_SECTIONS=[0,1,3]
LINEAR_SECTIONS=[2,4,5,6]


def degree(q):
    return max(sum(m) for row in q for m in row)


def derivative(q,b):
    j=P.sparse_column(P.linearized(q,b));p=R.pfaffian(q,b)
    return {('j',k):a for k,a in j.items()}|{('p',k):a for k,a in p.items()}


def quartic_big_cell(basis,combined):
    weights=[4-degree(b) for b in basis]
    equations=[]
    for row in combined:
        f={}
        for m,a in row.items():L.accumulate(f,{tuple(i for i in m if i!=1):Q(a)},1)
        if f:equations.append(f)
    linear=L.Span()
    for i in range(56):linear.add({k:f.get((i,),0) for k,f in enumerate(equations)},i)
    images=linear.selected
    free=[i for i in range(56) if i not in images+[1]]
    assert len(images)==40 and len(free)==15
    pivots={};residual=[]
    for f in equations:
        f=f.copy()
        while True:
            i=next((i for i in images if f.get((i,),0)),None)
            if i is None:
                if f:residual.append(f)
                break
            a=f[(i,)]
            if i not in pivots:
                pivots[i]={m:c/a for m,c in f.items()};break
            L.accumulate(f,pivots[i],-a)
    for i in reversed(images):
        for j in images:
            if i!=j and pivots[j].get((i,),0):
                L.accumulate(pivots[j],pivots[i],-pivots[j][(i,)])
    subs={i:{(k,):Q(1)} for k,i in enumerate(free)};cache={}
    for i in sorted(images,key=lambda i:(weights[i],i)):
        f=pivots[i].copy();del f[(i,)]
        assert all(weights[j]<weights[i] for m in f if len(m)>1 for j in m)
        subs[i]={m:-a for m,a in R.G.evaluate_quadratic(f,subs,cache).items()}
    assert all(not R.G.evaluate_quadratic(f,subs,cache) for f in pivots.values())
    assert all(not R.G.evaluate_quadratic(f,subs,cache) for f in residual)
    # The solutions are precisely the Gaussian [I_3|A] chart on columns 0,1,3.
    pivot=[0,1,3];other=[2,4,5,6,7]
    matrix=[[{} for _ in range(8)] for _ in range(3)]
    for r in range(3):matrix[r][pivot[r]]={():Q(1)}
    for r in range(3):
        for j in other:
            choice=tuple(sorted([pivot[k] for k in range(3) if k!=r]+[j]))
            permutation=[choice.index(j if k==r else pivot[k]) for k in range(3)]
            sign=(-1)**sum(a>b for k,a in enumerate(permutation) for b in permutation[k+1:])
            i=F.CHOICES.index(choice)
            matrix[r][j]={(free.index(i),):Q(sign)}
    plucker={}
    for i,choice in enumerate(F.CHOICES):
        row={}
        for permutation in permutations(range(3)):
            sign=(-1)**sum(a>b for k,a in enumerate(permutation) for b in permutation[k+1:])
            term={():Q(sign)}
            for r,c in enumerate(permutation):term=R.G.multiply(term,matrix[r][choice[c]])
            L.accumulate(row,term,1)
        plucker[i]=row
    assert plucker[1]=={():Q(1)}
    assert all(subs[i]==plucker[i] for i in free+images)
    return {'normalized_coordinate':1,'image_Euler_indices':images,
            'free_Euler_indices':free,'free_weights':[weights[i] for i in free],
            'residual_ideal_zero':True,'Gaussian_minor_identity':True,
            'image_substitutions_sha256':R.G.digest([[i,R.G.encode(subs[i])] for i in images])}


def oriented_index(pair,j):
    ix=tuple(pair)+(j,)
    sign=(-1)**sum(a>b for k,a in enumerate(ix) for b in ix[k+1:])
    return F.CHOICES.index(tuple(sorted(ix))),sign


def cubic_scheme(basis):
    indices=[i for i,b in enumerate(basis) if degree(b)==3]
    cubic=[basis[i] for i in indices]
    equations=L.reduced_rows(F.coefficient_equations(cubic)+R.pfaffian_equations(cubic))
    coordinates=[]
    for pair in combinations(QUADRATIC_SECTIONS,2):
        row=[]
        for j in LINEAR_SECTIONS:
            i,sign=oriented_index(pair,j);row.append((indices.index(i),sign))
        coordinates.append(row)
    minors=[]
    for a,b in combinations(range(3),2):
        for c,d in combinations(range(4),2):
            row={}
            for r,s,sign in [(coordinates[a][c],coordinates[b][d],1),
                             (coordinates[a][d],coordinates[b][c],-1)]:
                L.accumulate(row,{tuple(sorted((r[0],s[0]))):Q(sign*r[1]*s[1])},1)
            minors.append(row)
    assert len(equations)==18 and equations==L.reduced_rows(minors)
    return {'Euler_indices':indices,'quadratic_span_dimension':18,
            'ideal_equals_3_by_4_rank_one_minors':True,
            'matrix_coordinates':coordinates}


def cubic_uniform_smoothness(basis):
    # For each of the two SL2 types of A in Lambda^2 Q, these four strata
    # cover P(L): a!=0; a=0,d!=0; a=d=0,b!=0; only c!=0.
    variations={0:[1,2,3],2:[1,3],1:[3],3:[]}
    results=[]
    for pair in [(0,1),(0,3)]:
        qs=[]
        for j in LINEAR_SECTIONS:
            i,sign=oriented_index(pair,j)
            qs.append(P.badd(F.zero(),basis[i],sign))
        for patch in [0,2,1,3]:
            pivot=set(pair+(LINEAR_SECTIONS[patch],))
            normal=[i for i,c in enumerate(F.CHOICES) if len(pivot.intersection(c))<=1]
            image=L.Span()
            for i in normal:image.add(derivative(qs[patch],basis[i]),i)
            assert len(normal)==len(image)==40
            # Projection rho is defined by this exact sparse elimination.
            assert all(image.solve(derivative(qs[patch],basis[i]))[1]=={i:1}
                       for i in normal)
            coefficients=[];graph={i:set() for i in normal}
            for k in variations[patch]:
                entries=[]
                for i in normal:
                    _,row=image.solve(derivative(qs[k],basis[i]))
                    for j,a in sorted(row.items()):
                        entries.append([j,i,str(a)]);graph[i].add(j)
                coefficients.append([k,entries])
            left=set(normal);order=[]
            while left:
                zeros=sorted(i for i in left if not(graph[i]&left))
                assert zeros, 'A common triangular ordering must exist'
                order.extend(zeros);left.difference_update(zeros)
            position={i:k for k,i in enumerate(order)}
            assert all(position[j]<position[i] for i,targets in graph.items() for j in targets)
            results.append({'quadratic_section_pair':list(pair),'linear_patch':patch,
                            'variable_linear_indices':variations[patch],
                            'normal_Euler_indices':normal,'triangular_order':order,
                            'projected_linear_matrices':coefficients,
                            'projected_determinant':'1','full_Jacobi_Pfaffian_rank':40})
    return results


def gaussian_quadratic_smoothness(basis):
    # G3=Lambda^2<Q0,Q1,Q2> wedge 1.  Its projectivization is the
    # adjoint SL2 module, with nilpotent and semisimple orbit representatives.
    results=[]
    for i,choice,kind in [(5,(0,1,7),'nilpotent'),(14,(0,3,7),'semisimple')]:
        assert F.CHOICES[i]==choice and degree(basis[i])==2
        assert not any(P.linearized(basis[i],basis[i])) and not R.pfaffian(basis[i])
        image=L.Span()
        for j,b in enumerate(basis):image.add(derivative(basis[i],b),j)
        assert len(image)==40
        results.append({'SL2_type':kind,'representative_Euler_index':i,
                        'representative_section_indices':list(choice),
                        'independent_direction_Euler_indices':image.selected,
                        'full_Jacobi_Pfaffian_rank':40,'full_tangent_dimension':16})
    return results


def compute():
    basis,span,fields=F.model()
    combined=L.reduced_rows(F.coefficient_equations(basis)+R.pfaffian_equations(basis))
    assert len(combined)==213
    return {'date':'2026-12-06','version':'v0.17','field':'Q',
            'full_rank_two_quadratic_span_dimension':len(combined),
            'quartic_open':quartic_big_cell(basis,combined),
            'pure_cubic_scheme':cubic_scheme(basis),
            'all_cubic_strata':cubic_uniform_smoothness(basis),
            'Gaussian_pure_quadratic_A3':gaussian_quadratic_smoothness(basis),
            'geometric_conclusion':'Every non-Gaussian rank-at-most-two structure has chart degree <=2.',
            'quadratic_highest_term_conclusion':'A nonzero quadratic highest term of a non-Gaussian point lies in G7, L3 or T3 and is not in G3.',
            'full_classification':'not asserted; lower-degree strata remain'}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();data=json.loads(json.dumps(compute()))
    if args.write:CERTIFICATE.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:assert data==json.loads(CERTIFICATE.read_text())
    print('PASS: quartic Gaussian big cell, cubic Segre scheme, eight uniform smooth strata, two smooth quadratic G3 types')


if __name__=='__main__':main()
