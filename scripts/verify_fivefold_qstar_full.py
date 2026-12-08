#!/usr/bin/env python3
"""Full 33-variable relative model at q*=E125-E103 (2026-12-09 / v0.47).

All four zero-weight parameters and all 29 positive normal directions are
retained.  Four finite matrix inverses eliminate the 84 image directions;
their determinants are units at the origin.  The manuscript proves the
formal orbit factor and ideal-theoretic Bianchi reduction, not a finite-jet
extrapolation.  No primary decomposition of the relative model is claimed.
"""
from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
from itertools import combinations_with_replacement as cwr
import sys,json,time
import sympy as S
from flint import fmpq as F,fmpq_mat
import verify_fivefold_constant_strata as C
L,P,V=C.L,C.P,C.V
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_qstar_full.json'

def constant(terms):
    return [{P.Z:F(terms.get(ij,0))} if terms.get(ij,0) else {} for ij in P.pairs]

def basis():
    E,degrees,_,lie=C.chart_model()
    q=constant({(0,2):1,(3,4):1})
    D=L.Span();coordinates=L.Span()
    for i,b in enumerate(E):
        D.add(P.sparse_column(P.linearized(q,b)),i)
        coordinates.add(P.sparse_column(b),i)
    O=L.Span();orbit=[];selected_lie=[]
    for j,field in enumerate(lie):
        rem,row=coordinates.solve(P.sparse_column(P.lie_derivative(field,q)));assert not rem
        if O.add(row,len(orbit))[0]:orbit.append(row);selected_lie.append(j)
    normal=[]
    for ij in [(0,3),(1,3),(1,4),(2,4)]:
        rem,row=coordinates.solve(P.sparse_column(constant({ij:1})));assert not rem
        assert O.add(row,len(orbit)+len(normal))[0];normal.append(row)
    for row in D.relations:
        if O.add(row,len(orbit)+len(normal))[0]:normal.append(row)
    degree=lambda row:C.C.degree(row,degrees)
    normal=sorted(normal,key=degree)
    assert (len(D),len(orbit),len(normal))==(84,9,33)
    assert Counter(degree(r) for r in normal)=={0:4,1:22,2:7}
    assert L.rank(orbit+normal+[{i:F(1)} for i in D.selected])==126
    return E,degrees,q,D,orbit,normal,selected_lie

def matrices(data,full_determinants=False):
    E,degrees,q,D,orbit,normal,_=data
    zero=[V.combine(row,E) for row in normal[:4]]
    variables=S.symbols('x y z w')
    report=[]
    for degree in range(1,5):
        indices=[i for i in D.selected if degrees[i]==degree]
        position={i:j for j,i in enumerate(indices)}
        entries=[];matrix=S.eye(len(indices))
        for j,i in enumerate(indices):
            rem,c=D.solve(P.sparse_column(P.linearized(q,E[i])))
            assert not rem and c=={i:F(1)}
            for a,z in enumerate(zero):
                _,c=D.solve(P.sparse_column(P.linearized(z,E[i])))
                assert set(c)<=set(indices)
                for k,value in sorted(c.items()):
                    entries.append([position[k],j,a,str(value)])
                    matrix[position[k],j]+=variables[a]*S.Rational(str(value))
        assert matrix.subs(dict.fromkeys(variables,0))==S.eye(len(indices))
        determinant=S.factor(matrix.det(method='domain-ge')) if full_determinants or degree!=2 else None
        if determinant is not None:assert determinant.subs(dict.fromkeys(variables,0))==1
        report.append({'degree':degree,'image_dimension':len(indices),'indices':indices,
                       'linear_entries':entries,'matrix_at_origin':'identity',
                       'determinant_at_origin':1})
        if degree!=2:report[-1]['determinant']=str(determinant)
        print('inverse degree',degree,'size',len(indices),'entries',len(entries),'unit at origin',flush=True)
    return report


def residual_targets(data):
    """Use ALL Euler bracket pairs, including zero-weight directions."""
    from itertools import combinations
    E,degrees,q,D,orbit,normal,_=data
    targets={w:L.Span() for w in range(9)}
    full={w:L.Span() for w in range(9)}
    vectors={w:[] for w in range(9)}
    for i,j in cwr(range(126),2):
        weight=degrees[i]+degrees[j]
        column=P.sparse_column(P.linearized(E[i],E[j]))
        full[weight].add(column,len(vectors[weight]))
        rem,_=D.solve(column)
        targets[weight].add(rem,len(vectors[weight]))
        vectors[weight].append((i,j,rem))
    def next_map(row):
        trivector=[{} for _ in P.triples]
        for (i,monomial),coefficient in row.items():trivector[i][monomial]=coefficient
        result=[]
        for indices in combinations(range(5),4):
            polynomial={}
            for j,k in enumerate(indices):
                ti=P.triples.index(indices[:j]+indices[j+1:])
                for ell in range(5):
                    polynomial=P.add(polynomial,P.mul(P.entry(q,k,ell),
                        P.diff(trivector[ti],ell)),(-1)**j)
            result.append(polynomial)
        return P.sparse_column(result)
    assert all(not next_map(P.sparse_column(P.linearized(q,e))) for e in E)
    expected_target=[0,10,50,104,139,105,39,3,0]
    expected_residual=[0,0,12,73,134,105,39,3,0]
    expected_next=[0,0,5,24,68,90,39,3,0]
    report=[]
    for w in range(9):
        nxt=L.Span()
        for k in targets[w].selected:nxt.add(next_map(vectors[w][k][2]),k)
        assert [len(full[w]),len(targets[w]),len(nxt)]==[
            expected_target[w],expected_residual[w],expected_next[w]]
        retained=[k for k in targets[w].selected if k not in nxt.selected]
        report.append({'weight':w,'target_dimension':len(full[w]),
            'residual_dimension':len(targets[w]),'next_rank_at_origin':len(nxt),
            'retained_count':len(retained),
            'target_basis_pairs':[list(vectors[w][k][:2]) for k in targets[w].selected],
            'next_independent_basis_indices':nxt.selected,
            'retained_basis_indices':retained})
    assert sum(r['residual_dimension'] for r in report)==366
    assert sum(r['retained_count'] for r in report)==137
    return report

def evaluate(data,z_values,positive_values):
    E,degrees,q,D,orbit,normal,_=data
    assert len(z_values)==4 and len(positive_values)==29
    for value,row in zip(z_values,normal[:4]):q=P.badd(q,V.combine(row,E),F(value))
    pieces={0:q}
    for s in range(1,5):
        n=[{} for _ in P.pairs]
        for value,row in zip(positive_values,normal[4:]):
            if C.C.degree(row,degrees)==s:n=P.badd(n,V.combine(row,E),F(value))
        selected=[i for i in D.selected if degrees[i]==s]
        matrix=[]
        for i in selected:
            _,coordinates=D.solve(P.sparse_column(P.linearized(q,E[i])))
            matrix.append([coordinates.get(j,F(0)) for j in selected])
        A=fmpq_mat(matrix).transpose()
        source=P.sparse_column(P.linearized(q,n))
        for a in range(1,s):L.accumulate(source,P.sparse_column(P.linearized(pieces[a],pieces[s-a])),F(1,2))
        _,rho=D.solve(source)
        assert set(rho)<=set(selected)
        correction=A.solve(fmpq_mat([[rho.get(i,F(0))] for i in selected]))
        for j,i in enumerate(selected):n=P.badd(n,E[i],-correction[j,0])
        pieces[s]=n
    total=[{} for _ in P.pairs]
    for piece in pieces.values():total=P.badd(total,piece)
    jacobi=P.sparse_column(P.linearized(total,total))
    remainder,rho=D.solve(jacobi);assert not rho
    return total,remainder

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--write',action='store_true')
    ap.add_argument('--full-determinants',action='store_true',
        help='also expand the optional 38 by 38 determinant; not needed for unit verification')
    args=ap.parse_args()
    start=time.monotonic();data=basis();E,degrees,q,D,orbit,normal,selected_lie=data
    mm=matrices(data,args.full_determinants)
    stages=residual_targets(data)
    values=[F(1,101),F(-1,103),F(2,107),F(3,109)]
    total,rem=evaluate(data,values,[F((i%5)-2,31) for i in range(29)])
    assert rem
    total,rem=evaluate(data,values,[F(0)]*29);assert not rem
    result={'version':'v0.47','date':'2026-12-09',
       'scope':'full relative completed model; primary decomposition not claimed',
       'all_degrees':degrees,'point_Euler':[[103,'-1'],[125,'1']],
       'image_indices':D.selected,'orbit':[C.C.encode(r) for r in orbit],
       'normal':[C.C.encode(r) for r in normal],'selected_lie':selected_lie,
       'inverse_matrices':mm,'zero_base_names':['x','y','z','w'],
       'normal_degree_counts':[4,22,7,0,0],
       'all_Euler_brackets_and_next_differentials':stages,
       'full_relative_residual_count':366,'full_relative_retained_count':137,
       'image_directions':84,'smooth_orbit_directions':9,
       'formal_unit_argument_uses_all_four_zero_parameters':True,
       'full_finite_recursion_evaluated_exactly':True}
    payload=json.dumps(result,indent=2)+'\n'
    if args.write:CERTIFICATE.write_text(payload)
    else:assert json.loads(CERTIFICATE.read_text())==result,'certificate mismatch'
    print('PASS full33 model',time.monotonic()-start,flush=True)

if __name__=='__main__':main()
