#!/usr/bin/env python3
"""Exact data for the three positively graded classification slices.

The mixed sector has 94 variables after eliminating its linear equations;
the two pure Cauchy sectors have 42 and 38. This script verifies the
dimensions and positive gradings. It does NOT decompose the resulting
ideals into minimal primes.

With --write-slice-equations DIR it additionally generates the complete
quadratic Jacobi equations on the three explicit affine linear slices,
before that elimination. --eliminate-pure-slices DIR expands the two pure
slices from those generated files and verifies their recorded statistics.
The mixed 94-variable expansion is not performed. Large outputs are optional.
Only Python's standard library and the repository's core are used.
"""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement,permutations
from pathlib import Path
from fractions import Fraction
import json
import polyvectors as P
from verify_bd_components import rational_kernel

PRIME=65521
COCHARACTER=(4,3,2,1,0)
LAM_PLUS=(2,0,0,-1,-1)
LAM_MINUS=(1,1,0,0,-2)
DEFAULT_CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'borel_reduction.json'
PURE_EXPANSION_STATISTICS={
    'pure_plus':{'variables':42,'generators':906,'terms':233594,'max_ordinary_degree':6},
    'pure_minus':{'variables':38,'generators':1085,'terms':195049,'max_ordinary_degree':6},
}


def dot(a,b):return sum(x*y for x,y in zip(a,b))


def root(i,j):
    a=[0]*5
    if i!=j:a[i]=1;a[j]=-1
    return tuple(a)


def reflection(q):
    """Cauchy involution; its eigenspaces are the two 126-dimensional modules."""
    return [P.entry(q,2*(i//2)+j%2,2*(j//2)+i%2) for i,j in P.pairs]


PLUS=P.wedge(P.vf(0,3),P.vf(0,4))
MINUS=P.wedge(P.vf(0,4),P.vf(1,4))
assert not any(P.badd(reflection(PLUS),PLUS))
assert not any(P.badd(reflection(MINUS),MINUS,-1))
GWEIGHTS=[root(i,j) for i,j in P.labels]
BWEIGHTS=[tuple(x+y for x,y in zip(GWEIGHTS[i],GWEIGHTS[j])) for i,j in P.gpairs]


def setup(sector):
    if sector=='mixed':
        base=P.badd(PLUS,MINUS)
        leading=[PLUS,MINUS]
        negative_roots=[(j,i) for i,j in combinations(range(5),2)]
        candidates=P.B
        ambient_dimension=252
        sign=0
    else:
        highest=LAM_PLUS if sector=='pure_plus' else LAM_MINUS
        base=PLUS if sector=='pure_plus' else MINUS
        leading=[base]
        negative_roots=[(j,i) for i,j in combinations(range(5),2) if highest[i]>highest[j]]
        sign=-1 if sector=='pure_plus' else 1
        candidates=[P.badd(q,reflection(q),sign) for q in P.B]
        ambient_dimension=126
    negative_roots.sort(key=lambda r:(r[0]-r[1],r))
    orbit=[P.lie_derivative(P.vf(*r),base) for r in negative_roots]
    seeds=leading+orbit
    columns=[P.sparse_column(q) for q in seeds+candidates]
    rank,selected,_=P.rank_columns(columns,keep_certificate=True)
    assert rank==ambient_dimension
    assert selected[:len(seeds)]==list(range(len(seeds)))
    selected_inputs=[i-len(seeds) for i in selected[len(seeds):]]
    vectors=[candidates[i] for i in selected_inputs]
    degrees=[7-dot(BWEIGHTS[i],COCHARACTER) for i in selected_inputs]
    assert all(d>0 for d in degrees)
    assert not any(P.linearized(base,base))
    return {'sector':sector,'ambient_dimension':ambient_dimension,
            'projection_sign':sign,'base':base,'negative_roots':negative_roots,
            'selected_inputs':selected_inputs,'vectors':vectors,'degrees':degrees,
            'leading_dimension':len(leading)}


def certificate(data):
    J=[P.sparse_column(P.linearized(data['base'],q)) for q in data['vectors']]
    groups=defaultdict(list)
    for i,d in enumerate(data['degrees']):groups[d].append(i)
    ranks={};normal=Counter()
    for d,inds in sorted(groups.items()):
        rank,_=rational_kernel([J[i] for i in inds])
        ranks[d]=rank
        normal[d]=len(inds)-rank
    normal={d:n for d,n in normal.items() if n}
    assert min(normal)==2 and max(normal)==8
    total_rank=sum(ranks.values())
    global_rank,_=rational_kernel([P.sparse_column(P.linearized(data['base'],q)) for q in P.B])
    orbit_rank,_=rational_kernel([P.sparse_column(P.lie_derivative(f,data['base'])) for f in P.vectors])
    result={'sector':data['sector'],'ambient_dimension':data['ambient_dimension'],
            'cocharacter':COCHARACTER,'highest_value':7,
            'normalized_highest_coefficients':data['leading_dimension'],
            'negative_root_vectors_zero_based':data['negative_roots'],
            'projection_sign':data['projection_sign'],
            'selected_B_indices':data['selected_inputs'],
            'slice_coordinate_degrees':data['degrees'],
            'variables_before_linear_elimination':len(data['vectors']),
            'jacobi_linear_rank_Q':total_rank,
            'variables_after_linear_elimination':len(data['vectors'])-total_rank,
            'sector_affine_tangent_dimension':data['ambient_dimension']-total_rank,
            'remaining_degree_counts':normal,
            'global_poisson_tangent_dimension':252-global_rank,
            'global_affine_orbit_dimension':orbit_rank,
            'equation_weighted_degree_upper_bound':24,
            'equation_ordinary_degree_upper_bound_after_elimination':12,
            'higher_degree_substitution_checked_by_default':False,
            'minimal_prime_decomposition_computed':False}
    return result


def write_equations(data,directory):
    """Write every chart coefficient of Jacobi(base + sum x_i vector_i)."""
    rows={}
    def record(q,mon,half=False):
        for row,c in P.sparse_column(q).items():
            if half:
                assert c%2==0
                c//=2
            p=rows.setdefault(row,{})
            p[mon]=p.get(mon,0)+c
            if not p[mon]:del p[mon]
    for i,q in enumerate(data['vectors']):
        record(P.linearized(data['base'],q),(i,))
    for i,j in combinations_with_replacement(range(len(data['vectors'])),2):
        record(P.linearized(data['vectors'][i],data['vectors'][j]),(i,j),i==j)
    equations=[]
    for (component,monomial),terms in sorted(rows.items()):
        if not terms:continue
        degrees={sum(data['degrees'][i] for i in indices) for indices in terms}
        assert len(degrees)==1
        degree=next(iter(degrees))
        assert 4<=degree<=24
        equations.append({'trivector_component':component,'chart_monomial':monomial,
                          'weighted_degree':degree,
                          'terms':[[indices,c] for indices,c in sorted(terms.items())]})
    result={'sector':data['sector'],'projection_sign':data['projection_sign'],
            'selected_B_indices':data['selected_inputs'],
            'coordinate_degrees':data['degrees'],
            'equations_before_linear_elimination':equations}
    directory.mkdir(parents=True,exist_ok=True)
    path=directory/(data['sector']+'.json')
    path.write_text(json.dumps(result,separators=(',',':'))+'\n')
    print('Generated',data['sector'],len(data['vectors']),'variables',
          len(equations),'quadratic/linear coefficient equations:',path,flush=True)


def parameter_add(a,b,c=1):
    out=a.copy()
    for m,v in b.items():
        z=out.get(m,0)+c*v
        if z:out[m]=z
        elif m in out:del out[m]
    return out


def parameter_multiply(a,b):
    out={}
    for m,c in a.items():
        for n,d in b.items():
            mn=tuple(sorted(m+n));z=out.get(mn,0)+c*d
            if z:out[mn]=z
            elif mn in out:del out[mn]
    return out


def parameter_row_basis(rows):
    """Exact constant-coefficient row operations; not a Groebner algorithm."""
    pivots={}
    for row in rows:
        v=row.copy()
        while v:
            m=min(v,key=lambda m:(len(m),m))
            if m not in pivots:
                c=v[m];pivots[m]={n:a/c for n,a in v.items()};break
            v=parameter_add(v,pivots[m],-v[m])
    return pivots


def eliminate_pure_slice(directory,sector):
    """Perform the finite polynomial elimination on a previously generated slice."""
    assert sector in PURE_EXPANSION_STATISTICS
    data=json.loads((directory/(sector+'.json')).read_text())
    degrees=data['coordinate_degrees'];n=len(degrees)
    bydegree=defaultdict(list)
    for row in data['equations_before_linear_elimination']:
        bydegree[row['weighted_degree']].append({tuple(m):Fraction(c) for m,c in row['terms']})
    pivots={}
    for d,rows in sorted(bydegree.items()):pivots.update(parameter_row_basis(rows))
    linear={m[0]:row for m,row in pivots.items() if len(m)==1}
    free=[i for i in range(n) if i not in linear]
    replacements={i:{(j,):Fraction(1)} for j,i in enumerate(free)}
    def expand(row):
        out={}
        for mon,c in row.items():
            p={():c}
            for i in mon:p=parameter_multiply(p,replacements[i])
            out=parameter_add(out,p)
        return out
    for i in sorted(linear,key=lambda i:(degrees[i],-i)):
        row=linear[i].copy();assert row.pop((i,))==1
        replacements[i]={m:-c for m,c in expand(row).items()}
    assert all(not expand(row) for row in linear.values())
    newdegrees=[degrees[i] for i in free]
    generators=[]
    for d in sorted(bydegree):
        rows=[expand(row) for m,row in pivots.items()
              if len(m)>1 and sum(degrees[i] for i in m)==d]
        basis=parameter_row_basis(rows)
        for row in basis.values():
            assert all(len(m)>=2 and sum(newdegrees[i] for i in m)==d for m in row)
        generators.extend(basis.values())
    statistics={'variables':len(free),'generators':len(generators),
                'terms':sum(map(len,generators)),
                'max_ordinary_degree':max(len(m) for row in generators for m in row)}
    assert statistics==PURE_EXPANSION_STATISTICS[sector]
    result={'sector':sector,'coordinate_degrees':newdegrees,
            'source_B_indices':data['selected_B_indices'],
            'free_source_coordinates':free,
            'eliminated_source_coordinates':{
                str(i):[[m,str(c)] for m,c in sorted(replacements[i].items())] for i in sorted(linear)},
            'generators':[[[m,str(c)] for m,c in sorted(row.items())] for row in generators],
            'linear_rank':len(linear),'minimal_prime_decomposition_computed':False}
    path=directory/(sector+'-eliminated.json')
    path.write_text(json.dumps(result,separators=(',',':'))+'\n')
    print('Expanded pure slice and verified statistics:',sector,statistics,path,flush=True)


def compute(equation_directory=None):
    assert dot(LAM_PLUS,COCHARACTER)==dot(LAM_MINUS,COCHARACTER)==7
    # The two trivector highest weights bound all equation degrees by 24.
    target_weights=[(1,1,1,0,-3),(2,1,0,-1,-2)]
    smallest=min(dot(w,COCHARACTER) for h in target_weights for w in permutations(h))
    assert 14-smallest==24
    records=[]
    for sector,expected in [('mixed',94),('pure_plus',42),('pure_minus',38)]:
        data=setup(sector)
        record=certificate(data)
        assert record['variables_after_linear_elimination']==expected
        records.append(record)
        print(sector,'slice variables',record['variables_before_linear_elimination'],
              'linear rank',record['jacobi_linear_rank_Q'],
              'remaining',expected,flush=True)
        if equation_directory is not None:write_equations(data,equation_directory)
    return {'schema_version':1,'field':'Q','prime_for_basis_selection':PRIME,
            'slices':records,
            'pure_expansion_statistics_verified_with_optional_flag':PURE_EXPANSION_STATISTICS}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--certificate',type=Path,default=DEFAULT_CERTIFICATE)
    parser.add_argument('--write-certificate',action='store_true')
    parser.add_argument('--write-slice-equations',type=Path)
    parser.add_argument('--eliminate-pure-slices',type=Path)
    args=parser.parse_args()
    actual=json.loads(json.dumps(compute(args.write_slice_equations)))
    if args.write_certificate:
        args.certificate.parent.mkdir(parents=True,exist_ok=True)
        args.certificate.write_text(json.dumps(actual,ensure_ascii=False,separators=(',',':'))+'\n')
        print('Certificate generated:',args.certificate)
    else:
        assert actual==json.loads(args.certificate.read_text())
        print('Stored certificate matched exactly:',args.certificate)
    if args.eliminate_pure_slices is not None:
        for sector in PURE_EXPANSION_STATISTICS:eliminate_pure_slice(args.eliminate_pure_slices,sector)
