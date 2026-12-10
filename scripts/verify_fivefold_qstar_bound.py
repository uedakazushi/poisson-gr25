#!/usr/bin/env python3
"""A twelve-dimensional section gives the full qstar local bound <=23.

2026-12-10 / v0.59.  Reconstruct the full 137-equation positive model.
The quadratic syzygies of its cubic equations are defined over Q by a
2548-square inverse.  A second invertible 3570-square submatrix defines
rational degree-five relations.  Selected degree-six multiples span all
12376 degree-six monomials modulo 32003, hence also over Q.

Only nonzero finite-field minors / full ranks are used as characteristic
zero lower bounds.  No finite-field rank upper bound or finite-jet
stabilization is used.  Four zero-weight and nine orbit parameters are
restored in the manuscript, giving dim_qstar Pois <= 23.

The bounded final matrix is 14153 by 12376; allow several minutes and
about 3 GB memory.  Expanded equations and rational inverses are regenerated.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement as cwr
from pathlib import Path
import json
import random
import time
import flint
import verify_fivefold_qstar_positive as Q
import verify_fivefold_qstar_compatibility as C

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_qstar_bound.json'
PRIME=32003
VARIABLES=12
LINEAR_SECTION = [
    [0, 1, -1, 0, 0, -1, 0, 1, 0, -1, 0, -1],
    [0, 0, 1, 1, -1, 1, 1, -1, 0, 1, 1, -1],
    [1, 1, 0, 1, 1, -1, -1, -1, 1, -1, -1, 0],
    [0, -1, 0, 0, -1, 1, 1, 1, 0, -1, -1, 1],
    [-1, 1, -1, 0, -1, 1, 0, -1, 1, 1, -1, 1],
    [0, -1, 1, 1, 1, 0, -1, -1, -1, 0, -1, 1],
    [1, 1, -1, 0, 1, 0, 1, -1, -1, -1, 0, -1],
    [-1, -1, 0, 1, 0, -1, 0, 0, -1, -1, -1, 1],
    [0, -1, 0, -1, -1, 1, 0, -1, 1, 1, -1, 0],
    [1, -1, -1, 1, 0, 0, 1, 0, 1, -1, 0, 1],
    [1, -1, 1, -1, -1, 0, -1, 0, -1, -1, -1, -1],
    [0, -1, 1, -1, 1, 1, -1, -1, -1, 1, 0, -1],
    [1, -1, 0, 1, 0, -1, 0, 0, -1, -1, -1, -1],
    [0, 0, -1, 0, -1, -1, 1, 1, 1, -1, 0, 1],
    [1, 0, 0, -1, -1, 1, 0, 1, -1, 1, 1, 1],
    [-1, 1, -1, 1, -1, 0, 1, 0, -1, 1, 1, 1],
    [1, -1, 0, 0, -1, 0, 1, 1, 1, -1, 1, -1],
    [-1, 0, 1, 1, -1, 0, 1, 0, 1, 0, 0, 0],
    [0, 1, 0, 0, 1, 0, 0, -1, 0, 0, -1, -1],
    [0, -1, -1, 1, 1, -1, -1, -1, 1, -1, 0, 0],
    [-1, 0, 0, -1, 0, 1, 0, 0, -1, 1, 0, 0],
    [-1, 0, -1, -1, -1, -1, 0, -1, 0, 0, -1, -1],
]


def selected_columns(A,rank):
    return [next(j for j in range(A.ncols()) if A[i,j]) for i in range(rank)]


def restricted_data(model):
    matrix,constants=C.split_cubics(model)
    assert flint.fmpq_mat(LINEAR_SECTION).rank()==VARIABLES
    source=flint.nmod_mpoly_ctx.get(tuple('x'+str(i) for i in range(22)),modulus=PRIME)
    target=flint.nmod_mpoly_ctx.get(tuple('u'+str(i) for i in range(VARIABLES)),modulus=PRIME)
    u=target.gens();zero=target.constant(0)
    forms=[sum((a*u[j] for j,a in enumerate(row)),zero) for row in LINEAR_SECTION]
    def restrict(row):
        return source.from_dict({m:C.residue(a) for m,a in row.items()}).compose(*forms)
    quadrics=[restrict({m[:22]:a for m,a in f.to_dict().items()}) for f in model['equations'][2]]
    constants=[restrict(row) for row in constants]
    coefficients=[[[sum((a*LINEAR_SECTION[i][j] for i,a in row.items()),flint.fmpq(0))
                    for j in range(VARIABLES)] for row in line] for line in matrix]
    return quadrics,constants,coefficients


def fifth_degree_relations(quadrics,constants,coefficients,saved):
    mon2=list(cwr(range(VARIABLES),2));mon3=list(cwr(range(VARIABLES),3))
    pos3={m:i for i,m in enumerate(mon3)}
    height,width=7*len(mon3),49*len(mon2)
    assert (height,width)==(2548,3822)
    A=flint.nmod_mat(height,width,PRIME)
    for i,line in enumerate(coefficients):
        for j,mul in enumerate(mon2):
            for k,row in enumerate(line):
                for ell,a in enumerate(row):
                    if a:A[k*len(mon3)+pos3[tuple(sorted(mul+(ell,)))],i*len(mon2)+j]=C.residue(a)
    if saved is None:
        rr,rank=A.rref();assert rank==height
        pivots=selected_columns(rr,rank)
    else:pivots=saved['module_pivot_columns']
    pivot_set=set(pivots);free=[j for j in range(width) if j not in pivot_set]
    assert len(pivots)==height and len(free)==1274
    square=flint.nmod_mat([[A[i,j] for j in pivots] for i in range(height)],PRIME)
    determinant=int(square.det());assert determinant
    solution=square.solve(flint.nmod_mat([[A[i,j] for j in free] for i in range(height)],PRIME))
    mon5=list(cwr(range(VARIABLES),5));pos5={m:i for i,m in enumerate(mon5)}
    CC=flint.nmod_mat(len(mon5),width,PRIME)
    for i,f in enumerate(constants):
        terms=[(tuple(j for j,e in enumerate(m) for _ in range(e)),int(a)) for m,a in f.to_dict().items()]
        for j,mul in enumerate(mon2):
            for mon,a in terms:CC[pos5[tuple(sorted(mon+mul))],i*len(mon2)+j]=a
    CP=flint.nmod_mat([[CC[i,j] for j in pivots] for i in range(len(mon5))],PRIME)
    CF=flint.nmod_mat([[CC[i,j] for j in free] for i in range(len(mon5))],PRIME)
    quintics=CF-CP*solution
    B=flint.nmod_mat(len(mon5),height+len(free),PRIME)
    for i,f in enumerate(quadrics):
        terms=[(tuple(j for j,e in enumerate(m) for _ in range(e)),int(a)) for m,a in f.to_dict().items()]
        for j,mul in enumerate(mon3):
            for mon,a in terms:B[pos5[tuple(sorted(mon+mul))],i*len(mon3)+j]=a
    for i in range(len(mon5)):
        for j in range(len(free)):B[i,height+j]=quintics[i,j]
    assert (B.nrows(),B.ncols())==(4368,3822)
    if saved is None:
        br,rank=B.rref()
        column_selection=selected_columns(br,rank)
        er,rank2=B.transpose().rref();assert rank==rank2==3570
        row_selection=selected_columns(er,rank)
    else:
        column_selection=saved['degree_five_selected_columns']
        row_selection=saved['degree_five_selected_rows']
    assert len(column_selection)==len(row_selection)==3570
    # Rational definition: R=(B[P,Q]^T)^(-1) * B[:,Q]^T.
    S=flint.nmod_mat([[B[i,j] for i in row_selection] for j in column_selection],PRIME)
    basis_minor=int(S.det());assert basis_minor
    chosen=flint.nmod_mat([[B[i,j] for i in range(len(mon5))] for j in column_selection],PRIME)
    R=S.solve(chosen)
    # No claim that 3570 is an upper bound for the rational rank is needed.
    for i in range(R.nrows()):
        assert all(R[i,j]==(1 if i==k else 0) for k,j in enumerate(row_selection))
    info={'module_shape':[height,width],'module_pivot_columns':pivots,
          'module_minor_nonzero_residue':determinant,'rational_quadratic_syzygy_count':len(free),
          'rational_syzygy_definition':'r_j=e_j-A_P^(-1)*A_j in the selected pivot coordinates',
          'degree_five_matrix_shape':[B.nrows(),B.ncols()],
          'degree_five_selected_rows':row_selection,'degree_five_selected_columns':column_selection,
          'degree_five_minor_nonzero_residue':basis_minor,
          'rational_degree_five_relation_count':3570,
          'rational_degree_five_relations':'R=(B[P,Q]^T)^(-1)*B[:,Q]^T',
          'all_rational_lift_denominators_prime_to_certificate_prime':True,
          'no_modular_rank_upper_bound_used':True}
    return mon5,R,info


def sixth_degree_span(mon5,R,saved):
    mon6=list(cwr(range(VARIABLES),6));pos6={m:i for i,m in enumerate(mon6)}
    if saved is None:
        chosen={};rest=[]
        for i in range(R.nrows()):
            pivot=next(j for j in range(R.ncols()) if R[i,j])
            for k in range(VARIABLES):
                lead=pos6[tuple(sorted(mon5[pivot]+(k,)))]
                if lead not in chosen:chosen[lead]=[i,k]
                else:rest.append([i,k])
        random.Random(12346).shuffle(rest)
        selected=[chosen[j] for j in sorted(chosen)]+rest[:3500]
    else:selected=saved['degree_six_selected_products']
    assert len(selected)==14153 and len(mon6)==12376
    expansions=[[pos6[tuple(sorted(m+(k,)))] for m in mon5] for k in range(VARIABLES)]
    rows=[[(j,int(R[i,j])) for j in range(R.ncols()) if R[i,j]] for i in range(R.nrows())]
    A=flint.nmod_mat(len(selected),len(mon6),PRIME)
    for r,(i,k) in enumerate(selected):
        for j,a in rows[i]:A[r,expansions[k][j]]=a
    print('bounded degree-six matrix ready:',A.nrows(),A.ncols(),flush=True)
    rank=A.rank();assert rank==len(mon6)
    return {'degree_six_selected_products':selected,'degree_six_matrix_shape':[A.nrows(),A.ncols()],
            'degree_six_rank_mod_prime':rank,'degree_six_rank_over_Q':rank,
            'all_degree_six_monomials_in_rational_section_ideal':True}


def compute(write):
    started=time.monotonic()
    assert flint.fmpz(PRIME).is_prime() and C.PRIME==PRIME
    saved=None if write else json.loads(CERTIFICATE.read_text())
    source,model=Q.reconstruct()
    old=json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k]==old[k] for k in source)
    quadrics,constants,coefficients=restricted_data(model)
    mon5,R,five=fifth_degree_relations(quadrics,constants,coefficients,saved)
    print('rational relation minors:',five['module_minor_nonzero_residue'],five['degree_five_minor_nonzero_residue'],flush=True)
    six=sixth_degree_span(mon5,R,saved)
    result={'version':'v0.59','date':'2026-12-10','field':'Q',
        'source_certificate':'fivefold_qstar_positive.json',
        'source_equations_sha256':{str(s['weight']):s['equations_sha256'] for s in source['stages'] if 'equations_sha256' in s},
        'full_positive_model_reconstructed':True,'modular_certificate_prime':PRIME,
        'linear_section_x_equals_Au':LINEAR_SECTION,'linear_section_rank_over_Q':VARIABLES,
        **five,**six,'necessary_compatibility_cone':'V(f0,...,f6,I8([M|c])) in A22',
        'projective_section_has_no_geometric_point':True,
        'compatibility_dimension_upper_bound':10,'positive_model_dimension_upper_bound':10,
        'nonzero_y_quadratic_stratum_dimension_upper_bound':8,
        'zero_weight_parameter_count':4,'smooth_orbit_factor_dimension':9,
        'full_Poisson_local_dimension_upper_bound':23,
        'full_relative_ideal_decomposition_claimed':False,'exact_local_dimension_claimed':False}
    if write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert saved==result,'certificate mismatch'
    print('PASS: twelve-section compatibility dimension<=10; full qstar dimension<=23; seconds',time.monotonic()-started,flush=True)


if __name__=='__main__':
    ap=ArgumentParser(description=__doc__);ap.add_argument('--write',action='store_true')
    compute(ap.parse_args().write)
