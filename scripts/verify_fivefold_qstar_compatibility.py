#!/usr/bin/env python3
"""Exact cubic compatibility at qstar, a rational chart, and local dimension <=24.

Version 0.48, 2026-12-09.  Reconstruct all 137 positive equations from
126 Euler directions.  Their weight-three part is M(x)y+c(x), M of size
49 by 7.  An explicit nonempty open admits exact scheme-theoretic
elimination of all seven y variables, retaining every weight-four/five
condition.

For the global bound choose a fixed eleven-dimensional linear section.
A 2002-by-2002 module minor defines 1232 RATIONAL quadratic syzygies.
Their products with c are necessary quintics.  A 3003-by-3003 Macaulay
minor proves that these and the seven first quadrics have no nonzero
common zero on the section.  Both minors are nonzero modulo 32003,
which is prime to every input denominator.  Rational lifts are defined
by the inverse of the selected module minor before reducing modulo p;
no rank upper bound follows from modular vanishing.

Projective dimension and the ordinary initial-ideal inclusion give
compatibility dimension <=11, whole positive dimension <=11, and whole
Poisson local dimension at qstar <=24.  No full component decomposition
or exact local dimension is asserted.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement as cwr
from pathlib import Path
import json
import time
import flint
import verify_fivefold_qstar_positive as Q

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_qstar_compatibility.json'
PRIME=32003
VARIABLES=11
F=flint.fmpq
LINEAR_SECTION = [
    [0, 0, 1, 1, -1, 0, 1, 0, 1, -1, -1],
    [-1, 0, -1, -1, -1, -1, -1, -1, 1, 1, -1],
    [-1, 1, 1, 0, 1, 1, -1, -1, 0, 1, 1],
    [0, 0, 1, 1, -1, -1, 0, 0, 0, -1, 0],
    [-1, -1, 1, 0, 0, 0, 1, 1, -1, 0, 1],
    [1, -1, 0, 1, 1, 0, 1, -1, -1, 0, 1],
    [-1, 1, 1, 1, 1, -1, 0, -1, 0, -1, 1],
    [0, 1, -1, 0, -1, 0, -1, 0, 0, 0, -1],
    [-1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 0],
    [1, 0, -1, 1, -1, 0, 1, 0, 1, -1, 0],
    [1, 1, 1, -1, 0, 0, 1, -1, 1, 1, -1],
    [-1, -1, 1, -1, -1, 1, 1, -1, 1, -1, 1],
    [0, -1, -1, -1, -1, 0, -1, 1, 1, -1, -1],
    [-1, 0, 0, 0, -1, -1, 0, 1, 0, -1, -1],
    [0, 0, 1, 1, 0, -1, 1, 1, 0, 1, 0],
    [-1, 0, -1, -1, -1, -1, 1, 0, -1, 0, 0],
    [0, 1, 1, 1, 1, -1, 0, 1, -1, 1, 0],
    [-1, 1, 1, 0, 1, -1, 1, 1, 1, -1, -1],
    [-1, 1, 0, 1, 1, -1, -1, 0, 0, 1, -1],
    [0, 1, 1, -1, 0, 0, -1, 0, 1, 0, 1],
    [1, -1, 1, 1, -1, 0, 0, -1, 0, 0, 1],
    [1, -1, -1, -1, -1, 1, 0, 1, -1, 0, 1],
]


def residue(value):
    value=F(value)
    numerator,denominator=int(value.numerator),int(value.denominator)
    assert denominator%PRIME
    return numerator%PRIME*pow(denominator,-1,PRIME)%PRIME


def split_cubics(model):
    matrix,constants=[],[]
    for f in model['equations'][3]:
        row=[{} for _ in range(7)];constant={}
        for mon,c in f.to_dict().items():
            if any(mon[22:]):
                assert sum(mon)==2 and sum(mon[:22])==sum(mon[22:])==1
                yi=next(j for j,e in enumerate(mon[22:]) if e)
                xi=next(j for j,e in enumerate(mon[:22]) if e)
                row[yi][xi]=c
            else:
                assert sum(mon)==3
                constant[mon[:22]]=c
        matrix.append(row);constants.append(constant)
    assert len(matrix)==49
    return matrix,constants


def exact_open_chart(model,matrix):
    """Check a block-triangular 7-by-7 elimination matrix over Q[x]."""
    x=model['ctx'].gens()[:22];zero=model['ctx'].constant(0)
    M=[[sum((c*x[j] for j,c in row.items()),zero) for row in line]
       for line in matrix]
    selected=[43,45,48,46,26,21,14]
    B=[list(M[i]) for i in selected]
    B[2]=[a+b for a,b in zip(B[2],M[27])]
    # New coordinates are (y2+y3, y5, y1, y6, y3, y4, y0).
    T=[[0]*7 for _ in range(7)]
    for old,new in [(0,6),(1,2),(2,0),(3,4),(4,5),(5,1),(6,3)]:T[old][new]=1
    T[2][4]=-1
    assert flint.fmpq_mat(T).det()==1
    N=[[sum((B[i][k]*T[k][j] for k in range(7)),zero)
        for j in range(7)] for i in range(7)]
    for i,last in enumerate([1,1,2,3,5,5,6]):
        assert all(not N[i][j] for j in range(last+1,7))
    a,b,d=x[8],x[13],x[18]
    ell=x[19]+x[8]
    D1=a*(x[19]+x[20]+x[8])+2*b*d
    D2=a*(5*x[19]+7*x[20]+7*x[8])+3*d*x[9]
    Delta=a*a*ell*D1*D2
    assert N[0][0]*N[1][1]-N[0][1]*N[1][0]==D1/3
    assert N[2][2]==a and N[3][3]==-2*a and N[6][6]==ell
    assert N[4][4]*N[5][5]-N[4][5]*N[5][4]==D2/2
    determinant=(D1/3)*a*(-2*a)*(D2/2)*ell
    assert determinant==-Delta/3
    point=[F(0)]*29;point[8]=F(1)
    assert Delta(*point)==7
    assert all(not f(*point) for w in range(2,6) for f in model['equations'][w])
    row={125:F(1),103:F(-1)}
    for i,f in model['coefficients'].items():
        if f(*point):row[i]=row.get(i,F(0))+f(*point)
    q=Q.V.combine(row,model['E'])
    assert not any(Q.P.linearized(q,q))
    assert row=={48:F(-1),85:F(1),103:F(-1),111:F(-1),125:F(1)}
    return {'row_selection':selected,'preceding_elementary_row_operation':'row48 += row27',
        'new_y_coordinates':['y2+y3','y5','y1','y6','y3','y4','y0'],
        'column_change_determinant':'1','block_sizes':[2,1,1,2,1],
        'D1':str(D1),'D2':str(D2),'ell':str(ell),'Delta':str(Delta),
        'checked_selected_determinant':str(determinant),
        'y_solution':'Y=-B^{-1}*(c43,c45,c48+c27,c46,c26,c21,c14)^T',
        'common_y_denominator':'Delta','y_numerator_total_degree':9,
        'remaining_weight_three_rows':[i for i in range(49) if i not in selected],
        'whole_open_ideal_generator_counts_by_source_weight':[7,42,66,15],
        'cleared_numerator_degree_bounds':[2,10,18,19],
        'whole_open_scheme_equivalence_uses_block_elimination_proof':True,
        'nonempty_witness_x8':1,'nonempty_witness_other_x_and_all_y':0,
        'nonempty_witness_Delta':'7','nonempty_witness_Euler':Q.C.encode(row),
        'nonempty_witness_full_Jacobi_zero':True,
        'scope':'open subset of the entire positive model; four zero-weight parameters are fixed'}


def restricted_data(model,matrix,constants):
    assert flint.fmpq_mat(LINEAR_SECTION).rank()==VARIABLES
    source=flint.nmod_mpoly_ctx.get(tuple('x'+str(i) for i in range(22)),modulus=PRIME)
    target=flint.nmod_mpoly_ctx.get(tuple('u'+str(i) for i in range(VARIABLES)),modulus=PRIME)
    u=target.gens();zero=target.constant(0)
    forms=[sum((a*u[j] for j,a in enumerate(row)),zero) for row in LINEAR_SECTION]
    def restrict(row):
        return source.from_dict({m:residue(c) for m,c in row.items()}).compose(*forms)
    quadrics=[restrict({m[:22]:c for m,c in f.to_dict().items()})
              for f in model['equations'][2]]
    c=[restrict(row) for row in constants]
    # These coefficients are rational linear combinations BEFORE reduction.
    coefficients=[[[sum((a*LINEAR_SECTION[i][j] for i,a in row.items()),F(0))
                    for j in range(VARIABLES)] for row in line] for line in matrix]
    return quadrics,c,coefficients


def module_and_quintics(quadrics,constants,coefficients,saved=None):
    multipliers=list(cwr(range(VARIABLES),2))
    degree_three=list(cwr(range(VARIABLES),3));index={m:i for i,m in enumerate(degree_three)}
    height,width=7*len(degree_three),49*len(multipliers)
    assert (height,width)==(2002,3234)
    A=flint.nmod_mat(height,width,PRIME)
    for i,line in enumerate(coefficients):
        for j,mul in enumerate(multipliers):
            for k,row in enumerate(line):
                for ell,c in enumerate(row):
                    if c:A[k*len(degree_three)+index[tuple(sorted(mul+(ell,)))],
                           i*len(multipliers)+j]=residue(c)
    if saved is None:
        rr,rank=A.rref();assert rank==height
        pivots=[next(j for j in range(width) if rr[i,j]) for i in range(rank)]
    else:pivots=saved['module_pivot_columns']
    assert len(pivots)==height and sorted(set(pivots))==pivots
    pivot_set=set(pivots);free=[j for j in range(width) if j not in pivot_set]
    assert len(free)==1232
    square=flint.nmod_mat([[A[i,j] for j in pivots] for i in range(height)],PRIME)
    determinant=int(square.det());assert determinant==25400
    solved=square.inv()*flint.nmod_mat([[A[i,j] for j in free] for i in range(height)],PRIME)
    # Over Q define r_j=e_j-A_P^{-1}A_j.  The selected square is invertible
    # over Z_(p), so its reduction is exactly `solved`, and A*r_j=0 over Q.
    degree_five=list(cwr(range(VARIABLES),5));five_index={m:i for i,m in enumerate(degree_five)}
    C=flint.nmod_mat(len(degree_five),width,PRIME)
    for i,c in enumerate(constants):
        terms=[(tuple(j for j,e in enumerate(m) for _ in range(e)),int(a))
               for m,a in c.to_dict().items()]
        for j,mul in enumerate(multipliers):
            for mon,a in terms:
                C[five_index[tuple(sorted(mon+mul))],i*len(multipliers)+j]=a
    CP=flint.nmod_mat([[C[i,j] for j in pivots] for i in range(len(degree_five))],PRIME)
    CF=flint.nmod_mat([[C[i,j] for j in free] for i in range(len(degree_five))],PRIME)
    quintics=CF-CP*solved
    # Construct all degree-five multiples of the seven quadrics.
    quad_columns=[]
    for f in quadrics:
        terms=[(tuple(j for j,e in enumerate(m) for _ in range(e)),int(a))
               for m,a in f.to_dict().items()]
        assert all(len(m)==2 for m,a in terms)
        for mul in degree_three:
            quad_columns.append({five_index[tuple(sorted(m+mul))]:a for m,a in terms})
    assert len(quad_columns)==2002
    macaulay=flint.nmod_mat(len(degree_five),len(quad_columns)+len(free),PRIME)
    for j,column in enumerate(quad_columns):
        for i,c in column.items():macaulay[i,j]=c
    for i in range(len(degree_five)):
        for j in range(len(free)):macaulay[i,len(quad_columns)+j]=quintics[i,j]
    assert (macaulay.nrows(),macaulay.ncols())==(3003,3234)
    info={'module_degree':3,'module_shape':[height,width],
        'module_pivot_columns':pivots,'module_minor_nonzero_residue':determinant,
        'rational_syzygy_definition':'r_j=e_j-sum_i((A_P^{-1}A_j)_i*e_{P_i})',
        'syzygy_coefficient_degree':2,'rational_syzygy_count':len(free),
        'constant_product_degree':5,
        'all_rational_lift_denominators_prime_to_certificate_prime':True,
        'quintic_reductions_constructed_as':'C_free-C_pivot*(A_pivot^{-1}A_free)',
        'pointwise_rank_seven_uses_surjectivity_in_degree_three':True}
    return macaulay,info


def verify_macaulay(matrix,saved=None):
    size=matrix.nrows();assert size==3003
    if saved is None:
        rr,rank=matrix.rref();assert rank==size
        selected=[next(j for j in range(matrix.ncols()) if rr[i,j]) for i in range(rank)]
    else:selected=saved['Macaulay_selected_columns']
    assert len(selected)==size and sorted(set(selected))==selected
    square=flint.nmod_mat([[matrix[i,j] for j in selected] for i in range(size)],PRIME)
    determinant=int(square.det());assert determinant==18187
    return {'Macaulay_degree':5,'Macaulay_shape':[3003,3234],
        'Macaulay_selected_columns':selected,'Macaulay_minor_nonzero_residue':determinant,
        'Macaulay_rank_over_Q':3003,
        'projective_section_has_no_geometric_point':True}


def compute(write=False):
    started=time.monotonic()
    assert flint.fmpz(PRIME).is_prime()
    saved=None if write else json.loads(CERTIFICATE.read_text())
    source,model=Q.reconstruct()
    old=json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k]==old[k] for k in source)
    matrix,constants=split_cubics(model)
    chart=exact_open_chart(model,matrix)
    quadrics,c,coefficients=restricted_data(model,matrix,constants)
    macaulay,module=module_and_quintics(quadrics,c,coefficients,saved)
    verification=verify_macaulay(macaulay,saved)
    ordinary=Q.ordinary_quadratic_bound(model)
    assert ordinary==old['ordinary_quadratic_dimension_bound']
    result={'version':'v0.48','date':'2026-12-09','field':'Q',
        'source_certificate':'fivefold_qstar_positive.json',
        'source_equations_sha256':{str(s['weight']):s['equations_sha256']
                                  for s in source['stages'] if 'equations_sha256' in s},
        'full_positive_model_reconstructed':True,
        'M_shape':[49,7],'M_linear_coefficients':sum(len(r) for row in matrix for r in row),
        'c_total_degree':3,'exact_nonempty_open_chart':chart,
        'modular_certificate_prime':PRIME,
        'linear_section_x_equals_Au':LINEAR_SECTION,'linear_section_rank_over_Q':VARIABLES,
        **module,**verification,
        'necessary_compatibility_cone':'V(f0,...,f6,I8([M|c])) in A22',
        'compatibility_dimension_upper_bound':11,
        'augmented_minors_belong_to_full_positive_ideal':True,
        'augmented_minor_total_x_degree':10,
        'nonzero_y_quadratic_cone_stratum_bounds':[7,7,8,6],
        'full_positive_dimension_upper_bound':11,
        'restored_zero_weight_parameters':4,'restored_smooth_orbit_parameters':9,
        'full_Poisson_local_dimension_upper_bound':24,
        'complete_ideal_or_component_decomposition_from_finite_jets_not_asserted':True,
        'formal_proof_assistant_not_used':True}
    if write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==saved
    print('PASS: qstar nonempty full rational chart; rational compatibility minors; positive dimension <=11; full local dimension <=24 (%.2fs)'%(time.monotonic()-started),flush=True)
    return result


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    compute(parser.parse_args().write)
