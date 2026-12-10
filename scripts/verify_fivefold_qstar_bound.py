#!/usr/bin/env python3
"""A thirteen-variable section proves dim_qstar Pois <= 22.

2026-12-11 / v0.60. Rebuild all 137 positive-model equations. Two
nonzero modular minors define rational syzygies/relations over Z_(32003).
Degree-six products span all 18564 monomials. A unit triangular block
of size 13559 reduces the final FLINT rank calculation to 5005 columns.

NumPy binary64 dot products are used ONLY for exactly representable
integer products and sums: every operand is a residue 0..32002, and
every dot has at most 18564 terms, so its positive partial sums are
< 2**45 < 2**53. Conversion to int64 precedes all modular reduction.
There is no floating-point division or approximate rank computation.
Four entries of every dot are also checked with Python exact integers.
--integer-dot instead uses NumPy int64 throughout, with the same no-
overflow bound; it is a slower independent arithmetic option.

The certificate records only inputs, selected minors/products, ranks
and hashes. No expanded equations, inverse matrices or caches are inputs.
Python, SymPy, python-flint, NumPy are required. Allow several minutes
and approximately 2 GB RAM. No full primary decomposition is asserted.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement as cwr
from pathlib import Path
import gc
import json
import random
import time
import flint
import numpy as np
import verify_fivefold_qstar_positive as Q
import verify_fivefold_qstar_compatibility as C

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_qstar_bound.json'
PRIME=32003
VARIABLES=13
LINEAR_SECTION=[
 [0,-1,0,1,-1,0,-1,1,1,1,-1,-1,-1],
 [1,1,0,-1,1,0,-1,1,-1,1,-1,0,0],
 [-1,1,1,1,1,0,1,1,-1,1,1,1,1],
 [-1,-1,1,1,0,0,0,-1,-1,1,0,1,1],
 [1,1,-1,0,-1,-1,1,0,1,-1,0,1,1],
 [-1,-1,1,0,0,-1,0,1,0,0,-1,-1,1],
 [1,1,-1,-1,0,1,1,-1,0,0,-1,1,1],
 [-1,-1,1,1,-1,1,0,-1,0,-1,1,-1,1],
 [0,1,0,1,-1,-1,1,0,-1,1,0,0,1],
 [0,-1,0,1,-1,1,1,0,0,-1,-1,0,1],
 [-1,0,0,1,0,1,1,-1,1,-1,0,-1,0],
 [0,-1,-1,-1,1,-1,1,-1,1,-1,0,-1,-1],
 [0,-1,-1,0,0,1,1,1,-1,1,0,1,-1],
 [1,1,1,0,1,-1,1,0,0,1,0,0,1],
 [1,-1,0,-1,1,0,-1,1,1,-1,0,1,0],
 [-1,-1,-1,1,-1,0,1,0,1,1,1,0,1],
 [0,0,-1,-1,1,0,-1,1,-1,-1,1,-1,-1],
 [1,-1,1,-1,-1,1,0,0,0,-1,-1,0,0],
 [0,-1,0,-1,-1,0,0,1,0,1,0,0,-1],
 [-1,0,1,-1,-1,1,1,1,0,-1,0,0,-1],
 [-1,1,1,-1,-1,0,-1,-1,0,0,1,1,0],
 [-1,1,1,1,-1,-1,-1,-1,-1,0,1,0,-1],
]


def pivots(A,rank):
    return [next(j for j in range(A.ncols()) if A[i,j]) for i in range(rank)]


def restrict_data(model):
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


def rational_relations(quadrics,constants,coefficients,saved):
    n=VARIABLES;p=PRIME
    mon2=list(cwr(range(n),2));mon3=list(cwr(range(n),3));pos3={m:i for i,m in enumerate(mon3)}
    height,width=7*len(mon3),49*len(mon2)
    assert (height,width)==(3185,4459)
    A=flint.nmod_mat(height,width,p)
    for i,line in enumerate(coefficients):
        for j,mul in enumerate(mon2):
            for k,row in enumerate(line):
                for ell,a in enumerate(row):
                    if a:A[k*len(mon3)+pos3[tuple(sorted(mul+(ell,)))],i*len(mon2)+j]=C.residue(a)
    if saved is None:
        rr,rank=A.rref();assert rank==height
        selected=pivots(rr,rank);del rr
    else:selected=saved['module_pivot_columns']
    assert len(selected)==height and sorted(set(selected))==selected
    selected_set=set(selected);free=[j for j in range(width) if j not in selected_set]
    assert len(free)==1274
    square=flint.nmod_mat([[A[i,j] for j in selected] for i in range(height)],p)
    module_minor=int(square.det());assert module_minor
    solution=square.solve(flint.nmod_mat([[A[i,j] for j in free] for i in range(height)],p))
    del square,A;gc.collect()
    mon5=list(cwr(range(n),5));pos5={m:i for i,m in enumerate(mon5)}
    CC=flint.nmod_mat(len(mon5),width,p)
    for i,f in enumerate(constants):
        terms=[(tuple(j for j,e in enumerate(m) for _ in range(e)),int(a)) for m,a in f.to_dict().items()]
        for j,mul in enumerate(mon2):
            for mon,a in terms:CC[pos5[tuple(sorted(mon+mul))],i*len(mon2)+j]=a
    CP=flint.nmod_mat([[CC[i,j] for j in selected] for i in range(len(mon5))],p)
    CF=flint.nmod_mat([[CC[i,j] for j in free] for i in range(len(mon5))],p)
    del CC;gc.collect()
    quintics=CF-CP*solution
    del CP,CF,solution;gc.collect()
    B=flint.nmod_mat(len(mon5),height+len(free),p)
    for i,f in enumerate(quadrics):
        terms=[(tuple(j for j,e in enumerate(m) for _ in range(e)),int(a)) for m,a in f.to_dict().items()]
        for j,mul in enumerate(mon3):
            for mon,a in terms:B[pos5[tuple(sorted(mon+mul))],i*len(mon3)+j]=a
    for i in range(len(mon5)):
        for j in range(len(free)):B[i,height+j]=quintics[i,j]
    del quintics;gc.collect()
    assert (B.nrows(),B.ncols())==(6188,4459)
    if saved is None:
        rr,rank=B.rref();assert rank==4186
        columns=pivots(rr,rank);del rr
        rr,rank=B.transpose().rref();assert rank==4186
        rows=pivots(rr,rank);del rr
    else:
        rows=saved['degree_five_selected_rows'];columns=saved['degree_five_selected_columns']
    assert len(rows)==len(columns)==4186
    # This inverse defines 4186 rational relations, without a rational-rank upper bound.
    square=flint.nmod_mat([[B[i,j] for i in rows] for j in columns],p)
    relation_minor=int(square.det());assert relation_minor
    chosen=flint.nmod_mat([[B[i,j] for i in range(len(mon5))] for j in columns],p)
    del B;gc.collect()
    RR=square.solve(chosen)
    del square,chosen;gc.collect()
    R=np.empty((RR.nrows(),RR.ncols()),dtype=np.uint16)
    for i in range(RR.nrows()):
        for j in range(RR.ncols()):R[i,j]=int(RR[i,j])
    del RR;gc.collect()
    # Only its reduction needs echelon form; the rational lifts remain actual relations.
    for i,j in enumerate(rows):
        assert R[i,j]==1 and not R[i,:j].any()
        assert all(R[i,k]==(1 if i==ell else 0) for ell,k in enumerate(rows))
    info={'module_shape':[height,width],'module_pivot_columns':selected,
          'module_minor_nonzero_residue':module_minor,'rational_quadratic_syzygy_count':1274,
          'rational_syzygy_definition':'r_j=e_j-A_P^(-1)*A_j in pivot coordinates',
          'degree_five_matrix_shape':[6188,4459],'degree_five_selected_rows':rows,
          'degree_five_selected_columns':columns,'degree_five_minor_nonzero_residue':relation_minor,
          'rational_degree_five_relation_count':4186,
          'rational_degree_five_relations':'R=(B[P5,Q5]^T)^(-1)*B[:,Q5]^T',
          'all_lift_denominators_prime_to_certificate_prime':True,
          'no_modular_rank_upper_bound_used':True}
    return mon5,R,info


class ExactResidueDots:
    def __init__(self,integer):
        self.dtype=np.int64 if integer else np.float64
        self.calls=0;self.checks=0;self.max_terms=0
        assert np.finfo(np.float64).nmant==52
        assert 18564*(PRIME-1)**2+(PRIME-1)<2**45

    def dot(self,A,B):
        assert A.shape[1]==B.shape[0]
        assert A.size==0 or (A.min()>=0 and A.max()<PRIME)
        assert B.size==0 or (B.min()>=0 and B.max()<PRIME)
        length=A.shape[1];assert length<=18564
        out=A.astype(self.dtype,copy=False)@B.astype(self.dtype,copy=False)
        assert np.abs(out).max(initial=0)<=length*(PRIME-1)**2
        for i,j in sorted({(0,0),(0,B.shape[1]-1),(A.shape[0]-1,0),(A.shape[0]-1,B.shape[1]-1)}):
            value=sum(int(A[i,k])*int(B[k,j]) for k in range(length))
            assert out[i,j]==value
            self.checks+=1
        self.calls+=1;self.max_terms=max(self.max_terms,length)
        return out

    def residue(self,A):
        assert np.abs(A).max(initial=0)<2**45
        return (A.astype(np.int64)%PRIME).astype(self.dtype)


def sixth_degree(mon5,R,saved,integer_dot):
    n=VARIABLES;p=PRIME
    mon6=list(cwr(range(n),6));pos6={m:i for i,m in enumerate(mon6)}
    expansions=np.array([[pos6[tuple(sorted(m+(k,)))] for m in mon5] for k in range(n)],dtype=np.int32)
    leads=np.argmax(R!=0,axis=1);base={};other=[]
    for i,l in enumerate(leads):
        for k in range(n):
            lead=int(expansions[k,l])
            if lead not in base:base[lead]=[i,k]
            else:other.append([i,k])
    piv=np.array(sorted(base),dtype=np.int32);pivset=set(piv)
    free=np.array([j for j in range(len(mon6)) if j not in pivset],dtype=np.int32)
    assert (len(mon6),len(piv),len(free))==(18564,13559,5005)
    T=np.zeros((len(piv),len(piv)),dtype=np.uint16)
    U=np.zeros((len(piv),len(free)),dtype=np.uint16)
    for j,lead in enumerate(piv):
        i,k=base[int(lead)];row=np.zeros(len(mon6),dtype=np.uint16);row[expansions[k]]=R[i]
        assert row[lead]==1 and not row[:lead].any()
        T[j]=row[piv];U[j]=row[free]
    dots=ExactResidueDots(integer_dot)
    X=np.zeros((len(piv),len(free)),dtype=dots.dtype)
    block=128
    for high in range(len(piv),0,-block):
        low=max(0,high-block)
        rhs=-U[low:high].astype(dots.dtype)
        if high<len(piv):rhs-=dots.dot(T[low:high,high:],X[high:])
        rhs=dots.residue(rhs)
        square=flint.nmod_mat(T[low:high,low:high].astype(int).tolist(),p).inv()
        inverse=np.array([[int(a) for a in row] for row in square.tolist()],dtype=dots.dtype)
        X[low:high]=dots.residue(dots.dot(inverse,rhs))
    del T,U;gc.collect()
    if saved is None:
        random.Random(77813).shuffle(other);extra=other[:10000]
    else:extra=saved['degree_six_extra_products']
    assert len(extra)==10000
    other_set={tuple(pair) for pair in other}
    assert len(set(tuple(pair) for pair in extra))==10000
    assert all(tuple(pair) in other_set for pair in extra)
    reduced=np.zeros((len(extra),len(free)),dtype=np.uint16)
    for low in range(0,len(extra),block):
        piece=extra[low:low+block]
        A=np.zeros((len(piece),len(mon6)),dtype=np.uint16)
        for j,(i,k) in enumerate(piece):A[j,expansions[k]]=R[i]
        reduced[low:low+len(piece)]=dots.residue(A[:,free].astype(dots.dtype)+dots.dot(A[:,piv],X)).astype(np.uint16)
    del X;gc.collect()
    digest=sha256(reduced.astype('<u2').tobytes()).hexdigest()
    compressed=flint.nmod_mat(len(extra),len(free),p)
    for i in range(len(extra)):
        for j in range(len(free)):compressed[i,j]=int(reduced[i,j])
    del reduced;gc.collect()
    print('compressed exact rank matrix ready: 10000 x 5005',flush=True)
    rank=compressed.rank();assert rank==5005
    return {'degree_six_monomial_count':18564,'degree_six_triangular_pivot_count':13559,
        'degree_six_base_products':[base[int(j)] for j in piv],
        'degree_six_extra_products':extra,'compressed_rank_matrix_shape':[10000,5005],
        'compressed_matrix_sha256_u16le':digest,'compressed_rank_mod_prime':rank,
        'degree_six_full_rank_mod_prime':18564,'degree_six_full_rank_over_Q':18564,
        'all_degree_six_monomials_in_rational_section_ideal':True,
        'triangular_and_schur_argument':'unit upper triangular T; X=-T^(-1)U; rank full iff rank(V_free+V_pivot X)=5005',
        'dot_product_max_terms':dots.max_terms,'dot_product_calls':dots.calls,
        'python_integer_entry_checks':dots.checks,
        'integer_dot_bound':18564*(p-1)**2+(p-1),'integer_dot_bound_strictly_below_2pow45':True,
        'modular_reduction_only_after_int64_conversion':True,
        'binary64_represents_every_product_and_partial_sum_exactly':True}


def compute(write=False,integer_dot=False):
    started=time.monotonic()
    assert flint.fmpz(PRIME).is_prime() and C.PRIME==PRIME
    saved=None if write else json.loads(CERTIFICATE.read_text())
    source,model=Q.reconstruct();old=json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k]==old[k] for k in source)
    quadrics,constants,coefficients=restrict_data(model);del model;gc.collect()
    mon5,R,five=rational_relations(quadrics,constants,coefficients,saved)
    print('rational relation minors:',five['module_minor_nonzero_residue'],five['degree_five_minor_nonzero_residue'],flush=True)
    six=sixth_degree(mon5,R,saved,integer_dot)
    result={'version':'v0.60','date':'2026-12-11','field':'Q',
        'source_certificate':'fivefold_qstar_positive.json',
        'source_equations_sha256':{str(s['weight']):s['equations_sha256'] for s in source['stages'] if 'equations_sha256' in s},
        'full_positive_model_reconstructed':True,'modular_certificate_prime':PRIME,
        'linear_section_x_equals_Au':LINEAR_SECTION,'linear_section_rank_over_Q':13,
        **five,**six,'compatibility_dimension_upper_bound':9,'positive_model_dimension_upper_bound':9,
        'nonzero_y_quadratic_stratum_dimension_upper_bound':8,
        'zero_weight_parameter_count':4,'smooth_orbit_factor_dimension':9,
        'full_Poisson_local_dimension_upper_bound':22,
        'exact_local_dimension_claimed':False,'full_relative_primary_decomposition_claimed':False}
    if write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==saved,'certificate mismatch'
    print('PASS: thirteen-section compatibility dimension <=9; full qstar dimension <=22; seconds',time.monotonic()-started,flush=True)


if __name__=='__main__':
    ap=ArgumentParser(description=__doc__);ap.add_argument('--write',action='store_true')
    ap.add_argument('--integer-dot',action='store_true',help='slower int64 dot arithmetic instead of exactly representable binary64 integers')
    args=ap.parse_args();compute(args.write,args.integer_dot)
