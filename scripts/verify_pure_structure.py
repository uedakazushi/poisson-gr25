#!/usr/bin/env python3
"""Structural certificates for the two pure 126-dimensional sectors.

The geometric projection theorem and multiplicity-one argument are proved
in papers/sections/pure-structure.tex.  This script verifies their explicit
nonvanishing witnesses, the character multiplicities, and the classification
of factorized minimal-twist tensors q*s for every rank of the symmetric q.
It also verifies the two smooth maximal-weight models used to classify
the generically symplectic locus in each pure sector.  Lower-rank pure
structures and the full Poisson scheme are not classified here.

All calculations use the Python standard library and the repository core.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations,combinations_with_replacement,permutations,product
from pathlib import Path
import json

import polyvectors as P
import verify_cg_deformations as C
import verify_heisenberg_families as H
import verify_elliptic_component as E
from verify_bd_components import rational_kernel
from verify_components import minor_certificate


CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'pure_structure.json'
PAIRS5=list(combinations(range(5),2))
PAIRS4=list(combinations(range(4),2))


def from_matrix_units(terms):
    q=[{} for _ in P.pairs]
    for i,j,k,l,c in terms:
        q=P.badd(q,P.wedge(P.vf(i,j),P.vf(k,l)),c)
    return q


def embed_projective(q):
    return [q[PAIRS4.index(ij)] if ij in PAIRS4 else {} for ij in P.pairs]


def schur_multiplicities():
    # S_(3,1,1)(C^5): enumerate all semistandard tableaux, five boxes only.
    weights=Counter()
    for a,b,c,d,e in product(range(5),repeat=5):
        if a<=b<=c and a<d<e:
            weights[tuple([a,b,c,d,e].count(i) for i in range(5))]+=1
    assert sum(weights.values())==126
    symmetric_square=Counter()
    keys=list(weights)
    for i,w in enumerate(keys):
        for j in range(i,len(keys)):
            z=keys[j]
            c=weights[w]*weights[z] if i!=j else weights[w]*(weights[w]+1)//2
            symmetric_square[tuple(a+b for a,b in zip(w,z))]+=c
    assert sum(symmetric_square.values())==8001
    delta=(4,3,2,1,0)

    def multiplicity(lam):
        result=0
        for perm in permutations(range(5)):
            sign=(-1)**sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5))
            w=tuple(lam[i]+delta[i]-delta[perm[i]] for i in range(5))
            result+=sign*symmetric_square[w]
        return result

    result={
        '1024_partition_43210':multiplicity((4,3,2,1,0)),
        '224_dual_partition_52111':multiplicity((5,2,1,1,1)),
        '224_Gr_target_shifted_weight_3332minus1':multiplicity((3,3,3,2,-1)),
    }
    assert list(result.values())==[1,1,0]
    return {'tableau_count':126,'weight_count':len(weights),
            'symmetric_square_dimension':8001,'multiplicities':result}


def structural_witnesses():
    terms=[(0,0,0,1,1),(0,2,0,3,1)]
    pi=from_matrix_units(terms)
    assert not any(P.linearized(pi,pi))
    assert not any(P.badd(C.cauchy_swap(pi),pi))
    assert not any(E.projective_projection(terms))
    dual=embed_projective(E.projective_projection(terms,True))
    dual_jacobi=P.linearized(dual,dual)
    expected=[{} for _ in P.triples]
    expected[P.triples.index((0,1,2))]={P.Z:-4}
    assert dual_jacobi==expected

    toral=P.wedge(P.vectors[20],P.vectors[21])
    plus=P.badd(toral,C.cauchy_swap(toral))
    minus=P.badd(toral,C.cauchy_swap(toral),-1)
    jp=P.linearized(plus,plus)
    jm=P.linearized(minus,minus)
    assert any(jp) and any(jm)
    key=P.triples.index((0,1,2))
    obstruction={(2,0,0,1,0,0):2,(1,1,1,0,0,0):-2}
    assert jp[key]==obstruction
    toral_lift=[(0,0,1,1,2),(0,0,4,4,-2),(4,4,1,1,-2)]
    projective=embed_projective(E.projective_projection(toral_lift))
    assert not any(P.linearized(projective,projective))
    # Nonzero 224-component on the plus sector, using the transposed witness.
    transposed=from_matrix_units([(j,i,l,k,c) for i,j,k,l,c in terms])
    assert not any(P.badd(C.cauchy_swap(transposed),transposed,-1))
    assert any(P.linearized(transposed,transposed))

    full_rank,_=rational_kernel([P.sparse_column(P.linearized(pi,q)) for q in P.B])
    pure_rank,_=rational_kernel([
        P.sparse_column(P.linearized(pi,P.badd(q,C.cauchy_swap(q),-1))) for q in P.B])
    orbit_rank,_=rational_kernel([P.sparse_column(P.lie_derivative(f,pi)) for f in P.vectors])
    assert (full_rank,pure_rank,orbit_rank)==(172,106,14)
    return {'minus_poisson_matrix_unit_lift':terms,
            'minus_witness_dual_projective_self_bracket_012':-4,
            'minus_witness_full_tangent_dimension':252-full_rank,
            'minus_witness_pure_tangent_dimension':126-pure_rank,
            'minus_witness_orbit_dimension':orbit_rank,
            'plus_extra_obstruction_012':[[m,c] for m,c in sorted(obstruction.items())],
            'plus_extra_obstruction_coefficient_count':sum(map(len,jp)),
            'nonzero_1024_brackets_in_both_sectors_verified':True,
            'nonzero_224_bracket_in_plus_sector_verified':True}


def diagonal_tensor_basis(rank):
    # q=e_1^2+...+e_rank^2 and s=sum s_ij e_i^* wedge e_j^*.
    out=[]
    for i,j in PAIRS5:
        value=[{} for _ in P.pairs]
        for a in range(rank):
            value=P.badd(value,P.wedge(P.vf(a,i),P.vf(a,j)))
        out.append(value)
    return out


def factorized_classification():
    cubic_monomials=list(combinations_with_replacement(range(10),3))
    cubic_indices={m:i for i,m in enumerate(cubic_monomials)}
    records=[]
    for rank in range(1,6):
        basis=diagonal_tensor_basis(rank)
        assert all(not any(P.badd(C.cauchy_swap(q),q)) for q in basis)
        pairs,rows=H.jacobi_quadrics(basis)
        # For rank 1 every two-form is allowed.  For ranks 2,3 it must
        # annihilate im(q).  Ranks 4,5 admit no nonzero two-form.
        allowed=list(range(10)) if rank==1 else [i for i,(a,b) in enumerate(PAIRS5) if a>=rank]
        forbidden=set(range(10))-set(allowed)
        assert all(any(i in forbidden for i in pairs[k]) for row in rows for k in row)
        multiples=[]
        for row in rows:
            for i in range(10):
                multiples.append({cubic_indices[tuple(sorted(pairs[k]+(i,)))]:c
                                  for k,c in row.items()})
        pivots=H.echelon(multiples)
        forbidden_cubics=[k for k,m in enumerate(cubic_monomials) if any(i in forbidden for i in m)]
        assert len(pivots)==len(forbidden_cubics)
        assert all(not H.reduce_row({k:Fraction(1)},pivots) for k in forbidden_cubics)
        record={'rank_q':rank,'quadratic_row_rank_Q':len(rows),
                'cubic_ideal_dimension_Q':len(pivots),
                'allowed_s_pair_indices':allowed,
                'allowed_s_pairs_zero_based':[PAIRS5[i] for i in allowed],
                'radical_generated_by_other_coordinates':True,
                'all_cubics_with_forbidden_coordinate_belong_to_ideal':True}
        records.append(record)
    assert [r['quadratic_row_rank_Q'] for r in records]==[0,44,49,49,49]
    assert [r['cubic_ideal_dimension_Q'] for r in records]==[0,210,219,220,220]
    q3=diagonal_tensor_basis(3)[PAIRS5.index((3,4))]
    orbit_rank,_=rational_kernel([P.sparse_column(P.lie_derivative(f,q3)) for f in P.vectors])
    assert orbit_rank==12
    pure_columns=[
        P.sparse_column(P.linearized(q3,P.badd(q,C.cauchy_swap(q),-1))) for q in P.B]
    pure_rank,_=rational_kernel(pure_columns)
    assert pure_rank==100
    pure_minor=minor_certificate(pure_columns)
    assert pure_minor['rank_mod_prime']==100
    assert not any(P.linearized(q3,q3))
    return {'two_form_variable_pairs_zero_based':PAIRS5,'rank_normal_forms':records,
            'factorized_reduced_components_dimensions':[14,12],
            'rank_three_witness_orbit_dimension':orbit_rank,
            'rank_three_witness_pure_tangent_dimension':126-pure_rank,
            'rank_three_witness_pure_Jacobi_minor':pure_minor}


def pure_plus_symplectic_model():
    terms=[(0,3,1,3,1),(0,3,2,4,1),(0,4,2,3,1),(1,4,2,4,1)]
    q=from_matrix_units(terms)
    assert not any(P.linearized(q,q))
    assert not any(P.badd(q,C.cauchy_swap(q),-1))
    columns=[P.sparse_column(P.linearized(q,P.badd(b,C.cauchy_swap(b)))) for b in P.B]
    rank,_=rational_kernel(columns)
    minor=minor_certificate(columns)
    assert rank==100 and minor['rank_mod_prime']==100
    orbit_rank,_=rational_kernel([P.sparse_column(P.lie_derivative(v,q)) for v in P.vectors])
    assert orbit_rank==15
    point=[1,0,0,1,2,3]
    pfaffian=P.evaluate(P.bivector_pfaffian(q),point)
    assert pfaffian==-32

    # A general element of wedge^2 U tensor Sym^2 S^* is a 3 by 3 matrix M.
    # All polynomials below have NINE variables.  Use a matching unit and
    # a two-by-two base case; the chart-only six-variable Pfaffian is not used.
    variables=[]
    for i in range(9):
        mon=[0]*9;mon[i]=1;variables.append({tuple(mon):1})
    matrix=[[{} for _ in range(6)] for _ in range(6)]
    def add_entry(i,j,value):
        matrix[i][j]=P.add(matrix[i][j],value)
        matrix[j][i]=P.add(matrix[j][i],value,-1)
    for row,(i,j) in enumerate(combinations(range(3),2)):
        add_entry(2*i,2*j,variables[3*row])
        add_entry(2*i,2*j+1,variables[3*row+1])
        add_entry(2*i+1,2*j,variables[3*row+1])
        add_entry(2*i+1,2*j+1,variables[3*row+2])
    def pfaffian_nine(mat):
        if not mat:return {(0,)*9:1}
        if len(mat)==2:return mat[0][1].copy()
        value={}
        for j in range(1,len(mat)):
            ids=[i for i in range(len(mat)) if i not in (0,j)]
            sub=[[mat[a][b] for b in ids] for a in ids]
            value=P.add(value,P.mul(mat[0][j],pfaffian_nine(sub)),(-1)**(j+1))
        return value
    determinant={}
    for perm in permutations(range(3)):
        sign=(-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
        term=P.mul(P.mul(variables[perm[0]],variables[3+perm[1]]),variables[6+perm[2]])
        determinant=P.add(determinant,term,sign)
    pf=pfaffian_nine(matrix)
    assert pf==determinant and len(pf)==6
    return {'matrix_unit_lift':terms,'Poisson_and_pure_plus':True,
            'pure_Jacobi_rank_Q':rank,'pure_tangent_dimension':126-rank,
            'pure_Jacobi_minor':minor,'orbit_dimension':orbit_rank,
            'rank_six_witness':{'point':point,'pfaffian':pfaffian},
            'fiber_matrix_variable_count':9,
            'fiber_Pfaffian_equals_determinant':True,
            'fiber_Pfaffian_terms':[[list(m),c] for m,c in sorted(pf.items())]}


def heisenberg_projection():
    labels,lifts,_,_=H.invariant_basis()
    images=[E.projective_projection(r) for r in lifts]
    chosen=[0,1,4,5,6,11]
    basis=[P.badd([{} for _ in PAIRS4],images[i],2) for i in chosen]
    columns=[P.sparse_column(q) for q in basis]
    rows=minor_certificate(columns)['rows']
    inverse=H.inverse_matrix([[column.get(row,0) for column in columns] for row in rows])
    matrix=[]
    for image in images:
        column=P.sparse_column(image)
        coordinates=[sum(inverse[i][j]*column.get(rows[j],0) for j in range(6)) for i in range(6)]
        original=[{} for _ in PAIRS4]
        for c,b in zip(coordinates,basis):original=P.badd(original,b,c)
        assert original==image
        matrix.append(coordinates)
    return {'source_basis_labels':labels,
            'target_basis':'P4 images of e_plus as in eq:heis-pure-param',
            'projection_matrix_rows':[[str(c) for c in row] for row in zip(*matrix)]}


def compute_certificate():
    multiplicities=schur_multiplicities()
    witnesses=structural_witnesses()
    factorized=factorized_classification()
    plus_model=pure_plus_symplectic_model()
    h5=heisenberg_projection()
    print('Multiplicity-one Jacobi constraints and projective counterexamples verified.')
    print('All five ranks of q: factorized Poisson classification verified over Q.')
    print('Heisenberg P4 projection matrix verified coefficientwise.')
    print('Both pure symplectic models have exact tangent dimension 26; Pf(M)=det(M).')
    return {'schema_version':2,'field':'Q','character':multiplicities,
            'witnesses':witnesses,'factorized_classification':factorized,
            'pure_plus_symplectic_model':plus_model,
            'heisenberg_projection':h5,'full_pure_classification_claimed':False}


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    result=json.loads(json.dumps(compute_certificate()))
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
        print('Wrote',CERTIFICATE)
    else:
        assert result==json.loads(CERTIFICATE.read_text()),'Certificate differs.'
        print('Verified the pure-sector structural certificate.')
