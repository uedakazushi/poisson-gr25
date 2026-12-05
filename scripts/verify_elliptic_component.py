#!/usr/bin/env python3
"""Two distinct generically symplectic components of Poiss(Gr(2,5)).

The three global bivectors below are defined by rational exterior products
of infinitesimal GL5 actions. All six self/pair Schouten brackets vanish
over Z. At Pi=Pi0-Pia+Pib, nonzero minors modulo 65521 prove:
  orbit rank 24; family differential rank 26; Jacobi differential rank 226.
Together these certify a generically reduced irreducible component of
dimension 26, by the dimension argument in the manuscript. Transposing all
matrix units gives a second such component. The projective-space action
and its dual distinguish the two components: each is contained in one of
two complementary 126-dimensional global subrepresentations. Nonzero
Pfaffians prove generic rank six.

The formulas were found from Cech triple Massey products on the curve
y^2=x^3+a*x+b with L=O(5*infinity). Identification with the literature's
Feigin--Odesskii normalization is not used by this independent certificate.

Default: regenerate and compare with certificates/elliptic_component.json.
--write-certificate: replace that reproducible certificate.
--boundaries: recompute the boundary ranks over Q and print their stabilizers.
Only the Python standard library and this repository's modules are needed.
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import json

import polyvectors as P
from verify_components import minor_certificate, PRIME
from verify_bd_components import rational_kernel, combine_columns

# A row [i,j,k,l,c] represents c E_ij wedge E_kl; indices are zero-based.
# Each list is FOUR times a global Lie-algebra lift of the corresponding Pi.
# Diagonal entries denote E_ii, not the H_i basis used in P.vectors.
LIFTS_TIMES_FOUR=[
    [
        [0,2,1,0,-2], [0,3,2,0,-2], [0,4,3,0,-2],
        [0,1,2,1,-4], [0,2,3,1,-4], [0,3,4,1,-4],
        [0,1,3,2,-4], [0,2,4,2,-4], [0,1,4,3,-4],
        [0,0,1,2,-2], [1,3,2,1,-2], [1,4,3,1,-2],
        [1,3,3,2,-2], [1,4,4,2,-2], [1,3,4,3,-4],
        [0,0,2,3,-2], [1,1,2,3,-2], [2,4,3,2,-2],
        [2,4,4,3,-2], [0,0,3,4,-2], [1,1,3,4,-2],
        [1,2,3,3,-2], [2,2,3,4,-2], [1,2,4,4,-2],
        [2,3,4,4,-2],
    ],
    [
        [0,1,4,0,-1], [1,1,2,0,2], [1,1,4,1,2],
        [1,0,2,1,2], [2,3,3,0,-2], [2,4,4,0,-2],
        [2,1,3,1,-4], [2,1,4,2,-1], [2,0,3,3,-2],
        [3,3,4,1,3], [3,1,4,3,3], [0,0,4,1,-1],
        [2,0,4,4,-2], [2,2,4,1,-1],
    ],
    [
        [0,0,4,0,2], [1,0,2,0,4], [1,1,4,0,3],
        [1,0,4,1,3], [2,1,3,0,-4], [2,0,3,1,-4],
        [2,0,4,2,-1], [3,3,4,0,3], [3,1,4,1,4],
        [3,0,4,3,3], [2,2,4,0,-1],
    ],
]
PARAMETERS=[1,-1,1]  # lambda, a, b
DEFAULT_CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'elliptic_component.json'


def family_basis(transpose=False):
    out=[]
    for lift in LIFTS_TIMES_FOUR:
        q=[{} for _ in P.pairs]
        for i,j,k,l,c in lift:
            if transpose:
                i,j,k,l=j,i,l,k
            q=P.badd(q,P.wedge(P.vf(i,j),P.vf(k,l)),c)
        assert all(c%4==0 for p in q for c in p.values())
        out.append([{m:c//4 for m,c in p.items()} for p in q])
    return out


def elliptic_bivector(lam=1,a=-1,b=1,transpose=False):
    ans=[{} for _ in P.pairs]
    for c,q in zip([lam,a,b],family_basis(transpose)):
        ans=P.badd(ans,q,c)
    return ans


def cech_formula_certificate():
    """Compare the complete formal Cech formula over Q[a,b] with the lifts.

    Parameter polynomials use pairs (a-exponent,b-exponent), while curve
    functions use pairs (x-exponent,y-exponent), with y-exponent 0 or 1.
    Nothing is inferred by specializing a or b.
    """
    one={(0,0):Fraction(1)}
    aa={(1,0):Fraction(1)}
    bb={(0,1):Fraction(1)}
    zero={}

    def function_add(f,g,scale=1):
        h={m:c.copy() for m,c in f.items()}
        for m,c in g.items():
            value=P.add(h.get(m,{}),c,scale)
            if value:h[m]=value
            else:h.pop(m,None)
        return h

    def function_multiply(f,g):
        h={}
        for (i,j),u in f.items():
            for (k,l),v in g.items():
                c=P.mul(u,v)
                if j+l<2:
                    h=function_add(h,{(i+k,j+l):c})
                else:
                    h=function_add(h,{(i+k+3,0):c})
                    h=function_add(h,{(i+k+1,0):P.mul(aa,c)})
                    h=function_add(h,{(i+k,0):P.mul(bb,c)})
        return h

    inv_sqrt={
        0:one,4:{(1,0):Fraction(-1,2)},6:{(0,1):Fraction(-1,2)},
        8:{(2,0):Fraction(3,8)},10:{(1,1):Fraction(3,4)},
        12:{(0,2):Fraction(3,8),(3,0):Fraction(-5,16)},
    }

    def residue(f,k):
        e=[(-1,one),(3,{(1,0):Fraction(1,2)})] if k==0 else [(k,one)]
        ans={}
        for (i,j),c in f.items():
            for exponent,d in e:
                if j:
                    factor=one if exponent==2*i+2 else {}
                else:
                    index=2*i-exponent-1
                    assert index<=12
                    factor=inv_sqrt.get(index,{})
                ans=P.add(ans,P.mul(P.mul(c,d),factor))
        return ans

    f1={(0,0):one};fx={(1,0):one};fy={(0,1):one}
    fx2={(2,0):one};fxy={(1,1):one}
    sections=[f1,fx,fy,fx2,fxy]
    principal=[
        [zero,zero,zero,zero,zero],
        [fy,zero,zero,zero,zero],
        [fx2,fx,zero,zero,zero],
        [fxy,fy,fx,zero,zero],
        [{(3,0):one,(1,0):aa},fx2,fy,fx,zero],
    ]
    assert all(residue(s,j)==(one if i==j else {})
               for i,s in enumerate(sections) for j in range(5))
    tensor={}
    for i,j,k,l in product(range(5),repeat=4):
        f=function_add(function_multiply(principal[i][j],sections[k]),
                       function_multiply(sections[i],principal[k][j]),-1)
        value=residue(f,l)
        if value:tensor[i,j,k,l]=value
    chart_one={P.Z:1}
    phi=[[chart_one,{}],[{},chart_one]]+P.X
    cotangents=[]
    for r in range(3):
        for c in range(2):
            cov=[{m:-v for m,v in P.X[r][j].items()} for j in range(2)]
            cov += [chart_one if s==r else {} for s in range(3)]
            cotangents.append((c,cov))
    coefficients={}
    for component,(u,v) in enumerate(P.pairs):
        cu,su=cotangents[u];cv,sv=cotangents[v]
        for (i,j,k,l),parameter_polynomial in tensor.items():
            q=P.mul(P.mul(su[i],phi[j][cv]),P.mul(sv[k],phi[l][cu]))
            for exponent,c in parameter_polynomial.items():
                if exponent not in coefficients:coefficients[exponent]=[{} for _ in P.pairs]
                coefficients[exponent][component]=P.add(coefficients[exponent][component],q,c)
    coefficients={e:q for e,q in coefficients.items() if any(q)}
    expected=dict(zip([(0,0),(1,0),(0,1)],family_basis()))
    assert coefficients==expected
    return {'coefficient_ring':'Q[a,b]',
            'Serre_dual_basis_pairing_verified_exactly':True,
            'massey_tensor_nonzero_entries':len(tensor),
            'parameter_exponents':[list(e) for e in sorted(coefficients)],
            'formal_cech_formula_equals_linear_family_exactly':True}


def projective_vf(i,j):
    """Action on P4 in coordinates [1:z0:z1:z2:z3]."""
    coordinates=[{P.Z:1}]+[P.variable(k) for k in range(4)]
    return [P.add(coordinates[j] if i==r else {},
                  P.mul(coordinates[r],coordinates[j]),-int(i==0))
            for r in range(1,5)]


def projective_wedge(F,G):
    return [P.add(P.mul(F[i],G[j]),P.mul(F[j],G[i]),-1)
            for i,j in combinations(range(4),2)]


def projective_projection(lift,transpose=False):
    ans=[{} for _ in range(6)]
    for i,j,k,l,c in lift:
        if transpose:
            i,j,k,l=j,i,l,k
        q=projective_wedge(projective_vf(i,j),projective_vf(k,l))
        ans=[P.add(a,b,c) for a,b in zip(ans,q)]
    return ans


def projective_maps_certificate():
    """Certify that the P4 and dual-P4 maps descend to the 252-space.

    Their targets have dimension 126 each by the projective Euler sequence.
    The combined map has rank 252 and annihilates the entire exact kernel
    of the action on Gr(2,5), so its two kernels are complementary 126-spaces.
    """
    columns=[]
    for transpose in (False,True):
        vectors=[]
        for i,j in P.labels:
            F=projective_vf(j,i) if transpose else projective_vf(i,j)
            if i==j:
                F=[P.add(a,b,-1) for a,b in zip(F,projective_vf(4,4))]
            vectors.append(F)
        columns.append([P.sparse_column(projective_wedge(vectors[i],vectors[j]))
                        for i,j in P.gpairs])
    gr_columns=[P.sparse_column(q) for q in P.B]
    gr_rank,relations=rational_kernel(gr_columns)
    assert gr_rank==252 and len(relations)==24
    for projection in columns:
        assert all(not combine_columns(projection,r) for r in relations)
    combined=[]
    for a,b in zip(*columns):
        out=a.copy()
        out.update({(i+6,m):c for (i,m),c in b.items()})
        combined.append(out)
    certificate=minor_certificate(combined)
    assert certificate['rank_mod_prime']==252
    images=[projective_projection(lift) for lift in LIFTS_TIMES_FOUR]
    dual_images=[projective_projection(lift,True) for lift in LIFTS_TIMES_FOUR]
    assert all(any(q) for q in images)
    assert all(not any(q) for q in dual_images)
    return {
        'grassmannian_kernel_rank_over_Q':gr_rank,
        'grassmannian_kernel_dimension':len(relations),
        'kernel_annihilated_exactly_by_both_projective_maps':True,
        'combined_projective_maps':certificate,
        'projective_target_dimensions':[126,126],
        'original_basis_P4_image_term_counts':[sum(map(len,q)) for q in images],
        'original_basis_dual_P4_images_zero':True,
        'transpose_basis_P4_images_zero':True,
        'two_components_distinct':True,
    }


def component_certificate(transpose=False):
    basis=family_basis(transpose)
    # These six exact identities prove Jacobi for EVERY linear combination.
    for q,r in combinations_with_replacement(basis,2):
        assert not any(P.linearized(q,r)), 'A family Schouten bracket is nonzero.'
    bivector=elliptic_bivector(*PARAMETERS,transpose=transpose)
    jacobi_columns=[P.sparse_column(P.linearized(bivector,q)) for q in P.B]
    jacobi=minor_certificate(jacobi_columns)
    assert jacobi['rank_mod_prime']==226
    orbit=[P.lie_derivative(v,bivector) for v in P.vectors]
    orbit_certificate=minor_certificate([P.sparse_column(q) for q in orbit])
    assert orbit_certificate['rank_mod_prime']==24
    family=orbit+basis
    assert all(not any(P.linearized(bivector,q)) for q in family)
    family_certificate=minor_certificate([P.sparse_column(q) for q in family])
    assert family_certificate['rank_mod_prime']==26
    point=[1,2,3,5,7,11]
    matrix=[[P.evaluate(P.entry(bivector,i,j),point) for j in range(6)] for i in range(6)]
    pfaffian=P.pfaffian(matrix)
    assert pfaffian==(126872 if transpose else -63)
    return {
        'transposed_matrix_units':transpose,
        'exact_pairwise_schouten_identities':6,
        'chart_terms_per_basis':[sum(map(len,q)) for q in basis],
        'selected_chart_terms':sum(map(len,bivector)),
        'jacobi':jacobi,
        'orbit':orbit_certificate,
        'family':family_certificate,
        'rank_six_witness':{'point':point,'pfaffian':pfaffian},
        'deduced_component_dimension':26,
    }


def boundary_calculations():
    """Exact rational boundary computations used in elliptic_geometry.md."""
    def matrix_from_relation(relation):
        M=[[0]*5 for _ in range(5)]
        for k,c in relation.items():
            i,j=P.labels[k]
            M[i][j]+=c
            if i==j:M[4][4]-=c
        return M

    output=[]
    for parameters in [(1,-1,1),(1,-3,2),(1,0,0),(0,1,1),(0,1,0),(0,0,1)]:
        pi=elliptic_bivector(*parameters)
        assert not any(P.linearized(pi,pi))
        orbit=[P.sparse_column(P.lie_derivative(F,pi)) for F in P.vectors]
        rank,relations=rational_kernel(orbit)
        assert all(not combine_columns(orbit,r) for r in relations)
        J=[P.sparse_column(P.linearized(pi,q)) for q in P.B]
        rank_J,kernel=rational_kernel(J)
        assert all(not combine_columns(J,r) for r in kernel)
        assert rank_J==P.rank_columns(J)
        pf=P.polynomial_pfaffian([[P.entry(pi,i,j) for j in range(6)] for i in range(6)])
        point=[0,0,0,0,0,1] if parameters==(0,0,1) else [1,2,3,5,7,11]
        assert P.evaluate(pf,point)
        output.append({
            'lambda_a_b':parameters,
            'orbit_rank_over_Q':rank,
            'stabilizer_basis_matrices':[matrix_from_relation(r) for r in relations],
            'jacobi_rank_over_Q':rank_J,
            'tangent_dimension_over_Q':252-rank_J,
            'rank_six_witness':{'point':point,'pfaffian':P.evaluate(pf,point)},
        })
    q0,qa,qb=family_basis()
    N=[P.add(P.add(a,b,2),c) for a,b,c in zip(P.vf(1,0),P.vf(3,1),P.vf(4,2))]
    assert not any(P.badd(P.lie_derivative(N,qa),qb,-1))
    assert not any(P.lie_derivative(N,qb))
    return {'boundary_points':output,'Lie_N_Pia_equals_Pib_exact':True,
            'Lie_N_Pib_zero_exact':True}


def compute_certificate():
    return {
        'version':3,
        'prime':PRIME,
        'parameters_lambda_a_b':PARAMETERS,
        'global_lifts_times_four':LIFTS_TIMES_FOUR,
        'cech_formula':cech_formula_certificate(),
        'original':component_certificate(False),
        'transpose':component_certificate(True),
        'projective_projections':projective_maps_certificate(),
        'fo_identification_used':False,
        'complete_classification_claimed':False,
    }


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--write-certificate',action='store_true')
    parser.add_argument('--boundaries',action='store_true')
    args=parser.parse_args()
    if args.boundaries:
        print(json.dumps(boundary_calculations(),indent=2))
        raise SystemExit(0)
    result=json.loads(json.dumps(compute_certificate()))
    if args.write_certificate:
        DEFAULT_CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
        print(f'Wrote {DEFAULT_CERTIFICATE}')
    else:
        assert result==json.loads(DEFAULT_CERTIFICATE.read_text()), 'Certificate differs.'
        print('Verified two distinct elliptic-type components: dimension 26, generic rank 6, complementary pure 126-dimensional representations.')
