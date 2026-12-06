#!/usr/bin/env python3
"""Explicit standard-component degenerations through four half branches.

All identities are checked over Q in the full 252-dimensional space of
global bivectors.  The 7-parameter positive branch is linked to SAMPLE_B
by verify_mixed_pj_half.py.  Here a quadratic polynomial curve through a
conjugate of that point has every nonzero parameter in C_std.  Its full
Jacobi tangent has dimension 27, proving smoothness and unique component
membership when combined with the known dimension of C_std.

Only the Python standard library and repository arithmetic are required.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
import json

import polyvectors as P
from verify_bd_components import numeric_rank_witness, rational_kernel
from verify_mixed_branch_a import conjugate_B, from_B, matrix_product
from verify_mixed_fixed_directions import coordinates_in_span
from verify_pure_twenty import exact_rank_certificate
from verify_nilpotent_component import obstruction_projection, quadratic_obstructions

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_pj_half_standard.json'

# Basis indices are zero-based and use polyvectors.py.  This is the main
# positive-branch sample (a,b,c,d,e,f,z)=(1,2,1,2,3,5,7), multiplied by 2.
SAMPLE_B = {
    156:-90,158:-200,171:30,90:-180,91:6,125:-20,102:-96,87:-60,
    159:1170,89:507,167:-150,124:4,194:20,126:32,137:-32,168:60,
    195:-40,163:14,169:120,196:20,97:18,104:24,101:24,103:24,
    138:8,136:8,190:10,197:-20,132:6,139:8,170:120,
    254:F(-234,5),216:F(-234,5),253:F(-234,5),165:F(-234,5),
    98:F(-234,5),252:F(-234,5),
}
ORDER = (0,1,3,2,4)
C_NUMERATORS = (-1,-3,1,3,-3,-1)
C_DENOMINATOR = 5
D_NUMERATORS = (-18356,-19898,39334,80163,-115470,43047)
D_DENOMINATOR = 2983500
N = {(1,3):-20,(2,0):255,(2,3):-20,(4,0):117}
G = [[F(c) for c in row] for row in [
    [1,0,0,0,0],[-F(3,2),1,0,0,0],
    [F(3,4),-F(1,2),1,0,F(5,3)],[3,0,0,1,0],[0,0,0,0,1],
]]


ADDITIONAL_WITNESSES = {'one': {'sample_B': {158: F(-1000, 1),
                      171: F(150, 1),
                      91: F(30, 1),
                      125: F(-100, 1),
                      87: F(20, 1),
                      89: F(-147, 1),
                      167: F(30, 1),
                      124: F(20, 1),
                      194: F(100, 1),
                      126: F(160, 1),
                      137: F(-160, 1),
                      195: F(-200, 1),
                      163: F(70, 1),
                      169: F(1500, 1),
                      196: F(100, 1),
                      138: F(40, 1),
                      136: F(40, 1),
                      197: F(-100, 1),
                      139: F(40, 1),
                      170: F(1500, 1),
                      168: F(1500, 1)},
         'order': (0, 1, 3, 4, 2),
         'C': [F(1, 5),
               F(51, 49),
               F(3, 5),
               F(451, 245),
               F(-3, 5),
               F(-353, 245)],
         'D': [F(2, 125),
               F(-1, 2450),
               F(0, 1),
               F(-201, 12250),
               F(0, 1),
               F(0, 1)],
         'N': {(1, 3): F(-100, 1), (2, 0): F(735, 1), (2, 3): F(100, 1)},
         'G': [[F(1, 1), F(0, 1), F(0, 1), F(-20, 147), F(0, 1)],
               [F(1, 10), F(1, 1), F(0, 1), F(-2, 147), F(0, 1)],
               [F(0, 1), F(-3, 2), F(1, 1), F(0, 1), F(-100, 603)],
               [F(0, 1), F(0, 1), F(0, 1), F(1, 1), F(0, 1)],
               [F(-7, 456), F(0, 1), F(0, 1), F(0, 1), F(1, 1)]],
         'integer_scale': 1,
         'expected_tangent': 28},
 'two': {'sample_B': {156: F(-90, 1),
                      158: F(-100, 1),
                      171: F(15, 1),
                      90: F(-180, 1),
                      91: F(3, 1),
                      125: F(-10, 1),
                      102: F(-96, 1),
                      87: F(-62, 1),
                      89: F(-174, 1),
                      167: F(270, 1),
                      124: F(2, 1),
                      194: F(10, 1),
                      126: F(16, 1),
                      137: F(-16, 1),
                      168: F(90, 1),
                      195: F(-20, 1),
                      163: F(7, 1),
                      169: F(150, 1),
                      196: F(10, 1),
                      104: F(24, 1),
                      101: F(24, 1),
                      103: F(24, 1),
                      138: F(4, 1),
                      136: F(4, 1),
                      197: F(-10, 1),
                      139: F(4, 1),
                      170: F(150, 1)},
         'order': (0, 1, 3, 2, 4),
         'C': [F(29, 10),
               F(5, 2),
               F(33, 10),
               F(3, 5),
               F(-3, 5),
               F(-1, 5)],
         'D': [F(29, 600),
               F(-2, 75),
               F(0, 1),
               F(4, 25),
               F(0, 1),
               F(0, 1)],
         'N': {(1, 3): F(-10, 1), (2, 0): F(60, 1), (2, 3): F(-10, 1)},
         'G': [[F(1, 1), F(0, 1), F(0, 1), F(0, 1), F(0, 1)],
               [F(-31, 10), F(1, 1), F(0, 1), F(0, 1), F(0, 1)],
               [F(0, 1), F(-1, 2), F(1, 1), F(0, 1), F(-10, 81)],
               [F(6, 1), F(0, 1), F(0, 1), F(1, 1), F(0, 1)],
               [F(-7, 930), F(0, 1), F(0, 1), F(0, 1), F(1, 1)]],
         'integer_scale': 1,
         'expected_tangent': 28},
 'three': {'sample_B': {156: F(-450, 1),
                        158: F(-500, 1),
                        171: F(75, 1),
                        90: F(-900, 1),
                        91: F(15, 1),
                        125: F(-50, 1),
                        102: F(-480, 1),
                        87: F(-310, 1),
                        159: F(31500, 1),
                        89: F(15405, 1),
                        167: F(-3900, 1),
                        124: F(10, 1),
                        194: F(50, 1),
                        126: F(80, 1),
                        137: F(-80, 1),
                        168: F(450, 1),
                        195: F(-100, 1),
                        163: F(35, 1),
                        169: F(750, 1),
                        196: F(50, 1),
                        97: F(-17262, 1),
                        104: F(120, 1),
                        101: F(120, 1),
                        103: F(120, 1),
                        138: F(20, 1),
                        136: F(20, 1),
                        165: F(5760, 1),
                        190: F(279, 1),
                        197: F(-50, 1),
                        98: F(5760, 1),
                        132: F(750, 1),
                        139: F(20, 1),
                        170: F(750, 1),
                        213: F(42120, 1),
                        216: F(5760, 1),
                        254: F(-1260, 1),
                        253: F(-1260, 1),
                        252: F(-1260, 1)},
           'order': (0, 1, 2, 3, 4),
           'C': [F(121, 215),
                 F(-51, 215),
                 F(7, 43),
                 F(1, 5),
                 F(3, 5),
                 F(-3, 5)],
           'D': [F(391, 21500),
                 F(-907, 64500),
                 F(0, 1),
                 F(4, 125),
                 F(0, 1),
                 F(0, 1)],
           'N': {(1, 3): F(-100, 3), (2, 3): F(-75, 1), (4, 0): F(-3870, 1)},
           'G': [[F(1, 1), F(0, 1), F(0, 1), F(0, 1), F(0, 1)],
                 [F(-15502, 5265), F(1, 1), F(-2, 3), F(0, 1), F(-5, 9)],
                 [F(-93, 20), F(3, 2), F(0, 1), F(0, 1), F(0, 1)],
                 [F(6, 1), F(0, 1), F(0, 1), F(1, 1), F(0, 1)],
                 [F(0, 1), F(0, 1), F(0, 1), F(0, 1), F(1, 1)]],
           'integer_scale': 1,
           'expected_tangent': 27}}


def inverse(matrix):
    aug = [list(row)+[F(i==j) for j in range(5)]
           for i,row in enumerate(matrix)]
    for i in range(5):
        pivot = next(j for j in range(i,5) if aug[j][i])
        aug[i],aug[pivot] = aug[pivot],aug[i]
        scale = aug[i][i]
        aug[i] = [x/scale for x in aug[i]]
        for j in range(5):
            if j != i:
                scale = aug[j][i]
                aug[j] = [x-scale*y for x,y in zip(aug[j],aug[i])]
    return [row[5:] for row in aug]


def vector_from_matrix(matrix):
    out = [{} for _ in range(6)]
    for (i,j),c in matrix.items():
        out = [P.add(a,b,c) for a,b in zip(out,P.vf(i,j))]
    return out


def linear_combination(vectors, coefficients):
    out = [{} for _ in P.pairs]
    for v,c in zip(vectors,coefficients):
        out = P.badd(out,v,c)
    return out


def integer_vector(v, scale):
    scaled = [{m:F(c)*scale for m,c in p.items()} for p in v]
    assert all(c.denominator==1 for p in scaled for c in p.values())
    return [{m:int(c) for m,c in p.items()} for p in scaled]


def encode_row(row):
    return [[i,str(c)] for i,c in sorted(row.items())]


def compute_case(sample, order, c_coefficients, d_coefficients, n, g, scale=1, expected_tangent=27):
    q = from_B(sample)
    assert not any(P.linearized(q,q))
    identity = [[F(i==j) for j in range(5)] for i in range(5)]
    g_inverse = inverse(g)
    assert matrix_product(g,g_inverse)==identity
    n_matrix = [[F(n.get((i,j),0)) for j in range(5)] for i in range(5)]
    assert matrix_product(n_matrix,n_matrix)==[[0]*5 for _ in range(5)]

    # H_i=E_ii-E_55 for i=1,...,4.  The standard order is (1,2,4,3,5).
    cartan = [P.wedge(P.vectors[20+i],P.vectors[20+j])
              for i,j in combinations(range(4),2)]
    standard = linear_combination(
        [P.wedge(P.vf(i,j),P.vf(j,i)) for i,j in combinations(order,2)],
        [1]*10)
    c = linear_combination(cartan,c_coefficients)
    d = linear_combination(cartan,d_coefficients)
    base = P.badd(standard,c)
    n_vector = vector_from_matrix(n)

    def lie(v):
        return P.lie_derivative(n_vector,v)

    # P.lie_derivative is minus the infinitesimal pushforward action.
    lb,ld = lie(base),lie(d)
    l2d = lie(ld)
    assert not any(lie(lb))
    assert not any(lie(l2d))
    f0 = P.badd(P.badd([{} for _ in P.pairs],lb,-1),l2d,F(1,2))
    f1 = P.badd(base,ld,-1)
    coefficients = [f0,f1,d]
    transformed = conjugate_B(sample,g,g_inverse)
    assert not any(P.badd(f0,transformed,-1))

    # Direct full polynomial Jacobi, not only a finite deformation jet.
    for degree in range(5):
        residual = [{} for _ in P.triples]
        for i,a in enumerate(coefficients):
            j = degree-i
            if 0<=j<3:
                residual = P.badd(residual,P.linearized(a,coefficients[j]))
        assert not any(residual)
    assert not any(P.linearized(base,base))
    assert not any(P.linearized(base,d))
    assert not any(P.linearized(d,d))

    _,solve = coordinates_in_span([P.sparse_column(b) for b in P.B])
    rows = []
    for v in coefficients:
        remainder,row = solve(P.sparse_column(v))
        assert not remainder
        rows.append(row)
    # A separate action computation at s=1 fixes the pushforward convention.
    remainder,row = solve(P.sparse_column(P.badd(base,d)))
    assert not remainder
    unipotent = [[identity[i][j]+n_matrix[i][j] for j in range(5)]
                 for i in range(5)]
    unipotent_inverse = [[identity[i][j]-n_matrix[i][j] for j in range(5)]
                         for i in range(5)]
    value_one = linear_combination(coefficients,[1,1,1])
    assert not any(P.badd(conjugate_B(row,unipotent,unipotent_inverse),value_one,-1))

    integral = integer_vector(q,scale)
    orbit = [P.sparse_column(P.lie_derivative(v,integral)) for v in P.vectors]
    g_cert = exact_rank_certificate(orbit)
    h_cert = exact_rank_certificate(orbit+[P.sparse_column(integral)])
    jacobi = exact_rank_certificate(
        [P.sparse_column(P.linearized(integral,b)) for b in P.B])
    assert (g_cert['rank_Q'],h_cert['rank_Q'],jacobi['rank_Q'])==(20,21,252-expected_tangent)
    rank_witness = numeric_rank_witness(integral)
    assert rank_witness['rank_lower_bound']==6

    result = {
        'schema_version':1,'field':'Q','sample_B':encode_row(sample),
        'standard_order_one_based':[i+1 for i in order],
        'cartan_basis':'H_i=E_ii-E_55, i=1,...,4; lexicographic wedge pairs',
        'C':[str(c0) for c0 in c_coefficients],
        'D':[str(d0) for d0 in d_coefficients],
        'N_one_based':[[i+1,j+1,str(c)] for (i,j),c in sorted(n.items())],
        'conjugation_matrix':[[str(c) for c in row] for row in g],
        'conjugation_inverse':[[str(c) for c in row] for row in g_inverse],
        'curve_B_by_degree':[encode_row(row) for row in rows],
        'identities':{'N_squared_zero':True,'L_N_squared_base_zero':True,
                      'L_N_cubed_D_zero':True,'constant_is_conjugate_sample':True,
                      'all_five_Jacobi_coefficients_zero':True,
                      'direct_pushforward_at_one':True},
        'integer_scale_for_ranks':scale,'G_orbit':g_cert,'H_orbit':h_cert,
        'Jacobi':jacobi,'full_tangent_dimension':expected_tangent,'rank_six':rank_witness,
        'standard_component_membership':True,
        'smooth_unique_standard_component':expected_tangent==27,
    }
    return json.loads(json.dumps(result))


def normal_quadratic_certificate(q, factors, g):
    q=integer_vector(q,1)
    orbit=[P.sparse_column(P.lie_derivative(v,q)) for v in P.vectors]+[P.sparse_column(q)]
    rank,indices,_=P.rank_columns(orbit,keep_certificate=True);assert rank==21
    ob=[orbit[i] for i in indices]
    _,selected,_=P.rank_columns(ob+[P.sparse_column(b) for b in P.B],keep_certificate=True)
    source=[i-21 for i in selected[21:]];assert len(source)==231
    J=[P.sparse_column(P.linearized(q,P.B[i])) for i in source]
    rank,kernel=rational_kernel(J);assert rank==224 and len(kernel)==7
    rows=[]
    for relation in kernel:
        row={source[i]:c for i,c in relation.items()}
        den=lcm(*(c.denominator for c in row.values()))
        content=reduce(gcd,(int(c*den) for c in row.values()))
        rows.append({i:int(c*den)//content for i,c in row.items()})
    normals=[from_B(row) for row in rows]
    rank,project=obstruction_projection(J);assert rank==224
    quadrics=quadratic_obstructions(normals,project);assert len(quadrics)==1
    product={}
    for i,c in factors[0].items():
        for j,d in factors[1].items():
            mon=tuple(sorted((i,j)));product[mon]=product.get(mon,0)+c*d
    product={m:c for m,c in product.items() if c}
    assert quadrics[0]==product
    assert rational_kernel(factors)[0]==2
    # Conjugate back the cocharacter diag(1,1,1,1,s^-1).
    diagonal=[[F(-1 if i==j==4 else 0) for j in range(5)] for i in range(5)]
    torus=matrix_product(matrix_product(inverse(g),diagonal),g)
    torus_row={(i,j):c for i,row in enumerate(torus) for j,c in enumerate(row) if c}
    tv=vector_from_matrix(torus_row);assert not any(P.lie_derivative(tv,q))
    rank,solve=coordinates_in_span(ob+[P.sparse_column(n) for n in normals]);assert rank==28
    action=[]
    for n in normals:
        rem,lift=solve({r:-c for r,c in P.sparse_column(P.lie_derivative(tv,n)).items()})
        assert not rem
        action.append({i-21:c for i,c in lift.items() if i>=21})
    assert rational_kernel(action)[0]==1
    for column in action:
        twice={}
        for i,c in column.items():
            for j,d in action[i].items():twice[j]=twice.get(j,0)+c*d
        assert {j:c for j,c in twice.items() if c}==column
    factor_weights=[]
    for factor in factors:
        image={j:sum(factor.get(i,0)*column.get(i,0) for i in range(7))
               for j,column in enumerate(action)}
        image={j:c for j,c in image.items() if c}
        assert not image or image==factor
        factor_weights.append(int(bool(image)))
    assert sorted(factor_weights)==[0,1]
    return {'normal_dimension':7,'Jacobi_image_rank':224,'normal_B':[encode_row(r) for r in rows],
            'quadratic_obstruction_rank':1,
            'quadric':[[list(m),str(c)] for m,c in sorted(product.items())],
            'distinct_linear_factors':[encode_row(r) for r in factors],
            'torus_generator':[[str(c) for c in row] for row in torus],
            'torus_normal_action':[encode_row(r) for r in action],
            'normal_weights':[0,0,0,0,0,0,1],'factor_weights':factor_weights,
            'local_dimension_upper_bound':27,'full_local_dimension':27,
            'higher_obstructions_determined':False,'component_uniqueness_proved':False}


def compute():
    cases={'main':compute_case(SAMPLE_B,ORDER,
        [F(x,C_DENOMINATOR) for x in C_NUMERATORS],
        [F(x,D_DENOMINATOR) for x in D_NUMERATORS],N,G,5)}
    for name,d in ADDITIONAL_WITNESSES.items():
        cases[name]=compute_case(d['sample_B'],d['order'],d['C'],d['D'],
                                 d['N'],d['G'],d['integer_scale'],d['expected_tangent'])
    factors={'one':[{2:1,4:-2450,6:1127550},{3:1,4:1862000,6:-16096800}],
             'two':[{2:1,5:8,6:819070},{3:9,5:-2480,6:2516952}]}
    for name,fs in factors.items():
        cases[name]['normal_quadratic']=normal_quadratic_certificate(
            from_B(ADDITIONAL_WITNESSES[name]['sample_B']),fs,ADDITIONAL_WITNESSES[name]['G'])
    return {'schema_version':2,'field':'Q','standard_branch_samples':cases,
            'P0_and_P3_entire_branches_in_standard':True,
            'P1_and_P2_only_sample_membership_proved':True}


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: explicit quadratic standard degeneration; '
          'P0/P1/P2/P3 samples in C_std; P0/P3 smooth tangent 27, P1/P2 tangent 28')
