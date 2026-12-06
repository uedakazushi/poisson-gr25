#!/usr/bin/env python3
"""An explicit standard-component degeneration through the main half branch.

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
from itertools import combinations
from pathlib import Path
import json

import polyvectors as P
from verify_bd_components import numeric_rank_witness
from verify_mixed_branch_a import conjugate_B, from_B, matrix_product
from verify_mixed_fixed_directions import coordinates_in_span
from verify_pure_twenty import exact_rank_certificate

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


def compute():
    q = from_B(SAMPLE_B)
    assert not any(P.linearized(q,q))
    identity = [[F(i==j) for j in range(5)] for i in range(5)]
    g_inverse = inverse(G)
    assert matrix_product(G,g_inverse)==identity
    n_matrix = [[F(N.get((i,j),0)) for j in range(5)] for i in range(5)]
    assert matrix_product(n_matrix,n_matrix)==[[0]*5 for _ in range(5)]

    # H_i=E_ii-E_55 for i=1,...,4.  The standard order is (1,2,4,3,5).
    cartan = [P.wedge(P.vectors[20+i],P.vectors[20+j])
              for i,j in combinations(range(4),2)]
    standard = linear_combination(
        [P.wedge(P.vf(i,j),P.vf(j,i)) for i,j in combinations(ORDER,2)],
        [1]*10)
    c = linear_combination(cartan,[F(x,C_DENOMINATOR) for x in C_NUMERATORS])
    d = linear_combination(cartan,[F(x,D_DENOMINATOR) for x in D_NUMERATORS])
    base = P.badd(standard,c)
    n_vector = vector_from_matrix(N)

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
    transformed = conjugate_B(SAMPLE_B,G,g_inverse)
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

    integral = integer_vector(q,5)
    orbit = [P.sparse_column(P.lie_derivative(v,integral)) for v in P.vectors]
    g_cert = exact_rank_certificate(orbit)
    h_cert = exact_rank_certificate(orbit+[P.sparse_column(integral)])
    jacobi = exact_rank_certificate(
        [P.sparse_column(P.linearized(integral,b)) for b in P.B])
    assert (g_cert['rank_Q'],h_cert['rank_Q'],jacobi['rank_Q'])==(20,21,225)
    rank_witness = numeric_rank_witness(integral)
    assert rank_witness['rank_lower_bound']==6

    result = {
        'schema_version':1,'field':'Q','sample_B':encode_row(SAMPLE_B),
        'standard_order_one_based':[i+1 for i in ORDER],
        'cartan_basis':'H_i=E_ii-E_55, i=1,...,4; lexicographic wedge pairs',
        'C':{'numerators':C_NUMERATORS,'denominator':C_DENOMINATOR},
        'D':{'numerators':D_NUMERATORS,'denominator':D_DENOMINATOR},
        'N_one_based':[[i+1,j+1,c] for (i,j),c in sorted(N.items())],
        'conjugation_matrix':[[str(c) for c in row] for row in G],
        'conjugation_inverse':[[str(c) for c in row] for row in g_inverse],
        'curve_B_by_degree':[encode_row(row) for row in rows],
        'identities':{'N_squared_zero':True,'L_N_squared_base_zero':True,
                      'L_N_cubed_D_zero':True,'constant_is_conjugate_sample':True,
                      'all_five_Jacobi_coefficients_zero':True,
                      'direct_pushforward_at_one':True},
        'integer_scale_for_ranks':5,'G_orbit':g_cert,'H_orbit':h_cert,
        'Jacobi':jacobi,'full_tangent_dimension':27,'rank_six':rank_witness,
        'standard_component_membership':True,
    }
    return json.loads(json.dumps(result))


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
          'main half sample in C_std, tangent 27, G/H orbit 20/21, rank six')
