#!/usr/bin/env python3
"""Two actual Poisson lines leaving the standard component at half P1/P2.

Each nonzero line is a single H orbit with G/H dimensions 21/22 and full
tangent dimension 27.  All five normal directions are retained; the sole
quadratic obstruction is a square, giving local dimension at most 26.
No claim about the full higher ideal or the identity of its components is
deduced from this quadratic information.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import reduce
from math import gcd, lcm
from pathlib import Path
import json

import polyvectors as P
from verify_bd_components import rational_kernel, numeric_rank_witness
from verify_mixed_branch_a import matrix_product
from verify_mixed_fixed_directions import coordinates_in_span
from verify_mixed_pj_half_standard import (
    ADDITIONAL_WITNESSES, from_B, encode_row, integer_vector,
    inverse, vector_from_matrix)
from verify_nilpotent_component import obstruction_projection, quadratic_obstructions
from verify_pure_twenty import exact_rank_certificate

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'mixed_pj_half_boundary.json'
DIRECTIONS={
    'one':{91:-210,127:-4560,87:-140,123:-9120,89:4221,140:-274968,124:70,142:13680},
    'two':{92:-16740,91:-21,127:-930,88:-11160,87:-14,123:-1860,89:651,
           140:-69750,124:7,142:2790},
}


def normal_certificate(q, orbit):
    rank,indices,_=P.rank_columns(orbit,keep_certificate=True);assert rank==22
    ob=[orbit[i] for i in indices]
    rank,selected,_=P.rank_columns(ob+[P.sparse_column(b) for b in P.B],keep_certificate=True)
    assert rank==252
    source=[i-22 for i in selected[22:]];assert len(source)==230
    J=[P.sparse_column(P.linearized(q,P.B[i])) for i in source]
    rank,kernel=rational_kernel(J);assert rank==225 and len(kernel)==5
    rows=[]
    for relation in kernel:
        row={source[i]:c for i,c in relation.items()}
        denominator=lcm(*(c.denominator for c in row.values()))
        content=reduce(gcd,(int(c*denominator) for c in row.values()))
        rows.append({i:int(c*denominator)//content for i,c in row.items()})
    rank,project=obstruction_projection(J);assert rank==225
    quadrics=quadratic_obstructions([from_B(r) for r in rows],project)
    assert len(quadrics)==1
    quadric=quadrics[0]
    pivot=next(i for i in range(5) if quadric.get((i,i)))
    scale=F(quadric[pivot,pivot]);linear={pivot:F(1)}
    for i in range(5):
        if i!=pivot:
            c=F(quadric.get(tuple(sorted((i,pivot))),0))/(2*scale)
            if c:linear[i]=c
    square={}
    for i,c in linear.items():
        for j,d in linear.items():
            mon=tuple(sorted((i,j)));square[mon]=square.get(mon,0)+scale*c*d
    assert {m:c for m,c in square.items() if c}==quadric
    return {'full_Jacobi_rank_Q':225,'full_tangent_dimension':27,
            'normal_dimension':5,'source_B':source,'normal_B':[encode_row(r) for r in rows],
            'quadratic_obstruction_rank':1,'square_scalar':str(scale),
            'square_linear_factor':encode_row(linear),
            'local_dimension_upper_bound':26,'higher_ideal_determined':False}


def compute_case(name):
    witness=ADDITIONAL_WITNESSES[name]
    q=integer_vector(from_B(witness['sample_B']),1)
    n=integer_vector(from_B(DIRECTIONS[name]),1)
    assert all(not any(v) for v in [P.linearized(q,q),P.linearized(q,n),P.linearized(n,n)])
    g=witness['G']
    diagonal=[[F(-1 if i==j==4 else 0) for j in range(5)] for i in range(5)]
    torus=matrix_product(matrix_product(inverse(g),diagonal),g)
    tv=vector_from_matrix({(i,j):c for i,row in enumerate(torus) for j,c in enumerate(row) if c})
    assert not any(P.lie_derivative(tv,q))
    assert not any(P.badd(P.lie_derivative(tv,n),n))
    base_orbit=[P.sparse_column(P.lie_derivative(v,q)) for v in P.vectors]
    assert rational_kernel(base_orbit+[P.sparse_column(q),P.sparse_column(n)])[0]==22
    point=P.badd(q,n)
    orbit=[P.sparse_column(P.lie_derivative(v,point)) for v in P.vectors]
    Gcert=exact_rank_certificate(orbit)
    Hcert=exact_rank_certificate(orbit+[P.sparse_column(point)])
    assert (Gcert['rank_Q'],Hcert['rank_Q'])==(21,22)
    stabilizer=[{(1,3):1},{(2,0):1},{(2,3):1}]
    if name=='two':stabilizer[0][1,0]=6
    assert all(not any(P.lie_derivative(vector_from_matrix(a),v))
               for a in stabilizer for v in [q,n])
    matrices=[[[a.get((i,j),0) for j in range(5)] for i in range(5)] for a in stabilizer]
    assert all(matrix_product(a,b)==[[0]*5 for _ in range(5)] for a in matrices for b in matrices)
    image_columns=[{i:matrix[i][j] for i in range(5) if matrix[i][j]}
                   for matrix in matrices for j in range(5)]
    kernel_columns=[{(k,i):matrix[i][j] for k,matrix in enumerate(matrices)
                     for i in range(5) if matrix[i][j]} for j in range(5)]
    assert rational_kernel(image_columns)[0]==2
    assert 5-rational_kernel(kernel_columns)[0]==3
    local=normal_certificate(point,orbit+[P.sparse_column(point)])
    rank=numeric_rank_witness(point);assert rank['rank_lower_bound']==6
    return {'base_standard_branch':name,'line_direction_B':encode_row(DIRECTIONS[name]),
            'all_three_Jacobi_coefficients_zero':True,'torus_direction_weight':1,
            'nonzero_line_is_one_H_orbit':True,'G_orbit':Gcert,'H_orbit':Hcert,
            'rank_six':rank,'connected_stabilizer':'Ga^3',
            'stabilizer_total_image_dimension':2,'stabilizer_common_kernel_dimension':3,
            'nonzero_points_outside_standard_component':True,
            'base_has_a_nonstandard_component':True,'nonstandard_component_dimension_upper_bound':26,
            'full_normal_calculation':local,'global_component_identity_determined':False}


def compute():
    return json.loads(json.dumps({'schema_version':1,'field':'Q',
                     'two_boundary_lines':{name:compute_case(name) for name in DIRECTIONS}}))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: two actual lines outside C_std; full normal5, quadratic square, local dimension at most26')
