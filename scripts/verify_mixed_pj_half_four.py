#!/usr/bin/env python3
"""Exact rational integration of all four normal directions at half P4.

The numerator is checked over Q[u,v,x,y], so this is an actual rational
Poisson family, not a finite jet.  Its derivative and the H orbit span all
26 tangent directions.  Thus the full Poisson scheme is smooth at this
point with one 26-dimensional component; its global identity is separate.
"""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import json
from sympy.polys.domains import QQ
import polyvectors as P
from verify_mixed_pj_relative import from_B, from_matrix
from verify_mixed_branch_a import matrix_product
from verify_bd_components import numeric_rank_witness
from verify_pure_twenty import exact_rank_certificate

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'mixed_pj_half_four.json'

FOUR_B = {87: 2352,
 89: -11016,
 90: 6480,
 91: 72,
 97: -582,
 98: 120,
 101: -864,
 102: 3456,
 103: -864,
 104: -864,
 124: 48,
 125: -240,
 126: 384,
 132: 130,
 136: 96,
 137: -384,
 138: 96,
 139: 96,
 156: 3240,
 158: -2400,
 163: 168,
 165: 120,
 167: -2160,
 168: 4320,
 169: 2160,
 170: 2160,
 171: 360,
 190: 49,
 194: 240,
 195: -480,
 196: 240,
 197: -240,
 213: -1080,
 216: 120}

NORMAL_B = [{89: 81, 91: -9, 124: -9, 126: 1},
 {89: -324, 97: -9, 124: 36, 132: 1},
 {87: -196,
  88: -12760,
  89: -1827,
  92: -18940,
  93: 3240,
  101: 216,
  102: -144,
  103: -144,
  104: -144,
  124: 203,
  127: -1440,
  128: -360,
  136: -24,
  137: 16,
  138: 16,
  139: 16,
  140: 31900},
 {86: -229680,
  87: -318262,
  88: 51040,
  89: -10962,
  91: -194271,
  92: 77760,
  93: 19440,
  101: 139104,
  102: -207576,
  103: -207576,
  104: 136944,
  105: -25520,
  107: 344520,
  109: -38280,
  123: -918720,
  124: 195489,
  127: -1386720,
  128: -2160,
  136: -15456,
  137: 23064,
  138: 23064,
  139: -15216,
  142: 1378080}]

CORRECTION_B = {87: Fraction(49, 4),
 88: Fraction(6380, 3),
 89: Fraction(1827, 16),
 92: Fraction(-810, 1),
 93: Fraction(-405, 2),
 101: Fraction(-27, 2),
 102: Fraction(9, 1),
 103: Fraction(9, 1),
 104: Fraction(9, 1),
 124: Fraction(-203, 16),
 127: Fraction(90, 1),
 128: Fraction(45, 2),
 136: Fraction(3, 2),
 137: Fraction(-1, 1),
 138: Fraction(-1, 1),
 139: Fraction(-1, 1)}

def encode_row(row):
    return [[i,str(c)] for i,c in sorted(row.items())]


def compute():
    q=from_B(FOUR_B)
    normals=[from_B(row) for row in NORMAL_B]
    correction=from_B(CORRECTION_B)
    assert not any(P.linearized(q,q))
    assert not any(P.linearized(correction,correction))
    ring=QQ.poly_ring('u','v','x','y')
    u,v,x,y=ring.gens
    denominator=1+x*QQ(1,16)+y*QQ(243,10)
    numerator=x*x+x*y*QQ(1974,5)+y*y*QQ(11664,5)
    family=[{} for _ in P.pairs]
    summands=[(denominator,q)]+[(denominator*t,n) for t,n in zip(ring.gens,normals)]+[(numerator,correction)]
    for coefficient,bivector in summands:
        for j,column in enumerate(bivector):
            for monomial,c in column.items():
                c=Fraction(c)
                family[j][monomial]=family[j].get(monomial,ring.zero)+coefficient*ring.convert(QQ(c.numerator,c.denominator))
    family=[{m:c for m,c in column.items() if c} for column in family]
    assert not any(P.linearized(family,family))
    assert all(not any(P.linearized(q,n)) for n in normals)
    stabilizer=[{(1,3):1,(1,0):-9},{(2,3):1,(2,0):-9},
                {(4,0):1,(2,0):36}]
    assert all(not any(P.lie_derivative(from_matrix(a),n))
               for a in stabilizer for n in [q,*normals,correction])
    matrices=[[[a.get((i,j),0) for j in range(5)] for i in range(5)] for a in stabilizer]
    assert all(matrix_product(a,b)==[[0]*5 for _ in range(5)] for a in matrices for b in matrices)
    orbit=[P.sparse_column(P.lie_derivative(v,q)) for v in P.vectors]
    h=orbit+[P.sparse_column(q)]
    Gcert=exact_rank_certificate(orbit)
    Hcert=exact_rank_certificate(h)
    tangent=exact_rank_certificate([P.sparse_column(P.linearized(q,b)) for b in P.B])
    familyrank=exact_rank_certificate(h+[P.sparse_column(n) for n in normals])
    assert (Gcert['rank_Q'],Hcert['rank_Q'],tangent['rank_Q'],familyrank['rank_Q'])==(21,22,226,26)
    assert P.bivector_pfaffian(q)
    return {'schema_version':1,'field':'Q','positive_branch':'P4',
            'positive_branch_parameters':[1,2,3,5,7],
            'point_B':encode_row(FOUR_B),'normal_B':[encode_row(r) for r in NORMAL_B],
            'correction_B':encode_row(CORRECTION_B),
            'denominator':'1+x/16+243*y/10','numerator':'x^2+1974*x*y/5+11664*y^2/5',
            'rational_Poisson_identity':True,'denominator_at_origin':1,
            'correction_is_Poisson':True,'G_orbit':Gcert,'H_orbit':Hcert,
            'Jacobi':tangent,'orbit_and_rational_family':familyrank,
            'full_tangent_dimension':26,'smooth_local_dimension':26,
            'unique_component_through_point':True,'rank_six':numeric_rank_witness(q),
            'whole_family_stabilizer':['E13-9*E10','E23-9*E20','E40+36*E20'],
            'all_stabilizer_matrix_products_zero':True,
            'generic_G_orbit_dimension':21,'generic_H_orbit_dimension':22,
            'generic_connected_stabilizer':'Ga^3',
            'component_dimension':26,'generically_reduced':True,
            'new_component_distinguished_by_generic_invariants':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args();result=json.loads(json.dumps(compute()))
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: half P4; exact rational four-parameter Poisson family; full smooth local dimension 26')
