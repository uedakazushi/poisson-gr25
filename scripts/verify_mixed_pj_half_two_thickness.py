#!/usr/bin/env python3
"""An exact first-order thickening of the second boundary component.

The certificate supplies a polynomial eta(a0,a1,a2,a3) in the B basis.
This verifier checks [F(a),eta(a)]=0 in the full big-cell three-vector
space, and checks that eta(0) adds the twenty-seventh independent tangent
direction to the orbit and four-parameter family.  No finite jet argument
or computer algebra kernel computation is used in the verification.

Together with the full quadratic square proved by
verify_mixed_pj_half_two_component.py, the formal inverse function theorem
gives the complete local ring C[[u1,...,u26,d]]/(d^2).

The displayed auxiliary denominator records how eta was normalized; the
polynomial numerator itself is used, so the thickening needs no division.
The explicit numerator is retained certificate input; --write-certificate
recomputes its verification metadata, without solving a syzygy problem.
Requires the existing component verifier and python-flint.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import json

from flint import fmpq
import polyvectors as P
import verify_mixed_pj_seventh_local as L
import verify_mixed_pj_half_two_component as C

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'mixed_pj_half_two_thickness.json'


def from_B(row):
    out=[{} for _ in P.pairs]
    for i,c in row.items():
        c=F(c)
        out=P.badd(out,P.B[i],fmpq(c.numerator,c.denominator))
    return out


def polynomial_product(left,right):
    result={}
    for m,c in left.items():
        for n,d in right.items():
            L.accumulate(result,{tuple(sorted(m+n)):c*d},1)
    return result


def thickening_data(certificate=None):
    """Return the complete polynomial eta as monomial -> bivector."""
    if certificate is None:
        certificate=json.loads(CERTIFICATE.read_text())
    rows={}
    for monomial,encoded in certificate['numerator_B']:
        monomial=tuple(monomial)
        assert monomial==tuple(sorted(monomial))
        assert all(isinstance(i,int) and 0<=i<4 for i in monomial)
        assert monomial not in rows
        row={int(i):F(c) for i,c in encoded}
        assert len(row)==len(encoded) and all(c for c in row.values())
        assert all(0<=i<len(P.B) for i in row)
        rows[monomial]=row
    return rows,{m:from_B(row) for m,row in rows.items()}


def compute(certificate):
    rows,eta=thickening_data(certificate)
    assert len(rows)==104 and max(map(len,rows))==10
    assert sum(map(len,rows.values()))==1556

    denominator={tuple(m):F(c) for m,c in certificate['denominator']}
    expected={():F(1)}
    for factor in [
        {():F(-27),(2,):F(1)},
        {():F(-27),(2,):F(1)},
        {():F(-174),(2,):F(7)},
        {():F(6),(3,):F(-12),(2,3):F(1)},
    ]:
        expected=polynomial_product(expected,factor)
    expected={m:c/F(-761076) for m,c in expected.items()}
    assert denominator==expected and denominator[()]==1

    family={():from_B(C.BASE_B),**{m:from_B(row) for m,row in C.TERMS_B.items()}}
    residual={}
    for m,vector in family.items():
        for n,tangent in eta.items():
            monomial=tuple(sorted(m+n))
            L.accumulate(residual.setdefault(monomial,{}),
                         P.sparse_column(P.linearized(vector,tangent)),1)
    assert not any(residual.values())

    q=family[()]
    orbit=[P.sparse_column(P.lie_derivative(v,q)) for v in P.vectors]
    orbit.append(P.sparse_column(q))
    parameters=[P.sparse_column(family[i,]) for i in range(4)]
    assert L.rank(orbit)==22
    assert L.rank(orbit+parameters)==26
    assert L.rank(orbit+parameters+[P.sparse_column(eta[()])])==27

    component=json.loads(C.CERTIFICATE.read_text())
    fifth={int(i):F(c) for i,c in component['fifth_normal_B']}
    assert rows[()]==fifth
    return {
        'polynomial_parameter_count':4,
        'polynomial_degree':10,
        'parameter_monomial_count':104,
        'B_coefficient_count':1556,
        'full_big_cell_tangent_identity':True,
        'auxiliary_denominator_degree':5,
        'auxiliary_denominator_value_at_origin':'1',
        'polynomial_numerator_used_without_division':True,
        'origin_equals_previously_verified_fifth_normal':True,
        'H_orbit_dimension':22,
        'orbit_plus_family_differential_rank':26,
        'orbit_plus_family_plus_eta_differential_rank':27,
        'formal_square_obstruction_dependency':'mixed_pj_half_two_component.json',
        'formal_local_model':'C[[u1,...,u26,d]]/(d^2)',
        'unique_irreducible_component_through_base':True,
        'reduced_support_smooth_dimension':26,
        'generic_component_multiplicity':2,
        'all_boundary_points_have_this_local_model':False,
    }


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    certificate=json.loads(CERTIFICATE.read_text())
    result=compute(certificate)
    if args.write_certificate:
        certificate['verification']=result
        CERTIFICATE.write_text(json.dumps(certificate,separators=(',',':'))+'\n')
    else:
        assert result==certificate['verification']
    print('PASS: full polynomial tangent identity; transverse rank27; '
          'complete local double structure on a smooth 26-dimensional support')
