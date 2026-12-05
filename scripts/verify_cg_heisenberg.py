#!/usr/bin/env python3
"""Identify both pure CG components with the Heisenberg quintic families.

For q=1+z^5/3 and g=diag(1,z,z,1,q/z^2), this checks every chart
coefficient of

    g * Pi_minus(q/3,z^5/q) = q * Psi_minus(1,z),
    g^(-T) * Pi_plus(q/3,z^5/q) = q * Psi_plus(1,z).

The rational identities are checked over Q[z], after multiplying by q.
The identity -theta(Psi_minus(s,t))=Psi_plus(s,t) is checked separately
using explicit matrix-unit lifts of the Heisenberg basis.  Only the Python
standard library and the existing local verification modules are used.
"""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path
import json

import polyvectors as P
import verify_cg_deformations as C
import verify_heisenberg_families as H


CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'cg_heisenberg.json'
COORDINATE_WEIGHTS=[]
for a in range(3):
    for b in range(2):
        w=[0]*5
        w[a+2]+=1
        w[b]-=1
        COORDINATE_WEIGHTS.append(tuple(w))


@lru_cache(None)
def chart_weight(component,exponent):
    """Pushforward weight of z^exponent d_i wedge d_j."""
    i,j=P.pairs[component]
    return tuple(COORDINATE_WEIGHTS[i][a]+COORDINATE_WEIGHTS[j][a]
                 -sum(exponent[k]*COORDINATE_WEIGHTS[k][a] for k in range(6))
                 for a in range(5))


def rational_identity(coefficients,curve,sign):
    """Check g^sign * Pi(q/3,z^5/q) = q * Psi(1,z)."""
    terms=[]
    weights=set()
    for (a,b),Q in coefficients.items():
        for component,p in enumerate(Q):
            for exponent,c in p.items():
                w=chart_weight(component,exponent)
                weights.add(w)
                zpower=5*b+sign*(w[1]+w[2]-2*w[4])
                qpower=a-b+sign*w[4]
                terms.append((component,exponent,zpower,qpower,Fraction(c,3**a)))
    clear_q=max(0,-min(term[3] for term in terms))
    assert clear_q==1
    assert min(term[2] for term in terms)>=0
    totals={}
    coefficient_positions=set()
    degree=0

    def accumulate(component,exponent,zpower,qpower,c):
        nonlocal degree
        assert qpower>=0 and zpower>=0
        for j in range(qpower+1):
            power=zpower+5*j
            key=(component,exponent,power)
            coefficient_positions.add(key)
            degree=max(degree,power)
            value=totals.get(key,Fraction(0))+c*Fraction(comb(qpower,j),3**j)
            if value:totals[key]=value
            else:totals.pop(key,None)

    for component,exponent,zpower,qpower,c in terms:
        accumulate(component,exponent,zpower,qpower+clear_q,c)
    for k,Q in enumerate(curve):
        for component,p in enumerate(Q):
            for exponent,c in p.items():
                accumulate(component,exponent,k,1+clear_q,-c)
    assert not totals,'CG--Heisenberg rational identity failed.'
    return {'diagonal_exponent_sign':sign,
            'full_torus_weight_count':len(weights),
            'clearing_factor_q_power':clear_q,
            'expanded_z_degree':degree,
            'coefficient_positions_verified':len(coefficient_positions),
            'nonzero_coefficients_after_subtraction':len(totals)}


def negative_transpose_curve(lifts,basis,curve,certificate):
    """Use a rational left inverse of the explicit 12-dimensional basis."""
    rows=certificate['rows']
    columns=[P.sparse_column(Q) for Q in basis]
    inverse=H.inverse_matrix([[column.get(row,0) for column in columns] for row in rows])
    transformed_basis=[]
    for terms in lifts:
        Q=C.zero_bivector()
        for i,j,k,l,c in terms:
            Q=P.badd(Q,P.wedge(P.vf(j,i),P.vf(l,k)),-c)
        transformed_basis.append(Q)
    transformed=[]
    coordinates=[]
    for Q in curve:
        column=P.sparse_column(Q)
        x=[sum(inverse[i][j]*column.get(rows[j],0) for j in range(12))
           for i in range(12)]
        original=C.zero_bivector()
        image=C.zero_bivector()
        for c,b,t in zip(x,basis,transformed_basis):
            original=P.badd(original,b,c)
            image=P.badd(image,t,c)
        assert original==Q,'Heisenberg lift reconstruction failed.'
        transformed.append(image)
        coordinates.append([str(c) for c in x])
    return transformed,coordinates


def compute_certificate():
    labels,lifts,basis,hcert=H.invariant_basis()
    minus=H.pure_family(basis,-1)[0]
    plus=H.pure_family(basis,1)[0]
    vectors=C.make_vectors()
    forward=C.make_family(vectors)
    input_lifts={'pi_cg':C.cg_input_lift(),**C.INPUTS}
    reverse_vectors={name:C.from_input(C.negative_transpose(r))
                     for name,r in input_lifts.items()}
    reverse=C.make_family(reverse_vectors)
    forward_identity=rational_identity(forward,minus,1)
    reverse_identity=rational_identity(reverse,plus,-1)
    transposed,coordinates=negative_transpose_curve(lifts,basis,minus,hcert)
    assert transposed==plus,'The negative transpose does not match the plus curve.'
    print('Both CG--Heisenberg torus identities hold coefficientwise over Q[z].')
    print('Negative transpose identifies the pure quintics with unchanged parameters.')
    return {'schema_version':1,
            'q':'1+z^5/3',
            'cg_parameters':['q/3','z^5/q'],
            'minus_diagonal':['1','z','z','1','q/z^2'],
            'plus_diagonal':['1','z^-1','z^-1','1','z^2/q'],
            'heisenberg_parameters':['1','z'],
            'heisenberg_scalar':'q',
            'domain_condition':'z*q != 0',
            'minus_identity':forward_identity,'plus_identity':reverse_identity,
            'heisenberg_basis_labels':labels,
            'minus_curve_coordinates_in_heisenberg_basis':coordinates,
            'negative_transpose_curve_coefficient_matrix':
                [[int(i==j) for j in range(6)] for i in range(6)],
            'generic_product_relation':'u*v=z^5/3',
            'generic_CG_normalizing_torus_relation':'t^5=3*u/(1+u*v)',
            'both_component_identifications_verified':True}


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
        print('Verified both pure CG--Heisenberg component identifications.')
