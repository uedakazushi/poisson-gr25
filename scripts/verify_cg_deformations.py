#!/usr/bin/env python3
"""An exact polynomial smoothing of the Cremmer--Gervais Poisson structure.

The default mode verifies all identities and minors and compares the result
with certificates/cg_deformations.json.  --write-certificate regenerates it.
Only the Python standard library and the existing local verification modules
are used.  This proves two distinct 26-dimensional components through the forward
and reverse CG points; it does not assert a classification of all Poisson
structures on Gr(2,5).
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json

import polyvectors as P
import verify_bd_components as D
from verify_components import minor_certificate, PRIME

# Indices are in the 276-column exterior-square basis documented by polyvectors.
INPUTS={
    'a_minus':{123:1,53:1,2:1,28:1,72:-1,67:-1},
    'a_plus':{250:1,210:1,177:-1,164:1,215:1,232:-1},
    'u_zero':{129:-2,3:1,13:3,271:1,272:-1,274:1,29:-2,34:-3,
              171:1,54:1,188:1,86:1,91:1,108:-2,124:-1},
    'v_zero':{134:-1,18:1,59:-1,118:1},
    'd_minus':{23:1},
    'e_plus':{164:1,232:-1,177:-1,215:1,255:3},
    'f_plus':{210:1},
}
WEIGHTS={'pi_cg':0,'a_minus':-5,'a_plus':5,'u_zero':0,'v_zero':0,
         'd_minus':-5,'e_plus':5,'f_plus':5}

# Pi(u,v), of total degree five.  Equivalently, with q=1+uv:
# q^2*pi + 30*u*q*A + 10*v*B + 10*q*(q-1)*U + 30*(q-1)*V
# + 90*u*(q-1)*D + 10*v*(q-1)*E + 10*v*(q^2-1)*F.
FORMULA={
    (0,0):{'pi_cg':1},
    (1,0):{'a_minus':30},
    (0,1):{'a_plus':10},
    (1,1):{'pi_cg':2,'u_zero':10,'v_zero':30},
    (2,1):{'a_minus':30,'d_minus':90},
    (1,2):{'e_plus':10,'f_plus':20},
    (2,2):{'pi_cg':1,'u_zero':10},
    (2,3):{'f_plus':10},
}
DEFAULT_CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'cg_deformations.json'


def zero_bivector():
    return [{} for _ in P.pairs]


def from_input(relation):
    Q=zero_bivector()
    for i,c in relation.items():Q=P.badd(Q,P.B[i],c)
    return Q


def add_input_term(relation,a,b,c):
    i=P.labels.index(a);j=P.labels.index(b)
    if i>j:i,j,c=j,i,-c
    k=P.gpairs.index((i,j))
    relation[k]=relation.get(k,0)+c
    if not relation[k]:del relation[k]


def cg_input_lift():
    relation={}
    for i,j in combinations(range(5),2):
        add_input_term(relation,(i,j),(j,i),5)
    for i,j,k,l,c in D.bd_bivector({0:1,1:2,2:3})[1]:
        add_input_term(relation,(i,j),(k,l),5*c)
    for c,(i,j) in zip([-3,-1,1,-3,-1,-3],combinations(range(4),2)):
        add_input_term(relation,(i,i),(j,j),c)
    return relation


def negative_transpose(relation):
    out={}
    for k,c in relation.items():
        i,j=P.gpairs[k]
        a=P.labels[i];b=P.labels[j]
        add_input_term(out,(a[1],a[0]),(b[1],b[0]),-c)
    return out


def cauchy_swap(Q):
    # The intrinsic column interchange in the Cauchy decomposition of wedge^2 T.
    return [P.entry(Q,2*(i//2)+(j%2),2*(j//2)+(i%2)) for i,j in P.pairs]


def purity_check(vectors,eigenvalue):
    for Q in vectors.values():
        assert all(not P.add(a,b,-eigenvalue) for a,b in zip(cauchy_swap(Q),Q))


def make_vectors():
    vectors={'pi_cg':D.family({0:1,1:2,2:3})[0][0]}
    for name,relation in INPUTS.items():
        Q=zero_bivector()
        for i,c in relation.items():Q=P.badd(Q,P.B[i],c)
        vectors[name]=Q
    return vectors


def make_family(vectors):
    coefficients={}
    for monomial,combination in FORMULA.items():
        Q=zero_bivector()
        for name,c in combination.items():Q=P.badd(Q,vectors[name],c)
        coefficients[monomial]=Q
    return coefficients


def evaluate_family(coefficients,u,v):
    out=zero_bivector()
    for (a,b),Q in coefficients.items():out=P.badd(out,Q,u**a*v**b)
    return out


def family_jacobi(coefficients):
    """Exact coefficientwise Jacobi verification in both parameters."""
    totals={}
    for a,b in combinations_with_replacement(coefficients,2):
        monomial=(a[0]+b[0],a[1]+b[1])
        scale=Fraction(1,2) if a==b else 1
        bracket=P.linearized(coefficients[a],coefficients[b])
        current=totals.setdefault(monomial,[{} for _ in P.triples])
        totals[monomial]=[P.add(q,r,scale) for q,r in zip(current,bracket)]
    assert all(not any(Q) for Q in totals.values()), 'Polynomial family Jacobi identity failed.'
    return sorted(totals)


def weight_checks(vectors,coefficients,weight_sign=1):
    # H=diag(-2,-1,0,1,2).  The infinitesimal chart convention is anti-Lie.
    H=[{} for _ in range(6)]
    for c,F in zip([-2,-1,0,1],P.vectors[20:]):
        H=[P.add(a,b,c) for a,b in zip(H,F)]
    for name,Q in vectors.items():
        derivative=P.lie_derivative(H,Q)
        assert all(not P.add(a,b,weight_sign*WEIGHTS[name]) for a,b in zip(derivative,Q))
    for (a,b),Q in coefficients.items():
        derivative=P.lie_derivative(H,Q)
        assert all(not P.add(x,y,weight_sign*5*(b-a)) for x,y in zip(derivative,Q))
    return True


def kernel_weight_table(pi,J):
    rank,relations=D.rational_kernel(J)
    assert rank==226
    basis=[P.sparse_column(Q) for Q in P.B]
    gweights=[i-j if i!=j else 0 for i,j in P.labels]
    bweights=[gweights[i]+gweights[j] for i,j in P.gpairs]
    grouped=defaultdict(list)
    for relation in relations:
        image=D.combine_columns(basis,relation)
        if not image:continue
        weights={bweights[i] for i in relation}
        assert len(weights)==1
        grouped[next(iter(weights))].append(image)
    table=[]
    for w in sorted(grouped):
        kr=P.rank_columns(grouped[w],p=PRIME)
        orbit=[P.sparse_column(P.lie_derivative(F,pi))
               for i,F in enumerate(P.vectors) if gweights[i]==w]
        orb=P.rank_columns(orbit,p=PRIME)
        table.append({'weight':w,'kernel_dimension':kr,'orbit_dimension':orb,
                      'normal_dimension':kr-orb})
    assert sum(r['kernel_dimension'] for r in table)==26
    assert sum(r['orbit_dimension'] for r in table)==23
    assert [(r['weight'],r['normal_dimension']) for r in table if r['normal_dimension']]==[(-5,1),(0,1),(5,1)]
    return table


def human_input_terms():
    def label(index):
        i,j=P.labels[index]
        return f'H{i+1}' if i==j else f'E{i+1}{j+1}'
    out={}
    for name,relation in INPUTS.items():
        out[name]=[[c,label(P.gpairs[i][0]),label(P.gpairs[i][1])]
                   for i,c in sorted(relation.items())]
    return out


def compute():
    vectors=make_vectors();coefficients=make_family(vectors)
    pi=vectors['pi_cg'];A=vectors['a_minus'];B=vectors['a_plus']
    for Q in [A,B]:
        assert not any(P.linearized(pi,Q))
        assert not any(P.linearized(Q,Q))
    mixed=P.linearized(A,B)
    assert any(mixed)
    # d_pi(U+3V) = -30[A,B]: the first mixed obstruction vanishes.
    lift=P.badd(vectors['u_zero'],vectors['v_zero'],3)
    assert all(not P.add(a,b,30) for a,b in zip(P.linearized(pi,lift),mixed))
    weight_checks(vectors,coefficients)
    purity_check(vectors,-1)
    jacobi_monomials=family_jacobi(coefficients)
    assert evaluate_family(coefficients,0,0)==pi
    print('Polynomial two-parameter family: every Jacobi coefficient is zero.',flush=True)

    J=[P.sparse_column(P.linearized(pi,Q)) for Q in P.B]
    jacobi=minor_certificate(J)
    assert jacobi['rank_mod_prime']==226
    orbit=[P.lie_derivative(F,pi) for F in P.vectors]
    orbit_cert=minor_certificate([P.sparse_column(Q) for Q in orbit])
    assert orbit_cert['rank_mod_prime']==23
    tangent=[P.sparse_column(Q) for Q in orbit+[pi,coefficients[1,0],coefficients[0,1]]]
    tangent_cert=minor_certificate(tangent)
    assert tangent_cert['rank_mod_prime']==26
    table=kernel_weight_table(pi,J)
    print('At pi_CG: tangent dimension 26, orbit dimension 23, normal weights -5,0,5.',flush=True)

    generic=evaluate_family(coefficients,1,0)
    generic_orbit=minor_certificate([P.sparse_column(P.lie_derivative(F,generic)) for F in P.vectors])
    assert generic_orbit['rank_mod_prime']==24
    rank_witness=D.numeric_rank_witness(pi)
    assert rank_witness['rank_lower_bound']==6
    print('The resulting component has dimension 26 and generic orbit dimension 24.',flush=True)

    lifts={'pi_cg':cg_input_lift(),**INPUTS}
    assert from_input(lifts['pi_cg'])==pi
    reverse_lifts={name:negative_transpose(r) for name,r in lifts.items()}
    reverse_vectors={name:from_input(r) for name,r in reverse_lifts.items()}
    reverse_pi=D.family({1:0,2:1,3:2})[0][0]
    assert reverse_vectors['pi_cg']==reverse_pi
    reverse_coefficients=make_family(reverse_vectors)
    reverse_monomials=family_jacobi(reverse_coefficients)
    weight_checks(reverse_vectors,reverse_coefficients,weight_sign=-1)
    purity_check(reverse_vectors,1)
    reverse_J=[P.sparse_column(P.linearized(reverse_pi,Q)) for Q in P.B]
    reverse_jacobi=minor_certificate(reverse_J)
    reverse_orbit=[P.lie_derivative(F,reverse_pi) for F in P.vectors]
    reverse_orbit_cert=minor_certificate([P.sparse_column(Q) for Q in reverse_orbit])
    reverse_tangent=minor_certificate([P.sparse_column(Q) for Q in reverse_orbit+
                                      [reverse_pi,reverse_coefficients[1,0],reverse_coefficients[0,1]]])
    assert reverse_jacobi['rank_mod_prime']==226
    assert reverse_orbit_cert['rank_mod_prime']==23
    assert reverse_tangent['rank_mod_prime']==26
    reverse_generic=evaluate_family(reverse_coefficients,1,0)
    reverse_generic_orbit=minor_certificate([P.sparse_column(P.lie_derivative(F,reverse_generic)) for F in P.vectors])
    assert reverse_generic_orbit['rank_mod_prime']==24
    reverse_rank=D.numeric_rank_witness(reverse_pi)
    assert reverse_rank['rank_lower_bound']==6
    print('Negative transpose: reverse CG base point, polynomial Jacobi, and a distinct pure component verified.',flush=True)
    reverse={
        'input_lifts':{name:[[i,c] for i,c in sorted(r.items())] for name,r in reverse_lifts.items()},
        'tau_one_based':[[2,1],[3,2],[4,3]],'cauchy_eigenvalue':1,
        'irreducible_highest_weight':[0,1,0,2],
        'verified_jacobi_parameter_monomials':reverse_monomials,
        'base_jacobi':reverse_jacobi,'base_orbit':reverse_orbit_cert,
        'component_tangent':reverse_tangent,
        'generic_orbit':{'parameters':[1,0],'minor':reverse_generic_orbit},
        'rank_six_witness':reverse_rank,'component_dimension':26}

    return {'schema_version':1,'prime':PRIME,'diagonal_generator':[-2,-1,0,1,2],
            'cauchy_eigenvalue':-1,'irreducible_highest_weight':[2,0,1,0],
            'reverse':reverse,
            'auxiliary_input_relations':{n:[[i,c] for i,c in sorted(r.items())] for n,r in INPUTS.items()},
            'auxiliary_terms':human_input_terms(),'weights':WEIGHTS,
            'family_coefficients':[[list(mon),terms] for mon,terms in FORMULA.items()],
            'verified_jacobi_parameter_monomials':jacobi_monomials,
            'mixed_bracket_nonzero_coefficient_count':sum(map(len,mixed)),
            'second_order_lift':{'u_zero':'1/30','v_zero':'1/10'},
            'base_jacobi':jacobi,'base_orbit':orbit_cert,
            'component_tangent':tangent_cert,'kernel_weight_table':table,
            'generic_orbit':{'parameters':[1,0],'minor':generic_orbit},
            'rank_six_witness':rank_witness,'component_dimension':26,
            'normal_weights':[-5,0,5]}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--certificate',type=Path,default=DEFAULT_CERTIFICATE)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    actual=json.loads(json.dumps(compute()))
    if args.write_certificate:
        args.certificate.parent.mkdir(parents=True,exist_ok=True)
        args.certificate.write_text(json.dumps(actual,ensure_ascii=False,separators=(',',':'))+'\n')
        print('CG deformation certificate generated:',args.certificate)
    else:
        expected=json.loads(args.certificate.read_text())
        assert actual==expected, 'Stored CG deformation certificate differs from the recomputed one.'
        print('Stored CG deformation certificate matched exactly:',args.certificate)


if __name__=='__main__':
    main()
