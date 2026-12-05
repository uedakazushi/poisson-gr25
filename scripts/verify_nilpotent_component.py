#!/usr/bin/env python3
"""The 26-dimensional component with a four-dimensional nilpotent stabilizer.

The component is the G-saturation of q + wedge^2 a, where q is the open
orbit point of the pure 20-dimensional component and a is its abelian
nilpotent stabilizer.  The local upper bound at q uses 40 quadratic
obstructions in 18 variables.  A stored exact ideal-membership witness
proves that their initial ideal has dimension at most six.

The witness was discovered with Singular 4.4.1, but verification uses only
Python's standard library: it multiplies out every membership identity
and checks every seven-element subset of the 18-variable set.  No CAS,
network access, probabilistic zero test, or formal-proof assistant is used.

--write-certificate refreshes computed results while preserving the exact
input witness.  It does not claim a full local primary decomposition or
generic nonreducedness of the Poisson scheme.
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from functools import reduce
from itertools import combinations, combinations_with_replacement
from math import gcd,lcm
from pathlib import Path
import json,re

import polyvectors as P
from verify_bd_components import rational_kernel
from verify_components import minor_certificate, PRIME
from verify_pure_twenty import open_orbit_point, exact_rank_certificate

DEFAULT_CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'nilpotent_component.json'
STABILIZER_MATRICES=[{(0,1):1},{(3,1):1,(0,2):-1},
                     {(4,1):1,(3,2):-1},{(4,2):1}]
SAMPLE_PARAMETERS=[1,2,3,4,5,6]


def from_B(relation):
    out=[{} for _ in P.pairs]
    for i,c in relation.items():
        coefficient=Fraction(c)
        assert coefficient.denominator==1
        out=P.badd(out,P.B[int(i)],int(coefficient))
    return out


def from_matrix(a):
    out=[{} for _ in range(6)]
    for ij,c in a.items():out=[P.add(u,v,c) for u,v in zip(out,P.vf(*ij))]
    return out


def matrix_product(a,b):
    out=defaultdict(int)
    for (i,j),c in a.items():
        for (k,l),d in b.items():
            if j==k:out[i,l]+=c*d
    return {ij:c for ij,c in out.items() if c}


def obstruction_projection(columns):
    """Exact quotient by the image of the linearized Jacobi map."""
    piv={}
    for column in columns:
        v={r:Fraction(c) for r,c in column.items()}
        while v:
            r=min(v)
            if r not in piv:
                a=v[r];piv[r]={s:c/a for s,c in v.items()};break
            a=v[r]
            for s,c in piv[r].items():
                v[s]=v.get(s,0)-a*c
                if not v[s]:del v[s]
    def project(column):
        v={r:Fraction(c) for r,c in column.items()}
        for r,row in sorted(piv.items()):
            a=v.get(r,0)
            if not a:continue
            for s,c in row.items():
                v[s]=v.get(s,0)-a*c
                if not v[s]:del v[s]
        return v
    return len(piv),project


def quadratic_obstructions(normals,project):
    rows={}
    for i,j in combinations_with_replacement(range(len(normals)),2):
        col=P.sparse_column(P.linearized(normals[i],normals[j]))
        if i==j:col={r:Fraction(c,2) for r,c in col.items()}
        for r,c in project(col).items():rows.setdefault(r,{})[(i,j)]=c
    echelon={}
    for row,q0 in sorted(rows.items()):
        q=q0.copy()
        while q:
            mon=min(q)
            if mon not in echelon:
                a=q[mon];echelon[mon]={m:c/a for m,c in q.items()};break
            a=q[mon]
            for m,c in echelon[mon].items():
                q[m]=q.get(m,0)-a*c
                if not q[m]:del q[m]
    polys=[]
    for _,q in sorted(echelon.items()):
        den=lcm(*(c.denominator for c in q.values()))
        content=reduce(gcd,(int(c*den) for c in q.values()))
        polys.append({m:int(c*den)//content for m,c in q.items()})
    return polys


def parse_polynomial(text):
    """Parse the restricted rational polynomial syntax in the certificate."""
    out={}
    for term in re.findall(r'[+-]?[^+-]+',text.replace(' ','')):
        coefficient=Fraction(1);mon=[]
        if term[0]=='-':coefficient=-coefficient;term=term[1:]
        elif term[0]=='+':term=term[1:]
        for factor in term.split('*'):
            match=re.fullmatch(r'x(\d+)(?:\^(\d+))?',factor)
            if match:
                variable=int(match.group(1));assert 0<=variable<18
                mon.extend([variable]*int(match.group(2) or 1))
            else:coefficient*=Fraction(factor)
        m=tuple(sorted(mon));out[m]=out.get(m,0)+coefficient
        if not out[m]:del out[m]
    return out


def add_product(out,a,b):
    for m,c in a.items():
        for n,d in b.items():
            mon=tuple(sorted(m+n));out[mon]=out.get(mon,0)+c*d
            if not out[mon]:del out[mon]


def dp_key(mon):
    exponents=[0]*18
    for i in mon:exponents[i]+=1
    return (len(mon),tuple(-a for a in reversed(exponents)))


def verify_dimension_bound(obstructions,witness):
    expected=[{tuple(m):int(c) for m,c in row}
              for row in witness['quadratic_obstruction_generators']]
    assert obstructions==expected
    selected=[parse_polynomial(s) for s in witness['dimension_polynomials']]
    products=[{} for _ in selected]
    for i,j,coefficient in witness['ideal_membership_lifts']:
        add_product(products[j],parse_polynomial(coefficient),obstructions[i])
    assert products==selected, 'An exact ideal-membership identity failed.'
    supports=[frozenset(max(p,key=dp_key)) for p in selected]
    assert [sorted(s) for s in supports]==witness['leading_supports']
    # Every squarefree monomial of degree seven is divisible by a radical
    # leading generator, so the monomial quotient has Krull dimension <=6.
    checks=0
    for ids in combinations(range(18),7):
        subset=set(ids)
        assert any(s<=subset for s in supports)
        checks+=1
    allowed=tuple(witness['independent_six_subset'])
    assert len(set(allowed))==6 and not any(s<=set(allowed) for s in supports)
    return {'obstruction_variables':18,'quadratic_generators':len(obstructions),
            'quadratic_terms':sum(map(len,obstructions)),
            'exact_ideal_membership_identities':len(selected),
            'seven_subset_checks':checks,'initial_monomial_ideal_dimension':6,
            'local_Poisson_dimension_upper_bound_at_q':26}


def compute(witness):
    q=open_orbit_point()
    stabilizer=[from_matrix(a) for a in STABILIZER_MATRICES]
    for a,b in combinations(STABILIZER_MATRICES,2):
        assert not matrix_product(a,b) and not matrix_product(b,a)
    directions=[P.wedge(a,b) for a,b in combinations(stabilizer,2)]
    for z in stabilizer:
        assert not any(P.lie_derivative(z,q))
        assert all(not any(P.lie_derivative(z,n)) for n in directions)
    for a,b in combinations_with_replacement([q]+directions,2):
        assert not any(P.linearized(a,b))
    orbit=[P.lie_derivative(f,q) for f in P.vectors]
    orbit_cert=exact_rank_certificate([P.sparse_column(v) for v in orbit])
    family_cert=exact_rank_certificate([P.sparse_column(v) for v in orbit+directions])
    assert orbit_cert['rank_Q']==20 and family_cert['rank_Q']==26

    # The input normal vectors are independently checked to be a complete
    # complement to the orbit in ker(d Jacobi_q), not assumed from a CAS.
    normals=[from_B(row) for row in witness['normal_B_coefficients']]
    assert len(normals)==18
    assert all(not any(P.linearized(q,n)) for n in normals)
    jacobi_columns=[P.sparse_column(P.linearized(q,b)) for b in P.B]
    rank,project=obstruction_projection(jacobi_columns)
    assert rank==214
    complete_kernel=exact_rank_certificate(
        [P.sparse_column(v) for v in orbit+normals])
    assert complete_kernel['rank_Q']==38
    quadrics=quadratic_obstructions(normals,project)
    bound=verify_dimension_bound(quadrics,witness)
    assert bound['quadratic_generators']==40 and bound['quadratic_terms']==203

    sample=q
    for a,n in zip(SAMPLE_PARAMETERS,directions):sample=P.badd(sample,n,a)
    sample_orbit=exact_rank_certificate(
        [P.sparse_column(P.lie_derivative(f,sample)) for f in P.vectors])
    sample_jacobi=exact_rank_certificate(
        [P.sparse_column(P.linearized(sample,b)) for b in P.B])
    assert sample_orbit['rank_Q']==20 and sample_jacobi['rank_Q']==222
    chart_point=[1,0,0,1,2,3]
    pfaffian=P.evaluate(P.bivector_pfaffian(sample),chart_point)
    assert pfaffian==-48
    return {'date':'2026-12-06','version':'v0.4','prime':PRIME,
            'component_name':'C_nil','component_dimension':26,
            'generic_G_orbit_dimension':20,'generic_Poisson_rank':6,
            'stabilizer_matrices_zero_based':[
                [[i,j,c] for (i,j),c in sorted(a.items())] for a in STABILIZER_MATRICES],
            'compatible_pair_checks':28,'base_orbit':orbit_cert,
            'family_differential':family_cert,
            'complete_kernel_at_q':complete_kernel,
            'local_dimension_bound':bound,
            'sample_parameters':SAMPLE_PARAMETERS,
            'sample_orbit':sample_orbit,'sample_Jacobi':sample_jacobi,
            'sample_Poisson_tangent_dimension':30,
            'rank_six_witness':{'point':chart_point,'pfaffian':pfaffian},
            'full_local_primary_decomposition_computed':False,
            'generic_nonreducedness_claimed':False,
            'global_component_exhaustion_claimed':False}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    stored=json.loads(DEFAULT_CERTIFICATE.read_text())
    witness=stored['dimension_bound_witness']
    result=compute(witness)
    output={'dimension_bound_witness':witness,'computed_results':result}
    encoded=json.dumps(output,ensure_ascii=False,indent=2)+'\n'
    if args.write_certificate:
        DEFAULT_CERTIFICATE.write_text(encoded)
        print('Wrote',DEFAULT_CERTIFICATE)
    else:
        assert json.loads(encoded)==stored, 'Stored computed results differ.'
    print('PASS: C_nil is a 26-dimensional Poisson component; generic orbit 20, rank 6.')
    print('Exact local bound: 18 normal variables, 40 quadrics, 30 membership identities, dimension <=6.')
    print('Specific sample tangent dimension 30; generic nonreducedness is not asserted.')


if __name__=='__main__':
    main()
