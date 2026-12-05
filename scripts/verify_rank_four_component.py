#!/usr/bin/env python3
"""A new 26-dimensional Poisson component of generic rank four.

An explicit six-parameter polynomial family is checked by expanding every
Jacobi coefficient in the six parameters and six chart variables.  Its
full Pfaffian vanishes identically, and a four-by-four minor is nonzero.
The family plus the G action has differential rank 26 at its base point;
a second point has exact Jacobi rank 226 and hence tangent dimension 26.

All computations use only Python's standard library and repository code.
No assertion of global-component exhaustion or generic orbit dimension
is made.  The orbit dimension 22 below is for the specified sample.
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json

import polyvectors as P
from verify_borel_reduction import reflection
from verify_nilpotent_component import from_B
from verify_pure_twenty import open_orbit_point,exact_rank_certificate
from verify_components import PRIME
from verify_heisenberg_families import inverse_matrix

DEFAULT_CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'rank_four_component.json'
PARAMETER_NAMES=['r','u','w','m','n','p']
SAMPLE_PARAMETERS=[1,2,3,4,5,6]
# Coefficients in the 276-column exterior-square input basis of polyvectors.
INPUTS=[
    {2:1}, {43:1,56:4,4:4,42:-2}, {24:1}, {26:1,40:1}, {27:1},
    {34:1}, {35:1,38:-1}, {39:1}, {43:-1,42:-2,41:4}, {45:1},
    {47:1,61:1}, {48:1}, {55:1}, {60:1}, {63:-2,62:4,64:-1},
    {5:1}, {18:1,4:1}, {21:1,19:-4,20:2}, {12:1}, {16:1,13:-1}, {17:1},
]


def scale(poly,c):
    return {m:a*c for m,a in poly.items() if a*c}


def product(*polys):
    out={P.Z:1}
    for p in polys:out=P.mul(out,p)
    return out


def parameter_coefficients():
    r,u,w,m,n,p=[P.variable(i) for i in range(6)]
    one={P.Z:1}
    d=P.add(P.add(product(r,w),u),one,-1)
    e=P.add(d,u)
    z=P.add(product(n,r),m,-1)
    nr=product(n,r)
    # These are -2*d times the rational coefficients in the manuscript.
    coeff=[
        scale(product(d,nr,P.add(scale(u,5),one)),-1),
        product(d,nr),
        P.add(scale(product(d,nr,nr),2),scale(product(nr,u,z),5)),
        scale(product(z,z),-2),
        scale(product(r,z,e),2),
        scale(product(w,z),2),
        scale(product(n,z),-2),
        scale(product(p,z),2),
        P.add(scale(product(d,nr),-1),scale(product(u,z),-2)),
        scale(product(d,n,r,r,u),-5),
        scale(product(d,r,z),2),
        scale(product(d,r,r,e),-2),
        scale(product(d,r,w),-2),
        scale(product(d,p,r),-2),
        scale(product(d,r,u),2),
        scale(product(d,r,e),-2),
        scale(product(d,m),-2),
        scale(product(d,u),-2),
        scale(product(d,w),-2),
        scale(product(d,n),-2),
        scale(product(d,p),-2),
    ]
    return scale(d,-2),coeff


def joint_family(q,basis,base_coefficient,coefficients):
    """Variables are (r,u,w,m,n,p,x0,...,x5), in that order."""
    out=[{} for _ in P.pairs]
    for coefficient,bivector in zip([base_coefficient]+coefficients,[q]+basis):
        for i,polynomial in enumerate(bivector):
            for a,c in coefficient.items():
                for b,e in polynomial.items():
                    mon=a+b;out[i][mon]=out[i].get(mon,0)+c*e
                    if not out[i][mon]:del out[i][mon]
    return out


def joint_jacobi(q):
    # Parameters are constant for the Schouten bracket; differentiate only
    # in positions 6,...,11 of each twelve-variable monomial.
    result=[]
    for i,j,k in P.triples:
        polynomial={}
        for a,b,c in ((i,j,k),(j,k,i),(k,i,j)):
            for ell in range(6):
                polynomial=P.add(polynomial,P.mul(P.entry(q,a,ell),
                                                  P.diff(P.entry(q,b,c),6+ell)))
        result.append(polynomial)
    return result


def joint_pfaffian(matrix):
    """Pfaffian over twelve variables, with a twelve-variable unit.

    The core's chart-only Pfaffian has a six-variable constant monomial;
    it must not be used for this parameter-dependent identity.
    """
    size=len(matrix)
    if size==0:return {(0,)*12:1}
    if size==2:return matrix[0][1].copy()
    out={}
    for j in range(1,size):
        indices=[i for i in range(size) if i not in (0,j)]
        smaller=[[matrix[a][b] for b in indices] for a in indices]
        out=P.add(out,P.mul(matrix[0][j],joint_pfaffian(smaller)),(-1)**(j+1))
    return out


def specialize(q,basis,base_coefficient,coefficients,parameters):
    value=P.badd(q,q,P.evaluate(base_coefficient,parameters)-1)
    for coefficient,bivector in zip(coefficients,basis):
        value=P.badd(value,bivector,P.evaluate(coefficient,parameters))
    return value


def branch_symmetry_certificate():
    """Exact Q(kappa), kappa^3=2 action on two six-dimensional normal spaces."""
    source=json.loads((DEFAULT_CERTIFICATE.parent/'nilpotent_component.json').read_text())
    lifts=source['dimension_bound_witness']['normal_B_coefficients']
    normals=[from_B(row) for row in lifts];q=open_orbit_point()
    orbit=[P.lie_derivative(v,q) for v in P.vectors]
    columns=[P.sparse_column(v) for v in orbit+normals]
    rank,indices,rows=P.rank_columns(columns,keep_certificate=True)
    assert rank==38 and indices[-18:]==list(range(24,42))
    selected=[columns[i] for i in indices]
    inverse=inverse_matrix([[c.get(row,0) for c in selected] for row in rows])
    permutation=[4,2,1,3,0]
    diagonal_powers=[0,3,1,2,4]
    assert all(diagonal_powers[i]+diagonal_powers[permutation[i]]==4
               for i in range(5))  # g^2=kappa^4 I=2*kappa I.

    def gl_terms(k):
        i,j=P.labels[k]
        return [(i,j,1),(4,4,-1)] if i==j else [(i,j,1)]

    def expand_input(relation):
        out=[]
        for key,c in relation.items():
            i,j=P.gpairs[int(key)]
            for a,b,d in gl_terms(i):
                for e,f,h in gl_terms(j):out.append((a,b,e,f,Fraction(c)*d*h))
        return out

    def action(terms):
        parts=[[{} for _ in P.pairs] for _ in range(3)]
        for i,j,k,l,c in terms:
            i,j,k,l=[permutation[z] for z in (i,j,k,l)]
            exponent=diagonal_powers[i]-diagonal_powers[j]+diagonal_powers[k]-diagonal_powers[l]
            quotient,remainder=divmod(exponent,3)
            parts[remainder]=P.badd(parts[remainder],
                P.wedge(P.vf(i,j),P.vf(k,l)),c*Fraction(2)**quotient)
        return parts

    q_lift=[(0,0,0,1,1),(0,2,0,3,1),(4,1,4,3,2),(4,2,4,4,-2)]
    transformed=action(q_lift)
    assert transformed[0]==q and not any(transformed[1]) and not any(transformed[2])
    # Each tuple means [N_source] -> coefficient*kappa^power*[N_target].
    table=[(0,1,-1,2),(4,6,-1,1),(5,11,2,0),
           (12,17,-2,1),(13,16,1,2),(14,14,-1,0)]
    for source_index,target,coefficient,power in table:
        for exponent,v in enumerate(action(expand_input(lifts[source_index]))):
            column=P.sparse_column(v)
            coordinates=[sum(a*column.get(r,0) for a,r in zip(row,rows)) for row in inverse]
            check={}
            for a,c in zip(coordinates,selected):check=P.add(check,c,a)
            assert check==column  # Verify every polynomial coefficient, not just pivot rows.
            expected=[0]*18
            if exponent==power:expected[target]=coefficient
            assert coordinates[-18:]==expected
    return {'field':'Q(kappa), kappa^3=2','g_fixes_q':True,
            'g_squared_is_scalar_2_kappa':True,
            'first_normal_indices':[0,4,5,12,13,14],
            'second_normal_indices':[1,6,11,14,16,17],
            'action_source_target_coefficient_kappa_power':table}


def compute():
    q=open_orbit_point();basis=[from_B(r) for r in INPUTS]
    base_coefficient,coefficients=parameter_coefficients()
    joint=joint_family(q,basis,base_coefficient,coefficients)
    assert sum(map(len,joint))==1176
    assert not any(joint_jacobi(joint)), 'A parameter-dependent Jacobi coefficient is nonzero.'
    matrix=[[P.entry(joint,i,j) for j in range(6)] for i in range(6)]
    assert not joint_pfaffian(matrix), 'The family Pfaffian is not identically zero.'

    zero=[0]*6
    base=specialize(q,basis,base_coefficient,coefficients,zero)
    assert not any(P.badd(base,q,-2))
    derivatives=[]
    for i in range(6):
        derivative=scale_bivector(q,P.evaluate(P.diff(base_coefficient,i),zero))
        for c,b in zip(coefficients,basis):
            derivative=P.badd(derivative,b,P.evaluate(P.diff(c,i),zero))
        derivatives.append(derivative)
    orbit=[P.lie_derivative(f,base) for f in P.vectors]
    family=exact_rank_certificate([P.sparse_column(v) for v in orbit+derivatives])
    assert family['rank_Q']==26

    sample=specialize(q,basis,base_coefficient,coefficients,SAMPLE_PARAMETERS)
    assert not any(P.linearized(sample,sample))
    jacobi=exact_rank_certificate([P.sparse_column(P.linearized(sample,b)) for b in P.B])
    assert jacobi['rank_Q']==226
    sample_orbit=exact_rank_certificate(
        [P.sparse_column(P.lie_derivative(f,sample)) for f in P.vectors])
    assert sample_orbit['rank_Q']==22
    assert any(P.badd(sample,reflection(sample)))
    assert any(P.badd(sample,reflection(sample),-1))
    chart_point=[1,0,0,1,2,3]
    witness=None
    for indices in combinations(range(6),4):
        mat=[[P.evaluate(P.entry(sample,i,j),chart_point) for j in indices]
             for i in indices]
        pf=P.pfaffian(mat)
        if pf:
            witness={'chart_point':chart_point,'indices_zero_based':indices,'pfaffian':pf}
            break
    assert witness is not None
    return {'date':'2026-12-06','version':'v0.4','prime':PRIME,
            'component_name':'C_4','component_dimension':26,'generic_Poisson_rank':4,
            'parameter_names':PARAMETER_NAMES,'family_basis_B_coefficients':INPUTS,
            'joint_polynomial_variable_count':12,'joint_chart_terms':sum(map(len,joint)),
            'all_parameter_Jacobi_coefficients_zero':True,
            'full_family_Pfaffian_identically_zero':True,
            'base_point_is_twice_q':True,'base_family_differential':family,
            'sample_parameters':SAMPLE_PARAMETERS,'sample_Jacobi':jacobi,
            'sample_Poisson_tangent_dimension':26,'sample_orbit':sample_orbit,
            'sample_is_mixed':True,'rank_four_witness':witness,
            'two_local_six_dimensional_directions':branch_symmetry_certificate(),
            'generic_G_orbit_dimension_claimed':False,
            'global_component_exhaustion_claimed':False}


def scale_bivector(q,c):
    return [{m:a*c for m,a in p.items() if a*c} for p in q]


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    result=compute();encoded=json.dumps(result,ensure_ascii=False,indent=2)+'\n'
    if args.write_certificate:
        DEFAULT_CERTIFICATE.write_text(encoded);print('Wrote',DEFAULT_CERTIFICATE)
    else:
        assert json.loads(encoded)==json.loads(DEFAULT_CERTIFICATE.read_text())
    print('PASS: C_4 is a 26-dimensional Poisson component of generic rank four.')
    print('All twelve-variable Jacobi and Pfaffian identities vanish exactly.')
    print('Family differential rank 26; sample Jacobi rank 226 and orbit rank 22.')


if __name__=='__main__':
    main()
