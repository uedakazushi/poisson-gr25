#!/usr/bin/env python3
"""Two further full eight-dimensional components on the quintic fourfold.

Exact rational arithmetic checks polynomial Poisson families, all 56 Jacobi
directions, all eight automorphism directions, the additional scalar direction,
and the normalizer action used for the generic isomorphism classification.
No finite-order deformation calculation is used to assert componenthood.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import json

import polyvectors as P
import verify_intrinsic_fourfold as F
import verify_mixed_pj_seventh_local as L

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'fourfold_open_orbits.json'
BASE = {44: Q(1), 54: Q(3)}
QUADRATIC = {14: Q(-5), 15: Q(1), 31: Q(2), 38: Q(1)}
QUARTIC_LINEAR = {14: Q(7,4), 15: Q(1), 23: Q(-3,4),
                  31: Q(-1,4), 38: Q(1)}
QUARTIC_TERM = {1: Q(-27,16)}


def degree(bivector):
    return max((sum(m) for p in bivector for m in p), default=-1)


def reflection(q, fields):
    return F.exp_action(fields[4],
           F.exp_action(fields[5], F.exp_action(fields[4], q), -1))


def family_jacobi(coefficients):
    """All coefficients of the full self-Schouten bracket, not a jet."""
    result = [[{} for _ in P.triples] for _ in range(2*len(coefficients)-1)]
    for i, a in enumerate(coefficients):
        for j, b in enumerate(coefficients):
            result[i+j] = P.badd(result[i+j], P.linearized(a,b))
    assert not any(p for coefficient in result for p in coefficient)
    return [sum(map(len, coefficient)) for coefficient in result]


def rational_models(basis, span, fields, q, r2, r4, e4):
    p = [P.badd(F.zero(),P.lie_derivative(fields[5],r2),Q(1,2)),
         r2,P.lie_derivative(fields[4],r2)]
    m = [P.badd(F.zero(),P.wedge(fields[5],fields[6]),Q(-3,8)),
         r4,P.badd(F.zero(),P.wedge(fields[4],fields[6]),Q(3,14))]
    assert L.rank([P.sparse_column(b) for b in [q]+p]) == 4
    assert L.rank([P.sparse_column(b) for b in [q]+m+[e4]]) == 5
    assert all(degree(b)==2 for b in p+m)
    assert not F.coefficient_equations([q]+p)
    equations = L.reduced_rows(F.coefficient_equations([q]+m+[e4]))
    expected = {(0,4):7,(1,3):-4,(2,2):-7}
    assert len(equations)==1 and L.rank(equations+[expected])==1
    assert L.rank([P.sparse_column(P.lie_derivative(v,r2)) for v in fields[:4]])==4
    assert L.rank([P.sparse_column(P.lie_derivative(v,e4)) for v in fields[:4]])==4
    b2=P.badd(q,r2);b4=P.badd(P.badd(q,r4),e4)
    tangent2=[q]+p+[P.lie_derivative(v,b2) for v in fields[:4]]
    tangent4=[P.badd(q,e4,-1),m[0],P.badd(m[1],e4,2),m[2]]
    tangent4 += [P.lie_derivative(v,b4) for v in fields[:4]]
    assert L.rank([P.sparse_column(b) for b in tangent2])==8
    assert L.rank([P.sparse_column(b) for b in tangent4])==8
    return {
        'P_basis_Euler_coordinates':[F.encode(span.solve(P.sparse_column(b))[1]) for b in p],
        'M_basis_Euler_coordinates':[F.encode(span.solve(P.sparse_column(b))[1]) for b in m],
        'quadratic_component_model':'closure of Ga4 translates of a0*q_A+a*P0+b*P1+c*P2',
        'quartic_component_model':'closure of Ga4 translates of a0*q_A+a*M0+b*M1+c*M2+e*E4',
        'quartic_parameter_quadric':'7*a0*e-4*a*c-7*b^2',
        'parameter_plus_translation_differential_ranks':[8,8],
        'leading_derivative_translation_recovery_ranks':[4,4],
        'both_components_rational':True,
        'quartic_reduced_component_open_e_nonzero':'A4 x A3 x Gm',
        'quartic_open_is_not_asserted_smooth_in_full_Poisson_scheme':True,
    }


def compute():
    basis, span, fields = F.model()
    q = F.linear_combination(basis, BASE)
    r2 = F.linear_combination(basis, QUADRATIC)
    r4 = F.linear_combination(basis, QUARTIC_LINEAR)
    e4 = F.linear_combination(basis, QUARTIC_TERM)
    assert [degree(b) for b in (q,r2,r4,e4)] == [0,2,2,4]
    assert P.badd(F.zero(),P.wedge(fields[4],fields[5]),Q(3,4)) == r4
    # Central weights and the Weyl reflection control all scalar equivalences.
    for b, weight, sign in [(q,-10,1),(r2,0,-1),(r4,0,-1),(e4,10,1)]:
        assert P.lie_derivative(fields[7],b) == P.badd(F.zero(),b,weight)
        assert not any(P.lie_derivative(fields[6],b))
        assert reflection(b,fields) == P.badd(F.zero(),b,sign)
    data = []
    for name, coefficients in [('quadratic',[q,r2]),('quartic',[q,r4,e4])]:
        jacobi = family_jacobi(coefficients)
        beta = F.linear_combination(coefficients,{i:1 for i in range(len(coefficients))})
        jacobian = L.Span()
        for i,b in enumerate(basis):
            jacobian.add(P.sparse_column(P.linearized(beta,b)),i)
        orbit = L.Span()
        for i,v in enumerate(fields):
            orbit.add(P.sparse_column(P.lie_derivative(v,beta)),i)
        assert len(jacobian) == 48 and len(orbit) == 7
        assert [L.primitive(r) for r in orbit.relations] == [{6:1}]
        orbit.add(P.sparse_column(beta),8)
        assert len(orbit) == 8
        remainder,row = span.solve(P.sparse_column(beta))
        assert not remainder
        constant = [p.get(P.Z,0) for p in beta]
        def value(i,j): return constant[P.pairs.index((i,j))]
        pf = value(0,1)*value(2,3)-value(0,2)*value(1,3)+value(0,3)*value(1,2)
        assert pf == -3
        data.append({
            'name':name,
            'Euler_coordinates':F.encode(row),
            'polynomial_degree':degree(beta),
            'full_family_Jacobi_coefficient_term_counts':jacobi,
            'full_Jacobi_rank':len(jacobian),
            'full_Poisson_tangent_dimension':56-len(jacobian),
            'Jacobi_selected_columns':jacobian.selected,
            'automorphism_orbit_dimension':7,
            'automorphism_stabilizer_Lie_basis':[[[6,'1']]],
            'automorphism_plus_scalar_orbit_dimension':len(orbit),
            'automorphism_plus_scalar_selected_columns':orbit.selected,
            'Pfaffian_at_chart_origin':str(pf),
            'generic_Poisson_rank':4,
            'full_component_dimension':8,
            'generic_scalar_equivalence':['1','-1'],
        })
    return {
        'date':'2026-12-06','version':'0.15','field':'Q',
        'base_point_Euler_coordinates':F.encode(BASE),
        'quadratic_family_linear_term':F.encode(QUADRATIC),
        'quartic_family_linear_term':F.encode(QUARTIC_LINEAR),
        'quartic_family_quadratic_term':F.encode(QUARTIC_TERM),
        'Weyl_signs_q_R2_R4_E4':[1,-1,-1,1],
        'central_weights_q_R2_R4_E4':[-10,0,0,10],
        'rational_parameterizations':rational_models(basis,span,fields,q,r2,r4,e4),
        'components':data,
        'separation_from_four_torus_components':'G orbit 7 versus at most 6',
        'separation_from_Gaussian_component':'generic Poisson rank 4 versus 2',
        'separation_of_the_two_components':'G preserves chart polynomial degree; 2 versus 4',
        'certified_total_fourfold_component_dimensions':[16,8,8,8,8,8,8],
        'exhaustiveness_not_proved':True,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: two distinct full 8-dimensional components; generic G-orbits 7; scalar equivalence +/-1.')


if __name__ == '__main__':
    main()
