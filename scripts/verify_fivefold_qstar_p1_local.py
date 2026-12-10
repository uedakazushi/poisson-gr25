#!/usr/bin/env python3
"""P1 is outside the new b*rho torus component; two integration obstacles.

2026-12-10 / v0.54. An evaluated Pfaffian cubic is nonzero at P1,
whereas the entire new torus component has all its constant evaluations on
that sextic. This separates P1 from that component without finite-jet or
stabilizer-type inference. The full tangent space also contains no actual
Poisson line transverse to the H orbit, and the original Ga2-fixed tangent
has no transverse direction. Neither obstacle determines the full local ring.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_boundary_p1 as T
import verify_fivefold_brho_constants as C

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_p1_local.json'
P,V,L,F,B = T.P,T.V,T.L,T.F,T.B


def compute():
    source = json.loads(T.CERTIFICATE.read_text())['P1_unresolved_germ']
    row = {i:F(c) for i,c in source['point']}
    E,_,_,lie = B.O.G.C.C.chart_model()
    q,derivative,coordinates,tangent,normals,report = B.linear_data(row,E,lie)
    assert report['T_G_H_dimensions'] == [16,13,14]
    assert len(normals) == 2
    chart = S.symbols('a b c d e')
    matrix = T.GEO.chart_matrix(q,chart)
    evaluation_point = [0,0,1,0,0]
    value = matrix.subs(dict(zip(chart,evaluation_point)))
    expected = S.Matrix([[0,-1,-2,0,0],[1,0,-3,1,-3],[2,3,0,0,4],
                         [0,-1,0,0,2],[0,3,-4,-2,0]])
    assert value == expected
    pfaffians = C.pfaffians(value)
    assert list(pfaffians) == [-10,4,-2,10,2]
    assert C.cubic(pfaffians) == -320
    assert value.rank() == 4

    # The same necessary test does not decide whether bstar lies in this component.
    bstar = dict(B.O.AFFINE_POINT)
    bstar[115] = F(1)
    bmatrix = T.GEO.chart_matrix(V.combine(bstar,E),chart)
    bpfaffians = C.pfaffians(bmatrix)
    assert S.expand(C.cubic(bpfaffians)) == 0
    assert bpfaffians[0] == bpfaffians[3] == 0

    # Joint fixed vectors of the two actual stabilizer generators.
    kernel = [{i:F(c) for i,c in r} for r in report['G_Lie_kernel']]
    assert kernel == [{0:F(1,2),5:F(1)}, {0:F(-1,2),3:F(1),9:F(-1),10:F(1)}]
    matrices = [B.F14.matrix_from_lie(r) for r in kernel]
    assert all(a*b == S.zeros(5) for a in matrices for b in matrices)
    fields = [V.combine(r,lie) for r in kernel]
    fixed = L.Span()
    for i,e in enumerate(E):
        column = {}
        for k,f in enumerate(fields):
            for ij,c in P.sparse_column(P.lie_derivative(f,e)).items():
                column[k,ij] = c
        fixed.add(column,i)
    assert len(fixed.relations) == 27
    fixed_derivative = L.Span()
    for i,r in enumerate(fixed.relations):
        fixed_derivative.add(P.sparse_column(P.linearized(q,V.combine(r,E))),i)
    for relation in fixed_derivative.relations:
        fixed_tangent = {}
        for i,c in relation.items():
            L.accumulate(fixed_tangent,fixed.relations[i],c)
        remainder,coefficients = tangent.solve(fixed_tangent)
        assert not remainder
        assert not any(c for i,c in coefficients.items() if i >= 16)

    # Every non-orbit tangent of a genuine affine Poisson line can be scaled
    # to A0 - 3 A1/7, by the complete quadratic normal obstruction ideal.
    orbit = L.Span()
    orbit_rows = []
    for field in lie:
        remainder,r = coordinates.solve(P.sparse_column(P.lie_derivative(field,q)))
        assert not remainder
        if orbit.add(r,len(orbit_rows))[0]:
            orbit_rows.append(r)
    if orbit.add(row,len(orbit_rows))[0]:
        orbit_rows.append(row)
    assert len(orbit_rows) == 14
    direction = dict(normals[0])
    L.accumulate(direction,normals[1],F(-3,7))
    names = tuple('x'+str(i) for i in range(14))
    context = flint.fmpq_mpoly_ctx.get(names)
    polynomial_row = {i:context.constant(c) for i,c in direction.items()}
    for x,r in zip(context.gens(),orbit_rows):
        for i,c in r.items():
            polynomial_row[i] = polynomial_row.get(i,context.constant(0)) + x*c
    linear_tangent = V.combine(polynomial_row,E)
    assert not any(P.linearized(q,linear_tangent))
    jacobi = P.linearized(linear_tangent,linear_tangent)
    raw_coefficients = P.sparse_column(jacobi)
    coefficient_span = L.Span()
    for key,coefficient in sorted(raw_coefficients.items(),key=lambda item:(len(item[1].to_dict()),item[0])):
        coefficient_span.add(dict(coefficient.to_dict()),key)
    remainder,constant_functional = coefficient_span.solve({(0,)*14:F(1)})
    assert not remainder
    assert sum((c*raw_coefficients[key] for key,c in constant_functional.items()),
               context.constant(0)) == context.constant(1)
    coefficient_basis = L.reduced_rows([dict(c.to_dict()) for c in raw_coefficients.values() if c])
    variables = S.symbols('x0:14')
    equations = [S.expand(sum(S.Rational(str(c))*S.prod(x**n for x,n in zip(variables,m))
                             for m,c in equation.items())) for equation in coefficient_basis]
    assert len(equations) == 67 and equations[0] == 1

    sources = [Path(__file__), T.CERTIFICATE,
               ROOT/'scripts/verify_fivefold_qstar_boundary_groups.py',
               ROOT/'scripts/verify_fivefold_brho_constants.py']
    return {'date':'2026-12-10','version':'v0.54','field':'Q',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
        'point_Euler':B.O.G.encode(row),'full_T_G_H_dimensions':[16,13,14],
        'torus_component_exclusion':{
            'component':'C15_brho','evaluation_point':evaluation_point,
            'evaluated_matrix':T.GEO.encode_matrix(value),
            'signed_pfaffians':list(map(str,pfaffians)),
            'cubic':'p0*p4^2-p1*p3*p4+p2*p3^2','cubic_value':-320,
            'constant_contraction_argument_uses':'full evaluation contraction and the exact brho constant intersection',
            'P1_not_on_brho_component':True},
        'bstar_same_necessary_test':{
            'point_Euler':B.O.G.encode(bstar),'all_chart_Pfaffians':list(map(str,bpfaffians)),
            'all_chart_cubic_identically_zero':True,'bstar_membership_decided':False},
        'fixed_stabilizer_obstacle':{
            'G_Lie_kernel':report['G_Lie_kernel'],
            'all_matrix_pairwise_products_zero':True,'fixed_Euler_dimension':27,
            'fixed_Jacobi_tangent_dimension':len(fixed_derivative.relations),
            'image_of_fixed_tangent_in_full_normal_space_is_zero':True},
        'affine_line_obstacle':{
            'normal_direction':'A0-3*A1/7','all_H_orbit_directions_allowed':14,
            'orbit_Euler_basis':list(map(B.O.G.encode,orbit_rows)),
            'direction_Euler':B.O.G.encode(direction),
            'complete_Jacobi_coefficient_equations':list(map(str,equations)),
            'constant_row_in_Jacobi_coefficient_linear_span':True,
            'explicit_constant_functional':[[[key[0],list(key[1])],str(c)]
                                            for key,c in sorted(constant_functional.items())],
            'exact_identity':'sum(functional[key]*Jacobi_coefficient[key])=1',
            'actual_affine_Poisson_line_transverse_to_H_orbit_exists':False},
        'component_restrictions_by_manuscript':{
            'local_dimension_bounds':[14,15],
            'lower_bound_uses':'dimension 14 of the connected H orbit',
            'upper_bound_uses':'the full two-normal initial ideal contains (3x+7y)*(x,y)',
            'P1_not_on_additive_component':True,
            'additive_exclusion_uses':'thm:fivefold-qstar-negative-local and upper semicontinuity of full tangent dimension: 18>16',
            'P1_not_on_either_known14_component':True,
            'known14_exclusion_uses':'a hypothetical dense open H0 orbit has tangent dimension 16, contradicting generic tangent dimension 15 in thm:fivefold-qstar-two-fourteen-components',
            'no_component_of_dimension_at_least16_passes':True,
            'possible_remaining_component_dimensions':[14,15],
            'known_candidates_are_other15_components':True,
            'proof_in_manuscript_not_additional_computation':True},
        'actual_nonlinear_transverse_curve_constructed':False,
        'full_completed_local_ring_determined':False,
        'all_global_components_through_P1_determined':False}


def main():
    parser = ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print('PASS: P1 is outside C15_brho (Pfaffian cubic -320); no transverse affine Poisson line; full P1 germ remains open')


if __name__ == '__main__':
    main()
