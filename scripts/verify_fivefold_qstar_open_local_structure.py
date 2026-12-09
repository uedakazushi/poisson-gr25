#!/usr/bin/env python3
"""Double germs and tangential intersection along the new 14-components.

2026-12-10 / v0.51. All 126 Jacobi directions are retained at the two
nonzero equivariant-curve points. Constant Jacobian rank along their actual
lines gives a first-order ribbon; the one quadratic normal relation then
identifies the full completed rings, using the manuscript's argument.
The two explicit polynomial surfaces have ordinary intersection (u^2).
At their common nonconstant orbit a shared infinitesimal direction is not
an H-orbit direction. This certifies generic nonreducedness, and a lower
bound 2 on length, for the intersection of the two reduced components.
The complete intersection ideal or its exact generic length is not claimed.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_open as O
import verify_fivefold_qstar_open_fourteen as F14
import verify_fivefold_qstar_open_components as SP1

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_open_local_structure.json'
P, V, L, F = O.P, O.V, O.L, O.Q

# D_j(u)=u^-2 T(u)^*L_j in the existing common-boundary surfaces.
D_COEFFICIENTS = [
    {0: {115: 1}, 1: {50: 1}, 3: {39: F(1, 2)},
     4: {37: F(-1, 4)}},
    {0: {115: 1}, 1: {50: 1}, 2: {48: F(-1, 2)},
     3: {39: F(-3, 4), 46: F(1, 2)},
     4: {37: F(5, 16)}, 5: {36: F(5, 8)}},
]


def Drow(index, u):
    row = {}
    for degree, values in D_COEFFICIENTS[index].items():
        L.accumulate(row, values, u**degree)
    return row


def surface(index, u, v):
    row = F14.curve(index, u)
    L.accumulate(row, Drow(index, u), v)
    return row


def exact_local_data(index, E, lie):
    row = F14.rational(F14.curve(index, F(1)))
    direction = F14.rational(F14.LINE_DIRECTIONS[index])
    tensor = V.combine(row, E)
    coordinates = L.Span()
    for i, e in enumerate(E):
        coordinates.add(P.sparse_column(e), i)

    def euler(q):
        remainder, answer = coordinates.solve(P.sparse_column(q))
        assert not remainder
        return answer

    derivative_columns = [P.sparse_column(P.linearized(tensor, e)) for e in E]
    derivative, dcert = O.compact_rank(derivative_columns)
    orbit_tensors = [P.lie_derivative(f, tensor) for f in lie] + [tensor]
    orbit_columns = [P.sparse_column(q) for q in orbit_tensors]
    _, hcert = O.compact_rank(orbit_columns)
    assert (126-len(derivative), hcert['rank']) == (15, 13)
    normal_span = L.Span()
    for i, q in enumerate(orbit_tensors):
        normal_span.add(euler(q), i)
    assert normal_span.add(direction, 16)[0]
    normals = [direction]
    for relation in derivative.relations:
        if normal_span.add(relation, 16+len(normals))[0]:
            normals.append(relation)
    assert len(normals) == 2 and len(normal_span) == 15
    nt = [V.combine(r, E) for r in normals]
    obstructions = {}
    for i, j in combinations_with_replacement(range(2), 2):
        remainder, _ = derivative.solve(P.sparse_column(P.linearized(nt[i], nt[j])))
        factor = F(1, 2) if i == j else F(1)
        for key, value in remainder.items():
            obstructions.setdefault(key, {})[i, j] = value*factor
    basis = L.reduced_rows(list(obstructions.values()))
    assert basis == [{(1, 1): F(1)}]
    _, line_cert = O.compact_rank(orbit_columns+[P.sparse_column(nt[0])])
    _, tangent_cert = O.compact_rank(orbit_columns+[P.sparse_column(q) for q in nt])
    _, full_cert = O.compact_rank(orbit_columns+[P.sparse_column(q) for q in nt]+[
        P.sparse_column(E[i]) for i in derivative.selected])
    assert line_cert['rank'] == 14 and tangent_cert['rank'] == 15
    assert full_cert['rank'] == 126

    # The line at parameter one is the already certified dense H-orbit.
    at_one = row.copy()
    L.accumulate(at_one, direction, F(1))
    tensor_one = V.combine(at_one, E)
    _, dcert_one = O.compact_rank([
        P.sparse_column(P.linearized(tensor_one, e)) for e in E])
    assert dcert_one['rank'] == 111

    # This H-torus fixes the base and scales the line by t^2.
    t = S.Symbol('t', nonzero=True)
    g = S.diag(1/t, t, 1/t, t, 1/t)
    rho, scalar = 1/t, t**-2
    for source, expected in [(row, F14.symrow(row)),
                             (direction, {i:t*t*c for i,c in F14.symrow(direction).items()})]:
        transformed = {i:S.cancel(scalar*c) for i,c in
                       O.G.A.pullback(g, F14.symrow(source), rho).items()}
        O.G.A.equal(transformed, expected)
    omega = S.zeros(5)
    omega[0, 3] = omega[1, 4] = 1
    omega[3, 0] = omega[4, 1] = -1
    assert g.T*omega*g == omega and S.cancel(g.det()-rho) == 0
    return {
        'base': O.G.encode(row), 'line_direction': O.G.encode(direction),
        'full126_Jacobi': dcert, 'full_H_orbit': hcert,
        'full_H_plus_line': line_cert, 'full_H_plus_two_normals': tangent_cert,
        'full_orbit_normal_image_decomposition': full_cert,
        'normal_Euler': list(map(O.G.encode, normals)),
        'complete_quadratic_normal_ideal': ['y^2'],
        'line_parameter_one_Jacobi': dcert_one,
        'line_scaling_H_torus': {'matrix': O.G.matrix_encode(g),
                                 'rho': str(rho), 'Poisson_scalar': str(scalar),
                                 'action': 'Gamma_j(1)+v*L_j -> Gamma_j(1)+t^2*v*L_j'},
        'Jacobi_rank_on_entire_complex_line': 111,
        'full_ring_by_constant_rank_ribbon_argument': 'C[[s1,...,s14,y]]/(y^2)',
        'scope': 'the entire line, hence u!=0 in the explicit two-surface; not u=0'}


def boundary_quadratic_model(E, lie, base, common):
    """Retain the entire nine-normal quadratic model for the next step."""
    tensor = V.combine(base, E)
    coordinates, derivative, tangent = L.Span(), L.Span(), L.Span()
    for i, e in enumerate(E):
        coordinates.add(P.sparse_column(e), i)
        derivative.add(P.sparse_column(P.linearized(tensor, e)), i)
    orbit = [P.lie_derivative(f, tensor) for f in lie]+[tensor]
    for i, q in enumerate(orbit):
        remainder, row = coordinates.solve(P.sparse_column(q))
        assert not remainder
        tangent.add(row, i)
    assert len(tangent) == 13 and len(derivative) == 104
    assert tangent.add(common, 16)[0]
    normals = [common]
    for relation in derivative.relations:
        if tangent.add(relation, 16+len(normals))[0]:
            normals.append(relation)
    assert len(normals) == 9 and len(tangent) == 22
    nt = [V.combine(r, E) for r in normals]
    rows = {}
    for i, j in combinations_with_replacement(range(9), 2):
        remainder, _ = derivative.solve(P.sparse_column(P.linearized(nt[i], nt[j])))
        factor = F(1, 2) if i == j else F(1)
        for key, value in remainder.items():
            rows.setdefault(key, {})[i, j] = value*factor
    basis = L.reduced_rows(list(rows.values()))
    x = S.symbols('x0:9')
    quadrics = [S.expand(sum(S.Rational(str(c))*x[i]*x[j]
                            for (i,j),c in row.items())) for row in basis]
    assert len(quadrics) == 15
    gb = S.groebner(quadrics, *x, order='grevlex', domain=S.QQ)
    leading = [tuple(p.LM(order='grevlex').exponents) for p in gb.polys]
    independent_masks = [mask for mask in range(1 << 9)
                         if all(any(e and not (mask & (1 << i))
                                    for i,e in enumerate(m)) for m in leading)]
    dimension = max(mask.bit_count() for mask in independent_masks)
    assert len(gb) == 33 and dimension == 3
    _, full = O.compact_rank([P.sparse_column(q) for q in orbit+nt]+[
        P.sparse_column(E[i]) for i in derivative.selected])
    assert full['rank'] == 126
    return {
        'full_orbit_normal_image_decomposition': full,
        'normal_Euler_basis': list(map(O.G.encode, normals)),
        'normal0_is_shared_surface_tangent': True,
        'complete_quadratic_obstruction_basis': list(map(str, quadrics)),
        'grevlex_Groebner_basis_over_Q': list(map(str, gb)),
        'leading_monomials': [list(m) for m in leading],
        'maximal_independent_variable_sets': [
            [i for i in range(9) if mask & (1 << i)]
            for mask in independent_masks if mask.bit_count() == dimension],
        'quadratic_cone_dimension': dimension,
        'quadratic_cone_alone_local_upper_bound': 16,
        'full_local_dimension_by_Sp1_family_and_H_specialization_to_p_a': 15,
        'full_tangent_cone_or_full_local_ideal_claimed': False}


def sp1_boundary_contraction(E):
    """Recompute the existing Sp1 input and the whole two-parameter limit."""
    # This reruns the source family's full126 regularity and entire-parameter
    # conjugacy to the established first Sp family, not only its metadata.
    existing = SP1.compute()
    assert existing == json.loads(SP1.CERTIFICATE.read_text())
    assert existing['whole_family_saturation_is_existing_Sp1_component_uses_manuscript']
    eps, beta = S.symbols('eps beta', nonzero=True)
    g0 = SP1.first_conjugacy()
    K0 = {116:F(-1),118:F(-5,2),121:F(1,2),85:F(1,2)}
    Kminus = {55:F(1,2),119:F(1),104:F(-1,2),86:F(-1),99:F(2)}
    transformed_V = O.G.A.pullback(g0.inv(), SP1.symrow(SP1.VROW), S.Integer(1))
    expected_V = {115:S.Integer(1)}
    L.accumulate(expected_V, F14.symrow(K0), S.Integer(1))
    L.accumulate(expected_V, F14.symrow(Kminus), S.Integer(1))
    O.G.A.equal(transformed_V, expected_V)

    T = S.diag(1, eps**-2, eps, 1, eps**2)
    source = SP1.actual_family(S.Integer(0), beta*eps**2)
    source = {i:S.sympify(str(c)) if not isinstance(c,S.Basic) else c
              for i,c in source.items()}
    moved0 = O.G.A.pullback(g0.inv(), source, S.Integer(1))
    moved = O.G.A.pullback(T, moved0, eps)
    expected = F14.symrow(O.AFFINE_POINT)
    expected[115] = beta
    L.accumulate(expected, F14.symrow(O.NORMAL[5]), eps**2)
    L.accumulate(expected, F14.symrow(K0), beta*eps**2)
    L.accumulate(expected, F14.symrow(Kminus), beta*eps**4)
    O.G.A.equal(moved, expected)
    assert all(S.cancel(c).is_polynomial(eps,beta) for c in moved.values())
    for row, factor in [(K0, S.Integer(1)), (Kminus, eps**2),
                         (O.NORMAL[5], eps**2), ({115:F(1)},eps**-2)]:
        O.G.A.equal(O.G.A.pullback(T,F14.symrow(row),eps),
                    {i:factor*c for i,c in F14.symrow(row).items()})
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    assert g0.T*omega*g0 == omega and g0.det() == 1
    assert T.T*omega*T == omega and S.cancel(T.det()-eps) == 0

    R = flint.fmpq_mpoly_ctx.get(('eps','beta'))
    e, b = R.gens()
    polynomial_row = {i:R.constant(c) for i,c in O.AFFINE_POINT.items()}
    polynomial_row[115] = b
    L.accumulate(polynomial_row,O.NORMAL[5],e**2)
    L.accumulate(polynomial_row,K0,b*e**2)
    L.accumulate(polynomial_row,Kminus,b*e**4)
    tensor = V.combine(polynomial_row,E)
    assert not any(P.linearized(tensor,tensor))
    at_zero = {i:c(0,1) for i,c in polynomial_row.items() if c(0,1)}
    expected_base = dict(O.AFFINE_POINT)
    expected_base[115] = F(1)
    assert at_zero == expected_base
    return {
        'source_family': 'Psi_Sp(0,beta*eps^2)',
        'source_Sp1_membership_input': 'prop:fivefold-qstar-open-Sp-one',
        'entire_source_Sp1_verifier_reexecuted_and_certificate_matched': True,
        'g0': O.G.matrix_encode(g0), 'contracting_matrix': O.G.matrix_encode(T),
        'contracting_radical_multiplier': str(eps),
        'K0': O.G.encode(K0), 'Kminus': O.G.encode(Kminus),
        'full126_conjugacy_and_weight_identities_checked': True,
        'polynomial_Euler_family': O.G.encode(expected),
        'entire_two_parameter_Jacobi_checked_over_Q': True,
        'limit': 'p_a+beta*E115',
        'whole_common_axis_and_Gamma13_in_existing_Sp1_by_closedness': True,
        'full_Poisson_local_dimension_on_open_common_H_orbit': 15,
        'full_Poisson_nonreduced_and_nonCM_on_open_common_H_orbit_by_manuscript': True,
        'dimension_15_on_entire_Gamma13_claimed': False}


def compute():
    E, _, _, lie = O.G.C.C.chart_model()
    # Purely algebraic ordinary intersection of the two actual surfaces.
    u, v = S.symbols('u v')
    rows = [surface(i, u, v) for i in range(2)]
    for row in rows:
        assert S.expand(row[114]) == u and S.expand(row[115]) == v
    differences = {i:S.expand(rows[0].get(i, 0)-rows[1].get(i, 0))
                   for i in set(rows[0]) | set(rows[1])}
    differences = {i:c for i,c in differences.items() if c}
    assert all(S.rem(c, u*u, u) == 0 for c in differences.values())
    assert differences[92] == -u*u/2
    gb = S.groebner(list(differences.values()), u, v, domain=S.QQ)
    assert list(gb) == [u*u]

    # The common first-order curve leaves the common 13-dimensional orbit.
    base = dict(O.AFFINE_POINT)
    base[115] = F(1)
    tensor = V.combine(base, E)
    common = dict(O.NORMAL[6])
    common[50] = F(1)
    common_tensor = V.combine(common, E)
    assert not any(P.linearized(tensor, common_tensor))
    orbit = [P.sparse_column(P.lie_derivative(f, tensor)) for f in lie]
    orbit.append(P.sparse_column(tensor))
    _, hcert = O.compact_rank(orbit)
    _, augmented = O.compact_rank(orbit+[P.sparse_column(common_tensor)])
    assert hcert['rank'] == 13 and augmented['rank'] == 14
    for row in rows:
        tangent = {i:S.diff(c, u).subs({u:0, v:1}) for i,c in row.items()}
        O.G.A.equal(tangent, F14.symrow(common))

    local_data = [exact_local_data(i, E, lie) for i in range(2)]
    dependencies = [Path(__file__), Path(O.__file__), Path(F14.__file__),
                    Path(SP1.__file__), SP1.CERTIFICATE]
    return {
        'date': '2026-12-10', 'version': '0.51', 'field': 'Q',
        'source_sha256': {str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest()
                          for p in dependencies},
        'punctured_surface_full_double_germs': local_data,
        'surface_intersection': {
            'surfaces': 'Gamma_j(u)+v*D_j(u)',
            'inverse_coordinate_projection': ['Euler114=u', 'Euler115=v'],
            'difference_Euler_coefficients': O.G.encode(differences),
            'Groebner_basis_of_graph_difference_ideal': list(map(str, gb)),
            'ordinary_scheme_intersection': 'Spec C[u,v]/(u^2)',
            'full_component_intersection_ideal_identified': False},
        'common_boundary': {
            'base_Euler': O.G.encode(base), 'shared_tangent_Euler': O.G.encode(common),
            'shared_tangent_in_full_Jacobi_kernel': True,
            'full_H_orbit': hcert, 'H_orbit_plus_shared_tangent': augmented,
            'shared_dual_number_tangent_not_an_orbit_direction': True,
            'reduced_intersection_near_open_orbit_by_manuscript': 'smooth dimension13 H orbit',
            'generic_intersection_length_lower_bound': 2,
            'generic_intersection_nonreduced_by_manuscript': True,
            'exact_generic_length_claimed': False},
        'common_boundary_quadratic_model': boundary_quadratic_model(E, lie, base, common),
        'Sp1_common_boundary_contraction': sp1_boundary_contraction(E),
        'full_p_open_or_qstar_primary_structure_claimed': False,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: entire punctured two-surfaces have full double germs; '
          'ordinary surface intersection is (u^2); common boundary has a '
          'non-orbit dual-number direction and intersection length >=2; '
          'entire Sp1 contraction proves full local dimension15 on its open orbit.')


if __name__ == '__main__':
    main()
