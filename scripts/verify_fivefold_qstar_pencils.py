#!/usr/bin/env python3
"""Four qstar pencils, a new full dimension-17 component, and its Omega8 cut.

Version 0.48, 2026-12-09.  Reconstruct all 126 Euler tensors and all fifteen
infinitesimal automorphisms.  Actual mutually commuting normal directions
span the entire tangent spaces together with H.  This certifies regular full
local rings by the dimension argument in the manuscript, not by finite jets.

The first, second and fourth pencils are identified with E-zero-first, M at
z=-1 and L by explicit full Euler pullbacks.  The third pencil generates a
new dimension-17 component: its actual two-plane satisfies the intrinsic
vertical Pfaffian condition, which separates it from both old dimension-17
components.  An exact rank-eight orbit-evaluation minor proves its entire
ordinary constant intersection is Omega8, using the grading lemma.

Only compact rank witnesses and explicit group identities are stored.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_e_zero_local as EZ
import verify_fivefold_qstar_positive as POS

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/fivefold_qstar_pencils.json'
P, V, L, Q = G.P, G.V, G.L, G.Q
CHART_PAIRS = [(i, j) for i in range(5) for j in range(i+1, 5)]
SLOPES = [(2, 0), (2, -4), (6, 0), (0, -2)]
QSTAR = {103: Q(-1), 125: Q(1)}
B0 = {26: Q(2), 52: Q(1)}
B2 = {19: Q(1), 26: Q(-4), 45: Q(-1), 62: Q(-1),
      77: Q(-2), 93: Q(1)}
B3 = {26: Q(-2), 77: Q(-1), 82: Q(-1), 95: Q(1)}
NORMALS = [
    [{15: Q(4), 29: Q(-1, 2), 88: Q(1)}],
    [{29: Q(1)}],
    [{29: Q(1)}, {15: Q(8), 88: Q(1)}],
    [],
]


def pencil(a, b, tau=Q(1)):
    row = dict(QSTAR)
    for scalar, vector in [(a*tau, B0), (tau, B2), (b*tau, B3)]:
        L.accumulate(row, vector, scalar)
    return {i: c for i, c in row.items() if c}


def sympy_row(row):
    return {i: S.Rational(str(c)) for i, c in row.items() if c}


def compact_rank(columns):
    span, witness = G.rank_witness(columns)
    record = {key: witness[key] for key in
              ['rank', 'selected_columns', 'selected_rows', 'nonzero_minor']}
    record['selected_rows'] = [
        str(k[0])+':'+','.join(map(str, k[1])) if isinstance(k, list) else k
        for k in record['selected_rows']]
    return span, record


def pfaffian(tensor, i, j, k, ell):
    return P.add(P.add(P.mul(P.entry(tensor, i, j), P.entry(tensor, k, ell)),
                       P.mul(P.entry(tensor, i, k), P.entry(tensor, j, ell)), -1),
                 P.mul(P.entry(tensor, i, ell), P.entry(tensor, j, k)))


def evaluate(tensor, point):
    result = {}
    for n, (i, j) in enumerate(CHART_PAIRS):
        value = P.evaluate(P.entry(tensor, i, j), point)
        if value:
            result[n] = value
    return result


def omega():
    matrix = S.zeros(5)
    matrix[0, 3] = matrix[1, 4] = 1
    matrix[3, 0] = matrix[4, 1] = -1
    return matrix


def centralizer(p, rho):
    matrix = S.zeros(5)
    matrix[:2, :2] = p
    matrix[3:5, 3:5] = p.inv().T
    matrix[2, 2] = rho
    return matrix


def all_pencils(E, lie):
    records = []
    expected = [16, 16, 17, 15]
    context = flint.fmpq_mpoly_ctx.get(('tau',))
    tau = context.gen(0)
    for which, (a, b) in enumerate(SLOPES):
        full_pencil = V.combine(pencil(a, b, tau), E)
        assert not any(P.linearized(full_pencil, full_pencil))
        row = pencil(a, b)
        tensor = V.combine(row, E)
        derivative, dc = compact_rank([
            P.sparse_column(P.linearized(tensor, e)) for e in E])
        orbit_tensors = [P.lie_derivative(field, tensor) for field in lie]
        orbit = list(map(P.sparse_column, orbit_tensors))
        gs, gc = compact_rank(orbit)
        hs, hc = compact_rank(orbit + [P.sparse_column(tensor)])
        normals = [V.combine(r, E) for r in NORMALS[which]]
        family, fc = compact_rank(orbit + [P.sparse_column(tensor)] +
                                  list(map(P.sparse_column, normals)))
        assert (126-len(derivative), len(gs), len(hs), len(family)) == (
            expected[which], 14, 15, expected[which])
        assert gs.relations == [{12: Q(-1), 13: Q(1)}]
        for v in normals:
            assert not any(P.linearized(tensor, v))
        for j, v in enumerate(normals):
            for w in normals[j:]:
                assert not any(P.linearized(v, w))
        rank_four = flint.fmpq_mat([
            [P.evaluate(P.entry(tensor, i, j), [0]*6) for j in [0, 2, 3, 4]]
            for i in [0, 2, 3, 4]]).det()
        assert rank_four == 1
        records.append({
            'slope_s_t_u': [a, 1, b], 'Euler_at_tau_one': G.encode(row),
            'all_parameter_intrinsic_Jacobi_zero': True,
            'full_tangent_dimension': expected[which],
            'full_Jacobi_rank': dc, 'G_orbit_rank': gc, 'H_orbit_rank': hc,
            'commuting_normal_Euler_directions': list(map(G.encode, NORMALS[which])),
            'all_normal_normal_and_base_normal_brackets_zero': True,
            'H_plus_actual_family_rank': fc,
            'G_stabilizer_Lie_generator': G.matrix_encode(S.diag(-1, 1, 0, 1, -1)),
            'chart_origin_rank_four_indices': [0, 2, 3, 4],
            'chart_origin_rank_four_minor': '1',
            'entire_completed_local_ring': 'C[[%d]]' % expected[which],
            'regularity_uses_actual_family_dimension_and_full_tangent_bound': True,
        })
    t = S.Symbol('t', nonzero=True)
    dilation = S.diag(t, t, t, 1/t, 1/t)
    assert dilation.T*omega()*dilation == omega() and dilation.det() == t
    for a, b in SLOPES:
        image = G.A.pullback(dilation, sympy_row(pencil(a, b)), t)
        G.A.equal({i: t**4*c for i, c in image.items()}, pencil(a, b, t**4))
    return records, {
        'group_matrix': G.matrix_encode(dilation), 'Poisson_scalar': 't^4',
        'identity': 't^4 g(t)^* q_i(1) = q_i(t^4)',
        'all_126_coefficients_checked_for_all_four_pencils': True,
        'all_nonzero_tau_lie_in_one_H_orbit_per_pencil': True,
    }


def known_component_conjugacies():
    swap_first = S.Matrix([[0, 0, 0, -1, 0], [0, 1, 0, 0, 0],
                           [0, 0, 1, 0, 0], [1, 0, 0, 0, 0], [0, 0, 0, 0, 1]])
    e_change = S.Matrix([[18, 0, 0, -1, 0], [0, 1, 0, 0, 24],
                         [-6, 0, 1, 0, 8], [1, 0, 0, 0, 0], [0, 0, 0, 0, 1]])
    rho_e = S.sqrt(2)*3**S.Rational(1, 4)/4
    g_e = swap_first*centralizer(S.diag(24*S.sqrt(3), 1), rho_e)*e_change.inv()
    target_e = EZ.positive_family(0, 1, 0)

    eta = 2**S.Rational(1, 4)
    m_change = S.eye(5)
    m_change[1, 1] = m_change[4, 4] = 0
    m_change[4, 1], m_change[1, 4] = 1, -1
    p_m = S.Matrix([[-2*eta**2, -2*eta**2], [1, -1]])
    g_m = swap_first*centralizer(p_m, eta/4)*m_change.inv()
    source_m = json.loads((ROOT/'certificates/fivefold_one_moduli.json').read_text())
    target_m = {int(i): S.sympify(c).subs({'s': S.Rational(1, 4), 'k': -8})
                for i, c in source_m['normal_family_N'].items()}

    g_l = swap_first*S.diag(-2*S.sqrt(2), 1, S.Rational(1, 4),
                            -1/(2*S.sqrt(2)), 1)
    target_l = {19: S.sqrt(2)/2, 32: S.Integer(32), 45: S.sqrt(2)/2,
                52: -S.sqrt(2), 62: -S.sqrt(2)/2, 66: 4*S.sqrt(2),
                77: S.sqrt(2), 93: -S.sqrt(2)/2}
    source_l = json.loads((ROOT/'certificates/fivefold_one_stabilizers.json').read_text())
    G.A.equal(target_l, {i: S.sympify(c) for i, c in source_l[
        'representatives']['flat']['canonical_Euler_coordinates']})

    result = []
    for which, name, matrix, rho, scalar, target, source_label in [
        (0, 'C^{E,1}_{16}', g_e, rho_e, S.Integer(1), target_e,
         'thm:fivefold-E-zero-two-components; positive_family(0,1,0)'),
        (1, 'C^{1,M}_{16}', g_m, eta/4, S.Integer(-4), target_m,
         'thm:fivefold-one-three-new-components; P_{-1}=N(1/4,-8)'),
        (3, 'C^{1,L}_{15}', g_l, S.Rational(1, 4), S.sqrt(2), target_l,
         'thm:fivefold-one-three-new-components; flat canonical representative'),
    ]:
        assert matrix.T*omega()*matrix == omega()
        assert S.simplify(matrix.det()-rho) == 0 and rho != 0
        image = G.A.pullback(matrix, sympy_row(pencil(*SLOPES[which])), rho)
        G.A.equal(image, {i: scalar*c for i, c in target.items()})
        result.append({'pencil_number': which+1, 'component': name,
                       'source_definition': source_label,
                       'omega_preserving_group_matrix': G.matrix_encode(matrix),
                       'determinant_character_rho': str(rho),
                       'Poisson_multiplier_on_target': str(scalar),
                       'known_target_Euler': G.encode(target),
                       'all_126_Euler_pullback_coefficients_verified': True})
    return result


def new_component(E, lie):
    context = flint.fmpq_mpoly_ctx.get(('u', 'v'))
    u, v = context.gens()
    row = {i: context.constant(c) for i, c in pencil(6, 0).items()}
    row[29], row[15], row[88] = u, 8*v, v
    tensor = V.combine(row, E)
    assert not any(P.linearized(tensor, tensor))
    for indices in [(0, 1, 2, 3), (0, 1, 2, 4)]:
        assert not pfaffian(tensor, *indices)

    q000 = V.combine({125: Q(1), 105: Q(1), 106: Q(1)}, E)
    assert [pfaffian(q000, *ii) for ii in [(0, 1, 2, 3), (0, 1, 2, 4)]] == [
        {P.Z: Q(-1)}, {P.Z: Q(-1)}]
    base = V.combine(pencil(6, 0), E)
    point = [1, 2, 3, 4, 5, 0]
    columns = [evaluate(P.lie_derivative(field, base), point) for field in lie]
    span, witness = compact_rank(columns)
    assert len(span) == 8
    assert witness['selected_columns'] == list(range(8))
    assert witness['selected_rows'] == [0, 1, 2, 3, 4, 5, 6, 9]
    assert witness['nonzero_minor'] == '-12914786304'
    matrix = [[str(columns[j].get(i, Q(0))) for j in range(8)]
              for i in witness['selected_rows']]
    return {
        'component_name': 'C^{q}_{17}',
        'actual_plane': 'q_3(1)+u*E29+v*(8*E15+E88)',
        'all_parameter_full_Jacobi_zero': True,
        'entire_parameter_and_chart_vertical_Pfaffians_zero': ['abcd', 'abce'],
        'full_G_invariance_reference': 'eq:fivefold-E-zero-vertical-closed-condition',
        'component_dimension': 17, 'generically_reduced': True,
        'general_Poisson_rank': 4, 'contains_qstar': True,
        'Q000_Euler': [[105, '1'], [106, '1'], [125, '1']],
        'Q000_vertical_Pfaffians': ['-1', '-1'],
        'old_two_dimension_17_components_contain_Q000_reference':
            'thm:fivefold-constant-common-core',
        'separation_from_old_dimension_17_components':
            'entire new component satisfies the full-G-invariant vertical condition; old components contain Q000',
        'separation_from_other_known_components':
            'other rank-four components have dimension at most 16; Gaussian21 has generic rank two',
        'constant_evaluation_map': 'g -> (g^* q_3(1))(1,2,3,4,5)',
        'constant_evaluation_upper_triangle_order': [list(p) for p in CHART_PAIRS],
        'constant_evaluation_rank': witness,
        'constant_evaluation_selected_matrix': matrix,
        'constant_evaluation_limit_reference': 'lem:fivefold-constant-evaluation-dominance',
        'ordinary_constant_intersection': 'Omega8',
        'Omega8_defining_equations': ['A*H-B*F+C*D', 'A*I-B*G+C*E'],
        'ordinary_scheme_equality_uses': [
            'lem:fivefold-E-zero-Omega-prime', 'lem:fivefold-constant-intersection-grading'],
        'does_not_contain_Q000_or_entire_W0': True,
        'full_stabilizer_groups_and_moduli_not_classified': True,
    }


def compute():
    E, weights, base, derivative, n1, n2 = POS.local_basis()
    _, _, _, lie = G.C.C.chart_model()
    assert n2[0] == B0 and n2[2] == B2 and n2[3] == B3
    assert base[0] == V.combine(QSTAR, E)
    pencils, grading = all_pencils(E, lie)
    identifications = known_component_conjugacies()
    new = new_component(E, lie)
    return {
        'version': '0.48', 'date': '2026-12-09',
        'field': 'Q and explicit real radical extensions for the three group matrices',
        'all_Euler_directions': 126, 'all_G_Lie_directions': 15,
        'rank_selected_row_encoding': 'component:comma-separated monomial exponents; integer evaluation rows unchanged',
        'pencils': pencils, 'nonzero_pencil_orbit_grading': grading,
        'known_component_full_Euler_conjugacies': identifications,
        'new_seventeen_component': new,
        'certified_global_component_lower_bound': 36,
        'known_dimension_distribution': {'21': 1, '17': 3, '16': 7, '15': 25},
        'known_rank_four_components_through_qstar': 35,
        'global_exhaustiveness_not_asserted': True,
        'formal_proof_assistant_used': False,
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
    print('PASS: all four pencils smooth; E16/M16/L15 conjugacies; new17 with ordinary Omega8 cut; lower bound36.')


if __name__ == '__main__':
    main()
