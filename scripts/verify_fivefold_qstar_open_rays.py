#!/usr/bin/env python3
"""Exact torus-ray cuts at p_a and a third, generically reduced 14-component.

2026-12-10 / v0.59. All six nonzero weight rays have bounded full Euler
elimination, giving ten actual curves. The antidiagonal curve has full
Jacobi tangent and G/H orbit dimensions 14/14/14. Its full stabilizers,
rank-four witness, contractions and evaluation dominance are certified.
The manuscript's torus-curve argument covers singular formal branches;
neither the ray cuts nor the new component assert exhaustion at p_a.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_open as O
import verify_fivefold_qstar_open_local as K
import verify_fivefold_qstar_open_fourteen as F14

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_open_rays.json'
P, V, L, F, A = O.P, O.V, O.L, O.Q, O.G.A
NORMAL_WEIGHTS = [(0, 2), (4, 4), (-1, 1), (2, 2), (-1, 1),
                  (-2, 0), (1, 1), (2, 0), (0, 0), (-3, -1)]
RAYS = [('vertical', (0, 1), [0]), ('diagonal', (1, 1), [1, 3, 6]),
        ('antidiagonal', (-1, 1), [2, 4]),
        ('negative_horizontal', (-1, 0), [5]),
        ('positive_horizontal', (1, 0), [7]),
        ('negative_slant', (-3, -1), [9])]
CURVE_COEFFICIENTS = {
    0: O.AFFINE_POINT,
    1: {34: -1, 54: 1, 64: 2, 79: 4, 84: 1, 97: -2, 102: -4},
    2: {20: -3, 33: -3, 60: 3, 63: 9, 65: -3, 78: 6, 96: -9},
    3: {59: 18},
}
CURVES = [
    ('vertical', 'vertical', {'n0': 1}, [15, 13, 14]),
    ('P0', 'diagonal', {'n1': '-1/4', 'n3': 0, 'n6': 1}, [15, 13, 13]),
    ('P_half', 'diagonal', {'n1': '-3/16', 'n3': '1/2', 'n6': 1}, [15, 13, 13]),
    ('P1', 'diagonal', {'n1': -1, 'n3': 1, 'n6': 1}, [16, 13, 13]),
    ('Q', 'diagonal', {'n1': -1, 'n3': 1, 'n6': 0}, [15, 13, 13]),
    ('L', 'diagonal', {'n1': 1, 'n3': 0, 'n6': 0}, [17, 13, 13]),
    ('antidiagonal', 'antidiagonal', {'n2': 1, 'n4': -4}, [14, 14, 14]),
    ('negative_horizontal', 'negative_horizontal', {'n5': 1}, [15, 13, 13]),
    ('bstar_axis', 'positive_horizontal', {'n7': 1}, [22, 13, 13]),
    ('negative_slant', 'negative_slant', {'n9': 1}, [18, 13, 13]),
]


def symrow(row):
    return {i: S.Rational(str(c)) for i, c in row.items() if c}


def omega_matrix():
    result = S.zeros(5)
    result[0, 3] = result[1, 4] = 1
    result[3, 0] = result[4, 1] = -1
    return result


def curve(t):
    result = {}
    for degree, row in CURVE_COEFFICIENTS.items():
        L.accumulate(result, row, t**degree)
    return result


def exact_ray_cuts(E):
    base = V.combine(O.AFFINE_POINT, E)
    zero_normal = V.combine(O.NORMAL[8], E)
    assert not any(P.linearized(base, zero_normal))
    assert not any(P.linearized(zero_normal, zero_normal))
    derivative, derivative_certificate = O.compact_rank(
        [P.sparse_column(P.linearized(base, e)) for e in E])
    assert len(derivative) == 104
    matrix_weights = [[0, 2, -1, 0, -2], [1, 1, 0, -1, -1]]
    euler_weights = [tuple(2+sum(m[i]+m[j] for k in four
                                for i, j in [A.C.SECTION_PAIRS[k]])
                           for m in matrix_weights) for four in A.C.FOURS]
    assert all({euler_weights[i] for i in normal} == {weight}
               for normal, weight in zip(O.NORMAL, NORMAL_WEIGHTS))
    reports, models = {}, {}
    for name, ray, indices in RAYS:
        def degree(weight):
            k = S.Rational(weight[0], ray[0]) if ray[0] else S.Rational(weight[1], ray[1])
            return int(k) if k >= 0 and k.is_integer and tuple(k*x for x in ray) == weight else None
        euler_degrees = {i: degree(w) for i, w in enumerate(euler_weights)}
        maximum = max(d for d in euler_degrees.values() if d is not None)
        weights = [degree(NORMAL_WEIGHTS[i]) for i in indices]
        bound = maximum//min(weights)
        names = tuple('n'+str(i) for i in indices)
        context = flint.fmpq_mpoly_ctx.get(names)
        variables = context.gens()
        symbols = S.symbols(' '.join(names), seq=True)
        first = {}
        for x, i in zip(variables, indices):
            L.accumulate(first, O.NORMAL[i], x)
        rows, tensors = {1: first}, {1: V.combine(first, E)}
        for d in range(2, bound+1):
            raw = {}
            for a in range(1, d//2+1):
                b = d-a
                L.accumulate(raw, P.sparse_column(P.linearized(tensors[a], tensors[b])),
                             F(1, 2) if a == b else F(1))
            _, lift = K.image_projection(raw, derivative)
            rows[d] = {i: -c for i, c in lift.items()}
            tensors[d] = V.combine(rows[d], E)
        whole = {i: context.constant(c) for i, c in O.AFFINE_POINT.items()}
        for row in rows.values():
            L.accumulate(whole, row, 1)
        for i, polynomial in whole.items():
            assert euler_degrees[i] is not None
            assert all(sum(a*b for a, b in zip(m, weights)) == euler_degrees[i]
                       for m in polynomial.to_dict())
        tensor = V.combine(whole, E)
        raw = P.sparse_column(P.linearized(tensor, tensor))
        remainder, lift = K.image_projection(raw, derivative)
        assert not lift and remainder == raw
        independent = L.reduced_rows([p.to_dict() for p in raw.values()])
        polynomials = [sum(S.Rational(str(c))*S.prod(x**e for x, e in zip(symbols, m))
                           for m, c in r.items()) for r in independent]
        basis = S.groebner(polynomials, *symbols, order='grevlex', domain=S.QQ)
        if name == 'antidiagonal':
            x, y = symbols
            assert list(basis) == [x*y*y+y**3/4, x*x+x*y/4]
        elif name == 'diagonal':
            b, c, a = symbols
            expected = [4*b*b*c/3+7*b*c**3/3+c**5,
                        2*b*c*c*a/3+b*c*a**3/3+c**4*a,
                        -2*b*c*c+b*c*a*a-2*c**4+c**3*a*a,
                        -4*b*c*a-5*c**3*a+c*c*a**3,
                        -8*b*c-8*c**3-c*c*a*a+c*a**4,
                        4*b*a+7*c*c*a-4*c*a**3+a**5]
            assert list(basis) == expected
            parameterizations = [{c: 0, b: -a**4/4},
                                 {c: a*a/2, b: -3*a**4/16},
                                 {c: a*a, b: -a**4},
                                 {a: 0, b: -c*c}, {a: 0, c: 0}]
            assert all(S.expand(f.subs(p, simultaneous=True)) == 0
                       for p in parameterizations for f in basis)
            substitution = {b: (-7*c*c+4*c*a*a-a**4)/4}
            assert S.factor(basis[3].subs(substitution)) == a*c*(c-a*a)*(2*c-a*a)
            assert S.expand(basis[4].subs(a, 0)+8*c*(b+c*c)) == 0
        else:
            assert not list(basis)
        symbolic_whole = {i: S.sympify(str(p).replace('^', '**')) for i, p in whole.items()}
        normal_pivots = [62, 71, 84, 92, 102, 104, 114, 115, 118, 120]
        assert all(symbolic_whole[normal_pivots[i]] == x for i, x in zip(indices, symbols))
        models[name] = symbolic_whole
        reports[name] = {
            'primitive_ray': list(ray), 'normal_indices': indices,
            'normal_weights_along_ray': weights,
            'maximum_Euler_ray_weight': maximum, 'ordinary_degree_bound': bound,
            'whole_Euler_polynomials': [[i, str(p)] for i, p in sorted(symbolic_whole.items())],
            'full_image_equations_identically_zero': True,
            'whole_residual_Groebner_basis_grevlex': list(map(str, basis)),
            'exactness_uses_finite_weight_bound_not_jet_stability': True,
        }
    # All ten curves are smooth at the base, with a displayed normal coordinate inverse.
    return reports, models, {'base_full126_Jacobi_rank': derivative_certificate,
                            'whole_zero_weight_slice': 'C[[n8]], exact Poisson line p_a+n8*N8',
                            'normal_torus_weights': [list(w) for w in NORMAL_WEIGHTS],
                            'all126_Euler_weights': [list(w) for w in euler_weights]}


def point_report(row, E, lie):
    tensor = V.combine(row, E)
    assert not any(P.linearized(tensor, tensor))
    derivative, jc = O.compact_rank([P.sparse_column(P.linearized(tensor, e)) for e in E])
    orbit_tensors = [P.lie_derivative(f, tensor) for f in lie]
    gspan, gc = O.compact_rank([P.sparse_column(t) for t in orbit_tensors])
    hspan, hc = O.compact_rank([P.sparse_column(t) for t in orbit_tensors+[tensor]])
    return tensor, orbit_tensors, {
        'representative_Euler': O.G.encode(row),
        'T_G_H_dimensions': [126-len(derivative), len(gspan), len(hspan)],
        'full126_Jacobi_rank': jc, 'full15_G_orbit_rank': gc, 'full16_H_orbit_rank': hc,
        'full_G_Lie_kernel': list(map(O.G.encode, gspan.relations)),
    }


def full_new_group(row):
    N = F14.matrix_from_lie({3: F(1, 3), 4: F(3), 11: F(1)})
    assert [(N**i).rank() for i in range(1, 5)] == [3, 2, 1, 0]
    z = S.Symbol('z')
    U = S.eye(5)+z*N+z*z*N*N/2+z**3*N**3/6
    omega = omega_matrix()
    assert U.T*omega*U == omega
    A.equal(A.pullback(U, row, S.Integer(1)), row)
    a, b, rho = S.symbols('a b rho', nonzero=True)
    v, lam = S.symbols('v lambda')
    D = S.diag(a, a**3, 1/a, 1/a, a**-3)
    assert D*N*D.inv() == a*a*N
    A.equal({i: a*a*c for i, c in A.pullback(D, row, 1/a).items()}, row)
    # Full centralizer of the maximal H torus, with an omega-fixed representative.
    centralizer = S.diag(a, b, rho, 1/a, 1/b)
    centralizer[2, 3] = v
    assert centralizer.T*omega*centralizer == omega
    moved = A.pullback(centralizer, row, rho)
    residual = {i: S.factor(lam*moved.get(i, 0)-row.get(i, 0)) for i in set(moved)|set(row)}
    assert residual[117] == 6*lam*rho*v
    assert S.cancel(residual[85].subs(v, 0)-(lam-a*a)/(a*a)) == 0
    assert S.cancel(residual[20].subs({v: 0, lam: a*a})-3*(b-a**3)/b) == 0
    assert S.cancel(residual[84].subs({v: 0, lam: a*a})-(a*rho-1)) == 0
    assert all(S.cancel(f.subs({v: 0, lam: a*a, b: a**3, rho: 1/a}, simultaneous=True)) == 0
               for f in residual.values())
    return {
        'nilpotent_generator': O.G.matrix_encode(N),
        'nilpotent_power_ranks': [3, 2, 1, 0],
        'full_unipotent': O.G.matrix_encode(U),
        'torus_omega_fixed': O.G.matrix_encode(D), 'torus_H_multiplier': 'a^2',
        'projectively_faithful_parameter': 's=a^2',
        'projective_torus_weights': [1, 2, 0, 0, -1],
        'conjugation_in_faithful_parameter': 'N maps to s*N',
        'full_centralizer': O.G.matrix_encode(centralizer),
        'full_Euler_centralizer_residual': A.encode(residual),
        'forced_equations': ['v=0', 'lambda=a^2', 'b=a^3', 'rho=a^(-1)'],
        'full_G_stabilizer': 'Ga', 'full_H_stabilizer': 'Ga semidirect Gm, weight one',
        'both_stabilizers_connected': True,
        'all_nonzero_scalar_multiples_G_isomorphic': True,
        'exhaustion_uses_maximal_torus_conjugacy_and_no_weight_inversion': True,
    }


def new_component_geometry(row, tensor, orbit_tensors, E):
    t = S.Symbol('t', nonzero=True)
    symbolic_curve = {i: S.expand(c) for i, c in curve(t).items()}
    polynomial_context = flint.fmpq_mpoly_ctx.get(('t',))
    tt = polynomial_context.gens()[0]
    assert not any(P.linearized(V.combine(curve(tt), E), V.combine(curve(tt), E)))
    T_inverse = S.diag(1, t**-2, t, 1, t*t)
    A.equal(A.pullback(T_inverse, symrow(row), t), symbolic_curve)
    point = list(map(F, [0, 0, 0, 0, 1, 0]))
    matrix = [[P.evaluate(P.entry(tensor, i, j), point) for j in range(5)] for i in range(5)]
    pfaffians = [matrix[i][j]*matrix[k][ell]-matrix[i][k]*matrix[j][ell]+matrix[i][ell]*matrix[j][k]
                for i, j, k, ell in combinations(range(5), 4)]
    assert pfaffians == list(map(F, [0, 0, -1, -4, -2]))
    evaluation_point = list(map(F, [1, 2, 3, 4, 5, 0]))
    pairs = list(combinations(range(5), 2))
    columns = [{k: P.evaluate(P.entry(t, i, j), evaluation_point)
                for k, (i, j) in enumerate(pairs)} for t in orbit_tensors+[tensor]]
    rank, evaluation_certificate = O.compact_rank(columns)
    assert len(rank) == 10
    # The old all-Euler conjugacy and contraction are rechecked, rather than inferred
    # from the fact that p_a and p_o have the same infinitesimal invariants.
    g = S.eye(5)
    g[1, 1], g[1, 4], g[4, 1], g[4, 4] = 1, S.Rational(1, 2), -1, S.Rational(1, 2)
    A.equal(A.pullback(g, symrow(O.OPEN_POINT), S.Integer(1)), symrow(O.AFFINE_POINT))
    qtorus = S.diag(t, t, t, 1/t, 1/t)
    moved = {i: t**4*c for i, c in A.pullback(qtorus, symrow(O.OPEN_POINT), t).items()}
    expected = {103: -1, 125: 1, 48: -t*t, 85: t*t, 111: -t**4}
    A.equal(moved, expected)
    return {
        'curve_coefficients_by_degree': {str(d): O.G.encode(r) for d, r in CURVE_COEFFICIENTS.items()},
        'whole_cubic_curve_Jacobi_zero': True,
        'G_contraction_to_pa': O.G.matrix_encode(T_inverse), 'G_contraction_radical_character': 't',
        'full_Euler_curve_equals_T_inverse_pullback': True,
        'full_Euler_pa_po_conjugacy_and_qstar_contraction_rechecked': True,
        'five_chart_Pfaffians': list(map(str, pfaffians)),
        'Pfaffian_chart_point': ['0', '0', '0', '0', '1'],
        'evaluation_point': ['1', '2', '3', '4', '5'],
        'full_G_and_scalar_evaluation_rank': evaluation_certificate,
        'full_smooth_completed_ring': 'C[[s1,...,s14]]',
        'new_component': 'C14_q_3', 'dense_G_and_H_orbit': True,
        'ordinary_constant_intersection': 'W0',
        'separation_from_known_14_uses_general_reducedness': True,
        'contains_pa_po_qstar_Q000': True,
        'does_not_contain_bstar_by_exact_six_theorem': True,
    }


def compute():
    E, _, _, lie = O.G.C.C.chart_model()
    cuts, models, weights = exact_ray_cuts(E)
    points, new_row, new_tensor, new_orbit = {}, None, None, None
    for name, model_name, parameters, dimensions in CURVES:
        substitution = {S.Symbol(k): S.Rational(str(v)) for k, v in parameters.items()}
        row = {i: F(str(value.subs(substitution))) for i, value in models[model_name].items()
               if value.subs(substitution)}
        tensor, orbit, report = point_report(row, E, lie)
        assert report['T_G_H_dimensions'] == dimensions
        points[name] = report
        if name == 'antidiagonal':
            assert row == {i: F(c) for i, c in curve(F(1)).items()}
            assert report['full_G_Lie_kernel'] == [[[3, '1/3'], [4, '3'], [11, '1']]]
            new_row, new_tensor, new_orbit = row, tensor, orbit
    geometry = new_component_geometry(new_row, new_tensor, new_orbit, E)
    geometry['full_stabilizers'] = full_new_group(symrow(new_row))
    dependencies = [Path(__file__), Path(O.__file__), Path(K.__file__), Path(F14.__file__)]
    return {
        'version': '0.59', 'date': '2026-12-10',
        'source_sha256': {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'torus_weight_data': weights, 'whole_six_ray_cuts': cuts,
        'ten_nonzero_curve_representatives': points, 'new_reduced_fourteen_component': geometry,
        'formal_torus_curve_lemma': {
            'scope': 'every transverse integral formal branch of dimension at least two',
            'unique_zero_weight_normal': 'n8',
            'after_cutting_n8_fixed_closed_subscheme_is_zero_dimensional': True,
            'curve_component_choice_does_not_assume_coordinate_prime_or_smooth_branch': True,
            'normalization_eigenuniformizer_forces_one_positive_character_ray': True,
            'each_of_ten_full_Euler_curves_is_algebraic_and_smooth_at_pa': True,
            'branch_uniqueness_requires_generic_regularity_of_each_reduced_global_component': True,
        },
        'full_pa_po_component_exhaustion_claimed': False,
        'full_pa_po_primary_or_tangent_cone_claimed': False,
        'pa_po_distinct_global_component_lower_bound': 7,
    }


def main():
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: six exact torus-ray cuts, ten curves, new smooth14 component, full groups and W0')


if __name__ == '__main__':
    main()
