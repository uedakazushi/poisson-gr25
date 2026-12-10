#!/usr/bin/env python3
"""Two actual smooth transverse surfaces through the common boundary.

2026-12-10 / v0.53. The exact Euler curves already used to identify Sp1 and
the nonnormal rho-torus component give two surfaces by their nonnegative
R weights. Both lie in the SAME full nine-normal linear slice. Their graph
ideals give minimal primes of the full completed local ring, using the
previously established local dimension two. Other formal branches of the
same global components, and exhaustion of all branches, are not asserted.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_boundary_intersection as B

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT/'certificates/fivefold_qstar_boundary_groups.json'
CERTIFICATE = ROOT/'certificates/fivefold_qstar_boundary_surfaces.json'
O, P, V, L, Q = B.O, B.P, B.V, B.L, B.Q


def symrow(data, symbols):
    return {int(i): S.sympify(c, locals=symbols) for i, c in data}


def flint_row(row, ctx, symbols):
    return {i: ctx.from_dict({m: Q(str(c)) for m, c in S.Poly(f, *symbols).terms()})
            for i, f in row.items() if f}


def linear_coordinates(row, base, full):
    result = {}
    for i in set(row) | set(base):
        coefficient = S.cancel(row.get(i, 0)-S.Rational(str(base.get(i, 0))))
        if not coefficient:
            continue
        remainder, column = full.solve({i: Q(1)})
        assert not remainder
        L.accumulate(result, column, coefficient)
    return {i: S.factor(c) for i, c in result.items() if S.cancel(c)}


def compute():
    E, lie, base, tensor, normals, derivative, full, weights, model = B.exact_data()
    old = json.loads(SOURCE.read_text())
    K, t, z = S.symbols('K t z')
    symbols = {'K': K, 't': t, 'z': z}
    curve_S = symrow(old['quartic_weight_point_full_local_ring']['actual_curve']['whole_Euler_row'], symbols)
    curve_T_num = symrow(old['second_boundary_point_regular_and_rho_torus_component']['polynomial_curve_Euler_coefficients'], symbols)
    denominator = (1-t)**3*(1+t/2)**4
    equation = 4*K*K-4*(t*t+2*t+2)*K+t**3*(t+4)
    assert S.diff(equation, K).subs({K: 0, t: 0}) == -8
    assert {weights[i] for i in curve_S} == {0, 4}
    assert {weights[i] for i in curve_T_num} == {0, 2, 4, 6}
    surface_S = {i: S.expand(c*z**(weights[i]//4)) for i, c in curve_S.items()}
    surface_T_num = {i: S.expand(c*z**(weights[i]//2)) for i, c in curve_T_num.items()}
    surface_T = {i: S.cancel(c/denominator) for i, c in surface_T_num.items()}

    # This checks entire polynomial identities, not truncations in z or t.
    ctx_S = flint.fmpq_mpoly_ctx.get(('K', 't', 'z'))
    e = ctx_S.from_dict({m: Q(str(c)) for m, c in S.Poly(equation, K, t, z).terms()})
    qS = V.combine(flint_row(surface_S, ctx_S, (K, t, z)), E)
    jacobi_S = P.sparse_column(P.linearized(qS, qS))
    assert all(not divmod(c, e)[1] for c in jacobi_S.values())
    ctx_T = flint.fmpq_mpoly_ctx.get(('t', 'z'))
    qT = V.combine(flint_row(surface_T_num, ctx_T, (t, z)), E)
    assert not any(P.linearized(qT, qT))
    assert denominator.subs(t, 0) == 1
    for row in (surface_S, surface_T):
        B.O.G.A.equal({i: S.cancel(c.subs({z: 0, t: 0, K: 0})) for i, c in row.items()},
                      {i: S.Rational(str(c)) for i, c in base.items()})

    f = 2*(4*t*t-t-2)/((t-1)*(t+2))
    k = (3*t+2)*(2*t**3-7*t*t-8*t-4)/((t-1)**2*(t+2)**3)
    expected_S = {1: z, 6: t/2, 7: t}
    expected_T = {1: k*z*z, 2: f*z, 3: z, 6: -t/2, 7: t}
    reports = []
    for name, row, expected in [('Sp1', surface_S, expected_S), ('rho_torus', surface_T, expected_T)]:
        coordinates = linear_coordinates(row, base, full)
        assert not {i: c for i, c in coordinates.items() if i < 15}
        actual = {i-15: c for i, c in coordinates.items() if 15 <= i < 24}
        B.O.G.A.equal(actual, expected)
        tangent = S.Matrix([[S.diff(expected.get(i, S.Integer(0)), variable).subs({z: 0, t: 0})
                             for variable in (z, t)] for i in range(9)])
        assert tangent.rank() == 2
        reports.append({'component': name, 'normal_coordinates': B.O.G.A.encode(actual),
                        'group_coordinates_identically_zero': True,
                        'entire_Jacobi_verified': True,
                        'normal_tangent_matrix': [[str(c) for c in r] for r in tangent.tolist()],
                        'normal_tangent_rank': 2,
                        'formal_image_regular_dimension': 2,
                        'formal_image_is_a_minimal_prime_uses_full_dimension_two': True,
                        'all_branches_of_this_global_component_exhausted': False})

    x = S.symbols('x0:9')
    Sp = [x[0], x[2], x[3], x[4], x[5], x[8], 2*x[6]-x[7]]
    fnum, fden = map(S.expand, S.fraction(S.factor(f.subs(t, x[7]))))
    knum, kden = map(S.expand, S.fraction(S.factor(k.subs(t, x[7]))))
    Tp = [x[0], x[4], x[5], x[8], 2*x[6]+x[7],
          fden*x[2]-fnum*x[3], kden*x[1]-knum*x[3]**2]
    assert fden.subs(x[7], 0) and kden.subs(x[7], 0)
    C1 = [x[1]+x[0]**4/4, *x[2:]]
    C2 = [x[1]+3*x[0]**4/16, x[2]-x[0]**2, x[3]-x[0]**2/2, *x[4:]]
    ideals = {'Sp1_branch': Sp, 'torus_branch': Tp, 'C14_I': C1, 'C14_II': C2}
    intersections = []
    for left, right in [('Sp1_branch', 'torus_branch'), ('Sp1_branch', 'C14_I'),
                        ('Sp1_branch', 'C14_II'), ('torus_branch', 'C14_I'),
                        ('torus_branch', 'C14_II')]:
        basis = S.groebner(ideals[left]+ideals[right], *x, order='lex', domain=S.QQ)
        assert list(basis) == list(x)
        intersections.append({'left': left, 'right': right, 'normal_intersection_length': 1,
                              'full_intersection': 'C[[s1,...,s13]]'})
    tangent_S = S.Matrix(reports[0]['normal_tangent_matrix']).applyfunc(S.sympify)
    tangent_T = S.Matrix(reports[1]['normal_tangent_matrix']).applyfunc(S.sympify)
    assert tangent_S.row_join(tangent_T).rank() == 4
    dependencies = [Path(__file__), Path(B.__file__), SOURCE,
                    ROOT/'certificates/fivefold_qstar_open_local_structure.json']
    return {'date': '2026-12-10', 'version': '0.53', 'field': 'Q',
            'source_sha256': {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in dependencies},
            'full_model_dimensions': {'Euler': 126, 'image': 104, 'orbit': 13, 'normal': 9,
                                      'normal_local_dimension_from_prior_proof': 2},
            'Euler_curve_source': str(SOURCE.relative_to(ROOT)),
            'weight_steps': {'Sp1': 4, 'rho_torus': 2},
            'Sp1_algebraic_parameter_equation': str(equation),
            'Sp1_entire_Jacobi_remainders_zero': True,
            'torus_denominator': str(denominator), 'torus_denominator_at_origin': 1,
            'torus_functions': {'f': str(f), 'k': str(k), 'f_at_zero': 2, 'k_at_zero': -1},
            'surfaces': reports,
            'normal_graph_ideals': {name: list(map(str, ideal)) for name, ideal in ideals.items()},
            'graph_equations_with_denominators_are_localized_at_units': True,
            'pairwise_intersections': intersections,
            'union_of_two_selected_15_branches_normal_ring': 'C[[a,b,c,d]]/(a*c,a*d,b*c,b*d)',
            'known_two_14_components_remain_contact_two': True,
            'entire_full_Poisson_ring_determined': False,
            'all_global_component_formal_branches_determined': False,
            'formal_proof_assistant_used': False}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    report = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    else:
        assert report == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: two exact smooth boundary surfaces, their formal minimal primes and five reduced orbit intersections.')


if __name__ == '__main__':
    main()
