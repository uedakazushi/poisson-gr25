#!/usr/bin/env python3
"""Exact intersection of the two reduced 14-components along Gamma13.

2026-12-10 / v0.52. All126 Euler and Jacobi directions are retained at b*.
The stabilizing torus has Euler weights -2,...,6. Its strictly positive
six-normal slice is therefore obtained by a FINITE, exact image elimination
through degree6, followed by substitution into every Jacobi equation. Its
full ideal has15 primitive generators and a24-element weighted Groebner
basis. The reduced support is exactly five explicit curves. The negative
one-normal slice is an exact polynomial Poisson curve. Full ranks and the
joint image of the full stabilizer pencils exclude four competing curves
from the two given components. The manuscript supplies the equivariant
formal-branch exhaustion, hence single-branch smoothness of both complete
reduced germs. Their ordinary intersection is the dual-number cylinder;
their reduced union is the A3 tacnode cylinder, with conductor and delta2.
This does NOT identify the whole Poisson completed ring at b*.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_open_local_structure as C
import verify_fivefold_qstar_open_local as K

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_boundary_intersection.json'
O, F14 = C.O, C.F14
P, V, L, Q = C.P, C.V, C.L, C.F
NORMAL_WEIGHTS = [1, 4, 2, 2, 1, 1, 0, 0, -1]
POSITIVE_WEIGHTS = NORMAL_WEIGHTS[:6]


def expression(row, variables):
    return S.expand(sum(S.Rational(str(c))*S.prod(x**e for x, e in zip(variables, m))
                        for m, c in row.items()))


def polynomial_value(poly, values):
    answer = Q(0)
    for monomial, coefficient in poly.to_dict().items():
        term = coefficient
        for value, exponent in zip(values, monomial):
            term *= value**exponent
        answer += term
    return answer


def weighted_monomials(degree, weights, i=0, prefix=()):
    if i == len(weights):
        if degree == 0:
            yield prefix
        return
    for a in range(degree//weights[i]+1):
        yield from weighted_monomials(degree-a*weights[i], weights, i+1, prefix+(a,))


def weight(monomial):
    return sum(a*b for a, b in zip(monomial, POSITIVE_WEIGHTS))


def weighted_order(monomial):
    return weight(monomial), tuple(-a for a in reversed(monomial))


def exact_data():
    E, _, _, lie = O.G.C.C.chart_model()
    source = json.loads(C.CERTIFICATE.read_text())['common_boundary_quadratic_model']
    normals = [{int(i):Q(c) for i, c in row} for row in source['normal_Euler_basis']]
    base = dict(O.AFFINE_POINT)
    base[115] = Q(1)
    tensor = V.combine(base, E)
    coordinates = L.Span()
    for i, e in enumerate(E):
        coordinates.add(P.sparse_column(e), i)

    def euler(q):
        remainder, row = coordinates.solve(P.sparse_column(q))
        assert not remainder
        return row

    columns = [P.sparse_column(P.linearized(tensor, e)) for e in E]
    derivative, dcert = O.compact_rank(columns)
    orbit_tensors = [P.lie_derivative(f, tensor) for f in lie]
    orbit_columns = [P.sparse_column(q) for q in orbit_tensors]
    gspan, gcert = O.compact_rank(orbit_columns)
    _, hcert = O.compact_rank(orbit_columns+[P.sparse_column(tensor)])
    assert (len(derivative), len(gspan), hcert['rank']) == (104, 13, 13)
    assert all(not any(P.linearized(tensor, V.combine(n, E))) for n in normals)
    normal_tensors = [V.combine(n, E) for n in normals]
    _, direct_certificate = O.compact_rank(orbit_columns+[
        P.sparse_column(q) for q in normal_tensors]+[
        P.sparse_column(E[i]) for i in derivative.selected])
    assert direct_certificate['rank'] == 126
    full = L.Span()
    for i, q in enumerate(orbit_tensors):
        full.add(euler(q), i)
    for i, n in enumerate(normals):
        full.add(n, 15+i)
    for i in derivative.selected:
        full.add({i:Q(1)}, 24+i)
    assert len(full) == 126

    s = S.Symbol('s', nonzero=True)
    torus = S.diag(s, s, 1, 1/s, 1/s)
    omega = S.zeros(5)
    omega[0, 3] = omega[1, 4] = 1
    omega[3, 0] = omega[4, 1] = -1
    assert torus.T*omega*torus == omega and torus.det() == 1
    matrix_weights = [1, 1, 0, -1, -1]
    section_weights = [matrix_weights[i]+matrix_weights[j]
                       for i, j in O.G.A.C.SECTION_PAIRS]
    euler_weights = [2+sum(section_weights[i] for i in J) for J in O.G.A.C.FOURS]
    assert (min(euler_weights), max(euler_weights)) == (-2, 6)
    all_basis = O.G.A.pullback(torus, {i:S.Integer(1) for i in range(126)}, S.Integer(1))
    O.G.A.equal({i:S.cancel(s*s*c) for i, c in all_basis.items()},
                {i:s**w for i, w in enumerate(euler_weights)})
    assert all(euler_weights[i] == 0 for i in base)
    for n, w in zip(normals, NORMAL_WEIGHTS):
        assert {euler_weights[i] for i in n} == {w}
    # Every selected complement is a direct sum of torus eigenspaces.
    for row in [euler(q) for q in orbit_tensors]:
        assert len({euler_weights[i] for i in row}) <= 1
    report = {
        'base_Euler':O.G.encode(base), 'normal_Euler_basis':list(map(O.G.encode, normals)),
        'normal_weights':NORMAL_WEIGHTS, 'full126_Jacobi':dcert,
        'full_G_orbit':gcert, 'full_H_orbit':hcert,
        'orbit_normal_image_direct_sum':direct_certificate,
        'selected_image_Euler_indices':derivative.selected,
        'stabilizing_H_torus':{'matrix':O.G.matrix_encode(torus), 'rho':'1',
                               'Poisson_scalar':'s^2', 'Euler_weights':euler_weights,
                               'weight_multiplicities':{str(w):n for w,n in sorted(Counter(euler_weights).items())},
                               'all126_weight_identities_verified':True},
    }
    return E, lie, base, tensor, normals, derivative, full, euler_weights, report


def positive_slice(E, base, tensor, normals, derivative, euler_weights):
    ring = flint.fmpq_mpoly_ctx.get(tuple('x'+str(i) for i in range(6)))
    x = ring.gens()
    row1 = {}
    for a, row in zip(x, normals[:6]):
        L.accumulate(row1, row, a)
    rows, tensors = {1:row1}, {1:V.combine(row1, E)}
    degree_checks = []
    for degree in range(2, 7):
        raw = {}
        for i in range(1, degree//2+1):
            j = degree-i
            L.accumulate(raw, P.sparse_column(P.linearized(tensors[i], tensors[j])),
                         Q(1, 2) if i == j else Q(1))
        remainder, lift = K.image_projection(raw, derivative)
        rows[degree] = {i:-a for i, a in lift.items()}
        tensors[degree] = V.combine(rows[degree], E)
        reconstructed = raw.copy()
        L.accumulate(reconstructed, P.sparse_column(P.linearized(tensor, tensors[degree])), 1)
        assert reconstructed == remainder
        assert all(sum(m) == degree for p in rows[degree].values() for m in p.to_dict())
        degree_checks.append({'degree':degree,
                              'image_terms':sum(len(p) for p in rows[degree].values()),
                              'obstruction_rows':len(remainder),
                              'image_sha256':K.digest_rows(rows[degree]),
                              'obstruction_sha256':K.digest_rows(remainder)})
    whole = {i:ring.constant(c) for i, c in base.items()}
    for row in rows.values():
        L.accumulate(whole, row, 1)
    for i, p in whole.items():
        assert all(weight(m) == euler_weights[i] for m in p.to_dict())
    # No term of ordinary degree >=7 can have positive weight <=6.
    # Substitution into ALL Jacobi rows is an exact identity, without truncation.
    whole_tensor = V.combine(whole, E)
    jacobi = P.sparse_column(P.linearized(whole_tensor, whole_tensor))
    remainder, lift = K.image_projection(jacobi, derivative)
    assert not lift and remainder == jacobi
    polynomials = L.reduced_rows([p.to_dict() for p in jacobi.values()])
    assert len(polynomials) == 202
    assert all(len({weight(m) for m in p}) == 1 for p in polynomials)

    minimal, generator_counts = [], {}
    for degree in sorted({weight(next(iter(p))) for p in polynomials}):
        span = L.Span()
        for g in minimal:
            gd = weight(next(iter(g)))
            for monomial in weighted_monomials(degree-gd, POSITIVE_WEIGHTS):
                span.add({tuple(a+b for a, b in zip(m, monomial)):c for m, c in g.items()},
                         len(span))
        before = len(minimal)
        for g in polynomials:
            if weight(next(iter(g))) != degree:
                continue
            rem, _ = span.solve(g)
            if rem:
                primitive = L.primitive(rem)
                minimal.append(primitive)
                span.add(primitive, len(span))
        assert all(not span.solve(g)[0] for g in polynomials
                   if weight(next(iter(g))) == degree)
        generator_counts[str(degree)] = len(minimal)-before
    assert len(minimal) == 15
    sx = S.symbols('x0:6')
    generators = [expression(g, sx) for g in minimal]
    gb = S.groebner(generators, *sx, order=weighted_order, domain=S.QQ)
    assert len(gb) == 24
    # Both inclusions: the minimal rows were obtained from the full rows by
    # subtraction of earlier ideal multiples; all full rows reduce to zero.
    assert all(gb.reduce(expression(g, sx))[1] == 0 for g in polynomials)
    report = {
        'strict_positive_normal_indices':list(range(6)),
        'positive_weights':POSITIVE_WEIGHTS, 'maximum_Euler_weight':6,
        'image_recursion':degree_checks,
        'exact_polynomial_Euler_row':{str(i):str(p) for i, p in sorted(whole.items())},
        'entire_Jacobi_substitution_has_zero_image_projection':True,
        'full_Jacobi_nonzero_rows':len(jacobi), 'full_obstruction_linear_span_rank':len(polynomials),
        'full_Jacobi_sha256':K.digest_rows(jacobi),
        'minimal_generators_by_weight':generator_counts,
        'primitive_full_ideal_generators':list(map(str, generators)),
        'weighted_grevlex_order':'(sum(weight_i*exponent_i),negative reversed exponent tuple)',
        'weighted_grevlex_Groebner_basis':list(map(str, gb)),
        'full_ideal_both_inclusions_checked':True,
        'exact_not_a_finite_jet':True,
    }
    return whole, sx, gb, report


def radical_and_graphs(sx, gb):
    x0, x1, x2, x3, x4, x5 = sx
    assert x5**3 in gb and x4*x4-x4*x5/4 in gb
    restricted = [S.expand(g.subs({x4:0, x5:0})) for g in gb]
    restricted_gb = S.groebner(restricted, *sx[:4], order='grevlex', domain=S.QQ)
    assert restricted_gb.reduce((x2-2*x3)**2)[1] == 0
    a, b, c = S.symbols('a b c')
    reduced = [S.factor(g.subs({x0:a, x1:b, x2:2*c, x3:c, x4:0, x5:0})) for g in gb]
    reduced = [f for f in reduced if f]
    expected = [c*(b+c*c)*(4*b+3*c*c)/4,
                a*c*(4*b-a*a*c+5*c*c)/4,
                c*(a**4-a*a*c-8*b-8*c*c),
                a*(a**4-4*a*a*c+4*b+7*c*c)]
    assert list(map(S.expand, reduced)) == list(map(S.expand, expected))
    curves = {
        'L':{a:0, c:0}, 'P0':{b:-a**4/4, c:0},
        'P_half':{b:-3*a**4/16, c:a*a/2},
        'P1':{b:-a**4, c:a*a}, 'Q':{a:0, b:-c*c},
    }
    for sub in curves.values():
        assert all(S.cancel(g.subs(sub, simultaneous=True)) == 0 for g in reduced)
    bvalue = (a*a*c-5*c*c)/4
    factor = (a*a-c)*(a*a-2*c)
    assert S.expand((a**4-4*a*a*c+4*b+7*c*c).subs(b, bvalue)-factor) == 0
    assert S.expand((a**4-a*a*c-8*b-8*c*c).subs(b, bvalue)-factor) == 0

    first = [x1+x0**4/4, x2, x3, x4, x5]
    second = [x1+3*x0**4/16, x2-x0*x0, x3-x0*x0/2, x4, x5]
    sum_basis = S.groebner(first+second, *sx, order='grevlex', domain=S.QQ)
    assert set(sum_basis) == set([x0*x0, *sx[1:]])
    # Compute the INTERSECTION of the primes as well, using a separate
    # elimination variable. It is the reduced union, not their ordinary sum.
    z = S.Symbol('z')
    union_gb = S.groebner([z*f for f in first]+[(1-z)*f for f in second],
                          z, *sx, order='lex', domain=S.QQ)
    actual_union = [p.as_expr() for p in union_gb.polys if not p.as_expr().has(z)]
    expected_union = [x3-x2/2, x1+x0**4/4-x0*x0*x2/16,
                      x4, x5, x2*(x2-x0*x0)]
    ugb = S.groebner(expected_union, *sx, order='lex', domain=S.QQ)
    assert all(ugb.reduce(f)[1] == 0 for f in actual_union)
    actual_ugb = S.groebner(actual_union, *sx, order='lex', domain=S.QQ)
    assert all(actual_ugb.reduce(f)[1] == 0 for f in expected_union)
    u, v = S.symbols('u v')
    assert S.expand(4*v*(v-u*u)-((2*v-u*u)**2-u**4)) == 0
    # The normalization image is {(f,g): f == g mod u^2}; its conductor is
    # u^2 C[[u]] on each factor, and the quotient has basis 1,u.
    normalization_matrix = S.Matrix([[1, 0], [1, u*u]])
    assert S.Matrix([[1, 0], [-1, 1]])*normalization_matrix == S.diag(1, u*u)
    return {
        'radical_forces':['x4=0', 'x5=0', 'x2=2*x3'],
        'reduced_three_variable_generators':list(map(str, reduced)),
        'coordinates':{'a':'x0', 'b':'x1', 'c':'x3'},
        'five_reduced_curves':{
            name:{str(k):str(value) for k, value in sub.items()} for name, sub in curves.items()},
        'exhaustion_cases':['c=0: L or P0', 'c!=0,a=0: Q',
                            'a*c!=0: b=(a^2*c-5*c^2)/4 and (a^2-c)*(a^2-2*c)=0'],
        'first_curve_prime':list(map(str, first)),
        'second_curve_prime':list(map(str, second)),
        'prime_sum_Groebner_basis':list(map(str, sum_basis)),
        'zero_and_negative_normal_variables_vanish_on_both':['x6', 'x7', 'x8'],
        'ordinary_transverse_intersection':'C[[u]]/(u^2)',
        'exact_length':2,
        'prime_intersection_generators':list(map(str, expected_union)),
        'prime_intersection_verified_by_elimination':True,
        'reduced_transverse_union':'C[[u,v]]/(v*(v-u^2))',
        'tacnode_coordinate_change':'z=2*v-u^2; z^2=u^4',
        'normalization':'C[[u]] direct_sum C[[u]]',
        'normalization_image':'{(f,g): f-g belongs to (u^2)}',
        'normalization_module_matrix':O.G.matrix_encode(normalization_matrix),
        'normalization_cokernel_Smith_diagonal':['1', 'u^2'],
        'conductor_in_normalization':'(u^2) direct_sum (u^2)',
        'transverse_delta_invariant':2,
    }


def negative_slice(E, base, tensor, normals, derivative, euler_weights):
    direction = V.combine(normals[8], E)
    raw = {k:-c/2 for k, c in P.sparse_column(P.linearized(direction, direction)).items()}
    remainder, correction = derivative.solve(raw)
    assert not remainder and correction == {110:Q(-1, 3)}
    assert euler_weights[110] == -2
    second = V.combine(correction, E)
    assert not any(P.linearized(direction, second))
    assert not any(P.linearized(second, second))
    point = base.copy()
    L.accumulate(point, normals[8], Q(1))
    L.accumulate(point, correction, Q(1))
    return point, {
        'normal_direction':O.G.encode(normals[8]),
        'quadratic_correction':O.G.encode(correction),
        'whole_curve':'b*+u*N8-u^2*E110/3',
        'minimum_Euler_weight':-2, 'exact_image_elimination_stops_after_degree2':True,
        'all_cubic_and_quartic_Jacobi_coefficients_zero':True,
        'entire_negative_slice_ring':'C[[u]]',
    }


def point_data(row, E, lie):
    tensor = V.combine(row, E)
    assert not any(P.linearized(tensor, tensor))
    derivative, dc = O.compact_rank([P.sparse_column(P.linearized(tensor, e)) for e in E])
    orbit = [P.sparse_column(P.lie_derivative(f, tensor)) for f in lie]
    g, gc = O.compact_rank(orbit)
    h, hc = O.compact_rank(orbit+[P.sparse_column(tensor)])
    matrices = [F14.matrix_from_lie(r) for r in g.relations]
    joint_image = S.Matrix.hstack(*matrices).rank()
    common_kernel = 5-S.Matrix.vstack(*matrices).rank()
    return {
        'Euler':O.G.encode(row), 'T_G_H':[126-len(derivative), len(g), len(h)],
        'full126_Jacobi':dc, 'full_G_orbit':gc, 'full_H_orbit':hc,
        'full_G_Lie_kernel':list(map(O.G.encode, g.relations)),
        'full_G_Lie_kernel_matrices':list(map(O.G.matrix_encode, matrices)),
        'joint_image_dimension':joint_image, 'common_kernel_dimension':common_kernel,
        'all_stabilizer_matrix_products_zero':all(A*B == S.zeros(5) for A in matrices for B in matrices),
    }


def candidates_and_known_graphs(whole, E, lie, base, normals, full, negative_point):
    values = {
        'P0':[1, Q(-1, 4), 0, 0, 0, 0],
        'P_half':[1, Q(-3, 16), 1, Q(1, 2), 0, 0],
        'P1':[1, -1, 2, 1, 0, 0],
        'Q':[0, -1, 2, 1, 0, 0],
        'L':[0, 1, 0, 0, 0, 0],
    }
    reports = {}
    for name, entries in values.items():
        entries = list(map(Q, entries))
        row = {i:polynomial_value(poly, entries) for i, poly in whole.items()}
        row = {i:c for i, c in row.items() if c}
        reports[name] = point_data(row, E, lie)
        reports[name]['positive_normal_values'] = list(map(str, entries))
    reports['negative'] = point_data(negative_point, E, lie)
    expected_tangent = {'P0':15, 'P_half':15, 'P1':16, 'Q':15, 'L':17, 'negative':18}
    assert all(report['T_G_H'] == [expected_tangent[name], 13, 14]
               for name, report in reports.items())
    assert reports['P0']['joint_image_dimension'] == reports['P_half']['joint_image_dimension'] == 3
    assert reports['Q']['joint_image_dimension'] == 2
    reports['P1']['exclusion_from_C1_C2'] = 'full tangent16 differs from dense tangent15'
    reports['L']['exclusion_from_C1_C2'] = 'full tangent17 differs from dense tangent15'
    reports['negative']['exclusion_from_C1_C2'] = 'full tangent18 differs from dense tangent15'
    reports['Q']['exclusion_from_C1_C2'] = 'joint stabilizer image dimension2 differs from dense dimension3'

    u = S.Symbol('u')
    known_graphs = []
    for index, name in enumerate(['P0', 'P_half']):
        surface = C.surface(index, u, S.Integer(1))
        decomposition = {}
        for degree in range(1, 7):
            row = {i:Q(str(S.expand(c).coeff(u, degree))) for i, c in surface.items()
                   if S.expand(c).coeff(u, degree)}
            remainder, coordinates = full.solve(row)
            assert not remainder and all(i >= 15 for i in coordinates)
            decomposition[degree] = {i-15:c for i, c in coordinates.items() if i < 24}
        expected = {1:{0:Q(1)}, 2:{}, 3:{}, 4:{1:Q(-1, 4)}, 5:{}, 6:{}}
        if index == 1:
            expected[2] = {2:Q(1), 3:Q(1, 2)}
            expected[4] = {1:Q(-3, 16)}
        assert decomposition == expected
        # Compare the ENTIRE polynomial image map to the original actual curve.
        normal_values = values[name]
        substituted = {}
        for i, poly in whole.items():
            value = polynomial_value(poly, list(map(Q, normal_values)))
            if value:
                matrix_weights = [1, 1, 0, -1, -1]
                section_weights = [matrix_weights[a]+matrix_weights[b] for a,b in O.G.A.C.SECTION_PAIRS]
                w = 2+sum(section_weights[a] for a in O.G.A.C.FOURS[i])
                substituted[i] = S.Rational(str(value))*u**w
        O.G.A.equal(substituted, surface)
        known_graphs.append({'component':index+1, 'positive_curve':name,
                             'no_group_correction_needed':True,
                             'normal_coefficients_by_u_degree':{
                                 str(k):O.G.encode(row) for k, row in decomposition.items()},
                             'all126_polynomial_identity_with_actual_surface_verified':True})
    difference = {44:Q(1, 2), 92:Q(1, 2), 29:Q(-1, 2), 81:Q(1), 48:Q(-1, 2)}
    expected_difference = dict(normals[2])
    L.accumulate(expected_difference, normals[3], Q(1, 2))
    assert difference == expected_difference
    return reports, known_graphs


def compute():
    E, lie, base, tensor, normals, derivative, full, euler_weights, ambient = exact_data()
    whole, sx, gb, positive = positive_slice(E, base, tensor, normals, derivative, euler_weights)
    graphs = radical_and_graphs(sx, gb)
    negative_point, negative = negative_slice(E, base, tensor, normals, derivative, euler_weights)
    candidates, known = candidates_and_known_graphs(whole, E, lie, base, normals, full, negative_point)
    dependencies = [Path(__file__), Path(C.__file__), C.CERTIFICATE,
                    Path(K.__file__), Path(O.__file__), Path(F14.__file__)]
    return {
        'date':'2026-12-10', 'version':'0.52', 'field':'Q',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'ambient_and_torus':ambient,
        'exact_strict_positive_slice':positive,
        'positive_reduced_support_and_graph_ideals':graphs,
        'exact_strict_negative_slice':negative,
        'all_nonzero_curve_representatives':candidates,
        'known_component_curves_in_same_linear_slice':known,
        'formal_branch_exhaustion_uses_manuscript':{
            'G_orbit_rank_constant13_on_each_Cj_near_bstar':True,
            'formal_G_product_has13_smooth_factors':True,
            'connected_torus_preserves_each_normalized_curve_branch':True,
            'weight_zero_branch_excluded_by_generic_H14_G13':True,
            'all_branches_lie_in_positive_or_negative_slice':True,
            'the_other_known_curve_excluded_by_distinct_global_components':True,
            'analytically_reduced_Cj_and_unique_smooth_branch_give_full_smooth_germ':True},
        'conclusions_by_manuscript':{
            'each_full_reduced_component_completion':'C[[s1,...,s13,u]]',
            'ordinary_intersection_completion':'C[[s1,...,s13,u]]/(u^2)',
            'exact_generic_length_along_Gamma13':2,
            'reduced_union_completion':'C[[s1,...,s13,u,v]]/(v*(v-u^2))',
            'transverse_normalization_conductor':'(u^2) direct_sum (u^2)',
            'transverse_delta':2,
            'scope':'the open orbit H*b* of Gamma13',
            'whole_Poisson_completed_ring_identified':False,
            'entire_global_intersection_identified':False},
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
    print('PASS: exact weighted positive/negative slices; five positive curves '
          'and one negative curve; full126 orbit/tangent/stabilizer exclusions; '
          'each C14 germ smooth; ordinary intersection dual numbers; '
          'reduced union A3 tacnode, conductor order2 and delta2.')


if __name__ == '__main__':
    main()
