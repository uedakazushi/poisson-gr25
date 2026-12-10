#!/usr/bin/env python3
"""The negative-axis tangent cone and reduction of all b_* branches.

2026-12-10 / v0.58. The full four-normal five-jet is closed under all
ideal multiples. Its necessary initial ideal is Cohen--Macaulay of degree
11. The manuscript combines this upper bound with the already established
generic lengths 10 and 1 of the actual Ga and S3 components. Equality of
multiplicities and the absence of finite-length ideals in the necessary
cone identify the FULL tangent cone, without jet-stabilization inference.
The entire primary generators of the completed local ring are not claimed.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_boundary_groups as B
import verify_fivefold_qstar_boundary_negative_geometry as N
import verify_fivefold_qstar_open_local as J

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_s45_boundary.json'
P, V, L, F = B.P, B.V, B.L, B.F
CTX = flint.fmpq_mpoly_ctx.get(('a', 'b', 'c', 'd'))
X = CTX.gens()
VARS = S.symbols('a b c d')


def monomials(degree):
    for indices in combinations_with_replacement(range(4), degree):
        exponent = [0]*4
        for i in indices:
            exponent[i] += 1
        yield tuple(exponent)


def polynomial_to_dict(p):
    return {tuple(m): F(str(c)) for m, c in S.Poly(p, *VARS).terms()}


def necessary_generators():
    a, b, c, d = VARS
    return [
        c**5 + 12*c**4*d,
        b*b*c*c-c**4/S.Integer(324),
        b*c**3+c**4/S.Integer(18),
        b**3-b*b*c/18-5*b*c*c/648-c**3/11664,
        a*a+2*a*d-b*b+10*b*c/9-25*c*c/81+d*d,
        a*b-b*b+5*b*c/9+b*d,
        a*c-b*c+5*c*c/9+c*d]


def full_five_jet(E, base, derivative, normals):
    tensor = V.combine(base, E)
    first = {}
    for x, normal in zip(X, normals):
        L.accumulate(first, normal, x)
    rows, tensors, obstructions = {1:first}, {1:V.combine(first, E)}, {}
    checks = []
    for degree in range(2, 6):
        raw = {}
        for i in range(1, degree//2+1):
            j = degree-i
            L.accumulate(raw, P.sparse_column(P.linearized(tensors[i], tensors[j])),
                         F(1, 2) if i == j else F(1))
        remainder, lift = J.image_projection(raw, derivative)
        rows[degree] = {i:-c for i, c in lift.items()}
        tensors[degree] = V.combine(rows[degree], E)
        reconstructed = raw.copy()
        L.accumulate(reconstructed,
            P.sparse_column(P.linearized(tensor, tensors[degree])), 1)
        assert reconstructed == remainder
        assert all(sum(m) == degree for p in remainder.values() for m in p.to_dict())
        obstructions[degree] = remainder
        checks.append({'degree':degree, 'image_rows':len(rows[degree]),
            'obstruction_rows':len(remainder),
            'image_sha256':J.digest_rows(rows[degree]),
            'obstruction_sha256':J.digest_rows(remainder)})
    # The obstruction at a given Jacobi coefficient is its complete sum
    # through order five. Homogeneous pieces are not independently imposed.
    polynomials = {}
    for remainder in obstructions.values():
        L.accumulate(polynomials, remainder, 1)
    span = J.JetSpan()
    for p in polynomials.values():
        span.add({(sum(m), tuple(m)):c for m, c in p.to_dict().items()})
    index = 0
    while index < len(span.queue):
        row = span.queue[index]
        index += 1
        if min(row)[0] == 5:
            continue
        for i in range(4):
            product = {}
            for (degree, m), coefficient in row.items():
                if degree == 5:
                    continue
                exponent = list(m)
                exponent[i] += 1
                product[degree+1, tuple(exponent)] = coefficient
            span.add(product)
    leading = {degree:[] for degree in range(2, 6)}
    for key, row in span.pivots.items():
        degree = key[0]
        leading[degree].append({m:c for (d, m), c in row.items() if d == degree})
    expected = necessary_generators()
    dimensions = []
    for degree, rows in leading.items():
        actual, proposed = L.Span(), L.Span()
        for i, row in enumerate(rows):
            actual.add(row, i)
        index = 0
        for p in expected:
            pd = S.Poly(p, *VARS).total_degree()
            if pd > degree:
                continue
            row = polynomial_to_dict(p)
            for m in monomials(degree-pd):
                proposed.add({tuple(e+f for e, f in zip(n, m)):c
                              for n, c in row.items()}, index)
                index += 1
        assert len(actual) == len(proposed)
        assert all(not proposed.solve(row)[0] for row in rows)
        assert all(not actual.solve(row)[0] for row, _ in proposed.pivots.values())
        dimensions.append(len(actual))
    assert dimensions == [3, 10, 24, 45]
    return {'order':5, 'full_image_rank':len(derivative),
        'degree_checks':checks, 'all_ideal_multiples_closed_mod_m6':True,
        'initial_relation_dimensions_degrees_2_to_5':dimensions,
        'jet_Hilbert_function_degrees_0_to_5':[1, 4, 7, 10, 11, 11],
        'necessary_initial_generators':list(map(str, expected)),
        'each_generator_has_a_lift_in_the_full_formal_ideal':True,
        'no_full_ideal_conclusion_from_jet_stabilization':True}


def cone_geometry():
    a, b, c, d = VARS
    generators = necessary_generators()
    gb = S.groebner(generators, *VARS, order='grevlex', domain=S.QQ)
    assert list(gb) == generators
    leading = [tuple(p.LM(order=gb.order).exponents) for p in gb.polys]
    assert leading == [(0,0,5,0),(0,2,2,0),(0,1,3,0),(0,3,0,0),
                       (2,0,0,0),(1,1,0,0),(1,0,1,0)]
    basis = [S.Integer(1), a, b, c, b*b, b*c, c*c,
             b*b*c, b*c*c, c**3, c**4]
    assert len(basis) == 11 and all(not m[3] for m in leading)
    exponents = [S.Poly(p, *VARS).monoms()[0] for p in basis]
    expected = []
    for i in range(2):
        for j in range(3):
            for k in range(5):
                m = (i,j,k,0)
                if not any(all(x <= y for x, y in zip(n, m)) for n in leading):
                    expected.append(m)
    assert set(exponents) == set(expected)
    degrees = [S.Poly(p, *VARS).total_degree() for p in basis]
    assert [degrees.count(i) for i in range(5)] == [1,3,3,3,1]
    # More legible generators after a linear coordinate change.
    u, v = S.symbols('tau beta')
    sub = {a:u+(v-c)/18-5*c/9-d, b:(v-c)/18}
    normalized = [u*u, u*v, u*c, v*(2*v*v-8*v*c+5*c*c),
                  v*v*c*c, v*c**3, c**4*(c+12*d)]
    first = S.groebner([S.expand(p.subs(sub, simultaneous=True)) for p in generators],
                       u, v, c, d, order='grevlex', domain=S.QQ)
    second = S.groebner(normalized, u, v, c, d, order='grevlex', domain=S.QQ)
    assert list(first) == list(second)
    # Exact radical. tau^2 gives tau=0; beta^2*c^2 and the cubic force beta=0.
    # Remaining c^4*(c+12*d) gives the two displayed lines.
    pga = {a:-d, b:S.Integer(0), c:S.Integer(0)}
    ps3 = {a:-19*c/36, b:-c/18, d:-c/12}
    assert all(S.expand(p.subs(pga, simultaneous=True)) == 0 for p in generators)
    assert all(S.expand(p.subs(ps3, simultaneous=True)) == 0 for p in generators)
    assert S.Matrix([[-1, -S.Rational(19,36)], [0, -S.Rational(1,18)],
                     [0, 1], [1, -S.Rational(1,12)]]).rank() == 2
    return {'Groebner_basis':list(map(str, gb)), 'leading_monomials':list(map(list, leading)),
        'finite_free_basis_over_Q_d':list(map(str, basis)), 'finite_free_rank':11,
        'Hilbert_numerator':[1,3,3,3,1], 'Hilbert_denominator':'1-t',
        'dimension':1, 'multiplicity':11, 'Cohen_Macaulay':True,
        'linear_coordinates':{'tau':'a-b+5*c/9+d', 'beta':'18*b+c'},
        'normalized_generators':list(map(str, normalized)),
        'reduced_support_primes':[['tau','beta','c'], ['tau','beta','c+12*d']],
        'two_support_lines_transverse':True,
        'full_tangent_cone_equality_uses_manuscript_multiplicity_argument':True}


def compute():
    signed_path = ROOT/'certificates/fivefold_qstar_boundary_intersection.json'
    source = json.loads(signed_path.read_text())
    base = {i:F(c) for i, c in source['all_nonzero_curve_representatives']['negative']['Euler']}
    E, _, _, lie = B.O.G.C.C.chart_model()
    tensor, derivative, coordinates, tangent, normals, linear = B.linear_data(base, E, lie)
    assert linear['T_G_H_dimensions'] == [18,13,14] and len(normals) == 4
    jets = full_five_jet(E, base, derivative, normals)
    cone = cone_geometry()
    parameter = S.Symbol('parameter')
    family = N.family(parameter, S.Integer(1))
    assert B.ratrow({i:p.subs(parameter,0) for i,p in family.items()}) == base
    velocity = B.ratrow({i:S.diff(p,parameter).subs(parameter,0) for i,p in family.items()})
    rem, coeff = tangent.solve(velocity)
    assert not rem
    normal = {i-16:c for i,c in coeff.items() if i >= 16}
    assert normal == {0:F(-1),3:F(1)}
    generic_path = ROOT/'certificates/fivefold_qstar_negative_local.json'
    generic = json.loads(generic_path.read_text())
    assert generic['generic_component_length'] == 10
    assert generic['weight_four_open_witness']['nilradical_power_ranks'] == [9,6,3,0]
    s3_path = ROOT/'certificates/fivefold_s3_boundary.json'
    s3 = json.loads(s3_path.read_text())
    assert s3['negative_axis']['exact_polynomial_equality_with_known_negative_curve']
    assert s3['actual_source_component']['source_full_T_G_H'] == [15,13,14]
    # Actual Ga/S3 surface tangents at b_*. Their transversality is open;
    # the entire nonzero common negative axis is one R orbit.
    negative = S.Symbol('negative')
    surface = N.family(parameter, negative)
    at_origin = {parameter:0, negative:0}
    bstar = B.ratrow({i:p.subs(at_origin) for i,p in surface.items()})
    ga_a = B.ratrow({i:S.diff(p,parameter).subs(at_origin) for i,p in surface.items()})
    ga_c = B.ratrow({i:S.diff(p,negative).subs(at_origin) for i,p in surface.items()})
    zz = S.Symbol('z')
    s3_z = B.ratrow({int(i):S.diff(S.sympify(p,locals={'z':zz}),zz).subs(zz,0)
                     for i,p in s3['positive_axis']['whole_Euler_row']})
    btensor = V.combine(bstar,E)
    orbit_columns = [P.sparse_column(P.lie_derivative(f,btensor)) for f in lie]
    orbit_columns.append(P.sparse_column(btensor))
    aa_col,cc_col,zz_col = [P.sparse_column(V.combine(row,E)) for row in (ga_a,ga_c,s3_z)]
    surface_ranks = []
    for extra in ([aa_col,cc_col],[zz_col,cc_col],[aa_col,cc_col,zz_col]):
        _, rank = B.O.compact_rank(orbit_columns+extra)
        surface_ranks.append(rank['rank'])
    assert surface_ranks == [15,15,16]
    aa, bb = S.symbols('aa bb')
    zero = (bb-2*aa)*(bb+2*aa)**3
    assert S.expand(zero.subs(aa,0)) == bb**4
    assert S.expand(zero.subs(bb,0)) == -16*aa**4
    deps = [Path(__file__), Path(B.__file__), Path(N.__file__), Path(J.__file__),
            signed_path, generic_path, s3_path,
            ROOT/'certificates/fivefold_qstar_boundary_zero.json']
    return {'date':'2026-12-10','version':'0.58','field':'Q',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in deps},
        'negative_axis_point_Euler':B.O.G.encode(base),
        'full126_linear_data':linear,'five_jet':jets,'necessary_cone':cone,
        'Ga_actual_transverse_velocity_Euler':B.O.G.encode(velocity),
        'Ga_actual_normal_velocity':B.O.G.encode(normal),
        'existing_actual_component_passages':{'Ga':'Q_-(a,1)',
            'S3':'whole negative axis of the actual S3 surface, after the exact two gauges',
            'Ga_S3_combined_actual_surface_ranks_at_bstar':surface_ranks,
            'nonzero_negative_axis_transversality_uses_openness_and_R_transitivity':True},
        'generic_Poisson_lengths_used_from_existing_full_proofs':{'Ga':10,'S3':1},
        'negative_point_conclusions_by_manuscript':{
            'full_reduced_completed_ring':'C[[s1,...,s14,u,v]]/(u*v)',
            'all_passing_global_components':['Ga','S3'],
            'each_entire_reduced_component_completion_regular_dimension':15,
            'full_tangent_cone_equals_necessary_cone':True,
            'full_completed_ring_dimension':15,'embedding_dimension':18,
            'multiplicity':11,'Cohen_Macaulay':True,'embedded_primes':False,
            'nilradical_index':4,'nil_powers_free_ranks_over_C_d':[9,6,3],
            'entire_completed_primary_generators_identified':False},
        'signed_curve_lemma_fixed_axis_cuts':['x7^4','-16*x6^4'],
        'bstar_conclusions_use_signed_curve_and_axis_uniqueness_proofs':{
            'formal_branches_dimension15':4,'formal_branches_dimension14':2,
            'all15_reduced_branches_regular':True,
            'all_passing_global_components':['Sp1','Torus','Ga','S3','C14_I','C14_II'],
            'S4_and_S5_excluded':True,
            'multiplicity':13,
            'full_primary_structure_identified':False}}


def main():
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: negative-axis necessary cone degree11 and exact linear data; full conclusions use multiplicity and signed-curve proofs')


if __name__ == '__main__':
    main()
