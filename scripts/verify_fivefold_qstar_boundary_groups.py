#!/usr/bin/env python3
"""Full boundary stabilizers and a complete three-normal embedded thickening.

2026-12-10 / v0.52. At b*=p_a+E115 the full H stabilizer is Ga2 semidirect
Gm, and its complete nine-normal representation has mixed and zero weights.
At q=b*+N1 an exact algebraic curve, the full quadratic obstruction space,
and the manuscript's Nakayama argument determine the full completed ring.
An all-Euler conjugacy of a regular point of this curve identifies its sole
reduced branch with the existing first Sp component. A second exact curve
identifies a regular point of the known nonnormal rho-torus component,
whose positive contraction proves four distinct component passages.
No finite jet substitutes for an entire Jacobi identity or the full ideal.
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
import verify_fivefold_sp_geometry as SP
import verify_fivefold_torus_moduli as TM

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_boundary_groups.json'
NORMAL_SOURCE = ROOT/'certificates/fivefold_qstar_open_local_structure.json'
P, V, L, F, A = O.P, O.V, O.L, O.Q, O.G.A
WEIGHTS = [1, 4, 2, 2, 1, 1, 0, 0, -1]

RHO_POLYNOMIAL_COEFFICIENTS = {
    0: '-t**4*(t + 2)**2*(3*t + 2)',
    3: 't**2*(t - 1)*(t + 2)**3*(3*t - 2)*(3*t + 2)/8',
    6: '-(3*t + 2)*(53*t**4 + 36*t**3 - 16*t**2 - 16*t - 16)/16',
    7: '-t*(t + 2)*(3*t - 2)*(3*t + 2)**3/8',
    10: '-t**2*(t - 1)*(t + 2)**2*(5*t**2 + t - 2)/4',
    12: '-t*(t - 1)*(t + 2)*(3*t + 2)*(27*t**2 - 8*t - 28)/32',
    13: 't*(t - 1)*(t + 2)**3*(2*t**2 + 3*t + 2)/8',
    15: '-t*(t - 1)*(t + 2)**2*(25*t**3 + 11*t**2 - 20*t - 12)/8',
    16: 't**2*(t - 1)*(t + 2)**3*(3*t + 2)/4',
    19: 't*(t - 1)**2*(t + 2)**3*(7*t**2 - 2*t - 4)/16',
    23: 't*(t - 1)**2*(t + 2)**3*(3*t + 2)/8',
    24: '-t**3*(t - 1)*(t + 2)**3*(3*t + 2)/8',
    26: '(t - 2)*(t - 1)*(t + 2)**2*(3*t + 2)/16',
    29: '-(t - 1)**2*(t + 2)**3*(3*t + 2)/16',
    32: '-t*(t - 1)**2*(t + 2)**4/8',
    37: '(t - 1)*(t + 2)*(3*t + 2)*(11*t**2 - 12)/16',
    38: '-(t - 1)*(t + 2)**4*(3*t + 2)/32',
    40: '(t - 1)*(t + 1)*(t + 2)*(3*t + 2)*(11*t**2 - 12)/16',
    41: '-t*(t - 1)*(t + 1)*(t + 2)**3*(3*t + 2)/8',
    44: '-(t - 1)**2*(t + 2)**3*(5*t**2 + t - 2)/16',
    45: 't**3*(t - 1)**2*(t + 2)**3/16',
    48: '-(t - 1)**2*(t + 2)**2*(3*t + 2)/8',
    49: 't*(t - 1)**2*(t + 2)**4/16',
    52: 't**3*(t - 1)**2*(t + 2)**3/8',
    56: '-t*(t - 1)*(t + 2)**3*(5*t**2 + 3*t + 2)/8',
    57: '-t**2*(t - 1)*(t + 1)*(t + 2)**3*(3*t + 2)/4',
    62: '-t*(t - 1)**2*(t + 2)**3*(t**2 + 2*t - 4)/16',
    71: '-(t - 1)*(t + 2)*(3*t + 2)*(2*t**3 - 7*t**2 - 8*t - 4)/16',
    74: 't**2*(t - 1)**2*(t + 2)**3/4',
    77: 't**2*(t - 1)**2*(t + 1)*(t + 2)**3/4',
    81: '-(t - 1)**2*(t + 2)**3*(4*t**2 - t - 2)/8',
    82: '-t**2*(t - 1)**2*(t + 2)**4/8',
    85: '(t - 1)**3*(t + 2)**4*(3*t - 2)/32',
    92: '-(t - 1)**3*(t + 2)**4/16',
    93: '-t**3*(t - 1)**2*(t + 2)**3/16',
    103: '(t - 1)**3*(t + 2)**4/16',
    115: '-(t - 1)**3*(t + 2)**4/16',
    116: 't*(t - 1)**3*(t + 2)**4/32',
    118: '-(t - 1)**3*(t + 1)*(t + 2)**4/16',
    121: '(t - 1)**3*(t + 2)**4/16',
}


def symrow(row):
    return {i: S.Rational(str(c)) for i, c in row.items()}


def ratrow(row):
    return {i: F(str(c)) for i, c in row.items() if c}


def omega_matrix():
    omega = S.zeros(5)
    omega[0, 3] = omega[1, 4] = 1
    omega[3, 0] = omega[4, 1] = -1
    return omega


def linear_data(row, E, lie, first_normal=None):
    """All 126 derivative columns, all 15+1 orbit columns, and complements."""
    tensor = V.combine(row, E)
    assert not any(P.linearized(tensor, tensor))
    coordinates, derivative, orbit = L.Span(), L.Span(), L.Span()
    for i, e in enumerate(E):
        coordinates.add(P.sparse_column(e), i)
        derivative.add(P.sparse_column(P.linearized(tensor, e)), i)
    orbit_tensors = [P.lie_derivative(f, tensor) for f in lie]
    for i, q in enumerate(orbit_tensors):
        remainder, c = coordinates.solve(P.sparse_column(q))
        assert not remainder
        orbit.add(c, i)
    gdim, gkernel = len(orbit), list(orbit.relations)
    orbit.add(row, 15)
    hdim, hkernel = len(orbit), list(orbit.relations)
    normals = []
    if first_normal is not None:
        assert orbit.add(first_normal, 16)[0]
        normals.append(first_normal)
    for relation in derivative.relations:
        if orbit.add(relation, 16+len(normals))[0]:
            normals.append(relation)
    nt = [V.combine(r, E) for r in normals]
    _, jc = O.compact_rank([P.sparse_column(P.linearized(tensor, e)) for e in E])
    _, gc = O.compact_rank([P.sparse_column(q) for q in orbit_tensors])
    _, hc = O.compact_rank([P.sparse_column(q) for q in orbit_tensors+[tensor]])
    _, full = O.compact_rank([P.sparse_column(q) for q in orbit_tensors+[tensor]+nt]+
                            [P.sparse_column(E[i]) for i in derivative.selected])
    assert full['rank'] == 126
    report = {'T_G_H_dimensions': [126-len(derivative), gdim, hdim],
        'full126_Jacobi_rank': jc, 'full_G_orbit': gc, 'full_H_orbit': hc,
        'G_Lie_kernel': list(map(O.G.encode, gkernel)),
        'H_Lie_kernel': list(map(O.G.encode, hkernel)),
        'normal_Euler_basis': list(map(O.G.encode, normals)),
        'image_complement_Euler_indices': list(derivative.selected),
        'full_orbit_normal_image_decomposition': full}
    return tensor, derivative, coordinates, orbit, normals, report


def boundary_groups(E, lie):
    base = dict(O.AFFINE_POINT)
    base[115] = F(1)
    common = dict(O.NORMAL[6])
    common[50] = F(1)
    tensor, derivative, coordinates, tangent, normals, report = linear_data(
        base, E, lie, common)
    assert report['T_G_H_dimensions'] == [22, 13, 13]
    assert report['G_Lie_kernel'] == [[[0, '1']], [[3, '1']]]
    assert report['H_Lie_kernel'] == [[[0, '1']], [[3, '1']],
                                    [[12, '1/2'], [13, '1/2'], [15, '1']]]
    original = json.loads(NORMAL_SOURCE.read_text())
    assert report['normal_Euler_basis'] == original['common_boundary_quadratic_model']['normal_Euler_basis']

    N = F14.matrix_from_lie({0: F(1)})
    M = F14.matrix_from_lie({3: F(1)})
    assert N*N == M*M == N*M == M*N == S.zeros(5)
    x, y = S.symbols('x y')
    s = S.Symbol('s', nonzero=True)
    U = S.eye(5)+x*N+y*M
    R = S.diag(s, s, 1, 1/s, 1/s)
    omega = omega_matrix()
    assert U.T*omega*U == R.T*omega*R == omega
    assert R*N*R.inv() == N and R*M*R.inv() == s*s*M
    A.equal(A.pullback(U, symrow(base), S.Integer(1)), symrow(base))
    A.equal({i: s*s*c for i, c in A.pullback(R, symrow(base), S.Integer(1)).items()}, symrow(base))
    for normal, weight in zip(normals, WEIGHTS):
        A.equal({i: s*s*c for i, c in A.pullback(R, symrow(normal), S.Integer(1)).items()},
                {i: s**weight*c for i, c in symrow(normal).items()})

    expected_images = [{j: S.Integer(1)} for j in range(9)]
    expected_images[2] = {2: 1-x/2, 3: -x/4}
    expected_images[3] = {2: x, 3: 1+x/2}
    expected_images[4] = {4: S.Integer(1), 0: -x}
    for j, normal in enumerate(normals):
        moved = A.pullback(U, symrow(normal), S.Integer(1))
        coefficients = {}
        for i, c in moved.items():
            for exponents, coefficient in S.Poly(c, x, y).terms():
                coefficients.setdefault(exponents, {})[i] = F(str(coefficient))
        image = {}
        for (dx, dy), column in coefficients.items():
            remainder, c = tangent.solve(column)
            assert not remainder
            for i, coefficient in c.items():
                if i >= 16:
                    image[i-16] = image.get(i-16, 0)+S.Rational(str(coefficient))*x**dx*y**dy
        A.equal(image, expected_images[j])

    # Exhaustive centralizer after conjugating the maximal H torus back to R.
    aa, bb, cc, dd = S.symbols('a b c d')
    rho, lam = S.symbols('rho lambda', nonzero=True)
    block = S.Matrix([[aa, bb], [cc, dd]])
    g = S.zeros(5)
    g[:2, :2], g[2, 2], g[3:5, 3:5] = block, rho, block.inv().T
    assert all(S.cancel(c) == 0 for c in g.T*omega*g-omega)
    assert S.cancel(g.det()-rho) == 0
    moved = A.pullback(g, symrow(base), rho)
    residual = {i: S.factor(lam*moved.get(i, 0)-base.get(i, 0))
                for i in set(base)|set(moved)}
    assert S.cancel(residual[70]-lam*cc**4/block.det()**3) == 0
    at_c_zero = {i: S.factor(c.subs(cc, 0)) for i, c in residual.items()}
    assert S.cancel(at_c_zero[121]-(1-lam/aa**2)) == 0
    assert S.cancel(at_c_zero[115].subs(lam, aa**2)-(-1+dd/aa)) == 0
    assert S.cancel(residual[103]-(1-lam/(rho**2*block.det()))) == 0
    for sign in [1, -1]:
        assert all(S.cancel(c.subs({cc: 0, dd: aa, lam: aa**2, rho: sign}, simultaneous=True)) == 0
                   for c in residual.values())
    report.update({'base': O.G.encode(base), 'N': O.G.matrix_encode(N),
        'M': O.G.matrix_encode(M), 'R': O.G.matrix_encode(R), 'R_H_scalar': 's^2',
        'full_G_stabilizer': 'Ga2 times mu2, generated by U(x,y) and R(-1)',
        'full_H_stabilizer': 'Ga2 semidirect Gm, conjugation weights 0 and 2',
        'full_H_stabilizer_connected': True,
        'normal_torus_weights': WEIGHTS,
        'finite_unipotent_normal_images': [A.encode(r) for r in expected_images],
        'normal_M_action_is_trivial': True,
        'all_nonzero_scalar_multiples_G_isomorphic': True,
        'centralizer_matrix': O.G.matrix_encode(g),
        'centralizer_full_Euler_residuals': A.encode(residual),
        'centralizer_forced_conditions': ['c=0', 'lambda=a^2', 'd=a', 'rho^2=1'],
        'projective_sign_quotient_sets_rho_one': True,
        'exhaustion_uses_maximal_torus_conjugacy_and_scalar_character': True,
        'H_derived_strictly_positive_normal_grading_exists': False,
        'arbitrary_formal_positive_grading_excluded': False})
    return base, normals, report


def three_normal_germ(base, boundary_normals, E, lie):
    point = dict(base)
    L.accumulate(point, boundary_normals[1], F(1))
    tensor, derivative, coordinates, tangent, normals, report = linear_data(point, E, lie)
    assert report['T_G_H_dimensions'] == [17, 13, 14]
    assert len(normals) == 3
    assert report['G_Lie_kernel'] == [[[0, '1']], [[3, '1'], [5, '1']]]
    obstructions = {}
    nt = [V.combine(n, E) for n in normals]
    for i, j in combinations_with_replacement(range(3), 2):
        remainder, _ = derivative.solve(P.sparse_column(P.linearized(nt[i], nt[j])))
        factor = F(1, 2) if i == j else F(1)
        for key, c in remainder.items():
            obstructions.setdefault(key, {})[i, j] = c*factor
    basis = L.reduced_rows(list(obstructions.values()))
    x0, x1, x2 = xx = S.symbols('x0:3')
    quadrics = [S.expand(sum(S.Rational(str(c))*xx[i]*xx[j] for (i,j), c in r.items())) for r in basis]
    expected = [x0*x0, x0*x1, x0*x2, x1*x2, x2*x2]
    assert quadrics == expected

    t, K, z = S.symbols('t K z')
    equation = 4*K*K-4*(t*t+2*t+2)*K+t**3*(t+4)
    corrections = {}
    for pair, c in [((3, 100), -K*(t+2)/4), ((4, 70), K*K/4),
                    ((10, 55), K), ((13, 86), (K-t*t)/2),
                    ((16, 89), K*(t-1)/2), ((23, 99), (t*t-K)/2),
                    ((24, 69), -t*K/4), ((57, 107), K/2)]:
        for i in pair:
            corrections[i] = c
    assert set(corrections) <= set(derivative.selected)
    family = symrow(point)
    L.accumulate(family, symrow(normals[1]), t)
    L.accumulate(family, corrections, S.Integer(1))
    curve_tensor = V.combine(family, E)
    jacobi = P.linearized(curve_tensor, curve_tensor)
    assert all(S.rem(S.Poly(S.expand(c), K, t), S.Poly(equation, K, t)).is_zero
               for pp in jacobi for c in pp.values())
    assert S.diff(equation, K).subs({t: 0, K: 0}) == -8
    assert S.diff(equation, t).subs({t: 0, K: 0}) == 0

    d = 1-2*z-z*z
    tz, kz = 2*z/d, 2*z**3*(z+2)/d**2
    assert S.cancel(equation.subs({t: tz, K: kz})) == 0
    polynomial = {i: S.cancel(d**4*c.subs({t: tz, K: kz})) for i, c in family.items()}
    assert all(c.is_polynomial(z) for c in polynomial.values())
    assert max(S.degree(c, z) for c in polynomial.values()) == 8
    ctx = flint.fmpq_mpoly_ctx.get(('z',))
    polyrow = {i: ctx.from_dict({m: F(str(c)) for m, c in S.Poly(f, z).terms()})
               for i, f in polynomial.items()}
    pt = V.combine(polyrow, E)
    assert not any(P.linearized(pt, pt))
    A.equal({i: c.subs(z, 0) for i, c in polynomial.items()}, symrow(point))
    expected_tangent = {i: 2*c for i, c in symrow(normals[1]).items()}
    L.accumulate(expected_tangent, symrow(point), -8)
    A.equal({i: S.diff(c, z).subs(z, 0) for i, c in polynomial.items()}, expected_tangent)

    # One smooth point identifies the irreducible curve saturation globally.
    sample = {i: S.cancel(c.subs({t: S.Rational(-4, 7), K: S.Rational(64, 49)}))
              for i, c in family.items()}
    _, _, _, _, _, sample_data = linear_data(ratrow(sample), E, lie)
    assert sample_data['T_G_H_dimensions'] == [15, 13, 14]
    g = S.Matrix([[S.I, -S.I, 0, S.Rational(-7, 24), S.Rational(7, 24)],
                  [-8*S.I/7, -4*S.I/7, 0, S.Rational(-1, 6), S.Rational(-1, 3)],
                  [0, 0, 1, 0, 0],
                  [S.Rational(8, 7), S.Rational(-4, 7), 0, -S.I/6, S.I/3],
                  [1, 1, 0, 7*S.I/24, 7*S.I/24]])
    rho = 7/(8*S.sqrt(30))
    radical = S.diag(1, 1, rho, 1, 1)
    total = g*radical
    assert g.T*omega_matrix()*g == omega_matrix() and g.det() == 1
    assert total.T*omega_matrix()*total == omega_matrix()
    assert S.simplify(total.det()-rho) == 0
    target = {i: 240*S.I*c/49 for i, c in SP.curve_row(1, S.Rational(7, 40)).items()}
    A.equal(A.pullback(total, sample, rho), target)
    assert not any(P.linearized(V.combine(SP.curve_row(1, F(7, 40)), E),
                                V.combine(SP.curve_row(1, F(7, 40)), E)))
    sp_record = next(r for r in json.loads(SP.CERTIFICATE.read_text())['families'] if r['curve'] == 1)
    assert sp_record['component'] == 'C15_1_0Sp'

    report.update({'point': O.G.encode(point),
        'point_definition': 'b_star plus boundary_normal[1]',
        'complete_quadratic_obstruction_ideal': list(map(str, quadrics)),
        'actual_curve': {'equation': str(equation),
            'Euler_corrections': A.encode(corrections),
            'all_corrections_in_the_selected_image_complement': True,
            'whole_Euler_row': A.encode(family),
            'entire_Jacobi_zero_mod_equation': True,
            'derivative_in_K_at_origin': -8,
            'normal_coordinates_exactly': ['0', 't', '0'],
            'rational_parameter_t': str(tz), 'rational_parameter_K': str(kz),
            'clearing_multiplier': str(d**4), 'polynomial_degree': 8,
            'entire_polynomial_curve_Jacobi_checked': True,
            'tangent_of_polynomial_curve_at_zero': '2*A1-8*q'},
        'full_completed_ring_uses_actual_curve_and_Nakayama':
            'C[[y1,...,y14,t,a,b]]/(a^2,a*b,b^2,a*t,b*t)',
        'full_local_dimension': 15, 'full_tangent_dimension': 17,
        'full_depth': 14, 'Hilbert_Samuel_multiplicity': 1,
        'unique_reduced_formal_branch_regular_dimension': 15,
        'nilradical': 'square-zero, free rank2 over C[[y1,...,y14]], annihilated by t',
        'associated_primes': ['(a,b)', '(a,b,t)'],
        'reduced_global_component': 'C15_1_0Sp', 'new_global_component_claimed': False,
        'Sp1_identification': {'regular_sample': A.encode(sample),
            'sample_full_ranks': sample_data, 'symplectic_matrix': O.G.matrix_encode(g),
            'radical_multiplier': str(rho), 'matrix': O.G.matrix_encode(total),
            'target_curve': 1, 'target_parameter': '7/40', 'Poisson_scalar': '240*I/49',
            'all_126_Euler_coefficients_checked': True,
            'curve_saturation_identification_uses_irreducibility_and_smooth_sample': True},
        'full_q_stabilizer_classification_claimed': False})
    return report


def second_boundary_point(E, lie):
    """An entire degree-eight curve through a regular point of C15,n^(0,T)."""
    t, s = S.symbols('t s')
    polynomial = {i: S.sympify(c, locals={'t': t}) for i, c in RHO_POLYNOMIAL_COEFFICIENTS.items()}
    denominator = (1-t)**3*(1+t/2)**4
    assert denominator.subs(t, 0) == 1
    assert max(S.degree(c, t) for c in polynomial.values()) == 8
    ctx = flint.fmpq_mpoly_ctx.get(('t',))
    polynomial_row = {i: ctx.from_dict({m: F(str(c)) for m, c in S.Poly(f, t).terms()})
                      for i, f in polynomial.items()}
    tensor = V.combine(polynomial_row, E)
    assert not any(P.linearized(tensor, tensor))
    point = ratrow({i: c.subs(t, 0) for i, c in polynomial.items()})
    expected = dict(O.AFFINE_POINT)
    expected[115] = F(1)
    L.accumulate(expected, {6:F(2),26:F(1),29:F(-1),37:F(3),38:F(1),40:F(3),
                           44:F(1),48:F(-1),71:F(-1),81:F(2),92:F(1)}, F(1))
    assert point == expected
    _, _, _, tangent, normals, report = linear_data(point, E, lie)
    assert report['T_G_H_dimensions'] == [15, 13, 14]
    velocity = ratrow({i: S.diff(c, t).subs(t, 0)-S.diff(denominator, t).subs(t, 0)*point.get(i, 0)
                      for i, c in polynomial.items()})
    assert velocity == normals[0]
    sample = {i: S.cancel(c.subs(t, 3)/denominator.subs(t, 3)) for i, c in polynomial.items()}
    _, _, _, _, _, sample_report = linear_data(ratrow(sample), E, lie)
    assert sample_report['T_G_H_dimensions'] == [15, 13, 14]
    matrix = S.Matrix([[S.Rational(7,5760),S.Rational(50,77),0,S.Rational(-600,7),0],
                       [0,S.Rational(300,77),0,0,0], [0,0,1,0,0],
                       [S.Rational(7,1920),S.Rational(-180,77),0,S.Rational(3960,7),0],
                       [S.Rational(-77,57600),1,0,S.Rational(-300,7),S.Rational(77,300)]])
    assert matrix.T*omega_matrix()*matrix == omega_matrix() and matrix.det() == 1
    target = {i: S.Rational(-132,5)*c for i, c in TM.family(3, S.Rational(7,11)).items()}
    A.equal(A.pullback(matrix, sample, S.Integer(1)), target)
    torus_source = ROOT/'certificates/fivefold_rho_zero_torus.json'
    assert json.loads(torus_source.read_text())['global_axis_saturation_classes_uses_full_normalizer_proof'] == [[0],[2],[1,3]]
    R = S.diag(s,s,1,1/s,1/s)
    contracted = {i: S.cancel(s*s*c) for i, c in A.pullback(R, symrow(point), S.Integer(1)).items()}
    assert all(c.is_polynomial(s) for c in contracted.values())
    limit = {i: c.subs(s, 0) for i, c in contracted.items()}
    base = dict(O.AFFINE_POINT)
    base[115] = F(1)
    A.equal(limit, symrow(base))
    report.update({'point': O.G.encode(point),
        'polynomial_curve_Euler_coefficients': A.encode(polynomial),
        'rational_curve_common_denominator': str(denominator),
        'polynomial_curve_degree': 8, 'entire_Jacobi_identity_checked': True,
        'rational_curve_tangent_is_the_full_normal': True,
        'full_completed_ring_uses_actual_curve_and_full_tangent': 'C[[u1,...,u15]]',
        'unique_reduced_global_component': 'C15,n^(0,T)',
        'conjugacy': {'sample_parameter': 3, 'sample': A.encode(sample),
            'sample_full_ranks': sample_report, 'matrix': O.G.matrix_encode(matrix),
            'target_axis': 3, 'target_parameter': '7/11', 'Poisson_scalar': '-132/5',
            'all_126_Euler_coefficients_checked': True},
        'positive_torus_contraction': A.encode(contracted),
        'positive_torus_limit_is_b_star': True,
        'b_star_p_a_p_open_in_C15n_uses_existing_contractions': True,
        'certified_distinct_global_components_through_b_star_p_a_p_open_at_least': 4,
        'new_global_component_claimed': False})
    return report


def compute():
    E, _, _, lie = O.G.C.C.chart_model()
    base, normals, groups = boundary_groups(E, lie)
    germ = three_normal_germ(base, normals, E, lie)
    regular = second_boundary_point(E, lie)
    dependencies = [Path(__file__), Path(O.__file__), Path(F14.__file__),
                    Path(A.__file__), Path(SP.__file__), Path(TM.__file__), NORMAL_SOURCE,
                    SP.CERTIFICATE, ROOT/'certificates/fivefold_rho_zero_torus.json']
    return {'date': '2026-12-10', 'version': 'v0.52',
        'field': 'Q; Q(i,sqrt(30)) for the Sp1 conjugacy; all complex stabilizer points',
        'source_sha256': {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'boundary_full_groups_and_normal_representation': groups,
        'quartic_weight_point_full_local_ring': germ,
        'second_boundary_point_regular_and_rho_torus_component': regular,
        'finite_jet_extrapolation_used': False,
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
    print('PASS: full boundary groups, nine-normal action, three-normal Sp1 ring, regular rho-torus boundary and four-component passage.')


if __name__ == '__main__':
    main()
