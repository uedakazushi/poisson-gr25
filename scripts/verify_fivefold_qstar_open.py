#!/usr/bin/env python3
"""A full local dimension bound at the nonempty qstar positive-chart witness.

Version 0.49, 2026-12-10. The point x8=1 of the full 137-equation positive
model is conjugated in all 126 Euler coordinates to a simple affine tensor.
All 126 Jacobi directions give tangent dimension 22, orbit dimension 12,
and ten transverse tangent parameters. The complete quadratic obstruction
space has fourteen generators. Its reduced support is seven four-planes,
so the FULL Poisson local dimension is at most 16. No decomposition of the
full completed local ring is inferred from the quadratic cone.

The affine tensor is also split by a polynomial coordinate change into a
symplectic plane and a three-dimensional linear Poisson structure. The
rational-center and leaf claims use the manuscript's elementary proof.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_positive as POS
import verify_fivefold_ef_global as G

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_open.json'
P, V, L, Q = G.P, G.V, G.L, flint.fmpq
OPEN_POINT = {48: Q(-1), 85: Q(1), 103: Q(-1), 111: Q(-1), 125: Q(1)}
AFFINE_POINT = {85: Q(1), 103: Q(-1), 118: Q(1), 121: Q(-1)}
NORMAL = [
    {62: 1, 19: -1, 32: -1},
    {71: 1, 38: -1, 40: 1, 26: 1},
    {84: 1, 79: -2, 54: 1, 34: 1},
    {92: 1, 44: 1, 29: -1, 81: 2},
    {102: 1, 64: Q(-1, 2), 79: Q(-3, 2), 34: Q(1, 2), 97: Q(1, 2)},
    {104: 1, 55: 1, 99: -2, 88: -2},
    {114: 1, 53: 1, 51: -1},
    {115: 1},
    {118: 1, 116: Q(-1, 2), 85: Q(-3, 2)},
    {120: 1, 106: Q(1, 3), 108: -1},
]
NORMAL = [{i: Q(c) for i, c in row.items()} for row in NORMAL]


def compact_rank(columns):
    span, witness = G.rank_witness(columns)
    return span, {key: witness[key] for key in
                  ['rank', 'selected_columns', 'selected_rows', 'nonzero_minor']}


def minimal_monomials(gens):
    """Remove divisibility-redundant monomial generators."""
    result = []
    for mon in sorted(set(gens), key=lambda m: (sum(m), m)):
        if not any(all(a <= b for a, b in zip(old, mon)) for old in result):
            result.append(mon)
    return tuple(result)


def hilbert_numerator(generators):
    """Exact deletion/colon recursion, with denominator (1-t)^10."""
    cache = {}
    def rec(gens):
        gens = minimal_monomials(gens)
        if gens in cache:
            return cache[gens]
        if not gens:
            return {0: 1}
        if not any(gens[0]):
            return {}
        g, rest = gens[-1], gens[:-1]
        left = dict(rec(rest))
        colon = [tuple(max(a-b, 0) for a, b in zip(m, g)) for m in rest]
        for degree, coefficient in rec(colon).items():
            key = degree+sum(g)
            left[key] = left.get(key, 0)-coefficient
            if not left[key]:
                del left[key]
        cache[gens] = left
        return left
    return rec(generators)


def quadratic_obstructions(E, tensor, derivative):
    normals = [V.combine(row, E) for row in NORMAL]
    raw = {}
    for i, j in combinations_with_replacement(range(10), 2):
        remainder, _ = derivative.solve(P.sparse_column(P.linearized(normals[i], normals[j])))
        factor = Q(1, 2) if i == j else Q(1)
        for key, value in remainder.items():
            raw.setdefault(key, {})[i, j] = factor*value
    independent = L.reduced_rows(list(raw.values()))
    n = S.symbols('n0:10')
    calculated = [S.expand(sum(S.Rational(str(c))*n[i]*n[j]
                              for (i, j), c in row.items())) for row in independent]
    expected = [n[0]*n[1], n[0]*n[2], n[0]*n[4],
                4*n[0]*n[5]+4*n[2]**2+n[2]*n[4],
                2*n[0]*n[6]+n[3]*n[4],
                2*n[0]*n[9]-3*n[4]*n[5],
                n[1]*n[2], n[1]*n[3], n[1]*n[6], n[1]*n[8],
                n[3]*(2*n[2]-n[4]), n[5]*(2*n[2]+3*n[4]),
                (4*n[2]+n[4])*n[6]-4*n[3]*n[5],
                (2*n[2]+n[4])*n[8]-2*n[3]*n[9]+2*n[5]*n[6]]
    normalize = lambda f: S.Poly(f, *n).monic().as_expr()
    assert len(calculated) == 14
    assert list(map(normalize, calculated)) == list(map(normalize, expected))

    # The seven inclusions are checked here; the reverse set inclusion is
    # proved by exhaustive cases n1,n0,n2,n4,n3,n5 in the manuscript.
    planes = [
        [n[0], n[2], n[3], n[4], n[6], n[8]],
        [n[0], n[2], n[3], n[5], n[6], n[8]],
        [n[0], n[1], n[3], n[5], n[8], 4*n[2]+n[4]],
        [n[1], n[2], n[4], n[5], n[6], n[9]],
        [n[0], n[1], n[2], n[4], n[5], n[9]],
        [n[0], n[1], n[2], n[3], n[4], n[5]],
        [n[0], n[1], n[2], n[3], n[4], n[6]],
    ]
    for ideal in planes:
        basis = S.groebner(ideal, *n, order='grevlex')
        assert len(basis) == 6 and all(not basis.reduce(f)[1] for f in expected)
    basis = S.groebner(expected, *n, order='grevlex')
    monomials = [tuple(p.LM(order='grevlex').exponents) for p in basis.polys]
    numerator = hilbert_numerator(monomials)
    t = S.Symbol('t')
    num = sum(c*t**d for d, c in numerator.items())
    reduced = S.cancel(num/(1-t)**6)
    assert reduced.is_polynomial(t) and reduced.subs(t, 1) == 11
    assert S.rem(num, (1-t)**7, t) != 0
    # Independent monomial dimension check by all subsets of the ten variables.
    independent_sizes = [mask.bit_count() for mask in range(1 << 10)
                         if all(any(e and not (mask & (1 << i)) for i, e in enumerate(m))
                                for m in monomials)]
    assert max(independent_sizes) == 4
    return {
        'normal_Euler_basis': list(map(G.encode, NORMAL)),
        'complete_quadratic_obstruction_generators': list(map(str, expected)),
        'quadratic_obstruction_space_dimension': 14,
        'reduced_support_linear_prime_ideals': [list(map(str, ideal)) for ideal in planes],
        'all_seven_linear_prime_codimensions': [6]*7,
        'reverse_reduced_support_inclusion': 'exhaustive algebraic case proof in prop:fivefold-qstar-open-quadratic-cone',
        'Groebner_basis_over_Q': list(map(str, basis)),
        'Groebner_leading_monomials': [list(m) for m in monomials],
        'Hilbert_numerator_denominator_power_10': str(S.expand(num)),
        'Hilbert_numerator_denominator_power_4': str(S.expand(reduced)),
        'quadratic_cone_dimension': 4,
        'quadratic_cone_degree': 11,
        'full_local_dimension_upper_bound': 16,
        'bound_uses_orbit_dimension_12_and_initial_ideal_inclusion': True,
        'full_tangent_cone_or_primary_decomposition_claimed': False,
    }


def affine_geometry(tensor):
    # Same polynomial Poisson bracket implementation as the full Euler check.
    def bracket(f, g):
        answer = {}
        for i in range(5):
            for j in range(5):
                answer = P.add(answer, P.mul(P.mul(P.diff(f, i), P.entry(tensor, i, j)), P.diff(g, j)))
        return answer
    a, b, c, d, e = [P.variable(i) for i in range(5)]
    A = P.add(a, P.mul(d, e))
    B = P.add(b, P.mul(e, e), Q(1, 2))
    coordinates = [A, B, c, d, e]
    expected = {(0, 1): P.add({}, B, -2), (0, 2): P.add({}, c, -2), (3, 4): {P.Z: Q(1)}}
    for i in range(5):
        for j in range(i+1, 5):
            assert bracket(coordinates[i], coordinates[j]) == expected.get((i, j), {})
    # The inverse A,B,c,d,e -> a=A-de, b=B-e^2/2,c,d,e is polynomial.
    return {'polynomial_coordinates': ['A=a+d*e', 'B=b+e^2/2', 'c', 'd', 'e'],
            'polynomial_inverse': ['a=A-d*e', 'b=B-e^2/2', 'c', 'd', 'e'],
            'only_nonzero_brackets': ['{A,B}=-2*B', '{A,c}=-2*c', '{d,e}=1'],
            'all_ten_coordinate_brackets_checked': True,
            'rank_two_locus_reduced_ideal': ['B', 'c'],
            'rational_center_by_manuscript_derivation_argument': 'C(B/c)',
            'four_dimensional_affine_leaves': 'fixed [B:c] in P1 with (B,c) != (0,0), isomorphic to A3 x Gm',
            'two_dimensional_affine_leaves': 'B=c=0, A fixed, coordinates d,e',
            'scope': 'the conjugated affine chart, not all projective-boundary leaves'}


def compute():
    _, model = POS.reconstruct()
    point = [Q(0)]*29
    point[8] = Q(1)
    assert all(not f(*point) for row in model['equations'].values() for f in row)
    actual = {103: Q(-1), 125: Q(1)}
    for i, polynomial in model['coefficients'].items():
        L.accumulate(actual, {i: polynomial(*point)}, 1)
    assert actual == OPEN_POINT
    E, _, _, lie = G.C.C.chart_model()
    g = S.eye(5)
    g[1, 1], g[1, 4], g[4, 1], g[4, 4] = 1, S.Rational(1, 2), -1, S.Rational(1, 2)
    omega = S.zeros(5)
    omega[0, 3] = omega[1, 4] = 1
    omega[3, 0] = omega[4, 1] = -1
    assert g.T*omega*g == omega and g.det() == 1
    G.A.equal(G.A.pullback(g, {i: S.Rational(str(c)) for i, c in OPEN_POINT.items()}, S.Integer(1)), AFFINE_POINT)
    tensor = V.combine(AFFINE_POINT, E)
    assert not any(P.linearized(tensor, tensor))
    derivative, dc = compact_rank([P.sparse_column(P.linearized(tensor, e)) for e in E])
    orbit_columns = [P.sparse_column(P.lie_derivative(f, tensor)) for f in lie]
    orbit, oc = compact_rank(orbit_columns)
    horbit, hc = compact_rank(orbit_columns+[P.sparse_column(tensor)])
    assert (len(derivative), len(orbit), len(horbit)) == (104, 12, 12)
    assert all(not any(P.linearized(tensor, V.combine(row, E))) for row in NORMAL)
    transverse, tc = compact_rank(orbit_columns+[P.sparse_column(V.combine(row, E)) for row in NORMAL])
    assert len(transverse) == 22
    all_directions = orbit_columns+[P.sparse_column(V.combine(row, E)) for row in NORMAL]
    all_directions += [P.sparse_column(E[i]) for i in derivative.selected]
    assert L.rank(all_directions) == 126
    return {
        'version': '0.49', 'date': '2026-12-10',
        'positive_chart_point': {'x8': '1', 'all_other_x_and_all_y': '0', 'Delta_open': '7'},
        'all_137_positive_equations_checked': True,
        'point_Euler': G.encode(OPEN_POINT), 'conjugate_Euler': G.encode(AFFINE_POINT),
        'symplectic_group_matrix': G.matrix_encode(g), 'rho_character': '1',
        'all_126_Euler_conjugacy_coefficients_verified': True,
        'all_126_Jacobi_rank_certificate': dc, 'full_G_orbit_certificate': oc,
        'full_H_orbit_certificate': hc, 'orbit_plus_normal_certificate': tc,
        'full_tangent_dimension': 22,
        'all_126_directions_are_orbit_plus_normal_plus_image': True,
        'quadratic_obstructions': quadratic_obstructions(E, tensor, derivative),
        'affine_geometry': affine_geometry(tensor),
        'scope': 'full local upper bound at this point; not the entire Delta_open locus or qstar',
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    certificate = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(certificate, indent=2)+'\n')
    else:
        assert certificate == json.loads(CERTIFICATE.read_text())
    print('PASS: full126 local dimension at p_open <=16; fourteen quadratic obstructions; seven reduced cone planes; all-Euler conjugacy; polynomial affine splitting.')


if __name__ == '__main__':
    main()
