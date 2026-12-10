#!/usr/bin/env python3
"""Exact degree-six initial data of the full nine-normal germ at b_*.

2026-12-10 / v0.52. All 126 intrinsic Euler directions enter the Jacobi
calculation. After the 13 orbit directions and 104 image directions are
separated, exact rational Macaulay reduction computes the complete initial
forms through degree six. K6 is only a necessary initial ideal: it is not
the full tangent-cone ideal or the full completed local ideal.
"""
from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_open as O
import verify_fivefold_qstar_open_local as J

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_boundary_local.json'
P, V, L, F = O.P, O.V, O.L, O.Q
WEIGHTS = (1, 4, 2, 2, 1, 1, 0, 0, -1)
ORDER = 6


def weight(m):
    return sum(a*b for a, b in zip(m, WEIGHTS))


def normal_model():
    E, _, _, lie = O.G.C.C.chart_model()
    base = dict(O.AFFINE_POINT)
    base[115] = F(1)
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
    common = dict(O.NORMAL[6])
    common[50] = F(1)
    assert tangent.add(common, 16)[0]
    normals = [common]
    for relation in derivative.relations:
        if tangent.add(relation, 16+len(normals))[0]:
            normals.append(relation)
    assert len(normals) == 9 and len(tangent) == 22
    _, decomposition = O.compact_rank(
        [P.sparse_column(q) for q in orbit]
        +[P.sparse_column(V.combine(n, E)) for n in normals]
        +[P.sparse_column(E[i]) for i in derivative.selected])
    assert decomposition['rank'] == 126
    return E, base, derivative, normals


def truncated_obstructions(E, derivative, normals):
    ctx = flint.fmpq_mpoly_ctx.get(tuple('x'+str(i) for i in range(9)))
    row = {}
    for x, normal in zip(ctx.gens(), normals):
        L.accumulate(row, normal, x)
    tensors, obstructions, statistics = {1: V.combine(row, E)}, {}, []
    for degree in range(2, ORDER+1):
        raw = {}
        for i in range(1, degree//2+1):
            j = degree-i
            L.accumulate(raw, P.sparse_column(P.linearized(tensors[i], tensors[j])),
                         F(1, 2) if i == j else F(1))
        remainder, lift = J.image_projection(raw, derivative)
        tensors[degree] = V.combine({i: -c for i, c in lift.items()}, E)
        obstructions[degree] = remainder
        statistics.append({'degree': degree, 'rows': len(remainder),
                           'terms': sum(len(p) for p in remainder.values())})
    polynomials = {}
    for rows in obstructions.values():
        L.accumulate(polynomials, rows, 1)
    return polynomials, statistics


def finite_ideal(polynomials):
    """Exact ideal closure in Q[x0,...,x8]/m^7, split by R weights."""
    columns = {}
    for degree in range(2, ORDER+1):
        for sequence in combinations_with_replacement(range(9), degree):
            m = [0]*9
            for j in sequence:
                m[j] += 1
            m = tuple(m)
            columns.setdefault(weight(m), []).append((degree, m))
    for values in columns.values():
        values.sort()
    indices = {w: {key: j for j, key in enumerate(values)}
               for w, values in columns.items()}
    blocks = {}
    for p in polynomials.values():
        row = {(sum(m), tuple(m)): c for m, c in p.to_dict().items()}
        weights = {weight(m) for _, m in row}
        assert len(weights) == 1
        blocks.setdefault(weights.pop(), []).append(row)

    def reduce_blocks(current):
        result = {}
        for w, rows in sorted(current.items()):
            matrix = flint.fmpq_mat(len(rows), len(columns[w]))
            for i, row in enumerate(rows):
                for key, c in row.items():
                    matrix[i, indices[w][key]] = c
            reduced, rank = matrix.rref()
            result[w] = [{columns[w][j]: reduced[i, j]
                          for j in range(len(columns[w])) if reduced[i, j]}
                         for i in range(rank)]
        return result

    blocks = reduce_blocks(blocks)
    ranks = [sum(map(len, blocks.values()))]
    while True:
        enlarged = {w: list(rows) for w, rows in blocks.items()}
        for w, rows in blocks.items():
            for row in rows:
                if min(row)[0] == ORDER:
                    continue
                for j in range(9):
                    product = {}
                    for (degree, m), c in row.items():
                        if degree == ORDER:
                            continue
                        mm = list(m)
                        mm[j] += 1
                        product[degree+1, tuple(mm)] = c
                    enlarged.setdefault(w+WEIGHTS[j], []).append(product)
        blocks = reduce_blocks(enlarged)
        ranks.append(sum(map(len, blocks.values())))
        if ranks[-1] == ranks[-2]:
            break
    assert ranks == [345, 3430, 4598, 4664, 4667, 4667]
    return {min(row): row for rows in blocks.values() for row in rows}, ranks


def extract_initial(pivots, x):
    by_degree, polynomials, ranks, hilbert = {}, [], [], [1, 9]
    for degree in range(2, ORDER+1):
        generated = L.Span()
        for previous_degree, rows in by_degree.items():
            for sequence in combinations_with_replacement(range(9), degree-previous_degree):
                m = [0]*9
                for j in sequence:
                    m[j] += 1
                for row in rows:
                    generated.add({tuple(a+b for a, b in zip(n, m)): c
                                   for n, c in row.items()}, 0)
        generators = []
        for key, row in pivots.items():
            if key[0] != degree:
                continue
            lead = {m: c for (d, m), c in row.items() if d == degree}
            if generated.add(lead, 1)[0]:
                generators.append(lead)
        by_degree[degree] = generators
        ranks.append(len(generated))
        hilbert.append(int(S.binomial(degree+8, 8))-len(generated))
    encoded = {}
    for degree, rows in by_degree.items():
        expressions = [S.expand(sum(S.Rational(str(c))*S.prod(v**e for v, e in zip(x, m))
                                    for m, c in row.items())) for row in rows]
        polynomials.extend(expressions)
        encoded[str(degree)] = list(map(str, expressions))
    assert [len(rows) for rows in by_degree.values()] == [15, 9, 3, 7, 3]
    assert ranks == [15, 116, 427, 1204, 2905]
    assert hilbert == [1, 9, 30, 49, 68, 83, 98]
    return polynomials, encoded, ranks, hilbert


def support_and_hilbert(polynomials, x):
    gb = S.groebner(polynomials, *x, order='grevlex', domain=S.QQ)
    assert len(gb) == 55
    planes = [
        [x[1], x[2], x[3], x[4], x[5], 2*x[6]+x[7]],
        [x[0], x[2], x[3], x[4], x[5], x[8], 2*x[6]-x[7]],
        [x[0], x[1], x[4], x[5], x[8], x[2]-2*x[3], 2*x[6]+x[7]],
    ]
    z = S.symbols('z')

    def intersect(a, b):
        basis = S.groebner([z*f for f in a]+[(1-z)*f for f in b],
                           z, *x, order='lex', domain=S.QQ)
        return [f for f in basis if not f.has(z)]

    radical = intersect(intersect(planes[0], planes[1]), planes[2])
    for plane in planes:
        linear = S.groebner(plane, *x, domain=S.QQ)
        assert all(not linear.reduce(f)[1] for f in polynomials)
    powers = []
    for f in radical:
        for exponent in range(1, 5):
            if not gb.reduce(S.expand(f**exponent))[1]:
                break
        else:
            raise AssertionError('radical power not contained in K6')
        powers.append({'polynomial': str(f), 'power_in_K6': exponent})

    monomials = [tuple(p.LM(order='grevlex').exponents) for p in gb.polys]
    t = S.symbols('t')

    def minimal(monomials):
        result = []
        for m in sorted(set(monomials), key=lambda m: (sum(m), m)):
            if not any(all(a <= b for a, b in zip(n, m)) for n in result):
                result.append(m)
        return tuple(sorted(result))

    @lru_cache(None)
    def numerator(monomials, n):
        if not monomials:
            return S.S.One
        if (0,)*n in monomials:
            return S.S.Zero
        maximum = max(m[-1] for m in monomials)
        answer = 0
        for k in range(maximum):
            section = minimal([m[:-1] for m in monomials if m[-1] <= k])
            answer += (1-t)*t**k*numerator(section, n-1)
        section = minimal([m[:-1] for m in monomials])
        answer += t**maximum*numerator(section, n-1)
        return S.expand(answer)

    reduced_numerator = S.cancel(numerator(minimal(monomials), 9)/(1-t)**6)
    expected = 1+6*t+6*t**2-15*t**3+2*t**4-4*t**5+4*t**6+t**7
    assert S.expand(reduced_numerator-expected) == 0
    assert reduced_numerator.subs(t, 1) == 1
    return {'grevlex_basis_size': len(gb),
            'radical_linear_prime_ideals': [list(map(str, plane)) for plane in planes],
            'radical_generator_power_certificates': powers,
            'support_dimensions': [3, 2, 2], 'Krull_dimension': 3,
            'Hilbert_series_numerator_over_one_minus_t_cubed': str(expected),
            'highest_dimensional_degree': 1}


def compute():
    E, base, derivative, normals = normal_model()
    polynomials, statistics = truncated_obstructions(E, derivative, normals)
    pivots, closure_ranks = finite_ideal(polynomials)
    x = S.symbols('x0:9')
    initial, generators, ranks, hilbert = extract_initial(pivots, x)
    dependencies = [Path(__file__), Path(O.__file__), Path(J.__file__)]
    return {
        'date': '2026-12-10', 'version': '0.52', 'field': 'Q',
        'source_sha256': {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest()
                          for p in dependencies},
        'base_Euler': O.G.encode(base), 'normal_Euler_basis': list(map(O.G.encode, normals)),
        'full_derivative_rank': 104, 'H_orbit_dimension': 13,
        'full_tangent_dimension': 22, 'orbit_normal_image_rank': 126,
        'normal_R_weights': list(WEIGHTS), 'jet_order': ORDER,
        'Kuranishi_recurrence_statistics': statistics,
        'finite_ideal_closure_ranks': closure_ranks,
        'minimal_initial_generators_by_degree': generators,
        'minimal_initial_generator_counts': [15, 9, 3, 7, 3],
        'initial_degree_ranks': ranks, 'Hilbert_function_through_degree_six': hilbert,
        'K6_geometry': support_and_hilbert(initial, x),
        'full_local_transverse_dimension_by_existing_geometric_proof': 2,
        'scope': 'all initial forms of the full nine-normal ideal through degree six',
        'K6_equals_full_initial_or_completed_ideal_claimed': False,
        'full_local_branch_exhaustion_claimed': False,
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
    print('PASS: full nine-normal degree-six initial data; 37 generators, '
          'Hilbert 1,9,30,49,68,83,98; radical P3 union A2 union B2; '
          'K6 dimension3 and top degree1; no full-ideal equality claimed.')


if __name__ == '__main__':
    main()
