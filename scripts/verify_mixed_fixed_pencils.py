#!/usr/bin/env python3
"""Two three-dimensional fixed slices: four curves and six points.

The G action is identified with simultaneous congruence of a 2x2 matrix
and a marked vector.  Exact matrix identities give all representatives.
For each curve, polynomial kernel relations prove the generic Jacobi
rank upper bound; explicitly checked maximal minors give its finite
exceptional set.  Every exceptional rank is computed over Q or a
quadratic number field.  No point sampling is used to assert a generic
upper bound or to omit exceptional parameters.

SymPy 1.14 and the repository's exact chart arithmetic are required.
This does not compute the higher local ideals at these representatives.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json

from sympy import Matrix, QQ, RootOf, expand, symbols
from sympy.polys.matrices import DomainMatrix

import polyvectors as P
from verify_bd_components import rational_kernel
from verify_borel_reduction import BWEIGHTS
from verify_mixed_branch_a import conjugate_B, from_B

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_fixed_pencils.json'
T = symbols('t')
R = QQ.poly_ring(T)
t = R.gens[0]

# The two isotropic curves are written globally in affine coordinates.
CURVES = {
    'P_I': ({45: 1, 26: 1, 28: 1}, {69: 1}),
    'R_I': ({45: 1, 67: 1}, {28: 1, 67: -1}),
    'P_J': ({69: 1, 72: 1, 185: 1}, {45: 1}),
    'R_J': ({69: 1, 72: -1}, {53: 1, 72: 1}),
}
POINTS = {
    'S_I_1': {45: 1, 69: 1, 26: 1},
    'S_I_0': {45: 1, 26: 1},
    'T_I': {45: 1, 69: 1, 28: 1, 67: -1},
    'S_J_1': {45: 1, 69: 1, 185: 1},
    'S_J_0': {69: 1, 185: 1},
    'T_J': {45: 1, 69: 1, 53: 1, 72: 1},
}
EXPECTED_POINTS = {
    'S_I_1': (76, 15, 4), 'S_I_0': (89, 13, 2),
    'T_I': (80, 14, 4), 'S_J_1': (75, 15, 4),
    'S_J_0': (82, 13, 4), 'T_J': (74, 14, 4),
}


def decode(p):
    return sum((R(QQ(c))*t**int(e) for e, c in p), R.zero)


def encode(p):
    return [[int(m[0]), str(c)] for m, c in sorted(p.items())]


def row_key(r):
    return int(r[0]), tuple(r[1])


def add_rows(a, b, coefficient=1):
    out = a.copy()
    for i, c in b.items():
        z = out.get(i, 0)+coefficient*c
        if z:
            out[i] = z
        elif i in out:
            del out[i]
    return out


def data_row(model, matrix, ell):
    a, b, c, d = matrix[0][0], matrix[0][1], matrix[1][0], matrix[1][1]
    if model == 'I':
        return {23: -ell[0], 45: ell[1], 26: a, 28: b, 67: c, 69: d}
    return {45: a, 53: b, 72: -c, 185: d, 69: ell[0], 143: -ell[1]}


def group_lift(model, A, alpha=1, beta=1):
    """A five-dimensional matrix inducing (M,l)->(alpha A M A^t,beta A l)."""
    A = Matrix(A)
    g = Matrix.eye(5)
    if model == 'I':
        g[1, 1] = alpha
        g[3, 3] = F(1, 1)/beta
        block = A.inv().T
        inds = [2, 4]
    else:
        g[1, 1] = beta
        g[3, 3] = F(1, 1)/alpha
        block = A
        inds = [0, 2]
    for i in range(2):
        for j in range(2):
            g[inds[i], inds[j]] = block[i, j]
    return [[F(x) for x in row] for row in g.tolist()]


def verify_matrix_model():
    # Compare all six coefficient basis vectors under generators of GL2
    # and the two independent scalar actions.  Unipotent conjugation has
    # degree at most four; five exact values prove each polynomial identity.
    bases = []
    for k in range(6):
        M = [[int(k == 0), int(k == 1)], [int(k == 2), int(k == 3)]]
        ell = [int(k == 4), int(k == 5)]
        bases.append((M, ell))
    count = 0
    for model in ['I', 'J']:
        columns = [P.sparse_column(from_B(data_row(model, M, ell))) for M, ell in bases]
        assert rational_kernel(columns)[0] == 6
        for upper in [False, True]:
            for parameter in [0, 1, -1, 2, -2]:
                A = [[1, parameter], [0, 1]] if upper else [[1, 0], [parameter, 1]]
                g = group_lift(model, A)
                gi = [[F(x) for x in row] for row in Matrix(g).inv().tolist()]
                for M, ell in bases:
                    actual = conjugate_B(data_row(model, M, ell), g, gi)
                    image = Matrix(A)*Matrix(M)*Matrix(A).T
                    marker = Matrix(A)*Matrix(ell)
                    expected = from_B(data_row(model, image.tolist(), list(marker)))
                    assert actual == expected
                    count += 1
        # Characters of the diagonal generators are checked directly on
        # the six wedge monomials; no generic assertion rests on samples.
        aa, dd, alpha, beta = symbols('a d alpha beta', nonzero=True)
        if model == 'I':
            diagonal = [1, alpha, 1/aa, 1/beta, 1/dd]
        else:
            diagonal = [aa, beta, dd, 1/alpha, 1]
        for M, ell in bases:
            brow = data_row(model, M, ell)
            A = Matrix.diag(aa, dd)
            expected = data_row(model, (alpha*A*Matrix(M)*A.T).tolist(),
                                list(beta*A*Matrix(ell)))
            for i, coefficient in brow.items():
                w = BWEIGHTS[i]
                character = 1
                for z, exponent in zip(diagonal, w):
                    character *= z**exponent
                assert expand(character*coefficient-expected[i]) == 0
    # Universal congruence identities used in the representative proof.
    A, B, C, D = symbols('A B C D')
    M = Matrix([[A, B], [C, D]])
    s, delta = B-C, A*D-B*C
    K = Matrix([[s, 0], [-C, A]])
    expected = Matrix([[A*s*s, A*s*s], [0, A*delta]])
    assert all(expand(x) == 0 for x in K*M*K.T-expected)
    symmetric = Matrix([[A, C], [C, D]])
    K0 = Matrix([[A, 0], [-C, A]])
    assert all(expand(x) == 0 for x in
               K0*symmetric*K0.T-Matrix.diag(A**3, A*(A*D-C*C)))
    isotropic = Matrix([[0, B], [C, D]])
    K1 = Matrix([[B+C, 0], [-D, B+C]])
    assert all(expand(x) == 0 for x in
               K1*isotropic*K1.T-(B+C)**2*Matrix([[0, B], [C, 0]]))
    K2 = Matrix.diag(D, B)
    special = Matrix([[0, B], [-B, D]])
    assert all(expand(x) == 0 for x in
               K2*special*K2.T-D*B**2*Matrix([[0, 1], [-1, 1]]))
    x, y, z = symbols('x y z')
    transform = Matrix([[1, x], [0, 1]])
    assert transform*Matrix([-x, 1]) == Matrix([0, 1])
    assert transform*Matrix([[z, y], [0, 1]])*transform.T == Matrix(
        [[z+x*(x+y), x+y], [x, 1]])
    # All matrix normal forms have a nonzero marked vector.  In the two
    # input slices the bottom-right entry after this normalization is 1,
    # excluding the zero matrix and the purely alternating exceptional form.
    return count


def combine_columns(columns, row):
    out = [{} for _ in next(iter(columns.values()))]
    for i, coefficient in row.items():
        i = int(i)
        for j, col in enumerate(columns[i]):
            out[j] = P.add(out[j], col, coefficient)
    return out


def determinant_polynomial(c0, c1, rows, cols):
    rows = list(map(row_key, rows))
    n = len(rows)
    assert len(cols) == n
    if not n:
        return R.one
    matrix = [[R(c0[j].get(r, 0))+t*R(c1[j].get(r, 0)) for j in cols] for r in rows]
    return DomainMatrix(matrix, (n, n), R).det()


def verify_rank_block(c0, c1, block, indices):
    selected = set(block['basis_columns'])
    assert len(selected) == block['rank'] and selected <= set(indices)
    free = set(indices)-selected
    assert len(block['kernel']) == len(free)
    seen = set()
    for relation in block['kernel']:
        relation = {int(i): decode(poly) for i, poly in relation.items()}
        outside = set(relation)-selected
        assert len(outside) == 1 and outside <= free
        i = next(iter(outside))
        assert i not in seen and relation[i]
        seen.add(i)
        residual = {}
        for j, coefficient in relation.items():
            for r in c0[j].keys() | c1[j].keys():
                entry = R(c0[j].get(r, 0))+t*R(c1[j].get(r, 0))
                value = residual.get(r, R.zero)+coefficient*entry
                if value:
                    residual[r] = value
                elif r in residual:
                    del residual[r]
        assert not residual
    assert seen == free
    common = R.zero
    for minor in block['minors']:
        assert len(minor['columns']) == block['rank']
        assert set(minor['columns']) <= set(indices)
        value = determinant_polynomial(c0, c1, minor['rows'], minor['columns'])
        assert value == decode(minor['polynomial']) and value
        common = common.gcd(value)
    assert common.monic() == decode(block['minor_gcd'])
    return common.monic()


def rank_at_factor(c0, c1, indices, polynomial):
    if polynomial.degree() == 1:
        field = QQ
        value = -polynomial.get((0,), QQ.zero)/polynomial[(1,)]
    else:
        root = RootOf(R.to_sympy(polynomial), 0)
        field = QQ.algebraic_field(root)
        value = field.from_sympy(root)
    pivots = {}
    for j in indices:
        vector = {r: field(c0[j].get(r, 0))+value*field(c1[j].get(r, 0))
                  for r in c0[j].keys() | c1[j].keys()}
        vector = {r: a for r, a in vector.items() if a}
        while vector:
            r = min(vector)
            if r not in pivots:
                a = vector[r]
                pivots[r] = {s: c/a for s, c in vector.items()}
                break
            a = vector[r]
            for s, c in pivots[r].items():
                v = vector.get(s, field.zero)-a*c
                if v:
                    vector[s] = v
                elif s in vector:
                    del vector[s]
    return len(pivots)


def verify_pencil(doc, jacobi_columns, orbit_columns):
    c0 = combine_columns(jacobi_columns, doc['base'])
    c1 = combine_columns(jacobi_columns, doc['direction'])
    o0 = combine_columns(orbit_columns, doc['base'])
    o1 = combine_columns(orbit_columns, doc['direction'])
    inputs, row_support, factors = set(), set(), {}
    for block in doc['jacobi_blocks']:
        inds = block['input_indices']
        assert not (inputs & set(inds))
        inputs.update(inds)
        rows = set().union(*(c0[j].keys() | c1[j].keys() for j in inds))
        assert not rows & row_support
        row_support.update(rows)
        common = verify_rank_block(c0, c1, block, inds)
        for f, _ in common.factor_list()[1]:
            factors[str(f.monic())] = f.monic()
    assert inputs == set(range(276))
    orbit_gcd = verify_rank_block(o0, o1, doc['orbit'], list(range(25)))
    for f, _ in orbit_gcd.factor_list()[1]:
        factors[str(f.monic())] = f.monic()
    generic_rank = sum(block['rank'] for block in doc['jacobi_blocks'])
    generic_orbit = doc['orbit']['rank']
    exceptions = []
    for f in sorted(factors.values(), key=lambda p: (p.degree(), str(p))):
        rank = 0
        for block in doc['jacobi_blocks']:
            common = decode(block['minor_gcd'])
            rank += (rank_at_factor(c0, c1, block['input_indices'], f)
                     if not (common % f) else block['rank'])
        orbit = (rank_at_factor(o0, o1, list(range(25)), f)
                 if not (orbit_gcd % f) else generic_orbit)
        if rank != generic_rank or orbit != generic_orbit:
            exceptions.append({'factor': encode(f), 'tangent': 252-rank, 'orbit': orbit})
    return {'generic_tangent': 252-generic_rank, 'generic_orbit': generic_orbit,
            'exceptions': exceptions}


def point_profile(row):
    q = from_B(row)
    assert not any(P.linearized(q, q))
    columns = [P.sparse_column(P.linearized(q, v)) for v in P.B]
    rank = rational_kernel(columns)[0]
    orbit = [P.sparse_column(P.lie_derivative(v, q)) for v in P.vectors]
    g = rational_kernel(orbit)[0]
    h = rational_kernel(orbit+[P.sparse_column(q)])[0]
    assert g == h
    assert not P.bivector_pfaffian(q)
    pf4 = [P.polynomial_pfaffian([[P.entry(q, i, j) for j in inds] for i in inds])
           for inds in combinations(range(6), 4)]
    poisson_rank = 4 if any(pf4) else 2
    return {'tangent': 252-rank, 'orbit': g, 'normal': 252-rank-g,
            'Poisson_rank': poisson_rank}


def curve_pfaffian_gcd(base, direction):
    a, b = from_B(base), from_B(direction)
    assert all(not any(P.linearized(x, y)) for x, y in [(a, a), (a, b), (b, b)])
    q = [{m: R(p.get(m, 0))+t*R(r.get(m, 0)) for m in p.keys() | r.keys()
          if R(p.get(m, 0))+t*R(r.get(m, 0))} for p, r in zip(a, b)]
    assert not P.bivector_pfaffian(q)
    common = R.zero
    for inds in combinations(range(6), 4):
        pf = P.polynomial_pfaffian([[P.entry(q, i, j) for j in inds] for i in inds])
        for c in pf.values():
            common = common.gcd(c)
    assert common
    return common.monic()


def changed_factor(f, kind):
    if kind == 'I':
        numerator, denominator = R.one-t, t
    else:
        numerator, denominator = t, R.one-t
    n = f.degree()
    out = sum((R(c)*numerator**m[0]*denominator**(n-m[0])
               for m, c in f.items()), R.zero)
    return out.monic()


def compute(witness):
    matrix_checks = verify_matrix_model()
    needed = set()
    for doc in witness['pencils'].values():
        needed.update(map(int, doc['base']))
        needed.update(map(int, doc['direction']))
    jacobi = {i: [P.sparse_column(P.linearized(P.B[i], v)) for v in P.B] for i in needed}
    orbit = {i: [P.sparse_column(P.lie_derivative(v, P.B[i])) for v in P.vectors]
             +[P.sparse_column(P.B[i])] for i in needed}
    # This one cocharacter makes every listed vector homogeneous of weight
    # -1; the scalar direction therefore belongs to its G orbit everywhere.
    h = [0, -1, 0, 1, 0]
    for i in needed | set().union(*(set(row) for row in POINTS.values())):
        assert sum(a*b for a, b in zip(BWEIGHTS[i], h)) == -1
    profiles = {}
    for name, doc in witness['pencils'].items():
        profiles[name] = verify_pencil(doc, jacobi, orbit)
    # The certificate's old isotropic charts use r_I(v)=B45+B28+vB67
    # and r_J(v)=B69-vB53+B72.  Independent scaling of M and ell gives
    # v=(1-s)/s and v=s/(1-s), respectively.  The missing points are
    # explicitly checked below; v=-1 maps to no finite s.
    public = {}
    for name in ['P_I', 'P_J']:
        public[name] = profiles[name]
    endpoints = {'R_I': point_profile({45: 1, 67: 1}),
                 'R_J': point_profile({69: 1, 53: 1})}
    for name, kind, endpoint in [('R_I', 'I', 0), ('R_J', 'J', 1)]:
        profile = profiles[name]
        exceptions = []
        for item in profile['exceptions']:
            f = changed_factor(decode(item['factor']), kind)
            if f.degree() > 0:
                exceptions.append({**item, 'factor': encode(f)})
        p = endpoints[name]
        exceptions.append({'factor': encode(t-R(endpoint)), 'tangent': p['tangent'], 'orbit': p['orbit']})
        public[name] = {**profile, 'exceptions': sorted(exceptions, key=lambda e: str(e['factor']))}
    points = {name: point_profile(row) for name, row in POINTS.items()}
    for name, p in points.items():
        assert (p['tangent'], p['orbit'], p['Poisson_rank']) == EXPECTED_POINTS[name]
    for name, (base, direction) in CURVES.items():
        gcd = curve_pfaffian_gcd(base, direction)
        public[name]['rank_two_polynomial'] = encode(gcd)
        value = from_B(add_rows(base, direction, 2))
        columns = [P.sparse_column(P.lie_derivative(v, value)) for v in P.vectors]
        columns.append(P.sparse_column(from_B(direction)))
        family_rank = rational_kernel(columns)[0]
        expected = public[name]['generic_orbit']+1
        assert family_rank == expected
        public[name]['orbit_plus_curve_rank_at_parameter_2'] = family_rank
        public[name]['generic_normal_dimension'] = public[name]['generic_tangent']-public[name]['generic_orbit']
    return {'field': 'Q; one irreducible quadratic field for R_I',
            'matrix_coefficient_checks': matrix_checks,
            'curve_profiles': public, 'finite_points': points,
            'all_nonzero_points_in_two_fixed_A3_captured': 'matrix normal-form proof in manuscript',
            'full_G_orbit_equivalence_between_representatives_classified': False,
            'higher_local_Poisson_ideals_classified': False}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    witness = json.loads(CERTIFICATE.read_text())
    summary = compute(witness)
    if args.write_certificate:
        witness['verified_summary'] = summary
        CERTIFICATE.write_text(json.dumps(witness, ensure_ascii=False, separators=(',', ':'))+'\n')
    else:
        assert summary == witness['verified_summary']
    print('PASS: two fixed A3 slices covered by four affine curves and six points; '
          'all parameter-dependent Jacobi/orbit ranks and rank-two loci checked exactly')
