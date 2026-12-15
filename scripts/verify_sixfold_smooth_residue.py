#!/usr/bin/env python3
"""Smooth hyperplane flags for all generically symplectic lc divisors on Gr(2,5).

Use the certified Pfaffians for screening; reconstruct the full family on
every surviving flag. Linear saturation on the fivefold is checked by exact
rank and explicit Weyl moves. Solve the full extension scheme at L'.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json

import sympy as S
import polyvectors as P
import verify_mixed_pj_seventh_local as L
import verify_sixfold_cut_criterion as C
import verify_sixfold_t2_triple as T
import verify_sixfold_torus_nonroot as N
from verify_intrinsic_orbit_action import pullback
from verify_fivefold_lprime_stabilizers import canonical_row

ROOT = Path(C.__file__).resolve().parents[1]
CERT = ROOT / 'certificates' / 'sixfold_smooth_residue.json'
X = N.X
PAIRS = P.plucker_pairs
FIVE = [19, 45, 52, 62, 77, 82, 93, 95]


def load(name):
    return json.loads((ROOT / 'certificates' / ('sixfold_'+name+'.json')).read_text())


def span(cols):
    h = L.Span()
    for i, col in enumerate(cols):
        h.add(col, i)
    return h


def monomial(indices):
    t = {P.Z: 1}
    for i in indices:
        t = P.mul(t, P.plucker[i])
    return t


def pfaffians():
    yield 'cycle', 5, str(N.x0*N.U*N.x5*N.W)
    for block in load('torus_nonroot')['cases'].values():
        for row in block['reps']:
            if row['pfaffian'] != '0':
                yield row['key'], 4, row['pfaffian']
    for n, item in load('t2_pair').items():
        for chars, group in item['rows'].items():
            for r in group.get('standard', []):
                if r['pfaffian'] != '0' and r['order'] != '2103':
                    yield 'pair'+n+chars+r['order'], 3, r['pfaffian']
    for n, item in load('t2_triple')['planes'].items():
        for r in item['ordinary']:
            if r['rank'] == 6:
                yield n+'_'+str(r['index']), 3, r['pfaffian']
        if 'special' in item:
            yield n+'_special', 3, item['special']['pfaffian']
    root = load('torus_one_root')
    for n, direction in [('4', '-1'), ('8', '1')]:
        for j, row in enumerate(root[n][direction]['pairs'][:2]):
            yield 'root'+n+'_'+str(j), 3, row['witness']['pfaffian']
    yield '311', 3, str((N.W*N.x3-N.V*N.x5)*(-N.W*N.x4+N.V*N.x0))


def screen():
    h = span(monomial(I) for I in combinations_with_replacement(range(10), 4))
    l = span(P.plucker)
    assert len(l) == 10 and len(h) == 490
    result = {}
    for name, s, pf in pfaffians():
        p = S.sympify(pf)
        p = p.subs({z: 17 for z in p.free_symbols-set(X)})
        poly = S.Poly(p, *X, domain=S.QQ).clear_denoms(convert=True)[1]
        def terms(f):
            return {m: int(c) for m, c in f.terms()}
        assert not poly.is_zero
        at_boundary = not h.solve(terms(poly))[0]
        factors = poly.factor_list()[1]
        assert len(factors)+at_boundary == s, name
        ranks = [2] if at_boundary else []
        smooth = []
        for f, exponent in factors:
            assert exponent == 1
            rem, coeff = l.solve(terms(f))
            if rem:
                continue
            m = S.zeros(5)
            for i, value in coeff.items():
                a, b = PAIRS[i]
                m[a, b] = S.Rational(str(value))
                m[b, a] = -m[a, b]
            ranks.append(m.rank())
            if ranks[-1] == 4:
                smooth.append(str(f.as_expr()))
        result[name] = dict(linear_ranks=sorted(ranks), smooth=smooth,
                            factors=s, at_boundary=at_boundary)
    assert len(result) == 41
    assert {k: len(v['smooth']) for k,v in result.items() if v['smooth']} == {
        'D0': 1, 'D2': 1, '12_1': 2, '12_3': 2,
        '14_8': 1, '14_10': 1, '14_18': 1, '14_20': 1, '14_special': 1}
    return result



def generators(n, linear):
    # Pull back via a monomial matrix taking the marked form to p03+p14.
    (i, j, c), (k, l, b) = linear
    index = [i, k, 10-i-j-k-l, j, l]
    scale = [1]*5
    scale[i], scale[k] = Q(1, c), Q(1, b)

    def unit(i, j):
        w = P.vf(index.index(i), index.index(j))
        return [P.add({}, f, Q(scale[j], scale[i])) for f in w]

    pairs = list(combinations(range(4), 2))
    roots = [P.wedge(unit(i, j), unit(j, i)) for i, j in pairs]
    h = [P.badd(unit(i, i), unit(4, 4), -1) for i in range(4)]
    if n == 4:
        extra = N.DEFS['D']
    else:
        a, b = T.D[n]
        c = T.neg(T.plus(a, b))
        extra = sum((T.defs(w) for w in [a, b, c, T.neg(a), T.neg(b), T.neg(c)]), [])
    return (roots + [P.wedge(h[i], h[j]) for i, j in pairs]
            + [P.wedge(unit(i, j), unit(k, l)) for i, j, k, l in extra])


def flags():
    for r in load('torus_nonroot')['cases']['D']['reps']:
        if r['key'] in ['D0', 'D2']:
            values = N.sign(list(map(int, r['order'])))+r['cartan']+r['pair']
            yield 4, r['key'], values, [(2, 3, 1), (0, 1, -2)]
    obj = load('t2_triple')['planes']
    for n, indices in [(12, [1, 3]), (14, [8, 10, 18, 20, 'special'])]:
        for i in indices:
            if i == 'special':
                coeff = T.spec(1, 1)
            else:
                coeff = next(r['coefficients'] for r in obj[str(n)]['ordinary'] if r['index'] == i)
            if n == 12:
                yield n, '12_'+str(i)+'a', coeff, [(0, 2, 2), (1, 3, -1)]
                yield n, '12_'+str(i)+'b', coeff, [(0, 3, 1), (1, 4, 2)]
            else:
                c = {8: 4, 10: 2, 18: 4, 20: 2, 'special': 1}[i]
                yield n, '14_'+str(i), coeff, [(2, 4, 1), (0, 1, -c)]


def restricted(v):
    return P.sparse_column([C.substitute(f, 1) for f in v])


@lru_cache(None)
def five_basis():
    return span(restricted(C.euler(i)) for i in range(126))


def restrictions():
    for n, key, coeff, linear in flags():
        basis = generators(n, linear)
        assert len(basis) == len(coeff)
        v = S.Matrix(list(map(S.sympify, coeff)))
        pars = sorted(v.free_symbols, key=str)
        coefficients = [v.subs({x: 0 for x in pars})]+[v.diff(x) for x in pars]
        assert v == sum((c*x for c, x in zip(coefficients[1:], pars)), coefficients[0])
        rows = []
        for c in coefficients:
            p = C.combine((Q(str(a)), q) for a, q in zip(c, basis))
            rem, r = five_basis().solve(restricted(p))
            assert not rem
            rows.append({i: S.Rational(str(a)) for i, a in r.items()})
        yield key, linear, pars, rows


def target_models():
    u, v, w, t = S.symbols('u v w t')
    cartan = S.Matrix([[1, 2, 1], [0, -2, 0], [0, -4, -2], [-1, -2, -1],
                       [-2, -4, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2]])
    for k, j in [(0, 2), (1, 0), (4, 3), (7, 4)]:
        y = cartan*S.Matrix([u, v, w])
        y[j] += t
        yield 'L'+str(k), FIVE, y.jacobian([u, v, w, t])
    skew = [11, 19, 21, 45, 52, 62, 77, 82, 90, 93, 95]
    for name, y in [
        ('K3', [-u, w, u, -v, -2*v-w, -w, -w, -v-w, 0, v, w]),
        ('K6', [-2*u, w, u, -2*v+2*w, -2*v-w, -w, -w, -2*v+w, 0, v, w])]:
        yield name, skew, S.Matrix(y).jacobian([u, v, w])
    for name, i, y in [
        ('Sp1', 29, [-u, -u, 2*u-v, u, v-2*u, -v, u, 4*u+v, w]),
        ('Sp2', 29, [u, u, -2*u-v, -u, 2*u+v, -v, 3*u, 4*u+v, w]),
        ('Sp3', 78, [0, 3*u, -2*u-v, 0, v, -2*u-v, u, v, w])]:
        yield name, FIVE+[i], S.Matrix(y).jacobian([u, v, w])


def weyl():
    w = S.eye(5)[[0, 4, 2, 3, 1], :]
    w[4, 1] = -1
    a = S.eye(5)[[1, 0, 2, 4, 3], :]
    for j in range(4):
        g = (a*w)**j
        yield 'r'+str(j), g
        yield 'f'+str(j), g*w


TARGETS = {
    'D0': 'L0', 'D2': 'L4',
    '12_1a': 'K6', '12_1b': 'K6', '12_3a': 'K3', '12_3b': 'K3',
    '14_8': 'L1', '14_10': 'L7', '14_18': 'Sp2', '14_20': 'Sp1',
    '14_special': 'Sp3'}


def assign(key, linear, pars, rows):
    name = TARGETS[key]
    _, ids, h = next(r for r in target_models() if r[0] == name)
    for label, g in weyl():
        moved = [pullback(5, g, r) for r in rows]
        if any(set(r)-set(ids) for r in moved):
            continue
        b = S.Matrix([[r.get(i, 0) for r in moved] for i in ids])
        if h.row_join(b).rank() != h.rank():
            continue
        assert b.rank() == len(rows)
        if name[0] == 'L':
            expanded = b
        else:
            # Scale the radical e2: the Euler character is occurrences minus two.
            weights = [sum(2 in PAIRS[j] for j in C.CHOICES[i])-2 for i in ids]
            expanded = b.row_join(S.diag(*weights)*b)
            used = {weights[j] for j in range(len(ids)) if any(b[j, :])}
            assert 0 in used and len(used) == 2
            assert (S.diag(*weights)*h).rank() == 1
            assert h.row_join(expanded).rank() == h.rank()
        assert expanded.rank() == (2 if key in ('14_8','14_10') else h.rank())
        assert h.rank() == (4 if name[0] == 'L' else 3)
        return dict(target=name, linear=list(map(list, linear)), weyl=label, pars=list(map(str, pars)),
                    restrictions=[C.row_string(r) for r in rows],
                    rank=b.rank(), rank_with_radical=expanded.rank())
    raise AssertionError(key)



def exchange():
    """An automorphism interchanges the two smooth flags in each row 12."""
    def swap(b):
        g = [5, 4, 3, 2, 1, 0]
        def entry(i, j):
            return {tuple(reversed(m)): (-1)**(i+j+sum(m[1::2]))*v
                    for m, v in P.entry(b, g[i], g[j]).items()}
        return [entry(i, j) for i, j in P.pairs]

    checked = []
    for n, key, coeff, _ in flags():
        if n != 12 or not key.endswith('a'):
            continue
        # Identity change of basis, before the moves to p03+p14.
        basis = generators(n, [(0, 3, 1), (1, 4, 1)])
        v = S.Matrix(list(map(S.sympify, coeff)))
        t, = v.free_symbols
        for vec in [v.subs(t, 0), v.diff(t)]:
            b = C.combine((Q(str(a)), q) for a, q in zip(vec, basis))
            assert not any(P.badd(b, swap(b), 1))
        checked.append(key[:-1])
    assert checked == ['12_1', '12_3']
    return checked


def axis13():
    from verify_sixfold_torus_multiroot import div, ham, null, lin
    import verify_sixfold_axis_linear as A

    # For two components the only possible degree split is (1,4).
    # Axis 5 is excluded, axis 9 admits only rank-two forms.
    reps = load('axis_linear')['representatives']
    assert len(A.ROWS) == len(reps) == 11
    ranks = []
    for j, ((i, form, chart, v), r) in enumerate(zip(A.ROWS, reps)):
        assert [j, i, form, chart, v] == [r[k] for k in
            ['number', 'axis', 'section', 'chart', 'coefficients']]
        assert i in [13, 20]
        m = S.zeros(5)
        for k in range(0, len(form), 2):
            a, b = map(int, form[k:k+2])
            m[a, b], m[b, a] = 1, -1
        ranks.append(m.rank())
    assert ranks == [2]*10+[4]

    # Invariant wedge basis, then the linear modular system with the
    # inhomogeneous coordinate last.
    a = [-2, -1, 0, 1, 2]
    weights = [a[i]-a[j] for i, j in P.labels]
    b = [x for x, (j, k) in zip(P.B, P.gpairs) if weights[j]+weights[k] == 0]
    selected = P.rank_columns(list(map(P.sparse_column, b)), keep_certificate=True)[1]
    v = [b[j] for j in selected]
    assert len(v) == L.rank(list(map(P.sparse_column, b))) == 32
    H = [{} for _ in range(6)]
    for j, w in enumerate(a):
        H = P.badd(H, P.vf(j, j), w)
    f = P.add(P.plucker[3], P.plucker[5])
    cols = [P.sparse_column([P.add(P.mul(f, r), s, -5)
                             for r, s in zip(div(p), ham(p, f))]) for p in v]
    basis = null(v, cols+[P.sparse_column([P.mul(f, x) for x in H])])
    values = [0, 20, 0, 0, 20, 60, -20, -5, -10, 40, 0, 7, -1, 1, 7, -1, 7, 20]
    assert len(values) == len(basis)
    assert A.ROWS[10] == (13, '0413', 7, values)
    old = lin(basis, values)
    assert not any(P.badd(old, A.point(10), -1))
    # The point() integer lift is 20*pi_10. In the row-divergence
    # convention f div(pi_10) - 5 ham(pi_10,f) = -fH.
    for d, h, x in zip(div(old), ham(old, f), H):
        assert not P.add(P.add(P.mul(f, d), h, -5), P.mul(f, x), 20)
    assert A.check_lc(10, old) == reps[10]['lc']
    assert A.check_known(10, old) == reps[10]['previous']
    assert not any(P.linearized(old, old))
    perm = [0, 1, 4, 5, 2, 3]
    new = [{tuple(m[i] for i in perm): c for m, c in P.entry(old, perm[j], perm[k]).items()}
           for j, k in P.pairs]
    beta = {19: 1, 29: -4, 35: 2, 39: 4, 46: 8, 52: -1,
            62: -1, 67: 4, 77: -1, 82: 1, 93: 2, 95: 1}
    q = C.combine((c, C.euler(i)) for i, c in beta.items())
    for ij, c in [((0, 3), -2), ((1, 4), -1), ((2, 2), 8)]:
        q = P.badd(q, C.KERNEL[C.NAMES.index(ij)], c)
    assert not any(P.badd(new, q, -5))
    z0,z1,z2,z3,z4,z5 = X
    pf = S.Poly.from_dict(P.bivector_pfaffian(new), *X).as_expr()
    restricted_pf = S.cancel(pf/(z3-z4)).subs(z3, z4)
    expected = ((z0*z5+2*z2+z5**2)*
                (z0*z2*z5-z1*z2*z4+2*z2**2+z2*z5**2-z4**2*z5))
    assert S.expand(restricted_pf+4000*expected) == 0
    assert not any(P.lie_derivative(H, old))
    g = S.eye(5)[:, [1, 0, 2, 4, 3]]*S.diag(1, 25*S.I, S.I, 1, 1/(25*S.I))
    assert pullback(5, g, beta) == {j: c/4 for j,c in canonical_row().items()}
    # Homogeneous equations for F1,F2 on Y, and agreement of the
    # resulting pencil with the L' Casimir h on its original affine cell.
    def factors(m):
        def p(i, j):
            return m[i, 0]*m[j, 1]-m[i, 1]*m[j, 0]
        return (-p(1, 2)*p(0, 4)-2*p(1, 3)*p(0, 1)+p(0, 4)**2,
                -p(1, 3)*p(2, 4)+p(0, 4)*p(3, 4)+2*p(1, 3)**2)
    f1, f2 = factors(S.Matrix([[1,0],[0,1],[z0,z1],[z2,z4],[z4,z5]]))
    assert S.expand(f1*f2-expected) == 0
    u, v, w, d, e = S.symbols('a b c d e')
    f1, f2 = factors(g*S.Matrix([[u,v],[v,w],[d,e],[1,0],[0,1]]))
    y = u*(e-2*u/25)/25+w
    assert S.expand(f2-y) == 0
    assert S.expand(f1+625*(w*y-v*w*d/25+2*u*v**2/625)) == 0
    res = C.exact(beta)
    assert res == dict(basis=[{'03': '2', '14': '1'}, {'22': '1'}],
                       ideal=['z0 + 1', 'z1 - 8'], empty=False)
    return dict(modular=values, form_ranks_distinct_weights=ranks,
                number=10, integer_scale=20, modular_c=-1,
                normalized_restriction_as_q_Lprime='1/16',
                normalized_restriction_as_beta='1/4', pencil_as_h=-625,
                beta=C.row_string(beta),
                full_extension=res)


def compute():
    screen_results = screen()
    table = {key: assign(key, linear, pars, rows)
             for key, linear, pars, rows in restrictions()}
    assert table.keys() == TARGETS.keys()
    for key, entry in table.items():
        s = screen_results[key.rstrip('ab')]['factors']
        t = 4 if entry['target'].startswith('L') else 3
        assert t == s + int(key in ('14_8', '14_10'))
        entry['residual_degrees'] = [1, 1, 1, 1] if t == 4 else [1, 1, 2]
    return dict(version='0.87', date='2026-12-15', divisors=screen_results,
                flags=table, axis13=axis13(), exchanged_pairs=exchange())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--certificate', type=Path, default=CERT)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Verification requires assertions')
    result = compute()
    if args.write:
        args.certificate.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    else:
        assert json.loads(args.certificate.read_text()) == result
    print('verified 12 choices, 10 divisor-hyperplane orbits, 8 image components and the full extension at L-prime')


if __name__ == '__main__':
    main()
