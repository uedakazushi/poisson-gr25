#!/usr/bin/env python3
"""All fibres along the cubic-nine quotient U9, including two intersections.

Use the explicit rational-function-field exclusion list from the general
local certificate. For its remaining closed points, nonzero minors over
finite residue fields are used only as rank lower bounds in characteristic
zero. The second intersection is checked over Q.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement, product
from pathlib import Path
import json

import sympy as S
from flint import fmpq_mat, nmod_mat

import verify_fourfold_cubic_nine_intersection as C

F, L, P, Q, R = C.F, C.L, C.P, C.Q, C.R
DIR = Path(__file__).resolve().parents[1] / 'certificates'
CERT = DIR / 'fourfold_intersection_thickness.json'
DR = {17: Q(1, 2), 41: Q(1), 45: Q(1, 2)}
BASE = {0: Q(1), 10: Q(1), 22: Q(1), 25: -Q(1, 4), 42: Q(-4)}


def point(r):
    return {**BASE, **{i: r*c for i, c in DR.items()}}


def arc(actions, original):
    z = S.Symbol("z")
    X = {0: 1, 4: S.Rational(1, 2), 11: S.Rational(1, 2),
         12: S.Rational(1, 4), 28: -S.Rational(1, 2)}
    def ef(row, a, b):
        return R.exponential(R.exponential(row, actions[5], b), actions[4], a)
    root = S.sqrt(2)/2
    R.equal_rows(X, ef({2: root/2, 6: -root/2, 12: -1, 28: 1}, -root, root))
    Y = ef(X, 4*z, 4*z)
    Z = {}
    for i, a in Y.items():
        w = int(actions[6][i].get(i, 0))
        assert actions[6][i] == {i: w} and (5-w) % 2 == 0
        Z[i] = a*z**((5-w)//2)
    Z[1] = -8*z**4
    curve = R.exponential(R.exponential(Z, actions[3], 1/z**2),
                          actions[1], -S.Rational(1, 2))
    curve = {i: S.Poly(a, z, domain=S.QQ) for i, a in curve.items()}
    assert all(k % 2 == 0 for a in curve.values() for k, in a.monoms())
    coords = {i: {(0,)*(k//2): Q(str(a)) for (k,), a in poly.terms()}
              for i, poly in curve.items()}
    assert max(len(m) for row in coords.values() for m in row) == 7
    for i in range(56):
        coords.setdefault(i, {})
    assert {i: row[()] for i, row in coords.items() if () in row} == point(-Q(1, 2))
    cache = {}
    assert not any(R.evaluate(eq, coords, 14, cache) for eq in original)
    tangent = {i: row[0,] for i, row in coords.items() if (0,) in row}
    return tangent, C.digest([C.encode(row) for row in coords.values()])


def orbit_quadrics(actions):
    """Symmetric-square Lie span, split by h and z weights."""
    beta = {1: 1, 2: 1, 6: -1, 12: 1, 28: -1}
    def mul(v, w):
        row = {}
        for i, a in v.items():
            for j, b in w.items():
                L.accumulate(row, {tuple(sorted((i, j))): Q(a)*Q(b)}, 1)
        return row
    def split(v):
        groups = {}
        for (i, j), a in v.items():
            key = tuple(t[i].get(i, 0)+t[j].get(j, 0) for t in actions[6:])
            groups.setdefault(key, {})[i, j] = a
        return groups
    assert all(set(row) <= {i} for t in actions[6:] for i, row in enumerate(t))
    spaces = {}
    queue = list(split(mul(beta, beta)).items())
    for index, (weight, row) in enumerate(queue):
        space = spaces.setdefault(weight, L.Span())
        if not space.add(row, index)[0]:
            continue
        for act in actions[:6]:
            v = {}
            for (i, j), a in row.items():
                for u, w in [(i, j), (j, i)]:
                    for k, b in act[u].items():
                        L.accumulate(v, {tuple(sorted((k, w))): Q(str(b))}, a)
            if v:
                parts = split(v)
                assert len(parts) == 1
                queue.extend(parts.items())
    def reduce(v):
        rem = {}
        for k, w in split(v).items():
            rem.update(spaces[k].solve(w)[0] if k in spaces else w)
        return rem
    p = point(-Q(1, 2))
    assert sum(len(x) for x in spaces.values()) == 1023
    assert not reduce(mul(p, p))
    assert not reduce(mul(DR, DR))
    assert reduce(mul(p, DR))
    jac = [reduce(mul(p, {i: 1})) for i in range(56)]
    assert L.rank(jac) == 47
    return {'span': 1023, 'rank': 47, 'linear_remainder': C.encode(reduce(mul(p, DR)))}


def ten_flag():
    """Graph of the translated five-plane in the order Q0,Q1,a,Q2,b,-d,c,1."""
    A, B, x = S.symbols("A B x")
    Q0, Q1, a, Q2, b, md, c, one = S.eye(8).tolist()
    Q0, Q1, a, Q2, b, d, c, one = map(S.Matrix, (Q0, Q1, a, Q2, b, md, c, one))
    d = -d
    g = 2*x*c-x*x*(Q2+B*d)
    translated = S.Matrix.hstack(
        Q0+a/x-2*B*b+A*c+(A/x-B**2)*one,
        Q1-b/x-B*c+A*d-B/x*one, a+A*one, b+B*one,
        Q2+B*d-2*c/x-one/x**2)
    graph = S.Matrix.hstack(Q0+A*c-B**2*g, Q1+A*d-B*c,
                            a-A*g, b-B*g, one+g)
    idx = [0, 1, 2, 4, 7]
    assert graph[idx, :] == S.eye(5)
    assert (graph*translated[idx, :]-translated).applyfunc(S.expand).is_zero_matrix
    assert S.expand(translated[idx, :].det()) == -1/x**2
    return True


def pivots(matrix):
    reduced, rank = matrix.rref()
    return [next(i for i, c in enumerate(row) if c) for row in reduced.tolist()[:rank]]


def slice_jet(original, actions, r, prime=None, arc_tangent=None):
    """Pivot the Jacobian on a fixed affine complement and recover all jets."""
    special = prime is None
    def mod(a):
        if special:
            return Q(str(a))
        return int(a.numerator)*pow(int(a.denominator), -1, prime) % prime
    def mat(rows):
        return fmpq_mat(rows) if special else nmod_mat(rows, prime)
    def scalar(c):
        return c if special else int(c)
    def vector(v):
        return [mod(v.get(i, 0)) for i in range(56)]
    q = vector(point(r))
    family = [q]
    if not special:
        family.append(vector(DR))
    for action in actions:
        y = [0]*56
        for i, c in enumerate(q):
            if c:
                for j, f in action[i].items():
                    y[j] += c*mod(f)
        family.append(y)
    cut = pivots(mat(family))
    assert len(cut) == (8 if special else 9)
    indices = [i for i in range(56) if i not in cut]
    jac = []
    for eq in original:
        row = [0]*56
        for (i, j), a in eq.items():
            row[i] += mod(a)*q[j]
            row[j] += mod(a)*q[i]
        jac.append([row[i] for i in indices])
    col = pivots(mat(jac))
    assert len(col) == (43 if special else 44)
    rem = [i for i in range(len(indices)) if i not in col]
    n = len(rem)
    free = [indices[i] for i in rem]
    jj = [[row[i] for i in col] for row in jac]
    sel = pivots(mat(jj).transpose())
    inv = mat([jj[i] for i in sel]).inv()
    def solve(T):
        return [[scalar(c) for c in row] for row in
                (-inv*mat([T[i] for i in sel])).tolist()]
    y = solve([[row[i] for i in rem] for row in jac])
    var = [{} for i in range(56)]
    for j, a in enumerate(rem):
        var[indices[a]] = {(j,): 1}
    for i, a in enumerate(col):
        var[indices[a]] = {(j,): c for j, c in enumerate(y[i]) if c}
    result = {'cut': cut, 'free': free}
    if special:
        assert cut == [0, 2, 5, 7, 9, 10, 17, 42] and free == [44, 45, 48, 53, 54]
        orbit = mat(family).rref()[0].tolist()[:8]
        def parameter(v):
            w = vector(v)
            return sum((i+1)*(w[j]-sum(w[k]*row[j] for k, row in zip(cut, orbit)))
                       for i, j in enumerate(free))
        values = [parameter(t) for t in [DR, arc_tangent]]
        assert all(values)
        result['linear_parameter_on_branches'] = list(map(str, values))
    jet = [{} for _ in original]
    lengths = []
    for degree in range(2, 6 if special else 5):
        top = list(combinations_with_replacement(range(n), degree))
        cache, quadrics = {}, []
        for eq in original:
            vals = {}
            for pair, a in eq.items():
                if pair not in cache:
                    i, j = pair
                    u = {}
                    for m, c in var[i].items():
                        for l, b in var[j].items():
                            if len(m)+len(l) == degree:
                                k = tuple(sorted(m+l))
                                u[k] = u.get(k, 0)+c*b
                    cache[pair] = u
                for k, c in cache[pair].items():
                    vals[k] = vals.get(k, 0)+int(a)*c
            quadrics.append([vals.get(k, 0) for k in top])
        y = solve(quadrics)
        for i, a in enumerate(col):
            var[indices[a]].update({m: c for m, c in zip(top, y[i]) if c})
        values = (mat(quadrics)+mat(jj)*mat(y)).tolist()
        for z, row in zip(jet, values):
            z.update({m: scalar(c) for m, c in zip(top, row) if c})
        mons = [m for h in range(degree+1) for m in combinations_with_replacement(range(n), h)]
        jets = []
        for m in mons:
            if len(m) > degree-2:
                break
            for z in jet:
                w = {tuple(sorted(m+k)): c for k, c in z.items() if len(m+k) <= degree}
                if w:
                    jets.append([w.get(k, 0) for k in mons])
        length = len(mons)-mat(jets).rank()
        if special:
            # ell=x0+2*x1+...+5*x4, in the five free Euler coordinates.
            entry = [length]
            lookup = {m: i for i, m in enumerate(mons)}
            for power in (1, 2):
                extra = []
                for m in mons:
                    if len(m) > degree-power:
                        break
                    row = [0]*len(mons)
                    for a in product(range(n), repeat=power):
                        row[lookup[tuple(sorted(m+a))]] += S.prod(i+1 for i in a)
                    extra.append(row)
                entry.append(len(mons)-mat(jets+extra).rank())
            lengths.append(entry)
        else:
            lengths.append(length)
            if degree == 3:
                # Multiplication by all variables on the truncated quotient.
                echelon = mat(jets).rref()[0].tolist()[:len(mons)-length]
                by_pivot = {next(i for i, c in enumerate(v) if c): v for v in echelon}
                basis = [i for i in range(len(mons)) if i not in by_pivot]
                def reduced(m):
                    if len(m) > 3:
                        return [0]*length
                    j = mons.index(m)
                    if j in by_pivot:
                        return [-int(by_pivot[j][i]) for i in basis]
                    return [int(j == i) for i in basis]
                mult = [[c for j in range(3) for c in reduced(tuple(sorted(mons[i]+(j,))))]
                        for i in basis]
                assert mat(mult).rank() == 7
                result['multiplication_rank'] = 7
    if special:
        assert lengths == [[14, 8, 13], [26, 12, 20], [37, 12, 23], [48, 12, 23]]
    else:
        assert lengths == [7, 10, 10]
    result['lengths'] = lengths
    return result


def compute():
    basis, euler, fields = F.model()
    original = L.reduced_rows(F.coefficient_equations(basis))
    assert len(original) == 128 and all(isinstance(c, int) for row in original for c in row.values())
    actions = R.euler_actions(basis, euler, fields)
    graph = ten_flag()
    tangent, digest = arc(actions, original)
    print("PASS graph and E9 curve", flush=True)
    e9 = orbit_quadrics(actions)
    print("PASS E9 quadratic equations", flush=True)
    second = slice_jet(original, actions, -Q(1, 2), arc_tangent=tangent)
    print("PASS second intersection", second, flush=True)
    source = json.loads((DIR/'fourfold_cubic_nine_local.json').read_text())
    factors = source['spread_open_polynomial_factors']
    cases = []
    skipped = []
    x = S.Symbol('r')
    for s in factors:
        g = S.Poly(S.sympify(s), x).clear_denoms(convert=True)[1].primitive()[1]
        assert g.is_irreducible
        if g.as_expr() in [x, 2*x+1]:
            skipped.append(str(g.as_expr()))
            continue
        for p in S.primerange(101, 500):
            if int(g.LC()) % p == 0:
                continue
            roots = [t for t in range(1, p) if g.eval(t) % p == 0 and (2*t+1) % p]
            if roots:
                r = roots[0]
                break
        else:
            raise ValueError(s)
        case = slice_jet(original, actions, r, p)
        cases.append(dict(factor=str(g.as_expr()), p=p, root=r, **case))
    assert sorted(skipped) == ['2*r + 1', 'r'] and len(cases) == 35
    return {'version': '0.61', 'date': '2026-12-12',
            'ten_flag_graph': graph, 'E9_arc_degree': 7, 'E9_arc_digest': digest,
            'E9_arc_tangent': C.encode(tangent), 'E9_quadrics': e9,
            'second_intersection_Q': second, 'other_factors_modular_minors': cases}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    data = compute()
    if parser.parse_args().write:
        CERT.write_text(json.dumps(data, indent=2)+'\n')
        print('WROTE', CERT)
    else:
        assert data == json.loads(CERT.read_text())
        print('PASS fourfold U9 incidence, two intersections and relative length ten')
