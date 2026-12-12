#!/usr/bin/env python3
"""Fourfold D boundary, constant relative length four and embedded structure."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement, product
from pathlib import Path
import json

from flint import fmpq_mat, fmpq_poly, fmpq_mpoly_ctx, nmod_mpoly_ctx
import sympy as S

import verify_fourfold_cubic_nine_intersection as C

F, L, P, Q, R = C.F, C.L, C.P, C.Q, C.R
CERT = Path(__file__).resolve().parents[1]/'certificates'/'fourfold_ten_boundary.json'


def jacobian(original, q):
    mat = [[0]*56 for _ in original]
    for row, eq in zip(mat, original):
        for (i, j), c in eq.items():
            row[i] += c*q.get(j, 0)
            row[j] += c*q.get(i, 0)
    return mat


def pair(original, q, p):
    return [sum(c*(q.get(i, 0)*p.get(j, 0)+q.get(j, 0)*p.get(i, 0))
                for (i, j), c in eq.items()) for eq in original]


def frame(actions, q, extra):
    rows = []
    for act in actions:
        v = [0]*56
        for k, a in q.items():
            for i, j in act[k].items():
                v[i] += Q(str(j))*a
        rows.append(v)
    for row in [q]+extra:
        rows.append([row.get(i, 0) for i in range(56)])
    return rows


def pivots(mat):
    red, rank = mat.rref()
    return [next(j for j, x in enumerate(row) if x) for row in red.tolist()[:rank]]


def determinant(A, B, K, rank, reverse=False):
    # Degree at most two, and only the two last columns may be quadratic.
    trial = fmpq_mat([[a+2*b+4*c for a,b,c in zip(x,y,z)] for x,y,z in zip(A,B,K)])
    cols = pivots(trial)
    rows = pivots(fmpq_mat(trial.tolist()[::-1]).transpose()) if reverse else pivots(trial.transpose())
    if reverse:
        rows = [len(A)-1-i for i in rows]
    assert len(cols) == len(rows) == rank
    p, h = fmpq_poly(), fmpq_poly([1])
    for s in range(rank+3):
        val = fmpq_mat([[A[i][j]+s*B[i][j]+s*s*K[i][j] for j in cols] for i in rows]).det()
        p += h*((val-p(s))/h(s))
        h *= fmpq_poly([-s, 1])
    return p/p.leading_coefficient(), {'rows': rows, 'cols': cols}


def check_chart(original, actions):
    def matrices(s):
        q = {0: 1, 1: 1, 11: 1, 7: s}
        n = {15: 1, 3: -1, 10: s, 13: -3, 9: -3, 14: 1}
        z = {21: s-1, 4: 2*(s+1), 16: -4*s}
        D = jacobian(original, q)
        aug = [r+[a, b] for r, a, b in zip(D, pair(original, n, n), pair(original, n, z))]
        return frame(actions, q, [{7: 1}, n, z]), aug
    pairs = [matrices(i) for i in range(3)]
    data = []
    for i, rev, rank in [(0, False, 12), (1, False, 46), (1, True, 46)]:
        A, T, U = [x[i] for x in pairs]
        B = [[b-a for b, a in zip(y, x)] for x, y in zip(A, T)]
        K = [[(c-a-2*b)*Q(1,2) for a,b,c in zip(x,y,z)] for x,y,z in zip(A,B,U)]
        assert not any(any(x[:-2]) for x in K)
        B = [[b-c for b,c in zip(y,z)] for y,z in zip(B,K)]
        d, info = determinant(A, B, K, rank, rev)
        data.append((d, dict(info, determinant=str(d))))
    assert data[0][0] == fmpq_poly([-1, 1])**2
    assert data[1][0].gcd(data[2][0]) == fmpq_poly([-1, 1])**9
    q = {1: 1, 11: 1, 7: 1}
    n = {15: 1, 3: -1, 10: 1, 13: -3, 14: 1}
    z = {21: 1, 4: 2, 16: -4}
    assert fmpq_mat(frame(actions, q, [{0: 1}, n, z])).rank() == 12
    assert not any(pair(original, q, n)+pair(original, q, z))
    D = jacobian(original, q)
    nn, nz, zz = pair(original, n, n), pair(original, n, z), pair(original, z, z)
    assert fmpq_mat(D).rank() == 44
    assert fmpq_mat([r+[a, b] for r, a, b in zip(D, nn, nz)]).rank() == 46
    assert fmpq_mat([r+[a+4*b] for r, a, b in zip(D, nn, zz)]).rank() == 44
    return [x[1] for x in data]


def check_transition(actions):
    t, v = S.symbols('t v')
    w = v-S.Rational(1, 4)
    curve = {0: 1, 10: 1, 22: 1, 25: w, 42: -4, 2: -t, 9: 2*t, 6: -t*t,
             24: 2*t*w, 5: -t*w, 4: -2*t*t*w, 21: -t*t*w, 1: t**3*w,
             17: -4*t, 41: -8*t, 16: -8*t*t, 36: -4*t*t, 11: -4*t**3}
    R.equal_rows(R.exponential(curve, actions[2], -1/t),
                 {0: 1, 2: -t, 6: -t**2, 1: t**3*w, 11: -4*t**3-t**2*w, 7: -1/t})
    h = S.Symbol("h")
    row = R.exponential(R.exponential({0: 1, 10: 1, 22: 1, 25: w, 42: -4},
                                      actions[5], h), actions[2], -2*h)
    R.equal_rows(row, {0: 1, 10: 1+2*h*w, 22: 1, 25: w, 42: -4-2*h*w})
    return True

# At q(v) = Theta0+Theta22+v Theta25-3 Theta42, freeze the orbit
# and the boundary parameter in the nine Euler coordinates CUT.
CUT = [0, 2, 5, 7, 9, 10, 22, 25, 42]
FREE = [40, 41, 44, 45, 54]
COLS = [j for j in range(56) if j not in CUT+FREE]


def boundary_matrix(original, actions):
    v = S.Symbol('v')
    point = {0: 1, 22: 1, 25: Q(-1, 4), 42: -3}
    A = fmpq_mat([[row[i] for i in CUT] for row in frame(actions, point, [{25: 1}])])
    assert A.rank() == 9
    M = S.Matrix(jacobian(original, {**point, 25:v}))
    # At w=1 the tangent of t -> L0+L22+L25-3L42 projected onto the
    # transverse slice has FREE coordinates (-1,-6,1,-2,0).
    rows = frame(actions, {**point,25:1}, [{25:1}])
    rows = [rows[i] for i in [0,1,2,4,5,6,7,8,9]]
    block = fmpq_mat([[row[i] for i in CUT] for row in rows])
    assert block.det() and int(block.det().numerator) % 101
    direction = {2:-1,24:2,5:-1,17:-3,41:-6}
    coeff = fmpq_mat([[direction.get(i,0) for i in CUT]])*block.inv()
    shift = (coeff*fmpq_mat([[row[i] for i in FREE] for row in rows])).tolist()[0]
    assert [direction.get(i,0)-a for i,a in zip(FREE,shift)] == [-1,-6,1,-2,0]
    J = M[:, COLS]
    # Seek a polynomial left inverse to J up to v^3.
    mats = [J.subs(v, 0), J.subs(v, 1)-J.subs(v, 0)]
    span = L.Span()
    for degree in range(6):
        for i in range(128):
            row = {j+42*(degree+k): Q(int(T[i,j])) for j in range(42)
                   for k,T in enumerate(mats) if T[i,j]}
            span.add(row, (i, degree))
    G = S.zeros(42, 128)
    for i in range(42):
        rem, lift = span.solve({i+126: 1})
        assert not rem
        for (j,k),a in lift.items():
            G[i,j] += S.Rational(str(a))*v**k
    assert (G*J-S.eye(42)*v**3).applyfunc(S.expand).is_zero_matrix
    free = -(G*M[:, FREE]).applyfunc(S.expand)
    assert (J*free+v**3*M[:, FREE]).applyfunc(S.expand).is_zero_matrix
    return v, G, free, J


def generate(original, model, cap, prime=None):
    v, G, free, J = model
    if prime:
        ctx = nmod_mpoly_ctx.get(list('abcde'), prime)
        V, X = ctx.constant(1), ctx.gens()
        def lift(x):
            y = Q(str(x.subs(v, 1)))
            return ctx.constant(int(y.numerator)*pow(int(y.denominator), -1, prime) % prime)
    else:
        ctx = fmpq_mpoly_ctx.get(list('vabcde'))
        V, *X = ctx.gens()
        def lift(x):
            return sum(Q(str(a))*V**k for (k,),a in S.Poly(x,v).terms())
    zero = ctx.constant(0)
    d = V**3
    def sparse(T):
        return [[(j, lift(c)) for j,c in enumerate(row) if c] for row in T.tolist()]
    def mul(A, x):
        return [sum((a*x[j] for j,a in row), zero) for row in A]
    inv, mc = sparse(G), sparse(J)
    jet = [zero]*128
    var = [[zero for i in range(56)] for j in range(cap+1)]
    for i,k in enumerate(FREE):
        var[1][k] = d*X[i]
    for i,f in zip(COLS, mul(sparse(free), X)):
        var[1][i] = f
    for n in range(2, cap+1):
        cache, quad = {}, []
        for eq in original:
            val = zero
            for (i,j),a in eq.items():
                if (i,j) not in cache:
                    cache[i,j] = sum((var[k][i]*var[n-k][j] for k in range(1,n)), zero)
                val = val+a*cache[i,j]
            quad.append(val)
        y = mul(inv, quad)
        for i,f in zip(COLS, y):
            var[n][i] = -f
        jet = [z+d*a-b for z,a,b in zip(jet, quad, mul(mc,y))]
    return jet


def variable_indices(exponents):
    return tuple(j for j,a in enumerate(exponents) for _ in range(a))


def modular_bound(jet, p):
    # Compute over F_p by propagating the ideal as generators + m*I(previous).
    polys = [{variable_indices(m): int(a) for m,a in row.terms()} for row in jet if row]
    by_degree = {}
    for d in range(2, 8):
        mons = [m for k in range(d+1) for m in combinations_with_replacement(range(5), k)]
        ids = {m:i for i,m in enumerate(mons)}
        basis = {}
        def add(row):
            while row:
                k = min(row)
                c = row[k]
                if k not in basis:
                    scale = pow(c, -1, p)
                    basis[k] = {j:(v*scale) % p for j,v in row.items()}
                    break
                for j,v in basis[k].items():
                    x = (row.get(j,0)-c*v) % p
                    if x:
                        row[j] = x
                    else:
                        row.pop(j, None)
        if d > 2:
            for k,row in reversed(sorted(old.items())):
                for j in range(5):
                    add({ids[tuple(sorted(mons[i]+(j,)))]: c for i,c in row.items()})
        for z in polys:
            add({ids[k]:c for k,c in z.items() if len(k) <= d})
        if d == 5:
            # (x1+6*x2)^5 is outside the fifth jet ideal. The full
            # truncation has length 52 in both computations.
            assert len(mons)-len(basis) == 52
            saved = basis.copy()
            add({ids[(1,)*(5-j)+(2,)*j]: int(S.binomial(5,j))*6**j % p for j in range(6)})
            assert len(basis) == len(saved)+1
            basis = saved
        old = basis.copy()
        lens = []
        for level in ([1,2,3,4,5] if d >= 5 else []):
            basis = old.copy()
            for m in mons:
                if len(m)+level > d:
                    break
                extra = {}
                for exp in product(range(5), repeat=level):
                    k = ids[tuple(sorted(m+exp))]
                    extra[k] = (extra.get(k,0)+S.prod(i+1 for i in exp)) % p
                add({k:c for k,c in extra.items() if c})
            lens.append(len(mons)-len(basis))
        by_degree[str(d)] = [len(mons)-len(old)]+lens
    return by_degree


def normalize(row):
    g = next(iter(row.values()))
    for c in row.values():
        if g.degree() <= 0:
            break
        g = g.gcd(c)
    if g.degree() > 0:
        row = {k:c//g for k,c in row.items()}
    a = row[min(row)].leading_coefficient()
    return {k:c/a for k,c in row.items()}


def subtract(row, other, k):
    a, b = row[k], other[k]
    if b.degree() > 0:
        g = a.gcd(b)
        a, b = a//g, b//g
    if b != 1:
        row = {m:c*b for m,c in row.items()}
    for m,c in other.items():
        x = row.get(m,0)-c*a
        if x:
            row[m] = x
        else:
            row.pop(m, None)
    return row


def add_symbolic(row, piv):
    while row:
        k = min(row)
        if k not in piv:
            piv[k] = normalize(row)
            break
        row = subtract(row, piv[k], k)


def simplify(piv):
    done = {}
    for k, row in reversed(sorted(piv.items())):
        for j in sorted(row):
            if j in done:
                row = subtract(row, done[j], j)
        done[k] = normalize(row)
    return done


def generic_lengths(jet):
    # Over Q(v), clear common factors during polynomial elimination. At
    # level d the ideal is spanned by all generators and the five shifts
    # of the entire ideal truncated at d-1.
    polys = []
    for row in jet:
        if not row:
            continue
        out = {}
        for (k,*exp),c in row.terms():
            m = variable_indices(exp)
            out.setdefault(m, fmpq_poly())[k] = c
        polys.append(out)
    basis = {}
    lengths = []
    reductions = []
    for d in range(2,6):
        mons = [m for k in range(d+1) for m in combinations_with_replacement(range(5), k)]
        ids = {m:i for i,m in enumerate(mons)}
        old, basis = basis, {}
        for row in old.values():
            for j in range(5):
                add_symbolic({ids[tuple(sorted(mons[i]+(j,)))]:c for i,c in row.items()}, basis)
        basis = simplify(basis)
        for z in sorted(polys, key=len):
            add_symbolic({ids[m]:c for m,c in z.items() if len(m) <= d}, basis)
        basis = simplify(basis)
        lengths.append(len(mons)-len(basis))
        print('Q(v) order', d, 'length', lengths[-1], flush=True)
        if d == 5:
            for power in range(1,5):
                piv = basis.copy()
                for m in mons:
                    if len(m)+power > d:
                        break
                    extra = {}
                    for exp in product(range(5), repeat=power):
                        k = ids[tuple(sorted(m+exp))]
                        extra[k] = extra.get(k,fmpq_poly())+S.prod(i+1 for i in exp)
                    add_symbolic(extra,piv)
                reductions.append(len(mons)-len(piv))
                print('ell power', power, reductions[-1], flush=True)
    return lengths, reductions


def compute():
    basis, euler, fields = F.model()
    original = L.reduced_rows(F.coefficient_equations(basis))
    assert len(original) == 128
    actions = R.euler_actions(basis, euler, fields)
    minors = check_chart(original, actions)
    check_transition(actions)
    print('PASS D chart and transition', flush=True)
    model = boundary_matrix(original, actions)
    upper = modular_bound(generate(original, model, 7, 101), 101)
    assert upper['6'][1:] == upper['7'][1:] == [18,32,40,48,52]
    print('PASS modular upper bounds', flush=True)
    lengths, lower = generic_lengths(generate(original, model, 5))
    assert lengths == [16, 29, 44, 52] and lower == [18,32,40,48]
    return {'version': '0.62', 'date': '2026-12-12',
            'D_chart_minors': minors, 'infinity_full_Jacobi_rank': 44,
            'boundary_cut': CUT, 'free_coordinates': FREE,
            'boundary_mod101_v1': upper, 'generic_truncations': lengths,
            'generic_ell_lengths_through_four': lower,
            'generic_embedded_torsion_length': 32, 'generic_boundary_nil_index': 6}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    data = compute()
    if args.write:
        CERT.write_text(json.dumps(data,indent=2)+'\n')
        print('WROTE', CERT)
    else:
        assert data == json.loads(CERT.read_text())
        print('PASS tenfold component chart, embedded divisor and length 32')
