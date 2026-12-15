"""Regular semisimple first-axis resonances on Gr(2,5), over Q."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
import json
import sympy as S
from verify_sixfold_axis_one_regular import E2, E3, X, U, action, addw, e2, matrix, pairs, run, sch, sections, skew, wt
DEST = Path(__file__).resolve().parents[1] / 'certificates/sixfold_axis_one_resonance.json'


def AA(i, j, k):
    return e2((j, i, k, i, 1))


def BB(i, j, k, l):
    return e2((k, i, l, j, 1), (k, j, l, i, 1))


def prepare():
    """Assemble Jacobi coefficients by weight before restricting the parameters."""
    B = sections() + [AA(0, 1, 2), BB(0, 1, 2, 3), AA(1, 0, 2), AA(2, 1, 3), BB(1, 2, 0, 3), BB(0, 3, 1, 2)]
    W = [wt(E2[next(iter(x.todok()))[0]]) for x in B]
    assert len(B) == 57 and S.Matrix.hstack(*B).rank() == 57
    assert all(wt(E2[i]) == W[k] for k, col in enumerate(B) for i, _ in col.todok())
    for case in "ABCDE":
        check_model(B, W, case)
    R = defaultdict(list)
    for i, j in combinations_with_replacement(range(len(B)), 2):
        R[addw(W[i], W[j])].append((i, j))
    C = matrix(E3, action)
    answer = {}
    for u, t in R.items():
        F = C * matrix(t, lambda p: sch(B[p[0]], B[p[1]]), E3)
        M, piv = F.to_DM().rref()
        V = M.to_Matrix()[:len(piv), :]
        answer[u] = (t, V)
    return (W, answer)


t, a, b, r, g = S.symbols('t a b r g')


def setup(case):
    """Return h, free linear coordinates, six p terms, omitted rows and extra conditions."""
    x = [S.Integer(0)] * 6
    p = S.Integer(0)
    if case == 'A':
        D0 = [t, t - 1, t + 1, -3 * t]
        F = [a, -a, 0, b, a - b, b - a]
        x[0] = 1
        bad = [0]
        keep = (t, a, b)
        sat = 4 * t * (4 * t - 1) * (4 * t + 1)
    if case == 'B':
        D0 = [1, -1, t, -t]
        F = [0, a, -a, b, -b, a + b]
        x[1] = 1
        bad = [0, 1]
        keep = (t, a, b)
        sat = t * (t - 1) * (t + 1)
    if case in ('C', 'D', 'E'):
        D0 = [3, 1, -1, -3]
        F = {'C': [0, a, -a, 0, 0, a], 'D': [a, -a, 0, a, 0, 0], 'E': [a, 0, -a, a, 0, a]}[case]
        x[2] = 1
        bad = [1]
        sat = 1
        keep = (a,)
        if case == 'D':
            x[5] = 1
            bad = [0, 1, 3]
        if case == 'C':
            x[4] = 1
            bad = [1, 2]
        if case == 'E':
            x[3] = 1
            x[4] = r
            bad = [1, 2]
            p = 2 * a * r - 1
    D0 = S.Matrix(D0)
    assert sum(D0) == 0 and all((S.expand(v) == 0 for v in skew(F) * S.ones(4, 1)))
    h0 = skew(F) + S.Matrix(4, 4, lambda i, j: D0[i] - D0[j])
    assert (h0 * S.ones(4, 1) - 4 * D0).applyfunc(S.expand).is_zero_matrix
    return (h0, keep, x, bad, S.sympify(sat), S.sympify(p))


def check_model(B, W, case):
    """Independent check on V of the five normalized p representations."""
    h0, _, x, bad, _, rel = setup(case)
    d0 = (h0 * S.ones(4, 1)/4).applyfunc(S.expand)
    v = S.symbols("v0:4")
    P = S.zeros(4)
    J = set()
    for i, j in pairs:
        P[i, j] = (h0[i, j] - d0[i] + d0[j])*v[i]*v[j]
    for k, c in enumerate(x, 51):
        if not c:
            continue
        assert S.expand(sum(a*b for a, b in zip(W[k], d0))) == 0
        for (m, _), f in B[k].todok().items():
            (i, a0), (j, b0) = E2[m]
            J.update([a0, b0])
            P[i, j] += c*f*v[a0]*v[b0]
    P -= P.T
    assert sorted(J) == bad
    pf = S.expand(P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2])
    assert S.expand(pf - rel*v[1]**2*v[2]**2) == 0



def strata(case):
    """All intersections of row equalities compatible with the open parameter set."""
    h0, keep, x, bad, sat, p = setup(case)
    rows = [h0[i, j] - h0[i, k] for i in range(4) if i not in bad for j, k in combinations(range(4), 2) if i not in (j, k)]

    def sp(F):
        m, b = S.linear_eq_to_matrix(F, keep)
        V, piv = m.row_join(b).rref()
        if len(keep) in piv:
            return
        sub = {keep[j]: V[i, -1] - sum((V[i, k] * z for k, z in enumerate(keep) if k != j)) for i, j in enumerate(piv)}
        if not S.expand(sat.subs(sub)) or (p.subs(sub).is_number and p.subs(sub)):
            return
        return tuple(sub.items())
    L = {tuple()}
    for row in rows:
        for sub in list(L):
            v = sp([i - j for i, j in sub] + [row])
            if v is not None:
                L.add(v)
    return sorted(L, key=lambda v: (len(v), str(v)))


def coord(case, z):
    """Apply trace zero on each eigenspace to the two root coefficients."""
    h0, keep, x, bad, sat, p = setup(case)
    H1 = h0.subs(dict(z))
    y = list(X) + list(map(S.sympify, x))
    y[:9] = [H1[i, j] for i, j in pairs] + list(U)
    for idx, (i, j) in enumerate(permutations(range(4), 2)):
        if i in bad:
            continue
        u = 9 + idx * 2
        k, l = [f for f in range(4) if f not in (i, j)]
        x, y1, z1 = [H1[i, j], H1[i, k], H1[i, l]]
        if S.expand(y1 - z1) == 0:
            if S.expand(x - y1):
                y[u + 1] = -y[u]
        else:
            if S.expand(x - y1):
                y[u] = S.Integer(0)
            if S.expand(x - z1):
                y[u + 1] = S.Integer(0)
    return (y, sat.subs(dict(z)), p.subs(dict(z)))


def pol(x):
    return str(S.together(S.expand(x)).as_numer_denom()[0]).replace('**', '^').replace(' ', '')


def reduced(R, case, d):
    """Compare both ideals after normalization of d and the surviving weights."""
    h0, _, x, _, _, relation = setup(case)
    y = list(X) + x
    S0 = h0.subs(t, d)
    var = [a, b] if case != 'E' else [a, r]
    eig = (S0 * S.ones(4, 1) / 4).applyfunc(S.expand)
    v = [S.Integer(8) * max(map(abs, eig)) / 3 * S.sign(eig[i] - eig[j]) for i, j in pairs[3:]]
    y[:9] = [S0[i, j] for i, j in pairs] + v
    ids = {'A': [33, 34, 35, 36, 37, 38], 'B': [35, 37, 40, 43, 46], 'E': []}[case]
    for i in range(9, 51):
        if i not in ids:
            y[i] = 0
    eq = [relation]
    for P, V in R.values():
        eq.extend(V * S.Matrix([y[i] * y[j] * (1 if i == j else 2) for i, j in P]))
    sub = []
    if case == 'A':
        sub = [X[35], X[33] * X[36] + 2 * a + b - 8]
        for i, j, k in [(33, 5, 2), (36, 5, 2), (34, 9, 6), (37, 9, 6), (38, 6, 12)]:
            sub.extend([X[i] * (3 * a - j), X[i] * (3 * b - k)])
    elif case == 'B':
        z = X[35]
        sub = [X[40], X[43]]
        if d == 3:
            sub.extend([z - 1, X[37] * X[46] + 4 * (a + b + 8)])
            m = -2
        else:
            sub.extend([(z - 1) * (z + 3), 3 * X[37] * X[46] + 12 * (a + b) - 16 * (z + 1)])
            m = S.Rational(2, 3)
        for i in (37, 46):
            sub.extend([X[i] * (a - m), X[i] * (b - m), X[i] * (z - 1)])
    else:
        sub = [a - 8, 16 * r - 1]
    gen = [X[i] for i in ids] + var

    def gro(F):
        return S.groebner(F, *gen, order='grevlex', domain=S.QQ)
    assert gro(eq) == gro(sub)
    return dict(case=case, d=str(d), v=list(map(str, v)), ids=ids, equations=list(map(str, sub)))


def templates(R):
    """Clear rational denominators after doubling off-diagonal columns."""
    terms = []
    for P, V in R.values():
        rows = [[] for i in range(V.rows)]
        for (s, k), c in V.todok().items():
            i, j = P[k]
            rows[s].append((i, j, c * (1 if i == j else 2)))
        for row in rows:
            den = S.lcm([c.q for i, j, c in row])
            terms.append(sorted(((i, j, int(den * c)) for i, j, c in row)))
    return terms


def check_stratum(T, case, z):
    """Only fourth powers with nonzero remainder may occur on a complex solution."""
    y, sat, p = coord(case, z)
    variables = sorted(set.union(*(e.free_symbols for e in y + [p, sat])), key=str)
    conditions = []
    if p:
        conditions.append(pol(p))
    if not sat.is_number:
        conditions.append(pol(g * sat - 1))
        variables.append(g)
    f = [str(S.expand(e)).replace(' ', '').replace('**', '^') for e in y]
    for row in T:
        items = [f'({c})*({f[i]})*({f[j]})' for i, j, c in row if y[i] and y[j]]
        if items:
            conditions.append('+'.join(items))
    C = 'ring rz=0,(' + ','.join(map(str, variables)) + '),dp;\nideal I=' + ','.join(conditions) + ';\n'
    C += 'option(redSB);ideal K=slimgb(I);dim(K);size(K);\n'
    for i, e in enumerate(y):
        if i >= 9 and e:
            C += f'if(reduce(({f[i]})^4,K)!=0){{print({i});}}\n'
    ans = list(map(int, run(C)))
    dim, size = ans[:2]
    assert dim >= -1 and size >= 1
    if dim < 0:
        assert size == 1 and (not ans[2:])
    return dict(conditions=[[str(a), str(b)] for a, b in z], basis_size=size, dimension=dim, support=ans[2:])


def comparison(W):
    """Smith invariants in the torus of PGL5 and the one extra reflection."""
    from sympy.matrices.normalforms import smith_normal_form
    answer=[]
    for ids,invariants in [
            ([51],[1]), ([51,33,36],[1,3]),
            ([51,34],[1,1]), ([51,37],[1,1]), ([51,38],[1,1]),
            ([51,34,37],[1,1,4]), ([52,35],[1]),
            ([52,35,37,46],[1,1]), ([53,54,55],[1,1])]:
        A=S.Matrix([W[i] for i in ids])
        N=smith_normal_form(A,domain=S.ZZ)
        assert [abs(int(x)) for x in N.diagonal() if x]==invariants
        answer.append(dict(indices=ids,invariants=invariants))
    h0=setup("A")[0].subs(t,S.Rational(1,2))
    v0=skew([4,-4,4,-4,4,4])
    # The fourth column is the image of E_33, namely E_44 modulo scalars.
    P=S.eye(4)[:,[0,2,1,3]]
    P[:,3]=-S.ones(4,1)
    moved=-P*(h0-v0)*P.T
    subst={a:2*a-b-1,b:3*b-2*a+2}
    diff=(moved-h0.subs(subst,simultaneous=True)+v0).applyfunc(S.expand)
    assert diff == skew([0,0,0,0,-5*(a-b-1),5*(a-b-1)])
    assert all((k-v).subs(b,a-1).expand()==0 for k,v in subst.items())
    return answer



def compute():
    W, R = prepare()
    T = templates(R)
    charts = {}
    for case, n, live in [('A', 18, [33, 34, 35, 36, 37, 38, 51]), ('B', 15, [35, 37, 40, 43, 46, 52]), ('C', 5, []), ('D', 4, []), ('E', 2, [53, 54, 55])]:
        rows = [check_stratum(T, case, z) for z in strata(case)]
        assert len(rows) == n
        assert sorted({j for row in rows for j in row['support']}) == live
        if not live:
            assert all((row['dimension'] == -1 for row in rows))
        pos = {'A': [-1, 0, 0, 0], 'B': [-1, -1, 0, 0], 'E': [1, 0, 0, 1]}.get(case)
        assert all((sum((i * j for i, j in zip(pos, W[k]))) > 0 for k in live))
        charts[case] = dict(strata=rows, possible=live, positive=pos)
    forms = [reduced(R, c, d) for c, d in [('A', S.Rational(1, 2)), ('B', 3), ('B', S.Rational(1, 3)), ('E', 1)]]
    return dict(sections=charts, forms=forms, stabilizers=comparison(W))


if __name__ == '__main__':
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = json.dumps(compute(), indent=2, sort_keys=True) + '\n'
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text() == result
    print('Verified regular semisimple resonance for axis 1.')
