#!/usr/bin/env python3
"""Extensions of affine actions; three 23-folds and an open projective orbit."""

from itertools import combinations_with_replacement
import sympy as S
from verify_fivefold_affine_pairs import H, N, diag, plus
from verify_fivefold_quintic_local import F, span
from verify_sixfold_cut_criterion import P, OMEGA, NAMES, KERNEL, combine

SAMPLE = 39


def vector(M):
    terms = [(int(c), P.vf(i, j)) for (i, j), c in M.todok().items()]
    return [P.linear_combination([c for c, _ in terms], row)
            for row in zip(*[w for _, w in terms])]


def correction(n):
    Q = -n*OMEGA
    Q[:, 2] = Q[2, :].T
    assert Q == Q.T and Q*OMEGA == n and Q[2, 2] == 0
    return combine((int(Q[i, j]), k) for (i, j), k in zip(NAMES, KERNEL))


def point(i, t=SAMPLE, s=2):
    h, n = H[i](t), N[i]
    assert h*n-n*h == 2*n
    return combine([(1, P.wedge(vector(h), vector(n))), (s, correction(n))])


def col(q):
    return {k: F(v) for k, v in P.sparse_column(q).items() if v}


def bracket(q, r):
    return col(P.linearized(q, r))


def jac(q):
    return [bracket(q, r) for r in P.B]


def orbit(q):
    return [col(P.lie_derivative(D, q)) for D in P.vectors]


def eval_rank(q):
    M = S.zeros(6)
    for (a, b), f in zip(P.pairs, q):
        v = sum(c*S.prod(t**e for t, e in zip((1, 3, 5, 7, 11, 13), m))
                for m, c in f.items())
        M[a, b] = S.Rational(str(v))
    return (M-M.T).rank()


def directions(rows):
    # A diagonal label ii denotes E_ii - E_44.
    terms = []
    for c, labels in rows:
        for label in labels.split():
            a, b, i, j = map(int, label)
            x = P.vectors[P.labels.index((a, b))]
            y = P.vectors[P.labels.index((i, j))]
            terms.append((c, P.wedge(x, y)))
    return combine(terms)


def top(q):
    entries = dict(zip(P.pairs, q))

    def pf(idx):
        if not idx:
            return {P.Z: 1}
        value = {}
        for i in range(1, len(idx)):
            part = pf(idx[1:i]+idx[i+1:])
            value = P.add(value, P.mul(entries[idx[0], idx[i]], part), (-1)**(i+1))
        return value
    return pf(list(range(6)))


def fibers():
    assert not top(point("A"))
    zero = KERNEL[NAMES.index((2, 2))]
    for i in "ABCDFG":
        q, k = point(i, s=0), correction(N[i])
        cols = [bracket(q, k), bracket(q, zero)]
        assert not bracket(q, q) and not bracket(point(i), point(i))
        assert eval_rank(point(i)) == (4 if i == "A" else 6)
        if i == "G":
            w = correction(diag(0, 1, 0))
            assert not bracket(q, w)
            cols.extend([bracket(w, k), bracket(w, w), bracket(w, zero)])
        assert len(span(cols)) == len(cols)
        print(i, "independent equations", len(cols))


def normal(t):
    t -= 5
    return directions([
        (2940+1085*t+100*t**2, "1122"),
        (1960+490*t+25*t**2, "0431 2130"),
        (-1960-490*t-25*t**2, "0134"),
        (-770-260*t-20*t**2, "0312 0204 1043"),
        (770+260*t+20*t**2, "1340"),
        (700+125*t, "0220 1331 1221"),
        (-700-125*t, "2332 0110"),
        (980+210*t+10*t**2, "0330"),
        (-798-468*t-80*t**2-4*t**3, "0011"),
        (-3318-1198*t-130*t**2-4*t**3, "0022"),
        (392+182*t+25*t**2+t**3, "0033")])


def pencils():
    for t in range(5):
        assert not bracket(point("C", t), normal(t))
    for i in "DFC":
        q = point(i)
        J = jac(q)
        G = orbit(q)
        T = G+[col(point(i, SAMPLE+1))]
        extras = [normal(SAMPLE)] if i == "C" else []
        obs = [bracket(u, u) for u in extras]
        data = tuple(len(span(cols)) for cols in [
            G, G+[col(q)], T, T+list(map(col, extras)), J, J+obs])
        assert data == ((22, 22, 23, 24, 228, 229) if i == "C" else
                        (22, 22, 23, 23, 229, 229))
        print(i, "pencil", data)


from functools import lru_cache
@lru_cache(None)
def mat(i):
 a,b=P.labels[i]
 M=S.zeros(5)
 M[a,b]=1
 if a==b:M[4,4]=-1
 return M
def invariant(q):
 rr=span([col(b)for b in P.B])
 rem,rel=rr.solve(col(q))
 assert not rem
 pairs=[(mat(P.gpairs[j][0]),mat(P.gpairs[j][1]),S.Rational(str(c)))for j,c in rel.items()]
 M=sum((c*(a*b-b*a)for a,b,c in pairs),S.zeros(5))
 def flatten(A):return A.reshape(25,1)
 K=sum((c*(flatten(a)*flatten(b.T).T-flatten(b)*flatten(a.T).T)for a,b,c in pairs),S.zeros(25))
 assert (K*K).trace()-S.Rational(2,5)*(M*M).trace()==-2


def surface():
    q = point("B")
    r = directions([(1, "1430 1213 0110"), (-1, "0214 1331 1221")])
    w = directions([
        (1, "4300 0100 0340"), (-1, "1330 1341 2130 2342"),
        (F(-1, 2), "0122 0111 1220 1022 1000 0331 0430 2141"),
        (F(1, 2), "0133 1033 0312 0204 2040 2031")])
    assert not any([bracket(q, v) for v in (q, r, w)])
    J = span(jac(q))
    G = orbit(q)
    assert (len(J), len(span(G)), len(span(G+[col(r), col(w)]))) == (227, 23, 25)
    coeff = {(0, 0): q, (1, 0): r, (0, 1): w}
    for d in range(2, 11):
        for a in range(d+1):
            b = d-a
            rhs = plus((F(-1, 2), bracket(v, coeff[a-j, b-k]))
                       for (j, k), v in coeff.items()
                       if 0 < j+k < d and (a-j, b-k) in coeff)
            if d > 5:
                assert not rhs
                continue
            rem, sol = J.solve(rhs)
            assert not rem
            value = combine((c, P.B[j]) for j, c in sol.items())
            assert bracket(q, value) == rhs
            if any(value):
                coeff[a, b] = value
    u = combine((1, v) for v in coeff.values())
    assert not bracket(u, u)
    G1 = orbit(u)
    data = len(span(G1)), len(span(G1+[col(u)])), eval_rank(u)
    assert data == (24, 25, 6)
    special = combine((1, v) for (a, b), v in coeff.items() if b == 0)
    assert eval_rank(special) == 6 and len(span(orbit(special))) == 23
    invariant(special)
    print("B deformation", data)
    return coeff


if __name__ == "__main__":
    fibers()
    pencils()
    surface()
