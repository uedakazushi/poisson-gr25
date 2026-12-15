#!/usr/bin/env python3
"""The two components containing the plane at B(-32/3) and a transverse cut."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json

from flint import fmpq_mat
import sympy as S

from verify_fivefold_b_special import (
    CERTIFICATE as SOURCE, E, F, L, NAMES, V, W, bracket, col, normal_basis, orbit,
    serialize, span,
)
from verify_fivefold_omega8_tori import OMEGA
from verify_intrinsic_orbit_action import pullback
from verify_fivefold_torus_exhaustion import ids, zero, m, n, p, q

CERTIFICATE = SOURCE.with_name("fivefold_b_special_plane.json")
NEGATIVE = (48, 105, 123)


def combine(y):
    return V.combine(y, E)


def sum_rows(*terms):
    out = {}
    for y, v in terms:
        L.accumulate(out, y, v)
    return out


def wt(i):
    a, b, c = W[i]
    assert a == b+c
    return 1+a+c


def limits(qrow):
    z = S.symbols("z")
    B = -S.Rational(21, 20)*(z-1)
    C = B/z
    h = S.Rational(1, 2)
    g = S.Matrix([[1, 0, 0, 0, 1], [0, -h, 0, -h, 0], [0, C, 1, B, 0],
                  [0, -h, 0, h, 0], [1, 0, 0, 0, -1]])
    assert g.T*OMEGA*g == OMEGA and g.det() == 1
    G = g.inv().applyfunc(S.cancel)
    inds = ids("000")
    assert inds == [19, 45, 52, 62, 77, 82, 93, 95]
    L0, L1 = zero()[:2]
    assert L0.diff(q) == S.eye(8)[:, 2] and L1.diff(q) == S.eye(8)[:, 0]
    K = 2*L0.jacobian([m, n, p])
    assert K.rank() == 3
    assert K.row_join(L0.diff(q)).rank() == K.row_join(L1.diff(q)).rank() == 4
    # The three common vectors span the kernel of the restricted polarization.
    for row in K.T.tolist():
        v = combine({i: F(int(x)) for i, x in zip(inds, row) if x})
        assert all(not bracket(v, E[i]) for i in inds)
    X = K*S.Matrix([5, 5/(3*(z-1)), -S.Rational(5, 3)])

    def move(row):
        raw = pullback(5, G, {i: v for i, v in zip(inds, row) if v})
        return {i: S.factor(v) for i, v in raw.items() if S.cancel(v)}

    U = move(X)
    low = {i: v for i, v in U.items() if wt(i) <= 0}
    assert low == {i: S.Rational(str(v)) for i, v in qrow.items()}
    Y = [move(K[:, 0]), move(L0.diff(q)), move(L1.diff(q))]
    expected = [[-2*B*C, (B-C)/2, 0], [2*B*C, 0, C/2], [-2*B*C, 0, C]]
    for y, w in zip(Y, expected):
        assert all(wt(i) >= -2 for i in y)
        assert all(S.cancel(y.get(i, 0)-v) == 0 for i, v in zip(NEGATIVE, w))
    fixed = [i for i, (a, b, c) in enumerate(W) if a == b+c]
    assert min(map(wt, fixed)) == -2
    assert max(map(wt, fixed)) == 4
    assert [i for i in fixed if wt(i) == -2] == list(NEGATIVE)

    # Differentiate the two arcs through (b,h,i)=(1,2,3) in the plane.
    velocities = []
    for r, z0 in enumerate([S.Rational(100, 63), -S.Rational(11, 63)]):
        shift = 4/(B-C)
        scale = (6 if r == 0 else 3)/C
        Z = {i: S.cancel(shift*Y[0].get(i, 0)+scale*Y[r+1].get(i, 0))
             for i in set(Y[0]) | set(Y[r+1])}
        assert [Z[i].subs(z, z0) for i in NEGATIVE] == [1, 2, 3]
        vec = {}
        for row, degree in [(U, 1), (Z, -1)]:
            for i, value in row.items():
                if wt(i) == degree:
                    vec[i] = F(str(value.subs(z, z0)))
        velocities.append(vec)
    return K.tolist(), velocities


def jets(D, normals):
    data = {(i,): combine(x) for i, x in enumerate(normals)}
    residual = {}
    for k in range(2, 5):
        cols = {}
        for i, j in combinations_with_replacement(data, 2):
            if len(i)+len(j) != k:
                continue
            key = tuple(sorted(i+j))
            rhs = bracket(data[i], data[j])
            L.accumulate(cols.setdefault(key, {}), rhs, -F(1, 2) if i == j else -F(1))
        for mon, rhs in cols.items():
            rem, corr = D.solve(rhs)
            if k < 4 and corr:
                data[mon] = combine(corr)
            for index, v in rem.items():
                residual.setdefault(index, {})[mon] = v
    return residual


def initial(rows):
    mons = [a for k in range(5) for a in combinations_with_replacement(range(4), k)]
    R = fmpq_mat([[row.get(key, 0) for key in mons] for row in rows.values()])
    B, rank = R.rref()
    vectors = []
    for j in range(rank):
        v = {a: B[j, i] for i, a in enumerate(mons) if B[j, i]}
        for a in mons:
            w = {tuple(sorted(a+b)): y for b, y in v.items() if len(a+b) <= 4}
            if w:
                vectors.append([w.get(key, 0) for key in mons])
    H, h = fmpq_mat(vectors).rref()
    x, y, w, t = z = S.symbols("x y w t")
    forms = {k: [] for k in range(2, 5)}
    jets4 = []
    for j in range(h):
        v = {a: H[j, i] for i, a in enumerate(mons) if H[j, i]}
        jets4.append({"".join(str(z[i]) for i in a): str(c)
                      for a, c in v.items()})
        k = len(next(iter(v)))
        expr = sum(S.Rational(str(c))*S.prod(z[i] for i in a)
                   for a, c in v.items() if len(a) == k)
        forms[k].append(S.factor(expr))
    assert [len(forms[k]) for k in forms] == [6, 16, 32]
    gb = S.groebner(sum(forms.values(), []), *z, order="grlex", domain=S.QQ)
    leaders = {p.LM(order=gb.order).as_expr() for p in gb.polys}
    assert leaders == {x**2*t**3, x**4, x**3*t, t**2*w, x*y, x*w, y**2,
                       w*y, t*y, w**2}
    for r in [S.Rational(-1141, 500), S.Rational(364, 55)]:
        assert all(S.cancel(v.subs({x: r, t: 1, y: 0, w: 0})) == 0
                   for v in sum(forms.values(), []))
    return dict(relations_mod_degree_five=jets4,
                forms={str(k): list(map(str, v)) for k, v in forms.items()},
                leading=sorted(map(str, leaders)))


def compute():
    Q, ns, _ = normal_basis()
    coords = span([col(x) for x in E])
    qrow = coords.solve(col(Q))[1]
    assert [set(map(wt, coords.solve(col(x))[1])) for x in ns] == [
        {j} for j in (0, 1, -2, 2, -1, 0, 0, 0, -2, -2, -1)]
    assert "".join(NAMES) == "usbcdefghij"
    assert not bracket(ns[3], ns[3])
    frame, vel = limits(qrow)
    row = sum_rows((qrow, F(1)), (dict(zip(NEGATIVE, [F(1), F(2), F(3)])), F(1)))
    point = combine(row)
    assert not bracket(point, point)
    D = span([bracket(point, e) for e in E])
    T = span(orbit(point)+[col(point)])
    assert len(D) == 107 and len(T) == 13 and len(span(orbit(point))) == 12
    G = span(orbit(point))
    T = span(orbit(point)+[col(E[i]) for i in NEGATIVE])
    assert len(T) == 15
    basis = []
    for r in D.relations:
        z = combine(r)
        if T.add(col(z), 18+len(basis))[0]:
            basis.append(r)
    assert len(T) == 19
    slopes = []
    for arc in vel:
        rem, v = T.solve(col(combine(arc)))
        assert not rem
        slopes.append([v.get(i, F(0)) for i in range(18, 22)])
    for v, r in zip(slopes, [F(-1141, 500), F(364, 55)]):
        assert v[1] == v[2] == 0 and v[3] and v[0]/v[3] == r
    report = initial(jets(D, basis))
    return dict(frame=[[str(x) for x in r] for r in frame],
                velocities=list(map(serialize, vel)),
                slopes=[list(map(str, r)) for r in slopes],
                basis=list(map(serialize, basis)), initial=report,
                orbit_columns=G.selected, jacobi_columns=D.selected)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    assert __debug__
    data = compute()
    if options.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2, sort_keys=True)+"\n")
    assert data == json.loads(CERTIFICATE.read_text())
    print("B(-32/3): two components of the plane and the transverse cut verified")
