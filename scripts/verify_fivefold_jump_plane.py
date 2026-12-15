#!/usr/bin/env python3
"""Plane at M9(1), all orbit and Jacobi ranks, and the ordered horizontal roots."""

from argparse import ArgumentParser
import json

import sympy as S

from verify_fivefold_b_constants import CAP, chart, pfaffians
from verify_fivefold_b_local import minor
from verify_fivefold_mixed_double import M9, R9, one, t
from verify_fivefold_mixed_smooth import e
from verify_fivefold_nonvertical_e5 import (
    A, E, F, P, Q, V, at, bracket, col, evaluate, orbit, rank, symtensor,
)
from verify_fivefold_quintic_local import convert, sample, span

DEST = Q.CERTIFICATE.with_name("fivefold_jump_plane.json")
a, b, c, d, f = chart
u, v = S.symbols("u v")
Z = S.Integer(1)


def plane(x, y, unit=Z):
    return M9(unit, unit, unit) | {1: x, 22: y}


def origin():
    q = at(M9(Z, Z, Z))
    s = at(R9(Z, Z, Z))
    h = at({12: -Z/2, 40: -Z, 71: Z, 34: -Z/2, 64: -Z/2, 97: Z})
    axes = [h, s, E[1], E[22]]
    assert all(not bracket(q, z) for z in axes)
    j = [bracket(q, z) for z in E]
    obs = [bracket(s, s)]+[bracket(x, y) for x in axes[:2] for y in axes[2:]]
    g = orbit(q)
    return dict(
        G=rank(g, 13), H=rank(g+[col(q)], 13), tangent=rank(g+list(map(col, axes)), 17),
        Jacobi=rank(j, 109), augmented=rank(j+obs, 114),
    )


def groups():
    x = e(2, 4)-e(4, 1)
    y = S.diag(1, -1, 3, -1, 1)/2
    assert y*x-x*y == x and [int((x**i).rank()) for i in range(1, 4)] == [2, 1, 0]
    row = plane(u, v)
    z = S.SparseMatrix(126, 1, {(i, 0): r for i, r in row.items()})
    assert A.lie_action(5, x)*z == S.zeros(126, 1)
    assert A.lie_action(5, y)*z == -z
    alpha, beta, rho = S.symbols("alpha beta rho")
    diag = S.diag(alpha, beta, rho, 1/alpha, 1/beta)
    pull = A.pullback(5, diag, row)
    assert set(pull) == {i for i in row if row[i]}
    for i in pull:
        weight = beta**2 if i in (12, 40, 71) else 1/(beta*rho)
        if i in (1, 22):
            weight = alpha**2*beta/rho
        assert not S.cancel(pull[i]-row[i]*weight)
    s = S.Symbol("s")
    exp_x = S.eye(5)+s*x+s**2*x**2/2
    frame = S.Matrix([[a, b], [b, c], [d, f], [1, 0], [0, 1]])
    move = exp_x*frame
    horizontal = move[:2, :]*move[3:, :].inv()
    for left, right in [
        (horizontal[1, 1], c/(1-s*c)), (horizontal.det(), (a*c-b**2)/(1-s*c)),
    ]:
        assert not S.cancel(left-right)
    assert A.pullback(5, S.diag(-1, 1, 1, -1, 1), row) == {i: r for i, r in row.items() if r}
    return {str(i): str(S.cancel(pull[i]/row[i])) for i in pull}


def all_ranks():
    q = V.combine(plane(one, t, one), E)
    g = orbit(q)
    d = V.combine({22: one}, E)
    ms = [convert(c0) for c0 in [g, g+[col(d)], [bracket(q, z) for z in E]]]
    out = {}
    for name, m, size, expected in zip(
        ["G", "frame", "Jacobi"], ms, [14, 15, 111], [[-2], [], [-1, 0]]
    ):
        m0, n0 = minor(m, size)
        m1, n1 = minor(m, size, reverse=True)
        common = m0.gcd(m1)
        roots = []
        for p, _ in common.factor()[1]:
            assert p.degree() == 1
            roots.append(-p[0]/p[1])
        assert sorted(roots) == expected
        checks = {str(r): len(span(sample(m, r))) for r in sorted(roots)}
        assert all(k == size for k in checks.values())
        out[name] = dict(first=n0, second=n1, gcd=str(common), checks=checks)
    q = at(plane(0, 1))
    g = orbit(q)
    out["infinity"] = dict(
        G=rank(g, 14), frame=rank(g+[col(E[1])], 15),
        Jacobi=rank([bracket(q, z) for z in E], 111),
    )
    out["evaluation"] = rank(evaluate(orbit(at(plane(1, 0)))), 10)
    return out


def chart_matrix():
    q = symtensor(plane(u, v))
    assert all(not S.expand(z) for z in bracket(q, q).values())
    m = S.zeros(5)
    for (i, j), poly in zip(P.pairs, q):
        if j < 5:
            m[i, j] = S.factor(sum(z*S.prod(x**n for x, n in zip(chart, mon))
                                   for mon, z in poly.items()))
            m[j, i] = -m[i, j]
    return m


def normalization():
    m = chart_matrix()
    delta = a*c-b*b
    A0, B0, C0 = m[0, 1], m[0, 2], m[1, 2]
    assert S.expand(B0**2-4*A0*C0-4*c**2*delta**2) == 0
    p = pfaffians(m)
    assert S.expand(p[3]-b*c*(4*u+v)*delta**2/2) == 0
    assert S.expand(p[4]+(4*a*c*u+b*b*v)*delta**2/2) == 0
    theta = A0*p[3]**2+B0*p[3]*p[4]+C0*p[4]**2
    assert S.expand(theta-2*b*c**2*u*(u+v)*delta**6) == 0
    g = S.Matrix([[c, -b], [3*b*c, b*b-4*a*c]])
    l = CAP.linear(g, 1)
    q = (l*m*l.T).applyfunc(S.factor)
    shear = CAP.shear(q[2, 3]/q[0, 2], -q[0, 4]/q[0, 2])
    q = (shear*q*shear.T).applyfunc(S.factor)
    assert not any(q[i, j] for i, j in [(0, 1), (1, 2), (0, 4), (2, 3)])
    B, x, y, z, w, h = [q[i, j] for i, j in
                       [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4), (3, 4)]]
    assert [B, x, y, z] == [-32*c**3*delta**3, 2*b*c*delta,
                            4*c*u*delta**3, -4*b*c*(u+v)*delta**3]
    assert S.cancel(B/g.det()**2) == S.expand(-2*c*delta)
    assert all(S.Poly(j, d, f).total_degree() == 1 for j in (w, h))
    det = S.factor(S.Matrix([w, h]).jacobian([d, f]).det())
    assert det == 128*c**3*(u-v)*delta**5
    assert S.factor(w.diff(d)) == 120*b*c**3*delta**2
    assert S.cancel((4*y*(B*h+y*z-x*w)+3*x*z**2).subs(v, u)) == 0
    return dict(normalized=[str(j) for j in (B, x, y, z, w, h)], determinant=str(det))


def normalized_conditions():
    B, x, y, z, w, h = S.symbols("B x y z w h")
    rho, nu = S.symbols("rho nu")
    q = CAP.matrix([0, B, 0, x, 0, y, z, 0, w, h])
    l = CAP.linear(S.diag(1, rho), nu)
    expected = CAP.matrix([0, rho**2*B, 0, nu*x, 0, nu*rho*y, nu*rho**2*z,
                           0, nu*rho**3*w, nu**2*rho*h])
    assert l*q*l.T == expected
    M = B*(x*w-y*z)
    R = B**3*x*w
    K = B**2*h+B*y*z
    phi = B**6*(x*z**3+y**3*w)
    s = R-B**2*M
    j = B**2*K-R
    form = 16*s*j**2+12*phi*j+9*R*s**2
    L = B*h+y*z-x*w
    ordered = (4*y*L+3*x*z**2, 4*z*L+3*y**2*w)
    assert not S.expand(form-B**9*S.prod(ordered))
    assert form.subs({B: 1, x: 0, y: 1, z: 1, w: 0, h: 0}) == 16
    assert S.Matrix(ordered).jacobian([y, z]).subs(
        {B: 1, x: 0, y: 0, z: 0, w: 0, h: 1}
    ) == S.eye(2)*4
    assert int(S.Poly(form).total_degree()) == 15
    return dict(ordered=list(map(str, ordered)), degree=15)


def ordered_inverse():
    # Check the actual reconstruction of the first four coefficients.
    B, x, y, z, w, h = S.symbols("B x y z w h")
    delta = a*c-b**2
    B1, x1 = -32*c**3*delta**3, 2*b*c*delta
    i = x*z/y**2
    r, rho0 = S.symbols("r rho0")
    y1 = 4*c*delta**3
    z1 = -4*b*c*delta**3
    charts = {
        "plane": (1, -1-2*i*delta**2/b**2),
        "slope": (-b**2*(1+r)/(2*i*delta**2), -r*b**2*(1+r)/(2*i*delta**2)),
    }
    for uu, vv in charts.values():
        rho = y1*uu*x/(x1*y)
        mult = B1/(rho**2*B)
        nu = x1/(mult*x)
        assert S.cancel(mult*nu*rho**2*z-z1*(uu+vv)) == 0
        assert S.cancel(mult*nu*rho*y-y1*uu) == 0
    mult = B1/(rho0**2*B)
    nu = x1/(mult*x)
    inf_v = mult*nu*rho0**2*z/z1
    minus_u = mult*nu*rho0*y/y1
    return dict(plane_v=str(charts["plane"][1]), slope_u=str(charts["slope"][0]),
                infinity_v=str(S.factor(inf_v)), minus_one_u=str(S.factor(minus_u)))


def main():
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = dict(origin=origin(), characters=groups(), ranks=all_ranks(),
                chart=normalization(), hypersurface=normalized_conditions(), inverse=ordered_inverse())
    raw = json.dumps(data, sort_keys=True, indent=2)+"\n"
    if args.write:
        DEST.write_text(raw)
    else:
        assert DEST.read_text() == raw
    print("M9(1) plane: full local rings, orbit parameters and evaluation images")


if __name__ == "__main__":
    main()
