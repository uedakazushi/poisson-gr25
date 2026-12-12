#!/usr/bin/env python3
"""Exact rational identities for the C18 transporters and all leaf charts.

2026-12-12 / v0.61. The input chart is matched to the Euler-based certificate
of verify_fivefold_s_zero_geometry.py. The intrinsic line argument, analytic
continuation, and scheme-theoretic statements are proved in the paper.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

import sympy as S

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'certificates/fivefold_s_zero_geometry.json'
OUTPUT = ROOT / 'certificates/fivefold_s_zero_moduli.json'
X, Y, R, W, Q = Z = S.Matrix(S.symbols('X Y R W Q'))
t, a, b, c, k, u, d = S.symbols('t a b c k u d')
s, L, O, rho = S.symbols('s L O rho')
xi, eta, zeta, tau, q = chart = S.Matrix(S.symbols('xi eta zeta tau q'))
pairs = list(combinations(range(5), 2))
delta = t-c*u


def skew(entries):
    out = S.zeros(5)
    assert len(entries) == len(pairs)
    for (i, j), f in zip(pairs, entries):
        out[i, j], out[j, i] = f, -f
    return out


def compare(left, right):
    assert left.shape == right.shape
    for f in left-right:
        assert S.cancel(f) == 0, S.factor(f)


def move(matrix, variables, target):
    jac = S.Matrix(target).jacobian(variables)
    return jac * matrix * jac.T


def model(z, t, a, b, c, k, u):
    X, Y, R, W, Q = z
    d = k*(t+1)
    A, B, P = u*W+t, u*W+1, u*W**2+(t+1)*W+c
    return skew([(1-t)*R*X, u*R**3, R**2*B, (t-1)*W*X-d*X-R*Y*(1+k*u),
                 R**2*A, R*P, b-a*X-Y*(W+c+d+k*u*W), 0,
                 R*((W-k)*A-k), (W-k)*P-a*R])


def invariants(t, a, b, c, k, u):
    return S.Matrix([(1+t+2*k*u)/(1-t), k*u/(1-t)**2,
                     (t-c*u)/(1-t)**2, a*b*u**3/(1-t)**6])


def horizontal(matrix, f, h):
    ids = [0, 1, 4]
    base = S.Matrix([matrix[i, j] for i, j in combinations(ids, 2)])
    compare(base.jacobian([R, W]),
            S.Matrix([[(f-h)*X, 0], [-(f+k*u)*Y, (h-f)*X], [0, -(f+k*u)*Y]]))
    x, y, z, r, w = S.symbols('x y z r w')
    # In these coordinates the fiber transform is (R,W)=(r-wy/z,w/z).
    expr = move(matrix, Z, [X+Y**2/Q, Y/Q, 1/Q])
    coeff = S.Matrix([expr[i, j] for i, j in combinations(range(3), 2)])
    coeff = coeff.xreplace({X:x-y*y/z, Y:y/z, Q:1/z, R:r-w*y/z, W:w/z})
    F, J = (f-h)*x*z+(h+k*u)*y*y, (f+k*u)*y*z
    compare(coeff.jacobian([r, w]), S.Matrix([[F, 0], [J, F], [0, J]]))
    return [str(F), str(J)]


def transporters(matrix):
    result = []
    weyl = S.Matrix([-1/X, -Y/X, -R/X, W-Y*R/X, Q+Y**2/X])
    inv = invariants(t, a, b, c, k, u)
    for eps, (f, h, aa, bb) in enumerate([(1, t, a, b), (t, 1, -b, a)]):
        sign = (-1)**eps
        target = weyl.copy() if eps else Z.copy()
        target[3] += s
        n = f-u*s
        obstruction = (k+s)*n-sign*k
        tt, cc = (h-u*s)/n, (c-(1+t)*s+u*s*s)/n
        goal = n*model(Z, tt, aa/n, bb/n, cc, k+s, u/n)
        extra = skew([0, 0, 0, 2*X, 0, 0, Y, 0, R, 0])*obstruction
        actual = move(matrix, Z, target)
        compare(actual, (goal+extra).xreplace(dict(zip(Z, target))))
        coeff = horizontal((goal+extra).applyfunc(S.cancel).subs(s, 0), f, h)
        multiplier = n*L*O/rho
        shifted = invariants(tt, rho*O*aa/n, rho*L*bb/n, rho*cc, rho*(k+s), u/(rho*n))
        compare(shifted, S.diag(sign, sign, 1, sign*multiplier)*inv +
                S.Matrix([0, u*obstruction/(1-t)**2, 0, 0]))
        result.append({'epsilon':eps, 'shift_condition':str(obstruction),
                       'p34_or_p04_horizontal_F_J':coeff,
                       'ten_brackets_and_four_invariants':True})
    scaled = S.Matrix([L*X/O, L*Y, rho*R/O, rho*W, L*O*Q])
    compare(move(matrix, Z, scaled),
            L*O/rho*model(scaled, t, rho*O*a, rho*L*b, rho*c, rho*k, u/rho))
    return result


def leaves(matrix):
    affine = S.Matrix([X/R, Y-W*X/R, 1/R, -W/R, Q+W*Y/R])
    affine_matrix = skew([0, -u, -1, -k*u*eta, -t, -c, b+c*k*xi-k*(t+1)*eta,
                          0, k*((t+1)*zeta-u*tau), a+c*k*zeta])
    compare(move(matrix, Z, affine), affine_matrix.xreplace(dict(zip(chart, affine))))
    F = (delta*q-a*(t*xi-u*eta)+b*(zeta-u*tau)
         +k*(c*xi*(zeta-u*tau)+eta*(u*tau-(t+1-c*u)*zeta)))
    compare(affine_matrix*S.Matrix([F]).jacobian(chart).T, S.zeros(5, 1))
    numerator = S.cancel(R**2*F.xreplace(dict(zip(chart, affine))))
    p = u*W**2+(t+1)*W+c
    # In the p13 frame A0=X, B0=XW-RY, C0=R, r=RQ+WY, y=Y, s=W, z=1.
    pl = (delta*R*(R*Q+W*Y-k*Y)-a*R*(u*(X*W-R*Y)+t*X)
          +k*((u*W+1)*(X*W-R*Y)+(t*W+c)*X)+b*R*(u*W+1))
    assert S.cancel(pl-numerator) == 0
    assert S.cancel(numerator.subs(R, 0)-k*X*p) == 0
    A, B = eta-c*xi, zeta-u*tau
    q0 = q-k*u*eta*tau-(a+c*k*B)*xi
    compare(move(affine_matrix.subs(t,c*u), chart, [xi,tau,A,B,q0]),
            skew([-1,0,0,0,0,0,0,0,b-k*A,k*B-a*u]))
    field = [(t-1)*W*X-k*(t+1)*X, b-a*X-Y*((1+k*u)*W+c+k*(t+1)), (W-k)*p]
    compare(matrix.subs(R,0), skew([0,0,0,field[0],0,0,field[1],0,0,field[2]]))
    v = S.Symbol('v')
    assert S.cancel((-field[2]/W**3).subs(W,1/v) -
                    (k*v-1)*(u+(t+1)*v+c*v*v)) == 0
    x, y, z, w, q1 = S.symbols('x y z w q1')
    J = xi*tau-eta*zeta
    p24 = S.Matrix([xi-eta*J/q, eta/q, zeta-tau*J/q, tau/q, 1/q])
    inv = {xi:x-(y*z-x*w)*y/q1, eta:y/q1, zeta:z-(y*z-x*w)*w/q1,
           tau:w/q1, q:1/q1}
    compare(p24.xreplace(inv), S.Matrix([x,y,z,w,q1]))
    full = move(affine_matrix, chart, p24).xreplace(inv).applyfunc(S.cancel)
    assert all(S.denom(e)==1 for e in full)
    compare(full.subs({y:0,w:0,q1:0}), skew([0,-u,0,0,0,0,0,0,0,0]))
    return {'p12_ten_brackets':[str(affine_matrix[i,j]) for i,j in pairs],
            'p12_central_polynomial':str(F), 'delta_zero_split':True,
            'p13_on_D_vector_field_X_Y_W':list(map(str,field)),
            'p23_infinity_chart_velocity':True, 'p24_full_tensor_polynomial':True,
            'p24_exceptional_x_z':'-u', 'pencil_on_D_in_p13_frame':str(k*X*p)}


def compute():
    raw = json.loads(INPUT.read_text())['all_ten_chart_brackets']
    symbolic = model(Z,t,a,b,c,d/(t+1),u)
    assert raw == {f'{i},{j}':str(symbolic[i,j]) for i,j in pairs}
    matrix = model(Z,t,a,b,c,k,u)
    return {'date':'2026-12-12', 'version':'v0.61',
            'input_sha256':sha256(INPUT.read_bytes()).hexdigest(),
            'source_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'moduli_open':'(t^2-1)(1+ku)(t+ku) != 0',
            'leaves_open':'t+1 != 0',
            'transporter_checks':transporters(matrix),
            'leaf_checks':leaves(matrix)}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    result = compute()
    if parser.parse_args().write:
        OUTPUT.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result == json.loads(OUTPUT.read_text()), 'certificate mismatch'
    print('PASS: C18 transporters, quotients, affine and projective leaf charts')
