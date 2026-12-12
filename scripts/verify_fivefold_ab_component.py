#!/usr/bin/env python3
"""An intrinsic 15-dimensional component and its crossing with C^rho_15.

Use --write to refresh the certificate. Otherwise reconstruct and compare.
Jacobi and its derivatives below are computed on Y5 in all 126 directions
by restricting Schouten brackets. All ranks and identities are over QQ
or a rational function field. No random or finite-field tests are used.
"""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

import sympy as S
from sympy.polys.matrices import DomainMatrix
import verify_intrinsic_orbit_test as T

A, P, R = T.action, T.P, T.R
CERTIFICATE = Path(__file__).resolve().parents[1] / "certificates/fivefold_ab_component.json"
t, u, v = S.symbols("t u v")
X = {10:t, 13:-t, 15:S.S.One, 23:t, 41:-t**2}
Y = {19:1, 45:-1, 52:-2, 62:-1, 77:-2, 93:1}
Z = {26:1}
B = {29:1}
C = {103:1}


def vector(x):
    return S.Matrix([x.get(i, 0) for i in range(126)])


def value(x, z):
    return {i:S.sympify(k).subs(t, z) for i,k in x.items()}


def serial(x):
    return [[int(i),str(S.factor(k))] for i,k in sorted(x.items()) if k]


def nonzero(x):
    return {k:S.factor(b) for k,b in x.items() if S.cancel(b) != 0}


@lru_cache(None)
def pair(i, j):
    return R.restricted_column(P.linearized(T.gaussian(5,i), T.gaussian(5,j)), 1)


def bracket(x, y):
    res = defaultdict(int)
    for i, a in x.items():
        for j, b in y.items():
            for k, h in pair(min(i,j), max(i,j)).items():
                res[k] += a*b*h
    return {k:a for k,a in res.items() if a}


def family():
    # The 1/2 is used for the symmetric polarization [F,F]/2.
    extension = {**X, **{j:u*k for j,k in Y.items()}, 26:v,
                 29:2*u*v/t, 103:32*u*u*v/(t*(t-1)**2)}
    obs = bracket(Y, C)
    assert obs
    res = nonzero(bracket(extension, extension))
    expected = {k:64*u**3*v*x/(t*(t-1)**2) for k,x in obs.items()}
    assert res == nonzero(expected)
    assert not nonzero(bracket(X, X)) and not nonzero(bracket(X, Y))
    assert not nonzero(bracket(Y, Y))
    return dict(X=serial(X), Y=serial(Y), extension=serial(extension),
                half_bracket_multiplier="32*u**3*v/(t*(t-1)**2)",
                obstruction=[[int(i),list(m),str(w)] for (i,m),w in sorted(obs.items())])


def jacobi_ranks(x, crossing):
    columns = [bracket(x, {i:1}) for i in range(126)]
    if crossing:
        columns.append(bracket(Y, C))
    keys = sorted(set().union(*columns))
    idx = {k:i for i,k in enumerate(keys)}
    assert all(S.sympify(w).is_Integer for col in columns for w in col.values())
    rows = {i:{idx[k]:S.ZZ(int(w)) for k,w in col.items()} for i,col in enumerate(columns)}
    M = DomainMatrix.from_dod(rows, (len(columns), len(keys)), S.ZZ).transpose()
    pivots = M.rref()[1]
    if crossing:
        assert len(pivots) == 111 and pivots[-1] == 126
    else:
        assert len(pivots) == 111
    return dict(full_jacobi_rank=len(pivots)-int(crossing), pivots=list(pivots),
                last_column_is_obstruction=crossing, number_of_rows=len(keys))


@lru_cache(None)
def evaluation():
    # p01=1 and p34 nonzero, so evaluation differentials in coordinates of
    # the additive chart have the same rank as in these coordinates.
    point = (1,2,3,4,4,5)
    assert P.evaluate(P.plucker[A.PAIRS.index((3,4))], point) == -1
    return S.Matrix([
        [P.evaluate(P.entry(T.gaussian(5,j),r,s), point) for j in range(126)]
        for r,s in combinations([0,1,2,4,5],2)
    ])


def sample(z, crossing):
    x = value(X, z)
    if not crossing:
        x.update(Y)
    jacobi = jacobi_ranks(x, crossing)
    x0 = vector(x)
    G = S.Matrix.hstack(*(D*x0 for D in A.lie_actions(5)))
    H = G.row_join(x0)
    M = H.row_join(vector(X).diff(t).subs(t,z))
    assert G.rank() == 13
    assert H.rank() == (13 if crossing else 14)
    assert M.rank() == (14 if crossing else 15)
    J = (evaluation()*M).rref()[1]
    assert len(J) == 10
    determinant = (evaluation()*M)[:,list(J)].det()
    assert determinant
    directions = M.row_join(vector(Y)).row_join(vector(Z)) if crossing else M
    assert directions.rank() == 126 - jacobi["full_jacobi_rank"]
    return dict(t=z, u=int(not crossing), v=0, point=serial(x), **jacobi,
                G_orbit_rank=13, H_orbit_rank=H.rank(), family_rank=M.rank(),
                tangent_pivots=list(directions.rref()[1]),
                evaluation_point=[1,2,3,4,4,5], evaluation_rank=len(J),
                evaluation_pivots=list(J), evaluation_minor=str(determinant))


def action():
    w = S.eye(5)[[3,4,2,0,1],:]
    g = S.eye(5)[[1,0,2,4,3],:]
    rho = {55:-S.S.Half, 86:S.S.Half, 88:-1/(2*t), 99:-S.S.Half, 103:8, 119:t/2}
    assert not any(A.pullback_matrix(5,w)*(vector(X)-16*t*vector(Z))+2*t*vector(rho))
    M = A.pullback_matrix(5,g)
    assert not any(M*vector(Y)+vector(Y))
    assert not any(M*vector(X)+t**2*vector(X).subs(t,1/t))
    # The second weight-18 plane follows by closure at t=-1 of the
    # C^z_18 family, see the proof in intrinsic-weight-ranks.tex.
    for j,k in [(43,18), (73,58), (75,76)]:
        assert M[:,j] == S.eye(126)[:,k]
    chars = [S.diag(1,0,0,-1,0), S.diag(0,1,0,0,-1), S.diag(0,0,1,0,0)]
    weights = [A.lie_action(5,h) for h in chars]
    assert all(h.is_diagonal() for h in weights)
    for x, wt in [(X,(1,1,0)), (Y,(0,0,0)), (Z,(1,1,-2))]:
        assert all(not any(h*vector(x)-r*vector(x)) for h,r in zip(weights,wt))
    fixed = defaultdict(list)
    for j in range(126):
        i,k,r = (int(h[j,j]) for h in weights)
        if i == k and not r:
            fixed[i].append(j)
    assert set(fixed) == set(range(-2,3)) and fixed[2] == [7]
    for i in (1,11):
        assert not any(A.lie_actions(5)[i]*vector(Y))
    raising = S.zeros(5)
    raising[3,1] = raising[4,0] = 1
    assert A.lie_basis(5)[11] == raising
    assert not any((A.lie_actions(5)[11]*vector(X)-(t+1)**2*S.eye(126)[:,7]).applyfunc(S.expand))
    return dict(rho_transport=w.tolist(), exchange=g.tolist(),
                S_fixed_weights=dict(sorted(fixed.items())),
                raising_image="(t+1)**2 E7")


def verify():
    return dict(family=family(), action=action(), smooth=sample(2,False),
                crossing=sample(5,True))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.loads(json.dumps(verify(), default=int))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: Y5 C^ab_15, S stabilizer, full tangent ranks, crossing and W0.")
