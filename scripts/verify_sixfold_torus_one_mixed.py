#!/usr/bin/env python3
"""The two mixed-sign pieces of plane 4."""
from argparse import ArgumentParser
from pathlib import Path
import json

from verify_sixfold_torus_one_root import (
    P, S, N, PRIME, minor_certificate, br, combine, extras, base, equations, x, b
)

DEST = Path(__file__).resolve().parents[1]/"certificates"/"sixfold_torus_one_mixed.json"


def piece(sign):
    i,j,k,l,h = S.symbols("A B C D H")
    vals = [0]*12 + [i,-j-(sign+1)*l,j,k,sign*l,l,0,0,0,-h,h,0,1,0,0,0,0,0,0,4*(k*k-l*l)]
    Y = [i,j,k,l,h]
    at = dict(zip(Y,[3,5,7,11,13]))
    plus,minus,_ = extras(4)
    basis = base+plus+minus
    p = combine(basis,vals)
    pf = S.factor(sum(v*S.prod(x**i for x,i in zip(N.X,m)) for m,v in P.bivector_pfaffian(p).items()))
    assert pf and pf.subs(at)
    z,eq = equations(4)
    X = list(x)+z+list(b)
    sub = dict(zip(X,vals))
    assert all(not S.expand(f.xreplace(sub)) for f in eq)
    M = S.Matrix(eq).jacobian(X).xreplace(sub)
    r = M.to_DM().rank()
    assert r==(24 if sign==1 else 25)
    val0 = [int(S.sympify(v).subs(at)) for v in vals]
    p0 = combine(basis,val0)
    G = [P.sparse_column(P.lie_derivative(v,p0)) for v in P.vectors]
    T = [P.sparse_column(combine(basis,[int(S.diff(v,y).subs(at)) for v in vals])) for y in Y]
    J = [br(p0,q) for q in P.B]
    tests = dict(orbit=minor_certificate(G),sat=minor_certificate(G+T),jacobi=minor_certificate(J))
    assert [d["rank_mod_prime"] for d in tests.values()]==[21,25,202+r]
    if sign==1:
        for col in M.subs(at).nullspace():
            den = S.lcm([z.q for z in col])
            coeff = [int(den*z) for z in col]
            v = combine(basis,coeff)
            assert not br(p0,v)
            if P.rank_columns(J+[br(v,v)],p=PRIME)>226:
                tests["extra"] = coeff
                tests["obstruction"] = minor_certificate(J+[br(v,v)])
                break
        assert "extra" in tests
    return dict(sign=sign,pfaffian=str(pf),fixed_rank=r,tests=tests)


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    data = json.dumps(dict(prime=PRIME,pieces=[piece(sign) for sign in (1,-1)]),indent=2)+"\n"
    if args.write:
        DEST.write_text(data)
    assert DEST.read_text()==data
    print("Verified the two mixed-sign 25-folds of plane 4.")
