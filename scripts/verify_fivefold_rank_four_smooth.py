"""Euler lifts from a smooth fourfold with rank drop; exact rational checks."""
from itertools import combinations, combinations_with_replacement
import polyvectors as P
import verify_intrinsic_fourfold as W
from verify_fourfold_cut_extension import euler, restrict, span, substitute


def pf(left,right):
    def coefficient(i,j,k,m):
        def pair(a,b,c,d):
            return P.mul(P.entry(left,a,b), P.entry(right,c,d))
        return P.add(P.add(pair(i,j,k,m),pair(i,k,j,m),-1),pair(i,m,j,k))
    return {t:coefficient(*t) for t in combinations(range(6),4)}


def equations(V):
    # Partial derivatives at x2=x1, x4=x3 give J0,J1 on the fourfold.
    # Rows are coefficients of s*J1-t*J0.
    rows = {}
    for i,j in combinations_with_replacement(range(len(V)),2):
        for k,q in enumerate(P.linearized(V[i],V[j])):
            for l,ix in enumerate((4,2)):
                for m,y in substitute(P.diff(q,ix),4).items():
                    rows.setdefault((k,m),{})[l,i,j] = (1 if i==j else 2)*(-1)**l*y
    return span(rows.values())


def vanish_on_cell(q, infinity):
    # The two fivefolds are x2=x1 or x4=x3 respectively.
    if not infinity:
        return not substitute(q,5)
    r = {}
    for (a,b,c,d,e,f),v in q.items():
        k = (a,b,c,d+e,f)
        r[k] = r.get(k,0)+v
    return not any(r.values())


def tangent(V, s):
    # Check that translation in x0 belongs to the leaf distribution.
    for i,j in combinations_with_replacement(range(len(V)),2):
        R,S = pf(V[i],V[j]),pf(V[j],V[i])
        for I in R:
            if 0 not in I:
                assert vanish_on_cell(P.add(R[I],S[I]),s)


def check_orbit(q):
    assert not any(P.linearized(q,q))
    q5 = restrict(q,5)
    assert any(pf(q5,q5).values())
    # Infinitesimal action in the p34 cell, now with x2=x1.
    order = [2,3,4,0,1]
    fields = []
    for i,j in P.labels:
        r = P.vf(order[i],order[j])
        if i==j:
            r = P.badd(r,P.vf(1,1),-1)
        fields.append(r)
    tangency = span([{(0,j):t for j,t in substitute(P.add(f[2],f[1],-1),5).items()}
                     for f in fields])
    assert len(tangency.relations)==15
    vec = []
    for w in tangency.relations:
        T = [{} for _ in range(6)]
        for i,c in w.items():
            T = P.badd(T,fields[i],c)
        vec.append([substitute(T[i],5) for i in [0,1,3,4,5]]+[{}])
    assert len(span([P.sparse_column(P.lie_derivative(v,q5)) for v in vec]))==15
    assert len(span([P.sparse_column(P.linearized(q5,restrict(b,5)))
                     for b in euler(5)]))==111
    M = pf(q5,q5)
    assert len(span([{(0,m):c for m,c in sum_one(v,M).items()} for v in vec]))==15
    # diag(2,1,0,-2,-1) has derivative -q5.
    f = [{} for _ in range(6)]
    for i,c in enumerate([2,1,0,-2,-1]):
        f = P.badd(f,P.vf(order[i],order[i]),c)
    v = [substitute(f[i],5) for i in [0,1,3,4,5]]+[{}]
    assert not any(P.badd(P.lie_derivative(v,q5),q5))
    print('orbit 15, tangent 126-111, leaf test 15, diagonal weight -1')


def sum_one(v,M):
    r = {}
    t = tuple(range(5))
    for j in t:
        r = P.add(r,P.mul(v[j],M[t[:j]+t[j+1:]]),(-1)**j)
    return r


def verify():
    basis,coords,fields = W.model()
    lifts = [P.badd(W.zero(),v,-1) for v in euler(4)]
    assert all(restrict(v,4)==q for v,q in zip(lifts,basis,strict=True))

    def lift(v,w):
        err,row = coords.solve(P.sparse_column(P.wedge(v,w)))
        assert not err
        return W.linear_combination(lifts,row)

    a,b,c,d,e,_,h,z = fields
    dbl = [lift(b,x) for x in (h,z,a,c,d)]
    for i,j in combinations_with_replacement(range(5),2):
        R,S = pf(dbl[i],dbl[j]),pf(dbl[j],dbl[i])
        assert all(not P.add(R[I],S[I]) for I in R if 0 not in I)
    sem = equations([lift(h,z)])
    assert len(sem)==2
    V = [lift(e,h),lift(e,z),lift(e,a),lift(d,P.badd(h,z))]
    eq = equations(V)
    assert len(eq)==7
    for l,r in [(0,1),(1,11)]:
        assert not eq.solve({(l,0,0):r,(l,0,1):-r-1 if l==0 else -16,
                             (l,1,1):1 if l==0 else 5})[0]
    print('Jacobi column spans 2 and 7, required polynomials verified')
    q = P.badd(V[0],V[1])
    # diag(6,1,-4,-4,1) preserves M_0 and is tangent when tau=0.
    field = [{} for _ in range(6)]
    for i,c0 in enumerate([6,1,-4,-4,1]):
        k = [2,3,4,0,1][i]
        field = P.badd(field,P.vf(k,k),c0)
    v = [substitute(field[j],5) for j in [0,1,3,4,5]]+[{}]
    q5 = restrict(q,5)
    assert any(v) and not sum_one(v,pf(q5,q5))
    assert all(vanish_on_cell(r,True) for r in pf(q,q).values())
    assert all(vanish_on_cell(r,True) for r in pf(V[3],V[3]).values())
    assert all(vanish_on_cell(P.add(v,pf(V[3],q)[I]),True) for I,v in pf(q,V[3]).items())
    tangent([P.badd([P.add({},u,5) for u in V[0]],V[1],11)],True)
    check_orbit(P.badd(q,V[3]))


if __name__ == '__main__':
    verify()
