#!/usr/bin/env python3
"""Exact four-parameter family, tangent separation and fixed scheme at q30.

The family and extra first-order family use the full 40-dimensional fixed
space for a_*.  All coefficient identities are over Q.  Only a LOWER bound
on the rank of the full 252-direction Jacobi derivative uses a prime field.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
from pathlib import Path
import json
from flint import fmpq, nmod_mat
import sympy as S
import polyvectors as P
import verify_sixfold_q30_completion as C
from verify_sixfold_q30_candidates import tensor, polarized

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'sixfold_q30_new_component.json'
X,Y,Z,t = S.symbols('X Y Z t')
PARAMETERS = X,Y,Z,t
ORIGIN = 279,140,5,0
PRIME = 65521
Span, add = C.L.Span, C.L.accumulate
J = C.L.J


def fixed_basis():
    source = Span()
    for i,v in enumerate(P.B):
        source.add(P.sparse_column(v),i)
    assert len(source) == 252
    roots = [J.from_matrix(r) for r in C.Q.STABILIZER]
    delta = Span()
    for i in source.selected:
        column = {(j,k):c for j,g in enumerate(roots)
                  for k,c in P.sparse_column(P.lie_derivative(g,P.B[i])).items()}
        delta.add(column,i)
    assert len(delta) == 212 and len(delta.relations) == 40
    rows = [C.L.primitive(r) for r in delta.relations]
    for row in rows:
        v = J.from_B(row)
        assert not any(any(P.lie_derivative(g,v)) for g in roots)
    return rows


def coordinates():
    beta = 15*X-14*Y
    alpha = 4/(175*Z)
    n = {0:1372*Y/(25*X), 2:28*Y*(5*X-7*Y)/(3125*X), 3:-14*X/(25*Z),
         7:42*beta/(625*X), 16:28*(10*X-21*Y)/(25*X), 17:-28*beta/(25*X),
         18:-28*beta/(625*X), 23:X/Z, 36:1}
    b = {3:-8*X/(625*Z**2), 6:28*Y/(625*Z), 7:56/(3125*Z), 8:-98/(25*Z),
         16:16/(125*Z), 17:-64/(125*Z), 18:16/(3125*Z), 23:4*X/(175*Z**2),
         34:28/(25*Z), 36:alpha, 39:-14/(25*Z)}
    ell = {1:-14*Y/15, 2:4*Y/2625, 3:-4*X/(105*Z), 6:-2*Y/15,
           7:S.Rational(4,525), 8:S.Rational(35,3), 9:-2*(10*X-7*Y)/21,
           16:S.Rational(4,21), 17:S.Rational(4,21), 18:-S.Rational(16,525),
           22:-10*X/(3*Z), 23:10*X/(147*Z), 28:5*X/147, 34:-S.Rational(4,3),
           37:-S.Rational(2,3), 38:-S.Rational(4,3), 39:1}
    return alpha,n,b,ell


def extend(row, basis):
    v = {}
    for i,c in row.items():
        add(v,basis[i],c)
    return v


def at(row):
    return {i:fmpq(str(S.sympify(c).subs(dict(zip(PARAMETERS,ORIGIN)))))
            for i,c in row.items()}


def polynomial(row,clear,basis):
    terms = {}
    for i,c in row.items():
        for mon,coeff in S.Poly(S.cancel(c*clear),*PARAMETERS,domain=S.QQ).terms():
            terms.setdefault(mon,{})[i] = fmpq(str(coeff))
    return {m:C.combine(basis,r) for m,r in terms.items()}


def identity(u,v):
    # Ordered pairs for a mixed bracket, and polarization for a self bracket.
    target = {}
    pairs = (combinations_with_replacement(u,2) if u is v
             else ((m,n) for m in u for n in v))
    for m,n in pairs:
        k = tuple(a+b for a,b in zip(m,n))
        add(target.setdefault(k,{}),u[m].bracket(v[n]),2 if u is v and m!=n else 1)
    assert all(not r for r in target.values())
    return len(target)


def rank_lower(point,basis):
    cols = [point.bracket(b) for b in basis]
    idx = {m:i for i,m in enumerate(sorted(set().union(*cols)))}
    mat = nmod_mat(len(cols),len(idx),PRIME)
    for i,row in enumerate(cols):
        for k,x in row.items():
            mat[i,idx[k]] = int(x.numerator)*pow(int(x.denominator),-1,PRIME)%PRIME
    # Select actual rows and columns for a nonzero minor.
    def pivots(A):
        reduced,rank = A.rref()
        return [next(j for j in range(A.ncols()) if reduced[i,j]) for i in range(rank)]
    I = pivots(mat.transpose())
    K = pivots(mat)
    assert len(I) == len(K) == 226
    det = nmod_mat([[int(mat[i,j]) for j in K] for i in I],PRIME).det()
    assert det
    keys = sorted(idx)
    return {'prime':PRIME,'rank_lower_bound':len(I),'det':int(det),
            'B_indices':I,'trivector_rows':[[keys[k][0],list(map(int,keys[k][1]))] for k in K]}


def compute():
    fixed = fixed_basis()
    basis = [C.Bivector.from_chart(b) for b in P.B]
    cols = [C.combine(basis,r) for r in fixed]
    qrow = C.L.QROW.copy()
    add(qrow,C.Q.ADDITIONS,1)
    q = J.from_B(qrow)
    base = C.combine(basis,qrow)
    assert not base.bracket(base)
    normals = json.loads((ROOT/'certificates'/'sixfold_intrinsic_step.json').read_text())['normal_B']
    normals = [{int(i):c for i,c in r.items()} for r in normals]
    assert normals[:3] == [{68:1},{123:1},{77:25,24:14}]
    model = qrow.copy()
    for c,r in zip((279-X,Y-140,Z-5),normals[:3]):
        add(model,r,c)
    alpha,n,b,ell = coordinates()
    n,b,ell = [extend(row,fixed) for row in (n,b,ell)]
    family = {}
    for c,r in ((1+alpha*t,model),(t,n),(t**2,b)):
        add(family,r,c)
    full = polynomial(family,X*Z**2,basis)
    initial = polynomial(model,1,basis)
    extra = polynomial(ell,Z,basis)
    left = identity(full,full)
    right = identity(initial,extra)
    print('Exact Jacobi and extra first-order identities',left,right,flush=True)

    nv,lv = [C.combine(basis,at(row)) for row in (n,ell)]
    assert not base.bracket(nv) and not base.bracket(lv)
    orbit = [P.sparse_column(P.lie_derivative(g,q)) for g in P.vectors]+[base.column()]
    tangent = Span()
    for i,r in enumerate(orbit):
        tangent.add(r,i)
    assert len(tangent) == 22
    for i,r in enumerate(normals):
        tangent.add(C.combine(basis,r).column(),25+i)
    assert len(tangent) == 30
    data = json.loads((ROOT/'certificates'/'sixfold_q30_candidates.json').read_text())
    known = {int(i):fmpq(c) for i,c in data['limit_chart']['corrected_tangent'].items()}

    def projection(v):
        rem,lift = tangent.solve(v.column())
        assert not rem and not any(i>29 for i in lift)
        return [str(lift.get(25+i,0)) for i in range(8)]
    old,now = projection(C.combine(basis,known)),projection(nv)
    assert old[3:5] == ['-1/348750','1/348750']
    assert now[3:5] == ['1/1250','1/348750']
    dp = polarized(tensor(qrow),tensor(at(n)))
    assert dp[1]

    # The normalizer is the inverse image of the subspace a_* under the
    # commutators with each of its three generators.
    normalizer = Span()
    roots = C.Q.STABILIZER
    for j in range(3):
        for i,r in enumerate(roots):
            normalizer.add({(j,k):c for k,c in r.items()},24+3*j+i)
    for i,(u,v) in enumerate(P.labels):
        g = {(u,v):1} if u!=v else {(u,u):1,(4,4):-1}
        normalizer.add({(j,k):c for j,r in enumerate(roots)
                        for k,c in J.matrix_bracket(g,r).items()},i)
    assert len(normalizer.relations) == 13
    norm_orbit = [base.column()]
    for r in normalizer.relations:
        norm_orbit.append(extend({i:c for i,c in r.items() if i<24},orbit))
    assert C.L.rank(norm_orbit) == 11
    fixed_tangents = norm_orbit+[C.combine(basis,r).column() for r in normals[:3]]
    assert C.L.rank(fixed_tangents+[nv.column(),lv.column()]) == 16
    assert C.L.rank(orbit+[C.combine(basis,r).column() for r in normals[:3]]
                    +[nv.column(),lv.column()]) == 27

    image = Span()
    for i,v in enumerate(cols):
        image.add(base.bracket(v),i)
    assert len(image) == 24
    assert image.add(nv.bracket(lv),40)[0]
    assert image.add(lv.bracket(lv),41)[0]
    witness = {}
    for mon,v in full.items():
        s = 1
        for k,a in zip(mon,(279,140,5,1)):
            s *= a**k
        add(witness,v.column(),s)
    point = C.Bivector([C.CTX.from_dict({m:c for (j,m),c in witness.items() if i==j})
                        for i in range(len(P.pairs))])
    assert not point.bracket(point)
    rank = rank_lower(point,basis)
    return {'date':'2026-12-12','version':'v0.64','field':'Q',
            'fixed_basis_B':[{str(i):int(c) for i,c in sorted(r.items())} for r in fixed],
            'cleared_parameter_terms':len(full),'jacobi_zero_coefficients':left,
            'extra_zero_coefficients':right,'old_normal':old,'new_normal':now,
            'commutator_derivative':[str(c) for c in dp],
            'normalizer_dimension':13,'normalizer_orbit_with_scaling':11,
            'fixed_jacobi_rank':24,'with_two_obstructions':26,
            'full_orbit_plus_model_and_extra':27,
            'sample':[279,140,5,1],'full_jacobi_minor':rank}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: C26,* through q30, 34th component, smooth branch and fixed nilpotent')
