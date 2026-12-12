#!/usr/bin/env python3
"""Two covariants, the commuting locus and the known (3,3) branch at q30.

All row, tensor and matrix indices in this file are zero-based. The full
Jacobi target is used, with two extra scalar equations for an UPPER bound
on the commuting locus. The (3,3) branch uses a separate incidence chart.
"""
from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product, chain
from pathlib import Path
import json
import sympy as S
from flint import fmpq, fmpq_mat
import polyvectors as P
import verify_sixfold_q30_completion as C
from verify_sixfold_q30_dimension import rref, remainder, digest, matrix, accumulate
from verify_mixed_branch_a import family_coefficients, conjugate_B
from verify_ga3_fixed_chart import ROWS
from verify_borel_reduction import BWEIGHTS

CERTIFICATE = Path(__file__).resolve().parents[1]/'certificates'/'sixfold_q30_candidates.json'
PAIRS = tuple(product(range(5), repeat=2))


@cache
def tensor_at(index):
    # 5 r + delta(b(r)), skew tensors represented in End(V) tensor End(V).
    X,Y = (matrix(i) for i in P.gpairs[index])
    b = C.L.J.matrix_bracket(X,Y)
    t = {}
    for (i,j),x in X.items():
        for (k,l),y in Y.items():
            if (i,j) != (k,l):
                accumulate(t, {(i,j,k,l):5, (k,l,i,j):-5}, x*y)
    for (i,j),x in b.items():
        for a in range(5):
            if i == j == a:
                continue
            accumulate(t, {(a,j,i,a):1, (i,a,a,j):-1}, x)
    return t


def tensor(row):
    result = {}
    for i,c in row.items():
        accumulate(result, tensor_at(i), c)
    return result


def twoform(t,j,l):
    return {(i,k):t.get((i,j,k,l),0)-t.get((k,j,i,l),0)
            for i,k in combinations(range(5),2)}


def wedge(a,b):
    p = {}
    for i,j,k in combinations(range(5),3):
        v = a.get(i,0)*b[j,k]-a.get(j,0)*b[i,k]+a.get(k,0)*b[i,j]
        if v:
            p[i,j,k] = v
    return p


def common_factor(coordinates,qt):
    # All 15 coefficients of Sym^2 V, throughout the denominator-cleared
    # family 60 A K F_6(a,t,c).  The candidate common factor is
    # (t-24)e4 + 3c e5 in the one-based notation of the manuscript.
    polynomials = {}
    family = family_coefficients()
    assert len(family) == 21
    for m,v in family.items():
        residual,lift = coordinates.solve(P.sparse_column(v))
        assert not residual
        T = tensor(lift)
        for j,l in combinations_with_replacement(range(5),2):
            f = twoform(T,j,l)
            assert f == twoform(T,l,j)
            for mon,vec in [((),{3:-24}), ((1,),{3:1}), ((2,),{4:3})]:
                key = j,l,tuple(sorted(m+mon))
                accumulate(polynomials.setdefault(key,{}), wedge(vec,f), 1)
    assert all(not p for p in polynomials.values())
    f = twoform(qt,4,4)
    assert [f[pair] for pair in combinations(range(4),2)] == [1200500,750,1250,-2500,0,0]
    pf = f[0,1]*f[2,3]-f[0,2]*f[1,3]+f[0,3]*f[1,2]
    assert pf == -3125000
    return {'denominator_cleared_terms':len(family),
            'all_common_factor_identities_zero':True,
            'q30_e5_squared_pfaffian_1234':pf}


def operator(t,swap):
    return fmpq_mat([[t.get((l,j,i,k) if swap else (i,j,l,k),0)
                       for k,l in PAIRS] for i,j in PAIRS])


def commutator(t,u):
    A,B = operator(t,False),operator(u,True)
    return A*B-B*A


def entry(t,u,a):
    # [A(T),B(U)]_{04,a1}.
    return sum(t.get((0,4,l,k),0)*u.get((1,l,k,a),0)
               -u.get((l,4,0,k),0)*t.get((k,l,1,a),0) for k,l in PAIRS)


def polarized(t,u):
    return tuple(entry(t,u,a)+entry(u,t,a) for a in (3,4))


def commuting_cut(basis,proj,rows,qt):
    # Kill x0,x1,x2. In addition to the Jacobi image directions,
    # eliminate x3,x6 by two entries of the commutator. The rank test
    # concerns only these two entries, not the full extra ideal.
    normal_tensors = [tensor(r) for r in rows]
    derivatives = [polarized(qt,t) for t in normal_tensors]
    for t,d in zip(normal_tensors, derivatives):
        full = commutator(qt,t)+commutator(t,qt)
        assert d == (full[4,16],full[4,21])
    ids = (3,6)
    D = fmpq_mat([list(derivatives[i]) for i in ids]).transpose()
    assert D.det()
    inverse = D.inv()

    def solve(v,moment):
        w = polarized(qt,tensor(v))
        h = inverse*fmpq_mat([[x+y] for x,y in zip(w,moment)])
        for j,i in enumerate(ids):
            accumulate(v,rows[i],-h[j,0])
        assert all(x+y == 0 for x,y in zip(polarized(qt,tensor(v)),moment))
        return v

    tangents = [solve(rows[i].copy(),(0,0)) for i in (4,5,7)]
    terms = {(i,):(C.combine(basis,r),tensor(r)) for i,r in enumerate(tangents)}
    pivots,pairs = {},{}
    words = [()]+list(terms)
    hilbert = [1,3]
    stages = []
    for d in range(2,7):
        words.extend(combinations_with_replacement(range(3),d))
        multiples = ({tuple(sorted(m+(i,))):c for m,c in r.items()}
                     for r in pivots.values() for i in range(3))
        prod = rref(multiples)
        rhs,moment = {},{}
        for m,n in combinations_with_replacement(terms,2):
            if len(m)+len(n) > d:
                continue
            reduced = remainder(tuple(sorted(m+n)),prod)
            if not reduced:
                continue
            if (m,n) not in pairs:
                (x,t),(y,u) = terms[m],terms[n]
                pairs[m,n] = x.bracket(y),polarized(t,u)
            col,mu = pairs[m,n]
            for k,c in reduced.items():
                coeff = c/2 if m == n else c
                accumulate(rhs.setdefault(k,{}),col,coeff)
                mm = moment.setdefault(k,[0,0])
                for i in range(2):
                    mm[i] += mu[i]*coeff
        equations,corrections = {},{}
        for m,z in rhs.items():
            residual,lift = proj.solve(z)
            for key,c in residual.items():
                equations.setdefault(key,{})[m] = c
            corrections[m] = solve({i:-c for i,c in lift.items()},moment[m])
        pivots = rref(chain(prod.values(),equations.values()))
        lifts = {}
        for m,v in corrections.items():
            for n,c in remainder(m,pivots).items():
                accumulate(lifts.setdefault(n,{}),v,c)
        for m in words:
            if len(m) < 2:
                continue
            r = lifts.get(m,{})
            if len(m) < d:
                assert C.combine(basis,r).column() == (terms[m][0].column() if m in terms else {})
            elif r:
                terms[m] = C.combine(basis,r),tensor(r)
        free = [m for m in words if m not in pivots]
        hilbert.append(sum(len(m) == d for m in free))
        assert len(free) == sum(hilbert)
        stages.append({'order':d, 'product_rank':len(prod), 'ideal_rank':len(pivots),
                       'rref_sha256':digest(pivots)})
        print('q30 two commutator entries',d,len(prod),len(pivots),len(free),flush=True)
    assert hilbert == [1,3,4,2,2,1,0]
    assert all(pivots[m] == {m:1} for m in words if len(m) == 6)
    return {'derivatives':[list(d) for d in derivatives], 'pivot_determinant':str(D.det()),
            'stages':stages, 'hilbert':hilbert, 'length':len(free)}


def limit_chart(coordinates,q,qt,rows):
    # A regular frame for d(t)n.L including its first derivative.
    n = [[Fraction(i == j) for j in range(5)] for i in range(5)]
    ni = [row[:] for row in n]
    n[0][2],n[3][4] = Fraction(14),Fraction(-25)
    ni[0][2],ni[3][4] = Fraction(-14),Fraction(25)
    columns = []
    for row in ROWS:
        v = conjugate_B(row,n,ni)
        residual,col = coordinates.solve(P.sparse_column(v))
        assert not residual
        columns.append(col)
    weights = [w[2]-w[3] for w in BWEIGHTS]
    keys = sorted(set().union(*columns),key=lambda k:(weights[k],k))
    mat = S.Matrix([[S.Rational(str(col.get(i,0))) for i in keys] for col in columns])
    reduced,pivots = mat.rref()
    assert len(pivots) == 24
    coeffs = []
    for j,pivot in enumerate(pivots):
        terms = [(weights[i]-weights[keys[pivot]],i,Fraction(c))
                 for i,c in zip(keys,reduced.row(j)) if c]
        assert all(d >= 0 for d,i,c in terms)
        coeffs.append(terms)
    limit,derivative = [[{i:c for d,i,c in terms if d == k} for terms in coeffs]
                         for k in (0,1)]
    space,image = C.L.Span(),C.L.Span()
    for i,r in enumerate(limit):
        v = C.L.J.from_B(r)
        space.add(P.sparse_column(v),i)
        image.add(P.sparse_column(P.linearized(q,v)),i)
        for a in C.Q.STABILIZER:
            assert not any(P.lie_derivative(C.L.J.from_matrix(a),v))
    assert len(space) == 24 and len(image) == 10
    residual,coords = space.solve(P.sparse_column(q))
    assert not residual
    for row in rows[:3]:
        assert not space.solve(P.sparse_column(C.L.J.from_B(row)))[0]
    first = {}
    for j,c in coords.items():
        accumulate(first,{i:fmpq(str(a)) for i,a in derivative[j].items()},c)
    # Use a primitive multiple of the derivative of the moving frame.
    tangent = C.L.primitive(first)
    initial = tangent.copy()
    residual,lift = image.solve(P.sparse_column(P.linearized(q,C.L.J.from_B(tangent))))
    assert not residual
    for j,c in lift.items():
        accumulate(tangent,{i:fmpq(str(a)) for i,a in limit[j].items()},-c)
    assert not any(P.linearized(q,C.L.J.from_B({i:Fraction(str(a)) for i,a in tangent.items()})))
    transverse = polarized(qt,tensor(tangent))
    assert transverse == (0,245000)
    return {'basis_indices':[keys[p] for p in pivots],
            'limit_dimension':len(space),'limit_jacobi_rank':len(image),
            'primitive_frame_derivative':{str(i):c for i,c in initial.items()},
            'corrected_tangent':{str(i):str(c) for i,c in tangent.items()},
            'commutator_derivative':[str(x) for x in transverse]}


def compute():
    coords = C.L.Span()
    for i,v in enumerate(P.B):
        coords.add(P.sparse_column(v),i)
    assert len(coords) == 252 and len(coords.relations) == 24
    assert all(not tensor(r) for r in coords.relations)
    base,basis,proj,normals,rows = C.setup()
    qrow = C.L.QROW.copy()
    accumulate(qrow,C.Q.ADDITIONS,1)
    q,qt = C.L.J.from_B(qrow),tensor(qrow)
    assert base.column() == P.sparse_column(q)
    tensors = [qt]+[tensor(r) for r in rows[:3]]
    fields = [base]+normals[:3]
    for i,j in combinations_with_replacement(range(4),2):
        assert not fields[i].bracket(fields[j])
        a,b = tensors[i],tensors[j]
        assert (commutator(a,b)+commutator(b,a)).rank() == 0
    orbits = [P.sparse_column(P.lie_derivative(v,q)) for v in P.vectors]+[P.sparse_column(q)]
    assert C.L.rank(orbits+[z.column() for z in normals[:3]]) == 25
    return {'field':'Q','date':'2026-12-12','version':'v0.62',
            'kernel_checked':24,'commuting_family_rank':25,
            'common_factor':common_factor(coords,qt),
            'limit_chart':limit_chart(coords,q,qt,rows),
            'commuting_cut':commuting_cut(basis,proj,rows,qt)}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: q30 excludes Bring and C25,6; smooth known (3,3) branch and divisor')
