#!/usr/bin/env python3
"""Full four-normal completion at the negative rho resonance.

All 126 directions are retained. Two torus characters force z*v and z*w
in the complete residual ideal. Modulo these equations the positive-weight
elimination is a finite Q calculation with all 108 image directions. The
zero-weight parameter is restored using the exact relative cubic family.
No finite jet stabilization or fixed closed slice is used as a full germ.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import product
from pathlib import Path
import json
import sympy as S
import verify_fivefold_rho_strata as T

C=T.C
R,L,P,V,F=C.R,C.L,C.P,C.V,C.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_negative_crossing.json'
NEGATIVE={91:F(1),42:F(-3),75:F(1,32),43:F(-1,16),73:F(1,16)}
ZERO={106:F(1),90:F(1,32)}


def encode(row):
    return [[i,str(c)] for i,c in sorted(row.items())]


def minimal_monomials(rows):
    rows=set(rows)
    return sorted(m for m in rows if not any(n!=m and all(a<=b for a,b in zip(n,m)) for n in rows))


def intersect_monomials(left,right):
    return minimal_monomials(tuple(max(a,b) for a,b in zip(m,n)) for m in left for n in right)


def compute():
    E,_,_,lie=R.W.C.chart_model();euler=L.Span()
    for i,e in enumerate(E):euler.add(P.sparse_column(e),i)
    def coordinates(p):
        rem,row=euler.solve(P.sparse_column(p));assert not rem;return row
    base={i:F(str(c)) for i,c in C.family(S.Integer(-1)).items()};q=V.combine(base,E)
    assert not any(P.linearized(q,q))
    derivative,orbit=L.Span(),L.Span();orows=[]
    for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(q,e)),i)
    for i,field in enumerate(lie):
        row=coordinates(P.lie_derivative(field,q));orows.append(row);orbit.add(row,i)
    assert len(orbit)==14
    orbit.add(base,15);assert len(orbit)==14 and len(derivative)==108
    normals=[{88:F(1,4),119:F(1)},{i:F(c) for i,c in C.ETA.items()},NEGATIVE,ZERO]
    for j,row in enumerate(normals):
        assert not any(P.linearized(q,V.combine(row,E)))
        assert orbit.add(row,16+j)[0]
    assert len(orbit)==18
    for i in derivative.selected:assert orbit.add({i:F(1)},20+i)[0]
    assert len(orbit)==126

    # S=diag(s^3,s^-1,1,s^-3,s), scalar=s^2; G torus T as before.
    weights=T.weights([3,-1,0,-3,1],2)
    gweights=T.weights([-1,1,0,1,-1])
    field=[P.add(P.add({},x,3),y,-1) for x,y in zip(lie[12],lie[13])]
    gfield=[P.add(y,x,-1) for x,y in zip(lie[12],lie[13])]
    for i,e in enumerate(E):
        actual=P.badd(P.lie_derivative(field,e),e,2)
        assert coordinates(actual)==({i:F(weights[i])} if weights[i] else {})
        assert coordinates(P.lie_derivative(gfield,e))==({i:F(gweights[i])} if gweights[i] else {})
    normal_weights=[]
    for row in normals:
        pair={(weights[i],gweights[i]) for i in row};assert len(pair)==1
        normal_weights.append(list(pair.pop()))
    assert normal_weights==[[0,0],[2,0],[1,1],[1,-1]]
    couplings=[]
    for index in [2,3]:
        bracket=P.sparse_column(P.linearized(V.combine(normals[0],E),V.combine(normals[index],E)))
        rem,_=derivative.solve(bracket);assert rem
        couplings.append([[[k[0],list(k[1])],str(c)] for k,c in sorted(rem.items())])
    # Their nonzero classes are the z-linear coefficients of f(z)v, g(z)w.
    # Positive weight one has no other monomials. Hence both are z times units.

    # Full z=0 graph: positive variable order (t,v,w), weights (2,1,1).
    normal={(1,0,0):normals[1],(0,1,0):normals[2],(0,0,1):normals[3]}
    degree=lambda m:2*m[0]+m[1]+m[2]
    pieces={};euler_pieces={};counts=[]
    for weight in range(1,max(weights)+1):
        source={}
        for monomial,row in normal.items():
            if degree(monomial)==weight:
                source[monomial]=P.linearized(q,V.combine(row,E))
        for m,p in list(pieces.items()):
            for n,r in list(pieces.items()):
                if degree(m)+degree(n)!=weight:continue
                monomial=tuple(a+b for a,b in zip(m,n));bracket=P.linearized(p,r)
                source[monomial]=P.badd(source.get(monomial,[{} for _ in bracket]),bracket,F(1,2))
        for monomial,value in sorted(source.items()):
            _,lift=derivative.solve(P.sparse_column(value))
            row=dict(normal.get(monomial,{}));L.accumulate(row,lift,-1)
            if row:
                assert all(weights[i]==weight for i in row)
                euler_pieces[monomial]=row;pieces[monomial]=V.combine(row,E)
        counts.append([weight,len(source),len(pieces)])
    all_pieces={(0,0,0):q,**pieces};jacobi={}
    for m,p in all_pieces.items():
        for n,r in all_pieces.items():
            monomial=tuple(a+b for a,b in zip(m,n));bracket=P.linearized(p,r)
            jacobi[monomial]=P.badd(jacobi.get(monomial,[{} for _ in bracket]),bracket,F(1,2))
    residual={}
    for monomial,value in jacobi.items():
        rem,lift=derivative.solve(P.sparse_column(value));assert not lift
        for key,c in rem.items():residual.setdefault(key,{})[monomial]=c
    reduced=L.reduced_rows(list(residual.values()))
    t,v,w=S.symbols('t v w')
    polynomial=lambda row:S.expand(sum(S.Rational(str(c))*t**m[0]*v**m[1]*w**m[2] for m,c in row.items()))
    equations=[polynomial(row) for row in reduced]
    expected=[t**3,t**2*w,v**2*w,t*v]
    basis=S.groebner(equations,t,v,w,order='grevlex')
    assert list(basis)==list(S.groebner(expected,t,v,w,order='grevlex'))
    assert len(pieces)==61 and len(reduced)==95
    # The exact pure-t family restores the zero-weight parameter.
    a=S.symbols('lambda');qrel=V.combine(C.family(a),E);eta=V.combine(C.ETA,E)
    kappa=2048*a/(2*a-1)**2
    assert C.exact_zero(P.linearized(qrel,eta))
    assert C.exact_zero(P.badd(P.linearized(eta,eta),P.linearized(qrel,E[26]),2*kappa))
    cubic=P.sparse_column(P.linearized(eta,E[26]))
    _,image_lift=derivative.solve(cubic);assert not image_lift and cubic
    assert kappa.subs(a,-1)!=0 and euler_pieces[(2,0,0)]=={26:F(-2048,9)}
    assert all(m[0]<=2 for m in euler_pieces if m[1]==m[2]==0)

    # Exact primary decomposition in order (z,t,v,w).
    ideal=[(1,0,1,0),(1,0,0,1),(0,1,1,0),(0,0,2,1),(0,2,0,1),(0,3,0,0)]
    primary=[[(0,0,1,0),(0,0,0,1),(0,3,0,0)],
             [(1,0,0,0),(0,0,0,1),(0,1,0,0)],
             [(1,0,0,0),(0,2,0,0),(0,1,1,0),(0,0,2,0)]]
    intersection=primary[0]
    for item in primary[1:]:intersection=intersect_monomials(intersection,item)
    assert intersection==minimal_monomials(ideal)
    hilbert=[]
    for d in range(9):
        hilbert.append(sum(1 for m in product(range(d+1),repeat=4) if sum(m)==d
                           and not any(all(a<=b for a,b in zip(n,m)) for n in ideal)))
    assert hilbert==[1,4]+[7]*7
    z=S.symbols('z')
    expressions=[z*v,z*w,t*v,v*v*w,t*t*w,t**3]
    artin=S.groebner([f.subs(z,-v-w) for f in expressions],t,v,w,order='grevlex')
    artin_basis=[S.Integer(1),t,v,w,t*t,t*w,v*w]
    terms={}
    for j,b in enumerate(artin_basis):
        for i,x in enumerate([t,v,w]):
            remainder=artin.reduce(S.expand(x*b))[1]
            for m,c in S.Poly(remainder,t,v,w).terms():
                if c:terms.setdefault((i,m),{})[j]=F(str(c))
    socle=7-L.rank(list(terms.values()));assert socle==3
    # Since z+v+w avoids all three associated primes, it is regular; the
    # seven-dimensional Artin reduction certifies CM type3 and multiplicity7.
    return {'version':'v0.28','date':'2026-12-07','field':'Q',
            'all_126_directions':True,'base_Euler_coordinates':encode(base),
            'full_tangent':18,'G_H_orbits':[14,14],'image_rank':108,'full_coordinate_rank':126,
            'normal_order':['z=lambda+1','t=eta','v=zeta','w=zeta0'],
            'normal_Euler_coordinates':[encode(r) for r in normals],
            'normal_joint_weights':normal_weights,'all_126_weight_identities_checked':True,
            'z_v_and_z_w_nonzero_cokernel_classes':couplings,
            'image_Euler_indices':derivative.selected,
            'positive_weight_maximum':max(weights),'finite_elimination_counts':counts,
            'entire_z_zero_Euler_graph':[[list(m),encode(row)] for m,row in sorted(euler_pieces.items())],
            'entire_z_zero_residual_row_basis':[[[list(m),str(c)] for m,c in sorted(row.items())] for row in reduced],
            'z_zero_Groebner_basis':list(map(str,basis)),
            'all_108_image_equations_vanish_exactly':True,
            'zero_weight_restoration_uses_exact_relative_cubic_family':True,
            'full_normal_ideal':'(z*v,z*w,t*v,v^2*w,t^2*w,t^3)',
            'primary_monomial_generators':[[list(m) for m in p] for p in primary],
            'primary_intersection_exactly_verified':True,
            'three_global_components':['C_rho_15','C_rho_minus_15','C_rho_zero_15'],
            'generic_multiplicities':[3,1,3],'pair_intersection_lengths':[1,2,2],
            'normal_Hilbert_function_initial':hilbert,'normal_Hilbert_numerator':[1,3,3],
            'Cohen_Macaulay_type':socle,'closed_point_Hilbert_Samuel_multiplicity':7,
            'formal_completion_requires_manuscript_equivariance_and_zero_weight_argument':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full negative resonance, exactly three components, multiplicities 3/1/3, CM type3.')
