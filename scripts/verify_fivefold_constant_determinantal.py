#!/usr/bin/env python3
"""Exact identities for the determinantal constant intersection of L and V.

The manuscript supplies the geometric irreducibility, Hilbert--Burch,
normalization and conductor proofs.  This checker reconstructs all four
minors, their signed syzygies, the universal normalization map, its module
generators and the three-root transverse model over Q.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_constant_determinantal.json'


def compute():
    A,B,C,t0,t1,t2,t3,z,r,h,t = s.symbols('A B C t0 t1 t2 t3 z r h t')
    H = s.Matrix([[A,0,t0],[B,A,t1],[C,B,t2],[0,C,t3]])
    minors = [s.expand(H[list(rows),:].det()) for rows in combinations(range(4),3)]
    signed = s.Matrix(1,4,[(-1)**i*H[[j for j in range(4) if j != i],:].det()
                          for i in range(4)])
    assert all(s.expand(v)==0 for v in signed*H)
    U = A+B*z+C*z*z
    T = t0+t1*z+t2*z*z+t3*z**3
    Q = t1+r*t2+r*r*t3+(t2+r*t3)*z+t3*z*z
    assert s.expand(T-(z-r)*Q-T.subs(z,r)) == 0
    mapping = {A:h*(t1+r*t2+r*r*t3),B:h*(t2+r*t3),C:h*t3}
    assert all(s.rem(s.expand(f.subs(mapping, simultaneous=True)),
                     T.subs(z,r),r)==0 for f in minors)
    # Each of h, h*r, h*r^2 is generated over R0 by A,B,C.
    inverse = [C/t3, B/t3-C*t2/t3**2,
               A/t3-B*t2/t3**2+C*(t2*t2-t1*t3)/t3**3]
    assert all(s.cancel(v.subs(mapping, simultaneous=True)-h*r**i)==0
               for i,v in enumerate(inverse))
    assert s.expand(1-4*t**3+3*t**4-(1-t)**2*(1+2*t+3*t*t))==0
    # At U=0 all first derivatives of the four minors vanish.
    variables=(A,B,C,t0,t1,t2,t3)
    assert all(s.diff(f,v).subs({A:0,B:0,C:0})==0
               for f in minors for v in variables)
    # Distinct rational roots: exact ideal of three coordinate axes.
    roots=(s.Integer(0),s.Integer(1),s.Integer(2))
    cubic=s.prod(z-a for a in roots)
    values={t0:cubic.coeff(z,0),t1:s.expand(cubic).coeff(z,1),
            t2:s.expand(cubic).coeff(z,2),t3:1}
    basis=[s.div(cubic,z-a,z)[0] for a in roots]
    matrix=s.Matrix([[s.expand(q).coeff(z,i) for q in basis] for i in range(3)])
    assert matrix.det()!=0
    u=s.symbols('u0:3');coefficient=matrix*s.Matrix(u)
    chart=dict(zip((A,B,C),coefficient))
    specialized=[s.expand(f.subs(values).subs(chart, simultaneous=True)) for f in minors]
    G=s.groebner(specialized,*u)
    expected=s.groebner([u[0]*u[1],u[0]*u[2],u[1]*u[2]],*u)
    assert list(G)==list(expected)
    # Global normalization: the rank-one 3-by-3 Segre cone maps finitely
    # and birationally to X, including U=T=0. No localization is needed.
    b0,b1,b2,c0,c1,c2=s.symbols('b0 b1 b2 c0 c1 c2')
    Z=s.Matrix([[A,b0,c0],[B,b1,c1],[C,b2,c2]])
    rank_one=[s.expand(Z[list(ii),list(jj)].det())
              for ii in combinations(range(3),2) for jj in combinations(range(3),2)]
    global_gb=s.groebner(rank_one,A,B,C,b0,b1,b2,c0,c1,c2)
    projection={t0:b0,t1:b1+c0,t2:b2+c1,t3:c2}
    def vanishes(f):
        return global_gb.reduce(s.expand(f.subs(projection,simultaneous=True)))[1]==0
    assert all(vanishes(f) for f in minors)
    multiplication=[b1*b1-t1*b1+t0*t2-t0*b2,
                    b1*b2-t1*b2+t0*t3,
                    b2*b2-t2*b2+t3*b1]
    assert all(vanishes(f) for f in multiplication)
    conductor_products=[A*b1-B*t0,
                         B*b1-(B*t1-A*t2+C*t0),
                         C*b1-(C*t1-A*t3),
                         A*b2-C*t0,
                         B*b2-(C*t1-A*t3),
                         C*b2-(C*t2-B*t3)]
    assert all(vanishes(f) for f in conductor_products)
    # Over the polynomial coefficient ring in t, the three monic relations
    # have standard monomials 1,b1,b2. Thus the quotient by U is free of rank 3.
    multiplication_gb=s.groebner(multiplication,b1,b2,order='grlex',
                                 domain=s.QQ.poly_ring(t0,t1,t2,t3))
    assert len(multiplication_gb.polys)==3
    assert {p.LM(order='grlex').exponents for p in multiplication_gb.polys}=={(2,0),(1,1),(0,2)}
    assert all(p.LC(order='grlex')==1 for p in multiplication_gb.polys)
    for n in range(12):
        def hcoeff(numerator,dimension,n):
            return sum(a*s.binomial(n-i+dimension-1,dimension-1)
                       for i,a in enumerate(numerator) if n>=i)
        assert s.binomial(n+2,2)**2==hcoeff([1,4,1],5,n)
        assert s.binomial(n+2,2)*(n+1)==hcoeff([1,2],4,n)
    assert s.cancel((1+4*t+t*t)/(1-t)**5-(1+2*t+3*t*t)/(1-t)**5-2*t/(1-t)**4)==0
    return {'date':'2026-12-08','version':'v0.34','field':'Q',
      'matrix':[[str(a) for a in H.row(i)] for i in range(4)],
      'four_cubic_minors':[str(f) for f in minors],
      'signed_Hilbert_Burch_syzygies_verified':True,
      'geometric_dimension_in_seven_variables':5,
      'free_constant_coordinates':3,'constant_intersection_dimension':8,
      'graded_resolution_shifts':[0,[3]*4,[4]*3],
      'Hilbert_numerator_after_codimension_two_cancellation':[1,2,3],
      'degree':6,
      'global_normalization':'rank<=1 3x3 matrix cone times A3',
      'global_normalization_matrix':[[str(a) for a in Z.row(i)] for i in range(3)],
      'global_projection':{str(k):str(v) for k,v in projection.items()},
      'global_finite_module_generators':['1','b1','b2'],
      'global_multiplication_relations':[str(f) for f in multiplication],
      'global_conductor_product_relations':[str(f) for f in conductor_products],
      'global_conductor':'(A,B,C)',
      'normalization_quotient_module':'C[t0,t1,t2,t3](-1)^2',
      'normalization_Hilbert_numerator':[1,4,1],
      'quotient_by_U_is_free_rank_three':True,
      'normalization_singular_locus':'zero matrix times A3',
      'normalization_open':'t3 != 0; R0=C[t0,t1,t2,t3,t3^-1]',
      'normalization_ring':'R0[r,h]/(t0+t1*r+t2*r^2+t3*r^3)',
      'normalization_mapping':{str(k):str(v) for k,v in mapping.items()},
      'h_hr_hr2_from_original_coordinates':[str(v) for v in inverse],
      'original_subring':'R0 + h*normalization_ring',
      'conductor':'h*normalization_ring = (A,B,C) in original_subring',
      'normalization_finite_module_generators':['1','r','r^2'],
      'reduced_singular_locus':'A=B=C=0',
      'three_distinct_root_check':[str(x) for x in roots],
      'three_axis_basis_determinant':str(matrix.det()),
      'three_axis_ideal':[str(x) for x in expected],
      'full_constant_intersection_completion_at_three_roots':
          'C[[s1,...,s7,u0,u1,u2]]/(u0*u1,u0*u2,u1*u2)',
      'intersection_reduced_scheme_only':True,
      'full_Poisson_local_ring_not_determined':True,
      'geometric_primality_normalization_conductor_uses_manuscript':True,
      'formal_proof_assistant_not_used':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: four minors, global Segre normalization, conductor, local root cover and three-axis model.')
