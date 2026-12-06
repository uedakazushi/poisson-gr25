#!/usr/bin/env python3
"""All lower-degree corrections of a nonzero G7 quadratic highest term.

The good fibers are positive-weight cones smooth of dimension five at
their origins, hence exactly the Gaussian A5.  Uniform polynomial minors
cover the two semisimple Grassmannian charts, their remaining torus strata,
and four nilpotent Borel strata.  Every exceptional fiber has the complete
reduced ideal s*(K,J,H), with Gaussian and constant-factor branches.

No external CAS or finite-field inference is used.  All entries and all
ideal comparisons are reconstructed over Q from the global 56 bivectors.
"""
from itertools import combinations
import sympy as S
import verify_fourfold_rank_two_degree as V

F,L,P,Q=V.F,V.L,V.P,V.Q
LINEAR=[2,4,5,6]                 # a,b,-d,c
CONSTANT=[42,44,45,53,54,55]


def wedge_terms(q_index,rows,linear=LINEAR):
    result={}
    for a,b in combinations(range(4),2):
        order=[q_index,linear[a],linear[b]]
        sign=(-1)**sum(x>y for j,x in enumerate(order) for y in order[j+1:])
        i=F.CHOICES.index(tuple(sorted(order)))
        result[i]=S.expand(sign*(rows[0][a]*rows[1][b]-rows[0][b]*rows[1][a]))
    return {i:c for i,c in result.items() if c}


def projected_determinant(basis,terms,base,degree):
    point=F.linear_combination(basis,{i:Q(str(c.subs(base))) for i,c in terms.items()})
    image=L.Span()
    for j,b in enumerate(basis):
        if V.degree(b)==degree:image.add(V.derivative(point,b),j)
    columns=image.selected;matrix=S.zeros(len(columns))
    for j,i in enumerate(columns):
        for k,c in terms.items():
            _,row=image.solve(V.derivative(basis[k],basis[i]))
            for target,a in row.items():
                matrix[columns.index(target),j]+=c*S.Rational(str(a))
    return len(columns),S.factor(matrix.det(method='domain-ge'))


def uniform_good_fibers(basis):
    t=S.symbols('t0:4')
    # q=ad-bc: p01 !=0 and p23 !=0, each with all four chart parameters.
    for pivot in [(0,1),(2,3)]:
        rows=[[S.Integer(0)]*4 for _ in range(2)]
        other=[j for j in range(4) if j not in pivot]
        for i in range(2):
            rows[i][pivot[i]]=S.Integer(1)
            for j in range(2):rows[i][other[j]]=t[2*i+j]
        terms=wedge_terms(1,rows)
        for degree,rank in [(0,5),(1,12)]:
            assert projected_determinant(basis,terms,dict.fromkeys(t,0),degree)==(rank,1)
    # The complement is P1 x P1: W=ell_<a,b> direct sum ell_<-d,c>.
    # Its one-parameter torus normal form has complementary minors below.
    k=S.Symbol('k')
    terms={23:S.Integer(1),24:k,30:S.Integer(1),31:k}
    for degree,rank,expected in [(0,5,[k+1,-k]),(1,12,[(k+1)**2,k**2])]:
        determinants=[]
        for value,wanted in zip([0,-1],expected):
            r,det=projected_determinant(basis,terms,{k:value},degree)
            assert r==rank and S.expand(det-wanted)==0
            determinants.append(S.Poly(det,k))
        assert S.gcd(*determinants).degree()==0
    # Boundary torus orbits not covered by the preceding affine family.
    boundary=[([1,0],[1,0]),([1,0],[1,1]),([0,1],[1,0]),
              ([0,1],[1,1]),([1,0],[0,1]),([1,1],[0,1]),([0,1],[0,1])]
    for u,v in boundary:
        terms=wedge_terms(1,[u+[0,0],[0,0]+v])
        for degree,rank in [(0,5),(1,12)]:
            assert projected_determinant(basis,terms,{},degree)==(rank,1)
    # q=ac-b^2, W not contained in U=<a,b,c>.  The Borel group preserving
    # q has four orbits on P(U), represented by a,b,c,a+c.
    x,y=S.symbols('x y')
    families=[[[1,0,0,0],[0,x,y,1]],[[0,1,0,0],[x,0,y,1]],
              [[0,0,1,0],[x,y,0,1]],[[1,0,1,0],[x,y,0,1]]]
    for rows in families:
        terms=wedge_terms(0,rows,[2,4,6,5])
        for degree,rank in [(0,5),(1,12)]:
            assert projected_determinant(basis,terms,{x:0,y:0},degree)==(rank,1)


def equations_in_coordinates(rows,coordinates):
    return list({S.expand(sum(S.Rational(str(a))*coordinates.get(i,0)*coordinates.get(j,0)
                              for (i,j),a in row.items())) for row in rows}-{S.Integer(0)})


def same_ideal(actual,expected,variables):
    assert S.groebner(actual,*variables,order='grevlex',domain=S.QQ)==\
           S.groebner(expected,*variables,order='grevlex',domain=S.QQ)


def gaussian_check(coordinates,pivot_index):
    pivot=F.CHOICES[pivot_index]
    assert S.expand(coordinates.get(pivot_index,0)-1)==0
    matrix=S.zeros(3,8)
    for i,j in enumerate(pivot):matrix[i,j]=1
    for row in range(3):
        for j in range(8):
            if j in pivot:continue
            order=list(pivot);order[row]=j
            sign=(-1)**sum(x>y for k,x in enumerate(order) for y in order[k+1:])
            index=F.CHOICES.index(tuple(sorted(order)))
            matrix[row,j]=sign*coordinates.get(index,0)
    for i,choice in enumerate(F.CHOICES):
        assert S.expand(matrix[:,list(choice)].det()-coordinates.get(i,0))==0


def exceptional_fibers(basis,rows):
    A,B,u,v,w,x,s=S.symbols('A B u v w x s')
    cs=S.symbols('c0:6');c0,c1,c2,c3,c4,c5=cs
    # C!=0 chart of A*Theta7+B*Theta9+C*Theta16, normalized C=1.
    highest={7:A,9:B,16:S.Integer(1)}
    for degree,rank in [(0,3),(1,11)]:
        assert projected_determinant(basis,highest,{A:0,B:0},degree)==(rank,1)
    coordinates={**highest,10:u,17:v,20:w,41:x,52:s,43:B*s,40:-A*s,
                 **dict(zip(CONSTANT,cs))}
    # These five independent linear parameters are the entire degree-one
    # kernel, by the preceding rank eleven and the direct coefficient check.
    actual=equations_in_coordinates(rows,coordinates)
    expected=[c1-s*u,c3-s*v,c5+s*w,s*(u-B*v+A*w),
              s*(c0-A*c4-v*x),s*(c2-B*c4-w*x)]
    same_ideal(actual,expected,(*cs,u,v,w,x,s,A,B))
    substitutions={u:B*v-A*w,c0:A*c4+v*x,c2:B*c4+w*x,
                   c1:s*(B*v-A*w),c3:s*v,c5:-s*w}
    gaussian_check({i:S.sympify(a).subs(substitutions,simultaneous=True)
                    for i,a in coordinates.items()},16)
    # The two Borel boundary strata reduce to Theta7 and Theta9.
    for highest_index,extra,linear,remaining,gaussian in [
        (7,40,[c1+u*s,c3+v*s,c5],
         [s*w,s*(c2+u*x),s*(c4+v*x)],
         {w:0,c1:-u*s,c3:-v*s,c5:0,c2:-u*x,c4:-v*x}),
        (9,43,[c1-u*s,c3,c5+w*s],
         [s*v,s*(c0-u*x),s*(c4+w*x)],
         {v:0,c1:u*s,c3:0,c5:-w*s,c0:u*x,c4:-w*x})]:
        image=L.Span()
        for j,b in enumerate(basis):
            if V.degree(b)==1:image.add(V.derivative(basis[highest_index],b),j)
        assert image.relations==[{i:1} for i in sorted([10,17,20,41,extra])]
        coordinates={highest_index:1,10:u,17:v,20:w,41:x,extra:s,
                     **dict(zip(CONSTANT,cs))}
        same_ideal(equations_in_coordinates(rows,coordinates),linear+remaining,
                   (*cs,u,v,w,x,s))
        gaussian_check({i:S.sympify(a).subs(gaussian,simultaneous=True)
                        for i,a in coordinates.items()},highest_index)
    # The s=0 branch in every chart is precisely the fixed pure-cube-factor
    # fiber, not merely a smaller subfamily of it.
    factor_indices=[7,9,16,10,17,20,41,42,45,54]
    for i in factor_indices:
        assert all(not row or 3 in P.pairs[j] for j,row in enumerate(basis[i]))
        assert all(not P.diff(row,3) for row in basis[i])


def main():
    basis,_,_=F.model()
    rows=L.reduced_rows(F.coefficient_equations(basis)+V.R.pfaffian_equations(basis))
    assert len(rows)==213
    assert [i for i,b in enumerate(basis) if V.degree(b)==0]==CONSTANT
    uniform_good_fibers(basis)
    exceptional_fibers(basis,rows)
    print('PASS: every G7 correction is Gaussian or C11; all exceptional fibers are reduced A5 union A7, meeting in A4.')


if __name__=='__main__':main()
