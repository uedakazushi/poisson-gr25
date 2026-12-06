#!/usr/bin/env python3
"""All affine-linear rank <=2 fourfold structures are Gaussian or have a constant factor.

The linear-space lemma for decomposable bivectors is proved in the companion
note. This verifier checks every support-hyperplane type, its full Jacobi
ideal, the Gaussian subspaces, and the constant factors in all remaining
strata. No finite-field argument, sampling, or truncated Jacobi equation is
used. A classification of all higher-degree structures is not asserted.
"""
from itertools import combinations
import sympy as S
import verify_fourfold_residual as R

F,L,P,Q=R.F,R.L,R.P,R.Q
AFFINE_INDICES=[10,17,19,20,25,32,34,35,39,40,41,42,43,44,45,48,50,51,52,53,54,55]
EXPECTED_BASES={
    'cube':[{10:1},{25:1},{39:1},{40:1,32:-1,20:Q(-1,2)},
            {41:1,17:1},{42:1},{44:1},{45:1},
            {48:1,35:2,19:Q(1,2),43:Q(5,2)}],
    'double':[{17:1},{32:1},{40:1,39:-1,20:-2},{42:1},{48:1},
              {52:1,51:1},{53:1},{54:1}],
    'simple':[{19:1,10:-1},{34:1,25:-1},{44:1},{50:1,39:1},
              {52:1,51:-1,25:-1,41:1,17:1},{53:1,42:1},{55:1,45:-1}],
}
NORMALS={'cube':[1,0,0,0],'double':[0,1,0,0],'simple':[1,0,0,1]}


def support_constraints(basis,indices,covector):
    matrix=L.Span()
    for j in indices:
        column={}
        for k in range(4):
            row={}
            for i,c in enumerate(covector):
                L.accumulate(row,P.entry(basis[j],i,k),c)
            for m,c in row.items():column[k,m]=c
        matrix.add(column,j)
    return matrix.relations


def encode_polynomial(p,variables):
    return {tuple(i for i,e in enumerate(m) for _ in range(e)):Q(str(c))
            for m,c in S.Poly(p,*variables).terms() if c}


def exact_equations(basis,rows,expected,variables):
    selected=[F.linear_combination(basis,row) for row in rows]
    actual=L.reduced_rows(F.coefficient_equations(selected))
    predicted=L.reduced_rows([encode_polynomial(p,variables) for p in expected])
    assert actual==predicted and len(actual)==5
    assert not R.pfaffian_equations(selected)


def gaussian_common_factors(rows,first,second):
    """Check every Euler three-form is first wedge second wedge something."""
    def wedge_with(row,v):
        result={}
        for monomial,c in row.items():
            for j,a in v.items():
                if j in monomial:continue
                order=monomial+(j,)
                sign=(-1)**sum(u>w for k,u in enumerate(order) for w in order[k+1:])
                L.accumulate(result,{tuple(sorted(order)):c*a*sign},1)
        return result
    for row in rows:
        exterior={F.CHOICES[i]:Q(a) for i,a in row.items()}
        assert not wedge_with(exterior,first)
        assert not wedge_with(exterior,second)
    assert L.rank([first,second])==2


def symbolic_bivector(basis,rows,values,chart):
    result=S.zeros(4)
    for row,value in zip(rows,values):
        q=F.linear_combination(basis,row)
        for i,j in F.PAIRS:
            polynomial=sum(S.Rational(str(c))*S.prod(x**e for x,e in zip(chart,m))
                           for m,c in P.entry(q,i,j).items())
            result[i,j]+=value*polynomial
    for i,j in F.PAIRS:
        result[i,j]=S.factor(result[i,j]);result[j,i]=-result[i,j]
    return result


def assert_factor(matrix,vector):
    for i,j,k in combinations(range(4),3):
        assert S.cancel(vector[i]*matrix[j,k]-vector[j]*matrix[i,k]+vector[k]*matrix[i,j])==0


def compute():
    basis,span,fields=F.model()
    indices=[i for i,b in enumerate(basis) if max(sum(m) for p in b for m in p)<=1]
    assert indices==AFFINE_INDICES
    assert sum(max(sum(m) for p in basis[i] for m in p)==0 for i in indices)==6
    chart=S.symbols('a b c d')
    verified={}
    for name,covector in NORMALS.items():
        rows=support_constraints(basis,indices,covector)
        assert rows==EXPECTED_BASES[name]
        verified[name]={'support_space_dimension':len(rows),'full_Jacobi_quadrics':5}

    # Cube normal: all five equations, with no normalization or missing directions.
    A,B,C,D,E,Fc,G,H,I=S.symbols('A B C D E F G H I')
    x=[A,B,C,D,E,Fc,G,H,I]
    equations=[A*D+B*E,5*A*I+B*D+C*E,
               5*B*I-4*C*D-D**2+4*E*I,I*(5*C-D),2*D*H-2*E*G+5*Fc*I]
    rows=EXPECTED_BASES['cube'];exact_equations(basis,rows,equations,x)
    gaussian_common_factors([rows[i] for i in [0,1,2,5,6,7]],{2:1},{7:1})
    # I=D=0, E nonzero: B=C=G=0; factor partial_d.
    matrix=symbolic_bivector(basis,rows,[A,0,0,0,E,Fc,0,H,0],chart)
    assert_factor(matrix,[0,0,0,1])
    # I=0, D nonzero: C!=0, D=-4C,E=4B,A=B^2/C,H=-BG/C.
    values=[B**2/C,B,C,-4*C,4*B,Fc,G,-B*G/C,0]
    assert all(S.cancel(p.subs(dict(zip(x,values)),simultaneous=True))==0 for p in equations)
    assert_factor(symbolic_bivector(basis,rows,values,chart),[0,0,-C,B])
    # I nonzero: D=5C and eliminating A,C^2 yields (5B-2E)^2=0.
    assert S.expand((5*B+E)*(5*B+4*E)-45*B*E-(5*B-2*E)**2)==0
    s,t=S.symbols('s t')
    values=[-S.Rational(9,2)*s*t**3,3*s*t**2,s*t,5*s*t,
            S.Rational(15,2)*s*t**2,3*t*t*G-2*t*H,G,H,s]
    assert all(S.expand(p.subs(dict(zip(x,values)),simultaneous=True))==0 for p in equations)
    assert_factor(symbolic_bivector(basis,rows,values,chart),[0,1,2*t,3*t*t])

    # Double normal: Gaussian six-space or one of two constant-factor spaces.
    x=list(S.symbols('x0:8'));rows=EXPECTED_BASES['double']
    equations=[x[0]*x[2],x[0]*x[5]+2*x[2]*x[4],x[2]*(x[1]+4*x[2]),
               x[1]*x[5],x[2]*x[7]+x[3]*x[5]]
    exact_equations(basis,rows,equations,x)
    gaussian_common_factors([rows[i] for i in [0,1,3,4,6,7]],{4:1},{7:1})
    values=[0,-4*x[2],x[2],x[3],0,0,x[6],0]
    assert all(S.expand(p.subs(dict(zip(x,values)),simultaneous=True))==0 for p in equations)
    assert_factor(symbolic_bivector(basis,rows,values,chart),[0,0,1,0])
    values=[0,0,0,0,x[4],x[5],x[6],x[7]]
    assert all(S.expand(p.subs(dict(zip(x,values)),simultaneous=True))==0 for p in equations)
    assert_factor(symbolic_bivector(basis,rows,values,chart),[1,0,0,0])

    # Simple normal: x4^2=0, hence x4=0 on the whole reduced locus.
    x=list(S.symbols('x0:7'));rows=EXPECTED_BASES['simple']
    exact_equations(basis,rows,[x[i]*x[4] for i in range(5)],x)
    gaussian_common_factors([rows[i] for i in [0,1,2,3,5,6]],{5:1,2:-1},{7:1})
    return verified


if __name__=='__main__':
    data=compute()
    print('PASS: all affine support-hyperplane types; Gaussian or constant-factor exhaustion.')
    print(data)
