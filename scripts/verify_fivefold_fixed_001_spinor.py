#!/usr/bin/env python3
"""Contravariant spinor connections on the affine chart of a quadric.

The only computations are coefficient extraction, small Groebner bases
and linear algebra over Q(i). Run with python and SymPy.
"""
import sympy as s
x=s.Matrix(s.symbols('x y z'))
q=x.dot(x)
def K(y):
    x,y,z=y
    return s.Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])
def test(f,be,w):
    g=s.Matrix([s.diff(f,i) for i in x]);D=g.jacobian(x)
    M=D+(be-s.trace(D)/2)*s.eye(3)+K(w)
    res=[]
    for i,j,k in [(1,2,0),(2,0,1),(0,1,2)]:
       eq=M[:,j].jacobian(x)*K(g)[:,i]-M[:,i].jacobian(x)*K(g)[:,j]-M[:,i].cross(M[:,j])-M*D.T[:,k]
       for e in eq:res.extend(s.Poly(e,*x).terms())
    return lambda k:[e for d,e in res if sum(d)==k and e!=0]
a,b,c=s.symbols('a b c')
e=s.symbols('e')
v=s.Matrix(s.symbols('v:3'))
u=s.Matrix(s.symbols('u:3'))
p=s.Matrix(s.symbols('p:3'))
j0,j1,j2,j3,j4,j5=j=s.symbols('j:6')
J=s.Matrix([[j0,j1,j2],[j1,j3,j4],[j2,j4,j5]])

def vanishes(system, variables):
    linear, rhs = s.linear_eq_to_matrix(system, tuple(variables))
    assert rhs.is_zero_matrix and linear.rank() == len(variables)


def verify():
    assert __debug__
    t=s.Matrix(s.symbols("t:3"))
    top=s.groebner(test(q**2,a*q,s.zeros(3,1))(4),a)
    assert list(top)==[a**2-4]
    for k in (2,-2):
        R=test(q**2+x.dot(J*x)/2+p.dot(x),k*q+e+u.dot(x),b*x+K(t)*x+v)
        assert s.linsolve(R(3),b,*t,*u)==s.FiniteSet((0 if k==2 else b,0,0,0,0,0,0))
        B=s.Integer(0) if k==2 else b
        R=test(q**2+x.dot(J*x)/2+p.dot(x),k*q+e,B*x+v)
        assert s.linsolve(R(2),e,*v,*j)==s.FiniteSet((B**2/32,0,0,0,B**2/16,0,0,B**2/16,0,B**2/16))
        R=test(q**2+B**2*q/32+p.dot(x),k*q+B**2/32,B*x)
        vanishes(R(1),p)
        print("quartic",k,"OK")

    for l in (s.Matrix([0,0,1]),s.Matrix([1,s.I,0])):
        R=test(q*x.dot(l)+x.dot(J*x)/2+p.dot(x),a*x.dot(l)+e,b*x+c*K(l)*x+v)
        basis=s.groebner(R(2),b,c,a)
        assert list(basis)==[b**2+l.dot(l)*(9-a**2),a*b,a**2+3*c-3,a**3-9*a]
        for A in (-3,0,3):
            for B in ({0} if A or not l.dot(l) else {-3*s.I,3*s.I}):
                C=1-s.Rational(A*A,3)
                coeffs={a:A,b:B,c:C}
                linear,rhs=s.linear_eq_to_matrix([r.subs(coeffs) for r in R(1)],(e,*v,*j))
                assert rhs.is_zero_matrix and linear.rank()==7
                for col in linear.nullspace():
                    jmat=J.subs(dict(zip(j,col[4:])))
                    T=q*t.dot(l)+2*x.dot(l)*t.dot(x)
                    conditions=s.Poly(T-x.dot(jmat*x)/2,*x).coeffs()
                    assert s.linsolve(conditions,*t)!=s.EmptySet
                small=test(q*x.dot(l)+p.dot(x),A*x.dot(l),B*x+C*K(l)*x)
                vanishes(small(0),p)
        print("cubic",l.dot(l),"OK")

if __name__=="__main__":
    verify()
