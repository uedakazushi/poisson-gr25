"""第六行のサイクル、二次式の剰余、極の位数を検算する。"""
import sympy as s

m, b, H, h = s.symbols("m b H h")
assert s.expand((2*H+m*h)**2-4*H**2-(b-4)*h*(H-h)
                -(4*m+4-b)*H*h-(m**2+b-4)*h**2) == 0
assert [(b,j) for b in range(2,6) for j in range(1,min(4,b))
        if (m:=b+2*j-6)>=1 and 4*m+4-b<=5] == [(3,2),(5,1)]
a,b,L,M,N,u,P,Q=s.symbols("a b L M N u P Q")
A,B=L*M+u*P,L*N+u*Q
assert s.expand(a*N*A**2-(a*M+b*N)*A*B+b*M*B**2).coeff(u)==s.expand(
    L*(a*M-b*N)*(N*P-M*Q))
x,y,c=s.symbols("x y c")
assert s.expand((x/c-y/c**2)*(c*x+y)-x**2+y**2/c**2)==0
assert s.expand(x*(c**2*x+2*c*y)-(c*x+y)**2+y**2)==0
print("four-base identities OK")
