"""Rank four on Y5 with a central singular section. Run with SymPy and python-flint."""
from itertools import combinations, combinations_with_replacement
from random import Random
from flint import fmpz_mat
import sympy as s
from functools import lru_cache
I = range(9)
C = {k: list(combinations(I,k)) for k in range(1,7)}
a,b,d,g,h = v = s.symbols('a b d g h')
u=a*d-b**2
P = s.Matrix([u,a,b,d,1,b*g-a*h,d*g-b*h,g,h])
M = s.Matrix.hstack(P, P.jacobian(v)).T
def matrix(pt):
 a,b,d,g,h=pt
 return [[a*d-b*b,a,b,d,1,b*g-a*h,d*g-b*h,g,h],
         [d,1,0,0,0,-h,0,0,0],[-2*b,0,1,0,0,g,-h,0,0],[a,0,0,1,0,0,g,0,0],
         [0,0,0,0,0,b,d,1,0],[0,0,0,0,0,-a,-b,0,1]]
def restrict(A,n):
 return fmpz_mat([[fmpz_mat([[w[i] for i in J] for w in B]).det() for J in C[n]] for B in combinations(A,n)])
def ker(R):
 mat,den,rank=R.rref()
 J=[next(j for j in range(mat.ncols()) if mat[i,j]) for i in range(rank)]
 cols=[]
 for j in range(mat.ncols()):
  if j in J: continue
  col=[(-mat[J.index(k),j] if k in J else den*int(j==k)) for k in range(mat.ncols())]
  from math import gcd
  l=gcd(*map(int,col))
  cols.append([int(y)//l for y in col])
 return cols
def central(i):
 rng=Random(47)
 cols = [J for J in C[4] if i not in J]
 rows=[]
 for _ in range(38):
  A=matrix([rng.randrange(-4,5)for _ in v])
  R=restrict(A,5).tolist()
  rows.extend([[int(r[C[5].index(tuple(sorted((i,)+J)))])*(-1)**sum(z<i for z in J) for J in cols]for r in R])
 basis = [{J:1} for J in C[4] if i in J]
 basis+= [{J:w for J,w in zip(cols,z) if w}for z in ker(fmpz_mat(rows))]
 return sorted(basis,key=lambda t:-sum(z>=5 for z in next(iter(t))))
@lru_cache(None)
def minor(i,j,k,indices):
 return s.Poly(M[[0,i+1,j+1,k+1],list(indices)].det(),*v).as_dict()

def equations(i):
 """
 Return a list [E0,E1,E2,E3], constraints on α projections.
 """
 cols=central(i)
 B={}
 for j,k in combinations(range(5),2):
  other=tuple(l for l in range(5) if l not in [j,k])
  D={}
  for t,col in enumerate(cols):
   for J,w in col.items():
    for m,c in minor(*other,J).items():
     H=D.setdefault(m,{})
     H[t]=H.get(t,0)+(-1)**(j+k+1)*int(c)*w
  B[j,k]=D
 w=[sum(z>=5 for z in next(iter(t))) for t in cols]
 n=len(cols)
 terms=sorted(combinations_with_replacement(I,2),key=lambda j:-sum(k>=5 for k in j))
 # Determine independent quadratic basis, omit i^2
 tc=[]
 from collections import defaultdict
 T=[defaultdict(dict)for _ in range(5)]
 for j,k in terms:
  if j==i and k==i: continue
  for l in range(5):
   val=P[i]*(P[i]*(M[l+1,j]*P[k]+M[l+1,k]*P[j])-2*P[j]*P[k]*M[l+1,i])
   for m,c in s.Poly(val,*v).as_dict().items(): T[l][m][len(tc)]=int(c)
  tc.append((j,k))
 rows=[[r.get(k,0) for k in range(len(tc))]for tab in T for r in tab.values()]
 mat,den,rank=fmpz_mat(rows).rref()
 independent = [next(j for j in range(len(tc)) if mat[t,j])for t in range(rank)]
 assert rank==39
 R=[[],[],[],[]]
 for l in range(5):
  j,k,r,t=tuple(z for z in range(5) if z!=l)
  D=defaultdict(dict)
  for idx1,idx2,p in [((j,k),(r,t),1),((j,r),(k,t),-1),((j,t),(k,r),1)]:
   for m,A in B[idx1].items():
    for b,L in B[idx2].items():
     row=D[tuple(j1+j2 for j1,j2 in zip(m,b))]
     for x,o in A.items():
      for y,z in L.items():
       key=tuple(sorted([x,y])); row[key]=row.get(key,0)+p*o*z*(-1)**l
  for m,r in T[l].items():
   for q,c in r.items():
    if q in independent: D[m][(n+independent.index(q),)]=-c
  for m,r in D.items():
   deg=sum(m[-2:])+int(l>=3);r={k:c for k,c in r.items()if c}
   if r: R[deg].append(r)
 return cols, [tc[j]for j in independent], w, R

def space(xs):
 keys=sorted(set.union(*map(set,xs)),key=lambda x:(len(x),x)) if xs else []
 M=fmpz_mat([[r.get(k,0)for k in keys]for r in xs])
 mat,den,rank=M.rref()
 return [{k:s.Rational(int(c),int(den))for k,c in zip(keys,r)if c}for r in mat.tolist()[:rank]]


def check_descending_b(columns,V):
 # Weighted degree four. Only retain equations of the target torus character.
 from flint import fmpq
 wt=[(1,1),(-1,1),(0,0),(1,-1),(-1,-1),(0,1),(1,0),(-1,0),(0,-1)]
 def add(*vectors):
  return tuple(map(sum,zip(*vectors)))
 n=len(columns)
 W=[add(*(wt[j]for j in next(iter(t))))for t in columns]
 W+=[add(wt[j],wt[k]) for j,k in combinations_with_replacement(range(5,9),2)]
 B=range(4,28)
 q=range(n,n+10)
 keep=set(B)|set(q)
 rows=[]
 for R in V[2]:
  row={k:fmpq(int(a.p),int(a.q))for k,a in R.items()if set(k).issubset(keep)}
  if row: rows.append(row)
 def char(k):
  return add(*(W[j]for j in k))
 for row in rows: assert len(set(map(char,row)))==1
 multipliers=list(combinations_with_replacement(B,2))+[(k,)for k in q]
 for j in q:
  chars=char((j,j))
  equations=[]
  for row in rows:
   target=char(next(iter(row)))
   for t in multipliers:
    if add(char(t),target)==chars:
     equations.append({tuple(sorted(t+k)):v for k,v in row.items()})
  piv={}
  def reduce(row):
   while row:
    k=max(row,key=lambda k:(-len(k),k))
    if k not in piv:
     piv[k]={l:a/row[k]for l,a in row.items()}
     return False
    coeff=row[k]
    for l,v in piv[k].items():
     val=row.get(l,0)-coeff*v
     if val: row[l]=val
     elif l in row: del row[l]
   return True
  for row in sorted(equations,key=len): reduce(row)
  assert reduce({(j,j):fmpq(1)})
 print('all ten vertical coefficients vanish on the descending b stratum')

def data(i):
 global x,X,B,D,N,t,c,Z,col,tc
 col,tc,w,R=equations(i);n=len(col)
 V=list(map(space,R))
 if i==2: check_descending_b(col,V)
 print('columns, ranks',n,list(map(len,V)))
 x=s.symbols('x:'+str(n)); t=s.symbols('y:'+str(len(tc)))
 c=x+t
 Z = [[sum(a*s.prod(c[v]for v in k) for k,a in r.items())for r in R]for R in V]
 X,B,D,N=[[x[j]for j,l in enumerate(w) if l==z]for z in [3,2,1,0]]
 assert (n,list(map(len,V))) == ((57,[51,100,73,16]) if i==2 else (62,[51,98,85,28]))
def elim(Q,vars):
 M,P=s.linear_eq_to_matrix(Q,vars)
 assert not M.free_symbols
 mat,J=M.rref()
 K=M.T.rref()[1]
 y=s.Matrix([v if j not in J else 0 for j,v in enumerate(vars)])
 sol=M[list(K),list(J)].inv()*(P-M*y)[list(K),:]
 sub=dict(zip([vars[j]for j in J],map(s.expand,sol)))
 return sub, sorted(set(s.expand(q.xreplace(sub))for q in Q)-{0},key=str)



def case(i,idx):
 norm=dict.fromkeys(X,s.S.Zero)
 for k in idx: norm[X[k]]=s.S.One
 Q=[]
 for deg,var in [(3,B),(2,D+list(t[:10])),(1,N+list(t[10:26])),(0,list(t[26:]))]:
  C,r=elim([s.expand(q.xreplace(norm)) for q in Z[deg]],var)
  norm.update(C); Q+=r
 return norm,Q

def spanrank(rows):
 monomials = sorted(set.union(*(set(r) for r in rows)))
 return s.Matrix([[r.get(k,0)for k in monomials]for r in rows]).rank()

def check_cases(i):
 data(i)
 # A leading form with kernel line in the second orbit
 C,Q=case(i,[0,1]if i==2 else [0])
 assert all(not C[k]for k in t)
 C,Q=case(i,[0]if i==2 else [2])
 if i==2:
  # Shear with delta_1 = 1.
  TT=[C.get(k,k)for k in t]
  ds=[0,0,0,0,0,0,u,a,b]
  f=s.Poly(sum(y*(P[j]*ds[k]+P[k]*ds[j])for y,(j,k) in zip(TT,tc)),a,b,d,g,h)
  forms=[s.Poly(q,*c).as_dict()for q in Q]
  assert spanrank(forms)==spanrank(forms+[s.Poly(z,*c).as_dict()for z in f.coeffs()])
  print('anisotropic shear checked')
  return
 n=dict.fromkeys([x[k]for k in [9,15,17,21]],s.S.Zero)|{x[43]:x[43]+x[11]*x[18]}
 Q=sorted(set(s.expand(z.xreplace(n))for z in Q)-{0},key=str)
 T=[s.expand(C.get(k,k).xreplace(n))for k in t]
 V=[x[i] for i in [5,6,23,24,11,12,18,43,27,45,46]]+[t[i]for i in [2,7,8,9]]
 eq=s.Poly(sum(z*P[i]*P[j]for z,(i,j) in zip(T,tc)),a,b,d,g,h)
 assert eq.diff(d).coeff_monomial(1)==T[38]
 check=[t[2]]+[T[38]*k for k in V[:4]]+[z for m,z in eq.diff(d).terms() if sum(m)]
 G=s.groebner(Q,*V,domain=s.QQ,order='grevlex')
 print('Groebner size',len(G))
 for z in check:
  y=s.expand(z)
  for j in range(1,5):
   y=G.reduce(y)[1]
   if not y: break
   y=s.expand(y**2)
  else: raise AssertionError(z)
  print('power',2**(j-1))
 print('isotropic reduction checked')
 r,z,w=t[7],t[8],t[9]
 p,l,m,j,R,L,U=[x[k] for k in [11,12,18,27,43,45,46]]
 A=R+p*m
 cut=dict.fromkeys(V[:4]+[t[2]],s.S.Zero)
 ff=[s.expand(v.xreplace(cut)) for v in Q]
 rel=[p*z-l*r,p*w-m*r,l*w-m*z]
 G=s.groebner(rel,*V,domain=s.QQ)
 G2=s.groebner(ff,*V,domain=s.QQ)
 assert list(G)==list(G2)
 # Euler normal form and the quadratic Hamiltonian
 expected={2:1,11:p,12:l,18:m,27:j,43:A,45:L,46:U,49:p*j-2*r,50:l*j-z,
           53:-z,54:m*j-2*w,60:j*A}
 for k,Xi in enumerate(x):
  val=C.get(Xi,Xi).xreplace(n).xreplace(cut)
  assert not G.reduce(s.expand(val-expected.get(k,0)))[1]
 J=j*R+2*m*r-l*z/2
 K=j**2*R-j*(l*z-4*m*r)+z**2-4*r*w
 def form(y,u):
  return r*y*y+z*y*u+w*u*u
 N=form(g,h)+A*form(a,b)+l*(2*r*a*g+z*(a*h+b*g)+2*w*b*h)/2+J*(a*h-b*g)
 E=a*(p*j*U-l*j*L+L*z-2*U*r)+b*(-m*j*L+2*L*w-U*z)-j*(L*g+U*h)
 difference=eq.as_expr().xreplace(cut)-K*d-N-E
 assert all(not G.reduce(q)[1]for q in s.Poly(difference,*v).coeffs())
 hess=s.hessian(N,[a,b,g,h])
 pt={r:2,z:3,w:7,p:10,l:15,m:35,R:4-350,j:6,L:1,U:3}
 print('example',K.subs(pt),hess.subs(pt).det())
 assert K.subs(pt)*hess.subs(pt).det()!=0

if __name__=='__main__':
 for i in [2,4]: check_cases(i)
