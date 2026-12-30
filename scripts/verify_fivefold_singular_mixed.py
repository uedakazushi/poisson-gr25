"""Check singular linear centers off B on Y5, with nonzero exterior S^4 part.
Run from scripts/ with SymPy and python-flint. No cached ideals are read.
"""
import verify_fivefold_singular_pole as V
from itertools import combinations
from functools import lru_cache
import sympy as s

c,e,h,a,f=v=s.symbols('c e h a f')
b=c*f+a*h
d=e*f+b*h
u=a*e-b*c
P=s.Matrix([u,a,b,d,f,c,e,1,h])
M=s.Matrix.hstack(P,P.jacobian(v)).T
@lru_cache(None)
def minor(i,j,k,indices):
 return s.Poly(M[[0,i+1,j+1,k+1],list(indices)].det(),*v).as_dict()
def gen():
 V.P=P;V.M=M;V.v=v;V.minor=minor
 V.central=lambda i:[{tuple(sorted(J+(7,))):1} for J in sorted(combinations([k for k in range(9)if k!=7],3),key=lambda H:sum(z>=5 for z in H))]
 cols,tc,w,R=V.equations(7)
 return cols,tc,w,list(map(V.space,R))
col,tc,w,R=gen()
x=s.symbols('x:56');y=s.symbols('y:39')
z=x+y
r=[[sum(v*s.prod(z[i]for i in k)for k,v in row.items())for row in Q]for Q in R]
H,A,B,C=[x[i:j]for i,j in [(0,10),(10,40),(40,55),(55,56)]]
Y0,Y1,Y2=y[:9],y[9:25],y[25:]
elim=V.elim
def c1():
 N={C[0]:s.S.One}
 F0,Q0=elim([v.xreplace(N)for v in r[0]],A)
 assert not Q0
 N.update(F0)
 F1,Q1=elim([s.expand(v.xreplace(N))for v in r[1]],H+Y1)
 N.update(F1)
 print('Q1',len(Q1),len(F1))

 return N,Q1
def data():
 N,Q1=c1()
 F2,Q2=elim([s.expand(q.xreplace(N))for q in r[2]],Y2)
 N.update(F2)
 Q3=sorted(set(s.expand(v.xreplace(N))for v in r[3])-{0},key=str)
 print('Q2 Q3',len(Q2),len(Q3))
 return N,Q1,Q2,Q3
def norm(**kw):
 return {s.Symbol(k):s.sympify(v)for k,v in kw.items()}
def red(E):
 return sorted(set(s.expand(f)for f in E)-{0},key=lambda f:(len(f.free_symbols),len(str(f)),str(f)))
def elimunit(vars,Q):
 sub={}
 vs=list(vars)
 Q=red(Q)
 while True:
  sel=None
  for f in Q:
   for v in sorted(set(vs)&f.free_symbols,key=vs.index):
    coeff=f.coeff(v)
    if coeff and not coeff.free_symbols and f.coeff(v,2)==0 and s.degree(f,v)==1:
     sel=v,s.expand(v-f/coeff);break
   if sel:break
  if not sel:break
  v,f=sel
  t={v:f}
  vs.remove(v)
  sub={k:s.expand(z.xreplace(t))for k,z in sub.items()}|t
  Q=red([q.xreplace(t)for q in Q])
 return sub,Q
def fields():
 M=s.Matrix([[0,u,b,d,e],[-u,0,-a,-b,-c],[-b,a,0,f,1],[-d,b,-f,0,h],[-e,c,-1,-h,0]])
 x0,x1,x2,p,q,r,t,u0,u1=s.symbols('s:9')
 R=s.Matrix([[x0,p,q,r,0],[0,x1,r,t,0],[0,0,-x0,0,0],[0,x2,-p,-x1,0],[0,0,u0,0,u1]])
 dM=R*M+M*R.T-(-x0+u1)*M
 C=s.Matrix([-dM[1,4],dM[0,4],dM[3,4],-dM[1,2],dM[2,3]])
 return C.jacobian([x0,x1,x2,p,q,r,t,u0,u1])
F=fields()
def tangent(T):
 g=s.expand(sum(z*P[i]*P[j]for z,(i,j)in zip(T,tc)))
 t=s.Matrix([g]).jacobian(v)*F
 rows=[s.Poly(z,*v).as_dict()for z in t]
 keys=sorted(set.union(*map(set,rows)))
 return g,s.Matrix([[s.expand(d.get(k,s.S.Zero))for d in rows] for k in keys])
import verify_fivefold_shear_exclusions as U

from verify_fivefold_plane_negative import jacobian
def coords(pol):
 mapping=[0,-4,-5,2,8,-3,1,-6,-7]
 row={}
 for i,coeff in enumerate(pol):
  hh=next(iter(col[i]))
  J=tuple(mapping[j]for j in hh)
  sign=(-1)**(sum(j<0 for j in J)+sum(abs(a)>abs(b)for a,b in combinations(J,2)))
  row[V.C[4].index(tuple(sorted(map(abs,J))))]=sign*coeff
 return row

assert list(map(len,r)) == [30,83,95,52]
N,Q1,Q2,Q3=data()
# Candidate family
rho=s.Symbol('l')
U0={y[4]:s.S.Zero,y[1]:s.S.Zero,y[6]:s.S.Zero,y[5]:s.S.One,
    x[43]:rho*y[0],x[52]:-rho*y[3],x[54]:-rho*y[8]}
U0.update(dict.fromkeys([x[j]for j in [40,41,42,45,46,48,49,50,51]],s.S.Zero))
for block in [Q1,Q2,Q3]: assert all(not s.expand(q.xreplace(U0))for q in block)
alpha=[s.expand(N.get(k,k).xreplace(U0))for k in x]
theta=[s.expand(N.get(k,k).xreplace(U0))for k in y]
print("family, nonzero Euler entries",[(j,c)for j,c in enumerate(alpha)if c])
print("potential",tangent(theta)[0])
def Q(**kw):return dict.fromkeys(Y0,s.S.Zero)|norm(**kw)
cases=[norm(y4=1,y1=0,y6=0,y5=0),norm(y4=0,y1=1,y6=0,y0=0,y5=0,y2=0),
       Q(y5=1),Q(y5=1,y0=1),Q(y5=1,y3='y3'),Q(y5=1,y3=1,y7=1),
       Q(y3=1),Q(y0=1),Q(y0=1,y7=1),Q(y2=1),Q()]
def run(k):
 E=cases[k]|norm(x45=0)
 res=[]
 for block in (Q1,Q2,Q3):
  sub,res=elimunit(B+Y0,[q.xreplace(E) for q in block]+res)
  E={j:s.expand(t.xreplace(sub)) for j,t in E.items()}|sub
 if k<2:
  assert s.S.One in res
  print(k,"empty")
  return
 cuts=[{}]
 if k==4:
  vs=[j for j in B+Y0 if j not in E]+[y[3]]
  G=s.groebner(res,*vs,order='grevlex',domain=s.QQ)
  for j in (40,46,49,50,51):assert not G.reduce(x[j]**2)[1]
  for j in (43,54):assert not G.reduce(x[j]*y[3])[1]
  cuts=[dict.fromkeys([x[j]for j in (40,43,46,49,50,51,54)],s.S.Zero)]
 elif k in (2,9):
  assert all(any(s.cancel(t/x[j]**2).is_number for t in res)for j in [46,50])
  cuts=[norm(x46=0,x50=0)]
 elif k==7:
  assert -2*x[40]*x[53] in res
  cuts=[norm(x40=0),norm(x53=0)]
 for cut in cuts:
  assert all(not s.expand(t.xreplace(cut))for t in res)
  E1={j:s.expand(t.xreplace(cut))for j,t in E.items()}|cut
  if k in [3,4,5]:
   Z=E1|{rho:x[43]if k==3 else -x[52]/E1[y[3]]}
   assert all(not s.cancel(N.get(j,j).xreplace(E1)-t.xreplace(Z))
              for j,t in zip(x+y,alpha+theta))
   print(k,"in family")
  else:
   poly,D=tangent([s.expand(N.get(j,j).xreplace(E1))for j in y])
   if k==10:assert not poly
   else:assert D.to_DM().rank()<9
   print(k,cut,"excluded",poly)
for k in range(len(cases)):run(k)
def sample():
 pars=s.symbols('A B J D Z')
 at=dict(zip(pars,map(s.Integer,[2,3,4,6,7])))
 p0,b0,j,d0,z=pars
 E={y[0]:0,y[3]:z,y[8]:0,y[2]:0,y[7]:0,rho:-p0/z,x[44]:b0,x[47]:j,x[53]:d0}
 E={t:s.sympify(q)for t,q in E.items()}
 pol=[s.cancel(t.xreplace(E))for t in alpha]
 assert tangent([s.expand(t.xreplace(E).subs(at))for t in theta])[1].rank()==9
 row=coords(pol)
 c={i:U.F(str(v.subs(at)))for i,v in row.items()if v.subs(at)}
 assert not U.A.pair(c,c)
 q=U.get(row,at)
 G=U.orbit(q)
 T=G+[U.col(U.get({i:v.diff(par)for i,v in row.items()},at))for par in pars]+[U.col(q)]
 dims=(126-len(jacobian(c)),len(U.span(G)),len(U.span(T)),len(U.span(U.evaluate(T))))
 print("Jacobi tangent, orbit, family, evaluation",dims)
 assert dims==(18,14,18,10)
sample()
def lower():
 E={C[0]:s.S.Zero}
 n,q=elim([v.xreplace(E)for v in r[0]],Y0)
 m=s.Matrix(5,3,B)
 G=s.groebner(q,*B,order='grevlex',domain=s.QQ)
 for i,k in combinations(range(5),2):
  for j,l in combinations(range(3),2):
   if {i,k}&{0,3}:
    f=s.expand(m[[i,k],[j,l]].det())
    assert not G.reduce(s.expand(f**4))[1]
 sub=dict.fromkeys(B[:3]+B[9:12],s.S.Zero)
 P0,B0,R0,S0,W0,T0,U0,C0,V0=B[3:9]+B[12:]
 assert set(red([v.xreplace(sub) for v in q]))=={-P0*T0+R0*S0,(-S0*V0+T0*U0)/2,-B0*T0+R0*W0-S0*C0+W0*U0}
 assert all(not s.expand(t)for t in [v.xreplace(dict.fromkeys(B,s.S.Zero)|dict.fromkeys(Y1,s.S.Zero)|E)for v in r[1]])
 print("lower stratum, degree zero",red([v.xreplace(sub) for v in q]),[n[v].xreplace(sub) for v in Y0])
 # Witness
 E=dict.fromkeys(x+y,s.S.Zero)|norm(x7=20,x22=-5,x24=-8,x28=-7,x30=-3,x34=-8,x36=-5,
   x43=1,x54=1,y5=1,y13=8,y15=3,y18=5,y23=7,y24=8,y30=-10,y38=10)
 assert all(not t.xreplace(E)for block in r for t in block)
 poly,D=tangent([E[t]for t in y])
 print("lower stratum, witness",poly,D.rank())
 assert D.rank()==9
lower()
def bounds():
 t=s.Symbol('t')
 rank1=[{41:1},{41:1,53:1},{47:1},{44:1},{49:1},{49:1,43:1},{40:1},{40:1,52:1},
        {40:1,46:1,52:t},{46:1},{46:1,52:1},{43:1},{52:1}]
 rank2=[{45:-1,52:-t},{43:1,45:-1,52:1},{43:1,47:1},{44:1,46:1},{43:1,46:1,47:1},
        {43:1,53:1},{44:1,52:1},{43:1,52:1,53:1}]
 rank3=[{45:1,52:-1,47:t},{45:1,52:-1,47:1,53:1}]
 for rank,forms in enumerate([rank1,rank2,rank3],1):
  for o in forms:
   E=dict.fromkeys(B+C,s.S.Zero)|{x[j]:s.sympify(v)for j,v in o.items()}
   row=[]
   for i,v,goal in [(1,A+Y1,[33,37,40][rank-1]),(2,H+Y2,22)]:
    Z=s.linear_eq_to_matrix([q.xreplace(E)for q in r[i]],v)[0]
    if not Z.free_symbols: assert Z.rank()>=goal;row.append(Z.rank());continue
    a0=0 if rank==1 else 2
    Z0=Z.subs(t,a0)
    J=Z0.rref()[1][:goal]; I=Z0[:,list(J)].T.rref()[1]
    g=s.factor(Z[list(I),list(J)].det(method='domain-ge'))
    assert len(J)==goal and g
    roots=s.roots(g,t)
    assert sum(roots.values())==s.degree(g,t)
    for w0 in roots:
     if rank==1 or w0!=0:
      assert Z.subs(t,w0).rank()>=goal,(rank,w0,goal,Z.subs(t,w0).rank())
    row.append((len(J),g))
   print(rank,o,row)
bounds()
