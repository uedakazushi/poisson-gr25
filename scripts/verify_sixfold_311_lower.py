#!/usr/bin/env python3
"""Exact charts of the lower positive loci for the (3,1,1)-torus."""
from verify_sixfold_311_positive import *
import json
cuts={
(0, 0, 1): 'x20,x18,x17+1,x16+1,x13-x14-1,x12-x14-1,2*x11-1,x10,2*x7-2*x8+1,x6-x8',
 (0, 0, 2): 'x20,x18,x17-1,x16,x13-x14,x12-x14+1,2*x11+1,2*x10+1,2*x7-2*x8-1,2*x6-2*x8-1',
 (0, 0, 3): 'x20,x18,x17,2*x16+1,x13-x14-1,2*x12-2*x14-1,x11,4*x10+1,2*x9-x15,2*x8-x14,4*x7-2*x14-1,2*x6-x14-1',
 (0, 0, 4): 'x20,x18,x17+1,x16+1,x13-x14-1,x12-x14-1,x11,x10,2*x7-2*x8+1,x6-x8',
 (0, 0, 5): 'x20,x18,x17-1,x16,x13-x14,x12-x14+1,x11,x10,2*x7-2*x8+1,x6-x8',
 (0, 0, 6): 'x20,x18,x17,2*x16+1,x13-x14-1,2*x12-2*x14-1,x11,x10,x9+x15,x8+x14,x7+x14+1,2*x6+2*x14+1',
 (0, 0, 7): 'x20,x18,x17,x16,x13-x14,x12-x14+1,2*x11+1,2*x10+1,2*x7-2*x8-1,2*x6-2*x8-1',
 (0, 0, 8): 'x20,x18,x17,x16,x13-x14,x12-x14+1,2*x11-1,x10,2*x7-2*x8+1,x6-x8',
 (0, 0, 9): 'x20,x18,x17,x16,x13-x14+1,x12-x14+2,x11,4*x10+1,4*x9+x15,4*x8+x14,4*x7+x14-1,4*x6+x14-2',
 (0, 0, 10): 'x20,x18,x17,x16,x13-x14,x12-x14+1,x11,2*x10+1,2*x7-2*x8-1,2*x6-2*x8-1',
 (0, 0, 11): 'x20,x18,x17,x16,x13-x14,x12-x14+1,x11,x10,2*x7-2*x8+1,x6-x8',
 (0, 0, 12): 'x20,x18,x17,x16+1,x13-x14-1,x12-x14-1,x11,x10,2*x7-2*x8+1,x6-x8',
 (0, 1, 1): 'x20,x18,x17,x16,x15,x14,x13,x12,x11,x10,2*x6-2*x7-1',
 (0, 1, 2): 'x20,x18,x17,x16,x13-x14,x12-x14,x11,x10,2*x7-2*x8+1,x6-x8',
 (0, 1, 3): 'x20,x18,x17,x16,x15,x14,x13,x12,x11,x7-x8+x10,2*x6-2*x8-1',
 (0, 1, 4): 'x20,x18,x17,x16,x13-x14,x12-x14,x11,2*x10+1,2*x7-2*x8-1,2*x6-2*x8-1',
 (0, 1, 5): 'x20,x18,x17,x16,x15,x14,x13,x12,x10-x11,x7-x8+x11,2*x6-2*x8-1',
 (0, 1, 6): 'x20,x18,x17,x16,x13-x14,x12-x14,2*x11+1,2*x10+1,2*x7-2*x8-1,2*x6-2*x8-1',
 (0, 1, 7): 'x20,x18,x17,x16,x15,x14,x13,x12,x10,x7-x8+x11,2*x6-2*x8+2*x11-1',
 (0, 1, 8): 'x20,x18,x17,x16,x13-x14,x12-x14,2*x11-1,x10,2*x7-2*x8+1,x6-x8',
 (0, 2, 1): '6*x20-1,x18,x17,x16,x15,x14,x13,x12,x10-x11,x7-x8+x11,x6-x8',
 (0, 2, 2): '6*x20-1,x18,x17,x16,x15,x14,x13,x12,x10,x7-x8+x11,x6-x8+x11',
 (0, 2, 3): '6*x20-1,x18,x17,x16,x13-x14,x12-x14,x11,x10,x7-x8,x6-x8',
 (0, 2, 4): '6*x20-1,x18,x17,x16,x15,x14,x13,x12,x11,x10,x6-x7',
 (0, 2, 5): '6*x20-1,x18,x17,x16,x15,x14,x13,x12,x11,x7-x8+x10,x6-x8',
 (0, 3, 1): 'x20,x18,x17,x16,x13-x14,x12-x14,x11,x10,x7-x8,x6-x8',
 (0, 3, 2): 'x20,x18,x17,x16,x12-x13,x11,x10,x6-x7,x9*x14-x8*x15,x9*x13-x7*x15,x8*x13-x7*x14',
 (0, 3, 3): 'x20,x18,x16,x13-x14+x17,x12-x14+x17,x10,x7-x8+x11,x6-x8+x11,x11*x15-x9*x17,x11*x14-x8*x17,x9*x14-x8*x15',
 (0, 3, 4): 'x20,x18,x17,x13-x14,x12-x14+x16,x11,x7-x8+x10,x6-x8,x10*x15-x9*x16,x10*x14-x8*x16,x9*x14-x8*x15',
 (0, 3, 5): 'x20,x18,x16-x17,x13-x14,x12-x14+x17,x10-x11,x7-x8+x11,x6-x8,x11*x15-x9*x17,x11*x14-x8*x17,x9*x14-x8*x15',
 (1, 0, 1): 'x20,x18,x17+1,x16+1,x13-x14-1,x12-x14-1,x11,x10,2*x7-2*x8+1,x6-x8',
 (1, 0, 2): 'x20,x18,x17+2,x16+2,x13-x14-1,x12-x14-2,x11,2*x10-1,2*x9+2*x15+1,x8+x14+1,2*x7+2*x14+3,2*x6+2*x14+1',
 (1, 0, 3): 'x20,x18,x17+1,x16+1,x13-x14-1,x12-x14-1,2*x11-1,x10,2*x7-2*x8+1,x6-x8',
 (1, 0, 4): 'x20,x18,x17+2,x16+2,x13-x14-1,x12-x14-2,x11-1,x10,2*x9-x15-1,2*x8-x14-2,2*x7-x14,2*x6-x14-1',
 (1, 0, 5): 'x20,x18,x17-1,x16,x13-x14,x12-x14+1,x11,x10,2*x7-2*x8+1,x6-x8',
 (1, 0, 6): 'x20,x18,x17-2,x16,x13-x14+1,x12-x14+2,x11,2*x10-1,2*x9+2*x15-1,x8+x14-1,2*x7+2*x14-1,2*x6+2*x14-3',
 (1, 0, 7): 'x20,x18,x17-1,x16,x13-x14,x12-x14+1,2*x11+1,2*x10+1,2*x7-2*x8-1,2*x6-2*x8-1',
 (1, 0, 8): 'x20,x18,x17-2,x16,x13-x14+1,x12-x14+2,x11+1,x10+1,2*x9-x15+1,2*x8-x14+2,2*x7-x14,2*x6-x14+1',
 (1, 0, 9): 'x20,x18,x17,x16,x13-x14,x12-x14+1,2*x11+1,2*x10+1,2*x7-2*x8-1,2*x6-2*x8-1',
 (1, 0, 10): 'x20,x18,x17,x16,x13-x14,x12-x14+1,2*x11-1,x10,2*x7-2*x8+1,x6-x8',
 (1, 0, 11): 'x20,x18,x17,x16,x13-x14,x12-x14+1,x11,2*x10+1,2*x7-2*x8-1,2*x6-2*x8-1',
 (1, 0, 12): 'x20,x18,x17,x16,x13-x14,x12-x14+1,x11,x10,2*x7-2*x8+1,x6-x8',
 (1, 0, 13): 'x20,x18,x17,x16,x12-x13+1,x11,x10,10*x9+5*x15+1,10*x8+5*x14-4,10*x7+5*x13+1,10*x6+5*x13-4',
 (1, 0, 14): 'x20,x18,x17,x16,x13-x14+1,x12-x14+2,x11,x7-x8+x10,2*x6-2*x8-1,10*x10*x15+10*x9+4*x10+5*x15+1,10*x10*x14+10*x8-16*x10+5*x14-4,10*x9*x14-10*x8*x15-4*x8-16*x9-x14-4*x15',
 (1, 0, 15): 'x20,x18,x17,x16,x12-x13+1,x11,2*x10+1,10*x9-1,5*x8+2,10*x7-1,10*x6-1',
 (1, 0, 16): 'x20,x18,x17,x16-1,x13-x14-1,x12-x14+1,x11+1,x10+1,4*x9+x15+1,4*x8+x14+2,4*x7+x14-2,4*x6+x14',
 (1, 0, 17): 'x20,x18,x17,x16-1,x13-x14-1,x12-x14+1,x11-1,x10,4*x9+x15-1,4*x8+x14-2,4*x7+x14+2,4*x6+x14',
 (1, 0, 18): 'x20,x18,x17,x16+1,5*x15-1,5*x14+4,5*x13-1,5*x12-1,x11,x10,2*x6-2*x7-1',
 (1, 0, 19): 'x20,x18,x17,x13-x14-1,x12-x14+x16,x11,x10,x7-x8+1,2*x6-2*x8+1,10*x9*x16+10*x9+5*x15+2*x16+1,10*x8*x16+10*x8+5*x14-8*x16-4,5*x9*x14-5*x8*x15+x8+4*x9+x14+4*x15',
 (1, 0, 20): 'x20,x18,x17,x16+1,x13-x14-1,x12-x14-1,x11,x10,2*x7-2*x8+1,x6-x8',
 (1, 0, 21): 'x20,x18,x17,x13-x14-1,x12-x14+x16,x11,2*x10+x16+1,2*x7-2*x8-x16-1,2*x6-2*x8-1,10*x9*x16+5*x15*x16+10*x9-2*x16-1,10*x8*x16+5*x14*x16+10*x8+8*x16+4,10*x9*x14-10*x8*x15+2*x8+8*x9-x14-4*x15',
 (1, 1, 1): 'x20,x18,x17,x16,x15,x14,x13,x12,x11,x10,2*x6-2*x7-1',
 (1, 1, 2): 'x20,x18,x17,x16,x15,x14,x13,x12,x11,x7-x8+x10,2*x6-2*x8-1',
 (1, 1, 3): 'x20,x18,x17,x16,x15,x14,x13,x12,x10-x11,x7-x8+x11,2*x6-2*x8-1',
 (1, 1, 4): 'x20,x18,x17,x16,x15,x14,x13,x12,x10,x7-x8+x11,2*x6-2*x8+2*x11-1',
 (1, 1, 5): 'x20,x18,x17,x16,x13-x14,x12-x14,2*x11+1,2*x10+1,2*x7-2*x8-1,2*x6-2*x8-1',
 (1, 1, 6): 'x20,x18,x17,x16,x13-x14,x12-x14,2*x11-1,x10,2*x7-2*x8+1,x6-x8',
 (1, 1, 7): 'x20,x18,x17,x16,x13-x14,x12-x14,x11,2*x10+1,2*x7-2*x8-1,2*x6-2*x8-1',
 (1, 1, 8): 'x20,x18,x17,x16,x13-x14,x12-x14,x11,x10,2*x7-2*x8+1,x6-x8',
 (1, 1, 9): 'x20,x18,x17,x16,x12-x13,x11,2*x10+1,10*x9-1,5*x8+2,10*x7-1,10*x6-1',
 (1, 1, 10): 'x20,x18,x17,x13-x14,x12-x14+x16,x11,x10,x7-x8+1,2*x6-2*x8+1,10*x9*x16+5*x15+2*x16,10*x8*x16+5*x14-8*x16,5*x9*x14-5*x8*x15+x14+4*x15',
 (1, 2, 1): '6*x20-1,x18,x17,x16,x15,x14,x13,x12,x10,x7-x8+x11,x6-x8+x11',
 (1, 2, 2): '6*x20-1,x18,x17,x16,x15,x14,x13,x12,x10-x11,x7-x8+x11,x6-x8',
 (1, 2, 3): '6*x20-1,x18,x17,x16,x15,x14,x13,x12,x11,x10,x6-x7',
 (1, 2, 4): '6*x20-1,x18,x17,x16,x15,x14,x13,x12,x11,x7-x8+x10,x6-x8',
 (1, 2, 5): '6*x20-1,x18,x17,x16,x13-x14,x12-x14,x11,x10,x7-x8,x6-x8',
 (1, 3, 1): 'x20,x18,x17,x16,x12-x13,x11,x10,x6-x7,x9*x14-x8*x15,x9*x13-x7*x15,x8*x13-x7*x14',
 (1, 3, 2): 'x20,x18,x17,x16,x13-x14,x12-x14,x11,x10,x7-x8,x6-x8',
 (1, 3, 3): 'x20,x18,x16,x13-x14+x17,x12-x14+x17,x10,x7-x8+x11,x6-x8+x11,x11*x15-x9*x17,x11*x14-x8*x17,x9*x14-x8*x15',
 (1, 3, 4): 'x20,x18,x17,x13-x14,x12-x14+x16,x11,x7-x8+x10,x6-x8,x10*x15-x9*x16,x10*x14-x8*x16,x9*x14-x8*x15',
 (1, 3, 5): 'x20,x18,x16-x17,x13-x14,x12-x14+x17,x10-x11,x7-x8+x11,x6-x8,x11*x15-x9*x17,x11*x14-x8*x17,x9*x14-x8*x15',
 (2, 0, 0): 'x20,x17,x13-x14-x16,x12-x14-2*x16,x11,x10,x7-x8-1,x6-x8-2,x5,x4,x3-x9,x2-x8,x1-x8-1,x0-x8-2,x16^2-x18-x19,x15*x16-x9*x18-x9*x19,x14*x16-x8*x18-x8*x19,x9*x16-x15,x8*x16-x14,x9*x14-x8*x15,x9^2*x18+x9^2*x19-x15^2,x8*x9*x18+x8*x9*x19-x14*x15,x8^2*x18+x8^2*x19-x14^2',
 (2, 0, 2): 'x20,x19,x17,x16,x13-x14,x11,x10+1,x7-x8-1,x6-x8-1,x5,x4,2*x3-x9,2*x2-x8,2*x1-x8,2*x0-x8-2,x9*x14-x8*x15,x9*x12-x8*x15-2*x15,x8*x12-x8*x14-2*x14',
 (2, 2, 0): 'x20,x18,x17,x16,x12-x13,x11,x10,x7-x8-1,x6-x8-1,x5,x4+1,x3-2*x9,x2-2*x8-1,x1-2*x8-1,x0-2*x8-2,x9*x14-x8*x15,x9*x13-x8*x15-x15,x8*x13-x8*x14-x14',
 (2, 2, 2): 'x20,x17,3*x14-13*x15,3*x13+2*x15+3*x16,3*x12+17*x15-3*x16,x11,x10+1,5*x9+1,15*x8+13,15*x7-2,15*x6-17,x5,x4+1,5*x3+1,15*x2-2,30*x1+11,30*x0-19,10*x15*x16-2*x16^2+2*x18-x19',
 (2, 4, 4): 'x20,x13-x14+x16,x12-x14+2*x16,x11,x10,x8-1,x7-1,x6-1,x5,x4,x3-x9,x2-1,x1-1,x0-1,2*x16*x17-x17^2,x16^2,x17^3',
 (2, 6, 6): 'x20,x13-x14+x16,x12-x14+2*x16,x11,x10,x9-1,x8,x7,x6,x5,x4,x3-1,x2,x1,x0,2*x16*x17-x17^2,x16^2,x17^3'}
def eqs0(k):return [s.sympify(a)for a in cuts[k].split(',')]
def chart(k):
 n,c,j=k
 v=eqs0(k)
 if n<2:
  assert c<3
  omit={(1,0,14):10,(1,0,19):16,(1,0,21):16,(1,1,10):16}
  X=list(x[6:])
  if k in omit:
   v=v[:-1]
   X.remove(x[omit[k]])
   if k!=(1,0,14):X=[i for i in X if i not in [x[8],x[9]]]
  r=s.linsolve(v,X)
  sol,=r
  repl=dict(zip(X,sol))
  q=[s.S.Zero]*6+[s.expand(repl.get(i,i))for i in x[6:]]
  assert not any(s.expand(g.xreplace(repl))for g in v)
  return q
 if (c,j)==(0,0):
  v=v[:14]+[x[19]-x[16]**2+x[18],x[14]-x[8]*x[16],x[15]-x[9]*x[16]]
  omit=[8,9,16,18]
 if (c,j)==(0,2):
  v=v[:-3]+[x[12]-(x[8]+2)*x[16],x[14]-x[8]*x[16],x[15]-x[9]*x[16]]
  v.remove(x[16])
  omit=[8,9,16,18]
 if (c,j)==(2,0):
  v=v[:-3]+[x[13]-(x[8]+1)*x[16],x[14]-x[8]*x[16],x[15]-x[9]*x[16]]
  v.remove(x[16])
  omit=[8,9,16,19]
 if c==j==2:omit=[15,16,18]
 if c in [4,6]:
  v=v[:-3]+[x[16],x[17]]
  omit=[14,15,18,19]+([9]if c==4 else [])
 X=[r for i,r in enumerate(x)if i not in omit]
 sol,=s.linsolve(v,X)
 repl=dict(zip(X,sol))
 q=[s.expand(repl.get(i,i))for i in x]
 if (c,j) in [(0,2),(2,0)]:q[16]=s.S.Zero
 return q
def true(k,q):return tr(q)if k[0]==1 else q
def fields(k):return basis(k[0]%2)
from math import gcd,lcm
from random import Random
H=ground()
def val(q,k,seed=1):
 v=Random(seed)
 w={r:s.Integer(v.randint(2,19))for r in x}
 L=sorted(set().union(*(z.free_symbols for z in q)),key=str)
 def get(q):
  u=[f.xreplace(w)for f in q]
  m=lcm(*[int(a.q)for a in u])
  return combo([int(a*m)for a in u],fields(k))
 return P.badd(get(q),tau(),31),[get([g.diff(u)for g in q]) for u in L]
sl=[vf(i,j)for i in range(3)for j in range(3)]
def cols(q):return [P.sparse_column(y)for y in q]
def mat(q):return N.matrix(cols(q))
def lev(i,j,n):
 q=(i,j) if n==0 else (2-j,2-i)
 B=basis(n)
 sub=[B[i]for i in (list(range(6,21)) if n==0 else list(range(6))+list(range(12,21)))]
 if n==1:
  sub=[combo(tr([s.Integer(i==j)for j in range(21)]),B)for i in range(6,21)]
 W=mat(sub+[P.lie_derivative(vf(*q),z)for z in sub])
 L,piv=W.rref()
 assert len(piv)==15,piv
 return L[:15,15:]
def actions():
 U=lev(0,1,0)
 V=lev(1,0,0)
 Z=s.eye(15)
 return [(s.diag(*d)*(Z+t*z+t*t*z**2/2+t**3*z**3/6))for (z,t,d)in [(U,-2,[1]*6+[-1]*6+[1,-1,-1]),(V,-s.Rational(1,2),[-1]*6+[1]*6+[-1,-1,1])]]

E=combo([1,1,1],[roots[i]for i in (2,4,5)])
new=[(1,0,13),(1,0,14),(2,0,0)]
def rank(z):return P.rank_columns(cols(z))
def checknew():
 out=[]
 for k,d,st in zip(new,[11,11,10],[[-1,2,0],[-2*x[10]-1,2,0],[1,x[16],1]]):
  q=true(k,chart(k))
  p,b=val(q,k)
  a=[P.lie_derivative(u,p)for u in sl]
  Q=combo(q,fields(k))
  W=[P.lie_derivative(vf(i,j),Q)for i,j in [(0,1),(0,2),(1,2)]]
  assert not any(s.expand(v)for v in P.sparse_column(combo(st,W)).values()),k
  g=rank([P.lie_derivative(u,p)for u in P.vectors])
  J=[N.br(p,j)for j in H]
  data=[rank(a),g,rank(a+b+[p,tau()]),rank(a+b+[p,tau(),E]),P.rank_columns(J),P.rank_columns(J+[N.br(E,E)])]
  print(k,data,flush=True)
  assert data==[7,21,d,d+1,53-d,54-d]
  assert not any(s.expand(v)for v in N.br(Q,E).values())
  pf=bool(P.bivector_pfaffian(p))
  assert pf==(k==new[1])
  if not pf:
   assert not any(s.expand(v)for v in P.bivector_pfaffian(P.badd(Q,tau(),x[20])).values())
   assert any(P.add(P.add(P.mul(P.entry(p,i,a),P.entry(p,b,c)),P.mul(P.entry(p,i,b),P.entry(p,a,c)),-1),P.mul(P.entry(p,i,c),P.entry(p,a,b)))for i,a,b,c in combinations(range(6),4))
  out.append(dict(chart=list(k),ranks=data,poisson_rank=4+2*pf))
 return out


def compact(a):return [s.expand(s.together(f).as_numer_denom()[0])for f in a]
def covers():
 par=[s.S.Zero]*6+list(x[6:])
 U=lev(0,1,0)
 V=lev(1,0,0)
 assert U==-lev(0,1,1) and V==-lev(1,0,1)
 assert U**4==V**4==s.zeros(15)
 h=s.Matrix(x[6:])
 F=[s.expand((U**i*h)[12])for i in range(4)]
 assert [s.expand((V**i*h)[14])for i in range(4)]==[s.expand(F[3]/6),s.expand(F[2]/2),2*F[1],6*F[0]]
 J=[equations(A+e)for e in (C,D)]
 out=[]
 for n,c,a in [(n,c,0)for n in (0,1)for c in range(4)]+[k for k in cuts if k[0]==2]:
  if n<2:
   v=x[6:]
   L=[s.expand(g.xreplace(dict(zip(x,true((n,c,0),par)))))for g in J[n]]
   L.extend(f-int(b) for f,b in zip(F,['0110','0010','0001','0000'][c]))
   K=[k for k in cuts if k[:2]==(n,c)]
  else:
   v=x
   L=J[0]+[x[20]]+list(choices(0,1,2,3,4,5))[c]+list(choices(7,8,6,9,10,11))[a]
   K=[(n,c,a)]
  code=f"ring r=0,({fmt(v)}),dp;option(redSB);ideal Q=std(ideal({fmt(L)}));ideal K=1;ideal T;"
  for k in K:
   code+=f"T=std(ideal({cuts[k]}));K=intersect(K,T);"
   if c==3:continue
   q=chart(k)
   assert not any(s.expand(g.xreplace(dict(zip(x,q))))for g in eqs0(k))
   assert not any(s.expand(f.xreplace(dict(zip(x,true(k,q)))))for f in J[n%2])
   h=q
   if n==2 and (c,a)in [(0,2),(2,0)]:
    t=(x[12]-x[14])/2 if c==0 else x[13]-x[14]
    h=[g.subs(x[16],t)for g in q]
   pol=compact([i-j for i,j in zip(v,h[-len(v):])])
   code+=f'if(size(reduce(ideal({fmt(pol)}),T))>0){{"BAD";}}' if c not in (4,6) else ''
  code+='K=std(K);int i,j;poly p;for(i=1;i<=size(K);i++){p=reduce(K[i],Q);for(j=1;j<=15;j++){if(p==0){break;}p=reduce(p*K[i],Q);}print(string(j));}'
  data=list(map(int,sing(code)))
  print('covers',n,c,a,len(K),max(data),flush=True)
  assert max(data)<=15
  out.append([n,c,a,len(K),max(data)])
 return out


def transform():
 acts=actions()
 V=lev(1,0,0)
 U=s.eye(15)+V+V**2/2+V**3/6
 rows=[]
 for k in cuts:
  n,c,j=k
  if n==2 or c==3:continue
  q=chart(k)
  h=s.Matrix(q[6:])
  if c==0:
   for R in acts:
    z=dict(zip(x[6:],R*h))
    jj=next(m for a,b,m in cuts if a==n and b==0 and not any(s.expand(f.xreplace(z))for f in eqs0((a,b,m))))
    rows.append([n,j,jj])
  v=U*h
  assert v[14]
  h1=[0]*6+[s.expand(f/v[14])for f in v]
  l=[i for i in (0,1)if not any(s.expand(g.xreplace(dict(zip(x,h1)))-z)for g,z in zip(top(i),h1))]
  if c and not l and any(q[12:18]):assert n==1 and c==1 and j in (9,10)
  if c==0 and not l:assert j in [[3,6,9],[2,4,6,8,13,14,15,16,17,18,19,21]][n]
 return rows


def vanish(q):
 assert not any(s.expand(a)for a in q.values()),q
def testtorus(p,h):
 vanish(N.br(p,p))
 vanish(P.sparse_column(combo(h,[P.lie_derivative(u,p)for u in sl])))
 print('torus',s.factor(s.Matrix(3,3,h).charpoly().as_expr()),flush=True)
def arcs():
 a,b=x[14:16]
 d=10*b+3
 k=(0,0,3)
 q=chart(k);q[19]=0
 p=combo(q,basis(0))
 z=combo([0,60*a+34,-6+60*b,60*a+34,-6+60*b,0,0,-40,-40,-40,-40,-40,40*a-28,40*a+52,40*a+12,4*d,0,0,10*a+13,10*a-7,10*a+3,d,0,0],H[:18]+H[34:40])
 testtorus(combo([d,1],[p,z]),[120,80,2*d,20,120,d,0,0,0])
 k=(1,0,2)
 q=tr(chart(k));q[18]=0
 p=combo(q,basis(1))
 g=2*b+1
 z=combo([-2*a-2,2*a+2,2*b,4*a+4,2*g,2,2,2,2,-2,-2,2*a+2,2*a+3,2*a+1,g],[H[i]for i in [0,1,2,3,4,6,7,8,9,10,11,40,41,42,43]])
 testtorus(P.badd(p,z),[2,-1,1,0,4,0,0,2,0])
 u,v=x[8:10]
 for k,Z,h in [
  ((2,0,2),[u,u+1,u+1,v,1,0,u/2,u/2,u/2+1,v/2,0,0],[0,1,0,2,0,2,0,1,0]),
  ((2,2,0),[2*u+1,2*u+2,2*u+1,2*v,1,0]+[0]*6,[0,2,0,2,0,1,0,0,0]),
  ((2,2,2),[s.Rational(i,30)for i in (-11,19,4,-6,30,0)]+[0]*6,None)]:
  p=combo(chart(k)[:12],basis(0)[:12])
  z=combo(Z,H[34:46])
  r=combo([1,1,1],[p,E,z])
  if h:testtorus(r,h)
  else:
   import verify_sixfold_torus_multiroot as L
   vanish(N.br(r,r))
   r=P.badd(r,tau(),s.Rational(1,15))
   vanish(P.sparse_column(L.div(r)))
   T=s.Matrix([[-1,1,-1],[-1,-1,-1],[0,0,1]])
   for B,X in [(s.Matrix([[0,1,0],[0,0,1],[0,0,0]]),L.y),(s.Matrix([[0,0,1],[1,0,0],[0,0,0]]),L.x)]:
    B=T.inv()*B*T
    f={}
    for i,j in product(range(3),repeat=2):f=P.add(f,P.mul(L.z[i],X[j]),B[i,j])
    vanish(L.cas(r,L.P['01'],f,2))

def reg():
 k=(2,4,4)
 q=chart(k)
 tops=[
   [q[i] if i in [*range(12)]else 0 for i in range(21)],
   [q[i] if i in [*range(12,18)]else 0 for i in range(21)],
   [q[i] if i in [18,19]else 0 for i in range(21)]]
 A=[list(map(lambda y:combo(y,basis(0)),s.Matrix.hstack(*[s.Matrix(z).subs(dict.fromkeys(x,0))]+[s.Matrix(z).diff(v)for v in x]).columnspace()))for z in tops]
 U=[P.add(a,b)for a,b in zip(vf(0,1),vf(1,2))]
 for perm in list(N.orders)[:1]:
  M=tor+[combo(N.sign(perm),roots)]
  data=[]
  for d in range(3):
   M=[P.lie_derivative(U,z)for z in M]
   G=mat(M+A[d]);Y=G[:,:7]
   data+=[(Y.rank(),G.rank())]
  assert data==[(6,6),(4,4),(2,2)]
  assert all(not P.sparse_column(P.lie_derivative(U,z))for L in A for z in L)

def single():
 for n in [0,1]:
  q=[s.S.Zero]*6+list(x[6:12])+[s.S.Zero]*7+list(x[19:])
  B=basis(n)
  rad=[(0,2),(0,2)][n]
  u=q.copy()
  u[6]=1
  u=[int(i==6)for i in range(21)]
  W=combo(true((n,),u),B)
  r=P.lie_derivative(vf(*rad),W)
  print(n,'radical',mat([r,B[19-n]]).rank(),bool(P.sparse_column(r)))
  assert mat([r,B[19-n]]).rank()==1 and P.sparse_column(r)
  assert not N.br(W,W)
  for i in [*range(6,12),19,20]:
   z=combo(true((n,),[int(j==i)for j in range(21)]),B)
   assert not N.br(W,z),(n,i)
if __name__=='__main__':
 from pathlib import Path
 import argparse
 parser=argparse.ArgumentParser()
 parser.add_argument('--certificate',default='certificates/sixfold_311_lower.json')
 parser.add_argument('--write',action='store_true')
 args=parser.parse_args()
 single()
 reg()
 arcs()
 data=dict(new=checknew(),covers=covers(),moves=transform())
 p=Path(args.certificate)
 if args.write:p.write_text(json.dumps(data,indent=2)+'\n')
 assert json.loads(p.read_text())==data
 print('ok')
