"""Toric base and a regular semisimple matrix for axis one on Gr(2,5)."""
from verify_sixfold_axis_one import E2,E3,action,bracket,matrix
from itertools import combinations, combinations_with_replacement, product, permutations
from argparse import ArgumentParser
from pathlib import Path
import json
import subprocess
import sympy as S
from collections import defaultdict
from functools import lru_cache

H=S.symbols('a:f')
U=S.symbols("u v w")
pairs=list(combinations(range(4),2))
def skew(h):
    T=S.zeros(4)
    for (i,j),v in zip(pairs,h):
        T[i,j]=v
        T[j,i]=-v
    return T
h=skew(H)
D=h*S.ones(4,1)

def row_data(i,j):
    k,l=[z for z in range(4) if z not in (i,j)]
    A=9*h[j,k]+4*h[j,l]-4*h[k,l]
    B=4*h[j,k]+9*h[j,l]+4*h[k,l]
    X=h[i,k]-h[i,j]
    Y=h[i,l]-h[i,j]
    return [[X,Y],[X,A],[Y,B],[X-Y,A-B]]

def wt(t):
    return tuple(sum(x==k for x,y in t)-sum(y==k for x,y in t)for k in range(4))

def addw(x,y):
    return tuple(a+b for a,b in zip(x,y))

def e2(*pairs):
    r=S.SparseMatrix(120,1,{})
    for i,j,k,l,c in pairs:
        a,b=(i,j),(k,l)
        r[E2.index(tuple(sorted((a,b)))),0]+=c if a<b else -c
    return r
def zero(h,v):
    return sum((e2((i,i,j,j,h[i,j]-v[i,j]),(i,j,j,i,v[i,j]))for i,j in pairs),S.zeros(120,1))
def root(i,j):
    k,l=[z for z in range(4) if z not in (i,j)]
    r=e2((j,j,j,i,-1))
    return [r+e2((j,t,t,i,1),(t,t,j,i,1)) for t in (k,l)]

def sections():
    v=skew([0,0,0,*U])
    for j in (1,2,3):
        v[0,j]=sum(v[j,:])-2*D[j]
        v[j,0]=-v[0,j]
    assert v*S.ones(4,1)==2*D
    X=zero(h,v).jacobian(H+U)
    B=[X[:,j]for j in range(9)]
    for i,j in permutations(range(4),2):
        B.extend(root(i,j))
    for i,j in pairs:
        k,l=[z for z in range(4) if z not in (i,j)]
        B.extend((e2((k,i,k,j,1)),e2((l,i,l,j,1)),
                  e2((k,i,l,j,1),(l,i,k,j,1))))
    return B

@lru_cache(None)
def pair_bracket(i,j):
    out=defaultdict(int)
    for x,y in (E2[i],E2[i][::-1]):
        for u,v in (E2[j],E2[j][::-1]):
            s=(1 if x<y else -1)*(1 if u<v else -1)
            for z,d in bracket((x,u)).items():
                if z!=y and z!=v and y!=v and d:
                    out[tuple(sorted((z,y,v)))]+=s*d*(-1)**((z>y)+(z>v)+(y>v))
    return dict(out)

def sch(a,b):
    out=defaultdict(int)
    for (i,_),c in a.todok().items():
        for (j,_),d in b.todok().items():
            for z,e in pair_bracket(i,j).items():
                out[z]+=c*d*e
    return out

def jacobi():
    B=sections()
    W=[wt(E2[next(iter(x.todok()))[0]])for x in B]
    assert S.Matrix.hstack(*B).rank()==51
    R=defaultdict(list)
    for i,j in combinations_with_replacement(range(51),2):
        R[addw(W[i],W[j])].append((i,j))
    C=matrix(E3,action)
    answer={}
    for u,t in R.items():
        F=C*matrix(t,lambda p:sch(B[p[0]],B[p[1]]),E3)
        M,piv=F.to_DM().rref()
        V=M.to_Matrix()[:len(piv),:]
        answer[u]=t,V
    return W,answer

DEST=Path(__file__).resolve().parents[1]/"certificates/sixfold_axis_one_regular.json"
X=S.symbols('x0:51')
HR=H[3:]
N=S.solve(list(D-S.Matrix([3,1,-1,-3])),H[:3])


def constraints(W,R):
    t,V=R[W[9]]
    F=S.Matrix.hstack(*V[:,[k for k,(a,b) in enumerate(t)if a>=9]].T.nullspace()).T*V
    target=S.Matrix([[-3,-3,3,0,0,3,9,4,4,9,-4,4]])
    assert F.rows==1 and all(F[0,k]==target[0,k]/9 if k<12 else F[0,k]==0 for k in range(len(t)))
    assert t[:12]==list(product(range(6),[9,10]))
    t,V=R[W[0]]
    T=S.Matrix.hstack(*V[:,[k for k,(a,b) in enumerate(t)if a<9]].T.nullspace()).T
    J=[k for k,(a,b) in enumerate(t) if a>=33 or a in (9,10,15,16)]
    Z=T*V[:,J]
    assert [t[k]for k in J[:4]]==list(product([9,10],[15,16]))
    assert Z.rank()==6 and Z.cols==7 and Z*S.Matrix([1,-2,-2,1,0,0,0])==S.zeros(Z.rows,1)
    out=[]
    for axis in [(0,2),(2,3)]:
        choices=[row_data(*p) for p in [(0,1),(1,0),axis,axis[::-1]]]
        count=defaultdict(int)
        for c in product(*choices):
            A=S.Matrix(sum(c,[])).jacobian(H)
            if A.rank()==6:
                count['zero']+=1
                continue
            b=D.jacobian(H)*S.Matrix.hstack(*A.nullspace())
            i,j=next((i,j) for i,j in pairs if b[i,:]==b[j,:])
            count[f'{i}{j}']+=1
        out.append(dict(count))
    return dict(root=list(map(int,target)),opposite=[1,-2,-2,1,0,0,0],equalities=out)


def space(F):
    m,b=S.linear_eq_to_matrix([S.sympify(f).subs(N)for f in F],HR)
    a,piv=m.row_join(b).rref()
    if 3 not in piv:
        return tuple(a[i,3]-sum(a[i,j]*HR[j]for j in range(3)) for i in range(len(piv)))


def regions():
    L=defaultdict(set)
    for o,(i,j) in enumerate(permutations(range(4),2)):
        for t,F in enumerate(row_data(i,j)):
            z=space(F)
            if z is not None:
                assert len(z)==2
                L[z].add((9+2*o,t))
    J={z:set(c) for z,c in L.items()}
    for u,v in combinations(L,2):
        z=space(u+v)
        if z is not None:
            assert len(z)==3
            J.setdefault(z,set()).update(L[u]|L[v])
    assert len(L)==28 and len(J)==60
    return J


def run(script):
    script += '\nprint("AXIS_VERIFIED");\n'
    a = subprocess.run(['Singular', '-q'], input=script, text=True, capture_output=True, check=True)
    log = a.stdout + a.stderr
    rows = [s for s in a.stdout.strip().splitlines() if not s.startswith('//')]
    assert '?' not in log and 'error' not in log.lower(), log
    assert rows and rows[-1] == 'AXIS_VERIFIED', log
    return rows[:-1]


def ring(W,R,z,c):
    sub=S.solve(z,HR)
    y=list(X)
    y[:9]=[t.subs(N).subs(sub) for t in H]+[S.Integer(2)]*3
    L=defaultdict(set)
    for u,t in c:
        L[u].add(t)
    live=[]
    for i in range(9,33,2):
        if i not in L:
            y[i]=y[i+1]=S.Integer(0)
        else:
            t=L[i]
            if t=={1}: y[i+1]=S.Integer(0)
            if t=={2}: y[i]=S.Integer(0)
            if t=={3}: y[i+1]=-y[i]
            live.extend([r for r in y[i:i+2] if r.is_Symbol])
    eq=[]
    for u,(P,A)in R.items():
        F=S.Matrix([y[i]*y[j]*(1 if i==j else 2)for i,j in P])
        eq.extend([q for q in A*F if q])
    for i,j in combinations(range(9,51),2):
        if y[i] and y[j] and not any(addw(W[i],W[j])):
            eq.append(y[i]*y[j])
    names=sorted(set.union(*(f.free_symbols for f in y)),key=str)
    I=','.join(str(S.expand(q)).replace('**','^').replace(' ','')for q in eq)
    return 'ring r=0,('+','.join(map(str,names))+'),dp;'+'\nideal I='+I+';\nideal K;\n', live


def compute():
    W,R=jacobi()
    result=constraints(W,R)
    tests=[]
    for z,c in regions().items():
        script,live=ring(W,R,z,c)
        for q in live:
            script+=f'K=I,{q}-1;K=std(K);size(K);K[1];\n'
        assert live and run(script)==['1','1']*len(live)
        tests.append(dict(equations=list(map(str,z)),excluded=list(map(str,live))))
    script,live=ring(W,R,(),set())
    script+='K=std(I);\n'
    for i,j in combinations_with_replacement(range(33,51),2):
        script+=f'if(reduce((x{i}*x{j})^2,K)!=0){{print("{i} {j}");}}\n'
    edges={tuple(map(int,s.split())) for s in run(script)}
    assert len(edges)==21
    faces=[()]
    for i in range(33,51):
        faces.extend([s+(i,) for s in faces if (i,i) in edges and all((j,i)in edges for j in s)])
    maxfaces=[s for s in faces if not any(set(s)<set(t)for t in faces)]
    cones=[]
    for s in maxfaces:
        a=next(a for a in product(range(-4,5),repeat=3) if
               all(sum(x*y for x,y in zip(a,W[i]))>0 for i in s))
        cones.append(dict(indices=s,weights=[W[i]for i in s],positive=a))
    return dict(**result,regions=tests,nonroot=cones)


if __name__=="__main__":
    assert __debug__
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    result=json.dumps(compute(),indent=2,sort_keys=True)+"\n"
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text()==result
    print("Verified axis 1 with toric base and regular semisimple matrix.")
