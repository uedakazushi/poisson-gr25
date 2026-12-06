#!/usr/bin/env python3
"""The entire Ga^4-fixed Poisson scheme on the quintic del Pezzo fivefold.

Reconstructs its 5 free + 20 cubic coordinates, 35 Jacobi quadrics, prime
radical model, square-zero canonical module, and a full fixed formal slice.
Primality uses the geometric Hilbert comparison proved in the manuscript.
Full 126-direction tangent checks are separate; no new full component is claimed.
"""
from argparse import ArgumentParser
from collections import deque
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as cwr, product
from math import comb, factorial
from pathlib import Path
import json
import re
import shutil
import subprocess
import tempfile
import sympy as S
import verify_intrinsic_fivefold as V
import verify_mixed_pj_seventh_local as L

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'fivefold_radical_fixed.json'
SP_INDICES=[0,1,3,4]


def encode(row):
    return [[list(k) if isinstance(k,tuple) else k,str(a)] for k,a in sorted(row.items())]


def exponents(degree,n=4):
    result=[]
    for indices in cwr(range(n),degree):
        row=[0]*n
        for i in indices:row[i]+=1
        result.append(tuple(row))
    return result


def action_polynomial(matrix,p):
    result={}
    for (i,j),a in matrix.items():
        if not a:continue
        result=V.P.add(result,V.P.mul(V.P.variable(SP_INDICES.index(i)),
                  V.P.diff(p,SP_INDICES.index(j))),-a)
    return result


def radical_model():
    data=V.R.restriction_data(1);E=data['Euler'];operator=L.Span()
    radical=[V.vector({(2,j):1}) for j in SP_INDICES]
    for i,q in enumerate(E):
        col={}
        for j,v in enumerate(radical):
            for k,a in V.restrict(V.P.lie_derivative(v,q)).items():col[j,k]=a
        operator.add(col,i)
    rows=[L.primitive(row) for row in operator.relations]
    assert len(rows)==25
    hr=V.vector({(i,i):a for i,a in enumerate(V.DIAGONALS[2])})
    free=[];cubic=[];free_rows=[];cubic_rows=[]
    for row in rows:
        q=V.combine(row,E);col=V.restrict(q);key=next(iter(col))
        image=V.restrict(V.P.lie_derivative(hr,q));weight=F(str(image[key]))/F(str(col[key]))
        assert {k:F(str(a)) for k,a in image.items()}=={k:weight*F(str(a)) for k,a in col.items()}
        if weight==10:free.append(q);free_rows.append(row)
        else:
            assert weight==5
            cubic.append(q);cubic_rows.append(row)
    assert (len(free),len(cubic))==(5,20)
    assert all(not V.restrict(V.P.linearized(a,b)) for a in free for b in free+cubic)
    span=L.Span()
    for i,q in enumerate(cubic):span.add(V.restrict(q),i)
    lower=[{(1,0):1,(3,4):-1},{(4,1):1}]
    actions=[]
    for matrix in lower:
        columns=[]
        for q in cubic:
            rem,row=span.solve(V.restrict(V.P.lie_derivative(V.vector(matrix),q)))
            assert not rem
            columns.append(row)
        actions.append(columns)
    rem,row=span.solve(V.restrict(E[122]));assert not rem
    poly={(3,0,0,0,0,0):1};queue=deque([(poly,row)]);pairs=[];polyspan=L.Span()
    while queue:
        p,row=queue.popleft()
        if not polyspan.add(p,len(pairs))[0]:continue
        pairs.append((p,row))
        for matrix,columns in zip(lower,actions):
            out={}
            for i,a in row.items():L.accumulate(out,columns[i],a)
            queue.append((action_polynomial(matrix,p),out))
    assert len(pairs)==20
    monomials=exponents(3);mapped=[];euler_rows=[]
    for exponent in monomials:
        rem,coeff=polyspan.solve({exponent+(0,0):1});assert not rem
        row={}
        for i,a in coeff.items():L.accumulate(row,pairs[i][1],a)
        mapped.append(V.combine(row,cubic));euler={}
        for i,a in row.items():L.accumulate(euler,cubic_rows[i],a)
        euler_rows.append(euler)
    # Check all ten symplectic Lie generators, not just the two lowering maps.
    generators=V.POSITIVE_ROOTS+[{(j,i):a for (i,j),a in m.items()}
                  for m in V.POSITIVE_ROOTS]+[{(i,i):a for i,a in enumerate(d)}
                  for d in V.DIAGONALS[:2]]
    lookup={e+(0,0):i for i,e in enumerate(monomials)}
    for matrix in generators:
        for exponent,q in zip(monomials,mapped):
            p=action_polynomial(matrix,{exponent+(0,0):1})
            image=V.combine({lookup[e]:a for e,a in p.items()},mapped)
            assert not V.restrict(V.P.badd(V.P.lie_derivative(V.vector(matrix),q),image,-1))
    return data,mapped,free,euler_rows,free_rows,monomials


def quadratic_row(q,variables):
    return {tuple(i for i,n in enumerate(mon) for _ in range(n)):F(str(a))
            for mon,a in S.Poly(S.expand(q),*variables).terms() if a}


def cubic_equations(mapped,monomials):
    c=S.symbols('c0:20');z=S.symbols('z0:4')
    f=sum(c[i]*S.prod(v**a for v,a in zip(z,e)) for i,e in enumerate(monomials))
    omega=S.zeros(4);omega[0,2]=omega[1,3]=1;omega[2,0]=omega[3,1]=-1
    h=S.hessian(f,z);hjh=S.expand(h*omega*h)
    actual=L.reduced_rows(V.polynomial_rows(mapped))
    isotropic=L.reduced_rows([quadratic_row(q,c) for i,j in combinations(range(4),2)
                             for q in S.Poly(hjh[i,j],*z).coeffs()])
    moments=S.Poly(S.expand(S.trace(omega*h*omega*h)),*z)
    mon2=exponents(2)
    moment=[quadratic_row(moments.coeff_monomial(e),c) for e in mon2]
    third={(i,j,k):S.diff(f,z[i],z[j],z[k]) for i,j,k in product(range(4),repeat=3)}
    tensor={(i,j,k,l):S.expand(sum(omega[a,b]*third[a,i,j]*third[b,k,l]
               for a,b in product(range(4),repeat=2))) for i,j,k,l in product(range(4),repeat=4)}
    trace={(j,l):S.expand(sum(omega[i,k]*tensor[i,j,k,l] for i,k in product(range(4),repeat=2)))
                for j,l in product(range(4),repeat=2)}
    primitive=[quadratic_row(6*tensor[i,j,k,l]-omega[i,k]*trace[j,l]-omega[i,l]*trace[j,k]
                  -omega[j,k]*trace[i,l]-omega[j,l]*trace[i,k],c)
               for i,j,k,l in product(range(4),repeat=4)]
    span=L.Span()
    for i,q in enumerate(actual):span.add(q,i)
    assert len(span)==L.rank(primitive)==35
    assert all(not span.solve(q)[0] for q in primitive)
    for q in moment:span.add(q,len(span))
    assert len(span)==len(isotropic)==45
    assert all(not span.solve(q)[0] for q in isotropic)
    return actual,isotropic,moment,mon2


def multinomial(e):
    return factorial(sum(e))//S.prod(factorial(a) for a in e)


def veronese_data(mon3,mon2):
    seen={};quadrics=[]
    for i,j in cwr(range(20),2):
        exponent=tuple(a+b for a,b in zip(mon3[i],mon3[j]));co=multinomial(mon3[i])*multinomial(mon3[j])
        if exponent in seen:
            k,l=seen[exponent]
            quadrics.append({(i,j):int(multinomial(mon3[k])*multinomial(mon3[l])),(k,l):-int(co)})
        else:seen[exponent]=i,j
    seen={};relations=[]
    for i,a in enumerate(mon3):
        for j,b in enumerate(mon2):
            exponent=tuple(u+v for u,v in zip(a,b));co=int(multinomial(a)*multinomial(b))
            if exponent in seen:
                k,l=seen[exponent];other=int(multinomial(mon3[k])*multinomial(mon2[l]))
                relations.append((i,j,k,l,other,co))
            else:seen[exponent]=i,j
    assert (len(quadrics),len(relations))==(126,144)
    return quadrics,relations


def singular_checks(actual,isotropic,moment,veronese,relations,executable):
    expression=lambda rows:','.join('+'.join('('+str(a)+')*c('+str(i)+')*c('+str(j)+')'
                              for (i,j),a in sorted(q.items())) for q in rows)
    script='ring r=0,(c(0..19)),dp;\n'
    for name,rows in [('I',actual),('J',isotropic),('M',moment),('K',veronese)]:
        script+='ideal '+name+'='+expression(rows)+';\n'
    script+='ideal G=std(I);ideal H=std(J);\n'
    script+='print("DIM="+string(dim(G)));print("MULT="+string(mult(G)));\n'
    script+='print("J_DIM="+string(dim(H)));print("J_MULT="+string(mult(H)));\n'
    script+='print("IH="+string(hilb(G,2)));print("JH="+string(hilb(H,2)));\n'
    script+='print("N2="+string(size(reduce(M*M,G))));print("ANN="+string(size(reduce(K*M,G))));\n'
    rel=[str(a)+'*c('+str(i)+')*M['+str(j+1)+']-'+str(b)+'*c('+str(k)+')*M['+str(l+1)+']'
         for i,j,k,l,a,b in relations]
    script+='ideal R='+','.join(rel)+';print("MODULE="+string(size(reduce(R,G))));\n'
    # Exact transverse fixed slice at f=z0^3. This is not a slice for all 126 directions.
    script+='poly t=c(4)*c(9)-(c(6)^2)/4;\n'
    script+='ideal E=c(0)-1,c(1),c(2),c(3),c(5),c(7)-2*t/3,c(8),c(11),c(13),c(14),c(16),c(17),c(18);\n'
    script+='matrix A[2][5]=c(4),c(6)/2,c(10),c(12)/3,c(15)/3,c(6)/2,c(9),c(12)/3,c(15)/3,c(19);\n'
    script+='ideal B;int i,j;for(i=1;i<=5;i++){for(j=i+1;j<=5;j++){if(i!=1 || j!=2){B=B,A[1,i]*A[2,j]-A[1,j]*A[2,i];}}}\n'
    script+='B=B,c(4)*t,c(6)*t,c(9)*t;ideal C=I,c(0)-1,c(1),c(2),c(3);C=std(C);B=std(E+B);\n'
    script+='print("SLICE1="+string(size(reduce(B,C))));print("SLICE2="+string(size(reduce(C,B))));\n'
    script+='print("FIVEFOLD_RADICAL_PASS");quit;\n'
    with tempfile.TemporaryDirectory(prefix='fivefold-radical-') as temp:
        path=Path(temp)/'verify.sing';path.write_text(script)
        run=subprocess.run([shutil.which(executable) or executable,'-q',str(path)],
                           capture_output=True,text=True,timeout=60)
    output=run.stdout+'\n'+run.stderr
    assert run.returncode==0,output
    assert not re.search(r'^\s*\?|error occurred|Segmentation fault|halt',output,re.M|re.I),output
    assert 'FIVEFOLD_RADICAL_PASS' in output
    values={k:int(v) for k,v in re.findall(r'^(DIM|MULT|J_DIM|J_MULT|N2|ANN|MODULE|SLICE1|SLICE2)=(\d+)$',output,re.M)}
    assert values=={'DIM':7,'MULT':90,'J_DIM':7,'J_MULT':90,'N2':0,'ANN':0,'MODULE':0,'SLICE1':0,'SLICE2':0},values
    for name,expected in [('IH',[1,13,56,16,-17,35,-13,-1]),('JH',[1,13,46,30])]:
        result=[int(x.strip()) for x in re.search('^'+name+'=(.*)$',output,re.M).group(1).split(',')]
        while result[-1]==0:result.pop()
        assert result==expected
        values[name]=result
    return values


def geometric_hilbert_values():
    result=[]
    for k in range(7):
        weights=[0]*(3*k+1)
        for a in range(k+1):
            for b in range(k-a+1):
                for c in range(k-a-b+1):
                    d=k-a-b-c;weights[b+2*c+3*d]+=1
        value=0
        for j in range(3*k//2+1):
            multiplicity=weights[j]-(weights[j-1] if j else 0);a=3*k-2*j;b=j
            value+=multiplicity*(a+1)*(b+1)*(a+b+2)*(a+2*b+3)//6
        assert value==sum(a*comb(k-i+6,6) for i,a in enumerate([1,13,46,30]) if k>=i)
        result.append(value)
    # The paper proves by RR and Borel--Weil that the function is a polynomial
    # of degree <=6 for every k>=0; these seven values therefore prove all degrees.
    return result


def samples(data,mapped,free):
    E=data['Euler'];lie=[V.vector(m) for m in V.POSITIVE_ROOTS]
    lie+=[V.vector({(j,i):a for (i,j),a in m.items()}) for m in V.POSITIVE_ROOTS]
    lie+=[V.vector({(2,j):1}) for j in SP_INDICES]
    lie+=[V.vector({(i,i):a for i,a in enumerate(d)}) for d in V.DIAGONALS]
    result=[]
    for name,row,expected in [('binary_general',{0:1,10:1},(35,11,4)),('cube',{0:1},(48,9,2))]:
        q=V.P.badd(V.combine(row,mapped),V.combine(dict(enumerate([1,2,3,4,5])),free))
        assert not V.restrict(V.P.linearized(q,q))
        tangent=V.intrinsic_tangent(q,E)
        orbit=L.rank([V.restrict(V.P.lie_derivative(v,q)) for v in lie])
        rank=S.Matrix([[V.P.evaluate(V.P.entry(q,i,j),[1,2,3,4,4,5]) for j in range(6)] for i in range(6)]).rank()
        assert (tangent,orbit,rank)==expected
        point={'type':name,'cubic_coefficients':encode(row),'free_coefficients':[1,2,3,4,5],
               'full_intrinsic_tangent_dimension':tangent,'G_Y_orbit_dimension':orbit,'Poisson_rank':rank}
        if name=='cube':
            for i,j,k,l in combinations(range(6),4):
                p=V.P.add(V.P.mul(V.P.entry(q,i,j),V.P.entry(q,k,l)),V.P.mul(V.P.entry(q,i,k),V.P.entry(q,j,l)),-1)
                p=V.P.add(p,V.P.mul(V.P.entry(q,i,l),V.P.entry(q,j,k)))
                assert not V.R.substitute(p,1)
            rem,euler=data['Euler_restriction'].solve(V.restrict(q));assert not rem
            flattening={}
            for n,a in euler.items():
                indices=data['Euler_choices'][n]
                for k in range(4):
                    key=tuple(i for j,i in enumerate(indices) if j!=k)
                    flattening.setdefault(key,{})[indices[k]]=(-1)**k*a
            assert L.rank(list(flattening.values()))==6
            point['all_Pfaffians_vanish']=True
            point['Euler_four_tensor_support_dimension']=6
            point['outside_Gaussian_component']=True
        result.append(point)
    return result


def compute(singular):
    data,mapped,free,rows,free_rows,mon3=radical_model()
    actual,isotropic,moment,mon2=cubic_equations(mapped,mon3)
    veronese,relations=veronese_data(mon3,mon2)
    checks=singular_checks(actual,isotropic,moment,veronese,relations,singular)
    t=S.Symbol('t');ih=sum(a*t**i for i,a in enumerate(checks['IH']));jh=sum(a*t**i for i,a in enumerate(checks['JH']))
    assert S.expand(ih-jh-t*t*(10+16*t+t*t)*(1-t)**3)==0
    return {'date':'2026-12-06','version':'v0.15','field':'Q',
        'fixed_bivector_dimension':25,'free_dimension':5,'cubic_dimension':20,
        'free_Euler_coordinates':[encode(row) for row in free_rows],
        'cubic_monomial_order':[list(e) for e in mon3],
        'cubic_monomial_Euler_coordinates':[encode(row) for row in rows],
        'all_ten_Sp4_generators_equivariance_checked':True,
        'Jacobi_quadrics':[encode(q) for q in actual],
        'isotropic_quadrics':[encode(q) for q in isotropic],
        'moment_quadrics':[encode(q) for q in moment],
        'Singular_checks':checks,'geometric_Hilbert_values_0_to_6':geometric_hilbert_values(),
        'prime_radical_proof':'Lagrangian incidence, all-degree Schur/Borel-Weil/RR Hilbert comparison in manuscript',
        'reduced_cubic_model_dimension':7,'reduced_cubic_model_degree':90,
        'fixed_scheme_reduced_component_count':1,'fixed_scheme_dimension':12,
        'nilradical_square_zero':True,'nilradical_generator_degree':2,'nilradical_generator_dimension':10,
        'nilradical_Hilbert_series':'t^2*(10+16*t+t^2)/(1-t)^4',
        'nilradical_module_degree_k':'Sym^(3*k-4)(Q^4)^*, k>=2',
        'nilradical_annihilator':'ideal of the cubic Veronese cone',
        'canonical_module_degree_one_relations_checked':144,
        'fixed_cube_formal_slice':'nine 2x2 minors except u0*u2-u1^2; u0*tau,u1*tau,u2*tau; nine formally smooth parameters',
        'full_intrinsic_samples':samples(data,mapped,free),
        'full_intrinsic_component_count_unchanged':True,
        'full_intrinsic_exhaustiveness_proved':False}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    parser.add_argument('--singular',default='Singular')
    args=parser.parse_args();result=compute(args.singular)
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: fivefold Ga4-fixed scheme; prime Lagrangian cubic radical; square-zero canonical module; '
          'fixed formal scroll slice; full tangents 35/48; non-Gaussian rank-two point')
