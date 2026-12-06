#!/usr/bin/env python3
"""Complete pure-quadratic rank-at-most-two scheme on the fourfold.

Four geometrically prime ideals are built from Gaussian and Lie models.
J <= R and R^2 <= J certify the radical without rational minimal-prime
algorithms. The finite Hilbert difference certifies the origin-supported
square-zero nilradical and the explicit embedded primary component.
"""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement as cwr
from pathlib import Path
import json
import re
import shutil
import subprocess
import tempfile
import sympy as S
import verify_fourfold_residual as V

F,L,P=V.F,V.L,V.P
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'fourfold_quadratic_rank_two.json'


def expression(row,x):
    return sum(S.Rational(str(a))*S.prod(x[i] for i in m) for m,a in row.items())


def encode(p,x):
    return [[list(i for i,e in enumerate(m) for _ in range(e)),str(a)]
            for m,a in S.Poly(p,*x).terms() if a]


def symbolic_ideals():
    basis,coordinates,fields=F.model()
    indices=[i for i,b in enumerate(basis) if max(sum(m) for p in b for m in p)==2]
    assert indices==[5,7,8,9,14,15,16,18,22,23,24,29,30,31,33,36,37,38,46,47,49]
    selected=[basis[i] for i in indices]
    equations=L.reduced_rows(F.coefficient_equations(selected)+V.pfaffian_equations(selected))
    assert len(equations)==62
    x=S.symbols('x0:21');J=[expression(row,x) for row in equations]
    quadratic=[0,1,3];linear=[2,4,5,6]
    first=[j for j,i in enumerate(indices) if 7 in F.CHOICES[i]]
    assert first==[0,4,11]
    gaussian3=[x[j] for j in range(21) if j not in first]
    Y=[]
    for q in quadratic:
        row=[]
        for a,b in combinations(linear,2):
            order=[q,a,b];sign=(-1)**sum(u>v for k,u in enumerate(order) for v in order[k+1:])
            i=F.CHOICES.index(tuple(sorted(order)));row.append(sign*x[indices.index(i)])
        Y.append(row)
    gaussian7=[x[j] for j in first]
    for i,j in combinations(range(3),2):
        for a,b in combinations(range(6),2):gaussian7.append(Y[i][a]*Y[j][b]-Y[i][b]*Y[j][a])
    for i,j in cwr(range(3),2):
        p=Y[i][0]*Y[j][5]-Y[i][1]*Y[j][4]+Y[i][2]*Y[j][3]
        if i!=j:p+=Y[j][0]*Y[i][5]-Y[j][1]*Y[i][4]+Y[j][2]*Y[i][3]
        gaussian7.append(p)
    def wedge(i,j,scale=1):
        rem,row=coordinates.solve(P.sparse_column(P.wedge(fields[i],fields[j])))
        assert not rem and set(row)<=set(indices)
        return S.Matrix([scale*S.Rational(str(row.get(k,0))) for k in indices])
    lie3matrix=S.Matrix.hstack(*[wedge(i,7) for i in [4,5,6]])
    lie3=[sum(a*b for a,b in zip(row,x)) for row in lie3matrix.T.nullspace()]
    # (u0,u1,u2;v0,v1,v2)=(lambda*p^2,lambda*p*q,lambda*q^2;
    #                         mu*p^2,mu*p*q,mu*q^2).
    lie6=S.Matrix.hstack(wedge(4,6),wedge(4,5,-2),wedge(5,6),
                         wedge(4,7),wedge(6,7),wedge(5,7,-1))
    assert lie6.rank()==6
    independent=list(lie6.T.rref()[1])
    u=lie6[independent,:].inv()*S.Matrix([x[i] for i in independent])
    triangular=[sum(a*b for a,b in zip(row,x)) for row in lie6.T.nullspace()]
    hankel=S.Matrix([[u[0],u[1],u[3],u[4]],[u[1],u[2],u[4],u[5]]])
    triangular += [S.expand(hankel[0,i]*hankel[1,j]-hankel[0,j]*hankel[1,i])
                   for i,j in combinations(range(4),2)]
    return x,J,[gaussian3,gaussian7,lie3,triangular],{
        'pure_quadratic_Euler_indices':indices,'Jacobi_and_Pfaffian_quadratic_count':62,
        'Gaussian_A3_indices':first,'Gaussian_Segre_matrix':[[str(a) for a in row] for row in Y],
        'Lie_scroll_embedding':[[str(a) for a in row] for row in lie6.tolist()],
        'Lie_scroll_coordinate_pivots':independent,
        'geometric_prime_generators':[[encode(p,x) for p in ideal]
                                      for ideal in [gaussian3,gaussian7,lie3,triangular]]}


def singular_check(singular,x,J,primes):
    fmt=lambda p:'+'.join('('+str(a)+')'+''.join('*'+str(x[i]) for i,e in enumerate(m) for _ in range(e))
                          for m,a in S.Poly(p,*x).terms() if a)
    source='ring r=0,('+','.join(map(str,x))+'),dp;option(redSB);\n'
    source+='ideal J='+','.join(fmt(p) for p in J)+';ideal B=std(J);\n'
    for i,ideal in enumerate(primes):
        source+=f'ideal P{i}='+','.join(fmt(p) for p in ideal)+f';ideal B{i}=std(P{i});\n'
        source+=f'print("P{i}="+string(dim(B{i}))+";"+string(mult(B{i}))+";"+string(hilb(B{i},2)));\n'
    source+='ideal R=intersect(P0,P1);R=intersect(R,P2);R=intersect(R,P3);ideal G=std(R);\n'
    source+='print("CONTAIN="+string(size(reduce(B,G))));\n'
    source+='ideal Q2;int i;int j=0;for(i=1;i<=size(G);i++){if(deg(G[i])==2){j++;Q2[j]=G[i];}}\n'
    source+='print("QUADRICS="+string(j)+";"+string(size(reduce(G,std(Q2)))));\n'
    source+='print("SQUARE="+string(size(reduce(Q2*Q2,B))));\n'
    source+='print("WIT="+string(reduce(x0*x20,B))+";"+string(reduce(x0*x20,G)));\n'
    source+='print("HJ="+string(hilb(B,2)));print("HR="+string(hilb(G,2)));\n'
    for i in range(4):
        for j in range(4):
            if i!=j:source+=f'print("NC{i}{j}="+string(size(reduce(P{j},B{i}))));\n'
    source+='print("COMPLETE");quit;\n'
    with tempfile.TemporaryDirectory() as directory:
        path=Path(directory)/'check.sing';path.write_text(source)
        result=subprocess.run([singular,'-q',str(path)],capture_output=True,text=True,check=True)
    assert 'COMPLETE' in result.stdout and not result.stderr,result.stdout+result.stderr
    assert not re.search(r'\?\s|error|undefined',result.stdout,re.I),result.stdout
    lines={}
    for line in result.stdout.splitlines():
        if '=' in line:
            key,value=line.strip().replace(' ','').split('=',1);lines[key]=value
    assert [lines[f'P{i}'] for i in range(4)]==[
        '3;1;1,0','7;30;1,11,15,3,0','3;1;1,0','3;4;1,3,0'],lines
    assert lines['CONTAIN']=='0' and lines['SQUARE']=='0'
    assert lines['QUADRICS']=='89;0' and lines['WIT']=='x0*x20;0'
    assert all(int(lines[f'NC{i}{j}'])>0 for i in range(4) for j in range(4) if i!=j)
    t=S.Symbol('t')
    hJ=[int(a) for a in lines['HJ'].split(',')];hR=[int(a) for a in lines['HR'].split(',')]
    difference=S.expand(sum(a*t**i for i,a in enumerate(hJ))-sum(a*t**i for i,a in enumerate(hR)))
    assert S.expand(difference-(27*t**2+71*t**3+t**4)*(1-t)**7)==0
    return {'component_dimensions':[3,7,3,3],'component_degrees':[1,30,1,4],
            'radical_generated_by_quadrics':89,'J_contained_in_radical':True,
            'radical_squared_contained_in_J':True,'nonzero_nilpotent':'x0*x20',
            'nilradical_Hilbert_function_degrees_0_to_4':[0,0,27,71,1],
            'nilradical_length':99,'nilradical_support':'origin',
            'nilradical_minimal_generators_degree_two':27,
            'primary_decomposition':'P0 intersect P1 intersect P2 intersect P3 intersect (J+m^5)',
            'Jacobi_quotient_Hilbert_numerator_denominator_7':hJ,
            'radical_quotient_Hilbert_numerator_denominator_7':hR,
            'all_four_geometric_primes_incomparable':True}


def compute(singular):
    x,J,primes,data=symbolic_ideals()
    return {'version':'v0.17','date':'2026-12-06','field':'Q, with geometric primes over C',
            **data,**singular_check(singular,x,J,primes)}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    parser.add_argument('--singular',default=shutil.which('Singular'));args=parser.parse_args()
    if not args.singular:parser.error('Use --singular /path/to/Singular')
    result=compute(args.singular)
    if args.write:CERTIFICATE.write_text(json.dumps(result,separators=(',',':'))+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: four geometric pure-quadratic primes; origin-supported square-zero nilradical of length 99.')
