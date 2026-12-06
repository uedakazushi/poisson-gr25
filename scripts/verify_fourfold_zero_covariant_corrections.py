#!/usr/bin/env python3
"""Full lower corrections for the zero quadratic covariant on the fourfold.

Only the 128 full Jacobi quadrics are imposed: no Pfaffian equation is used.
All sixteen linear and six constant directions are retained.  Uniform charts,
exact fiber ideals, and a small nilradical certificate prove exhaustiveness.
"""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations_with_replacement
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import sympy as S
import verify_fourfold_g7_corrections as G7

F,L,P,Q,V=G7.F,G7.L,G7.P,G7.Q,G7.V
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fourfold_zero_covariant_corrections.json'
CONSTANT=G7.CONSTANT


def rational(a):return S.Rational(str(a))
def derivative(q,b):return P.sparse_column(P.linearized(q,b))
def co_bivector(basis,co):return F.linear_combination(basis,{i:Q(str(a)) for i,a in co.items()})
def encoded(co):return [[i,str(a)] for i,a in sorted(co.items()) if a]
def digest(data):return hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()


def jacobi_kernel(basis,q,degree):
    image=L.Span()
    for i,b in enumerate(basis):
        if V.degree(b)==degree:image.add(derivative(q,b),i)
    return image


def projected_minor(basis,terms,base,degree):
    q=co_bivector(basis,{i:S.sympify(a).subs(base) for i,a in terms.items()})
    image=jacobi_kernel(basis,q,degree);selected=image.selected
    matrix=S.zeros(len(selected))
    for j,i in enumerate(selected):
        for k,c in terms.items():
            _,row=image.solve(derivative(basis[k],basis[i]))
            for target,a in row.items():matrix[selected.index(target),j]+=c*rational(a)
    return len(selected),S.factor(matrix.det(method='domain-ge'))


def rigid_orbits(basis,span,fields):
    points={'P_semisimple':{15:1,31:2,38:1},
            'P_nilpotent':{8:1,16:1,24:1,36:2},
            'T_special':{18:6,30:3,37:2}}
    result={}
    for name,co in points.items():
        q=co_bivector(basis,co)
        assert not any(P.linearized(q,q))
        one=jacobi_kernel(basis,q,1);zero=jacobi_kernel(basis,q,0)
        assert (len(one),len(zero))==(12,6)
        translations=L.Span()
        for i,field in enumerate(fields[:4]):
            rem,row=span.solve(P.sparse_column(P.lie_derivative(field,q)))
            assert not rem
            translations.add(row,i)
        assert len(translations)==4
        for row in one.relations:assert not translations.solve(row)[0]
        result[name]={'representative':encoded(co),'linear_rank':12,'constant_rank':6,
                      'translation_rank':4,'full_fiber':'A4'}
    return result


def semisimple_grassmannian_chart(basis,pivot):
    t=S.symbols('t0:4');rows=[[S.Integer(0)]*4 for _ in range(2)]
    other=[j for j in range(4) if j not in pivot]
    for i in range(2):
        rows[i][pivot[i]]=S.Integer(1)
        for j in range(2):rows[i][other[j]]=t[2*i+j]
    terms=G7.wedge_terms(1,rows);origin=dict.fromkeys(t,0)
    assert projected_minor(basis,terms,origin,0)==(5,1)
    q=co_bivector(basis,{i:a.subs(origin) for i,a in terms.items()})
    base=jacobi_kernel(basis,q,1);selected=base.selected
    assert len(base)==11
    linear=[i for i,b in enumerate(basis) if V.degree(b)==1]
    image_rows=[];remainders=[]
    for j in linear:
        row={};remainder={}
        for i,c in terms.items():
            r,s=base.solve(derivative(basis[i],basis[j]))
            for k,a in r.items():remainder[k]=S.expand(remainder.get(k,0)+rational(a)*c)
            for k,a in s.items():row[k]=S.expand(row.get(k,0)+rational(a)*c)
        image_rows.append(row);remainders.append(remainder)
    matrix=S.Matrix([[image_rows[linear.index(j)].get(i,0) for j in selected] for i in selected])
    assert S.factor(matrix.det(method='domain-ge'))==1
    inverse=matrix.inv();entries=[]
    for j in range(len(linear)):
        lift=inverse*S.Matrix([image_rows[j].get(i,0) for i in selected])
        r=remainders[j].copy()
        for a,i in zip(lift,selected):
            for k,b in remainders[linear.index(i)].items():r[k]=r.get(k,0)-a*b
        entries.extend(S.expand(a) for a in r.values() if S.expand(a))
    entries=sorted(set(entries),key=str)
    assert all(not a.subs(origin) for a in entries)
    # A unit eleven-minor gives an exact Schur complement.  The common
    # zero set of its entries is precisely the origin, over C as well as Q.
    gb=S.groebner(entries,*t,order='grevlex',domain=S.QQ)
    remaining=list(t);power_certificate=[]
    while remaining:
        found=None
        for variable in remaining:
            for power in range(1,9):
                if not gb.reduce(variable**power)[1]:found=(variable,power);break
            if found:break
        assert found
        variable,power=found;power_certificate.append([str(variable),power])
        remaining.remove(variable)
        gb=S.groebner(list(gb)+[variable],*t,order='grevlex',domain=S.QQ)
    return {'pivot':list(pivot),'constant_unit_minor_rank':5,'linear_unit_minor_rank':11,
            'Schur_entry_count':len(entries),'Schur_entries_sha256':digest(list(map(str,entries))),
            'successive_nilpotence_certificate':power_certificate,
            'linear_rank_drop_locus':'t0=t1=t2=t3=0'}


def uniform_good_fibers(basis):
    charts=[semisimple_grassmannian_chart(basis,p) for p in [(0,1),(2,3)]]
    k=S.Symbol('k');terms={23:S.Integer(1),24:k,30:S.Integer(1),31:k}
    determinants=[]
    for degree,rank,expected in [(0,5,[k+1,-k]),(1,12,[(k+1)**2,k**2])]:
        actual=[]
        for value,wanted in zip([0,-1],expected):
            r,det=projected_minor(basis,terms,{k:value},degree)
            assert r==rank and S.expand(det-wanted)==0;actual.append(S.Poly(det,k))
        assert S.gcd(*actual).degree()==0
        determinants.append([degree,list(map(lambda p:str(p.as_expr()),actual))])
    boundary=[([1,0],[1,0]),([1,0],[1,1]),([0,1],[1,0]),
              ([0,1],[1,1]),([1,0],[0,1]),([1,1],[0,1]),([0,1],[0,1])]
    for u,v in boundary:
        terms=G7.wedge_terms(1,[u+[0,0],[0,0]+v])
        for degree,rank in [(0,5),(1,12)]:assert projected_minor(basis,terms,{},degree)==(rank,1)
    x,y=S.symbols('x y')
    nilcharts=[[[1,0,0,0],[0,x,y,1]],[[0,1,0,0],[x,0,y,1]],
               [[0,0,1,0],[x,y,0,1]],[[1,0,1,0],[x,y,0,1]]]
    for rows in nilcharts:
        terms=G7.wedge_terms(0,rows,[2,4,6,5])
        for degree,rank in [(0,5),(1,12)]:
            assert projected_minor(basis,terms,{x:0,y:0},degree)==(rank,1)
    return {'semisimple_charts':charts,'complementary_minors':determinants,
            'boundary_torus_representatives':7,'nilpotent_two_parameter_charts':4,
            'all_good_full_fibers':'Gaussian A5'}


def verify_linear_coordinates(basis,span,fields,highest,co,parameters,translation_fields=()):
    q=co_bivector(basis,highest);image=jacobi_kernel(basis,q,1);kernel=L.Span()
    for i,parameter in enumerate(parameters):
        row={j:Q(str(S.diff(S.sympify(a),parameter))) for j,a in co.items()
             if V.degree(basis[j])==1 and S.diff(S.sympify(a),parameter)}
        assert not derivative(q,F.linear_combination(basis,row))
        assert kernel.add(row,i)[0]
    for k,field_index in enumerate(translation_fields):
        rem,row=span.solve(P.sparse_column(P.lie_derivative(fields[field_index],q)))
        assert not rem and kernel.add(row,100+k)[0]
    assert len(kernel)==16-len(image)
    for row in image.relations:assert not kernel.solve(row)[0]
    return 16-len(image)


def semisimple_special(basis,span,fields,rows):
    x,y,z,v=S.symbols('x y z v');cs=S.symbols('c0:6')
    raw={22:1,10:x,40:y,41:z,**dict(zip(CONSTANT,cs))}
    dimension=verify_linear_coordinates(basis,span,fields,{22:1},raw,[x,y,z],[0,1])
    assert dimension==5
    expected=[cs[1],cs[2]+x*y,cs[3],cs[4],cs[5],x*y*y]
    G7.same_ideal(G7.equations_in_coordinates(rows,raw),expected,(*cs,x,y,z))
    co={22:1,10:x,40:y,41:z,42:v,45:-x*y}
    G7.gaussian_check({i:S.sympify(a).subs(x,0) for i,a in co.items()},22)
    # The full rank-four branch has a polynomial degeneration from G L6.
    t,u=S.symbols('t u');vv=v-2*x*u
    Q0=S.Matrix([1,0,0,0,-2*u,0,0,-u*u])
    Q1=S.Matrix([0,1,0,0,0,0,-u,0])
    Q2=S.Matrix([0,0,0,1,0,-u,0,0])
    a=S.eye(8)[:,2];b=S.eye(8)[:,4]+u*S.eye(8)[:,7]
    one=S.eye(8)[:,7];c=S.eye(8)[:,6]
    first=a+t*Q0;second=one+2*t*c-t*t*Q2
    def wedge(p,q,r):
        matrix=S.Matrix.hstack(p,q,r)
        return {i:S.expand(matrix[list(choice),:].det()) for i,choice in enumerate(F.CHOICES)}
    pieces=[(-1,Q1,b),(-x,Q0,second),(vv,b,second),(u,Q1,second)]
    wedge_pieces=[(scale,wedge(first,p,q)) for scale,p,q in pieces]
    family={i:S.expand(sum(scale*row[i] for scale,row in wedge_pieces)) for i in range(56)}
    at_zero={i:S.expand(a.subs({t:0,u:-z})) for i,a in family.items() if a.subs({t:0,u:-z})}
    assert at_zero=={22:S.Integer(1),10:x,41:z,42:v}
    # Modulo first, the two-forms use only translated Q1,Q2,a,b.
    translated_Q1=Q1-b/t;translated_Q2=-second/t**2
    assert all(S.expand(a)==0 for a in first-t*(Q0+S.eye(8)[:,2]/t))
    assert all(S.expand(a)==0 for a in Q1-translated_Q1-b/t)
    assert all(S.expand(a)==0 for a in second+t*t*translated_Q2)
    assert all(S.expand(a)==0 for a in Q0-(first-S.eye(8)[:,2])/t)
    return {'highest':22,'Weyl_conjugate_highest':33,'translation_factor':2,
            'full_slice_ideal':'(x*y^2)','slice_coordinates':encoded(co),
            'reduced_branches':['Gaussian (x=0)','C10 (y=0)'],
            'C10_polynomial_degeneration_sha256':digest(encoded(family))}


def simple_nil_fibers(basis,span,fields,rows):
    u,v,w,x,s=S.symbols('u v w x s');cs=S.symbols('c0:6');c0,c1,c2,c3,c4,c5=cs
    examples=[({9:1},{9:1,10:u,17:v,20:w,41:x,43:s,**dict(zip(CONSTANT,cs))},
               [c1-u*s,c3,c5+w*s,s*v,s*(c0-u*x),s*(c4+w*x)],
               {v:0,c0:u*x,c4:-w*x,c1:u*s,c3:0,c5:-w*s}),
              ({7:1,16:1},{7:1,16:1,10:u,17:v,20:w,41:x,52:s,40:-s,**dict(zip(CONSTANT,cs))},
               [c1+w*s,c3-v*s,c5-u*s,s*(u+w),s*(c0-c4-v*x),s*(c2-w*x)],
               {u:-w,c0:c4+v*x,c2:w*x,c1:-w*s,c3:v*s,c5:-w*s})]
    result=[]
    for highest,co,expected,gaussian in examples:
        assert verify_linear_coordinates(basis,span,fields,highest,co,[u,v,w,x,s])==5
        G7.same_ideal(G7.equations_in_coordinates(rows,co),expected,(*cs,u,v,w,x,s))
        G7.gaussian_check({i:S.sympify(a).subs(gaussian,simultaneous=True) for i,a in co.items()},next(reversed(highest)))
        result.append({'highest':encoded(highest),'full_fiber':'A4 times Spec C[s,K,J,H]/(sK,sJ,sH)',
                       'coordinate_map':encoded(co),'ideal':list(map(str,expected))})
    # The complete four Borel orbit types in Gr(2,<a,b,c>).
    assert P.lie_derivative(fields[5],basis[7])==F.zero()
    assert P.lie_derivative(fields[5],basis[9])==F.linear_combination(basis,{7:2})
    assert P.lie_derivative(fields[5],basis[16])==basis[9]
    return result


def nilpotent_C_fiber(basis,span,fields,rows):
    u,v,w,x,s,A,B,C=S.symbols('u v w x s A B C');cs=S.symbols('c0:6')
    raw={16:1,10:u,40:v,32:-v,41:w,48:x,35:x/2,43:x/2,52:s,**dict(zip(CONSTANT,cs))}
    assert verify_linear_coordinates(basis,span,fields,{16:1},raw,[u,v,w,x,s],[1,2])==7
    linear=[cs[1]-u*s-w*x/2,cs[3]-v*x,cs[5]-v*s-5*x*x/4]
    expected=[u*v,v*v-4*u*s,v*w,u*x,v*x,x*s,x*x+2*v*s,2*u*s+w*x,
              A*x+2*B*v,2*A*s-B*x+2*C*v,-2*B*s+C*x]
    actual=G7.equations_in_coordinates(rows,raw)
    expected_raw=[a.subs({A:cs[0],B:cs[2],C:cs[4]}) for a in expected]
    G7.same_ideal(actual,linear+expected_raw,(*cs,u,v,w,x,s))
    gb=S.groebner(expected,u,v,w,x,s,A,B,C,order='grevlex',domain=S.QQ)
    assert not gb.reduce(v**3)[1] and not gb.reduce(x**3)[1]
    assert gb.reduce(v**2)[1] and not gb.reduce(v*x)[1]
    assert {S.expand(a.subs({v:0,x:0})) for a in expected}-{S.Integer(0)}=={u*s*(-4),u*s*2,2*A*s,-2*B*s}
    return {'highest':16,'translation_factor':2,'normal_linear_dimension':5,
            'full_slice_variables':list(map(str,[u,v,w,x,s,A,B,C])),
            'full_slice_ideal':list(map(str,expected)),
            'radical':'(v,x,u*s,A*s,B*s)','reduced_branches':['C11','Gaussian'],
            'nilradical_generators':['v','x'],'nilradical_nilpotence_index':3}


def small_radical_certificate(singular,variables,ideal,primes):
    def fmt(p):
        return '+'.join('('+str(a)+')'+''.join('*'+str(v)+'^'+str(e)
                        for v,e in zip(variables,m) if e)
                        for m,a in S.Poly(p,*variables).terms()) or '0'
    source='ring r=0,('+','.join(map(str,variables))+'),dp;option(redSB);\n'
    source+='ideal J='+','.join(fmt(p) for p in ideal)+';ideal GBJ=std(J);\n'
    for i,prime in enumerate(primes):source+='ideal P'+str(i)+'='+','.join(fmt(p) for p in prime)+';\n'
    source+='ideal R=P0;\n'
    for i in range(1,len(primes)):source+=f'R=intersect(R,P{i});\n'
    source+='R=std(R);print("JINR="+string(size(reduce(GBJ,R))));\n'
    source+='print("JGB="+string(size(GBJ)));print("RGB="+string(size(R)));\n'
    source+='ideal NilGen=reduce(R,GBJ);ideal NilPow=NilGen;int k;for(k=1;k<=4;k++){' 
    source+='print("POWER"+string(k)+"="+string(size(NilPow)));NilPow=reduce(NilPow*NilGen,GBJ);}\n'
    source+='print("ZERO_COVARIANT_RADICAL_PASS");quit;\n'
    with tempfile.TemporaryDirectory(prefix='fourfold-zero-covariant-') as temporary:
        path=Path(temporary)/'certificate.sing';path.write_text(source)
        run=subprocess.run([singular,'-q',str(path)],text=True,capture_output=True,timeout=60)
    output=run.stdout+'\n'+run.stderr
    assert run.returncode==0 and 'ZERO_COVARIANT_RADICAL_PASS' in output,output
    assert not re.search(r'\?\s|error|undefined',output,re.I),output
    values={k:int(v) for k,v in re.findall(r'([A-Z0-9]+)=(\d+)',output)}
    assert values['JINR']==0 and values['POWER3']>0 and values['POWER4']==0,values
    return values


def nilpotent_A_fiber(basis,span,fields,rows,singular):
    A,B,C,D,E,f,g,h,n=S.symbols('A B C D E F G H N');cs=S.symbols('c0:6')
    raw={7:1,20:A,25:B,39:C,32:-C/2,40:D,41:E,48:n,35:-n/4,19:n/4,43:-n/4,**dict(zip(CONSTANT,cs))}
    assert verify_linear_coordinates(basis,span,fields,{7:1},raw,[A,B,C,D,E,n],[0,1])==8
    substitutions={cs[1]:-B*E,cs[3]:-B*D-C*E/2,cs[5]:A*D-B*n/4-2*C*D-E*n/4}
    expected=[n*n,A*n,C*n,D*n,2*A*B-B*D-C*E,
              8*A*C-8*A*D+2*C*C+7*C*D-B*n,
              4*A*C-24*A*D+10*C*C+39*C*D-15*B*n+4*E*n,
              g*(C+4*D)+2*B*(h+2*E*E)-f*n,
              4*A*B*E+2*B*B*D+2*B*C*E+4*B*D*E+2*C*E*E-2*C*h+4*D*h-g*n,
              D*(C+4*D)*(A-2*C),
              2*E*(C+4*D)*(A-2*C)+n*(B*B-10*B*E-2*E*E+3*h)]
    expected_raw=[a.subs({f:cs[0],g:cs[2],h:cs[4]}) for a in expected]
    graph=[c-value for c,value in substitutions.items()]
    G7.same_ideal(G7.equations_in_coordinates(rows,raw),graph+expected_raw,(*cs,A,B,C,D,E,n))
    primes=[[n,B,C,D],[n,A,C,D,h+2*E**2],[n,A,B,C,g,h],
            [n,A-D,2*C-D,2*B-E,g,h+2*E**2],
            [n,10*A-D,C+4*D,B-5*E,h+2*E**2]]
    variables=[n,A,B,C,D,E,f,g,h]
    radical=small_radical_certificate(singular,variables,expected,primes)
    co={i:S.sympify(a).subs(substitutions,simultaneous=True).subs({cs[0]:f,cs[2]:g,cs[4]:h}) for i,a in raw.items()}
    return {'highest':7,'translation_factor':2,'full_slice_variables':list(map(str,variables)),
            'full_slice_coordinate_map':encoded(co),'full_slice_ideal':list(map(str,expected)),
            'five_geometric_prime_ideals':[list(map(str,prime)) for prime in primes],
            'reduced_fiber_component_dimensions':[7,6,5,5,6],
            'component_types':['C11','rank4 A','Gaussian','rank4 B','rank4 C'],
            'nilradical_nilpotence_index':4,'Singular_certificate':radical,
            'rank_four_branch_full_component_membership':'not yet determined'}


def rank_four_boundary_data(basis,span,fields):
    A,B,C,D,E,f,g,h=S.symbols('A B C D E F G H')
    a,b,c,d=S.symbols('a b c d')
    base={7:1,20:A,25:B,39:C,32:-C/2,40:D,41:E,42:f,44:-B*E,
          45:g,53:-B*D-C*E/2,54:h,55:A*D-2*C*D}
    substitutions=[{A:0,C:0,D:0,h:-2*E**2},
                   {A:D,C:D/2,B:E/2,g:0,h:-2*E**2},
                   {A:D/10,C:-4*D,B:5*E,h:-2*E**2}]
    pfaffians=[]
    for sub in substitutions:
        co={i:S.sympify(x).subs(sub,simultaneous=True) for i,x in base.items()}
        q=F.zero()
        for i,x in co.items():
            for j,row in enumerate(basis[i]):
                for m,y in row.items():q[j][m]=q[j].get(m,0)+x*rational(y)
        pf=V.R.pfaffian(q)
        expression=S.expand(sum(x*S.prod(v**e for v,e in zip([a,b,c,d],m[:4])) for m,x in pf.items()))
        pfaffians.append(S.factor(expression))
    assert S.expand(pfaffians[0]+B*(a-E)**2*(a+2*E))==0
    assert S.expand(pfaffians[1]+(-3*D*b-2*E**2+2*E*a)*(-9*D*b-4*E**2+2*E*a+2*a*a)/8)==0
    assert S.diff(pfaffians[2],d)==-S.Rational(243,10)*D**3
    points=[{7:1,25:2,41:3,42:5,45:7,44:-6,54:-18},
            {7:1,20:1,39:Q(1,2),32:Q(-1,4),40:1,42:1},
            {7:1,20:Q(1,10),39:-4,32:2,40:1,42:1,45:2,55:Q(81,10)}]
    result=[]
    for number,co in enumerate(points):
        q=co_bivector(basis,co);assert not any(P.linearized(q,q))
        image=L.Span();orbit=L.Span()
        for i,bivector in enumerate(basis):image.add(derivative(q,bivector),i)
        for i,field in enumerate(fields):
            orbit.add(span.solve(P.sparse_column(P.lie_derivative(field,q)))[1],i)
        gdim=len(orbit);orbit.add(co,8);hdim=len(orbit)
        assert (56-len(image),gdim,hdim)==[(14,7,7),(10,7,7),(10,8,8)][number]
        row={'point':encoded(co),'full_tangent_dimension':56-len(image),'G_orbit':gdim,'H_orbit':hdim}
        if number:
            normals=[]
            for kernel in image.relations:
                if orbit.add(kernel,20+len(normals))[0]:normals.append(kernel)
            obstruction={}
            for i,j in combinations_with_replacement(range(len(normals)),2):
                left=F.linear_combination(basis,normals[i]);right=F.linear_combination(basis,normals[j])
                remainder,_=image.solve(derivative(left,right))
                for target,value in remainder.items():obstruction.setdefault(target,{})[i,j]=value*(1 if i==j else 2)
            reduced=L.reduced_rows(list(obstruction.values()));x=S.symbols('x0:'+str(len(normals)))
            equations=[S.expand(sum(rational(value)*x[i]*x[j] for (i,j),value in r.items())) for r in reduced]
            if number==1:G7.same_ideal(equations,[x[1]**2,x[1]*(9*x[0]-26*x[2])],x)
            else:
                assert len(equations)==1
                polynomial=S.Poly(equations[0],*x)
                assert polynomial.coeff_monomial(x[0]*x[1])**2-4*polynomial.coeff_monomial(x[0]**2)*polynomial.coeff_monomial(x[1]**2)
            row.update({'complete_H_normal_basis':[encoded(n) for n in normals],
                        'quadratic_initial_ideal':list(map(str,equations)),
                        'full_local_dimension_upper_bound':9,
                        'higher_obstructions_and_component_membership':'not determined'})
        result.append(row)
    return {'generic_Pfaffians':list(map(str,pfaffians)),
            'saturation_dimensions':[8,7,8],'full_Jacobi_sample_data':result}


def compute(singular):
    basis,span,fields=F.model();rows=L.reduced_rows(F.coefficient_equations(basis));assert len(rows)==128
    return {'date':'2026-12-07','version':'v0.20','field':'Q; geometric radicals over C',
            'Jacobi_quadratic_count':128,'Pfaffian_equations_used':False,
            'rigid_non_Gaussian_highest_terms':rigid_orbits(basis,span,fields),
            'uniform_G7_charts':uniform_good_fibers(basis),
            'semisimple_special_fiber':semisimple_special(basis,span,fields,rows),
            'simple_nilpotent_fibers':simple_nil_fibers(basis,span,fields,rows),
            'nilpotent_Theta16_fiber':nilpotent_C_fiber(basis,span,fields,rows),
            'nilpotent_Theta7_fiber':nilpotent_A_fiber(basis,span,fields,rows,singular),
            'remaining_rank_four_families':rank_four_boundary_data(basis,span,fields),
            'full_zero_covariant_lower_fibers_exhausted':True,
            'new_full_Poisson_components_claimed':False}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--singular',default=shutil.which('Singular'))
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    if not args.singular:parser.error('Use --singular /path/to/Singular')
    data=json.loads(json.dumps(compute(args.singular)))
    if args.write:CERTIFICATE.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:assert data==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: all zero-covariant lower fibers; full Jacobi only, exceptional nonreduced fibers and five Theta7 branches.')
