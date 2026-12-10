#!/usr/bin/env python3
"""The full S=ker(b*rho) fixed scheme and two further global components.

2026-12-10 / v0.56. Rebuild all 39 intrinsic fixed Jacobi quadrics; certify
seventeen explicit geometrically prime ideals by intersections, saturation,
and square membership. No primary-decomposition output is trusted. The
exact chart (c+2*i)*(2*c+i)*D^2 and a full126 equivariant splitting prove the
entire generic doubled ring for S4. S5 has a full126 smooth witness. Both
actual four-parameter families have orbit-plus-family rank15 and rank10
constant evaluations. Singular is used only for finite ideal operations.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import os
import re
import shutil
import subprocess
import tempfile
import flint
import sympy as S
import verify_fivefold_qstar_boundary_p1 as T

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_s_fixed_decomposition.json'
B=T.B
P,V,L,F,A=B.P,B.V,B.L,B.F,B.A
FIXED=[19,34,43,45,52,54,62,64,73,75,77,82,93,95,97,102]
X=S.symbols('a:p')
a,b,c,d,e,f,g,h,i,j,k,l,m,n,o,p=X
PRIME_DATA=[['j*o - 3*k*m - k*n - 9*m**2 - 3*m*n', 'p', 'l - m', 'i', 'h', 'g', 'f', 'e - m', 'd + m', 'c', 'b', 'a'],
 ['l*o + l*p - m*o + 2*m*p + n*p',
  'g*p + h*l - h*m',
  'g*o - 2*g*p - 3*h*l - h*n',
  'k + l + 2*m',
  'j',
  'i',
  'f - o - p',
  'e + 2*m + n',
  'd + m',
  'c',
  'b + o/2',
  'a - l/2 - m - n/2'],
 ['k*p - l*o + m*o - n*p',
  '2*h*l - 2*h*m - l*p - 2*m*p - n*p',
  '2*h*k - 2*h*n - k*p - 3*m*o - n*o + n*p',
  'j',
  'i',
  'g + l/2 + m + n/2',
  'f + 2*h - p',
  'e + 2*m + n',
  'd + m',
  'c',
  'b - h',
  'a - l/2 - m - n/2'],
 ['l*o + l*p - m*o + 2*m*p + n*p',
  'g*p + h*l - h*m',
  'g*o - 2*g*p - 3*h*l - h*n',
  'k + l + 2*m',
  'j',
  'i',
  'f + 2*h - p',
  'e - 2*g - l',
  'd + m',
  'c',
  'b - h',
  'a + g'],
 ['l*o + l*p - m*o + 2*m*p + n*p',
  'a*p - b*l + b*m',
  'a*o - 2*a*p + 3*b*l + b*n',
  'k + l + 2*m',
  'j',
  'i',
  'h + o/2',
  'g + l/2 + m + n/2',
  'f - o - p',
  'e + 2*m + n',
  'd + m',
  'c'],
 ['k*p - l*o + m*o - n*p',
  'f*l - f*m + 3*m*p + n*p',
  'f*k - f*n + 3*m*o + n*o',
  'j',
  'i',
  'h + o/2',
  'g - k/2 + n/2',
  'e + 2*m + n',
  'd + m',
  'c',
  'b + o/2',
  'a + k/2 - n/2'],
 ['k*p - l*o + m*o - n*p',
  '2*f*l - 2*f*m - 3*l*o - 3*l*p + 3*m*o - n*p',
  '2*f*k - 2*f*n - 3*k*o - 3*k*p - 3*m*o + 2*n*o + 3*n*p',
  'j',
  'i',
  'h + o/2',
  'g - k/2 + n/2',
  'e - k - l + n',
  'd - k/2 - l/2',
  'c',
  'b + o/2',
  'a + k/2 - n/2'],
 ['l*o + l*p - m*o + 2*m*p + n*p',
  'd*p - f*l + f*m - 2*m*p - n*p',
  'd*o - 2*d*p + 3*f*l + f*n - 2*m*o + 4*m*p - n*o + 2*n*p',
  'k + l + 2*m',
  'j',
  'i',
  'h + o/2',
  'g + l/2 + m + n/2',
  'e + 2*m + n',
  'c',
  'b + o/2',
  'a - l/2 - m - n/2'],
 ['l*o + l*p - m*o + 2*m*p + n*p',
  'e*p - f*l + f*m - m*p',
  'e*o - 2*e*p + 3*f*l + f*n - m*o + 2*m*p',
  'k + l + 2*m',
  'j',
  'i',
  'h + o/2',
  'g + l/2 + m + n/2',
  'd + m',
  'c',
  'b + o/2',
  'a - l/2 - m - n/2'],
 ['9*c*f - 9*d*e - 3*d*n + 3*e*n + n**2',
  'p',
  'o',
  'm + n/3',
  'l + n/3',
  'k - n',
  'j',
  'i',
  'h',
  'g',
  'b',
  'a'],
 ['9*i*p - 9*l*m - 3*l*n - 3*m*n - n**2',
  'o',
  'k - n',
  'j',
  'h',
  'g',
  'f',
  'e + n/3',
  'd - n/3',
  'c',
  'b',
  'a'],
 ['3*l + 3*m + 2*n',
  '9*i*p + 9*m**2 + 6*m*n + n**2',
  '3*e*p + 3*f*m + f*n + n*p',
  '9*e*m + 3*e*n - 9*f*i + 3*m*n + n**2',
  '3*d - 3*e - 2*n',
  'c*p + f*i',
  '3*c*m + c*n - 3*e*i - i*n',
  '9*c*f - 9*e**2 - 6*e*n - n**2',
  'o',
  'k - n',
  'j',
  'h',
  'g',
  'b',
  'a'],
 ['i*p - 2*l**2 - 5*l*m - 3*l*n - 2*m**2 - 3*m*n - n**2',
  'o',
  'k - n',
  'j',
  'h',
  'g',
  'f - 2*p',
  'e + 2*m + n',
  'd - 2*l - n',
  'c + 2*i',
  'b',
  'a'],
 ['i*p - 2*l**2 - 5*l*m - 3*l*n - 2*m**2 - 3*m*n - n**2',
  'o',
  'k - n',
  'j',
  'h',
  'g',
  'f - p/2',
  'e + m/2 + n/2',
  'd - l/2 - n/2',
  'c + i/2',
  'b',
  'a'],
 ['l*o + 3*l*p - m*o + 3*m*p + 2*n*p',
  '4*j*p - 3*l**2 - 2*l*n + 3*m**2 + 2*m*n',
  '2*j*o + 6*j*p + 9*l*m + 3*l*n + 9*m**2 + 9*m*n + 2*n**2',
  '9*i*p + j*o + 6*j*p + 9*m**2 + 6*m*n + n**2',
  'i*o - j*p',
  '3*i*l + 3*i*m + 2*i*n + j*l - j*m',
  'k + 3*l + 3*m + n',
  'h',
  'g',
  'f - p',
  'e - l',
  'd + m',
  'c + i',
  'b',
  'a'],
 ['o - p',
  '2*l + m + n',
  'i - j',
  'k + 3*l + 3*m + n',
  'h',
  'g',
  'f - p',
  'e - l',
  'd + m',
  'c + i',
  'b',
  'a'],
 ['o + p',
  'l + 2*m + n',
  'i + j',
  'k + 3*l + 3*m + n',
  'h',
  'g',
  'f - p',
  'e - l',
  'd + m',
  'c + i',
  'b',
  'a']]

def sym(text):
    return S.sympify(text,locals=dict(zip(map(str,X),X)))


def all_fixed_equations(E):
    # The section-character formula is checked against all126 actual actions.
    vector_weights=[(1,0,0),(0,1,0),(0,0,1),(-1,0,0),(0,-1,0)]
    section_pairs=[(0,1),(0,2),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
    section_weights=[tuple(vector_weights[u][r]+vector_weights[v][r] for r in range(3))
                     for u,v in section_pairs]
    characters=[tuple(sum(section_weights[q][r] for q in inds)-(2 if r==2 else 0)
                      for r in range(3)) for inds in combinations(range(9),4)]
    weights=[(u,w-v) for u,v,w in characters]
    diagonal=S.diag(2,S.Rational(1,3),3,S.Rational(1,2),3)
    for number,weight in enumerate(weights):
        A.equal(A.pullback(diagonal,{number:S.Integer(1)},S.Integer(3)),
                {number:S.Integer(2)**weight[0]*S.Integer(3)**weight[1]})
    assert [number for number,w in enumerate(weights) if w==(0,0)]==FIXED
    ctx=flint.fmpq_mpoly_ctx.get(tuple(map(str,X)))
    tensor=V.combine(dict(zip(FIXED,ctx.gens())),E)
    raw=P.sparse_column(P.linearized(tensor,tensor))
    basis=L.reduced_rows([dict(q.to_dict()) for q in raw.values() if q])
    equations=[S.expand(sum(S.Rational(str(co))*S.prod(x**z for x,z in zip(X,mon))
                           for mon,co in row.items())) for row in basis]
    assert len(equations)==39 and all(S.Poly(q,*X).total_degree()==2 for q in equations)
    return equations,weights,{'all126_S_weights':list(map(list,weights)),
        'weights_checked_against_actual_diagonal_action':True,
        'fixed_indices':FIXED,'fixed_coordinate_names':list(map(str,X)),
        'whole_fixed_quadrics':list(map(str,equations)),
        'whole_fixed_quadrics_count':39,'nonzero_Jacobi_coefficients':len(raw)}


def prime_proofs(primes):
    reports=[];graphs=[]
    for number,ideal in enumerate(primes,1):
        linear=[q for q in ideal if S.Poly(q,*X).total_degree()==1]
        solution=list(S.linsolve(linear,X))[0]
        substitution=dict(zip(X,solution))
        free=[x for x in X if substitution[x]==x]
        quadrics=list(dict.fromkeys(S.factor(q.subs(substitution,simultaneous=True))
              for q in ideal if S.Poly(q,*X).total_degree()>1))
        record={'number':number,'generators':list(map(str,ideal)),
                'linear_elimination':list(map(str,solution)),
                'remaining_variables':list(map(str,free)),
                'remaining_quadrics':list(map(str,quadrics)),
                'dimension':5 if 2<=number<=9 else 4}
        if len(quadrics)<=1:
            rank=0 if not quadrics else S.hessian(quadrics[0],free).rank()
            assert (len(free),rank)==((5,4) if quadrics else (4,0))
            record.update({'geometric_primality':'rank4 irreducible quadric' if quadrics else 'linear affine4',
                           'quadratic_matrix_rank':rank})
            reports.append(record);continue
        if number==12:
            dep=(f,m,p)
            expr=((3*e+n)**2/(9*c),(3*e*i+i*n-c*n)/(3*c),-i*(3*e+n)**2/(9*c**2))
            denominator=c
        elif number==15:
            dep=(l,p,o)
            lv=(-3*i*m+j*m-2*i*n)/(3*i+j)
            pv=S.cancel((3*lv**2-3*m**2+2*lv*n-2*m*n)/(4*j))
            expr=(lv,pv,S.cancel(j*pv/i))
            denominator=i*j*(3*i+j)
        else:
            for dep in combinations(free,2):
                try:mat,rhs=S.linear_eq_to_matrix(quadrics,dep)
                except Exception:continue
                answers=S.linsolve((mat,rhs),dep)
                if not answers:continue
                expr=list(answers)[0]
                if any(q.has(*dep) for q in expr):continue
                if all(S.cancel(q.subs(dict(zip(dep,expr)),simultaneous=True))==0 for q in quadrics):break
            else:raise AssertionError(('no rational graph',number))
            denominator=S.factor(S.lcm([S.denom(S.cancel(q)) for q in expr]))
        dep_sub=dict(zip(dep,expr))
        assert all(S.cancel(q.subs(dep_sub,simultaneous=True))==0 for q in quadrics)
        full_graph=[S.cancel(q.subs(dep_sub,simultaneous=True)) for q in solution]
        parameters=[z for z in free if z not in dep]
        assert len(parameters)==record['dimension']
        assert not denominator.has(*dep)
        graph_equations=[S.fraction(S.cancel(z-q))[0] for z,q in zip(X,full_graph) if z!=q]
        assert all(S.cancel(q.subs(dict(zip(X,full_graph)),simultaneous=True))==0 for q in ideal)
        record.update({'geometric_primality':'saturated rational graph',
                       'graph_parameters':list(map(str,parameters)),
                       'full_rational_graph':list(map(str,full_graph)),
                       'localizing_polynomial':str(denominator),
                       'graph_numerator_ideal':list(map(str,graph_equations))})
        reports.append(record);graphs.append((number,denominator,graph_equations))
    return reports,graphs


def exact_open_chart(equations):
    localizer=c*i*(c-i)*(c+i)
    solution={a:0,b:0,g:0,h:0,o:0,j:0,
              l:m-i*(d+e)/c,k:3*(c*m-i*e)/(i-c),n:3*(c*m-i*e)/(i-c),
              p:-i*(d+m)*(c*e-c*m+d*i+e*i)/(c*(c+i)**2)}
    solution[f]=-c*solution[p]/i
    D=c*d-c*e+2*c*m-d*i-e*i
    residual=(c+2*i)*(2*c+i)*D**2
    values=[S.factor(q.subs(solution,simultaneous=True)) for q in equations]
    multipliers=[S.cancel(q/residual) for q in values]
    assert any(values)
    # Every numerator is a rational constant times i, so the remaining ideal
    # is exactly the displayed principal ideal on this open chart.
    assert all(not q or S.cancel(q*c*(c-i)**2*(c+i)**2/i).is_Rational for q in multipliers)
    J=[S.fraction(S.cancel(z-v))[0] for z,v in solution.items()]+[residual]
    return localizer,J,{'open_localizing_polynomial':str(localizer),
        'elimination_solution':{str(z):str(v) for z,v in solution.items()},
        'D':str(D),'exact_residual_generator':str(S.expand(residual)),
        'all39_residual_multipliers':list(map(str,multipliers)),
        'localized_full_ideal_equals_elimination_graph_plus_residual':True,
        'S4_reduced_equation':'D=0',
        'S3_reduced_equations':['c+2*i=0','2*c+i=0']}


def singular_check(executable,equations,primes,graphs,chart):
    def poly(q):return str(q).replace('**','^')
    def ideal(name,qs):return 'ideal '+name+'='+','.join(poly(q) for q in qs)+';\n'
    script='LIB "elim.lib";\nring r=0,(a,b,c,d,e,f,g,h,i,j,k,l,m,n,o,p),dp;\n'
    script+='proc demand(int ok,string msg){if(!ok){print("FAIL:"+msg);quit;}}\n'
    script+=ideal('I',equations)+'ideal GI=std(I);\nlist PP;\n'
    for number,prime in enumerate(primes,1):
        script+=ideal('P'+str(number),prime)
        script+='PP['+str(number)+']=std(P'+str(number)+');\n'
    script+='int u;int v; ideal J=PP[1];\n'
    script+='for(u=1;u<=17;u++){demand(size(reduce(I,PP[u]))==0,"I contained in prime "+string(u));'
    script+='for(v=1;v<=17;v++){if(u!=v){demand(size(reduce(PP[u],PP[v]))!=0,"incomparability");}}}\n'
    script+='for(u=2;u<=17;u++){J=intersect(J,PP[u]);} J=std(J);\n'
    script+='print("RADICAL_BEGIN");for(u=1;u<=size(J);u++){demand(reduce(J[u]^2,GI)==0,"square membership");print(string(J[u]));}print("RADICAL_END");\n'
    for number,denominator,graph in graphs:
        tag=str(number)
        script+=ideal('DG'+tag,[denominator])+ideal('GRAPH'+tag,graph)
        script+='list SAT'+tag+'=sat(PP['+tag+'],DG'+tag+');\n'
        script+='demand(size(reduce(SAT'+tag+'[1],PP['+tag+']))==0,"prime saturation '+tag+'");\n'
        script+='list SGS'+tag+'=sat(GRAPH'+tag+',DG'+tag+');\n'
        script+='ideal GSG'+tag+'=std(SGS'+tag+'[1]);\n'
        script+='demand(size(reduce(PP['+tag+'],GSG'+tag+'))==0,"graph contains prime '+tag+'");\n'
        script+='demand(size(reduce(GSG'+tag+',PP['+tag+']))==0,"prime contains graph '+tag+'");\n'
    localizer,Jchart,_=chart
    script+=ideal('OPEN',[localizer])+ideal('CHART',Jchart)
    script+='list SI=sat(I,OPEN);list SC=sat(CHART,OPEN);ideal GSI=std(SI[1]);ideal GSC=std(SC[1]);\n'
    script+='demand(size(reduce(GSI,GSC))==0 && size(reduce(GSC,GSI))==0,"full open chart equality");\n'
    script+='print("S_FIXED_ALL_IDEAL_CHECKS_PASS");quit;\n'
    with tempfile.TemporaryDirectory(prefix='poisson_s_fixed_') as td:
        source=Path(td)/'verify.sing';source.write_text(script)
        result=subprocess.run([executable,'-q',str(source)],text=True,capture_output=True,timeout=90)
    output=result.stdout+'\n'+result.stderr
    assert result.returncode==0 and 'S_FIXED_ALL_IDEAL_CHECKS_PASS' in output,output
    assert not any(marker in output for marker in ['FAIL:','? error','// ** redefining','halt 1']),output
    assert not any(line.lstrip().startswith('?') for line in output.splitlines()),output
    raw=output.split('RADICAL_BEGIN\n')[1].split('RADICAL_END')[0].strip().splitlines()
    def parse_singular(q):
        q=re.sub(r'([a-p])(\d+)',r'\1**\2',q)
        q=re.sub(r'(?<=[a-p0-9])(?=[a-p])','*',q)
        return str(S.expand(sym(q)))
    radical=list(map(parse_singular,raw))
    assert len(radical)==86
    return {'explicit_geometrically_prime_ideals':17,
            'prime_dimensions':[4]+[5]*8+[4]*8,
            'all39_generators_in_all17_primes':True,
            'seventeen_primes_pairwise_incomparable':True,
            'intersection_groebner_generators':radical,
            'every_intersection_generator_square_in_full_fixed_ideal':True,
            'ten_rational_graph_saturations_equal_stated_primes':True,
            'exact_localized_full_ideal_equality':True,
            'primary_decomposition_black_box_used':False,
            'singular_program_sha256':sha256(script.encode()).hexdigest()}


def family4(c,i,d,e):
    return {43:c,45:d,52:e,54:(d+e)**2/(4*c),73:i,
        77:3*(d-e)/2,82:-(c*d-c*e+d*i+e*i)/(2*c),
        93:-(c*d-c*e-d*i-e*i)/(2*c),95:3*(d-e)/2,
        102:-i*(d+e)**2/(4*c**2)}


def family5(c,d,e,n):
    return {43:c,45:d,52:e,54:(d*e+(d-e)*n/3-n**2/9)/c,
            77:n,82:-n/3,93:-n/3,95:n}


def witness(E,lie,weights,tag,row,variables,values):
    substitution=dict(zip(variables,values))
    point=B.ratrow({idx:S.sympify(co).subs(substitution) for idx,co in row.items()})
    tensor,derivative,coordinates,_,normals,report=B.linear_data(point,E,lie)
    assert report['T_G_H_dimensions']==([16,13,14] if tag=='S4' else [15,13,14])
    assert report['G_Lie_kernel']==[[[12,'1']],[[13,'5'],[14,'1']]]
    assert all(all(weights[idx]==(0,0) for idx in normal) for normal in normals)
    directions=[V.combine(B.ratrow({idx:S.diff(S.sympify(co),z).subs(substitution)
                     for idx,co in row.items()}),E) for z in variables]
    orbit_tensors=[P.lie_derivative(field,tensor) for field in lie]
    _,combined=B.O.compact_rank([P.sparse_column(q) for q in orbit_tensors+[tensor]+directions])
    assert combined['rank']==15
    result={'tag':tag,'parameters':list(map(str,values)),'Euler':B.O.G.encode(point),
            'full_linear_data':report,'H_plus_actual_four_parameter_family':combined,
            'all_full_normal_vectors_S_fixed':True}
    if tag=='S4':
        orbit_rows=[]
        for q in orbit_tensors:
            remainder,coords=coordinates.solve(P.sparse_column(q));assert not remainder
            orbit_rows.append(coords)
        nz_orbit=[r for r,q in enumerate(orbit_rows) if q and any(weights[idx]!=(0,0) for idx in q)]
        nz_image=[idx for idx in derivative.selected if weights[idx]!=(0,0)]
        assert len(nz_orbit)==11 and len(nz_image)==99
        full=[orbit_rows[r] for r in nz_orbit]+[{idx:F(1)} for idx in FIXED+nz_image]
        _,split=B.O.compact_rank(full);assert split['rank']==126
        cols=[P.sparse_column(P.linearized(tensor,ee)) for ee in E]
        fixed_rank=L.rank([cols[idx] for idx in FIXED]);assert fixed_rank==11
        for weight in sorted(set(weights)-{(0,0)}):
            indices=[idx for idx,w in enumerate(weights) if w==weight]
            image_rank=L.rank([cols[idx] for idx in indices])
            orbit_rank=L.rank([{idx:co for idx,co in q.items() if idx in indices} for q in orbit_rows])
            assert len(indices)-image_rank==orbit_rank
        result['full_equivariant_splitting']={'dimension_split':[11,16,99],
            'nonzero_weight_orbit_indices':nz_orbit,'nonzero_weight_image_Euler_indices':nz_image,
            'rank_certificate':split,'fixed_Jacobi_rank':fixed_rank,
            'all_nonzero_weight_tangents_are_orbit_directions':True,
            'entire_completion':'C[[s1,...,s15,z]]/(z^2)',
            'proof':'actual group action and equivariant implicit function theorem; exact full fixed ideal'}
    else:result['entire_completion']='C[[s1,...,s15]]'
    return point,result


def constants(E,lie,tag,point):
    chart=S.symbols('z0:5')
    polynomial=lambda q:sum(S.Rational(str(co))*S.prod(z**v for z,v in zip(chart,mon[:5]))
                            for mon,co in q.items())
    indices=T.CAP.C.K.LINEAR_LIE_INDICES
    linear=[S.Matrix([polynomial(q) for q in lie[idx][:5]]).jacobian(chart) for idx in indices]
    assert all(not any(co.free_symbols for co in mat) for mat in linear)
    matrix=T.GEO.chart_matrix(V.combine(point,E),chart)
    evaluation_point=(2,3,5,7,11);sub=dict(zip(chart,evaluation_point));value=matrix.subs(sub)
    pairs=list(combinations(range(5),2));upper=lambda mat:S.Matrix([mat[u,v] for u,v in pairs])
    differential=S.Matrix.hstack(*[upper(mat*value+value*mat.T) for mat in linear],
                                  upper(matrix).jacobian(chart).subs(sub))
    columns=list(differential.rref()[1]);rows=list(differential[:,columns].T.rref()[1])
    minor=differential.extract(rows,columns).det()
    assert len(rows)==len(columns)==10
    assert minor=={'S4':S.Integer(21175852921455232000),
                   'S5':S.Rational(-1885685671417856000000,59049)}[tag]
    assert value.rank()==4
    return {'chart_evaluation_point':list(evaluation_point),'linear_Lie_indices':indices,
        'full10_by12_matrix':T.GEO.encode_matrix(differential),'rank':10,
        'minor_rows':rows,'minor_columns':columns,'nonzero_minor':str(minor),
        'generic_Poisson_rank':4,'ordinary_constant_intersection':'W0',
        'proof':'constant contraction, dense rank10 evaluation image, reduced component ideal'}


FIVE_SAMPLES=[{19: '15',
  34: '-45/2',
  45: '-7',
  52: '-25',
  54: '48',
  62: '2',
  64: '3',
  77: '-19',
  82: '5',
  93: '7',
  95: '11',
  97: '45',
  102: '3'},
 {19: '15',
  34: '2',
  45: '-7',
  52: '-25',
  54: '-64/15',
  62: '-15',
  64: '2',
  77: '3',
  82: '5',
  93: '7',
  95: '11',
  97: '-16/15',
  102: '-4/15'},
 {19: '-2',
  34: '3',
  45: '-7',
  52: '9',
  54: '-3',
  62: '2',
  64: '3',
  77: '-19',
  82: '5',
  93: '7',
  95: '11',
  97: '45',
  102: '3'},
 {19: '2',
  34: '3',
  45: '-7',
  52: '-25',
  54: '-48',
  62: '-15',
  64: '45/2',
  77: '-19',
  82: '5',
  93: '7',
  95: '11',
  97: '-45',
  102: '-3'},
 {19: '4',
  34: '-1/4',
  45: '-7',
  52: '-25',
  54: '2',
  62: '-4',
  64: '-1/4',
  77: '3',
  82: '5',
  93: '7',
  95: '11',
  97: '1/2',
  102: '1/8'},
 {19: '4',
  34: '8',
  45: '4',
  52: '-3',
  54: '2',
  62: '-4',
  64: '8',
  77: '3',
  82: '5',
  93: '7',
  95: '11',
  97: '-16',
  102: '-4'},
 {19: '15',
  34: '-45/23',
  45: '2',
  52: '-25',
  54: '3',
  62: '-15',
  64: '-45/23',
  77: '-19',
  82: '5',
  93: '7',
  95: '11',
  97: '90/23',
  102: '6/23'},
 {19: '15',
  34: '-9',
  45: '-7',
  52: '2',
  54: '3',
  62: '-15',
  64: '-9',
  77: '-19',
  82: '5',
  93: '7',
  95: '11',
  97: '18',
  102: '6/5'}]

def five_dimensional_saturations(E,lie,primes):
    intrinsic=json.loads((ROOT/'certificates/intrinsic_fivefold.json').read_text())
    zero=intrinsic['T_fixed_Euler_indices']
    other=intrinsic['T_fixed_complement_Euler_indices']
    basis=[]
    for row in intrinsic['Cartan_basis_in_T_fixed_coordinates']:
        vector=S.zeros(8,1)
        for idx,co in row:vector[idx]=S.Rational(co)
        basis.append(vector)
    for idx in other:
        vector=S.zeros(8,1);vector[zero.index(idx)]=1;basis.append(vector)
    change=S.Matrix.hstack(*basis).inv()
    shears=['3/2','-2/15','3/2','-3/2','1/16','-2','3/23','3/5']
    rays=[4,7,3,1,6,5,2,0]
    result=[]
    for number,(data,tv,ray) in enumerate(zip(FIVE_SAMPLES,shears,rays),2):
        row={idx:S.Rational(co) for idx,co in data.items()}
        sub={x:row.get(idx,0) for x,idx in zip(X,FIXED)}
        assert all(q.subs(sub)==0 for q in primes[number-1])
        tensor,_,_,_,_,report=B.linear_data(B.ratrow(row),E,lie)
        assert report['T_G_H_dimensions']==[16,12,13]
        shear=S.eye(5);shear[2,4]=S.Rational(tv)
        moved=A.pullback(shear,row,S.Integer(1))
        assert not(set(moved)-set(zero))
        normal=change*S.Matrix([moved.get(idx,0) for idx in zero])
        ray_coefficients=list(normal[3:])
        expected=intrinsic['T_fixed_reduced_rays'][ray]
        pivot=next(idx for idx,co in enumerate(expected) if co)
        scale=ray_coefficients[pivot]/expected[pivot]
        assert scale and ray_coefficients==[scale*co for co in expected]
        jacobian=S.Matrix(primes[number-1]).jacobian(X).subs(sub)
        assert jacobian.rank()==11
        tangents=[{idx:F(str(co)) for idx,co in zip(FIXED,vector) if co}
                  for vector in jacobian.nullspace()]
        columns=[P.sparse_column(P.lie_derivative(field,tensor)) for field in lie]
        columns+=[P.sparse_column(tensor)]+[P.sparse_column(V.combine(row,E)) for row in tangents]
        _,combined=B.O.compact_rank(columns);assert combined['rank']==16
        result.append({'fixed_prime_number':number,'sample_Euler':A.encode(row),
            'full_linear_data':report,'fixed_prime_tangent_dimension':5,
            'H_plus_fixed_prime_tangent_rank':combined,'U24_parameter':tv,
            'T_fixed_Euler':A.encode(moved),'Cartan_plus_ray_coordinates':list(map(str,normal)),
            'known_ray_zero_based_number':ray,
            'saturated_global_component':'Z0' if ray in [0,3,6,7] else 'Z1',
            'entire_H_saturation_closure_identified_using_irreducibility_and_full_smooth_witness':True})
    return result


def compute(singular):
    E,_,_,lie=B.O.G.C.C.chart_model()
    equations,weights,fixed=all_fixed_equations(E)
    primes=[[sym(q) for q in ideal] for ideal in PRIME_DATA]
    prime_reports,graphs=prime_proofs(primes)
    chart=exact_open_chart(equations)
    ideal_certificate=singular_check(singular,equations,primes,graphs,chart)
    families=[]
    for tag,row,variables,values in [('S4',family4(c,i,d,e),(c,i,d,e),(2,3,5,7)),
                                    ('S5',family5(c,d,e,n),(c,d,e,n),(1,2,3,4))]:
        sub={x:row.get(idx,S.Integer(0)) for x,idx in zip(X,FIXED)}
        assert all(S.cancel(q.subs(sub,simultaneous=True))==0 for q in equations)
        point,certificate=witness(E,lie,weights,tag,row,variables,values)
        certificate.update({'all_parameter_Euler_family':A.encode(row),
            'parameter_order':list(map(str,variables)),'all_parameter_Jacobi_identity':True,
            'family_defined_open':'c!=0','all_parameter_S_fixed':True,
            'constant_evaluation':constants(E,lie,tag,point)})
        families.append(certificate)
    sources=['verify_fivefold_s_fixed_decomposition.py','verify_fivefold_qstar_boundary_p1.py',
             'verify_fivefold_qstar_boundary_groups.py','verify_fivefold_qstar_open.py',
             'verify_fivefold_ef_global.py','verify_intrinsic_fivefold.py','polyvectors.py']
    return {'date':'2026-12-10','version':'v0.56','field':'Q',
        'whole_fixed_model':fixed,'seventeen_prime_proofs':prime_reports,
        'exact_radical_certificate':ideal_certificate,'exact_full_fixed_open_chart':chart[2],
        'two_new_component_families':families,
        'eight_dimension5_fixed_prime_saturations':five_dimensional_saturations(E,lie,primes),
        'entire_reduced_H_saturation_components':['Z0','Z1','Cbrho']+['C^{S,'+str(r)+'}_{15}' for r in range(1,6)],
        'all_components_generically_fixed_by_some_conjugate_of_S_exhausted':True,
        'new_components':['C^{S,4}_{15}','C^{S,5}_{15}'],
        'generic_multiplicities':[2,1],
        'normalizer_separation_coordinates':['x75','unordered pair {x43,x73}'],
        'fixed_prime_to_S_family':{'1':'old Cbrho','10':'S5','11':'S5 Weyl',
            '12':'S4','13':'S3','14':'S3 Weyl','15':'S2','16':'S1','17':'S1 Weyl'},
        'full_fixed_primary_decomposition_on_all_boundaries_asserted':False,
        'global_exhaustiveness_from_fixed_locus_asserted':False,
        'other_components_meeting_fixed_locus_at_special_points_excluded':False,
        'source_sha256':{name:sha256((ROOT/'scripts'/name).read_bytes()).hexdigest() for name in sources}}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--singular',default=os.environ.get('SINGULAR') or shutil.which('Singular'))
    args=parser.parse_args()
    assert args.singular,'Provide Singular via PATH, SINGULAR, or --singular.'
    result=compute(args.singular)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full39 S-fixed ideal has17 reduced components; S4 full double15 and S5 smooth15; both contain W0.')
