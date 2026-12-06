#!/usr/bin/env python3
"""All lower corrections of every nonzero Gaussian cubic highest term.

Uniform polynomial minors reduce the full Jacobi singular locus on the
Gaussian cubic cone to five Levi orbits.  Four fixed-highest fibers have
only Gaussian reduced points.  The Theta0 fiber has exactly four geometric
minimal primes, one Gaussian and three generally rank four.  These are
fixed-highest components.  A full one-normal calculation separately proves
that the first rank-four branch gives a seven-dimensional full component
with general multiplicity two; the third branch is contained in C10.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import random
import re
import shutil
import subprocess
import tempfile
import sympy as S

import verify_fourfold_rank_two_degree as V
import verify_fourfold_rank_two_local as W
import verify_fourfold_g7_corrections as G7
import verify_fourfold_cubic_classification as C

F,L,P,Q=V.F,V.L,V.P,V.Q
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fourfold_gaussian_cubic_fibers.json'


def encode(row):return [[i,str(a)] for i,a in sorted(row.items()) if a]
def digest(value):return sha256(json.dumps(value,sort_keys=True).encode()).hexdigest()
def rational(a):return S.Rational(str(a))


def projected_minor(basis,degrees,terms,degree,parameters,seed=None):
    derivatives={(k,i):P.sparse_column(P.linearized(basis[k],b))
                 for k in terms for i,b in enumerate(basis) if degrees[i]==degree}
    targets=sorted(set().union(*(set(a) for a in derivatives.values())))
    permutation=list(range(len(targets)))
    if seed is not None:random.Random(seed).shuffle(permutation)
    relabel=dict(zip(targets,permutation))
    derivatives={(k,i):{relabel[r]:a for r,a in col.items()}
                 for (k,i),col in derivatives.items()}
    image=L.Span();origin=dict.fromkeys(parameters,0)
    for i,b in enumerate(basis):
        if degrees[i]!=degree:continue
        col={}
        for k,a in terms.items():L.accumulate(col,derivatives[k,i],Q(str(a.subs(origin))))
        image.add(col,i)
    cols=image.selected;matrix=S.zeros(len(cols))
    for j,i in enumerate(cols):
        for k,a in terms.items():
            _,row=image.solve(derivatives[k,i])
            for target,c in row.items():matrix[cols.index(target),j]+=a*rational(c)
    determinant=S.factor(matrix.det(method='domain-ge'))
    return {'row_permutation_seed':seed,'image_Euler_indices':cols,
            'projected_determinant':str(determinant)},determinant


def uniform_smooth_locus(basis,degrees):
    u,v,w=S.symbols('u v w');result=[]
    families=[('nil_C',{0:u,2:v,3:S.Integer(1),4:w},(u,v,w)),
              ('nil_D',{0:u,2:v,4:S.Integer(1)},(u,v))]
    for name,terms,parameters in families:
        minors=[]
        for degree,rank in enumerate([6,14,14,6]):
            entry,det=projected_minor(basis,degrees,terms,degree,parameters)
            assert len(entry['image_Euler_indices'])==rank and det==1
            minors.append(entry)
        result.append({'name':name,'Euler_family':encode(terms),'minors':minors})
    for first in [6,11]:
        for second in [12,13]:
            free=[i for i in [6,11,12,13] if i not in [first,second]]
            terms={first:S.Integer(1),second:S.Integer(1),free[0]:u,free[1]:v}
            degree_data=[]
            for degree,rank in enumerate([6,14,14,6]):
                minors=[];determinants=[]
                # Three explicitly reproducible row orderings suffice.  The
                # unit-ideal assertion is over Q[u,v], not a sample test.
                for seed in range(3):
                    entry,det=projected_minor(basis,degrees,terms,degree,(u,v),seed)
                    assert len(entry['image_Euler_indices'])==rank
                    minors.append(entry);determinants.append(det)
                    if det.is_number:break
                assert list(S.groebner(determinants,u,v,order='grevlex',domain=S.QQ))==[1]
                degree_data.append({'degree':degree,'rank':rank,'minors':minors,
                                    'determinants_generate_unit_ideal':True})
            result.append({'name':f'semi_{first}_{second}','Euler_family':encode(terms),
                           'degree_data':degree_data})
    return {'charts':result,'uniform_homogeneous_Jacobi_ranks':[6,14,14,6,0],
            'full_tangent_dimension':16,'exceptional_Levi_representatives':[
                [[0,'1']],[[2,'1']],[[6,'1']],[[11,'1']],[[6,'1'],[11,'1']]]}


def fixed_fiber(point,basis,coordinates,fields,original):
    degrees=[V.degree(b) for b in basis];weights=[3-d for d in degrees]
    lower=[i for i,d in enumerate(degrees) if d<3]
    q=F.linear_combination(basis,point);image=L.Span()
    for i in lower:image.add(P.sparse_column(P.linearized(q,basis[i])),i)
    images=image.selected;free=[i for i in lower if i not in images]
    translations=[]
    for field in fields[:4]:
        rem,row=coordinates.solve(P.sparse_column(P.lie_derivative(field,q)))
        assert not rem;translations.append(row)
    gauge_span=L.Span()
    for i in free:
        if degrees[i]==2:gauge_span.add({j:r.get(i,0) for j,r in enumerate(translations)},i)
    gauge=gauge_span.selected;free=[i for i in free if i not in gauge]
    equations=[]
    for row in original:
        restricted={}
        for monomial,a in row.items():
            coefficient=Q(a);key=[]
            for i in monomial:
                if i in gauge:coefficient=0;break
                if i in lower:key.append(i)
                else:coefficient*=Q(point.get(i,0))
            if coefficient:L.accumulate(restricted,{tuple(key):coefficient},1)
        if restricted:equations.append(restricted)
    pivots={};residual=[]
    for equation in equations:
        row=equation.copy()
        while True:
            i=next((j for j in images if row.get((j,),0)),None)
            if i is None:
                if row:residual.append(row)
                break
            a=row[i,]
            if i not in pivots:pivots[i]={m:b/a for m,b in row.items()};break
            L.accumulate(row,pivots[i],-a)
    assert len(pivots)==len(images)
    for i in reversed(images):
        for j in images:
            if j!=i and pivots[j].get((i,),0):
                L.accumulate(pivots[j],pivots[i],-pivots[j][i,])
    substitutions={i:{(j,):Q(1)} for j,i in enumerate(free)};cache={}
    for i in sorted(images,key=lambda i:(weights[i],i)):
        row=pivots[i].copy();del row[i,]
        assert all(j in free or weights[j]<weights[i] for m in row for j in m)
        substitutions[i]={m:-a for m,a in W.evaluate_quadratic(row,substitutions,cache).items()}
    assert all(not W.evaluate_quadratic(row,substitutions,cache) for row in pivots.values())
    ideal=L.reduced_rows([W.evaluate_quadratic(row,substitutions,cache) for row in residual])
    variables=S.symbols('x0:'+str(len(free)))
    expression=lambda row:S.expand(sum(rational(a)*S.prod(variables[j] for j in m)
                                      for m,a in row.items()))
    graph={i:expression(row) for i,row in substitutions.items() if row}
    graph.update({i:rational(a) for i,a in point.items()})
    # Independently substitute in every original Jacobi equation.  The
    # rational row spans coincide with the finite-elimination residuals.
    all_subs={i:({():Q(a)} if i in point else {}) for i,a in point.items()}
    all_subs.update(substitutions)
    for i in range(56):all_subs.setdefault(i,{})
    direct=L.reduced_rows([W.evaluate_quadratic(row,all_subs,{}) for row in original])
    assert direct==ideal
    information={'point':encode(point),'translation_gauge_Euler_indices':gauge,
                 'free_Euler_indices':free,'free_weights':[weights[i] for i in free],
                 'image_Euler_indices':images,'residual_equation_count':len(ideal),
                 'residual_sha256':digest([W.encode(row) for row in ideal]),
                 'polynomial_graph':encode(graph),'all_128_substitution_checked':True}
    return information,variables,[expression(row) for row in ideal],graph


def radical_theta0(variables,ideal,singular):
    x=variables
    primes=[
        [x[10],x[9],x[8],x[7],x[5],2*x[4]-3*x[6],x[3],x[2],x[0]-2*x[6]],
        [x[8],x[7],x[6],x[4],x[3],x[0],x[2]**2+4*x[5]],
        [x[9],x[8],x[7],x[6],x[4],x[3],x[0]],
        [x[9],x[7],x[6],x[1]*x[8]-x[0]*x[10],x[1]*x[2]+x[10],x[0]*x[2]+x[8]],
    ]
    fmt=lambda p:C.singular_polynomial(p,x)
    lines=['option(redSB);','ring r=0,('+','.join(map(str,x))+'),dp;',
           'ideal I='+','.join(map(fmt,ideal))+';ideal G=std(I);']
    for j,prime in enumerate(primes):lines.append('ideal P'+str(j)+'='+','.join(map(fmt,prime))+';')
    lines+=['ideal R=std(intersect(intersect(P0,P1),intersect(P2,P3)));',
            'print("DIM="+string(dim(G)));print("GBSIZE="+string(size(G)));',
            'print("RGB="+string(size(R)));print("I_IN_R="+string(size(reduce(G,R))));',
            'ideal N=reduce(R,G);print("REMAINDERS="+string(size(N)));',
            'int i;int failed=0;int nonzeroCube=0;',
            'for(i=1;i<=size(N);i++){if(reduce(N[i]^4,G)!=0){failed++;}',
            'if(reduce(N[i]^3,G)!=0){nonzeroCube++;}}',
            'print("FAILED_FOURTH_POWER="+string(failed));',
            'print("NONZERO_CUBES="+string(nonzeroCube));print("THETA0_RADICAL_PASS");quit;']
    with tempfile.TemporaryDirectory(prefix='fourfold-gaussian-cubic-') as directory:
        path=Path(directory)/'verify.sing';path.write_text('\n'.join(lines)+'\n')
        run=subprocess.run([singular,'-q',str(path)],text=True,capture_output=True,timeout=60)
    output=run.stdout+'\n'+run.stderr
    assert run.returncode==0 and 'THETA0_RADICAL_PASS' in output,output
    assert not re.search(r'\?\s|error|undefined',output,re.I),output
    values={a:int(b) for a,b in re.findall(r'^(\w+)=(-?\d+)$',output,re.M)}
    for key,value in {'DIM':6,'GBSIZE':148,'RGB':18,'I_IN_R':0,'REMAINDERS':18,
                      'FAILED_FOURTH_POWER':0}.items():assert values[key]==value,values
    assert values['NONZERO_CUBES']>0
    return {'geometric_minimal_primes':[[str(a) for a in p] for p in primes],
            'prime_dimensions':[2,4,4,6],'computation':values,
            'each_radical_generator_fourth_power_in_Jacobi':True,
            'nilradical_fourth_power_zero_not_asserted':True,
            'input_sha256':sha256('\n'.join(lines).encode()).hexdigest()}


def theta0_branches(basis,coordinates,fields,variables,graph):
    x=variables;u,v,s,w,z=S.symbols('u v s w z')
    substitutions=[{x[0]:2*v,x[1]:u,x[2]:0,x[3]:0,x[4]:3*v/2,x[5]:0,
                    x[6]:v,x[7]:0,x[8]:0,x[9]:0,x[10]:0},
                   {x[0]:0,x[1]:u,x[2]:s,x[3]:0,x[4]:0,x[5]:-s*s/4,
                    x[6]:0,x[7]:0,x[8]:0,x[9]:w,x[10]:z},
                   {x[0]:0,x[1]:u,x[2]:s,x[3]:0,x[4]:0,x[5]:v,
                    x[6]:0,x[7]:0,x[8]:0,x[9]:0,x[10]:z},
                   {x[6]:0,x[7]:0,x[8]:-x[0]*x[2],x[9]:0,x[10]:-x[1]*x[2]}]
    expected=[
        {0:1,10:u,8:2*v,16:2*v,24:3*v/2,36:v,19:-v*v,35:-v*v/2,
         43:5*v*v/2,48:v*v,45:-u*v,55:3*v**3/2},
        {0:1,10:u,22:s,25:-s*s/4,41:w,17:w/2,45:s*w/2,42:z},
        {0:1,10:u,22:s,25:v,42:z}]
    result=[];a,b,c,d=S.symbols('a b c d')
    pfaffians=[3*v*(a+v)*((a+v)*c-b*b)**2,
                a*a*(12*a*c*w+8*a*s*u+8*a*z-12*b*b*w+12*b*s*w-3*s*s*w)/8,
                a**3*(s*u+z)]
    for j,substitution in enumerate(substitutions):
        family={i:S.expand(f.subs(substitution,simultaneous=True)) for i,f in graph.items()}
        family={i:f for i,f in family.items() if f}
        if j==3:
            G7.gaussian_check(family,0)
            result.append({'name':'Gaussian','reduced_slice_dimension':6,
                           'Gaussian_minor_identity':True,'Euler_family':encode(family)})
            continue
        assert family=={i:S.sympify(f) for i,f in expected[j].items()}
        tensor=F.linear_combination(basis,family)
        pf=S.expand(sum(S.sympify(str(coef))*a**m[0]*b**m[1]*c**m[2]*d**m[3]
                        for m,coef in V.R.pfaffian(tensor).items()))
        assert S.expand(pf-pfaffians[j])==0
        parameters=sorted(set().union(*(f.free_symbols for f in family.values())),key=str)
        sample={i:Q(str(f.subs(dict.fromkeys(parameters,1)))) for i,f in family.items()}
        q=F.linear_combination(basis,sample);assert not any(P.linearized(q,q))
        tangent=56-L.rank([P.sparse_column(P.linearized(q,b)) for b in basis])
        orbit=[P.sparse_column(P.lie_derivative(field,q)) for field in fields]
        gdim=L.rank(orbit);hdim=L.rank(orbit+[P.sparse_column(q)])
        derivatives=[P.sparse_column(F.linear_combination(basis,{i:Q(str(S.diff(f,t).subs(
                        dict.fromkeys(parameters,1)))) for i,f in family.items()})) for t in parameters]
        saturation_dimension=L.rank(orbit+derivatives)
        assert (tangent,gdim,hdim)==[(8,7,7),(12,7,8),(14,7,8)][j]
        assert saturation_dimension==[7,9,9][j]
        result.append({'name':['P1','P2','P3'][j],'Euler_family':encode(family),
                       'parameters':list(map(str,parameters)),'Pfaffian':str(S.factor(pf)),
                       'reduced_slice_dimension':[2,4,4][j],
                       'G_saturation_dimension':saturation_dimension,
                       'sample_all_parameters':1,'sample_full_tangent_dimension':tangent,
                       'sample_G_orbit_dimension':gdim,'sample_H_orbit_dimension':hdim})
    return result


def c10_degeneration(basis,coordinates,fields):
    t=S.Symbol('t')
    lifts={0:{0:1},7:{7:1},22:{2:-t,22:1},10:{6:-t*t,9:2*t,10:1},
           25:{1:t**3,4:-2*t*t,5:-t,21:-t*t,24:2*t,25:1},
           42:{11:t**3,16:2*t*t,17:t,36:t*t,41:2*t,42:1}}
    # Translation by -1/t in c sends every displayed lift into L6.
    action=[]
    for b in basis:
        rem,row=coordinates.solve(P.sparse_column(P.lie_derivative(fields[2],b)))
        assert not rem;action.append(row)
    import verify_fourfold_zero_branch_membership as Z
    for index,lift in lifts.items():
        translated={}
        for i,a in lift.items():
            for j,b in Z.exponential({i:1},action,-1/t).items():
                translated[j]=S.expand(translated.get(j,0)+a*b)
        translated={i:a for i,a in translated.items() if a}
        assert set(translated)<={0,1,2,6,7,11}
        assert {i:S.sympify(a).subs(t,0) for i,a in lift.items()
                if S.sympify(a).subs(t,0)}=={index:1}
    return {'all_P3_points_in_C10':True,'translation_parameter':'1/t in c',
            'polynomial_lifts':{str(i):encode(row) for i,row in lifts.items()}}


def seven_component(basis,coordinates,fields):
    point={0:1,8:2,16:2,24:Q(3,2),36:1,19:-1,35:Q(-1,2),
           43:Q(5,2),48:1,55:Q(3,2)}
    q=F.linear_combination(basis,point);assert not any(P.linearized(q,q))
    image=L.Span();orbit=L.Span();orbit_rows=[]
    for i,b in enumerate(basis):image.add(P.sparse_column(P.linearized(q,b)),i)
    for i,f in enumerate(fields):
        rem,row=coordinates.solve(P.sparse_column(P.lie_derivative(f,q)))
        assert not rem
        if orbit.add(row,i)[0]:orbit_rows.append(row)
    assert len(image)==48 and len(orbit)==7
    assert orbit.relations==[{5:Q(1),1:Q(1)}]
    normal={51:178,14:-190,2:94,6:154,15:72,31:67,34:1,23:-1,38:157}
    n=F.linear_combination(basis,normal)
    assert not any(P.linearized(q,n))
    assert L.rank([{i:1} for i in image.selected]+orbit_rows+[normal])==56
    obstruction=P.sparse_column(P.linearized(n,n))
    remainder,_=image.solve(obstruction);assert remainder
    # One normal variable and a nonzero quadratic obstruction imply that
    # the entire formal residual ideal is (x^2): the residual with leading
    # term x^2 is x^2 times a unit, and all residuals start in degree two.
    dh=P.lie_derivative(fields[6],q);dz=P.lie_derivative(fields[7],q)
    assert P.badd(P.badd(F.zero(),dh,Q(1,2)),dz,Q(-3,10))==q
    assert P.lie_derivative(fields[3],q)==F.linear_combination(basis,{10:-2,45:2})
    return {'component':'C3_7_G','point':encode(point),'full_Jacobi_rank':48,
            'full_tangent_dimension':8,'G_orbit_dimension':7,'H_orbit_dimension':7,
            'full_image_Euler_indices':image.selected,'normal':encode(normal),
            'quadratic_obstruction_nonzero':True,
            'quadratic_obstruction_remainder_sha256':digest(W.encode(remainder)),
            'completed_local_ring':'C[[t1,...,t7,x]]/(x^2)',
            'general_multiplicity':2,'general_G_stabilizer':'Ga',
            'stabilizer_Lie_generator':'f+partial_b',
            'all_nonzero_scalar_multiples_G_isomorphic':True,
            'scalar_generating_vector_field':'h/2-3*z/10',
            'all_P1_points_in_component_closure':True}


def compute(singular):
    basis,coordinates,fields=F.model();degrees=[V.degree(b) for b in basis]
    original=L.reduced_rows(F.coefficient_equations(basis));assert len(original)==128
    smooth=uniform_smooth_locus(basis,degrees)
    fibers={};theta0=None
    points={'Theta0':{0:1},'Theta2':{2:1},'Theta6':{6:1},'Theta11':{11:1},
            'Theta6_plus_Theta11':{6:1,11:1}}
    for name,point in points.items():
        information,x,ideal,graph=fixed_fiber(point,basis,coordinates,fields,original)
        if name=='Theta0':
            assert information['free_Euler_indices']==[8,10,22,23,24,25,36,38,40,41,42]
            assert information['translation_gauge_Euler_indices']==[5,7,9]
            information['radical']=radical_theta0(x,ideal,singular)
            information['branches']=theta0_branches(basis,coordinates,fields,x,graph)
        elif name=='Theta11':
            assert information['free_Euler_indices']==[7,15,17,22,36,46,48]
            expected=[x[3]*x[i] for i in [1,2,3,4,5,6]]
            G7.same_ideal(ideal,expected,x)
            G7.gaussian_check({i:S.expand(f.subs(x[3],0)) for i,f in graph.items()},11)
            information.update({'full_slice_ideal':list(map(str,expected)),
                                'reduced_fiber':'A9 Gaussian','slice_dimension':6,
                                'nilpotent_generator':'x3','square_zero':True})
        else:
            assert not ideal and len(x)==5
            G7.gaussian_check(graph,next(iter(point)))
            information.update({'full_slice_ideal':[],'full_fiber':'A9 Gaussian'})
        fibers[name]=information
    return {'date':'2026-12-07','version':'v0.22','field':'Q',
            'uniform_full_smooth_locus':smooth,'exceptional_fixed_highest_fibers':fibers,
            'C10_boundary':c10_degeneration(basis,coordinates,fields),
            'new_seven_component':seven_component(basis,coordinates,fields),
            'nonGaussian_Gaussian_cubic_highest_terms':'Levi orbit of Theta0 only',
            'no_full_component_count_inferred_from_fixed_highest_primes':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--singular',default=shutil.which('Singular'))
    args=parser.parse_args()
    if not args.singular:parser.error('Use --singular /path/to/Singular')
    result=json.loads(json.dumps(compute(args.singular)))
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: all Gaussian cubic highest-term fibers; only Theta0 has rank-four '
          'corrections, with three reduced branches; P1 is a full seven-dimensional '
          'double component and P3 lies in C10.')
