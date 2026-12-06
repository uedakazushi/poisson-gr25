#!/usr/bin/env python3
"""Full intrinsic Poisson equations on the smooth degree-five del Pezzo fourfold.

The open additive-group chart consists of Hankel 3 by 2 matrices.  The 56
Euler bivectors form the entire global bivector space, not just those with
Poisson ambient Euler lifts.  Exact rational arithmetic verifies the 128
quadrics, two solvable-group fixed points capturing every component, and
smoothness of a 16-dimensional Gaussian component.  Quadratic obstructions
at the two fixed points are retained as second-order data only.  The full
torus-fixed scheme and its Weyl action certify four further components of
dimension eight.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import factorial
from pathlib import Path
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import sympy as S

import polyvectors as P
import verify_mixed_pj_seventh_local as L

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'intrinsic_fourfold.json'
PAIRS = list(combinations(range(4), 2))
CHOICES = list(combinations(range(8), 3))
GAUSSIAN_MATRIX = [[1,0,0,1,2,3,4,5],
                   [0,1,0,2,3,5,7,11],
                   [0,0,1,3,5,7,11,13]]
TORUS_INDICES = [14,15,23,31,38]
CARTAN_DIRECTION = [1,-2,0,-4,-2]
TORUS_RAYS = [[0,0,1,0,0],[0,1,0,2,1],[0,0,0,1,0],
              [0,1,0,0,0],[0,0,0,0,1]]
TORUS_SAMPLES = [[1,-2,2,-4,-2],[1,2,0,4,2],[1,-2,0,3,-2],
                 [1,3,0,-4,-2],[1,-2,0,-4,3]]


def encode(row):
    return [[list(k) if isinstance(k, tuple) else k, str(v)]
            for k,v in sorted(row.items())]


def zero():
    return [{} for _ in P.pairs]


def linear_combination(basis, row):
    result = zero()
    for i,c in row.items():
        result = P.badd(result,basis[i],c)
    return result


def model():
    a,b,c,d = [P.variable(i) for i in range(4)]
    sections = [P.add(P.mul(a,c),P.mul(b,b),-1),
                P.add(P.mul(a,d),P.mul(b,c),-1),a,
                P.add(P.mul(b,d),P.mul(c,c),-1),b,
                P.add({},d,-1),c,{P.Z:1}]
    basis=[]
    for choice in CHOICES:
        f,g,h=[sections[i] for i in choice]
        result=zero()
        for i,j in PAIRS:
            k,l=[n for n in range(4) if n not in (i,j)]
            alpha={}
            for u,v,w in [(f,g,h),(g,h,f),(h,f,g)]:
                wedge=P.add(P.mul(P.diff(v,k),P.diff(w,l)),
                            P.mul(P.diff(v,l),P.diff(w,k)),-1)
                alpha=P.add(alpha,P.mul(u,wedge))
            order=[i,j,k,l]
            sign=(-1)**sum(u>v for ii,u in enumerate(order) for v in order[ii+1:])
            result[P.pairs.index((i,j))]=P.add({},alpha,sign)
        basis.append(result)
    span=L.Span()
    for i,q in enumerate(basis):
        span.add(P.sparse_column(q),i)
    assert len(span)==56
    # The four first coordinates are a,b,c,d; the two unused polynomial
    # variables permit reuse of the independently established Schouten code.
    translations=[]
    for i in range(4):
        v=[{} for _ in range(6)];v[i]={P.Z:1};translations.append(v)
    def field(items):
        return [P.add({},v,co) for v,co in items]+[{},{}]
    e=field([(b,3),(c,2),(d,1),({},0)])
    f=field([({},0),(a,1),(b,2),(c,3)])
    h=field([(a,3),(b,1),(c,-1),(d,-3)])
    z=field([(a,5),(b,5),(c,5),(d,5)])
    return basis,span,translations+[e,f,h,z]


def coefficient_equations(basis):
    rows={}
    for i,j in combinations_with_replacement(range(len(basis)),2):
        for target,a in P.sparse_column(P.linearized(basis[i],basis[j])).items():
            rows.setdefault(target,{})[i,j]=a*(1 if i==j else 2)
    return [row for _,row in sorted(rows.items()) if row]


def tangent_data(q,basis,fields):
    assert not any(P.linearized(q,q))
    derivative=L.Span()
    for i,b in enumerate(basis):
        derivative.add(P.sparse_column(P.linearized(q,b)),i)
    kernel=[linear_combination(basis,row) for row in derivative.relations]
    obstruction={}
    for i,j in combinations_with_replacement(range(len(kernel)),2):
        remainder,_=derivative.solve(P.sparse_column(P.linearized(kernel[i],kernel[j])))
        for target,a in remainder.items():
            obstruction.setdefault(target,{})[i,j]=a*(1 if i==j else 2)
    quadrics=L.reduced_rows(list(obstruction.values()))
    return {
        'full_tangent_dimension':len(kernel),
        'orbit_dimension':L.rank([P.sparse_column(P.lie_derivative(v,q)) for v in fields]),
        'full_tangent_basis_Euler_coordinates':[encode(row) for row in derivative.relations],
        'quadratic_obstruction_dimension':len(quadrics),
        'quadratic_obstructions':[encode(row) for row in quadrics],
        'quadratic_obstruction_term_count':sum(map(len,quadrics)),
        'not_a_full_formal_ideal':True,
    }


def det3(m):
    return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])
            -m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
            +m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))


def exp_action(vector,q,sign=1):
    result=q
    for k in range(1,20):
        q=P.lie_derivative(vector,q)
        if not any(q):return result
        result=P.badd(result,q,Fraction(sign**k,factorial(k)))
    raise AssertionError('nilpotent action did not terminate')


def torus_data(basis,span,fields,weights):
    assert [i for i,w in enumerate(weights) if not any(w)]==TORUS_INDICES
    fixed_basis=[basis[i] for i in TORUS_INDICES]
    def combine(row):
        return linear_combination(fixed_basis,{i:a for i,a in enumerate(row) if a})
    cartan=combine(CARTAN_DIRECTION)
    assert P.wedge(fields[6],fields[7])==P.badd(zero(),cartan,Fraction(-10,3))
    a,b,c,d,e=S.symbols('a b c d e')
    variables=[a,b,c,d,e]
    quadrics=[(4*a+d)*(b-e),c*(2*a+e),(2*a+b)*(d-2*e),
             c*(b-e),c*(d-2*e)]
    expected=[]
    for q in quadrics:
        expected.append({tuple(i for i,n in enumerate(m) for _ in range(n)):int(v)
                         for m,v in S.Poly(q,*variables).terms()})
    equations=coefficient_equations(fixed_basis)
    equation_span=L.Span()
    for i,row in enumerate(expected):equation_span.add(row,i)
    assert len(equation_span)==5 and L.rank(equations)==5
    assert all(not equation_span.solve(row)[0] for row in equations)
    # Split off the common Cartan line: b'=b+2a, d'=d+4a, e'=e+2a.
    quotient=[S.expand(q.subs({b:b-2*a,d:d-4*a,e:e-2*a},simultaneous=True))
              for q in quadrics]
    assert all(a not in q.free_symbols for q in quotient)
    G=S.groebner(quotient,b,c,d,e,order='grevlex',domain=S.QQ)
    leading=[tuple(q.LM(order=G.order).exponents) for q in G.polys]
    assert len(G.polys)==6
    h=S.Symbol('h');numerator=0
    for mask in range(1<<len(leading)):
        chosen=[leading[i] for i in range(len(leading)) if mask>>i&1]
        degree=sum(max((m[j] for m in chosen),default=0) for j in range(4))
        numerator+=(-1)**len(chosen)*h**degree
    assert S.expand(numerator-(1+3*h+h*h)*(1-h)**3)==0
    quotient_rays=[row[1:] for row in TORUS_RAYS]
    for ray in quotient_rays:
        assert all(q.subs(dict(zip([b,c,d,e],ray)))==0 for q in quotient)
    evaluation_ranks=[]
    for degree in [1,2]:
        monomials=list(combinations_with_replacement(range(4),degree))
        evaluation_ranks.append(S.Matrix([[S.prod(ray[i] for i in m) for m in monomials]
                                          for ray in quotient_rays]).rank())
    assert evaluation_ranks==[4,5]
    ell=[1,2,3,4]
    assert all(sum(x*y for x,y in zip(ell,ray)) for ray in quotient_rays)
    # Hilbert equality and containment prove the ideal itself is the reduced
    # union of five lines, not only that their supports agree.
    reflection=[]
    for q in fixed_basis:
        q=exp_action(fields[4],exp_action(fields[5],exp_action(fields[4],q),-1))
        remainder,row=span.solve(P.sparse_column(q));assert not remainder
        assert all(i in TORUS_INDICES for i in row)
        reflection.append([row.get(i,0) for i in TORUS_INDICES])
    matrix=S.Matrix.hstack(*[S.Matrix(row) for row in reflection])
    assert matrix==S.Matrix([[-1,0,0,0,0],[0,0,0,0,-1],[0,0,-1,0,0],
                             [0,0,0,-1,0],[0,-1,0,0,0]])
    permutation=[]
    for ray in TORUS_RAYS:
        image=list(matrix*S.Matrix(ray));matches=[]
        for j,other in enumerate(TORUS_RAYS):
            if S.Matrix.hstack(*[S.Matrix(row) for row in [CARTAN_DIRECTION,other,image]]).rank()==2:
                matches.append(j)
        assert len(matches)==1
        permutation.append(matches[0])
    assert permutation==[0,1,2,4,3]
    samples=[]
    for index,(row,ray) in enumerate(zip(TORUS_SAMPLES,TORUS_RAYS)):
        assert S.Matrix.hstack(*[S.Matrix(v) for v in [CARTAN_DIRECTION,ray,row]]).rank()==2
        q=combine(row);direction=combine(ray)
        assert not any(P.linearized(q,q))
        assert all(not any(P.linearized(u,v)) for u,v in [(cartan,cartan),
                   (cartan,direction),(direction,direction)])
        orbit=[P.sparse_column(P.lie_derivative(v,q)) for v in fields]
        tangent=56-L.rank([P.sparse_column(P.linearized(q,v)) for v in basis])
        orbitdim=L.rank(orbit)
        familydim=L.rank(orbit+[P.sparse_column(cartan),P.sparse_column(direction)])
        point=[1,2,3,4,0,0]
        skew=S.Matrix([[P.evaluate(P.entry(q,i,j),point) for j in range(4)] for i in range(4)])
        assert (tangent,orbitdim,familydim,skew.rank())==(8,6,8,4)
        samples.append({'plane_index':index,'T_fixed_coordinates':row,
                        'full_intrinsic_tangent_dimension':tangent,'G_Y_orbit_dimension':orbitdim,
                        'family_and_orbit_differential_rank':familydim,
                        'rank_witness_chart_point':point[:4],'Poisson_rank':4})
    return {
        'Euler_indices':TORUS_INDICES,'full_fixed_Jacobi_quadratic_dimension':5,
        'Jacobi_quadrics':[str(q) for q in quadrics],
        'common_Cartan_direction':CARTAN_DIRECTION,'plane_directions':TORUS_RAYS,
        'quotient_Groebner_basis':[str(q.as_expr()) for q in G.polys],
        'quotient_leading_monomials':[list(m) for m in leading],
        'five_point_evaluation_ranks_degrees_1_2':evaluation_ranks,
        'nonvanishing_quotient_linear_form':ell,
        'quotient_Hilbert_series':'(1+3*h+h^2)/(1-h)',
        'full_fixed_Hilbert_series':'(1+3*h+h^2)/(1-h)^2',
        'ideal_is_reduced_five_planes':True,
        'Weyl_reflection_columns':[[str(v) for v in row] for row in reflection],
        'Weyl_permutation':permutation,'Weyl_orbits':[[0],[1],[2],[3,4]],
        'component_samples':samples,
        'distinct_full_component_dimensions':[8,8,8,8],
        'general_Poisson_ranks':[4,4,4,4],
    }


def symplectic_quadratic_bound(point_data, executable):
    """Exact Groebner calculation, used only as a local dimension upper bound."""
    quadrics=point_data['quadratic_obstructions']
    expressions=['+'.join('('+a+')*x('+str(m[0])+')*x('+str(m[1])+')'
                          for m,a in row) for row in quadrics]
    script='ring r=0,(x(0..23)),dp;\nideal I='+',\n'.join(expressions)+';\n'
    script+='ideal G=std(I);print("GB="+string(size(G)));print("DIM="+string(dim(G)));\n'
    script+='print("FOURFOLD_BOUND_PASS");quit;\n'
    with tempfile.TemporaryDirectory(prefix='fourfold-bound-') as temp:
        path=Path(temp)/'bound.sing';path.write_text(script)
        run=subprocess.run([shutil.which(executable) or executable,'-q',str(path)],
                           capture_output=True,text=True,timeout=30)
    output=run.stdout+'\n'+run.stderr
    assert run.returncode==0,output
    assert not re.search(r'^\s*\?|error occurred|Segmentation fault|halt',output,
                         flags=re.M|re.I),output
    assert 'FOURFOLD_BOUND_PASS' in output
    values={k:int(v) for k,v in re.findall(r'^(GB|DIM)=(\d+)$',output,re.M)}
    assert values=={'GB':291,'DIM':18},values
    return values


def compute(singular):
    basis,span,fields=model()
    actions=[]
    for vector in fields:
        columns=[]
        for b in basis:
            remainder,coefficients=span.solve(P.sparse_column(P.lie_derivative(vector,b)))
            assert not remainder
            columns.append(coefficients)
        actions.append(columns)
    # Common kernel of translations, and then of the full unipotent radical
    # of the specified connected solvable group.
    invariant_dimensions=[]
    highest=None
    for count in (4,5):
        operator=L.Span()
        for i in range(56):
            column={(j,k):a for j in range(count) for k,a in actions[j][i].items()}
            operator.add(column,i)
        invariant_dimensions.append(len(operator.relations))
        if count==5:highest=operator.relations
    assert invariant_dimensions==[6,2]
    expected=[{44:1,54:3},{55:1}]
    highest_span=L.Span()
    for i,row in enumerate(highest):highest_span.add(row,i)
    assert all(not highest_span.solve(row)[0] for row in expected)
    weights=[]
    for i in range(56):
        pair=[]
        for operator in actions[6:]:
            assert set(operator[i])<={i}
            pair.append(int(operator[i].get(i,0)))
        weights.append(tuple(pair))
    fixed=[]
    for row,w in zip(expected,[(0,-10),(-4,-10)]):
        for j,operator in enumerate(actions[6:]):
            result={}
            for i,a in row.items():L.accumulate(result,operator[i],a)
            assert result=={i:a*w[j] for i,a in row.items() if a*w[j]}
        fixed.append(linear_combination(basis,row))
    qA,qB=fixed
    targetA=zero();targetA[P.pairs.index((0,3))]={P.Z:3};targetA[P.pairs.index((1,2))]={P.Z:-1}
    targetB=zero();targetB[P.pairs.index((0,1))]={P.Z:1}
    assert qA==targetA and qB==targetB
    intrinsic_rows=coefficient_equations(basis)
    reduced=L.reduced_rows(intrinsic_rows)
    assert len(intrinsic_rows)==324 and len(reduced)==128
    point_data=[tangent_data(q,basis,fields) for q in fixed]
    assert [q['full_tangent_dimension'] for q in point_data]==[24,33]
    assert [q['orbit_dimension'] for q in point_data]==[1,2]
    assert [q['quadratic_obstruction_dimension'] for q in point_data]==[14,61]
    coefficients={i:det3([[row[k] for k in choice] for row in GAUSSIAN_MATRIX])
                  for i,choice in enumerate(CHOICES)}
    gaussian=linear_combination(basis,coefficients)
    assert not any(P.linearized(gaussian,gaussian))
    tangent_dimension=56-L.rank([P.sparse_column(P.linearized(gaussian,b)) for b in basis])
    assert tangent_dimension==16
    # Nonzero decomposable Euler triples give rank two. Check this sample
    # directly as well, without relying only on dimension counting.
    pf=P.add(P.mul(P.entry(gaussian,0,1),P.entry(gaussian,2,3)),
             P.mul(P.entry(gaussian,0,2),P.entry(gaussian,1,3)),-1)
    pf=P.add(pf,P.mul(P.entry(gaussian,0,3),P.entry(gaussian,1,2)))
    assert not pf and any(gaussian)
    encoded=[encode(row) for row in reduced]
    return {
        'date':'2026-12-06','version':'v0.14','field':'Q',
        'chart':'rows (a,b),(b,c),(c,d),(1,0),(0,1); p34=1',
        'sections':['a*c-b^2','a*d-b*c','a','b*d-c^2','b','-d','c','1'],
        'Euler_triple_order':[list(x) for x in CHOICES],
        'full_bivector_dimension':56,
        'central_weight_multiplicities':[[w,n] for w,n in sorted(Counter(x[1] for x in weights).items())],
        'full_Jacobi_coefficient_rows':len(intrinsic_rows),
        'full_Jacobi_quadratic_dimension':len(reduced),
        'full_Jacobi_quadratic_term_count':sum(map(len,reduced)),
        'full_Jacobi_reduced_rows_sha256':hashlib.sha256(json.dumps(encoded).encode()).hexdigest(),
        'additive_invariant_dimension':6,'Borel_unipotent_invariant_dimension':2,
        'fixed_point_Euler_coordinates':[encode(row) for row in expected],
        'fixed_point_weights':[[0,-10],[-4,-10]],
        'fixed_point_Poisson_ranks':[4,2],
        'fixed_point_data':point_data,
        'symplectic_quadratic_bound':symplectic_quadratic_bound(point_data[0],singular),
        'Gaussian_matrix':GAUSSIAN_MATRIX,
        'Gaussian_point_Euler_coordinates':encode(coefficients),
        'Gaussian_point_full_tangent_dimension':tangent_dimension,
        'Gaussian_component_dimension':16,
        'Gaussian_component_general_Poisson_rank':2,
        'T_fixed_data':torus_data(basis,span,fields,weights),
        'certified_intrinsic_component_dimensions':[16,8,8,8,8],
        'exhaustiveness_of_components_not_proved':True,
    }


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    parser.add_argument('--singular',default='Singular')
    args=parser.parse_args()
    result=compute(args.singular)
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: intrinsic fourfold full 56 variables, 128 Jacobi quadrics, '
          'two Borel fixed points, tangents 24/33, quadratic obstructions 14/61, '
          'five full components of dimensions 16,8,8,8,8; '
          'five reduced torus-fixed planes; symplectic-point local dimension at most 18')
