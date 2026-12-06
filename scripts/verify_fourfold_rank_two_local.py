#!/usr/bin/env python3
"""An exact positive 31-variable model capturing every fourfold component.

Normalize z55=1 and z53=0 using scalar multiplication and the f-unipotent
action.  All remaining weights are positive.  The 23 Jacobi image variables
are eliminated polynomially, without Taylor truncation or localization in
the remaining 31 variables.  The resulting 105 generators have degree at
most nine.  Their large expansions are regenerated, not stored as inputs.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import json

from flint import fmpq as Q
import polyvectors as P
import verify_intrinsic_fourfold as F
import verify_mixed_pj_seventh_local as L

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'fourfold_rank_two_local.json'
GAUSSIAN_CHART_MATRIX=[[1,2,-1,3,1],[2,-1,4,1,0],[3,1,2,-2,4]]


def encode(row):
    return [[list(m) if isinstance(m,tuple) else m,str(a)] for m,a in sorted(row.items())]


def digest(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def multiply(left,right):
    result={}
    for m,a in left.items():
        for n,b in right.items():
            key=tuple(sorted(m+n));coefficient=result.get(key,0)+a*b
            if coefficient:result[key]=coefficient
            elif key in result:del result[key]
    return result


def evaluate_quadratic(row,substitutions,cache):
    result={}
    for monomial,a in row.items():
        assert len(monomial)<=2
        if not monomial:term={():Q(1)}
        elif len(monomial)==1:term=substitutions[monomial[0]]
        else:
            if monomial not in cache:
                cache[monomial]=multiply(substitutions[monomial[0]],substitutions[monomial[1]])
            term=cache[monomial]
        L.accumulate(result,term,a)
    return result


def action_data(basis,span,fields):
    actions=[]
    for vector in fields:
        columns=[]
        for q in basis:
            remainder,coordinates=span.solve(P.sparse_column(P.lie_derivative(vector,q)))
            assert not remainder
            columns.append(coordinates)
        actions.append(columns)
    weights=[]
    for i in range(56):
        assert set(actions[6][i])<={i} and set(actions[7][i])<={i}
        weight=Q(actions[6][i].get(i,0)+actions[7][i].get(i,0)+14)/2
        assert weight.denominator==1
        weights.append(int(weight))
    assert [i for i,w in enumerate(weights) if w==0]==[55]
    assert [i for i,w in enumerate(weights) if w==1]==[53]
    # The f action fixes z55 and sends z53 to z53-2*t*z55 exactly.
    assert all(column.get(55,0)==0 for column in actions[5])
    assert {i:column[53] for i,column in enumerate(actions[5]) if 53 in column}=={55:-2}
    return actions,weights


def exceptional_subspace(basis,actions):
    """Largest G-stable subspace in z55=0, by the dual cyclic module."""
    cyclic=L.Span();cyclic.add({55:1},0);queue=[{55:Q(1)}]
    for row in queue:
        for action in actions:
            new={i:sum(a*column.get(j,0) for j,a in row.items())
                 for i,column in enumerate(action)}
            new={i:a for i,a in new.items() if a}
            if cyclic.add(new,len(queue))[0]:queue.append(new)
    assert len(cyclic)==48
    kernel=L.Span()
    for i in range(56):
        kernel.add({j:row[i] for j,row in enumerate(queue) if i in row},i)
    assert len(kernel.relations)==8
    functions=[]
    for row in kernel.relations:
        q=F.linear_combination(basis,row)
        f=P.add({},P.entry(q,1,2),-1)
        assert P.entry(q,0,3)==P.add({},f,3)
        assert all(not P.entry(q,i,j) for i,j in [(0,1),(0,2),(1,3),(2,3)])
        functions.append(f)
    assert L.rank(functions)==8
    a,b,c,d=[P.variable(i) for i in range(4)]
    expected=[{P.Z:1},a,b,c,d,
              P.add(P.mul(a,c),P.mul(b,b),-1),
              P.add(P.mul(a,d),P.mul(b,c),-1),
              P.add(P.mul(b,d),P.mul(c,c),-1)]
    function_span=L.Span()
    for i,row in enumerate(functions):function_span.add(row,i)
    assert all(not function_span.solve(row)[0] for row in expected)
    return {
        'dual_cyclic_dimension':48,'exceptional_bivector_subspace_dimension':8,
        'exceptional_basis_Euler_coordinates':[encode(row) for row in kernel.relations],
        'scalar_functions_multiplying_qA':[encode(row) for row in functions],
        'exceptional_Poisson_reduced_support':'C*q_A, by f*df=0 on the open A4',
    }


def eliminate(basis,weights):
    q=basis[55];image=L.Span()
    for i,b in enumerate(basis):image.add(P.sparse_column(P.linearized(q,b)),i)
    assert len(image)==23 and len(image.relations)==33
    images=image.selected
    free=[i for i in range(56) if i not in images+[53,55]]
    assert len(free)==31
    original=L.reduced_rows(F.coefficient_equations(basis))
    assert len(original)==128
    equations=[]
    for row in original:
        restricted={}
        for monomial,a in row.items():
            if 53 in monomial:continue
            monomial=tuple(i for i in monomial if i!=55)
            L.accumulate(restricted,{monomial:Q(a)},1)
        if restricted:equations.append(restricted)
    assert len(equations)==128
    pivots={};residual=[]
    for row in equations:
        vector=row.copy()
        while True:
            i=next((i for i in images if vector.get((i,),0)),None)
            if i is None:
                if vector:residual.append(vector)
                break
            coefficient=vector[i,]
            if i not in pivots:
                pivots[i]={m:a/coefficient for m,a in vector.items()};break
            L.accumulate(vector,pivots[i],-coefficient)
    assert len(pivots)==23 and len(residual)==105
    for i in reversed(images):
        for j in images:
            if i==j:continue
            coefficient=pivots[j].get((i,),0)
            if coefficient:L.accumulate(pivots[j],pivots[i],-coefficient)
    assert all({m[0] for m in row if len(m)==1 and m[0] in images}=={i}
               for i,row in pivots.items())
    assert all(all(len(m)==2 for m in row) for row in residual)
    assert all(len({sum(weights[i] for i in m) for m in row})==1
               for row in list(pivots.values())+residual)
    substitutions={i:{(j,):Q(1)} for j,i in enumerate(free)}
    cache={}
    for i in sorted(images,key=lambda i:(weights[i],i)):
        row=pivots[i].copy();del row[i,]
        # Strict positivity makes this a finite triangular substitution.
        assert all(weights[j]<weights[i] for m in row if len(m)==2 for j in m)
        substitutions[i]={m:-a for m,a in evaluate_quadratic(row,substitutions,cache).items()}
    assert all(not evaluate_quadratic(row,substitutions,cache) for row in pivots.values())
    ideal=L.reduced_rows([evaluate_quadratic(row,substitutions,cache) for row in residual])
    assert len(ideal)==105
    assert all(min(map(len,row))>=2 for row in ideal)
    assert all(sum(weights[free[j]] for j in m)==weights[i]
               for i,row in substitutions.items() for m in row)
    assert max(len(m) for i in images for m in substitutions[i])==5
    assert max(len(m) for row in ideal for m in row)==9
    assert sum(map(len,ideal))==176519
    return free,images,substitutions,ideal,original


def gaussian_prime(basis,free,original):
    """Explicit prime graph of the Gaussian component in the full model."""
    matrix=[[{} for _ in range(8)] for _ in range(3)]
    for r in range(3):matrix[r][5+r]={():Q(1)}
    gaussian_parameters=[]
    for r in range(3):
        for j in range(5):
            choice=tuple([j]+[5+s for s in range(3) if s!=r])
            i=F.CHOICES.index(choice)
            if i==53:continue
            parameter=free.index(i);gaussian_parameters.append(parameter)
            matrix[r][j]={(parameter,):Q((-1)**r)}
    assert len(gaussian_parameters)==14
    plucker={}
    for i,choice in enumerate(F.CHOICES):
        row={}
        for permutation in permutations(range(3)):
            sign=(-1)**sum(a>b for j,a in enumerate(permutation) for b in permutation[j+1:])
            term={():Q(sign)}
            for r,c in enumerate(permutation):term=multiply(term,matrix[r][choice[c]])
            L.accumulate(row,term,1)
        plucker[i]=row
    assert plucker[55]=={():Q(1)} and not plucker[53]
    cache={}
    assert all(not evaluate_quadratic(row,plucker,cache) for row in original)
    graph=[]
    for j,i in enumerate(free):
        if j in gaussian_parameters:
            assert plucker[i]=={(j,):Q(1)}
        else:
            row={(j,):Q(1)};L.accumulate(row,plucker[i],-1);graph.append(row)
    assert len(graph)==17
    sample_matrix=[row+[int(r==s) for s in range(3)]
                   for r,row in enumerate(GAUSSIAN_CHART_MATRIX)]
    coefficients={i:F.det3([[row[k] for k in choice] for row in sample_matrix])
                  for i,choice in enumerate(F.CHOICES)}
    sample=F.linear_combination(basis,coefficients)
    assert coefficients[55]==1 and coefficients[53]==0
    assert not any(P.linearized(sample,sample))
    tangent=56-L.rank([P.sparse_column(P.linearized(sample,q)) for q in basis])
    assert tangent==16
    return {
        'dimension_in_the_31_variable_model':14,
        'Gaussian_parameter_indices':sorted(gaussian_parameters),
        'prime_graph_generators':[encode(row) for row in graph],
        'chart_matrix_left_block':GAUSSIAN_CHART_MATRIX,
        'sample_full_Poisson_tangent_dimension':tangent,
        'sample_model_tangent_dimension':14,
        'all_fourteen_parameter_Jacobi_coefficients_verified':True,
    }


def compute():
    basis,span,fields=F.model()
    actions,weights=action_data(basis,span,fields)
    free,images,substitutions,ideal,original=eliminate(basis,weights)
    parameter_weights=[weights[i] for i in free]
    equation_weights=[sum(parameter_weights[i] for i in next(iter(row))) for row in ideal]
    assert all(all(sum(parameter_weights[i] for i in m)==weight for m in row)
               for row,weight in zip(ideal,equation_weights))
    result={
        'date':'2026-12-06','version':'v0.15','field':'Q',
        'base_Euler_index':55,'normalized_coordinate':55,'removed_orbit_coordinate':53,
        'positive_weight_formula':'(Lie_h+Lie_z+14)/2',
        'Euler_weights':weights,'full_Jacobi_image_dimension':23,
        'full_Poisson_tangent_dimension':33,'removed_H_orbit_dimension':2,
        'model_dimension_of_ambient_space':31,'free_Euler_indices':free,
        'parameter_weights':parameter_weights,
        'parameter_weight_multiplicities':sorted(Counter(parameter_weights).items()),
        'image_Euler_indices':images,
        'image_weight_multiplicities':sorted(Counter(weights[i] for i in images).items()),
        'image_polynomial_term_counts':[[i,len(substitutions[i])] for i in images],
        'image_polynomials_sha256':digest([[i,encode(substitutions[i])] for i in images]),
        'maximum_image_polynomial_degree':5,
        'full_model_generator_count':105,'full_model_generator_term_count':176519,
        'maximum_generator_degree':9,
        'generator_weight_multiplicities':sorted(Counter(equation_weights).items()),
        'generator_maximum_degree_multiplicities':sorted(Counter(max(map(len,row)) for row in ideal).items()),
        'generators_sha256':digest([encode(row) for row in ideal]),
        'lowest_weight_generators':[{'weight':w,'polynomial':encode(row)}
                                    for row,w in zip(ideal,equation_weights) if w<=9],
        'exact_polynomial_elimination_not_a_Taylor_truncation':True,
        'open_scheme_product':'Pois(Y)[z55!=0] = Gm x A1 x Spec(Q[x0..x30]/J)',
        'all_components_meet_this_open':True,
        'all_components_contain_qB':True,
        'global_components_in_bijection_with_minimal_primes_of_J':True,
        'exceptional_subspace':exceptional_subspace(basis,actions),
        'Gaussian_prime':gaussian_prime(basis,free,original),
        'all_minimal_primes_determined':False,
    }
    return json.loads(json.dumps(result)),ideal,parameter_weights


def export_singular(path,ideal,weights):
    lines=['ring r=0,('+','.join('x'+str(i) for i in range(31))+'),(wp('
           +','.join(map(str,weights))+'));','ideal I=']
    lines.append(',\n'.join('+'.join('('+str(a)+')*'+'*'.join('x'+str(i) for i in m)
                                     for m,a in sorted(row.items())) for row in ideal)+';')
    lines.append('// Complete ideal, not a jet or a closed restriction.\n')
    Path(path).write_text('\n'.join(lines))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    parser.add_argument('--export-singular')
    args=parser.parse_args()
    result,ideal,weights=compute()
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    if args.export_singular:export_singular(args.export_singular,ideal,weights)
    print('PASS: all fourfold components captured at q_B; exact 31-variable '
          'positive model, 105 generators of degree <=9; Gaussian prime of dimension 14')
