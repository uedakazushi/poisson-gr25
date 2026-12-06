#!/usr/bin/env python3
"""Fourfold residual models and a non-Gaussian rank-two component.

All polynomial calculations use Q.  The main new component is the saturation
of span(Theta46,...,Theta55).  At the displayed point its full transverse
Artin quotient has Hilbert function (1,3,1), proving that the saturation is
an eleven-dimensional component.  This does not assert a product structure
for the full local ring, or that these are all components.

The optional exports regenerate the full Gaussian-deviation model and the
full rank-at-most-two model; neither model is a Taylor truncation.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
import json

import verify_fourfold_rank_two_local as G

F,L,P,Q=G.F,G.L,G.P,G.Q
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'fourfold_residual.json'
LINEAR_INDICES=list(range(46,56))


def pfaffian(left,right=None):
    """Pf(left), or the mixed coefficient of Pf(left+t*right)."""
    result={}
    for a,b,c,d,sign in [(0,1,2,3,1),(0,2,1,3,-1),(0,3,1,2,1)]:
        other=left if right is None else right
        L.accumulate(result,P.mul(P.entry(left,a,b),P.entry(other,c,d)),sign)
        if right is not None:
            L.accumulate(result,P.mul(P.entry(right,a,b),P.entry(left,c,d)),sign)
    return result


def pfaffian_equations(basis):
    equations={}
    for i,j in combinations_with_replacement(range(len(basis)),2):
        row=pfaffian(basis[i],None if i==j else basis[j])
        for monomial,a in row.items():equations.setdefault(monomial,{})[i,j]=a
    return L.reduced_rows(list(equations.values()))


def gaussian_graph(free):
    """Graph of the same [A|I3] Gaussian chart, in any admissible free set."""
    matrix=[[{} for _ in range(8)] for _ in range(3)]
    for r in range(3):matrix[r][5+r]={():Q(1)}
    parameters=[]
    for r in range(3):
        for j in range(5):
            choice=tuple([j]+[5+s for s in range(3) if s!=r])
            i=F.CHOICES.index(choice)
            if i==53:continue
            parameter=free.index(i);parameters.append(parameter)
            matrix[r][j]={(parameter,):Q((-1)**r)}
    plucker={}
    for i,choice in enumerate(F.CHOICES):
        row={}
        for permutation in permutations(range(3)):
            sign=(-1)**sum(a>b for k,a in enumerate(permutation) for b in permutation[k+1:])
            term={():Q(sign)}
            for r,c in enumerate(permutation):term=G.multiply(term,matrix[r][choice[c]])
            L.accumulate(row,term,1)
        plucker[i]=row
    assert plucker[55]=={():Q(1)} and not plucker[53]
    graph={}
    for j,i in enumerate(free):
        if j in parameters:assert plucker[i]=={(j,):Q(1)}
        else:graph[j]=plucker[i]
    return sorted(parameters),graph,plucker


def finite_model(basis,weights,original):
    """Full positive-weight elimination, followed by the Gaussian shift."""
    equations=[]
    for row in original:
        restricted={}
        for monomial,a in row.items():
            if 53 in monomial:continue
            monomial=tuple(i for i in monomial if i!=55)
            L.accumulate(restricted,{monomial:Q(a)},1)
        if restricted:equations.append(restricted)
    linear=L.Span()
    for i in range(56):
        linear.add({j:row[i,] for j,row in enumerate(equations) if row.get((i,),0)},i)
    images=linear.selected
    free=[i for i in range(56) if i not in images+[53,55]]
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
    for i in reversed(images):
        for j in images:
            if i!=j and pivots[j].get((i,),0):
                L.accumulate(pivots[j],pivots[i],-pivots[j][i,])
    gaussian,graph,plucker=gaussian_graph(free)
    substitutions={i:{(j,):Q(1)} for j,i in enumerate(free)}
    for j,row in graph.items():L.accumulate(substitutions[free[j]],row,1)
    cache={}
    for i in sorted(images,key=lambda i:(weights[i],i)):
        row=pivots[i].copy();del row[i,]
        assert all(weights[j]<weights[i] for m in row if len(m)==2 for j in m)
        substitutions[i]={m:-a for m,a in G.evaluate_quadratic(row,substitutions,cache).items()}
    assert all(not G.evaluate_quadratic(row,substitutions,cache) for row in pivots.values())
    ideal=L.reduced_rows([G.evaluate_quadratic(row,substitutions,cache) for row in residual])
    ideal=[row for row in ideal if row]
    normal=sorted(graph)
    assert all(any(i in normal for i in monomial) for row in ideal for monomial in row)
    assert all(not G.evaluate_quadratic(row,plucker,{}) for row in original)
    parameter_weights=[weights[i] for i in free]
    equation_weights=[sum(parameter_weights[i] for i in next(iter(row))) for row in ideal]
    assert all(all(sum(parameter_weights[i] for i in m)==w for m in row)
               for row,w in zip(ideal,equation_weights))
    summary={
        'original_quadratic_span_dimension':len(original),
        'linear_image_dimension':len(images),'free_Euler_indices':free,
        'image_Euler_indices':images,'parameter_weights':parameter_weights,
        'Gaussian_parameter_indices':gaussian,'normal_parameter_indices':normal,
        'Gaussian_graph_values':[[j,G.encode(row)] for j,row in graph.items()],
        'generator_count':len(ideal),'generator_term_count':sum(map(len,ideal)),
        'maximum_generator_degree':max(len(m) for row in ideal for m in row),
        'normal_degree_term_counts':sorted(Counter(sum(i in normal for i in m)
                                                 for row in ideal for m in row).items()),
        'generator_weight_multiplicities':sorted(Counter(equation_weights).items()),
        'generators_sha256':G.digest([G.encode(row) for row in ideal]),
        'image_substitutions_sha256':G.digest([[i,G.encode(substitutions[i])] for i in images]),
    }
    return summary,ideal,substitutions


def new_component(basis,span,fields):
    # All global bivectors divisible by d/da and invariant under d/da.
    conditions=L.Span()
    for i,bivector in enumerate(basis):
        column={('w',p,m):a for p,row in enumerate(bivector) for m,a in row.items()
                if P.pairs[p][0]!=0}
        column.update({('d',p,m):a for p,row in enumerate(bivector)
                       for m,a in P.diff(row,0).items()})
        conditions.add(column,i)
    assert conditions.relations==[{i:1} for i in LINEAR_INDICES]
    linear=[basis[i] for i in LINEAR_INDICES]
    assert all(not any(P.linearized(a,b)) for a in linear for b in linear)
    assert all(not pfaffian(a,b) for a in linear for b in linear)
    linear_span=L.Span()
    for i in LINEAR_INDICES:linear_span.add(P.sparse_column(basis[i]),i)
    parabolic_indices=[0,1,2,3,4,6,7]
    assert all(not linear_span.solve(P.sparse_column(P.lie_derivative(fields[j],basis[i])))[0]
               for i in LINEAR_INDICES for j in parabolic_indices)
    point={i:Q(1) for i in LINEAR_INDICES}
    q=F.linear_combination(basis,point)
    image=L.Span()
    for i,bivector in enumerate(basis):
        image.add(P.sparse_column(P.linearized(q,bivector)),i)
    assert len(image)==42 and len(image.relations)==14
    orbit=L.Span()
    for j,field in enumerate(fields):orbit.add(P.sparse_column(P.lie_derivative(field,q)),j)
    assert len(orbit)==7 and orbit.relations==[{0:1}]
    family=L.Span()
    for i in LINEAR_INDICES:family.add({i:Q(1)},i)
    extra=[]
    for j,field in enumerate(fields):
        remainder,row=span.solve(P.sparse_column(P.lie_derivative(field,q)))
        assert not remainder
        if family.add(row,56+j)[0]:extra.append([j,row])
    assert len(family)==11 and [j for j,_ in extra]==[5]
    normal=[]
    for j,row in enumerate(image.relations):
        if family.add(row,100+j)[0]:normal.append(row)
    assert len(normal)==3
    normal_bivectors=[F.linear_combination(basis,row) for row in normal]
    obstructions={}
    for i,j in combinations_with_replacement(range(3),2):
        remainder,_=image.solve(P.sparse_column(P.linearized(normal_bivectors[i],normal_bivectors[j])))
        for m,a in remainder.items():obstructions.setdefault(m,{})[i,j]=a/Q(2 if i==j else 1)
    quadrics=L.reduced_rows(list(obstructions.values()))
    expected=[{(0,0):1,(2,2):-1},{(0,1):1,(2,2):2},{(0,2):1,(2,2):-1},
              {(1,1):1,(2,2):-4},{(1,2):1,(2,2):-2}]
    assert quadrics==expected
    # The five independent quadrics span codimension one in Sym^2(C^3).
    # Their degree-three multiples span all ten cubic monomials.
    cubics=[]
    for row in quadrics:
        for i in range(3):cubics.append({tuple(sorted(m+(i,))):a for m,a in row.items()})
    assert L.rank(cubics)==10
    # Multiplication on m/m^2 -> m^2 is a nondegenerate symmetric form.
    multiplication=[[1,-2,1],[-2,4,2],[1,2,1]]
    assert F.det3(multiplication)==-16
    # The common constant vector factor is recoverable uniquely at q.
    common=L.Span()
    for ell in range(4):
        column={}
        for j,(a,b,c) in enumerate(combinations(range(4),3)):
            row={}
            for i,p,r,s in [(a,b,c,1),(b,a,c,-1),(c,a,b,1)]:
                if ell==i:L.accumulate(row,P.entry(q,p,r),s)
            for m,value in row.items():column[j,m]=value
        common.add(column,ell)
    assert common.relations==[{0:1}]
    # A single Grassmann-Plucker relation separates q from the Gaussian cone.
    non_gaussian=point[46]*point[51]-point[47]*point[50]+point[48]*point[49]
    assert non_gaussian==1
    # A four-parameter affine slice has a dominant G-saturation in C_11.
    dominant=L.Span()
    for j,field in enumerate(fields):dominant.add(P.sparse_column(P.lie_derivative(field,q)),j)
    four_parameters=[]
    for i in LINEAR_INDICES:
        if dominant.add(P.sparse_column(basis[i]),i)[0]:four_parameters.append(i)
    assert len(dominant)==11 and len(four_parameters)==4
    return {
        'linear_Poisson_space_Euler_indices':LINEAR_INDICES,
        'linear_space_dimension':10,'parabolic_Lie_indices':parabolic_indices,
        'component_dimension':11,'general_Poisson_rank':2,
        'sample_Euler_coefficients':G.encode(point),
        'sample_full_Jacobi_image_dimension':42,'sample_full_tangent_dimension':14,
        'sample_G_orbit_dimension':7,'sample_G_stabilizer_Lie_coordinates':[[0,'1']],
        'family_and_G_differential_rank':11,
        'extra_family_tangent':[[j,G.encode(row)] for j,row in extra],
        'normal_Euler_coordinates':[G.encode(row) for row in normal],
        'full_image_Euler_indices':image.selected,
        'normal_quadratic_obstructions':[G.encode(row) for row in quadrics],
        'cubic_multiple_rank':10,'transverse_Hilbert_function':[1,3,1],
        'transverse_Artin_length':5,'transverse_socle_pairing_determinant':-16,
        'common_constant_factor_kernel':[[0,'1']],
        'non_Gaussian_Plucker_value':str(non_gaussian),
        'dominant_four_parameter_Euler_indices':four_parameters,
        'generic_multiplicity':5,
        'full_completed_local_product':'not asserted',
    }


def generic_tangent(jacobi):
    """Polynomial kernel and obstruction relations on a dominant family."""
    # q=a0*Theta46+...+a3*Theta49+Theta50+...+Theta55.
    # The ten L directions are already in the kernel identically.
    columns=[{} for _ in range(46)]
    for k,row in enumerate(jacobi):
        for (i,j),a in row.items():
            for first,second in [(i,j),(j,i)]:
                if first<46 and second>=46:
                    monomial=(second-46,) if second<50 else ()
                    L.accumulate(columns[first],{(k,monomial):Q(a)},1)
    monomials=[()]+[(i,) for i in range(4)]
    labels=[(i,m) for i in range(46) for m in monomials]
    equations=L.Span()
    for j,(i,m) in enumerate(labels):
        equations.add({(k,tuple(sorted(n+m))):a for (k,n),a in columns[i].items()},j)
    evaluations=L.Span();witnesses=[]
    for row in equations.relations:
        evaluation={}
        for j,a in row.items():L.accumulate(evaluation,{labels[j][0]:a},1)
        if evaluations.add(evaluation,len(witnesses))[0]:
            witnesses.append({labels[j]:a for j,a in row.items()})
    assert len(evaluations)==4 and len(witnesses)==4
    for witness in witnesses:
        check={}
        for (i,m),a in witness.items():
            for (k,n),b in columns[i].items():
                L.accumulate(check,{(k,tuple(sorted(m+n))):a*b},1)
        assert not check
    # The first three kernels are the three displayed normal vectors at 1.
    normal=[]
    for witness in witnesses[:3]:
        row={i:{} for i in range(56)}
        for (i,m),a in witness.items():row[i][m]=a
        normal.append(row)
    obstruction_columns=[]
    for i,j in combinations_with_replacement(range(3),2):
        column={}
        for k,row in enumerate(jacobi):
            value={}
            for (a,b),coefficient in row.items():
                L.accumulate(value,G.multiply(normal[i][a],normal[j][b]),coefficient)
                if i!=j:
                    L.accumulate(value,G.multiply(normal[j][a],normal[i][b]),coefficient)
            for m,a in value.items():column[k,m]=a
        obstruction_columns.append(column)
    degree_two=[m for d in range(3) for m in combinations_with_replacement(range(4),d)]
    labels2=[('M',i,m) for i in range(46) for m in degree_two]
    labels2 += [('O',i,m) for i in range(6) for m in monomials]
    relations=L.Span();witness=None
    for j,(kind,i,m) in enumerate(labels2):
        column=columns[i] if kind=='M' else obstruction_columns[i]
        independent,row=relations.add({(k,tuple(sorted(n+m))):a for (k,n),a in column.items()},j)
        if independent:continue
        coefficients={}
        for k,a in row.items():
            typ,index,monomial=labels2[k]
            if typ=='O':L.accumulate(coefficients,{(index,monomial):a},1)
        if coefficients:
            witness={labels2[k]:a for k,a in row.items()};break
    assert witness is not None
    expected_coefficients={(0,(3,)):1,(1,(0,)):-2,(2,()):1,
                           (3,(1,)):4,(4,(2,)):2,(5,()):1}
    assert {(i,m):a for (kind,i,m),a in witness.items() if kind=='O'}==expected_coefficients
    check={}
    for (kind,i,m),a in witness.items():
        column=columns[i] if kind=='M' else obstruction_columns[i]
        for (k,n),b in column.items():L.accumulate(check,{(k,tuple(sorted(m+n))):a*b},1)
    assert not check
    return {
        'dominant_family':'a0*Theta46+a1*Theta47+a2*Theta48+a3*Theta49+sum(Theta50,...,Theta55)',
        'extra_polynomial_kernel_vectors':[
            [[i,list(m),str(a)] for (i,m),a in sorted(witness.items())] for witness in witnesses],
        'kernel_evaluation_rank_mod_L_at_all_ones':4,
        'generic_full_tangent_dimension':14,
        'generic_nonreduced':True,
        'normal_quadratic_relation_with_Jacobi_image':[
            [kind,i,list(m),str(a)] for (kind,i,m),a in sorted(witness.items())],
        'normal_quadratic_relation_coefficients':[
            [i,list(m),str(a)] for (i,m),a in sorted(expected_coefficients.items())],
        'generic_normal_quadratic_rank':5,
        'generic_transverse_Hilbert_function':[1,3,1],
        'generic_multiplicity':5,
        'generic_socle_pairing':[['a3','-2*a0','1'],['-2*a0','4*a1','2*a2'],['1','2*a2','1']],
    }


def compute():
    basis,span,fields=F.model();_,weights=G.action_data(basis,span,fields)
    jacobi=L.reduced_rows(F.coefficient_equations(basis))
    pfaffians=pfaffian_equations(basis)
    combined=L.reduced_rows(jacobi+pfaffians)
    assert (len(jacobi),len(pfaffians),len(combined))==(128,85,213)
    full,full_ideal,_=finite_model(basis,weights,jacobi)
    rank_two,rank_two_ideal,_=finite_model(basis,weights,combined)
    assert (len(full['free_Euler_indices']),full['generator_count'],
            full['generator_term_count'],full['maximum_generator_degree'])==(31,105,123693,8)
    assert (len(rank_two['free_Euler_indices']),rank_two['generator_count'],
            rank_two['generator_term_count'],rank_two['maximum_generator_degree'])==(23,164,82007,9)
    assert full['Gaussian_graph_values'][full['normal_parameter_indices'].index(19)]==[19,[[[21,30],'1']]]
    component=new_component(basis,span,fields)
    generic=generic_tangent(jacobi)
    for witness,normal in zip(generic['extra_polynomial_kernel_vectors'][:3],
                              component['normal_Euler_coordinates']):
        evaluation={}
        for i,m,a in witness:L.accumulate(evaluation,{i:Q(a)},1)
        assert evaluation=={i:Q(a) for i,a in normal}
    result={
        'date':'2026-12-06','version':'v0.16','field':'Q',
        'new_rank_two_component':component,
        'generic_tangent_on_the_new_component':generic,
        'full_model_in_Gaussian_deviations':full,
        'full_rank_at_most_two_model':rank_two,
        'Pfaffian_at_origin_in_normalized_chart':'z42-z44*z54 = normal_parameter_19',
        'Pfaffian_open_captures':'every generically rank-four full component',
        'exhaustiveness':'not proved; neither residual model has been minimally prime-decomposed',
    }
    return json.loads(json.dumps(result)),full_ideal,rank_two_ideal


def export_singular(path,summary,ideal):
    n=len(summary['free_Euler_indices']);weights=summary['parameter_weights']
    def polynomial(row):
        return '+'.join('('+str(a)+')'+''.join('*x'+str(i) for i in m)
                        for m,a in sorted(row.items())) or '0'
    text='// Exact full ideal; Gaussian component is the coordinate ideal P.\n'
    text+='ring r=0,('+','.join('x'+str(i) for i in range(n))+'),wp('+','.join(map(str,weights))+');\n'
    text+='ideal J='+',\n'.join(polynomial(row) for row in ideal)+';\n'
    text+='ideal P='+','.join('x'+str(i) for i in summary['normal_parameter_indices'])+';\n'
    Path(path).write_text(text)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--export-full')
    parser.add_argument('--export-rank-two')
    args=parser.parse_args()
    result,full,rank_two=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    if args.export_full:export_singular(args.export_full,result['full_model_in_Gaussian_deviations'],full)
    if args.export_rank_two:export_singular(args.export_rank_two,result['full_rank_at_most_two_model'],rank_two)
    print('PASS: fourfold C11, full transverse length 5, and exact 31/23-variable residual models')


if __name__=='__main__':main()
