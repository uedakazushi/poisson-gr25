#!/usr/bin/env python3
"""Full weight-three obstructions at the fivefold constant point Q000.

All 126 Euler directions are reconstructed.  The 22 weight-one and three
weight-two normal variables are retained.  Exact sparse linear algebra
identifies 49 genuinely new weight-three equations modulo the first three
quadrics: 48 equations linear in the weight-two variables and one pure
cubic.  The pure cubic is not in the quadratic ideal.  An explicit full
126-direction infinitesimal deformation has a second jet but no third jet.
A degree-six augmented minor also excludes this direction from the full
ordinary tangent cone, including after restoring all zero-weight variables.

The geometric claims use the manuscript's graded recursion and the known
integrality of the first quadratic complete intersection.  No component
classification of the full higher-weight Poisson scheme is asserted.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement as cwr
from pathlib import Path
import json
import time
from flint import fmpq, fmpq_mat
import verify_fivefold_constant_strata as C

L,P,V=C.L,C.P,C.V
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_cubic_obstructions.json'
RHO={0:fmpq(2),3:fmpq(-1,2),11:fmpq(1,2),12:fmpq(2),13:fmpq(-1,2),15:fmpq(1)}
K_BASIS=[{0:fmpq(-4),2:fmpq(-2),3:fmpq(1)},
         {0:fmpq(4),1:fmpq(-2),11:fmpq(1)},
         {0:fmpq(-2),1:fmpq(1),2:fmpq(-1),12:fmpq(2),
          13:fmpq(-1,2),15:fmpq(1)}]


def encode(row):
    return [[list(m) if isinstance(m,tuple) else m,str(a)]
            for m,a in sorted(row.items()) if a]


def digest(value):
    return sha256(json.dumps(value,sort_keys=True).encode()).hexdigest()


def primitive_positive(row):
    result=L.primitive(row)
    if result[min(result)]<0:result={m:-a for m,a in result.items()}
    return result


def product(values):
    result=fmpq(1)
    for a in values:result*=a
    return result


def evaluate(row,point):
    return sum((a*product(point.get(i,0) for i in m)
                for m,a in row.items()),fmpq(0))


def multiply_polynomials(left,right):
    result={}
    for m,a in left.items():
        for n,b in right.items():
            L.accumulate(result,{tuple(sorted(m+n)):a*b},1)
    return result


def restrict_to_kernel(row):
    # New variables are a,b,c,y0,y1,y2, in this order.
    forms=[{(j,):basis[i] for j,basis in enumerate(K_BASIS) if i in basis}
           for i in range(22)]+[{(3+j,):fmpq(1)} for j in range(3)]
    result={}
    for m,a in row.items():
        term={():a}
        for i in m:term=multiply_polynomials(term,forms[i])
        L.accumulate(result,term,1)
    return result


def local_basis():
    E,weights,Q,lie=C.chart_model();q=Q[0]
    D=L.Span();coordinates=L.Span()
    for i,b in enumerate(E):
        D.add(P.sparse_column(P.linearized(q,b)),i)
        coordinates.add(P.sparse_column(b),i)
    O=L.Span();orbit=[];normal=[]
    for field in lie:
        remainder,row=coordinates.solve(P.sparse_column(P.lie_derivative(field,q)))
        assert not remainder
        if O.add(row,len(orbit))[0]:orbit.append(row)
    for b in Q[1:]:
        remainder,row=coordinates.solve(P.sparse_column(b));assert not remainder
        assert O.add(row,len(orbit)+len(normal))[0];normal.append(row)
    for row in D.relations:
        if O.add(row,len(orbit)+len(normal))[0]:normal.append(row)
    N1=[row for row in normal if C.C.degree(row,weights)==1]
    N2=[row for row in normal if C.C.degree(row,weights)==2]
    assert (len(E),len(D),len(orbit),len(normal),len(N1),len(N2))==(126,88,10,28,22,3)
    assert all(C.C.degree(row,weights) in (0,1,2) for row in D.relations)
    return E,weights,Q,D,N1,N2


def reconstruct_stage():
    E,weights,Q,D,N1,N2=local_basis()
    B1=[V.combine(row,E) for row in N1]
    b2={};quadratic_rows={}
    for i,j in cwr(range(22),2):
        remainder,rho=D.solve(P.sparse_column(P.linearized(B1[i],B1[j])))
        scalar=fmpq(1,2) if i==j else fmpq(1)
        for key,a in remainder.items():quadratic_rows.setdefault(key,{})[i,j]=a*scalar
        if rho:b2[i,j]={key:-a*scalar for key,a in rho.items()}
    for i,row in enumerate(N2):b2[22+i,]=row
    quadrics=L.reduced_rows(list(quadratic_rows.values()));assert len(quadrics)==3
    cache={}
    for i in range(22):
        for j,w in enumerate(weights):
            if w==2:cache[i,j]=D.solve(P.sparse_column(P.linearized(B1[i],E[j])))
    assert len(cache)==22*45
    f3={};b3={}
    for i in range(22):
        for monomial,row in b2.items():
            m=tuple(sorted((i,)+monomial));remainder={};rho={}
            for j,a in row.items():
                rem,preimage=cache[i,j]
                L.accumulate(remainder,rem,a);L.accumulate(rho,preimage,-a)
            for key,a in remainder.items():L.accumulate(f3.setdefault(key,{}),{m:a},1)
            if rho:L.accumulate(b3.setdefault(m,{}),rho,1)
    keys=sorted(key for key,row in f3.items() if row)
    rows=[f3[key] for key in keys]
    assert len(rows)==108
    assert all(all((len(m)==3 and max(m)<22) or
                   (len(m)==2 and m[0]<22<=m[1]<25) for m in row) for row in rows)
    return {'E':E,'weights':weights,'Q':Q,'D':D,'N1':N1,'N2':N2,
            'quadrics':quadrics,'raw_keys':keys,'raw_rows':rows,'b2':b2,'b3':b3}


def affine_coefficients(rows,point):
    matrix=[];constant=[]
    for row in rows:
        linear=[fmpq(0)]*3;c=fmpq(0)
        for m,a in row.items():
            if len(m)==2:linear[m[1]-22]+=a*point.get(m[0],0)
            else:c+=a*product(point.get(i,0) for i in m)
        matrix.append(linear);constant.append(c)
    return matrix,constant


def compute():
    started=time.monotonic();stage=reconstruct_stage()
    quadrics,rows=stage['quadrics'],stage['raw_rows']
    first_cubics=L.Span();first_generators=[]
    for q in quadrics:
        for i in range(22):
            row={tuple(sorted((i,)+m)):a for m,a in q.items()}
            first_cubics.add(row,len(first_generators));first_generators.append(row)
    assert len(first_cubics)==66
    raw_rank=L.rank(rows);assert raw_rank==59
    combined=L.Span()
    for i,row in enumerate(first_generators+rows):combined.add(row,i)
    assert len(combined)==115
    linear_span=L.Span()
    for i,row in enumerate(rows):linear_span.add({m:a for m,a in row.items() if len(m)==2},i)
    assert len(linear_span)==48
    pure=[];witnesses=[]
    for relation in linear_span.relations:
        row={}
        for i,a in relation.items():L.accumulate(row,rows[i],a)
        assert all(len(m)==3 for m in row)
        remainder,correction=first_cubics.solve(row)
        if remainder:pure.append(remainder);witnesses.append((relation,correction))
    assert pure and L.rank(pure)==1
    cubic=primitive_positive(pure[0]);m=min(cubic);scale=fmpq(cubic[m])/pure[0][m]
    relation={i:scale*a for i,a in witnesses[0][0].items()}
    correction={i:scale*a for i,a in witnesses[0][1].items()}
    restored={}
    for i,a in relation.items():L.accumulate(restored,rows[i],a)
    for i,a in correction.items():L.accumulate(restored,first_generators[i],-a)
    assert restored==cubic and len(cubic)==1780
    assert first_cubics.solve(cubic)[0]==cubic
    selected=linear_span.selected
    generators=[rows[i] for i in selected]
    exact=L.Span()
    for i,row in enumerate(first_generators+generators+[cubic]):exact.add(row,i)
    assert len(exact)==115 and all(not exact.solve(row)[0] for row in rows)
    print('weight3: raw rank 59; new rank 49; bilinear rank 48; one pure cubic',flush=True)

    # The coordinate axis x12 satisfies all first quadrics and the pure cubic,
    # but its affine system is inconsistent.  This is an exact unit witness.
    point={12:fmpq(1)}
    assert not any(evaluate(q,point) for q in quadrics+[cubic])
    matrix,constant=affine_coefficients(generators,point)
    assert fmpq_mat(matrix).rank()==3
    augmented=[row+[c] for row,c in zip(matrix,constant)]
    assert fmpq_mat(augmented).rank()==4
    affine=L.Span()
    order=sorted(range(len(augmented)),key=lambda i:(sum(bool(a) for a in augmented[i]),
                 sum(len(str(a)) for a in augmented[i]),i))
    for i in order:affine.add({j:a for j,a in enumerate(augmented[i]) if a},i)
    rem,unit=affine.solve({3:fmpq(1)});assert not rem
    check=[sum((a*augmented[i][j] for i,a in unit.items()),fmpq(0)) for j in range(4)]
    assert check==[0,0,0,1]
    image=L.Span()
    for i,row in enumerate(matrix):image.add({j:a for j,a in enumerate(row) if a},i)
    pivots=image.selected;assert len(pivots)==3
    determinant=fmpq_mat([matrix[i] for i in pivots]).det();assert determinant
    # These are coefficients of the actual residual F3, so their augmented
    # determinant belongs to its ideal even before any lower equation is used.
    # For all zero-weight parameters it has x-degree six, with regular
    # coefficients at zero.  Its initial ordinary form is therefore the
    # specialization used here.  See the manuscript's tangent-cone proof.
    minor_rows=[11,30,16,34]
    minor_matrix=[augmented[i] for i in minor_rows]
    minor_determinant=fmpq_mat(minor_matrix).det()
    assert minor_determinant==fmpq(-58,3)
    rho_matrix,rho_constant=affine_coefficients(generators,RHO)
    reduced,rank=fmpq_mat([row+[c] for row,c in zip(rho_matrix,rho_constant)]).rref()
    rho_rows=[[str(reduced[i,j]) for j in range(4)] for i in range(rank)]
    assert rank==2 and rho_rows==[['0','1','0','0'],['0','0','1','0']]
    # Determine the kernel of the y0 column independently from all 48 rows.
    y0_map=L.Span()
    for j in range(22):
        y0_map.add({i:row[(j,22)] for i,row in enumerate(generators)
                    if (j,22) in row},j)
    assert len(y0_map)==19 and L.rank(K_BASIS)==3
    restricted=[restrict_to_kernel(row) for row in generators]
    expected=[{(i,j):fmpq(1)} for i in range(3) for j in (4,5)]
    assert L.reduced_rows(restricted)==expected
    assert not any(restrict_to_kernel(q) for q in quadrics+[cubic])
    eta=stage['N1'][12]
    assert eta=={32:fmpq(1),48:fmpq(1),55:fmpq(-1,2),83:fmpq(-1),97:fmpq(1)}
    second=stage['b2'][12,12]
    eta_bivector=V.combine(eta,stage['E']);second_bivector=V.combine(second,stage['E'])
    second_identity=P.badd(P.linearized(stage['Q'][0],second_bivector),
                          P.linearized(eta_bivector,eta_bivector),fmpq(1,2))
    assert not any(second_identity)
    print('x12: first quadrics and pure cubic vanish, but affine system generates 1',flush=True)

    certificate={
      'version':'v0.24','date':'2026-12-07','field':'Q','base_parameters':[0,0,0],
      'all_Euler_directions':126,'Jacobi_image_dimension':88,'orbit_dimension':10,
      'normal_weight_one_dimension':22,'normal_weight_two_dimension':3,
      'normal_weight_one_basis_sha256':digest([encode(row) for row in stage['N1']]),
      'normal_weight_two_basis':[encode(row) for row in stage['N2']],
      'quadrics_sha256':digest([encode(row) for row in quadrics]),
      'quadratic_cubic_multiple_rank':66,'raw_coefficient_count':len(rows),
      'raw_weight_three_rank':raw_rank,'new_weight_three_rank':49,
      'bilinear_coefficient_rank':48,'pure_cubic_quotient_dimension':1,
      'raw_weight_three_keys':[[i,list(m)] for i,m in stage['raw_keys']],
      'raw_weight_three_sha256':digest([encode(row) for row in rows]),
      'selected_48_rows':selected,'pure_cubic_sha256':digest(encode(cubic)),
      'pure_cubic_term_count':len(cubic),'pure_cubic_first_term':encode(cubic)[:1],
      'pure_cubic_raw_row_combination':encode(relation),
      'pure_cubic_subtracted_quadratic_multiples':encode(correction),
      'all_raw_equations_generated_by_quadrics_48_affine_and_cubic':True,
      'second_correction_sha256':digest([[list(m),encode(row)] for m,row in sorted(stage['b2'].items())]),
      'third_correction_sha256':digest([[list(m),encode(row)] for m,row in sorted(stage['b3'].items())]),
      'pure_cubic_nonzero_mod_first_quadrics':True,
      'necessary_base_complete_intersection_degrees':[2,2,2,3],
      'necessary_base_complete_intersection_dimension':18,
      'necessary_base_complete_intersection_degree':24,
      'necessary_base_Hilbert_series':'(1-t^2)^3*(1-t^3)/(1-t)^22',
      'necessary_base_integrality_not_claimed':True,
      'full_rank_open_pivot_rows_in_48':pivots,
      'full_rank_open_pivot_determinant_at_x12':str(determinant),
      'full_rank_open_base_presentation':'first 3 quadrics, pure cubic, 45 augmented 4x4 minors; pivot 3x3 minor inverted',
      'inconsistent_point':encode(point),'inconsistent_point_first_quadrics_and_pure_cubic_zero':True,
      'inconsistent_point_affine_rank':3,'inconsistent_point_augmented_rank':4,
      'inconsistent_point_unit_combination_in_48_rows':encode(unit),
      'inconsistent_point_rows_used':[[i,[str(a) for a in augmented[i]]] for i in sorted(unit)],
      'augmented_minor_rows_in_48':minor_rows,
      'augmented_minor_raw_coefficient_keys':[[stage['raw_keys'][selected[i]][0],
          list(stage['raw_keys'][selected[i]][1])] for i in minor_rows],
      'augmented_minor_matrix_at_x12':[[str(a) for a in row] for row in minor_matrix],
      'augmented_minor_determinant_at_x12':str(minor_determinant),
      'augmented_minor_x_degree':6,
      'full_ordinary_tangent_cone_exclusion_uses_zero_weight_regular_grading_proof':True,
      'obstructed_first_order_Euler_direction':encode(eta),
      'obstructed_direction_second_order_correction':encode(second),
      'second_order_Jacobi_identity_checked':True,
      'third_order_obstruction_all_126_directions_uses_grading_proof':True,
      'common_radical_direction':encode(RHO),'common_radical_affine_system_rref':rho_rows,
      'kernel_of_y0_column_dimension':3,'kernel_of_y0_column_basis':[encode(row) for row in K_BASIS],
      'kernel_restriction_variables':['a','b','c','y0','y1','y2'],
      'kernel_restriction_quadrics_and_pure_cubic_zero':True,
      'kernel_restriction_ideal_rref':[encode(row) for row in expected],
      'kernel_restriction_ideal':'(a,b,c)*(y1,y2)',
      'kernel_restriction_reduced_components_dimensions':[4,3],
      'kernel_restriction_component_intersection_dimension':1,
      'full_local_dimension_upper_bound':31,
      'full_local_dimension_bound_uses_lifted_pure_cubic_and_full_quadratic_scheme_proof':True,
      'full_higher_weight_local_components_not_classified':True}
    print('completed in %.2fs'%(time.monotonic()-started),flush=True)
    stage['pure_cubic']=cubic
    return certificate,stage


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--dump-stage',metavar='PATH',help='optional expanded scratch model; not needed for verification')
    args=parser.parse_args();result,stage=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    if args.dump_stage:
        Path(args.dump_stage).write_text(json.dumps({
          'quadrics':[encode(row) for row in stage['quadrics']],
          'raw_weight_three':[encode(row) for row in stage['raw_rows']],
          'pure_cubic':encode(stage['pure_cubic']),
          'b2':[[list(m),encode(row)] for m,row in sorted(stage['b2'].items())],
          'b3':[[list(m),encode(row)] for m,row in sorted(stage['b3'].items())]},separators=(',',':'))+'\n')
    print('PASS: full weight-three stage, 48 affine equations plus one cubic, and full tangent-cone exclusion witness.')
