#!/usr/bin/env python3
"""Global syzygies and quartic/quintic compatibility of the Q000 cubic model.

The rational syzygies are defined by a 753-by-753 inverse, not by lifting a
modular kernel. Exact restriction to K proves that this inverse defines the
full 303-dimensional space of linear syzygies. The previously verified
identities B_l M=l^2 I produce quadratic syzygies P_l=l^2 I-M B_l.
Two recorded nonzero minors are reconstructed modulo 32003. Their nonzero
values give characteristic-zero lower bounds; the matching upper bounds and
the passage to the full syzygy module are proved in the manuscript.

The certificate contains only indices of two selected minors, not expanded
rational polynomials. No scratch cache, Singular, or numerical rank is used.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
from pathlib import Path
import json
from flint import fmpq, nmod_mat
import verify_fivefold_cubic_obstructions as C
import verify_fivefold_linear_cover as L

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_global_syzygies.json'
PRIME=32003
WITNESS_KEYS=('linear_syzygy_product_indices','quadratic_syzygy_rows',
              'degree_three_module_coordinates','degree_three_minor_determinant',
              'quartic_minor_generator_indices','quartic_minor_monomial_indices',
              'quartic_minor_determinant')


def residue(a):
    a=fmpq(a)
    den=int(a.denominator)%PRIME
    assert den
    return int(a.numerator)%PRIME*pow(den,-1,PRIME)%PRIME


def compute(witness):
    source,stage=C.compute()
    assert source==json.loads((ROOT/'certificates/fivefold_cubic_obstructions.json').read_text())
    previous=json.loads((ROOT/'certificates/fivefold_linear_cover.json').read_text())
    generators=[stage['raw_rows'][i] for i in source['selected_48_rows']]
    rows=[{(m[1]-22,m[0]):a for m,a in row.items() if len(m)==2} for row in generators]
    constants=[{m:a for m,a in row.items() if len(m)==3} for row in generators]
    assert L.digest([C.encode(row) for row in rows])==previous['M_coefficients_sha256']
    assert L.digest([C.encode(row) for row in constants])==previous['c_coefficients_sha256']
    for row in rows:
        assert all(sum((a*k.get(h,0) for (j,h),a in row.items() if j==0),fmpq(0))==0
                   for k in C.K_BASIS)
    assert not any(C.restrict_to_kernel(c) for c in constants)
    assert C.L.rank(stage['quadrics'])==3
    for row in constants+stage['quadrics']+[stage['pure_cubic']]:
        for a in row.values():residue(a)
    forms=L.linear_forms()
    for ell in forms.values():
        assert all(sum((a*k.get(h,0) for h,a in ell.items()),fmpq(0))==0 for k in C.K_BASIS)

    mon2=list(combinations_with_replacement(range(22),2)); index2={m:i for i,m in enumerate(mon2)}
    columns=[]
    for row in rows:
        for h in range(22):
            columns.append({253*j+index2[tuple(sorted((h,k)))]:residue(a) for (j,k),a in row.items()})
    selected=previous['chosen_original_generator_columns']; selected_coordinates=previous['chosen_module_coordinates']
    assert len(selected)==len(selected_coordinates)==753
    square=nmod_mat([[columns[j].get(i,0) for j in selected] for i in selected_coordinates],PRIME)
    assert int(square.det())==previous['chosen_minor_nonzero_residue']!=0
    free=[j for j in range(1056) if j not in set(selected)]; assert len(free)==303
    solution=square.solve(nmod_mat([[columns[j].get(i,0) for j in free] for i in selected_coordinates],PRIME))
    syzygies=[[0]*303 for _ in range(1056)]
    for k,j in enumerate(free):syzygies[j][k]=1
    for k,j in enumerate(selected):
        for h in range(303):syzygies[j][h]=(-int(solution[k,h]))%PRIME
    # The exact rational assertion follows from rank(mu_2)=753 and the
    # invertibility of the same selected coordinate restriction. This modular
    # multiplication is only a consistency check, not a rational upper bound.
    entire=nmod_mat([[columns[j].get(i,0) for j in range(1056)] for i in range(759)],PRIME)
    assert entire*nmod_mat(syzygies,PRIME)==nmod_mat(759,303,PRIME)
    del entire,solution

    # The 1081 square minor shows that all 303 quartics are independent modulo
    # (q0,q1,q2,p)_4. The latter space has dimension at most 781-3=778, by the
    # three independent degree-four Koszul relations among the quadrics.
    mon4=list(combinations_with_replacement(range(22),4))
    coords4=witness['quartic_minor_monomial_indices']; gen4=witness['quartic_minor_generator_indices']
    assert len(coords4)==len(gen4)==1081 and len(set(coords4))==len(set(gen4))==1081
    local4={mon4[j]:i for i,j in enumerate(coords4)}
    cubic_products=nmod_mat(1081,1056,PRIME)
    for i,c in enumerate(constants):
        for h in range(22):
            for m,a in c.items():
                target=local4.get(tuple(sorted(m+(h,))))
                if target is not None:cubic_products[target,22*i+h]=residue(a)
    quartics=cubic_products*nmod_mat(syzygies,PRIME); del cubic_products
    lower=nmod_mat(1081,781,PRIME); column=0
    for q in stage['quadrics']:
        for mm in mon2:
            for m,a in q.items():
                target=local4.get(tuple(sorted(m+mm)))
                if target is not None:lower[target,column]=lower[target,column]+residue(a)
            column+=1
    for h in range(22):
        for m,a in stage['pure_cubic'].items():
            target=local4.get(tuple(sorted(m+(h,))))
            if target is not None:lower[target,column]=residue(a)
        column+=1
    quartic_minor=nmod_mat([[lower[i,j] if j<781 else quartics[i,j-781] for i in range(1081)] for j in gen4],PRIME)
    quartic_det=int(quartic_minor.det())
    assert quartic_det==witness['quartic_minor_determinant']!=0
    del quartic_minor,lower,quartics

    # Row reduction merely changes the modular basis of the already defined
    # rational syzygy space. It is used to keep the selected minor sparse.
    order=[22*i+h for h in range(22) for i in range(48)]
    echelon,rank=nmod_mat([[syzygies[j][k] for j in order] for k in range(303)],PRIME).rref()
    assert rank==303
    linear=[{order[j]:int(echelon[i,j]) for j in range(1056) if echelon[i,j]} for i in range(303)]
    del echelon,syzygies
    chosen_P=witness['quadratic_syzygy_rows']; assert len(chosen_P)==103 and len({tuple(a) for a in chosen_P})==103
    used_labels=sorted({a for a,_ in chosen_P}); target_rows=[]
    for label in used_labels:
        ell2=L.square(forms[label])
        for j in range(3):target_rows.append({253*j+index2[m]:residue(a) for m,a in ell2.items()})
    numerator=square.solve(nmod_mat([[row.get(i,0) for row in target_rows] for i in selected_coordinates],PRIME))
    B={label:[[[0]*22 for _ in range(48)] for _ in range(3)] for label in used_labels}
    for k,label in enumerate(used_labels):
        for j in range(3):
            for h,source_index in enumerate(selected):
                input_row,variable=divmod(source_index,22)
                B[label][j][input_row][variable]=int(numerator[h,3*k+j])
    del numerator,square,columns
    M=[[[0]*22 for _ in range(3)] for _ in range(48)]
    for i,row in enumerate(rows):
        for (j,h),a in row.items():M[i][j][h]=residue(a)
    for label in used_labels:
        # Recheck each B_l M=l^2 I modulo p, while its rational validity follows
        # from the exact image description of mu_2 used in the linear-cover proof.
        ell2={m:residue(a) for m,a in L.square(forms[label]).items()}
        for i in range(3):
            for j in range(3):
                for h,k in mon2:
                    actual=sum(B[label][i][r][h]*M[r][j][k]+(B[label][i][r][k]*M[r][j][h] if h!=k else 0) for r in range(48))%PRIME
                    assert actual==(ell2.get((h,k),0) if i==j else 0)

    products=witness['linear_syzygy_product_indices']; coordinates=witness['degree_three_module_coordinates']
    assert len(products)==5979 and len(set(products))==5979
    assert len(coordinates)==6082 and len(set(coordinates))==6082
    position={coordinate:i for i,coordinate in enumerate(coordinates)}
    minor=nmod_mat(6082,6082,PRIME)
    for i,source_index in enumerate(products):
        j,h=divmod(source_index,22); assert 0<=j<303
        for source_index,a in linear[j].items():
            row,k=divmod(source_index,22)
            target=position.get(48*index2[tuple(sorted((h,k)))]+row)
            if target is not None:minor[i,target]=a
    for i,(label,row) in enumerate(chosen_P,5979):
        assert 0<=row<48
        ell2={m:residue(a) for m,a in L.square(forms[label]).items()}
        for j,coordinate in enumerate(coordinates):
            mm,column=divmod(coordinate,48); h,k=mon2[mm]
            a=(ell2.get((h,k),0) if row==column else 0)
            a-=sum(M[row][v][h]*B[label][v][column][k]+(M[row][v][k]*B[label][v][column][h] if h!=k else 0) for v in range(3))
            minor[i,j]=a%PRIME
    determinant=int(minor.det()); assert determinant==witness['degree_three_minor_determinant']!=0
    return {'date':'2026-12-08','version':'v0.34','field':'Q',
       'source_certificates':['fivefold_cubic_obstructions.json','fivefold_linear_cover.json'],
       'M_shape':[48,3],'linear_syzygy_count':303,
       'linear_syzygies_defined_by_exact_rational_inverse':True,
       'rational_kernel_dimension_degree_three':48*253-(3*2024-10),
       'exact_upper_bound_uses_N_degree_three_equals_Sym3_K_dual':True,
       'selected_quadratic_syzygy_count':103,
       'quadratic_syzygy_formula':'P_l=l^2*I48-M*B_l',
       'auxiliary_prime_for_nonzero_minors':PRIME,
       'degree_three_minor_size':6082,'quartic_minor_size':1081,
       'all_input_denominators_prime_to_auxiliary_prime':True,
       'quartics_independent_mod_q_and_p_over_Q':303,
       'degree_four_part_of_q_p_dimension':778,
       'syzygy_generator_internal_degrees':[2,3],
       'whole_syzygy_generation_uses_Tor_vanishing_proof':True,
       'global_compatibility_generator_counts_by_degree':{'2':3,'3':1,'4':303,'5':103},
       'all_19_linear_charts_scheme_equivalent_to_full_weight_three_model':True,
       'global_radical_equals_augmented_minor_ideal_uses_c_restriction_to_K':True,
       'quadratic_syzygy_count_not_asserted_minimal':True,
       'linear_syzygies_alone_not_proved_sufficient':True,
       'full_positive_fibre_higher_weights_not_included':True,
       'formal_proof_assistant_not_used':True,
       **{key:witness[key] for key in WITNESS_KEYS}}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='Recompute metadata and determinants using the recorded minor indices.')
    args=parser.parse_args()
    expected=json.loads(CERTIFICATE.read_text()); result=compute(expected)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==expected
    print('PASS: 303 linear and 103 quadratic syzygy generators; 303 independent quartics; full rank-three compatibility.')
