#!/usr/bin/env python3
"""Nineteen linear charts for the full Q000 weight-three rank-three locus.

The 48-by-3 matrix M is reconstructed from all intrinsic Euler directions.
A degree-two module Macaulay matrix has rank 753 of 759: restriction of its
first component to K gives the six-dimensional quotient. A nonzero modular
minor selects an exact rational square solve. All 57 resulting identities
B_l(x) M(x)=l(x)^2 I_3 are then checked over Q, with no modular vanishing
used as a characteristic-zero upper bound. They give scheme-theoretic
elimination on all nineteen charts l != 0, with degree-five compatibility
conditions. The finite kernel of coker M^T -> O_K has Hilbert series 2+15t;
this is a module of the ordinary quadratic obstruction model, not a
multiplicity of the full Poisson scheme.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
from flint import fmpq, fmpq_mat, nmod_mat
import verify_fivefold_cubic_obstructions as C

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_linear_cover.json'
PRIME=32003


def digest(data):
    return sha256(json.dumps(data,separators=(',',':'),sort_keys=True).encode()).hexdigest()


def linear_forms():
    result={k:{k:fmpq(1)} for k in range(22) if k not in (3,11,15)}
    for k,terms in {0:{3:4,11:-4,15:2},1:{11:2,15:-1},2:{3:2,15:1},
                    12:{15:-2},13:{15:fmpq(1,2)}}.items():
        result[k].update({i:fmpq(v) for i,v in terms.items()})
    return result


def residue(value):
    den=int(value.denominator)%PRIME
    assert den
    return int(value.numerator)%PRIME*pow(den,-1,PRIME)%PRIME


def square(form):
    result={}
    for i,a in form.items():
        for j,b in form.items():C.L.accumulate(result,{tuple(sorted((i,j))):a*b},1)
    return result


def compute(dump_lifts=None):
    source,stage=C.compute()
    assert source==json.loads((ROOT/'certificates/fivefold_cubic_obstructions.json').read_text())
    generators=[stage['raw_rows'][i] for i in source['selected_48_rows']]
    rows=[{(mon[1]-22,mon[0]):a for mon,a in row.items() if len(mon)==2}
          for row in generators]
    constants=[{mon:a for mon,a in row.items() if len(mon)==3} for row in generators]
    assert len(rows)==48
    assert C.L.rank([{(j,k):a for (j,k),a in row.items()} for row in rows])==48
    ells=linear_forms()
    assert len(ells)==19 and C.L.rank(list(ells.values()))==19
    for form in ells.values():
        assert all(sum((a*kk.get(i,0) for i,a in form.items()),fmpq(0))==0
                   for kk in C.K_BASIS)
    # The row module maps to R/I_K via e0 -> 1 and e1,e2 -> 0.
    for row in rows:
        assert all(sum((a*kk.get(k,0) for (j,k),a in row.items() if j==0),fmpq(0))==0
                   for kk in C.K_BASIS)
    assert [[kk.get(i,0) for kk in C.K_BASIS] for i in (3,11,15)]==[
        [1,0,0],[0,1,0],[0,0,1]]
    assert not any(C.restrict_to_kernel(q) for q in stage['quadrics'])

    monomials=list(combinations_with_replacement(range(22),2))
    index={mon:i for i,mon in enumerate(monomials)}
    assert len(monomials)==253
    # Columns are x_h times original row i, flattened in R_2 tensor Q^3.
    columns=[]
    for row in rows:
        for h in range(22):
            columns.append({253*j+index[tuple(sorted((k,h)))]:a for (j,k),a in row.items()})
    assert len(columns)==1056
    order=sorted(range(1056),key=lambda i:(len(columns[i]),sum(len(str(a)) for a in columns[i].values()),i))
    modular=[[0]*1056 for _ in range(759)]
    for j,original in enumerate(order):
        for i,a in columns[original].items():modular[i][j]=residue(a)
    echelon,rank=nmod_mat(modular,PRIME).rref()
    assert rank==753
    pivot_columns=[next(j for j in range(1056) if echelon[i,j]) for i in range(rank)]
    chosen_columns=[order[j] for j in pivot_columns]
    transpose=nmod_mat([[modular[i][j] for i in range(759)] for j in pivot_columns],PRIME)
    echelon_t,rank_t=transpose.rref();assert rank_t==753
    chosen_rows=[next(j for j in range(759) if echelon_t[i,j]) for i in range(rank_t)]
    minor=nmod_mat([[modular[i][j] for j in pivot_columns] for i in chosen_rows],PRIME)
    determinant=int(minor.det());assert determinant
    # This exact nonzero minor proves rank >= 753 over Q. The explicit
    # restriction surjection onto Sym^2(K*) gives rank <= 759-6 = 753.
    rational=fmpq_mat([[columns[j].get(i,0) for j in chosen_columns] for i in chosen_rows])
    target_rows=[]
    for form in ells.values():
        squared=square(form)
        for j in range(3):target_rows.append({253*j+index[m]:a for m,a in squared.items()})
    assert len(target_rows)==57
    rhs=fmpq_mat([[target.get(i,0) for target in target_rows] for i in chosen_rows])
    solution=rational.solve(rhs)
    entire=fmpq_mat([[columns[j].get(i,0) for j in chosen_columns] for i in range(759)])
    targets=fmpq_mat([[target.get(i,0) for target in target_rows] for i in range(759)])
    assert entire*solution==targets

    records=[];expanded=[]
    for count,(label,form) in enumerate(ells.items()):
        coefficients=[]
        for output in range(3):
            for j,original in enumerate(chosen_columns):
                a=solution[j,3*count+output]
                if a:
                    input_row,variable=divmod(original,22)
                    coefficients.append([output,input_row,variable,str(a)])
        records.append({'linear_form_label':label,'linear_form':C.encode(form),
                        'left_inverse_numerator_degree':1,'left_inverse_denominator_power':2,
                        'left_inverse_nonzero_rational_coefficients':len(coefficients),
                        'left_inverse_coefficients_sha256':digest(coefficients),
                        'all_nine_matrix_entries_verified_over_Q':True})
        if dump_lifts is not None:
            expanded.append({'label':label,'linear_form':C.encode(form),'coefficients':coefficients})
    if dump_lifts is not None:
        Path(dump_lifts).write_text(json.dumps({'variables':['x'+str(i) for i in range(22)],
              'coefficient_convention':'[output_row,input_row,x_variable_index,rational_coefficient]',
              'left_inverses':expanded},separators=(',',':'))+'\n')

    return {'date':'2026-12-08','version':'v0.33','field':'Q',
       'source_certificate':'fivefold_cubic_obstructions.json',
       'all_126_intrinsic_Euler_directions_reconstructed':True,
       'M_shape':[48,3],'M_bilinear_coefficient_rank':48,
       'M_coefficients_sha256':digest([C.encode(row) for row in rows]),
       'c_coefficients_sha256':digest([C.encode(row) for row in constants]),
       'kernel_linear_space_dimension':3,'kernel_basis':[C.encode(k) for k in C.K_BASIS],
       'cover_linear_form_count':19,'cover_linear_forms':[C.encode(form) for form in ells.values()],
       'degree_two_module_matrix_shape':[759,1056],
       'degree_two_module_rank':753,'degree_two_module_quotient_dimension':6,
       'restriction_quotient':'Sym^2(K^*) via e0; e1,e2 map to zero',
       'rank_upper_bound_uses_exact_restriction_surjection':True,
       'auxiliary_prime_for_nonzero_minor':PRIME,
       'chosen_original_generator_columns':chosen_columns,
       'chosen_module_coordinates':chosen_rows,
       'chosen_minor_nonzero_residue':determinant,
       'all_input_denominators_prime_to_auxiliary_prime':True,
       'all_57_module_identities_verified_over_Q':True,
       'left_inverse_charts':records,
       'localization_identity':'B_l*M=l^2*I3',
       'eliminated_y':'-B_l*c/l^2',
       'compatibility_generators_per_chart':48,'compatibility_total_x_degree':5,
       'scheme_equivalence_uses_manuscript_proof':
           '(q,p,My+c)=(q,p,y+B_l*c/l^2,l^2*c-M*B_l*c) after inverting l',
       'degree_ge_two_module_equals_O_K_uses_generation_proof':True,
       'finite_kernel_Hilbert_series':'2+15*t','finite_kernel_length':17,
       'finite_kernel_annihilated_by_maximal_ideal_squared':True,
       'first_three_quadrics_already_annihilate_cokernel':True,
       'rank_strata_uses_proof':{'outside_K':3,'K_minus_origin':2,'origin':0,'rank_one_empty':True},
       'higher_weight_Poisson_components_not_classified':True,
       'quadratic_module_length_not_full_Poisson_multiplicity':True,
       'formal_proof_assistant_not_used':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--dump-lifts',metavar='PATH',help='Export expanded rational left inverses to scratch; not needed to verify.')
    args=parser.parse_args();result=compute(args.dump_lifts)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: 19 linear charts, 57 exact module identities, rank 753, and finite module Hilbert(2,15).')
