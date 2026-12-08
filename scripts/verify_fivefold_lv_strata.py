#!/usr/bin/env python3
"""Complete tangent-rank strata and full node locus of the L/V intersection.

All 127 positive-fibre equations are reconstructed in all 25 variables.
On A != 0, polynomial kernel vectors remove five columns without changing
rank.  The annihilator of the resulting cokernel determines the entire
rank-drop support.  The same calculation with a mixed Hessian as one extra
column certifies the full local node wherever the Jacobian has rank twenty.
Exact Smith forms handle h=0, k=0, the remaining axis, and the vertex line.
The scheme-theoretic conclusion additionally uses the node-recognition
lemma in the manuscript; tangent jumps do not classify the other local rings.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import re
import shutil
import subprocess
import flint
import sympy as S
from sympy.matrices.normalforms import smith_normal_form
import verify_fivefold_positive_model as M
import verify_fivefold_lv_intersection as L

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_lv_strata.json'
Q=flint.fmpq
FREE_T=(19,1,12,5,11)
FREE_Z=(5,1,12,19,3)


def module_data(singular,rows,names,annihilator=False):
    width=len(rows[0])
    source='LIB "primdec.lib"; ring r=0,('+','.join(names)+'),(dp,C);\n'
    source+='option(redSB); short=0;\nmodule Original='
    source+=','.join('['+','.join(map(str,row))+']' for row in rows)+';\n'
    source+='module Low='+','.join('['+','.join(map(str,row))+']' for row in rows[:52])+';\n'
    # Low is literally a sublist of Original.  A standard basis of Low which
    # reduces every row of Original to zero proves equality of both modules.
    source+='module Basis=std(Low);\n'
    source+='if(size(reduce(Original,Basis))!=0){print("STRATA_FAIL module equality");}\n'
    source+='int i;int j;print("BASIS "+string(size(Basis)));\n'
    source+=f'for(i=1;i<=size(Basis);i++){{for(j=1;j<={width};j++){{print(string(Basis[j,i]));}}}}\n'
    if annihilator:
        source+=f'ideal An=std(quotient(Basis,freemodule({width})));\n'
        source+='ideal Radical=std(radical(An));\n'
        source+='ideal Expected=std(ideal((4*B-k)*k,(4*B-k)*(B^2-1)));\n'
        source+='if(size(reduce(Radical,Expected))!=0 || size(reduce(Expected,Radical))!=0){print("STRATA_FAIL radical equality");}\n'
        source+='print("ANN "+string(size(An)));for(i=1;i<=size(An);i++){print(string(An[i]));}\n'
        source+='print("RADICAL "+string(size(Radical)));for(i=1;i<=size(Radical);i++){print(string(Radical[i]));}\n'
    source+='print("STRATA_PASS");quit;\n'
    with TemporaryDirectory(prefix='poisson-lv-strata-') as directory:
        path=Path(directory)/'module.sing';path.write_text(source)
        result=subprocess.run([singular,'-q',str(path)],capture_output=True,text=True,check=False)
    output=result.stdout+result.stderr
    assert result.returncode==0 and 'STRATA_PASS' in output,output[-4000:]
    assert not re.search(r'STRATA_FAIL|\?\s|\berror\b',output,re.I),output[-4000:]
    lines=output.splitlines()
    position=next(i for i,line in enumerate(lines) if line.startswith('BASIS '))
    count=int(lines[position].split()[1]);position+=1
    entries=lines[position:position+width*count];position+=width*count
    assert len(entries)==width*count
    context=flint.fmpq_mpoly_ctx.get(tuple(names))
    basis=[[flint.fmpq_mpoly(p,context) for p in entries[width*i:width*(i+1)]] for i in range(count)]
    metadata={'row_module_generators':count,
              'row_module_basis_sha256':M.digest_polynomials([p for row in basis for p in row]),
              'basis_of_first_52_rows_contains_all_127_rows':True}
    if annihilator:
        for name in ('ANN','RADICAL'):
            assert lines[position].startswith(name+' ')
            count=int(lines[position].split()[1]);position+=1
            metadata[name.lower()]=lines[position:position+count];position+=count
        metadata['radical_is_h_times_k_and_B_squared_minus_one']=True
    assert lines[position]=='STRATA_PASS'
    return basis,metadata


def graph_kernel(context,z_chart=False):
    """Five polynomial tangent vectors with a constant nonzero coordinate minor."""
    T,ss,kk,q,w=S.symbols('T ss kk q w')
    if z_chart:
        z=T;t=(q+ss**2)/T;ell=w+3*(ss-T)
        j=(ss*ell+3*q)/T;n=(ell**2+9*q)/T
    else:
        t=T;z=(q+ss**2)/T;j=w+3*(T-ss)
        ell=(ss*j-3*q)/T;n=(j**2+9*q)/T
    point=[S.Integer(0)]*25
    for i,p in {0:n-t+kk-2*ss-z,1:2*ss,2:-2*ss,3:ell-kk/4,
                5:z,11:j+kk/4,12:kk,13:ss-kk/4,15:kk/2,19:t,
                22:2*ss**2-t*z-kk**2/8}.items():point[i]=p
    if z_chart:
        v=S.Symbol('v');values={T:1,ss:0,kk:v,q:0,w:0}
    else:
        B,k=S.symbols('B k');values={T:1,ss:B,kk:k,q:0,w:0}
    tangent=S.Matrix([[S.expand(S.diff(p,c).subs(values)) for c in (T,ss,kk,q,w)] for p in point])
    free=FREE_Z if z_chart else FREE_T
    determinant=tangent[list(free),:].det()
    assert determinant==2
    matrix=[[flint.fmpq_mpoly(str(p).replace('**','^'),context) for p in row] for row in tangent.tolist()]
    return matrix,{'free_coordinate_indices':list(free),'free_minor':str(determinant),
                   'nonzero_tangent_rows':[[i,list(map(str,row))] for i,row in enumerate(matrix) if any(row)]}


def check_kernel(jacobian,kernel,context):
    assert all(not sum((row[i]*kernel[i][j] for i in range(25)),context.constant(0))
               for row in jacobian for j in range(5))


def mixed_hessian(equations,embedding,left,right,context):
    return [sum((a*b*p.derivative(i).derivative(j).compose(*embedding)
                 for i,a in left.items() for j,b in right.items()),context.constant(0))
            for p in equations]


def smith(basis,expected):
    v=S.Symbol('v')
    matrix=S.Matrix([[S.sympify(str(p).replace('^','**')) for p in row] for row in basis])
    diagonal=smith_normal_form(matrix,domain=S.QQ[v])
    factors=[S.Poly(diagonal[i,i],v,domain=S.QQ).monic()
             for i in range(min(diagonal.shape)) if diagonal[i,i]!=0]
    actual=[p.as_expr() for p in factors]
    if expected is not None:
        assert len(actual)==len(expected) and all(S.expand(a-b)==0 for a,b in zip(actual,expected))
    assert all(S.rem(factors[i+1],factors[i])==0 for i in range(len(factors)-1))
    return {'generic_rank':len(factors),'unit_factors':sum(p.degree()==0 for p in factors),
            'nonunit_factors':[str(S.factor(p.as_expr())) for p in factors if p.degree()>0],
            'monic_diagonal_coefficient_lists':[[str(c) for c in reversed(p.all_coeffs())] for p in factors]}


def compute(singular):
    model,big,equations=M.reconstruct()
    assert model==json.loads(M.CERTIFICATE.read_text())
    context=flint.fmpq_mpoly_ctx.get(('A','B','k'))
    embedding=L.intersection_embedding(context)
    assert all(not p.compose(*embedding) for p in equations)
    jacobian=[[p.derivative(i).compose(*embedding) for i in range(25)] for p in equations]
    prior=json.loads(L.CERTIFICATE.read_text())
    assert M.digest_polynomials([p for row in jacobian for p in row])==prior['intersection_Jacobian_sha256']
    weights=[2]*3+[3]*49+[4]*64+[5]*11
    for row,weight in zip(jacobian,weights):
        for j,p in enumerate(row):
            assert all(a+b+2*c==2*(weight-(1 if j<22 else 2)) for a,b,c in p.to_dict())

    two=flint.fmpq_mpoly_ctx.get(('B','k'));B,k=two.gens();one=two.constant(1)
    normalized=[[p.compose(one,B,k) for p in row] for row in jacobian]
    kernel,kernel_record=graph_kernel(two)
    check_kernel(normalized,kernel,two)
    columns=[i for i in range(25) if i not in FREE_T]
    reduced=[[row[i] for i in columns] for row in normalized]
    _,generic=module_data(singular,reduced,('B','k'),annihilator=True)
    normal_embedding=[p.compose(one,B,k) for p in embedding]
    mixed=mixed_hessian(equations,normal_embedding,{0:8,3:-3,5:1,22:-1},
                        {0:6*(one-B),3:B,11:one},two)
    _,augmented=module_data(singular,[row+[value] for row,value in zip(reduced,mixed)],('B','k'),annihilator=True)
    assert generic['ann']==augmented['ann']

    single=flint.fmpq_mpoly_ctx.get(('v',));v,=single.gens();one=single.constant(1);zero=single.constant(0)
    variable=S.Symbol('v')
    cases=[('h_zero',(one,v,4*v),[1]*16+[variable,variable*(variable-1),variable**2*(variable-1)**2*(variable+1)]),
           ('k_zero',(one,v,zero),[1]*16+[variable]*3+[variable**2*(variable-1)**2*(variable+1)]),
           ('remaining_axis',(zero,one,v),[1]*16+[variable]*3+[variable**2]),
           ('vertex',(zero,zero,v),[variable]*2+[variable**2]*8)]
    records={}
    axis=None
    for name,values,expected in cases:
        rows=[[p.compose(*values) for p in row] for row in jacobian]
        basis,data=module_data(singular,rows,('v',))
        records[name]={**data,**smith(basis,expected),'cover_parameters':list(map(str,values))}
        if name=='remaining_axis':axis=rows

    axis_kernel,axis_kernel_record=graph_kernel(single,z_chart=True)
    check_kernel(axis,axis_kernel,single)
    axis_columns=[i for i in range(25) if i not in FREE_Z]
    axis_embedding=[p.compose(zero,one,v) for p in embedding]
    axis_mixed=mixed_hessian(equations,axis_embedding,{0:8,11:3,19:1,22:-1},
                             {0:single.constant(-6),3:one},single)
    basis,data=module_data(singular,[[row[i] for i in axis_columns]+[value] for row,value in zip(axis,axis_mixed)],('v',))
    records['remaining_axis_augmented']={**data,**smith(basis,None)}
    assert records['remaining_axis_augmented']['generic_rank']==21
    assert all(S.Poly(S.sympify(f),variable).monic().as_expr()==variable**S.Poly(S.sympify(f),variable).degree()
               for f in records['remaining_axis_augmented']['nonunit_factors'])

    return {
        'date':'2026-12-08','version':'v0.39',
        'source_positive_model_sha256':sha256(M.CERTIFICATE.read_bytes()).hexdigest(),
        'source_intersection_certificate_sha256':sha256(L.CERTIFICATE.read_bytes()).hexdigest(),
        'verifier_source_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
        'intersection_Jacobian_sha256':M.digest_polynomials([p for row in jacobian for p in row]),
        'all_127_equations_and_all_25_directions_reconstructed':True,
        'weighted_scaling_A_B_k_weights_1_1_2_verified':True,
        'A_nonzero_polynomial_kernel':kernel_record,
        'A_nonzero_Jacobian_cokernel':generic,
        'A_nonzero_augmented_mixed_Hessian_cokernel':augmented,
        'equal_annihilators_for_Jacobian_and_augmented_matrix':True,
        'remaining_axis_polynomial_kernel':axis_kernel_record,
        'exact_Smith_strata':records,
        'full_node_locus_on_intersection':
            '(A,B)!=(0,0), h=4*A*B-k!=0, and not(k=0 and A^2=B^2)',
        'full_node_uses_known_closed_node_and_formal_recognition_lemma':True,
        'complete_tangent_rank_stratification_on_intersection':True,
        'special_completed_local_rings_or_primary_decompositions_not_determined':True,
        'full_relative_zero_weight_directions_not_included':True,
        'finite_field_or_floating_point_not_used':True,
        'formal_proof_assistant_not_used':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--singular',default=shutil.which('Singular') or 'Singular')
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute(args.singular)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: complete L/V intersection tangent strata and full positive-fibre node locus.')
