#!/usr/bin/env python3
"""Full positive-fibre bounds and an actual third branch at the generic h=0 jump.

Reconstruct all 127 equations, eliminate 19 linear directions through degree
three, and certify the initial subideal (ab,rw,a^2r,ar^2) in six variables.
An explicit smooth four-dimensional closed branch is checked in every equation.
The uniform quadratic rank along the two-dimensional triple intersection is
certified over Q(B) with all 127 rows. Together with the three actual branches
and the manuscript recognition lemma this identifies the full completed ring,
including its square-zero embedded surface and the absence of further branches.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from math import comb
from tempfile import TemporaryDirectory
import re
import shutil
import subprocess
import json
import flint
import sympy as S
import verify_fivefold_positive_model as M
import verify_fivefold_lv_intersection as L
import verify_fivefold_ef_global as EFG
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_lv_jump_local.json'
Q=flint.fmpq


def enc(poly):
    return [[list(map(int,m)),str(c)] for m,c in poly.to_dict().items()]


def uniform_quadratic_rank(equations,piv,singular,export=None):
    """All three quadratic coefficients along A=1,B=B,k=4B, over Q(B).

    The three actual branches put every residual quadratic in the span of
    a*b,a*r,r*w.  The three mixed pairs below read these coefficients modulo
    the Jacobian image.  Positive-weight scaling supplies the second base
    parameter A; no finite sampling is used for the generic upper bound.
    """
    D=flint.fmpq_mpoly_ctx.get(('B',));B=D.gen(0);zero=D.constant(0)
    bb=S.Symbol('B');j,u,v,r,t,y=S.symbols('j u v r t y')
    nz=2*u*u+2*u*v-y-8*r*r-2*r*v
    nb=(u+v/2)*j+3*u*u+S.Rational(5,2)*u*v+v*v/2-3*nz-t*v/2+2*r*t-2*r*r-r*v
    na=j*j-j*v-2*v*v-9*u*u-9*u*v+8*nz-t*t+t*v-2*t*u-40*r*t+6*r*v+8*r*r
    xx=[S.Integer(0)]*25
    for i,z in {0:na/t,1:2*u+v+4*r,2:-2*u-v-4*r,3:nb/t,5:nz/t,
                8:-6*r,11:j,12:2*v+12*r,13:u,15:v,16:r,19:t,22:y}.items():xx[i]=z
    values={t:1,j:3-2*bb,v:2*bb,u:0,r:0,y:-bb*bb}
    def poly(value):return flint.fmpq_mpoly(str(S.factor(value)).replace('**','^'),D)
    point=[poly(z.subs(values)) for z in xx]
    kernel_symbolic=S.Matrix(xx).jacobian((j,u,v,r,t,y)).subs(values)
    assert kernel_symbolic[[11,13,15,16,19,22],:]==S.eye(6)
    kernel=[[poly(z) for z in row] for row in kernel_symbolic.tolist()]
    # a=F-2r, b=G, w=u-r with F=j+3u+v-3t and G=u^2+uv-v^2/4-y.
    # The optional shift of b used in the point calculation is unnecessary
    # for the rank of the three-dimensional space of quadratic coefficients.
    directions=[kernel_symbolic[:,0],-kernel_symbolic[:,5],
                -kernel_symbolic[:,0]+kernel_symbolic[:,1]+kernel_symbolic[:,3]+2*bb*kernel_symbolic[:,5],
                -3*kernel_symbolic[:,0]+kernel_symbolic[:,1]+2*bb*kernel_symbolic[:,5]]
    directions=[[poly(z) for z in column] for column in directions]
    products={}
    for i in range(25):
        for jj in range(i,25):
            vals=[directions[p][i]*directions[q][jj]+
                  (directions[p][jj]*directions[q][i] if i!=jj else zero)
                  for p,q in ((0,1),(0,2),(2,3))]
            if any(vals):products[i,jj]=vals
    powers=[[z**i for i in range(6)] for z in point]
    jac,hess=[],[]
    weighted_degrees=[]
    for polynomial in equations:
        gradient=[zero]*25;hs=[zero]*3;value=zero
        degrees=set()
        for exponents,coefficient in polynomial.to_dict().items():
            sparse=[(i,int(n)) for i,n in enumerate(exponents) if n]
            degrees.add(sum(M.PARAMETER_WEIGHTS[i]*n for i,n in sparse))
            zeros=[(i,n) for i,n in sparse if not point[i]]
            order=sum(n for i,n in zeros)
            if order>2:continue
            if not zeros:
                term=D.constant(coefficient)
                for i,n in sparse:term*=powers[i][n]
                value+=term
            if order<=1:
                for i,n in sparse:
                    if any(nn-(1 if z==i else 0)>0 for z,nn in zeros):continue
                    term=D.constant(coefficient*n)
                    for z,nn in sparse:
                        exponent=nn-(1 if z==i else 0)
                        if exponent:term*=powers[z][exponent]
                    gradient[i]+=term
            for ii,(i,n) in enumerate(sparse):
                for jj,m in sparse[ii:]:
                    if (i,jj) not in products or (i==jj and n<2):continue
                    if any(nn-(1 if z==i else 0)-(1 if z==jj else 0)>0 for z,nn in zeros):continue
                    term=D.constant(coefficient*(n*(n-1) if i==jj else n*m))
                    for z,nn in sparse:
                        exponent=nn-(1 if z==i else 0)-(1 if z==jj else 0)
                        if exponent:term*=powers[z][exponent]
                    for q,factor in enumerate(products[i,jj]):
                        if factor:hs[q]+=term*factor
        assert not value and len(degrees)==1
        weighted_degrees.append(int(next(iter(degrees))))
        jac.append(gradient);hess.append(hs)
    assert weighted_degrees==[2]*3+[3]*49+[4]*64+[5]*11
    assert all(not sum((row[i]*kernel[i][q] for i in range(25)),zero) for row in jac for q in range(6))
    augmented=[[row[c] for c in piv]+hess[i] for i,row in enumerate(jac)]
    assert flint.fmpq_mat([[z(Q(2)) for z in row] for row in augmented]).rank()==21
    source='ring R=(0,B),dummy,(dp,C);option(redSB);short=0;\nmodule Original='
    source+=','.join('['+','.join(map(str,row))+']' for row in augmented)+';\n'
    source+='module Basis=std(Original);\n'
    source+='if(size(reduce(Original,Basis))!=0){print("UNIFORM_FAIL row span");}\n'
    source+='print("BASIS "+string(size(Basis)));int i;int j;\n'
    source+='for(i=1;i<=size(Basis);i++){for(j=1;j<=22;j++){print(string(Basis[j,i]));}}\n'
    source+='print("UNIFORM_PASS");quit;\n'
    if export:
        export=Path(export);export.parent.mkdir(parents=True,exist_ok=True);export.write_text(source)
    with TemporaryDirectory(prefix='poisson-lv-jump-') as directory:
        path=Path(directory)/'uniform.sing';path.write_text(source)
        run=subprocess.run([singular,'-q',str(path)],capture_output=True,text=True,check=False)
    output=run.stdout+run.stderr
    assert run.returncode==0 and 'UNIFORM_PASS' in output,output[-4000:]
    assert not re.search(r'UNIFORM_FAIL|\?\s|\berror\b',output,re.I),output[-4000:]
    lines=output.splitlines();start=next(i for i,s in enumerate(lines) if s.startswith('BASIS '))
    count=int(lines[start].split()[1]);entries=lines[start+1:start+1+count*22]
    assert count==21 and len(entries)==count*22 and all('dummy' not in s for s in entries)
    assert lines[start+1+count*22]=='UNIFORM_PASS'
    return {'coefficient_field':'Q(B)','normalized_cover':['1','B','4*B'],
            'point_positive_coordinates':list(map(str,point)),
            'six_column_kernel_free_minor':'1','all_127_Jacobian_rows_annihilate_kernel':True,
            'normal_coordinates_for_mixed_pairs':['a=F-2*r','b=G','r','w=u-r'],
            'mixed_pairs':[['a','b'],['a','r'],['r','w']],
            'augmented_matrix_shape':[127,22],
            'augmented_matrix_sha256':M.digest_polynomials([z for row in augmented for z in row]),
            'augmented_rank_at_B_two':21,'rational_function_generic_rank':21,
            'row_basis_generator_count':count,
            'row_basis':[[entries[22*i+j] for j in range(22)] for i in range(count)],
            'all_127_rows_reduce_to_zero':True,
            'Singular_source_sha256':sha256(source.encode()).hexdigest(),
            'success_marker_and_absence_of_errors_checked':True,
            'equation_weight_degrees':weighted_degrees,
            'weighted_scaling':'(A,B,k)->(lambda*A,lambda*B,lambda^2*k); x->lambda^2*x,y->lambda^4*y',
            'uniform_rank_two_on_two_dimensional_triple_intersection_uses_scaling':True}


def compute(singular,export_uniform=None):
    model,big,equations=M.reconstruct()
    assert model==json.loads(M.CERTIFICATE.read_text())
    cover=flint.fmpq_mpoly_ctx.get(('A','B','k'))
    point=[p(*map(Q,(1,2,8))) for p in L.intersection_embedding(cover)]
    assert all(not p(*point) for p in equations)
    jac=S.Matrix([[S.Rational(str(p.derivative(i)(*point))) for i in range(25)] for p in equations])
    _,pivot=jac.rref();_,selected=jac.T.rref()
    piv,rows=list(pivot),list(selected)
    free=[i for i in range(25) if i not in piv]
    assert free==[11,13,15,16,19,22] and rows==list(range(19))
    kernel=S.Matrix.hstack(*jac.nullspace())
    assert kernel[free,:]==S.eye(6)
    D=flint.fmpq_mpoly_ctx.get(tuple('u'+str(i) for i in range(6)))
    us,zero=D.gens(),D.constant(0)
    linear=[sum((Q(str(kernel[i,j]))*us[j] for j in range(6)),zero) for i in range(25)]
    powers=[[[comb(n,d)*point[i]**(n-d)*linear[i]**d if d<=n else zero
              for d in range(4)] for n in range(6)] for i in range(25)]
    qs,cs,Hs=[],[],[]
    for index,polynomial in enumerate(equations):
        quad,cubic=zero,zero
        H=[[Q(0) for j in range(25)] for i in range(25)]
        for exps,coef in polynomial.to_dict().items():
            sparse=[(i,int(n)) for i,n in enumerate(exps) if n]
            zeros=[(i,n) for i,n in sparse if not point[i]]
            order=sum(n for i,n in zeros)
            if order>3:continue
            series=[D.constant(coef),zero,zero,zero]
            for i,n in sparse:
                fac=powers[i][n]
                series=[sum((series[j]*fac[d-j] for j in range(d+1)),zero) for d in range(4)]
            quad+=series[2];cubic+=series[3]
            if order>2:continue
            base=coef
            for i,n in sparse:
                if point[i]:base*=point[i]**n
            if not zeros:
                for i,n in sparse:
                    H[i][i]+=base*n*(n-1)/point[i]**2
                    for j,m in sparse:
                        if i<j:H[i][j]+=base*n*m/(point[i]*point[j]);H[j][i]=H[i][j]
            elif len(zeros)==1:
                i,n=zeros[0]
                if n==1:
                    for j,m in sparse:
                        if j!=i:H[i][j]+=base*m/point[j];H[j][i]=H[i][j]
                elif n==2:H[i][i]+=2*base
            elif len(zeros)==2 and order==2:
                i,j=zeros[0][0],zeros[1][0];H[i][j]+=base;H[j][i]=H[i][j]
        # Independent contraction check for every computed Hessian.
        check=sum((H[a][b]*linear[a]*linear[b]/2 for a in range(25) for b in range(25)
                   if H[a][b] and linear[a] and linear[b]),zero)
        assert check==quad
        qs.append(quad);cs.append(cubic);Hs.append(H)
    inverse=jac[rows,piv].inv();coeff=jac[:,piv]*inverse
    second=[zero]*25
    for n,i in enumerate(piv):
        second[i]=-sum((Q(str(inverse[n,m]))*qs[idx] for m,idx in enumerate(rows)),zero)
    third=[cs[i]+sum((Hs[i][a][b]*linear[a]*second[b]
                     for a in range(25) for b in piv
                     if Hs[i][a][b] and linear[a] and second[b]),zero) for i in range(127)]
    obs2=[qs[i]-sum((Q(str(coeff[i,m]))*qs[idx] for m,idx in enumerate(rows)),zero) for i in range(127)]
    obs3=[third[i]-sum((Q(str(coeff[i,m]))*third[idx] for m,idx in enumerate(rows)),zero) for i in range(127)]
    mons=sorted(set().union(*(set(p.to_dict()) for p in obs2)))
    O2=S.Matrix([[S.Rational(str(p.to_dict().get(m,0))) for m in mons] for p in obs2])
    _,ind=O2.T.rref();_,mc=O2[list(ind),:].rref()
    assert tuple(ind)==(19,20)
    relation=O2[:,list(mc)]*O2[list(ind),list(mc)].inv()
    assert relation*O2[list(ind),:]==O2
    extra3=[obs3[i]-sum((Q(str(relation[i,m]))*obs3[idx] for m,idx in enumerate(ind)),zero) for i in range(127)]
    # This linear coordinate change is on the tangent variables; it is not
    # asserted to give the full formal normal form.
    N=flint.fmpq_mpoly_ctx.get(('a','b','r','w','s','t'))
    a,b,r,w,s,t=N.gens()
    substitution=[a-r-3*w-s+3*t,w+r,s,r,t,4*w-Q(28,3)*r-2*s-b]
    transformed2=[p.compose(*substitution) for p in obs2]
    transformed3=[p.compose(*substitution) for p in extra3]
    def monomial_reduce(poly):
        return N.from_dict({m:c for m,c in poly.to_dict().items()
                            if not (m[0] and m[1]) and not (m[2] and m[3])})
    assert all(not monomial_reduce(p) for p in transformed2)
    two=S.Matrix([[S.Rational(str(p.to_dict().get(m,0))) for m in ((1,1,0,0,0,0),(0,0,1,1,0,0))]
                  for p in transformed2])
    assert two.rank()==2
    remaining=[monomial_reduce(p) for p in transformed3]
    allowed={(2,0,1,0,0,0),(1,0,2,0,0,0)}
    assert all(set(p.to_dict())<=allowed for p in remaining)
    cubic=S.Matrix([[S.Rational(str(p.to_dict().get(m,0))) for m in sorted(allowed)] for p in remaining])
    assert cubic.rank()==2
    _,cw=cubic.T.rref()
    # An actual closed A4, including its global equations, not a jet family.
    T=flint.fmpq_mpoly_ctx.get(('t','z','v','r'))
    tt,zz,vv,rr=T.gens();embedding=[T.constant(0)]*25
    values={0:8*zz-8*vv-48*rr+8*tt,1:vv+6*rr,2:-vv-6*rr,
            3:-3*zz+vv+5*rr,5:zz,8:-6*rr,11:3*tt-vv-rr,
            12:2*vv+12*rr,13:rr,15:vv,16:rr,19:tt,22:-tt*zz-6*rr**2}
    for i,value in values.items():embedding[i]=value
    assert all(not p.compose(*embedding) for p in equations)
    assert [p(*map(Q,(1,4,4,0))) for p in embedding]==point
    assert [embedding[i] for i in (19,5,15,16)]==[tt,zz,vv,rr]
    tangent=S.Matrix([[S.Rational(str(p.derivative(i)(*map(Q,(1,4,4,0))))) for i in range(4)] for p in embedding])
    assert tangent.rank()==4 and jac*tangent==S.zeros(127,4)
    assert tangent[16,3]==1
    sample_point=[p(*map(Q,(1,4,4,1))) for p in embedding]
    euler,weights,bases,D0,N1,N2=M.C.local_basis()
    _,_,_,lie=M.C.C.chart_model()
    sample_tensor,_=EFG.B.reconstruct_with_derivative(
        sample_point,[Q(0)]*25,euler,weights,bases[0],D0,N1,N2)
    assert not any(M.P.linearized(sample_tensor,sample_tensor))
    full_columns=[M.P.sparse_column(M.P.linearized(sample_tensor,e)) for e in euler]
    orbit_columns=[M.P.sparse_column(M.P.lie_derivative(field,sample_tensor)) for field in lie]
    _,full_witness=EFG.rank_witness(full_columns)
    _,G_witness=EFG.rank_witness(orbit_columns)
    _,H_witness=EFG.rank_witness(orbit_columns+[M.P.sparse_column(sample_tensor)])
    assert (full_witness['rank'],G_witness['rank'],H_witness['rank'])==(111,14,15)
    global_sample={'branch_parameters_t_z_v_r':[1,4,4,1],
                   'positive_coordinates':list(map(str,sample_point)),
                   'full_126_tangent_dimension':15,'G_H_orbit_dimensions':[14,15],
                   'full_Jacobian':full_witness,'G_orbit':G_witness,'H_orbit':H_witness,
                   'smooth_global_dimension_15_uses_actual_H_orbit_lower_bound':True,
                   'global_component_identification_requires_theorem':'thm:fivefold-Lprime-global-component'}
    uniform=uniform_quadratic_rank(equations,piv,singular,export_uniform)
    sources=[Path(__file__),Path(M.__file__),Path(L.__file__),Path(EFG.__file__),Path(EFG.B.__file__),M.CERTIFICATE]
    return {
      'version':'v0.40','date':'2026-12-08','field':'Q',
      'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
      'all_127_equations_reconstructed_and_source_certificate_compared':True,
      'cover_point':[1,2,8],'positive_point':list(map(str,point)),
      'Jacobian_rank':19,'free_columns':free,'selected_rows':rows,'pivot_columns':piv,
      'Jacobian_minor':str(jac[rows,piv].det()),
      'kernel':[[str(c) for c in row] for row in kernel.tolist()],
      'quadratic_generators_original_equation_indices':list(ind),
      'quadratic_rank':2,'all_Hessian_contractions_independently_checked':True,
      'formal_elimination_performed_through_degree':3,
      'cubic_after_subtracting_quadratic_generator_relations':True,
      'normal_tangent_substitution_old_u_in_a_b_r_w_s_t':list(map(str,substitution)),
      'normalized_quadratic_span':['a*b','r*w'],
      'new_cubic_span_modulo_quadratics':['a^2*r','a*r^2'],
      'cubic_witness_original_equation_indices':list(cw),
      'cubic_witness_matrix':[[str(c) for c in row] for row in cubic[list(cw),:].tolist()],
      'initial_subideal':['a*b','r*w','a^2*r','a*r^2'],
      'initial_subideal_dimension':4,'initial_subideal_degree':3,
      'initial_subideal_minimal_primes':[['a','r'],['a','w'],['b','r']],
      'initial_subideal_embedded_primary':['b','w','a^2','r^2'],
      'initial_subideal_nilradical_generator':'a*r',
      'initial_subideal_nilradical_annihilator':['a','b','r','w'],
      'actual_extra_branch':{'parameters':['t','z','v','r'],
         'positive_embedding':list(map(str,embedding)),
         'parameter_values_at_point':[1,4,4,0],
         'coordinate_inverse_indices':[19,5,15,16],
         'all_127_polynomials_vanish_identically':True,
         'smooth_dimension':4,'outside_seven_graph_if_r_nonzero':True,
         'full_global_smooth_sample':global_sample},
      'full_local_dimension':4,'full_Hilbert_Samuel_multiplicity':3,
      'top_dimensional_formal_branches':['D_L','D_V','displayed extra A4'],
      'top_dimensional_branch_generic_lengths':[1,1,1],
      'dimension_multiplicity_and_exhaustion_of_top_branches_use_manuscript_bounds':True,
      'uniform_quadratic_rank':uniform,
      'full_completed_local_ring':'C[[a,b,r,w,s,t]]/(a*b,r*w,a^2*r,a*r^2)',
      'full_ring_identification_uses_manuscript_recognition_lemma':True,
      'full_tangent_cone_equal_to_displayed_monomial_model':True,
      'full_nilradical_generator':'a*r',
      'full_nilradical_square_zero':True,
      'full_nilradical_as_module':'C[[s,t]]',
      'full_associated_primes':[['a','r'],['a','w'],['b','r'],['a','b','r','w']],
      'lower_dimensional_minimal_branches_absent':True,
      'global_separation_requires_known_orbits_and_integral_evaluation_fibers':True,
      'formal_proof_assistant_used':False}

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    parser.add_argument('--singular',default=shutil.which('Singular') or 'Singular')
    parser.add_argument('--export-uniform',type=Path)
    args=parser.parse_args()
    data=compute(args.singular,args.export_uniform)
    if args.write:CERTIFICATE.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:assert data==json.loads(CERTIFICATE.read_text())
    print('PASS: full h=0 jump, exact three-branch ring and square-zero embedded surface.')
