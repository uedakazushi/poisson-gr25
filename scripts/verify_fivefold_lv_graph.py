#!/usr/bin/env python3
"""The complete 127-equation restriction to the seven-coordinate L/V graph.

Reconstruct the full positive model once, restrict every equation, and check
a compact ideal with one quadric and fifteen cubics.  Exact rational ideal
operations determine its four reduced supports, square-zero nilradical, two
embedded primary components, and its localizations.  The two extra reduced
supports are A3 and a nondegenerate three-dimensional quadratic cone.

Their full-P+ component property additionally uses the full Jacobian checks
in fivefold_lv_intersection.json.  This script does not identify graph
restriction with the whole positive fibre or add global Poisson components.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import re
import shutil
import subprocess
import time
import flint
import sympy as S
import verify_fivefold_positive_model as M

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_lv_graph.json'
Q=flint.fmpq
NAMES=('t','s','j','z','ell','n','k')
WEIGHTS=[2]*3+[3]*49+[4]*64+[5]*11


def graph_point(ctx):
    t,s,j,z,ell,n,k=ctx.gens()
    point=[ctx.constant(0)]*25
    for i,value in {0:n-t+k-2*s-z,1:2*s,2:-2*s,3:ell-Q(1,4)*k,5:z,
                    11:j+Q(1,4)*k,12:k,13:s-Q(1,4)*k,15:Q(1,2)*k,19:t,
                    22:2*s*s-t*z-Q(1,8)*k*k}.items():
        point[i]=value
    return point


def formulae():
    t,s,j,z,ell,n,k=S.symbols(' '.join(NAMES))
    variables=(t,s,j,z,ell,n,k)
    q=t*z-s*s
    a=t*n-j*j-z*n+ell*ell
    b=s*j-j*z-t*ell+s*ell
    c=3*s*s-3*t*z-2*j*z+2*s*ell-ell*ell+z*n
    h=4*s-k
    u=t*ell-s*j+3*q
    v=s*n-j*ell-9*q
    compact=[a]+[x*b for x in variables]+[x*c for x in variables if x!=n]+[h*u,h*v+n*c/3]
    union=[u,t*n-j*j-9*q,s*ell-z*j+3*q,v,z*n-ell*ell-9*q]
    pl=[j-3*(t-s),ell-3*(s-z),n-9*(t-2*s+z)]
    pv=[t*z-s*s,t*ell-s*j,t*n-j*j,s*ell-z*j,s*n-j*ell,z*n-ell*ell]
    we=[j-ell+n,t+ell-n-s,z-ell-s]
    wf=[t-z,j+ell,3*z*z-2*z*ell+ell*ell-z*n-2*s*ell-3*s*s]
    pe=we+[h]
    pf=wf+[h]
    return variables,dict(Q=q,A=a,B=b,C=c,h=h,U=u,V=v),compact,union,pl,pv,we,wf,pe,pf


def singular_expression(expression,variables):
    terms=[]
    for powers,coefficient in S.Poly(S.expand(expression),*variables).terms():
        monomial='*'.join(str(x)+(f'^{p}' if p!=1 else '')
                          for x,p in zip(variables,powers) if p)
        terms.append('('+str(coefficient)+')'+('*'+monomial if monomial else ''))
    return '+'.join(terms) if terms else '0'


def check_ideals(singular,restrictions):
    variables,forms,compact,union,pl,pv,we,wf,pe,pf=formulae()
    def ideal(name,polynomials):
        return 'ideal '+name+'='+','.join(singular_expression(p,variables) for p in polynomials)+';\n'
    actual=[p for p in restrictions if p]
    low=[p for p,w in zip(restrictions,WEIGHTS) if p and w<=3]
    source='ring r=0,('+','.join(NAMES)+'),dp;\noption(redSB);\n'
    source+='ideal Actual='+','.join(map(str,actual))+';\n'
    source+='ideal Low='+','.join(map(str,low))+';\n'
    for name,polynomials in [('Compact',compact),('UnionJ',union),('PL',pl),('PV',pv),
                             ('WE',we),('WF',wf),('PE',pe),('PF',pf)]:
        source+=ideal(name,polynomials)
    for name in ('A','B','C','h','U','V'):
        source+='poly f'+name+'='+singular_expression(forms[name],variables)+';\n'
    source+='''
ideal Maximal=t,s,j,z,ell,n,k;
ideal Axis=t,s,j,z,ell,k;
ideal GC=std(Compact);
ideal GLow=std(Low);
ideal GJ=std(UnionJ);
ideal K=std(ideal(fA,fB,fC,fh*fU,fh*fV));
proc equalCheck(ideal Left,ideal Right,string label){
  ideal LG=std(Left); ideal RG=std(Right);
  if(size(reduce(Left,RG))!=0 || size(reduce(Right,LG))!=0){print("GRAPH_FAIL "+label);}
}
proc zeroCheck(ideal Values,ideal Basis,string label){
  if(size(reduce(Values,Basis))!=0){print("GRAPH_FAIL "+label);}
}
proc nonzeroCheck(poly Value,ideal Basis,string label){
  if(reduce(Value,Basis)==0){print("GRAPH_FAIL "+label);}
}
zeroCheck(Actual,GC,"all127_into_compact");
zeroCheck(Compact,GLow,"compact_from_weights_two_three");
equalCheck(UnionJ,intersect(PL,PV),"known_union");
equalCheck(UnionJ,ideal(fA,fB,fC,fU,fV),"union_five_alternative_generators");
equalCheck(ideal(fA,fB,fC),intersect(intersect(UnionJ,WE),WF),"auxiliary_complete_intersection");
equalCheck(K,Compact+ideal(fB,fC),"adjoin_nilclasses");
equalCheck(K,intersect(intersect(UnionJ,PE),PF),"four_prime_radical");
zeroCheck(ideal(fB^2,fB*fC,fC^2),GC,"nilradical_square_zero");
equalCheck(quotient(Compact,ideal(fB)),Maximal,"ann_B");
equalCheck(quotient(Compact,ideal(fC)),Axis,"ann_C");
equalCheck(quotient(Compact,ideal(fB,fC)),Axis,"ann_nilradical");
nonzeroCheck(fB,GC,"B_nonzero"); nonzeroCheck(fC,GC,"C_nonzero");
nonzeroCheck(n*fC,GC,"nC_nonzero");
equalCheck(quotient(Compact,ideal(t)),K,"t_colon_is_radical");
equalCheck(quotient(Compact,ideal(fh^2)),UnionJ,"h_squared_colon_is_union");
nonzeroCheck(fh*fV,GC,"h_once_does_not_give_union");
ideal QAxis=std(quotient(Compact+Axis^3,ideal(n)));
ideal QOrigin=std(Compact+Maximal^3);
zeroCheck(Axis^3,QAxis,"axis_power_in_primary");
zeroCheck(QAxis,std(Axis),"axis_primary_support");
equalCheck(quotient(QAxis,ideal(n)),QAxis,"axis_primary_n_saturated");
zeroCheck(Maximal^3,QOrigin,"origin_power_in_primary");
zeroCheck(QOrigin,std(Maximal),"origin_primary_support");
equalCheck(Compact,intersect(intersect(K,QAxis),QOrigin),"six_primary_components");
zeroCheck(ideal(fB),QAxis,"B_survives_without_origin_primary");
nonzeroCheck(fB,QOrigin,"origin_primary_irredundant");
zeroCheck(ideal(n*fC),QOrigin,"nC_survives_without_axis_primary");
nonzeroCheck(n*fC,QAxis,"axis_primary_irredundant");
if(dim(GC)!=4 || dim(K)!=4){print("GRAPH_FAIL dimension");}
print("GRAPH_HILB_I_BEGIN"); print(hilb(GC,1)); print("GRAPH_HILB_I_END");
print("GRAPH_HILB_K_BEGIN"); print(hilb(K,1)); print("GRAPH_HILB_K_END");
print("FIVEFOLD_LV_GRAPH_IDEALS_PASS"); quit;
'''
    with TemporaryDirectory(prefix='fivefold-lv-graph-') as directory:
        path=Path(directory)/'verify.sing'
        path.write_text(source)
        result=subprocess.run([singular,'-q',str(path)],capture_output=True,text=True,timeout=120)
    output=result.stdout+'\n'+result.stderr
    assert result.returncode==0,output
    assert 'FIVEFOLD_LV_GRAPH_IDEALS_PASS' in output,output
    assert 'GRAPH_FAIL' not in output and 'error' not in output.lower(),output
    assert not re.search(r'(?m)^\s*\?',output),output
    def hilbert(name):
        value=output.split('GRAPH_HILB_'+name+'_BEGIN',1)[1].split('GRAPH_HILB_'+name+'_END',1)[0]
        return list(map(int,re.findall(r'-?\d+',value)))
    hi=hilbert('I'); hk=hilbert('K')
    assert hi==[1,0,-1,-15,44,-58,48,-26,8,-1,0]
    assert hk==[1,0,-3,-2,8,-3,-2,1,0]
    T=S.symbols('T')
    numerator_i=sum(c*T**i for i,c in enumerate(hi))
    numerator_k=sum(c*T**i for i,c in enumerate(hk))
    assert S.cancel((numerator_i-numerator_k)/(1-T)**7-T*T-T*T/(1-T))==0
    assert S.cancel(numerator_k/(1-T)**3-(1+3*T+3*T*T-T**3-T**4))==0
    return {'field':'Q','term_order':'degree reverse lexicographic; t>s>j>z>ell>n>k',
            'full_restricted_ideal_equals_compact_ideal':True,
            'weights_two_three_already_generate_full_restriction':True,
            'radical_equals_four_explicit_prime_intersection':True,
            'annihilators_and_square_zero_products_checked':True,
            'six_primary_component_intersection_checked':True,
            'embedded_primary_components_irredundant_checked':True,
            'axis_primary_support_and_n_saturation_checked':True,
            'Hilbert_numerator_over_denominator_power_7':hi,
            'radical_Hilbert_numerator_over_denominator_power_7':hk,
            'nilradical_Hilbert_series':'T^2 + T^2/(1-T)',
            't_colon_equals_radical':True,'h_squared_colon_equals_LV_union':True,
            'h_colon_is_strictly_smaller_than_LV_union':True,
            'success_marker_and_absence_of_errors_checked':True}


def geometry_checks():
    variables,forms,compact,union,pl,pv,we,wf,pe,pf=formulae()
    t,s,j,z,ell,n,k=variables
    E_matrix=S.Matrix(pe).jacobian(variables)
    assert E_matrix.rank()==4
    quadratic=wf[-1]
    qvars=(s,z,ell,n)
    qmatrix=S.hessian(quadratic,qvars)/2
    assert qmatrix.det()==1 and qmatrix.rank()==4
    # The nilclasses are independent in degree two modulo the unique quadric.
    quadrics=[forms[name] for name in ('A','B','C')]
    monomials=sorted(set().union(*(set(S.Poly(f,*variables).monoms()) for f in quadrics)))
    assert S.Matrix([[S.Poly(f,*variables).coeff_monomial(m) for m in monomials]
                     for f in quadrics]).rank()==3
    dependency_path=ROOT/'certificates/fivefold_lv_intersection.json'
    dependency=json.loads(dependency_path.read_text())
    dependency_samples=dependency['exact_extra_graph_point_ranks']
    samples=[]
    for name,coordinates,ideal,other in [
        ('E',[4,1,-3,3,2,5,4],pe,pf),
        ('F',[3,1,-1,3,1,S.Rational(17,3),4],pf,pe)]:
        substitution=dict(zip(variables,coordinates))
        assert all(S.expand(f.subs(substitution))==0 for f in ideal)
        assert any(S.expand(f.subs(substitution))!=0 for f in union)
        assert any(S.expand(f.subs(substitution))!=0 for f in other)
        witness=next(record for record in dependency_samples if record['name']==name+'_general')
        assert list(map(S.sympify,witness['common_coordinates_t_s_j_z_ell_n_k']))==coordinates
        assert witness['all_127_equations_vanish'] is True
        assert witness['Jacobian_ranks_through_weights_2_to_5'][-1]==22
        assert S.sympify(witness['Jacobian_minor'])!=0
        samples.append({'support':name,'seven_coordinates':list(map(str,coordinates)),
                        'outside_other_extra_support_and_LV_union_checked':True,
                        'full_Jacobian_rank_22_dependency_point_matched':True})
    return {'E_dimension':3,'E_is_linear_affine_three_space':True,
            'F_dimension':3,'F_quadric_variables':list(map(str,qvars)),
            'F_quadric_matrix':[[str(a) for a in row] for row in qmatrix.tolist()],
            'F_quadric_determinant':'1','F_quadric_rank':4,
            'F_is_integral_normal_rational_threefold_quadric_cone':True,
            'F_singular_locus':'origin',
            'B_C_independent_mod_A_in_degree_two_checked':True,
            'component_identification_samples':samples,
            'full_positive_fibre_regular_threefold_point_dependency':
                'fivefold_lv_intersection.json:exact_extra_graph_point_ranks',
            'full_Jacobian_dependency_certificate_sha256':sha256(dependency_path.read_bytes()).hexdigest(),
            'global_Poisson_component_assignment_not_inferred_from_graph':True}


def compute(singular,source=None):
    if source is None:
        model,_,equations=M.reconstruct()
    else:
        model,equations=source
    assert model==json.loads(M.CERTIFICATE.read_text())
    assert len(equations)==127
    if source is not None:
        offset=0
        for stage in model['stages']:
            if stage['weight']>5:continue
            count=stage['explicit_equation_count']
            assert M.digest_polynomials(equations[offset:offset+count])==stage['equations_sha256']
            offset+=count
        assert offset==127
    ctx=flint.fmpq_mpoly_ctx.get(NAMES)
    point=graph_point(ctx)
    restrictions=[f.compose(*point) for f in equations]
    nonzero=[sum(bool(f) for f,w in zip(restrictions,WEIGHTS) if w==weight) for weight in (2,3,4,5)]
    terms=[sum(len(f) for f,w in zip(restrictions,WEIGHTS) if w==weight) for weight in (2,3,4,5)]
    assert nonzero==[1,46,60,11] and terms==[4,1037,3565,1030]
    serialized=[[[list(map(int,m)),str(c)] for m,c in sorted(f.to_dict().items())] for f in restrictions]
    algebra=check_ideals(singular,restrictions)
    variables,forms,compact,union,pl,pv,we,wf,pe,pf=formulae()
    return {'version':'v0.38','date':'2026-12-08',
            'source_positive_model_sha256':sha256(M.CERTIFICATE.read_bytes()).hexdigest(),
            'all_127_equations_reconstructed_or_supplied_and_source_compared':True,
            'graph_variables':list(NAMES),'graph_normal_coordinates':list(map(str,point)),
            'nonzero_restrictions_by_weight':nonzero,'restriction_terms_by_weight':terms,
            'all_restrictions_sha256':sha256(json.dumps(serialized,separators=(',',':')).encode()).hexdigest(),
            'named_polynomials':{name:str(f) for name,f in forms.items()},
            'compact_ideal_generators':list(map(str,compact)),
            'compact_generator_degrees':[2]+[3]*15,
            'maximal_ideal':'(t,s,j,z,ell,n,k)','axis_prime':'(t,s,j,z,ell,k)',
            'reduced_supports':{'L':list(map(str,pl)),'V':list(map(str,pv)),
                                'E':list(map(str,pe)),'F':list(map(str,pf))},
            'reduced_support_dimensions':[4,4,3,3],
            'nilradical':'(B,C)/I; square zero',
            'nilradical_module':'(R/m)(-2) direct_sum (R/p)(-2)',
            'embedded_primary_components':{'axis':'(I+p^3):n','origin':'I+m^3'},
            'associated_primes':['P_L','P_V','P_E','P_F','p','m'],
            'graph_t_nonzero_is_reduced_with_all_four_supports':True,
            'graph_h_nonzero_equals_known_reduced_LV_union':True,
            'exact_ideal_checks':algebra,'extra_support_geometry':geometry_checks(),
            'closed_graph_is_not_the_entire_positive_fibre':True,
            'full_positive_fibre_primary_decomposition_not_claimed':True,
            'formal_proof_assistant_not_used':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--singular',default=shutil.which('Singular') or 'Singular')
    args=parser.parse_args(); start=time.monotonic()
    result=compute(args.singular)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: complete seven-coordinate graph ideal, four supports, square-zero nilradical, and primary decomposition (%.2fs).'
          %(time.monotonic()-start))
