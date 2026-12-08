#!/usr/bin/env python3
"""Two smooth lower branches at the original E/F intersection.

The whole c=d=0 restriction of the seven-normal completion is computed by
exact weight-2 and weight-4 image elimination. It is
Q[[a,w,u,v,t]]/(u*t,u*v,t*v,v^2,a*v). Two genuine three-parameter Poisson
families give smooth dimension-15 formal branches, alongside the known
Z1 branch. Their pairwise scheme intersections are the same smooth
14-dimensional germ. Exact omega-preserving matrices identify the two
smooth samples with the existing E/F planes in all 126 Euler coordinates.
The exhaustive full seven-variable ideal, its primary structure, and
unibranchness of the global E/F components at the intersection are not
asserted. The existing global component lower bound is unchanged.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sympy as S
from sympy.polys.matrices import DomainMatrix
import verify_fivefold_ef_intersection_local as M

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_ef_lower_branches.json'
P,V,L,F=M.P,M.V,M.L,M.F
G=M.X.G


def encode(row):
    return [[list(i) if isinstance(i,tuple) else i,str(c)] for i,c in sorted(row.items()) if c]


def rational(row,values):
    return {i:F(str(S.sympify(c).subs(values))) for i,c in row.items() if S.sympify(c).subs(values)}


def intersection(left,right,variables):
    z=S.Symbol('auxiliary')
    gb=S.groebner([z*f for f in left]+[(1-z)*f for f in right],z,*variables,order='lex',domain=S.QQ)
    return [f.as_expr() for f in gb.polys if not f.as_expr().has(z)]


def branch_conjugacy(name):
    """Return g,rho,scalar,target-family,u,v at the exact (2,0,3) sample."""
    if name=='T':
        s=S.sqrt(6)
        g=S.Matrix([[S.Rational(1,2),S.Rational(1,2),0,0,0],
                    [s/8,-s/8,0,0,0],
                    [s/4,-s/4,s,0,0],
                    [0,0,0,1,1],
                    [0,0,0,2*s/3,-2*s/3]])
        return g,s,4*s/3,'F',s/3,-S.Rational(5,4)
    if name=='U':
        s=S.sqrt(3)
        g=S.Matrix([[-2+4*s/3,2-s,0,0,0],
                    [-s/2-S.Rational(3,4),3*s/8+S.Rational(3,4),0,0,0],
                    [S.Rational(3,2)-s,-S.Rational(3,2)+3*s/4,-18,0,s/12],
                    [0,0,0,S.Rational(3,4)+s/2,s/2+1],
                    [0,0,0,2-4*s/3,S.Rational(8,3)-4*s/3]])
        return g,S.Integer(-18),-S.Rational(1,36),'E',S.Integer(-8),-24+8*s
    raise ValueError(name)


def verify_branch_identification(name,row):
    """Reconstruct the existing target plane and check the entire group action."""
    row={i:S.Rational(str(c)) for i,c in row.items()}
    g,rho,scalar,target_name,up,vp=branch_conjugacy(name)
    omega=S.zeros(5)
    omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert (g.T*omega*g-omega).applyfunc(S.simplify)==S.zeros(5)
    assert S.simplify(g.det()-rho)==0
    target=G.family(target_name,up,vp)
    transformed=G.A.pullback(g,row,rho)
    assert all(S.simplify(transformed.get(i,0)-scalar*target.get(i,0))==0
               for i in range(126))
    return {
        'source_family':name,
        'source_parameter_order':['a','w','u' if name=='U' else 't'],
        'source_parameter_values':['2','0','3'],
        'source_Euler_coordinates':G.encode(row),
        'omega_preserving_matrix':G.matrix_encode(g),
        'radical_multiplier':str(rho),
        'pullback_scalar':str(scalar),
        'target_family':target_name,
        'target_parameter_values':[str(up),str(vp)],
        'target_Euler_coordinates':G.encode(target),
        'all_126_Euler_coordinates_checked':True,
        'omega_preservation_and_determinant_checked':True,
        'global_component_identification_uses_unique_component_at_smooth_sample':True,
    }


def compute():
    E,_,_,lie=M.C.C.chart_model()
    base={i:F(c) for i,c in M.BASE.items()};q=V.combine(base,E)
    derivative,derivative_certificate=M.X.G.rank_witness([
        P.sparse_column(P.linearized(q,e)) for e in E])
    assert len(derivative)==107
    gw=M.weights([1,-1,-1,-1,1],2)
    byweight={weight:[i for i in derivative.selected if gw[i]==weight] for weight in (0,2,4)}
    assert [len(byweight[k]) for k in (0,2,4)]==[37,28,9]
    a,w,u,v,t=S.symbols('a w u v t');parameters=(a,w,u,v,t)
    base_family={i:S.Rational(str(c)) for i,c in base.items()}
    for scalar,row in [(a,M.NORMALS[0]),(4*w,M.NORMALS[1])]:L.accumulate(base_family,row,scalar)
    context=M.flint.fmpq_mpoly_ctx.get(['a','w','u','v','t'])
    def polynomial_row(row,denominator):
        return {i:context.from_dict({mon:F(str(c)) for mon,c in S.Poly(
            S.cancel(denominator*value),*parameters).terms()}) for i,value in row.items() if value}
    def expression(poly):
        return sum(S.Rational(str(c))*S.prod(x**n for x,n in zip(parameters,mon))
                   for mon,c in poly.to_dict().items()) if poly else S.Integer(0)
    family_tensor=V.combine(polynomial_row(base_family,1),E)
    assert not any(P.linearized(family_tensor,family_tensor))
    solutions={};inverses={};pivot_keys={};block_reports=[]
    for weight,normal_ids in [(2,[4,5]),(4,[6])]:
        ids=byweight[weight];span=L.Span()
        for j,i in enumerate(ids):span.add(P.sparse_column(P.linearized(q,E[i])),j)
        keys=sorted(span.pivots);pivot_keys[weight]=keys
        tensors=[V.combine(M.NORMALS[i],E) for i in normal_ids]+[E[i] for i in ids]
        columns=[P.sparse_column(P.linearized(family_tensor,z)) for z in tensors]
        matrix=S.Matrix([[expression(columns[j].get(key,0)) for j in range(len(tensors))] for key in keys])
        A=matrix[:,len(normal_ids):];B=matrix[:,:len(normal_ids)]
        dm=DomainMatrix.from_Matrix(A).to_field();db=DomainMatrix.from_Matrix(B).convert_to(dm.domain)
        inverse=dm.inv();solution=(-inverse.matmul(db)).to_Matrix().applyfunc(S.factor)
        solutions[weight]=solution;inverses[weight]=inverse.to_Matrix()
        assert all(S.cancel(z)==0 for z in A*solution+B)
        at_origin=A.subs({a:0,w:0}).det();assert at_origin
        block_reports.append({'weight':weight,'image_Euler_indices':ids,'normal_indices':normal_ids,
            'selected_full_Jacobi_coefficient_rows':[[key[0],list(key[1])] for key in keys],
            'image_matrix':M.X.matrix_encode(A),'normal_columns':M.X.matrix_encode(B),
            'image_matrix_determinant_at_origin':str(at_origin),
            'exact_linear_solution':M.X.matrix_encode(solution)})
    row2={}
    for scalar,row in [(u,M.NORMALS[4]),(v,M.NORMALS[5])]:L.accumulate(row2,row,scalar)
    for j,i in enumerate(byweight[2]):L.accumulate(row2,{i:1},solutions[2][j,0]*u+solutions[2][j,1]*v)
    den2=S.lcm([S.denom(S.cancel(value)) for value in row2.values()])
    q2=V.combine(polynomial_row(row2,den2),E)
    square=P.sparse_column(P.linearized(q2,q2))
    rhs=S.Matrix([S.cancel(expression(square.get(key,0))/(2*den2**2)) for key in pivot_keys[4]])
    correction=(-inverses[4]*rhs).applyfunc(S.factor)
    row4={i:t*S.Rational(str(c)) for i,c in M.NORMALS[6].items()}
    for j,i in enumerate(byweight[4]):L.accumulate(row4,{i:1},solutions[4][j,0]*t+correction[j])
    row=base_family.copy();L.accumulate(row,row2,1);L.accumulate(row,row4,1)
    row={i:S.factor(value) for i,value in row.items() if S.cancel(value)}
    denominator=S.lcm([S.denom(S.cancel(value)) for value in row.values()])
    assert denominator.subs(dict.fromkeys(parameters,0))!=0
    full_tensor=V.combine(polynomial_row(row,denominator),E)
    residual=P.sparse_column(P.linearized(full_tensor,full_tensor));polynomials=[]
    for value in residual.values():
        if value:
            numerator=S.cancel(expression(value)/denominator**2).as_numer_denom()[0]
            if numerator and numerator not in polynomials:polynomials.append(numerator)
    order=(t,v,u,a,w)
    weighted=[t*u*(w-3)*(w-2)**2,u*v*(w-3)*(w-2),t*v*(w-3),v**2*(w-3),a*v]
    gb=S.groebner(polynomials,*order,order='grevlex',domain=S.QQ)
    assert gb.polys==S.groebner(weighted,*order,order='grevlex',domain=S.QQ).polys
    closed=[u*t,u*v,t*v,v*v,a*v]
    primary=[[u,v],[v,t],[a,u,t,v*v]]
    inter=intersection(intersection(primary[0],primary[1],parameters),primary[2],parameters)
    assert S.groebner(inter,*parameters,order='grevlex',domain=S.QQ).polys==S.groebner(closed,*parameters,order='grevlex',domain=S.QQ).polys

    families={
        'U':{i:S.factor(value.subs({v:0,t:0})) for i,value in row.items() if value.subs({v:0,t:0})},
        'T':{i:S.factor(value.subs({v:0,u:0})) for i,value in row.items() if value.subs({v:0,u:0})},
    }
    expected_U=base_family.copy()
    for scalar,vector in [(u,M.NORMALS[4]),(w*u/2,{54:1}),(a*u/8,{106:1}),(-u*u*(w-5)/8,{32:1})]:
        L.accumulate(expected_U,vector,scalar)
    expected_T=base_family.copy()
    for scalar,vector in [(t,M.NORMALS[6]),(-w*t,{32:1})]:L.accumulate(expected_T,vector,scalar)
    for name,expected in [('U',expected_U),('T',expected_T)]:
        assert all(S.cancel(families[name].get(i,0)-expected.get(i,0))==0 for i in set(families[name])|set(expected))
    origin_orbits=[P.sparse_column(P.lie_derivative(field,q)) for field in lie]+[P.sparse_column(q)]
    reports={}
    for name,active,normal_ids in [('U',u,[0,1,4]),('T',t,[0,1,6])]:
        rr=families[name];tensor=V.combine(polynomial_row(rr,1),E)
        assert not any(P.linearized(tensor,tensor))
        origin_derivatives=[P.sparse_column(V.combine(M.NORMALS[j],E)) for j in normal_ids]
        _,origin_certificate=M.X.G.rank_witness(origin_orbits+origin_derivatives)
        assert origin_certificate['rank']==15
        values={a:2,w:0,active:3};point=rational(rr,values);qt=V.combine(point,E)
        dd,dc=M.X.G.rank_witness([P.sparse_column(P.linearized(qt,e)) for e in E])
        orbits=[P.sparse_column(P.lie_derivative(field,qt)) for field in lie]
        gg,gc=M.X.G.rank_witness(orbits);hh,hc=M.X.G.rank_witness(orbits+[P.sparse_column(qt)])
        differentials=[P.sparse_column(V.combine(rational({i:S.diff(z,parameter) for i,z in rr.items()},values),E))
                       for parameter in (a,w,active)]
        total,totalc=M.X.G.rank_witness(orbits+[P.sparse_column(qt)]+differentials)
        assert (126-len(dd),len(gg),len(hh),len(total))==(15,13,14,15)
        # Whole-parameter additive stabilizers, not an inference from one sample.
        if name=='U':
            fields=[P.add(p,r,2) for p,r in zip(lie[2],lie[10])],\
                   [P.add({key:u*value for key,value in p.items()},r,8) for p,r in zip(lie[11],lie[10])]
            invariant='16/u'
        else:
            fields=lie[2],lie[10];invariant='0'
        for field in fields:
            assert all(S.expand(z)==0 for z in P.sparse_column(P.lie_derivative(field,V.combine(rr,E))).values())
        N=S.zeros(5);N[0,4]=N[1,3]=1
        MM=S.zeros(5)
        if name=='U':N[2,3]=2;MM[2,3]=8;MM[2,4]=u
        else:MM[2,3]=1
        assert N*N==MM*MM==N*MM==MM*N==S.zeros(5)
        Sform=N[:2,3:5];covector=MM[2:3,3:5]
        pencil_value=S.factor((covector*Sform.inv()*covector.T)[0])
        assert pencil_value==(16*u if name=='U' else 0)
        reports[name]={'parameter_order':['a','w',str(active)],'Euler_coefficients':encode(rr),
            'whole_Jacobi_identity':True,'origin_H_plus_family_rank':origin_certificate,
            'sample_parameters':['2','0','3'],'sample_Euler_coefficients':encode(point),
            'sample_full_tangent_G_H_family_dimensions':[15,13,14,15],
            'sample_full_Jacobi_rank':dc,'sample_G_rank':gc,'sample_H_rank':hc,
            'sample_H_plus_family_rank':totalc,'whole_additive_stabilizer_matrices':[M.X.matrix_encode(N),M.X.matrix_encode(MM)],
            'whole_additive_stabilizer_Lie_invariance_checked':True,
            'pencil_covector_quadratic_value':str(pencil_value),
            'global_component_dimension':15,'generic_connected_G_stabilizer':'Ga^2',
            'identified_existing_component':'E' if name=='U' else 'F',
            'full_Euler_identification':verify_branch_identification(name,point)}
    # All three prime ideals live in the SAME minimal normal coordinates.
    aa,ww,cc,dd,uu,vv,tt=S.symbols('a w c d u v t')
    seven=(aa,ww,cc,dd,uu,vv,tt)
    primes=[[uu,vv,tt],[cc,dd,vv,tt],[cc,dd,uu,vv]]
    pairwise=[]
    for left,right in combinations(range(3),2):
        basis=S.groebner(primes[left]+primes[right],*seven,domain=S.QQ)
        assert list(basis)==[cc,dd,uu,vv,tt]
        pairwise.append({'branches':[left,right],'sum_ideal_generators':list(map(str,basis)),
                         'normal_intersection_dimension':2,'full_intersection_dimension':14})
    sources=['verify_fivefold_ef_lower_branches.py','verify_fivefold_ef_intersection_local.py',
        'verify_fivefold_ef_component.py','verify_fivefold_ef_global.py','verify_fivefold_ef_linear_family.py',
        'verify_fivefold_rho_stabilizers.py','verify_fivefold_constant_strata.py',
        'verify_mixed_pj_seventh_local.py','polyvectors.py']
    return {'date':'2026-12-08','version':'v0.43','field':'Q; Q(sqrt(3),sqrt(6)) for the full Euler identifications',
        'base_Euler_coefficients':encode(base),'full_Jacobi_rank':derivative_certificate,
        'positive_image_weight_counts':[37,28,9],
        'zero_weight_base_coordinate_change':'b=w*(3*c+4-3*a*d/((c+1)*w+2))',
        'zero_weight_base_change_db_dw_at_origin':4,
        'zero_weight_elimination_uses_existing_full_Psi_family':True,
        'closed_restriction':'c=d=0 in the minimal seven-normal completion',
        'closed_parameters':list(map(str,parameters)),'exact_positive_image_blocks':block_reports,
        'weight_four_quadratic_image_correction':list(map(str,correction)),
        'closed_tensor_all_Euler_coefficients':encode(row),
        'closed_tensor_common_denominator':str(denominator),
        'all_full_Jacobi_residual_numerators':list(map(str,polynomials)),
        'exact_residual_ideal_before_localizing_units':list(map(str,weighted)),
        'local_units_inverted':['w-2','w-3'],
        'closed_entire_completed_ideal_generators':list(map(str,closed)),
        'closed_primary_decomposition':[list(map(str,p)) for p in primary],
        'closed_minimal_primes':[['u','v'],['v','t']],
        'closed_embedded_prime':['a','u','t','v'],
        'closed_nilradical':'(v), square zero; free rank one over C[[w]]',
        'closed_full_dimension_including_orbit':15,
        'closed_nil_support_dimension_including_orbit':13,
        'actual_three_parameter_families':reports,
        'known_formal_branch_order':['Z1','E','F'],
        'known_formal_branch_parameterization_order':['Psi','U','T'],
        'known_formal_branch_normal_prime_ideals':[list(map(str,p)) for p in primes],
        'known_formal_branch_dimensions':[16,15,15],
        'minimality_of_U_T_uses_unique_top_Z1_and_dimension_proof':True,
        'pairwise_scheme_intersections':pairwise,
        'common_intersection_all_Euler_coefficients':encode(base_family),
        'two_global_families_are_distinct_uses_whole_additive_pencil_types':True,
        'two_global_families_identified_with_existing_E_F_components':True,
        'identified_E_F_formal_branches_not_asserted_to_exhaust_component_completions':True,
        'E_F_unibranchness_at_the_intersection_asserted':False,
        'no_change_to_global_component_lower_bound':33,
        'full_formal_branch_exhaustiveness_asserted':False,
        'full_seven_normal_primary_structure_asserted':False,
        'closed_nilradical_not_promoted_to_full_nilradical':True,
        'source_sha256':{name:sha256((ROOT/'scripts'/name).read_bytes()).hexdigest() for name in sources}}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: lower E/F formal branches identified in all Euler coordinates; common dimension-14 intersections; exact closed restriction and primary decomposition.')
