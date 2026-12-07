#!/usr/bin/env python3
"""Nilpotent zero-base orbit at k=1 and its complete cubic thickening.

Exact calculations retain all 126 Euler directions.  They certify the
polynomial nilpotent orbit, its two normal weights, vanishing quadratic
obstructions and a nonzero pure cubic obstruction.  The upgrade to the
entire completed ring and the support reduction use the mathematical
argument in the associated manuscript, including the known generic rho
completion; a finite jet alone does not prove these conclusions.
"""
from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
from collections import Counter
import json
import sympy as S
import verify_fivefold_rho_strata as T
import verify_mixed_pj_seventh_probe as J

C,R,L,P,V,F=T.C,T.R,T.L,T.P,T.V,T.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_one_branches.json'

def encode(row):
    return [[list(i) if isinstance(i,tuple) else i,str(a)] for i,a in sorted(row.items())]

def positive_zero_fiber(E,derivative,normals,weights,export_singular=None,return_model=False):
    """Eliminate every positive image weight and retain the entire residual."""
    terms={(i,):n for i,n in enumerate(normals)};brackets={};residuals={};stages=[]
    central=T.weights([1,1,0,-1,-1],2)
    def bracket(left,right):
        result={}
        for i,a in left.items():
            for j,b in right.items():
                pair=tuple(sorted((i,j)))
                if pair not in brackets:
                    brackets[pair]=P.sparse_column(P.linearized(E[pair[0]],E[pair[1]]))
                L.accumulate(result,brackets[pair],a*b)
        return result
    for w in range(2,13):
        old=sorted(terms.items());rhs={}
        for ii,(m,left) in enumerate(old):
            for n,right in old[ii:]:
                if sum(weights[i] for i in m+n)!=w:continue
                mon=tuple(sorted(m+n))
                L.accumulate(rhs.setdefault(mon,{}),bracket(left,right),F(1,2) if m==n else F(1))
        new_entries=0
        for mon,col in rhs.items():
            rem,lift=derivative.solve(col)
            assert all(central[i]==w for i in lift)
            if w<=6:
                if lift:L.accumulate(terms.setdefault(mon,{}),lift,F(-1))
            else:assert not lift
            for key,c in rem.items():residuals.setdefault(key,{})[mon]=c;new_entries+=1
        stages.append([w,len(terms),len(rhs),new_entries])
    ordered=sorted(residuals.items());span=L.Span()
    for i,(_,row) in enumerate(ordered):span.add(row,i)
    assert len(terms)==262 and len(ordered)==715 and len(span)==125
    degrees=Counter(len(m) for _,row in ordered for m in row)
    weighted=Counter(sum(weights[i] for i in m) for _,row in ordered for m in row)
    assert max(degrees)==9 and max(weighted)==10
    assert sum(degrees.values())==61813
    selected=[ordered[i][1] for i in span.selected]
    assert all(not span.solve(row)[0] for _,row in ordered)
    def digest(data):return sha256(json.dumps(data,separators=(',',':')).encode()).hexdigest()
    if export_singular is not None:
        polynomials=['+'.join('('+str(c)+')*'+'*'.join('x'+str(i) for i in m)
                              for m,c in sorted(row.items())) for row in selected]
        code='// All 13 positive normals; all image weights 1 through 6 eliminated.\n'
        code+='ring r=0,('+','.join('x'+str(i) for i in range(13))+'),(wp('+','.join(map(str,weights))+'));\n'
        code+='ideal I='+',\n'.join(polynomials)+';\n'
        code+='// std(I) and minAssGTZ(I) are optional additional computations.\n'
        path=Path(export_singular);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(code)
    certificate={'positive_normal_Euler_coordinates':list(map(encode,normals)),
      'positive_normal_weights':weights,'all_image_weights_eliminated_through':6,
      'full_Jacobi_weights_checked_through':12,'weight_stages':stages,
      'corrected_bivector_parameter_monomials':262,'full_nonzero_residual_coefficient_rows':715,
      'independent_residual_generators':125,'coefficient_monomial_entries':61813,
      'actual_maximum_residual_ordinary_degree':9,'actual_maximum_residual_weight':10,
      'coefficient_entry_counts_by_ordinary_degree':list(map(list,sorted(degrees.items()))),
      'coefficient_entry_counts_by_weight':list(map(list,sorted(weighted.items()))),
      'corrected_bivector_sha256':digest([[list(m),encode(r)] for m,r in sorted(terms.items())]),
      'full_residual_sha256':digest([[str(k),encode(r)] for k,r in ordered]),
      'selected_generator_row_indices':span.selected,
      'selected_generators_sha256':digest(list(map(encode,selected))),
      'full_relative_zero_base_dependency_not_reconstructed':True,
      'minimal_prime_decomposition_not_certified':True}
    if return_model:
        return certificate,{'terms':terms,'generators':selected,'normals':normals,'weights':weights}
    return certificate

def compute(export_singular=None,return_model=False):
    E,_,_,lie=R.W.C.chart_model()
    euler=L.Span()
    for i,e in enumerate(E):euler.add(P.sparse_column(e),i)
    def coordinates(p):
        rem,r=euler.solve(P.sparse_column(p));assert not rem;return r
    def local(row):
        p=V.combine(row,E);assert not any(P.linearized(p,p))
        derivative,orbit=L.Span(),L.Span();orows=[]
        for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(p,e)),i)
        for i,v in enumerate(lie):
            rr=coordinates(P.lie_derivative(v,p));orows.append(rr);orbit.add(rr,i)
        Gdim=len(orbit);Grels=list(orbit.relations);orbit.add(row,15)
        return p,derivative,orows,Gdim,len(orbit),Grels,list(orbit.relations)
    qr={i:F(str(c)) for i,c in C.family(S.Rational(1,2)).items()}
    q,D,oq,Gq,Hq,_,_=local(qr)
    assert (126-len(D),Gq,Hq)==(28,12,12)
    n0={100:F(1),69:F(-1)}
    n1={99:F(1),86:F(-1),55:F(1),88:F(2)}
    n2={116:F(1),85:F(1)}
    zero_normals=[n0,n1,n2]
    zero_span=L.Span()
    for rr in oq:zero_span.add(rr,len(zero_span))
    for i,n in enumerate(zero_normals):assert zero_span.add(n,12+i)[0]
    matrices=[]
    for vi in (0,4):
        matrix=S.zeros(3)
        for i,n in enumerate(zero_normals):
            rem,r=zero_span.solve(coordinates(P.lie_derivative(lie[vi],V.combine(n,E))))
            assert not rem
            for k,c in r.items():
                if k>=12:matrix[k-12,i]=S.Rational(str(c))
        matrices.append(matrix)
    assert matrices==[S.Matrix([[0,0,0],[-2,0,0],[0,-1,0]]),
                     S.Matrix([[0,-1,0],[0,0,-2],[0,0,0]])]
    x=S.symbols('x0:3');delta=x[1]**2-4*x[0]*x[2]
    for matrix in matrices:
        assert S.expand(sum(S.diff(delta,x[i])*sum(matrix[i,j]*x[j] for j in range(3))
                            for i in range(3)))==0
    assert matrices[0]*matrices[1]-matrices[1]*matrices[0]==S.diag(-2,0,2)
    equivariant_zero_normals=[n0,{88:F(1),119:F(1)},n2]
    for vi,matrix in zip((0,4),matrices):
        for j,n in enumerate(equivariant_zero_normals):
            expected={}
            for i in range(3):
                L.accumulate(expected,equivariant_zero_normals[i],F(str(matrix[i,j])))
            assert coordinates(P.lie_derivative(lie[vi],V.combine(n,E)))==expected
    # The rho tangent projects nontrivially to the middle adjoint weight.
    rem,r=zero_span.solve({88:F(1),119:F(1)})
    assert not rem and {i:c for i,c in r.items() if i>=12}=={13:F(1)}

    # Q(u)=q+u N0+2u^2 E70 is an exact polynomial Poisson family.
    pieces={(0,0):q,(1,0):V.combine(n0,E),(2,0):V.combine({70:F(2)},E)}
    assert not T.half_jacobi(pieces)
    assert all(not any(P.lie_derivative(lie[4],piece)) for piece in pieces.values())
    cartan=T.weights([-1,1,0,1,-1]);central=T.weights([1,1,0,-1,-1],2)
    assert all(cartan[i]==0 and central[i]==0 for i in qr)
    assert all(cartan[i]==-2 and central[i]==0 for i in n0)
    assert cartan[70]==-4 and central[70]==0
    pr=dict(qr);L.accumulate(pr,n0,F(1));pr[70]=F(2)
    p,Dp,op,Gp,Hp,Gprels,Hprels=local(pr)
    assert (126-len(Dp),Gp,Hp)==(16,14,14)
    assert Gprels==[{4:F(1)}]
    quotient=L.Span()
    for rr in op:quotient.add(rr,len(quotient))
    normals=[];weights=[]
    for w in sorted(set(central)):
        for rr in Dp.relations:
            n={i:c for i,c in rr.items() if central[i]==w}
            if quotient.add(n,len(quotient))[0]:normals.append(n);weights.append(w)
    assert weights==[0,2]
    full=L.Span()
    for rr in op+normals:full.add(rr,len(full))
    for i in Dp.selected:assert full.add({i:F(1)},len(full))[0]
    assert len(full)==126
    zero_ids=[i for i,w in enumerate(central) if w==0]
    zero_tangent=len(zero_ids)-L.rank([P.sparse_column(P.linearized(p,E[i])) for i in zero_ids])
    zero_orbit=L.rank([{i:c for i,c in rr.items() if central[i]==0} for rr in op])
    assert (len(zero_ids),zero_tangent,zero_orbit)==(17,5,4)
    terms={(i,):V.combine(n,E) for i,n in enumerate(normals)};residuals={};stages=[]
    quadratic_lifts=[]
    for degree in (2,3):
        rhs={};old=sorted(terms.items(),key=lambda z:(len(z[0]),z[0]))
        for ii,(m,left) in enumerate(old):
            for n,right in old[ii:]:
                if len(m)+len(n)!=degree:continue
                mon=tuple(sorted(m+n))
                L.accumulate(rhs.setdefault(mon,{}),P.sparse_column(P.linearized(left,right)),
                             F(1,2) if m==n else F(1))
        for mon,col in rhs.items():
            rem,lift=Dp.solve(col)
            for key,c in rem.items():residuals.setdefault(key,{})[mon]=c
            if lift:terms[mon]=V.combine({i:-c for i,c in lift.items()},E)
            if degree==2:quadratic_lifts.append([list(mon),encode({i:-c for i,c in lift.items()})])
        initials=J.initial_rows(residuals)
        assert initials==([] if degree==2 else [{(1,1,1):F(1)}])
        stages.append({'ordinary_degree':degree,'independent_initial_rows':list(map(encode,initials))})
    cubic_rows={k:r for k,r in residuals.items() if r}
    assert cubic_rows and all(set(rr)=={(1,1,1)} for rr in cubic_rows.values())
    # Rebuild all positive normal coordinates at q, without reading an old
    # certificate.  Restriction is made only after the full zero base has
    # been defined; all positive image corrections are still included.
    joint=sorted(set(zip(central,cartan)));quotient=L.Span();positive_normals=[];positive_weights=[]
    project=lambda row,w:{i:c for i,c in row.items() if (central[i],cartan[i])==w}
    for w in joint:
        for row in oq+[qr]:quotient.add(project(row,w),len(quotient))
    for w in joint:
        for row in D.relations:
            normal=project(row,w)
            if quotient.add(normal,len(quotient))[0] and w[0]>0:
                positive_normals.append(normal);positive_weights.append(w[0])
    assert positive_weights==[1]*4+[2]*6+[3]*2+[4]
    positive=positive_zero_fiber(E,D,positive_normals,positive_weights,export_singular,return_model)
    if return_model:positive,model=positive
    certificate={'version':'v0.30','date':'2026-12-07','field':'Q',
      'base_Euler_coordinates':encode(qr),'base_full_tangent':28,'base_G_H_orbits':[12,12],
      'zero_normal_Euler_coordinates':list(map(encode,zero_normals)),
      'equivariant_zero_normal_Euler_coordinates':list(map(encode,equivariant_zero_normals)),
      'equivariant_zero_normal_root_actions_verified_before_quotienting_orbits':True,
      'zero_normal_SL2_root_matrices':[[[str(v) for v in row] for row in m.tolist()] for m in matrices],
      'zero_base_discriminant_initial_form':str(delta),
      'rho_parameter_tangent_zero_normal_coordinates':[[1,'1']],
      'nilpotent_family':'q_half+u*(E100-E69)+2*u^2*E70',
      'full_polynomial_Jacobi_identity':True,'nilpotent_curve_Cartan_weights':[0,-2,-4],
      'nilpotent_curve_root4_fixed_identity':True,
      'nilpotent_point_Euler_coordinates':encode(pr),
      'nilpotent_full_tangent':16,'nilpotent_G_H_orbits':[14,14],
      'nilpotent_G_stabilizer_Lie_relations':list(map(encode,Gprels)),
      'nilpotent_H_stabilizer_Lie_relations':list(map(encode,Hprels)),
      'nilpotent_full_normal_Euler_coordinates':list(map(encode,normals)),
      'nilpotent_full_normal_central_weights':weights,'full_orbit_normal_image_dimension':126,
      'central_fixed_space_tangent_orbit_dimensions':[17,5,4],
      'nilpotent_quadratic_image_corrections':quadratic_lifts,'nilpotent_full_initial_stages':stages,
      'nilpotent_cubic_residual_rows':[[list(k[0])+list(k[1]) if isinstance(k,tuple) and isinstance(k[0],tuple) else str(k),encode(r)] for k,r in sorted(cubic_rows.items())],
      'full_completion_uses_weight_elimination_and_generic_rho_proof':'C[[u1,...,u14,z,t]]/(t^3)',
      'unique_passing_component_uses_manuscript_proof':'C^rho_15',
      'nonrho_formal_branches_supported_on_zero_base_origin_uses_equivariant_slice_proof':True,
      'positive_zero_fiber_full_finite_ideal':positive,
      'positive_zero_fiber_minimal_prime_decomposition_not_certified':True,
      'formal_proof_assistant_not_used':True}
    if return_model:
        model.update({'E':E,'lie':lie,'q':q,'q_row':qr,'derivative':D})
        return certificate,model
    return certificate

if __name__=='__main__':
    ap=ArgumentParser(description=__doc__);ap.add_argument('--write',action='store_true')
    ap.add_argument('--export-singular',metavar='PATH',help='Write the entire 125-generator positive zero-fiber ideal.')
    args=ap.parse_args();result=compute(args.export_singular)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: k=1 nilpotent orbit, full 126-direction normal pair and cubic; full conclusions use the manuscript proof.')
