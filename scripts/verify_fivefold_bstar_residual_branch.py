#!/usr/bin/env python3
"""An exact relative obstruction to a fifth regular branch at b_*.

2026-12-10 / v0.57. Work on x8=0 and 2*x6+x7=0, retaining a=x6.
After inverting a and x0, the full equations of R weights one through five
force two quadratic equations in q=x3/x0^2 with unit resultant at a=0.
The calculations are exact over Q(a). They are not ordinary finite jets.
The manuscript uses R-equivariance to exclude a regular formal branch
with tangent plane span(M0,M6-2*M7). Singular branches are not exhausted.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
from sympy.polys.rings import ring
import verify_fivefold_qstar_boundary_intersection as B
import verify_fivefold_qstar_negative_local as N

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_bstar_residual_branch.json'
K,a,Span=N.K,N.a,N.Span
P,V,L,F=B.P,B.V,B.L,B.Q
R,r,p,q,k=ring('r,p,q,k',K.to_domain())


def rat(value):
    return K(S.Rational(str(value)))


def row_rat(row):
    return {i:rat(c) for i,c in row.items()}


def encode(row):
    return [[i,str(S.factor(c.as_expr()))] for i,c in sorted(row.items()) if c]


def coefficient_basis(rows):
    span=Span()
    for i,polynomial in enumerate(rows.values()):
        span.add(dict(R(polynomial).items()),i)
    result=[]
    for coefficients,_ in span.pivots.values():
        polynomial=R.zero
        for monomial,coefficient in coefficients.items():polynomial[monomial]=coefficient
        result.append(polynomial)
    return span,result


def const_field(polynomial):
    assert not polynomial or set(polynomial)=={(0,0,0,0)}
    return polynomial.get((0,0,0,0),K.zero)


def at_zero(value):
    return S.cancel(value.as_expr()).subs(S.Symbol('a'),0)


def row_digest(row):
    return sha256(json.dumps(encode(row),separators=(',',':')).encode()).hexdigest()


def compute():
    E,lie,base,bt,normals,original,full,weights,model=B.exact_data()
    zero=row_rat(base)
    L.accumulate(zero,row_rat(normals[6]),a)
    L.accumulate(zero,row_rat(normals[7]),-2*a)
    tensor=V.combine(zero,E)
    assert not any(P.linearized(tensor,tensor))
    preferred={key:j for j,key in enumerate(sorted(original.pivots))}
    derivative=Span(key=lambda key:(0,preferred[key]) if key in preferred else (1,key))
    for i in original.selected:
        derivative.add(P.sparse_column(P.linearized(tensor,E[i])),i)
    assert len(derivative)==104
    assert derivative.selected==original.selected
    assert set(derivative.pivots)==set(original.pivots)
    image_determinant=K.one
    for divisor in derivative.divisors:image_determinant*=divisor
    assert at_zero(image_determinant).is_Rational and at_zero(image_determinant)!=0

    # Divide each finite weight-d equation by x0^d after inverting x0.
    # This introduces r=x4/x0, v=x5/x0; it is not a substitution into an
    # arbitrary formal power series.
    A=(5*a**3+9*a*a-2*a)/(5*a**3+a*a-5*a-1)
    D=(a+2)/(a-1)
    v=-A-D*r
    first=row_rat(normals[0])
    L.accumulate(first,row_rat(normals[4]),r)
    L.accumulate(first,row_rat(normals[5]),v)
    rem,lift=derivative.solve(P.sparse_column(P.linearized(tensor,V.combine(first,E))))
    assert not rem
    L.accumulate(first,lift,-1)

    # Independently check that the full weight-one obstruction is precisely
    # the one-dimensional span of v+A+D*r before substituting it.
    general=row_rat(normals[0])
    L.accumulate(general,row_rat(normals[4]),r)
    L.accumulate(general,row_rat(normals[5]),p)
    rem1,_=derivative.solve(P.sparse_column(P.linearized(tensor,V.combine(general,E))))
    sp1,polys1=coefficient_basis(rem1)
    target1=p+A+D*r
    assert len(sp1)==1 and not sp1.solve(dict(target1.items()))[0]

    raw={i:c/F(2) for i,c in P.sparse_column(P.linearized(V.combine(first,E),V.combine(first,E))).items()}
    rem2,_=derivative.solve(raw)
    sp2,polys2=coefficient_basis(rem2)
    f4=-a*(5*a-1)/((a+1)*(5*a+1))
    assert not sp2.solve(dict((r-f4).items()))[0]
    assert not v.compose(r,R(f4))
    assert all(not polynomial.compose(r,R(f4)) for polynomial in rem2.values())
    first={i:const_field(R(coefficient).compose(r,R(f4))) for i,coefficient in first.items()}
    first={i:c for i,c in first.items() if c}
    first_tensor=V.combine(first,E)
    raw={i:c/F(2) for i,c in P.sparse_column(P.linearized(first_tensor,first_tensor)).items()}
    rem,lift=derivative.solve(raw)
    assert not rem
    second={i:R(-c) for i,c in lift.items()}
    for variable,normal in [(p,normals[2]),(q,normals[3])]:
        n=row_rat(normal)
        rem,lift=derivative.solve(P.sparse_column(P.linearized(tensor,V.combine(n,E))))
        assert not rem
        L.accumulate(n,lift,-1)
        L.accumulate(second,n,variable)

    raw=P.sparse_column(P.linearized(first_tensor,V.combine(second,E)))
    rem,lift=derivative.solve(raw)
    sp3,polys3=coefficient_basis(rem)
    assert len(sp3)==1
    pcoef=polys3[0].coeff(p)
    pfunction=-(polys3[0]-p*pcoef)/pcoef
    second={i:pp.compose(p,pfunction) for i,pp in second.items()}
    third={i:(-pp).compose(p,pfunction) for i,pp in lift.items()}
    assert all(not pp.compose(p,pfunction) for pp in rem.values())
    assert at_zero(pfunction)==2*S.Symbol('q')

    fourth={i:k*rat(c) for i,c in normals[1].items()}
    raw=P.sparse_column(P.linearized(tensor,V.combine(fourth,E)))
    L.accumulate(raw,P.sparse_column(P.linearized(first_tensor,V.combine(third,E))),1)
    L.accumulate(raw,P.sparse_column(P.linearized(V.combine(second,E),V.combine(second,E))),F(1,2))
    rem,lift=derivative.solve(raw)
    L.accumulate(fourth,lift,-1)
    sp4,polys4=coefficient_basis(rem)
    assert len(sp4)==1
    kcoef=polys4[0].coeff(k)
    kfunction=-(polys4[0]-k*kcoef)/kcoef
    fourth={i:pp.compose(k,kfunction) for i,pp in fourth.items()}
    assert all(not pp.compose(k,kfunction) for pp in rem.values())
    assert at_zero(kfunction)==3*S.Symbol('q')

    raw=P.sparse_column(P.linearized(first_tensor,V.combine(fourth,E)))
    L.accumulate(raw,P.sparse_column(P.linearized(V.combine(second,E),V.combine(third,E))),1)
    rem,lift=derivative.solve(raw)
    sp5,polys5=coefficient_basis(rem)
    assert len(sp5)==2
    aa,qq=S.symbols('a q')
    rational=[S.factor(polynomial.as_expr()) for polynomial in polys5]
    assert [S.factor(f.subs(aa,0)) for f in rational]==[(qq+1)*(7*qq+1),qq*(qq+3)/3]
    assert all(S.denom(f).subs(aa,0)!=0 for f in rational)
    numerators=[S.fraction(f)[0] for f in rational]
    resultant=S.factor(S.resultant(*numerators,qq))
    D0=(14750*aa**10+97425*aa**9-283195*aa**8-254040*aa**7+
        264392*aa**6+323198*aa**5+98426*aa**4+1800*aa**3-
        2998*aa**2-191*aa+17)
    expected=-8*(aa-1)*(aa+1)**3*(3*aa+1)**5*(5*aa+1)**2*(11*aa+5)*D0**2
    assert S.expand(resultant-expected)==0
    rational_resultant_at_zero=S.resultant(*[f.subs(aa,0) for f in rational],qq)
    assert rational_resultant_at_zero==S.Rational(40,9)
    assert S.Poly(numerators[0],qq).degree()==S.Poly(numerators[1],qq).degree()==2
    # Sylvester determinant certifies an exact Bezout identity over the
    # relative local coefficient ring. Its value at a=0 is a unit.
    sylvester=[]
    for polynomial in numerators:
        coeff=S.Poly(polynomial,qq).all_coeffs()
        sylvester.extend([coeff+[0],[0]+coeff])
    sylvester=S.Matrix(sylvester)
    assert S.factor(sylvester.det()-resultant)==0
    assert resultant.subs(aa,0)==11560

    sources=[Path(__file__),Path(B.__file__),Path(N.__file__),
             ROOT/'certificates/fivefold_qstar_boundary_zero.json',
             ROOT/'certificates/fivefold_qstar_open_local_structure.json']
    return {'date':'2026-12-10','version':'0.57','field':'Q(a)',
        'source_sha256':{str(path.relative_to(ROOT)):sha256(path.read_bytes()).hexdigest() for path in sources},
        'full_model':{'Euler':126,'image':104,'orbit':13,'normal':9,
            'relative_zero_line':encode(zero),'line_entire_Jacobi_zero':True,
            'closed_normal_conditions':['x8=0','2*x6+x7=0'],
            'relative_parameter':'a=x6','selected_image_minor_unit_at_a0':True,
            'selected_image_determinant_at_a0':str(at_zero(image_determinant))},
        'localized_normalization':{'inverted':['a','x0'],
            'operation':'divide each finite weight-d equation by x0^d',
            'positive_ratios':{'r':'x4/x0','v':'x5/x0','p':'x2/x0^2','q':'x3/x0^2','k':'x1/x0^4'},
            'positive_normal_weights':[1,4,2,2,1,1]},
        'exact_weight_elimination':{
            'weight1_equation':'v+'+str(S.factor(A.as_expr()))+'+('+str(S.factor(D.as_expr()))+')*r',
            'weight1_obstruction_span_rank':len(sp1),
            'weight2_obstruction_span_rank_after_weight1':len(sp2),
            'weight2_linear_consequence':'r='+str(S.factor(f4.as_expr())),
            'weight2_remaining_ratio':'v=0','weight2_all_obstructions_vanish_after_consequence':True,
            'entire_weight1_Euler_direction':encode(first),
            'weight3_equation':str(S.factor(polys3[0].as_expr())),
            'p_function':str(S.factor(pfunction.as_expr())),
            'p_function_at_a0':'2*q',
            'weight4_equation':str(S.factor(polys4[0].as_expr())),
            'k_function':str(S.factor(kfunction.as_expr())),
            'k_function_at_a0':'3*q',
            'weight5_equations':list(map(str,rational)),
            'weight5_equations_at_a0':['(q+1)*(7*q+1)','q*(q+3)/3'],
            'weight5_numerator_resultant':str(resultant),
            'weight5_numerator_resultant_at_a0':11560,
            'weight5_rational_resultant_at_a0':'40/9',
            'weight5_Sylvester_matrix':[[str(c) for c in row] for row in sylvester.tolist()],
            'higher_Euler_weights_cannot_change_these_equations':True,
            'finite_ordinary_jet_used_to_predict_all_orders':False,
            'image_row_sha256':{'weight2':row_digest(second),'weight3':row_digest(third),'weight4':row_digest(fourth)}},
        'conclusions':{'closed_relative_localization':'(A/(x8,2*x6+x7))[1/(x0*x6)]=0',
            'radical_consequence':'x0*x6 in radical(I+(x8,2*x6+x7))',
            'regular_formal_branch_with_remaining_tangent_plane_exists':False,
            'remaining_plane':'p+(x8)=span(M0,M6-2*M7)',
            'regular_branch_exclusion_uses':'connected R fixes each prime; equivariant regular graph has x8=0 and g=0',
            'singular_branches_with_this_plane_among_tangent_cone_components_excluded':False,
            'full_tangent_cone_support_determined':False,
            'S4_or_S5_membership_at_bstar_determined':False}}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    report=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    else:assert report==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: exact relative weight-five obstruction; remaining plane is not a regular formal branch')


if __name__=='__main__':main()
