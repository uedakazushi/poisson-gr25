#!/usr/bin/env python3
"""All rho-parameter tangent strata and two complete resonant crossings.

Uses all 126 Euler directions over Q and Q(lambda). Smith normal forms over
Q[lambda] certify every rank-drop parameter. Explicit relative families solve
all 109 selected image equations exactly, so the formal inverse-function
argument gives the entire local ideals, not finite jets or closed restrictions.
"""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
import json
import sympy as S
from sympy.matrices.normalforms import smith_normal_form
import verify_fivefold_cubic_thickness as C

R,L,P,V,F = C.R,C.L,C.P,C.V,C.F
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_rho_strata.json'


def weights(diagonal, scalar=0):
    section = [diagonal[i]+diagonal[j] for i,j in C.SECTION_PAIRS]
    return [sum(section[i] for i in indices)+scalar for indices in C.FOURS]


def clean(polyvector):
    return [{m:S.cancel(c) for m,c in row.items() if S.cancel(c) != 0}
            for row in polyvector]


def half_jacobi(pieces):
    result = {}
    for m,p in pieces.items():
        for n,q in pieces.items():
            degree = tuple(x+y for x,y in zip(m,n))
            bracket = P.linearized(p,q)
            result[degree] = P.badd(result.get(degree,[{} for _ in bracket]),
                                   bracket,S.Rational(1,2))
    return {m:P.sparse_column(p) for m,p in
            ((m,clean(p)) for m,p in result.items()) if any(p)}


def smith_data(columns, multiplier, parameter):
    rows = sorted(set().union(*columns))
    matrix = S.Matrix([[S.cancel(multiplier*column.get(r,0))
                        for column in columns] for r in rows])
    assert all(S.denom(c)==1 or S.denom(c).is_number for c in matrix)
    diagonal = smith_normal_form(matrix,domain=S.QQ[parameter])
    nonzero = [S.Poly(diagonal[i,i],parameter,domain=S.QQ)
               for i in range(min(diagonal.shape)) if diagonal[i,i] != 0]
    # lambda is invertible on the stated family; constants and powers of it
    # are units. Keep every other invariant factor, including repetitions.
    factors=[]
    for p in nonzero:
        while p.eval(0)==0:
            p=p.exquo(S.Poly(parameter,parameter,domain=S.QQ))
        p=p.monic()
        if p.degree()>0:factors.append(S.factor(p.as_expr()))
    return len(nonzero),factors


def compute():
    E,_,_,lie=R.W.C.chart_model()
    euler=L.Span()
    for i,e in enumerate(E):euler.add(P.sparse_column(e),i)
    def coordinates(polyvector):
        remainder,row=euler.solve(P.sparse_column(polyvector))
        assert not remainder
        return row
    def local(row):
        q=V.combine(row,E);assert not any(P.linearized(q,q))
        derivative,orbit=L.Span(),L.Span();orows=[]
        for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(q,e)),i)
        for i,field in enumerate(lie):
            r=coordinates(P.lie_derivative(field,q));orows.append(r);orbit.add(r,i)
        Gdim=len(orbit);orbit.add(row,15)
        return q,derivative,orows,Gdim,len(orbit)
    def family_row(value):
        return {i:F(str(c)) for i,c in C.family(S.Rational(value)).items()}

    a=S.symbols('lambda')
    q=V.combine(C.family(a),E)
    D=[P.sparse_column(P.linearized(q,e)) for e in E]
    Gweights=weights([-1,1,0,1,-1])
    Hweights=weights([1,0,0,-1,0],1)
    expected_ranks={-4:3,-3:8,-2:14,-1:20,0:20,1:20,2:14,3:8,4:3}
    half=S.Rational(1,2);quarter=S.Rational(1,4)
    expected_factors={
        -4:[a-S.Rational(3,2)],-3:[(a-1)*(a-half)],
        -2:[a-half,a-half],
        -1:[a-half,(a+1)*(a-half)**2*(a+quarter)],
        0:[a+half,a+half,(a-half)*(a+half),(a-half)**2*(a+half)**2],
        1:[a-half,(a+1)*(a-half)**2*(a+quarter)],
        2:[a-half,a-half],3:[(a-half)*(a-quarter)],4:[a-S.Rational(1,6)]}
    smith={}
    for w in sorted(set(Gweights)):
        rank,factors=smith_data([D[i] for i in range(126) if Gweights[i]==w],a,a)
        assert rank==expected_ranks[w]
        assert len(factors)==len(expected_factors[w])
        assert all(S.expand(f-g)==0 for f,g in zip(factors,expected_factors[w]))
        smith[str(w)]={'generic_rank':rank,'nonunit_invariant_factors':list(map(str,factors))}
    assert sum(expected_ranks.values())==110
    eta=V.combine(C.ETA,E)
    cubic=P.sparse_column(P.linearized(eta,E[26]))
    rank,factors=smith_data([D[i] for i in range(126) if Gweights[i]==0]+[cubic],a,a)
    assert rank==21 and all(S.expand(f-g)==0 for f,g in zip(factors,expected_factors[0]))
    assert len(factors)==len(expected_factors[0])
    # Thus the cubic class remains nonzero in the full cokernel for every a!=0.

    orbit=[P.sparse_column(P.lie_derivative(field,q)) for field in lie]
    orbit += [P.sparse_column(q),P.sparse_column(V.combine({88:1/(4*a*a),119:1},E)),
              P.sparse_column(eta)]
    orbit_smith={}
    for n,generic in [(15,14),(16,14),(17,15),(18,16)]:
        rank,factors=smith_data(orbit[:n],a*a,a)
        expected=[a-half,(a-half)*(a+half)**2]
        assert rank==generic and len(factors)==2
        assert all(S.expand(f-g)==0 for f,g in zip(factors,expected))
        orbit_smith[str(n)]={'generic_rank':rank,'nonunit_invariant_factors':list(map(str,factors))}
    parameters=[S.Rational(1,2),S.Rational(-1,2),S.Integer(-1),S.Rational(-1,4),
                S.Integer(1),S.Rational(1,4),S.Rational(3,2),S.Rational(1,6),S.Integer(2)]
    expected_tangents=[28,20,18,18,17,17,17,17,16]
    table=[]
    for value,tangent in zip(parameters,expected_tangents):
        row=family_row(value);_,derivative,orows,Gdim,Hdim=local(row)
        assert 126-len(derivative)==tangent
        expected_orbit=12 if value==half else (13 if value==-half else 14)
        assert Gdim==Hdim==expected_orbit
        span=L.Span()
        for i,r in enumerate(orows+[row]):span.add(r,i)
        span.add({88:F(str(1/(4*value*value))),119:F(1)},16)
        family_dimension=len(span)
        span.add({i:F(c) for i,c in C.ETA.items()},17)
        assert family_dimension==expected_orbit+1 and len(span)==expected_orbit+2
        table.append({'lambda':str(value),'full_tangent':tangent,'G_orbit':Gdim,
                      'H_orbit':Hdim,'family_plus_orbit':family_dimension})

    # An actual Weyl element exchanges the paired resonances.
    g=S.Matrix([[0,1,0,0,0],[-1,0,0,0,0],[0,0,1,0,0],
                [0,0,0,0,1],[0,0,0,-1,0]])
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert g.T*omega*g==omega and g.det()==1
    pluecker=list(combinations(range(5),2))
    coordinates9=[{0:1},{1:1},{5:-1},{2:1},{3:1},{4:1},{5:1},{6:1},{7:1},{8:1}]
    action=S.zeros(9)
    for i,ij in enumerate(C.SECTION_PAIRS):
        for k,kl in enumerate(pluecker):
            for j,v in coordinates9[k].items():action[i,j]+=v*g.extract(ij,kl).det()
    permutation=[]
    for i in range(9):
        terms=[(j,action[i,j]) for j in range(9) if action[i,j]]
        assert len(terms)==1;permutation.append(terms[0])
    four_indices={I:i for i,I in enumerate(C.FOURS)}
    def pullback(row):
        result={}
        for i,c in row.items():
            image=[permutation[j][0] for j in C.FOURS[i]]
            sign=(-1)**sum(x>y for k,x in enumerate(image) for y in image[k+1:])
            scale=sign*S.prod(permutation[j][1] for j in C.FOURS[i])
            j=four_indices[tuple(sorted(image))]
            result[j]=result.get(j,0)+scale*c
        return {i:S.cancel(c) for i,c in result.items() if S.cancel(c)!=0}
    transformed=pullback(C.family(a));target=C.family(1/(4*a))
    assert set(transformed)==set(target)
    assert all(S.cancel(transformed[i]-target[i])==0 for i in target)
    assert pullback({70:1})=={115:S.Integer(1)}
    assert pullback({35:2,67:1})=={50:S.Integer(2),113:S.Integer(1)}

    # The complete normalizer calculation.  At lambda != +/-1/2 the
    # identity stabilizer is the displayed Gm, so every isomorphism
    # normalizes it.  Its two eigenspaces are either preserved or exchanged.
    A,B,Cc,Dd,rho=S.symbols('A B C D rho')
    determinant=A*Dd-B*Cc
    normalizer=S.Matrix([[A,0,0,0,B],[0,A/determinant,0,B/determinant,0],
                         [0,0,rho,0,0],[0,Cc/determinant,0,Dd/determinant,0],
                         [Cc,0,0,0,Dd]])
    assert (normalizer.T*omega*normalizer-omega).applyfunc(S.cancel)==S.zeros(5)
    normalizer_action=S.zeros(9)
    for i,ij in enumerate(C.SECTION_PAIRS):
        for k,kl in enumerate(pluecker):
            for j,v in coordinates9[k].items():
                normalizer_action[i,j]+=v*normalizer.extract(ij,kl).det()
    output={}
    for index,coefficient in C.family(a).items():
        terms={():coefficient/rho**2}
        for i in C.FOURS[index]:
            new={}
            for indices,value in terms.items():
                for j in range(9):
                    entry=normalizer_action[i,j]
                    if not entry or j in indices:continue
                    target=tuple(sorted(indices+(j,)))
                    sign=(-1)**sum(k>j for k in indices)
                    new[target]=new.get(target,0)+sign*value*entry
            terms=new
        for indices,value in terms.items():
            j=four_indices[indices];output[j]=output.get(j,0)+value
    output={i:S.factor(c) for i,c in output.items() if S.cancel(c)!=0}
    assert S.cancel(output[26]+8*Cc**2/(rho**2*determinant))==0
    assert S.cancel(output[125]-B*Dd**3*(2*a+1)**2/(4*a*determinant**2))==0
    diagonal={i:S.cancel(c.subs({B:0,Cc:0})) for i,c in output.items()
              if S.cancel(c.subs({B:0,Cc:0}))!=0}
    assert set(diagonal)==set(C.family(a))
    for i,c in C.family(a).items():
        assert S.cancel(diagonal[i]-Dd/A*c/(rho**2 if i==103 else 1))==0
    # Check the determinant twist against the actual infinitesimal action
    # of diag(1,1,rho,1,1), which is -1/5 times the third Lie diagonal.
    kernel_weights=weights([0,0,1,0,0],-2)
    for i,e in enumerate(E):
        actual=coordinates(P.lie_derivative(lie[14],e))
        expected={i:F(-5*kernel_weights[i])} if kernel_weights[i] else {}
        assert actual==expected

    # Explicit full relative slices.  (i,j) means t^i u^j.
    kappa=2048*a/(2*a-1)**2
    common={(0,0):q,(1,0):eta,(2,0):V.combine({26:kappa},E)}
    fourth=dict(common);fourth[(0,1)]=E[70]
    third=dict(common)
    third[(0,1)]=V.combine({35:2*a/(2*a-1),67:1},E)
    third[(1,1)]=V.combine({31:-8*a/(3*a-1),
                            5:8*a*(4*a-3)/((2*a-1)**2*(3*a-1))},E)
    third[(2,1)]=V.combine({2:64*a*(4*a-3)/(5*(2*a-1)**2*(3*a-1))},E)
    boundaries=[]
    for base,pieces,multiplicity,xi in [(S.Rational(3,2),fourth,1,{70:F(1)}),
                                       (S.Integer(1),third,2,{35:F(2),67:F(1)})]:
        row=family_row(base);_,derivative,orows,Gdim,Hdim=local(row)
        assert len(derivative)==109 and (Gdim,Hdim)==(14,14)
        full=L.Span()
        for i,r in enumerate(orows):full.add(r,i)
        full.add({88:F(str(1/(4*base*base))),119:F(1)},15)
        full.add({i:F(c) for i,c in C.ETA.items()},16);full.add(xi,17)
        assert len(full)==17
        for i in derivative.selected:assert full.add({i:F(1)},18+i)[0]
        assert len(full)==126
        jacobi=half_jacobi(pieces)
        # All 109 chosen image coordinate equations vanish IDENTICALLY.
        selected=set(derivative.pivots)
        assert all(not (selected & set(coefficients)) for coefficients in jacobi.values())
        # The residual coordinates have distinct joint torus characters.
        supports=set()
        for coefficients in jacobi.values():
            assert not (supports & set(coefficients));supports.update(coefficients)
        witnesses={}
        for (i,j),coefficients in sorted(jacobi.items()):
            for key,coefficient in coefficients.items():
                numerator,denominator=S.fraction(S.cancel(coefficient))
                assert denominator.subs(a,base)!=0
                if i>=3 or (j>=1 and i>=multiplicity):
                    pass
                else:
                    assert j>=1 and numerator.subs(a,base)==0
                if (i,j)==(0,1):
                    quotient=S.cancel(coefficient/(a-base))
                    if S.denom(quotient).subs(a,base)!=0 and quotient.subs(a,base)!=0:
                        witnesses['z*u']=[list(key[0:1])+[list(key[1])],str(S.factor(quotient))]
                if (i,j)==(3,0) and coefficient.subs(a,base)!=0:
                    witnesses['t^3']=[list(key[0:1])+[list(key[1])],str(S.factor(coefficient))]
                if (i,j)==(multiplicity,1) and coefficient.subs(a,base)!=0:
                    witnesses['t^m*u']=[list(key[0:1])+[list(key[1])],str(S.factor(coefficient))]
        assert set(witnesses)=={'z*u','t^3','t^m*u'}
        p=dict(row);L.accumulate(p,xi,1)
        pq,pD,pOrbits,pG,pH=local(p)
        assert (126-len(pD),pG,pH)==(14+multiplicity,15,15)
        quadratic_obstruction=None
        if multiplicity==2:
            normal={i:F(c) for i,c in C.ETA.items()}
            L.accumulate(normal,{5:F(4),31:F(-4)},1)
            normal_polyvector=V.combine(normal,E)
            assert not any(P.linearized(pq,normal_polyvector))
            normal_span=L.Span()
            for i,r in enumerate(pOrbits):normal_span.add(r,i)
            assert normal_span.add(normal,15)[0] and len(normal_span)==16
            quadratic={k:c*F(1,2) for k,c in
                       P.sparse_column(P.linearized(normal_polyvector,normal_polyvector)).items()}
            remainder,_=pD.solve(quadratic)
            assert remainder
            quadratic_obstruction={'normal_Euler_coordinates':C.B.encode(normal),
                                   'nonzero_full_cokernel_coefficients':len(remainder)}
        boundaries.append({'lambda':str(base),'multiplicity_of_second_branch':multiplicity,
                           'full_image_rank':109,'full_coordinate_differential_rank':126,
                           'all_image_equations_vanish_identically':True,
                           'normal_ideal':f'(z*u,t^3,t^{multiplicity}*u)',
                           'ideal_equality_unit_witnesses':witnesses,
                           'nonzero_line_point_Euler_coordinates':C.B.encode(p),
                           'nonzero_line_point_tangent':126-len(pD),'G_H_orbits':[pG,pH],
                           'direct_one_normal_quadratic_obstruction':quadratic_obstruction,
                           'nonzero_line_point_flattening_rank':C.B.flattening(p)['rank']})
    # A third new component at the negative resonance. Its open G orbit is
    # separated from the first smooth component by the intrinsic H-stabilizer
    # line, normalized to have scalar coordinate one.
    xi_negative={91:F(1),42:F(-3),75:F(1,32),43:F(-1,16),73:F(1,16)}
    negative_row=family_row(S.Integer(-1));negative_base=V.combine(negative_row,E)
    negative_direction=V.combine(xi_negative,E)
    assert not any(P.linearized(negative_base,negative_direction))
    assert not any(P.linearized(negative_direction,negative_direction))
    L.accumulate(negative_row,xi_negative,1)
    _,negative_D,negative_orbits,negative_G,negative_H=local(negative_row)
    assert (126-len(negative_D),negative_G,negative_H)==(15,15,15)
    stabilizer=L.Span()
    for i,r in enumerate(negative_orbits+[negative_row]):stabilizer.add(r,i)
    assert stabilizer.relations==[{15:F(1),13:F(-1),12:F(2)}]
    smooth_row={i:F(c) for i,c in boundaries[0]['nonzero_line_point_Euler_coordinates']}
    _,_,smooth_orbits,_,_=local(smooth_row)
    smooth_stabilizer=L.Span()
    for i,r in enumerate(smooth_orbits+[smooth_row]):smooth_stabilizer.add(r,i)
    assert smooth_stabilizer.relations==[{15:F(1),12:F(1,2),13:F(1,2)}]
    x=S.symbols('x')
    negative_matrix=S.diag(2,-1,0,-2,1)
    smooth_matrix=S.diag(half,half,0,-half,-half)
    assert S.trace(negative_matrix)==S.trace(smooth_matrix)==0
    negative_characteristic=S.factor(negative_matrix.charpoly(x).as_expr())
    smooth_characteristic=S.factor(smooth_matrix.charpoly(x).as_expr())
    assert negative_characteristic!=smooth_characteristic
    unresolved_direction={106:F(1),90:F(1,32)}
    unresolved_polyvector=V.combine(unresolved_direction,E)
    assert not any(P.linearized(negative_base,unresolved_polyvector))
    assert not any(P.linearized(unresolved_polyvector,unresolved_polyvector))
    unresolved_row=family_row(S.Integer(-1));L.accumulate(unresolved_row,unresolved_direction,1)
    _,unresolved_D,_,unresolved_G,unresolved_H=local(unresolved_row)
    assert (126-len(unresolved_D),unresolved_G,unresolved_H)==(17,15,15)
    return {'version':'v0.27','date':'2026-12-07','field':'Q and Q(lambda)',
            'all_126_directions_used':True,'Jacobi_Smith_blocks':smith,
            'orbit_and_family_Smith_blocks':orbit_smith,'exact_parameter_strata':table,
            'cubic_cokernel_nonzero_for_all_nonzero_lambda':True,
            'full_triple_completion_on_complement_of_eight_parameters':True,
            'actual_Sp4_involution_matrix':[[int(x) for x in g.row(i)] for i in range(5)],
            'lambda_involution':'1/(4*lambda)',
            'full_G_H_isomorphism_condition':'lambda2=lambda1 or lambda2=1/(4*lambda1)',
            'complete_parameter_invariant':'(2*lambda+1)^2/(8*lambda)',
            'full_G_H_stabilizers_away_from_plus_minus_half':['Gm','Gm^2'],
            'normalizer_forced_coefficients':{'E26':str(output[26]),'E125':str(output[125])},
            'normalizer_radical_scaling_twist_checked_on_all_126_directions':True,
            'complete_resonant_boundaries':boundaries,
            'negative_resonance_smooth_component':{
                'representative_Euler_coordinates':C.B.encode(negative_row),
                'direction_Euler_coordinates':C.B.encode(xi_negative),
                'full_tangent':15,'G_H_orbits':[15,15],'generic_multiplicity':1,
                'H_stabilizer_relation':C.B.encode(stabilizer.relations[0]),
                'normalized_tracefree_G_characteristic_polynomial':str(negative_characteristic),
                'other_smooth_component_characteristic_polynomial':str(smooth_characteristic)},
            'three_new_full_component_dimensions':[15,15,15],'generic_multiplicities':[1,2,1],
            'fivefold_full_component_lower_bound':11,
            'unclassified_negative_resonance_line':{
                'direction_Euler_coordinates':C.B.encode(unresolved_direction),
                'nonzero_point_full_tangent':17,'G_H_orbits':[15,15],
                'component_status_not_claimed':True},
            'full_rho_point_and_negative_resonance_completions_not_determined':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: exact eight rho strata, full isomorphisms, two complete crossings, eleven fivefold components.')
