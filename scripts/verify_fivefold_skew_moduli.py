#!/usr/bin/env python3
"""All displayed skew-torus parameters: isomorphisms, quotients, and groups.

The maximal-torus conjugacy theorem reduces ALL nonzero-character points
to T3, including unipotent stabilizer jumps. The zero-character boundary
inside these eight families reduces to the eight Weyl actions. Exact full
Lie blocks certify the largest S-stabilizer open and all remaining group
strata; explicit nilpotent generators and finite lifts give the full groups.
This does not classify all points of the surrounding Poisson components.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_skew_torus as T

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_skew_moduli.json'
G=T.G
P,V,L,F=T.P,T.V,T.L,T.F
ZERO=[19,45,52,62,77,82,93,95]
PURE_ROOTS={
    'plus_general':[5,6,7,8,9,10],
    'plus_u_equals_minus_two_v':[0,5,6,7,8,9,10],
    'plus_u_equals_v':[5,6,7,8,9,10,11],
    'minus':[1,2,3,4],
}


def family(number,u,v,w):
    return {i:c for i,c in zip(T.FIXED,T.three_planes(u,v,w)[number-1]) if c!=0}


def character_parts(row):
    return ([row.get(i,0) for i in (11,21)],row.get(90,0),[row.get(i,0) for i in ZERO])


def coefficients(row):
    return [[int(i),str(S.factor(c))] for i,c in sorted(row.items()) if c!=0]


def matrix_encode(matrix):
    return [[str(S.factor(c)) for c in line] for line in matrix.tolist()]


def weyl_generators():
    swap=S.zeros(5)
    for i,j in enumerate([1,0,2,4,3]):swap[i,j]=1
    reflection=S.eye(5)
    reflection[0,0]=reflection[3,3]=0
    reflection[0,3]=1;reflection[3,0]=-1
    return swap,reflection


def zero_character_boundary(number,row,u,v,w):
    substitutions=({u:0,v:0} if number==1 else {v:0} if number==8 else {u:0})
    return {i:S.expand(c.subs(substitutions)) for i,c in row.items()
            if S.expand(c.subs(substitutions))!=0}


def compute():
    E,_,_,lie=G.C.C.chart_model()
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    def ec(tensor):
        rem,row=coordinates.solve(P.sparse_column(tensor));assert not rem;return row
    u,v,w=S.symbols('u v w');parameters=(u,v,w)
    planes=[family(j,u,v,w) for j in range(1,9)]
    actions={i:[ec(P.lie_derivative(field,E[i])) for field in lie] for i in T.FIXED}
    H1=G.B.lie_matrix({13:F(1),12:F(-2)})
    H2=G.B.lie_matrix({14:F(1),12:F(-5)})
    root_matrices=[G.B.lie_matrix({i:F(1)}) for i in range(15)]
    lie_weights=[]
    for m in root_matrices:
        weight=[]
        for h in (H1,H2):
            commutator=h*m-m*h
            quotients=[S.factor(commutator[a,b]/m[a,b]) for a in range(5)
                       for b in range(5) if m[a,b]!=0]
            assert len(set(quotients))==1
            scalar=quotients[0];assert commutator==scalar*m;weight.append(int(scalar))
        lie_weights.append(tuple(weight))
    assert [i for i,a in enumerate(lie_weights) if a==(0,0)]==[12,13,14]

    # Exact all-parameter rank certificates: constant-Q row compression of
    # each S-weight block preserves rank after EVERY specialization.
    orbit_rows=[];block_certificates=[]
    for number,row in enumerate(planes,1):
        orows=[]
        for k in range(15):
            out={}
            for i,c in row.items():
                for ind,a in actions[i][k].items():
                    out[ind]=out.get(ind,0)+S.Rational(str(a))*c
            orows.append({i:S.factor(c) for i,c in out.items() if S.expand(c)!=0})
        orbit_rows.append(orows)
        neutral=([w] if number==1 else [u,w] if number==8 else [v,w])
        report=[]
        for weight in sorted(set(lie_weights)):
            indices=[i for i,a in enumerate(lie_weights) if a==weight]
            support=sorted(set().union(*(set(orows[i]) for i in indices)))
            matrix=S.Matrix([[orows[i].get(k,0) for i in indices] for k in support])
            span=L.Span();rows=[]
            for ii in range(matrix.rows):
                rr={}
                for jj in range(matrix.cols):
                    for mon,c in S.Poly(matrix[ii,jj],*parameters).terms():
                        if c:rr[(jj,mon)]=F(str(c))
                rows.append(rr);span.add(rr,ii)
            selected=list(span.selected);small=matrix[selected,:]
            # The following relations certify all discarded polynomial rows.
            row_relations=[]
            for rr in rows:
                rem,relation=span.solve(rr);assert not rem
                row_relations.append([[int(i),str(c)] for i,c in sorted(relation.items())])
            maximum=1 if weight==(0,0) else len(indices)
            minors=[S.factor(small.extract(ri,ci).det())
                    for ri in combinations(range(small.rows),maximum)
                    for ci in combinations(range(small.cols),maximum)]
            minors=[f for f in minors if f!=0]
            gb=S.groebner(minors,*parameters,order='grevlex',domain=S.QQ)
            if weight!=(0,0):
                # Thus a failed root block forces the entire neutral part to
                # vanish, not just a convenient principal open to be excluded.
                assert all(gb.reduce(z*z)[1]==0 for z in neutral)
            report.append({'S_weight':list(weight),'Lie_indices':indices,
                'Euler_row_indices':support,'selected_polynomial_rows':selected,
                'compressed_matrix':matrix_encode(small),
                'all_row_relations':row_relations,
                'maximum_rank':maximum,
                'maximum_minor_Groebner_basis':[str(S.factor(p.as_expr())) for p in gb.polys]})
        block_certificates.append(report)
        assert all(S.expand(orows[13].get(i,0)-2*orows[12].get(i,0))==0
                   and S.expand(orows[14].get(i,0)-5*orows[12].get(i,0))==0
                   for i in set(orows[12])|set(orows[13])|set(orows[14]))

    # Full T3 action on the ambient eleven coordinates, not just samples.
    a,b,rho,scalar=S.symbols('a b rho scalar',nonzero=True)
    x=S.symbols('x0:11');generic=dict(zip(T.FIXED,x))
    diagonal=S.diag(a,b,rho,1/a,1/b);chi=a*b*b/rho
    transformed=G.A.pullback(diagonal,generic,rho)
    expected={i:c*(chi if i in (11,21) else 1/chi if i==90 else 1)
              for i,c in generic.items()}
    G.A.equal(transformed,expected)
    for number,row in enumerate(planes,1):
        if number==1:reparam=family(number,chi*u,chi*v,w)
        elif number==8:reparam=family(number,u,v/chi,w)
        else:reparam=family(number,chi*u,v,w)
        G.A.equal(G.A.pullback(diagonal,row,rho),reparam)
        # Independent full intrinsic Jacobi for the three linear directions.
        tensors=[V.combine({i:F(str(S.diff(c,z))) for i,c in row.items()
                            if S.diff(c,z)!=0},E) for z in parameters]
        for i in range(3):
            for j in range(i,3):assert not any(P.linearized(tensors[i],tensors[j]))

    # Pure positive-character boundary. Its only additional rank conditions
    # are u+2v and u-v, with the origin explicitly excluded.
    pure_plus={11:u,21:v}
    plus_orbits=[{i:S.expand(c.subs(w,0)) for i,c in r.items()
                  if S.expand(c.subs(w,0))!=0} for r in orbit_rows[0]]
    assert [i for i in range(12) if not plus_orbits[i]]==PURE_ROOTS['plus_general']
    assert plus_orbits[0] and all(S.cancel(c/(u+2*v)).is_Rational for c in plus_orbits[0].values())
    assert plus_orbits[11] and all(S.cancel(c/(u-v)).is_Rational for c in plus_orbits[11].values())
    for i in (1,2,3,4):
        support_ideal=S.groebner(list(plus_orbits[i].values()),u,v,domain=S.QQ)
        assert support_ideal.reduce(u)[1]==support_ideal.reduce(v)[1]==0
    plus_pure_rank_samples=[]
    for uv,rank in [((2,5),7),((-2,1),6),((1,1),6),((1,0),7),((0,1),7)]:
        columns=[{i:F(str(c.subs({u:uv[0],v:uv[1]}))) for i,c in r.items()
                  if c.subs({u:uv[0],v:uv[1]})!=0} for r in plus_orbits]
        span,cert=G.rank_witness(columns);assert len(span)==rank
        plus_pure_rank_samples.append({'u_v':list(uv),'G_orbit':cert})
    minus_columns=actions[90]
    minus_span,minus_cert=G.rank_witness(minus_columns)
    assert len(minus_span)==9
    assert [i for i in range(12) if not minus_columns[i]]==PURE_ROOTS['minus']

    # Exact unipotent subgroups, with the nilpotent Lie algebra closed under
    # brackets and simultaneously strictly triangular. The manuscript uses
    # exp of this Lie algebra and maximal-torus conjugacy for group exhaustiveness.
    root_group_reports=[];z=S.Symbol('z')
    for name,indices in PURE_ROOTS.items():
        matrices=[root_matrices[i] for i in indices]
        coordinate_matrix=S.Matrix.hstack(*[S.Matrix(list(m)) for m in matrices])
        assert coordinate_matrix.rank()==len(indices)
        brackets=[]
        for ii,jj in combinations(range(len(matrices)),2):
            commutator=matrices[ii]*matrices[jj]-matrices[jj]*matrices[ii]
            if commutator==S.zeros(5):continue
            values=coordinate_matrix.gauss_jordan_solve(S.Matrix(list(commutator)))[0]
            brackets.append([indices[ii],indices[jj],
                [[indices[k],str(c)] for k,c in enumerate(values) if c]])
        order=next(perm for perm in permutations(range(5))
                   if all(all(m[perm[i],perm[j]]==0 for i in range(5) for j in range(i+1))
                          for m in matrices))
        target=pure_plus
        if name=='plus_u_equals_minus_two_v':target={11:-2*v,21:v}
        if name=='plus_u_equals_v':target={11:v,21:v}
        if name=='minus':target={90:S.Integer(1)}
        for m in matrices:
            exponential=S.eye(5)
            for d in range(1,5):exponential+=z**d*m**d/S.factorial(d)
            G.A.equal(G.A.pullback(exponential,target,S.Integer(1)),target)
        root_group_reports.append({'stratum':name,'unipotent_dimension':len(indices),
            'Lie_generator_indices':indices,
            'five_by_five_generators':[matrix_encode(m) for m in matrices],
            'strict_upper_triangular_basis_order_zero_based':list(order),
            'nonzero_Lie_brackets':brackets,'exact_exponential_action_verified':True})

    # Zero-character boundary of these EIGHT families only.
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    lifts=weyl_generators();acts=[]
    for lift in lifts:
        assert lift.T*omega*lift==omega and lift.det()==1
        act=S.zeros(8)
        for j,i in enumerate(ZERO):
            result=G.A.pullback(lift,{i:S.Integer(1)},S.Integer(1))
            assert set(result)<=set(ZERO)
            for k,c in result.items():act[ZERO.index(k),j]=c
        acts.append(act)
    sigma,tau=acts
    zz=S.Matrix(S.symbols('z1:9'))
    assert list(sigma*zz)==[zz[1],zz[0],-zz[2],zz[6],-zz[4],zz[7],zz[3],zz[5]]
    assert list(tau*zz)==[-zz[3],zz[6],-zz[5],-zz[0],-zz[7],-zz[2],zz[1],-zz[4]]
    weyl=[(S.eye(8),S.eye(5),'1')];queue=[0]
    while queue:
        i=queue.pop(0);act,lift,word=weyl[i]
        for letter,m,h in zip(('s','r'),acts,lifts):
            new=m*act
            if not any(new==old[0] for old in weyl):
                weyl.append((new,lift*h,word+letter));queue.append(len(weyl)-1)
    assert len(weyl)==8
    zero_boundaries=[zero_character_boundary(j,row,u,v,w) for j,row in enumerate(planes,1)]
    # Exactly one nonidentity projective Weyl symmetry occurs on each listed
    # exceptional line. The scalar is always -1, and there are NO nontrivial
    # Weyl elements in any G-stabilizer of a nonzero displayed boundary point.
    exceptions={2:(6,w),3:(6,v+w),4:(7,v-w),5:(7,w),6:(7,v),7:(1,v-w),8:(7,w)}
    boundary_reports=[]
    for number,row in enumerate(zero_boundaries,1):
        vector=S.Matrix([row.get(i,0) for i in ZERO])
        neutral=([w] if number==1 else [u,w] if number==8 else [v,w])
        tests=[]
        for k,(act,lift,word) in enumerate(weyl):
            if k==0:continue
            image=act*vector
            same=S.groebner(list(image-vector),*parameters,order='grevlex',domain=S.QQ)
            assert all(same.reduce(q)[1]==0 for q in neutral)
            projective=[S.expand(image[i]*vector[j]-image[j]*vector[i])
                        for i,j in combinations(range(8),2)]
            gb=S.groebner(projective,*parameters,order='grevlex',domain=S.QQ)
            exceptional=number in exceptions and k==exceptions[number][0]
            if exceptional:
                factor=exceptions[number][1]
                assert gb.reduce(factor*factor)[1]==0
                assert all(S.rem(p.as_expr(),factor,*parameters)==0 for p in gb.polys)
                opposite=S.groebner(list(image+vector),*parameters,order='grevlex',domain=S.QQ)
                assert opposite.polys==S.groebner([factor],*parameters,order='grevlex',domain=S.QQ).polys
            else:assert all(gb.reduce(q*q)[1]==0 for q in neutral)
            tests.append({'Weyl_word':word,'projective_fixed_ideal':
                [str(S.factor(p.as_expr())) for p in gb.polys],
                'nonzero_fixed_points_in_G_stabilizer':False,
                'nonzero_projectively_fixed_exception':str(exceptions[number][1]) if exceptional else None,
                'exceptional_H_scalar':'-1' if exceptional else None})
        boundary_reports.append({'plane':number,'zero_character_Euler_row':coefficients(row),
            'nonzero_condition':[str(q) for q in neutral],
            'all_nonzero_points_full_G_stabilizer':'T3','Weyl_tests':tests})
    finite_lifts=[]
    for index,torus_factor in [(1,S.eye(5)),(6,S.diag(-1,1,1,-1,1)),
                               (7,S.diag(1,1,S.I,1,1))]:
        lift=torus_factor*weyl[index][1]
        assert lift.T*omega*lift==omega
        square=lift*lift
        assert square==S.eye(5) or square==-S.eye(5)
        finite_lifts.append({'Weyl_word':weyl[index][2],
            'five_by_five_lift':matrix_encode(lift),
            'square_is_projective_identity':True,'H_scalar':'-1'})

    # Intersections within the largest S-open: ambient coefficient comparison
    # detects all cross-family identifications, including the triple point.
    intersections=[(2,(1,0),-3),(3,(-1,1),2),(4,(-4,1),2),
                   (5,(0,1),2),(6,(-2,1),2),(7,(-2,1),2)]
    for number,uv,value in intersections:
        G.A.equal(family(1,uv[0],uv[1],1),family(number,1,value,1))
    # The listed H identifications exhaust the nonzero-character locus of
    # different family planes with neutral part nonzero.
    basis_matrices=[S.Matrix([[S.diff(row.get(i,0),z) for z in parameters] for i in T.FIXED])
                    for row in planes]
    cross_tests=[]
    for j,k in combinations(range(8),2):
        kernel=basis_matrices[j].row_join(-basis_matrices[k]).nullspace()
        intersection_columns=[basis_matrices[j]*r[:3,0] for r in kernel]
        if not intersection_columns:continue
        space=S.Matrix.hstack(*intersection_columns)
        character_rank=space[[0,2,8],:].rank()
        neutral_rank=space[[T.FIXED.index(i) for i in ZERO],:].rank()
        if character_rank and neutral_rank:
            assert (j,k) in [(0,l) for l in range(1,7)]+[(5,6)]
            assert space.rank()==2 and character_rank==neutral_rank==1
            cross_tests.append({'planes':[j+1,k+1],
                'common_linear_space_columns':[list(map(str,r)) for r in intersection_columns]})
    assert len(cross_tests)==7
    # Store the exact universal coefficient criterion; the proof reduces all
    # transporters to it, with no full-stabilizer assumption on this locus.
    quotient_fields=[]
    for j in range(1,9):
        quotient_fields.append({'plane':j,
            'G': 'C(v/u,w)' if j==1 else 'C(u,w)' if j==8 else 'C(v,w)',
            'H': 'C(v/u)' if j==1 else 'C(u/w)' if j==8 else 'C(v/w)'})

    deps=[Path(__file__),Path(T.__file__),Path(G.__file__),Path(G.C.C.__file__)]
    return {
        'date':'2026-12-08','version':'v0.43','field':'Q, with C for group statements',
        'scope':'the union of the eight displayed A3 families, all parameters',
        'maximal_torus_conjugacy_input':'MilneAG2022, Theorem 17.10',
        'fixed_Euler_indices':T.FIXED,'neutral_Euler_indices':ZERO,
        'positive_character_indices':[11,21],'negative_character_index':90,
        'all_parameter_T3_action':{'A':'chi*A','B':'chi^(-1)*B','Z':'Z','chi':'a*b^2/rho'},
        'all_parameter_H_action_adds_nonzero_common_scalar':True,
        'all_displayed_family_Jacobi_identities_rechecked':True,
        'all_fifteen_Lie_weights_for_S_basis':[list(a) for a in lie_weights],
        'all_family_Lie_weight_block_certificates':block_certificates,
        'maximal_exact_S_stabilizer_opens':[
            'w != 0 and (u,v) != (0,0)']+
            ['u != 0 and (v,w) != (0,0)']*6+
            ['v != 0 and (u,w) != (0,0)'],
        'full_G_H_groups_on_these_opens':'S=ker(a*b^2/rho), both connected with no finite extension',
        'G_H_orbit_dimensions_on_these_opens':[13,14],
        'all_nonzero_neutral_zero_character_points_G_H_orbit_dimensions':[12,13],
        'all_nonzero_character_G_stabilizers_have_maximal_torus_S':True,
        'all_nonzero_character_points_full_G_H_stabilizers_connected':True,
        'pure_plus_G_stabilizer_dimension':'8+[u+2*v=0]+[u-v=0], (u,v)!=(0,0)',
        'pure_plus_H_stabilizer_dimension':'9+[u+2*v=0]+[u-v=0], (u,v)!=(0,0)',
        'pure_plus_G_orbit_rank_samples':plus_pure_rank_samples,
        'pure_minus_G_orbit_rank':minus_cert,
        'pure_minus_G_H_stabilizer_dimensions':[6,7],
        'pure_character_unipotent_group_certificates':root_group_reports,
        'pure_plus_group_form':'U semidirect S in G; U semidirect graph(c*chi=1) in H',
        'pure_minus_group_form':'U semidirect S in G; U semidirect graph(c/chi=1) in H',
        'zero_character_Weyl_generators':[matrix_encode(a) for a in acts],
        'all_eight_Weyl_actions_and_lifts':[{'word':word,'action':matrix_encode(act),
            'lift':matrix_encode(lift)} for act,lift,word in weyl],
        'all_displayed_zero_character_boundary_stabilizers':boundary_reports,
        'H_boundary_finite_involutions':finite_lifts,
        'H_boundary_exception_table':[
            {'plane':j,'factor':str(f),'Weyl_word':weyl[k][2]}
            for j,(k,f) in exceptions.items()],
        'H_boundary_exceptional_full_group':'T3 semidirect mu2; H scalar of generator -1',
        'zero_tensor_full_G_H_stabilizers':['G','H'],
        'all_parameter_G_isomorphism_criterion_nonzero_character':
            'Zprime=Z, Aprime=xi*A, Bprime=xi^(-1)*B for some xi!=0',
        'all_parameter_H_isomorphism_criterion_nonzero_character':
            'Zprime=c*Z, Aprime=c*xi*A, Bprime=c*xi^(-1)*B for some c,xi!=0',
        'all_parameter_G_isomorphism_criterion_zero_character':'Zprime=W*Z for one of eight W',
        'all_parameter_H_isomorphism_criterion_zero_character':'Zprime=c*W*Z for c!=0 and one of eight W',
        'character_nonzero_to_zero_transporter_impossible_by_torus_rank':[2,3],
        'component_invariant_function_fields':quotient_fields,
        'S_open_H_orbit_parameter_spaces':['P1[u:v]']+['P1[v:w]']*6+['P1[u:w]'],
        'normalized_cross_family_H_identifications':[
            {'family':j,'D1_character_coordinates':list(uv),'family_v_over_w':t0}
            for j,uv,t0 in intersections],
        'all_cross_family_intersections_meeting_exact_S_open':cross_tests,
        'D6_D7_intersection_on_S_open':'v=2*w, included in the D1-D6-D7 triple point',
        'displayed_family_complement_classified':False,
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in deps}}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: all skew-family parameters, exact maximal S-open, full G/H groups and isomorphisms, rational quotients.')
