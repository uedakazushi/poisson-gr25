#!/usr/bin/env python3
"""The entire k=1 positive fibre: six reduced branches, with exact certificates.

All 125 equations are reconstructed from the 126 Euler directions.  The
decomposition uses two elementary weight splittings and a seven-variable
chart; no large primary-decomposition call is used.  The SL2 chart-covering
argument and the passage to completed branches are in the manuscript.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import flint
import sympy as S
import verify_fivefold_one_branches as B
import verify_fivefold_kernel_boundary as K

C,R,L,P,V,F=B.C,B.R,B.L,B.P,B.V,B.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_one_positive.json'


def context(names):
    return flint.fmpq_mpoly_ctx.get(tuple(names))


def polynomial(ctx,value=0):
    return flint.fmpq_mpoly(value,ctx)


def monomial_polynomial(ctx,row,n):
    data={}
    for mon,c in row.items():
        exp=[0]*n
        for j in mon:exp[j]+=1
        data[tuple(exp)]=c
    return ctx.from_dict(data)


def monic_unique(polynomials):
    result=[]
    for p in polynomials:
        if p:
            p=p/p.leading_coefficient()
            if p not in result:result.append(p)
    return result


def singular_ideal(name,generators):
    return 'ideal '+name+'='+(',\n'.join(map(str,generators)) or '0')+';\n'


def singular_check(executable,names,code,label):
    header='ring taskRing=0,('+','.join(names)+'),dp;\n'
    footer='"PASS-'+label+'";\nquit;\n'
    with TemporaryDirectory(prefix='fivefold-one-positive-') as directory:
        source=Path(directory)/'check.sing';source.write_text(header+code+footer)
        result=subprocess.run([str(executable),'-q',str(source)],capture_output=True,text=True,timeout=60)
    output=result.stdout+result.stderr
    assert result.returncode==0 and 'PASS-'+label in output,output
    assert not any(token in output for token in ('?','ERROR','error occurred')),output
    return output.strip().splitlines()


def require_zero(expression,label):
    return 'if(size('+expression+')!=0){"ERROR-'+label+'";quit;}\n'


def ideal_equality(executable,names,left,right,label):
    code=singular_ideal('I',left)+singular_ideal('J',right)
    code+='ideal GI=std(I);ideal GJ=std(J);\n'
    code+=require_zero('reduce(I,GJ)',label+'-forward')
    code+=require_zero('reduce(J,GI)',label+'-reverse')
    return singular_check(executable,names,code,label)


def branch_formulas(ctx,which):
    """Normalised chart x0=1, x5=e !=0, x7=e*u."""
    b,e,u=ctx.gens()[:3]
    if which==0:
        c=b*b-2*b*u+2*e-3*u*u
        j=-e*(11*b**4+78*b**3*u+44*b*b*e+258*b*b*u*u
              +156*b*e*u+438*b*u**3+44*e*e+212*e*u*u+287*u**4)/2
    else:
        c=-4*b*b-32*b*u-8*e-48*u*u
        j=e*(24*b**4+320*b**3*u+72*b*b*e+1472*b*b*u*u
             +496*b*e*u+2880*b*u**3+48*e*e+696*e*u*u+2048*u**4)
    v=(2*b*b-4*b*u-2*c+4*e-16*u*u)/5
    d=4*b*b*u+4*b*v+8*b*u*u-2*c*u+8*e*u+2*u*v
    h=e*u;i=e*v
    ell=(i-8*b*h+c*e-6*b*b*e-12*e*e)/2
    emm=(4*b*i-20*c*h-9*d*e+8*b*b*h-4*b*ell-10*b*c*e+96*e*h)/2
    zero=polynomial(ctx);one=zero+1
    return [one,b,c,d,4*e+c,e,zero,h,3*b*d+c*c-40*i,i,ell,emm,j]


def evaluate_model(model,values,direction=None):
    row=dict(model['q_row']) if direction is None else {}
    for mon,term in model['terms'].items():
        if direction is None:
            coefficient=F(1)
            for j in mon:coefficient*=values[j]
        else:
            coefficient=F(0)
            for k,j in enumerate(mon):
                factor=F(direction.get(j,0))
                for ell,i in enumerate(mon):
                    if ell!=k:factor*=values[i]
                coefficient+=factor
        L.accumulate(row,term,coefficient)
    return row


def rank_four_witness(p):
    for numbers in ([1,2,3,4,5,0],[1,2,4,3,5,0],[2,3,5,7,11,0]):
        chart_point=list(map(F,numbers));matrix=[]
        for left in range(5):
            line=[]
            for right in range(5):
                value=F(0)
                for mon,cc in P.entry(p,left,right).items():
                    term=cc
                    for exponent,coordinate in zip(mon,chart_point):term*=coordinate**exponent
                    value+=term
                line.append(value)
            matrix.append(line)
        for indices in combinations(range(5),4):
            determinant=flint.fmpq_mat([[matrix[ii][jj] for jj in indices] for ii in indices]).det()
            if determinant:return list(map(str,chart_point[:5])),[list(indices),str(determinant)]
    raise AssertionError('No rank-four witness at the specified chart points.')


def compute(singular):
    old,model=B.compute(return_model=True)
    assert old==json.loads((ROOT/'certificates/fivefold_one_branches.json').read_text())
    names=tuple('x'+str(i) for i in range(13));ctx=context(names);x=ctx.gens()
    generators=[monomial_polynomial(ctx,row,13) for row in model['generators']]
    weights=model['weights']
    generator_weights=[]
    for row in model['generators']:
        ww={sum(weights[j] for j in mon) for mon in row};assert len(ww)==1
        generator_weights.append(ww.pop())
    three=[p for p,w in zip(generators,generator_weights) if w==3]
    four=[p for p,w in zip(generators,generator_weights) if w==4]
    assert (len(three),len(four))==(10,14)

    # The weight-three equations have radical (a,b,c,d) intersect (U,V,W).
    n3=('a','b','c','d','U','V','W');c3=context(n3)
    a,b,c,d,U,Vv,W=c3.gens();z=polynomial(c3)
    sub=[a,b,c,d,U+a*c,z,Vv,z,W+3*b*d+c*c,z,z,z,z]
    g3=[p.compose(*sub) for p in three]
    full3=context(n3+('e','h','i','L','M','j'))
    aa,bb,cc,dd,uu,vv,ww,ee,hh,ii,ll,mm,jj=full3.gens()
    sub_full=[aa,bb,cc,dd,uu+4*ee+aa*cc,ee,vv,hh,
              ww-40*ii+3*bb*dd+cc*cc,ii,ll,mm,jj]
    assert [p.compose(*sub_full) for p in three]==[
        p.compose(aa,bb,cc,dd,uu,vv,ww) for p in g3]
    displayed_three=[a*U,a*Vv,b*U,d*Vv,c*W,d*W,a*W+16*b*Vv,
                     c*U+16*b*Vv,b*W+4*c*Vv,d*U-8*c*Vv]
    linear_span=L.Span()
    for k,p in enumerate(g3):linear_span.add(p.to_dict(),k)
    assert len(linear_span)==10
    assert all(not linear_span.solve(p.to_dict())[0] for p in displayed_three)
    assert L.rank([p.to_dict() for p in displayed_three])==10
    products=[aa*rr for aa in (a,b,c,d) for rr in (U,Vv,W)]
    code=singular_ideal('I',g3)+singular_ideal('J',products)
    code+='ideal GI=std(I);ideal GJ=std(J);\n'
    code+=require_zero('reduce(I,GJ)','weight3-forward')
    code+='for(int k=1;k<=size(J);k++){if(reduce(J[k]^2,GI)!=0){"ERROR-weight3-square";quit;}}\n'
    singular_check(singular,n3,code,'weight3-radical')

    # On a=b=c=d=0, the weight-four radical is the intersection of two
    # complementary linear three-spaces in the six weight-two variables.
    n6=('r','e','v','h','s','i');c6=context(n6)
    r,e,v,h,s,i=c6.gens();z=polynomial(c6)
    sub=[z,z,z,z,r,e,v,h,s,i,z,z,z]
    g4=[p.compose(*sub) for p in four]
    plus=[r,v-h,s+32*i];minus=[r+8*e,v-3*h,s+16*i]
    code=singular_ideal('I',g4)+singular_ideal('Jp',plus)+singular_ideal('Jm',minus)
    code+='ideal J=intersect(Jp,Jm);ideal GI=std(I);ideal GJ=std(J);\n'
    code+=require_zero('reduce(I,GJ)','weight4-forward')
    code+='for(int k=1;k<=size(J);k++){if(reduce(J[k]^2,GI)!=0){"ERROR-weight4-square";quit;}}\n'
    singular_check(singular,n6,code,'weight4-radical-intersection')

    # The full equations on the plus plane form five small equations.
    nplus=('e','h','i','L','M','F');cp=context(nplus)
    e,h,i,ell,emm,ff=cp.gens();z=polynomial(cp)
    plus_map=[z,z,z,z,z,e,h,h,-32*i,i,ell,emm,ff-32*h*h]
    gp=monic_unique(p.compose(*plus_map) for p in generators)
    jp=[i*ell-h*emm,2*h*ell+e*emm,emm*emm-2*ff*i,
        ell*emm-2*ff*h,ell*ell+ff*e]
    ideal_equality(singular,nplus,gp,jp,'plus-entire-ideal')
    # The sixth symmetric minor is the determinant of its top-left block.
    determinant=e*i+2*h*h
    code=singular_ideal('I',jp)+singular_ideal('J',[ff*determinant,ell*determinant,emm*determinant])
    code+='ideal GI=std(I);\n'+require_zero('reduce(J,GI)','plus-determinant')
    singular_check(singular,nplus,code,'plus-determinant-multiples')
    assert ell*determinant==e*jp[0]+h*jp[1]
    assert emm*determinant==i*jp[1]-2*h*jp[0]
    assert ff*determinant==i*jp[4]-ell*jp[0]-h*jp[3]

    # The other plane has reduced support L=M=0; both squares lie in its
    # entire ideal and every full residual lies in (L,M).
    minus_map=[z,z,z,z,-8*e,e,3*h,h,-16*i,i,ell,emm,ff]
    gm=monic_unique(p.compose(*minus_map) for p in generators)
    jm=[t*y for t in (e,h,i) for y in (ell,emm)]+[ell*ell,ell*emm,emm*emm]
    ideal_equality(singular,nplus,gm,jm,'minus-entire-ideal')

    # On x0!=0 rescale x0=1.  The weight-three equations eliminate U,V,W;
    # two weight-four equations then eliminate x10 and x11 exactly.
    c9=context(('b','c','d','e','h','i','L','M','j'))
    b,c,d,e,h,i,ellvar,emmvar,j=c9.gens();z=polynomial(c9)
    ell0=(i-8*b*h+c*e-6*b*b*e-12*e*e)/2
    emm0=(4*b*i-20*c*h-9*d*e+8*b*b*h-4*b*ellvar-10*b*c*e+96*e*h)/2
    before_elimination=[z+1,b,c,d,4*e+c,e,z,h,3*b*d+c*c-40*i,i,ellvar,emmvar,j]
    assert generators[123].compose(*before_elimination)==-2*(ellvar-ell0)
    assert generators[99].compose(*before_elimination)==-(emmvar-emm0)
    n7=('b','c','d','e','h','i','j');c7=context(n7)
    b,c,d,e,h,i,j=c7.gens();z=polynomial(c7);one=z+1
    ell=(i-8*b*h+c*e-6*b*b*e-12*e*e)/2
    emm=(4*b*i-20*c*h-9*d*e+8*b*b*h-4*b*ell-10*b*c*e+96*e*h)/2
    open_map=[one,b,c,d,4*e+c,e,z,h,3*b*d+c*c-40*i,i,ell,emm,j]
    go=monic_unique(p.compose(*open_map) for p in generators)
    p16=2*b*b*e*e-4*b*e*h-2*c*e*e+4*e**3-5*e*i-16*h*h
    p10=4*b*b*e*h+4*b*e*i+8*b*h*h-2*c*e*h-d*e*e+8*e*e*h+2*h*i
    p0=2*b*b*e*i+4*b*h*i+2*d*e*h+4*e*e*i-i*i
    code=singular_ideal('I',go)+singular_ideal('J',[p16,p10,p0])
    code+='ideal GI=std(I);\n'+require_zero('reduce(J,GI)','chart-membership')
    code+='"chart-GB-size";size(GI);"chart-dimension";dim(GI);\n'
    output=singular_check(singular,n7,code,'chart-membership')
    assert output==['chart-GB-size','53','chart-dimension','4','PASS-chart-membership'],output
    assert all(not p.compose(b,c,d,z,z,z,j) for p in go)

    # For e!=0 put h=e*u.  The first two certificates solve i and d, and
    # the third becomes exactly two linear factors in c.
    nf=('b','c','e','u','j');cf=context(nf);b,c,e,u,j=cf.gens()
    vv=(2*b*b-4*b*u-2*c+4*e-16*u*u)/5
    dd=4*b*b*u+4*b*vv+8*b*u*u-2*c*u+8*e*u+2*u*vv
    factor0=-b*b+2*b*u+c-2*e+3*u*u
    factor1=4*b*b+32*b*u+c+8*e+48*u*u
    assert not p16.compose(b,c,dd,e,e*u,e*vv,j)
    assert not p10.compose(b,c,dd,e,e*u,e*vv,j)
    assert p0.compose(b,c,dd,e,e*u,e*vv,j)==-4*e*e*factor0*factor1/25

    # Each factor gives an entire polynomial graph in b,e,u after e is
    # inverted; include all 125 equations, not only the low-weight ones.
    cb=context(('b','e','u','j'));b,e,u,j=cb.gens()
    branch_data=[]
    for which in (0,1):
        values=branch_formulas(cb,which);jj=values[-1]
        assert all(not p.compose(*values) for p in generators)
        unsolved=list(values);unsolved[-1]=j
        gs=monic_unique(p.compose(*unsolved) for p in generators)
        expected=e*(j-jj)
        assert expected/expected.leading_coefficient() in gs
        assert all(not (p % expected) for p in gs)
        branch_data.append({'normalised_parameters':['b','e','u'],'chart_units':['x0','e'],
                            'coordinate_map_x0_one':list(map(str,values)),
                            'unsolved_entire_ideal_generator':str(expected)})

    # The top five-dimensional graph is an actual solution of all equations.
    ct=context(('a','b','c','d','j'));a,b,c,d,j=ct.gens();z=polynomial(ct)
    top_map=[a,b,c,d,a*c,z,z,z,3*b*d+c*c,z,z,z,j]
    assert all(not p.compose(*top_map) for p in generators)

    # Lowest-weight SL2 matrices are computed from actual Euler brackets,
    # modulo the actual orbit.  They certify the irreducible Sym^3 used to
    # cover every nonzero-A component by the x0!=0 chart.
    E,lie=model['E'],model['lie'];q=model['q'];euler=L.Span();tangent=L.Span()
    for k,ee in enumerate(E):euler.add(P.sparse_column(ee),k)
    for k,field in enumerate(lie):
        rem,row=euler.solve(P.sparse_column(P.lie_derivative(field,q)));assert not rem
        tangent.add(row,k)
    offset=1000
    for k,row in enumerate(model['normals']):tangent.add(row,offset+k)
    matrices=[]
    for root in (0,4):
        matrix=S.zeros(4)
        for column,row in enumerate(model['normals'][:4]):
            rem,euler_row=euler.solve(P.sparse_column(P.lie_derivative(lie[root],V.combine(row,E))))
            assert not rem
            rem,coordinates=tangent.solve(euler_row);assert not rem
            for k,cc in coordinates.items():
                if k>=offset:
                    assert k<offset+4
                    matrix[k-offset,column]=S.Rational(str(cc))
        matrices.append(matrix)
    assert (matrices[0]*matrices[1]-matrices[1]*matrices[0]).eigenvals()=={-3:1,-1:1,1:1,3:1}
    # The orbit-span of the x0 coordinate in the dual representation is all.
    dual_span=S.Matrix.vstack(*[(S.Matrix([[1,0,0,0]])*matrices[1]**k) for k in range(4)])
    if dual_span.det()==0:
        dual_span=S.Matrix.vstack(*[(S.Matrix([[1,0,0,0]])*matrices[0]**k) for k in range(4)])
    assert dual_span.det()!=0

    sample_values={
      'top':[1,0,0,1,0,0,0,0,0,0,0,0,1],
      'open0':[1,0,2,0,6,1,0,0,4,0,-5,0,-22],
      'open1':[1,0,-8,0,-4,1,0,0,-96,4,-8,0,48],
      'minus':[0,0,0,0,-8,1,0,0,-16,1,0,0,1],
      'flat':[0,0,0,0,0,1,0,0,-32,1,0,0,0],
      'veronese':[0,0,0,0,0,-1,F(1,2),F(1,2),-16,F(1,2),1,1,-7]}
    expected={'top':(17,15,16,22),'open0':(16,15,16,28),'open1':(16,15,16,32),
              'minus':(16,14,15,36),'flat':(15,14,15,30),'veronese':(15,14,15,26)}
    samples=[]
    for label,values in sample_values.items():
        values=list(map(F,values));row=evaluate_model(model,values);p=V.combine(row,E)
        assert not any(P.linearized(p,p))
        full_tangent=126-L.rank([P.sparse_column(P.linearized(p,ee)) for ee in E])
        orbit=[P.sparse_column(P.lie_derivative(field,p)) for field in lie]
        G=L.rank(orbit);H=L.rank(orbit+[P.sparse_column(p)]);flattening=K.flattening(row)
        assert (full_tangent,G,H,flattening['rank'])==expected[label]
        chart_point,witness=rank_four_witness(p)
        entry={'name':label,'positive_normal_values':list(map(str,values)),
               'Euler_coordinates':B.encode(row),'full_Jacobi_zero':True,
               'full_tangent_dimension':full_tangent,'G_orbit_dimension':G,'H_orbit_dimension':H,
               'Euler_exterior_flattening':flattening,
               'Poisson_rank_four_chart_point':chart_point,
               'Poisson_rank_four_principal_minor':witness}
        if label in ('flat','veronese'):
            stabilizer_span=L.Span()
            for k,column in enumerate(orbit):stabilizer_span.add(column,k)
            assert len(stabilizer_span.relations)==1
            relation=stabilizer_span.relations[0]
            basis=V.POSITIVE_ROOTS+[{(jj,ii):cc for (ii,jj),cc in mm.items()} for mm in V.POSITIVE_ROOTS]
            basis += [{(2,jj):1} for jj in (0,1,3,4)]
            basis += [{(ii,ii):cc for ii,cc in enumerate(dd)} for dd in V.DIAGONALS]
            stab_matrix=S.zeros(5)
            for k,cc in relation.items():
                for (ii,jj),vv in basis[k].items():stab_matrix[ii,jj]+=S.Rational(str(cc))*vv
            if label=='flat':
                assert stab_matrix**2==S.diag(S.Rational(1,8),S.Rational(1,8),0,S.Rational(1,8),S.Rational(1,8))
                entry['G_H_stabilizer_identity_component_uses_one_dimensional_Lie_algebra']='Gm'
            else:
                assert stab_matrix**2==S.zeros(5) and stab_matrix.rank()==2
                entry['G_H_stabilizer_identity_component_uses_one_dimensional_Lie_algebra']='Ga'
            entry['G_stabilizer_Lie_generator']=B.encode(relation)
            entry['G_stabilizer_Lie_matrix']=[[str(vv) for vv in line] for line in stab_matrix.tolist()]
        if label=='minus':
            family=[{4:-8,5:1},{6:3,7:1},{8:-16,9:1},{12:1}]
            total=orbit+[P.sparse_column(p)]
            total += [P.sparse_column(V.combine(evaluate_model(model,values,direction),E)) for direction in family]
            entry['H_orbit_and_four_parameter_family_differential_rank']=L.rank(total)
            assert entry['H_orbit_and_four_parameter_family_differential_rank']==16
        samples.append(entry)

    # A polynomial stabilizer for the entire minus A4 family.  Its nonzero
    # locus is dense, so the full family and its H-saturation have G-orbits
    # of dimension at most fourteen.  This is an identity, not a rank test
    # at one chosen parameter value.
    cs=context(('e','h','i','j'));e,h,i,j=cs.gens();z=polynomial(cs)
    values=[z,z,z,z,-8*e,e,3*h,h,-16*i,i,z,z,j]
    family_row={k:polynomial(cs,cc) for k,cc in model['q_row'].items()}
    for mon,row in model['terms'].items():
        coefficient=polynomial(cs,1)
        for k in mon:coefficient*=values[k]
        for k,cc in row.items():family_row[k]=family_row.get(k,z)+cc*coefficient
    family_row={k:p for k,p in family_row.items() if p}
    stabilizer={0:i,4:e/2,5:4*i*h,6:2*e*i,7:-2*e*h,12:-h,13:h}
    residual={}
    for root,coefficient in stabilizer.items():
        for k,p in family_row.items():
            column=P.sparse_column(P.lie_derivative(lie[root],E[k]))
            for key,cc in column.items():residual[key]=residual.get(key,z)+cc*p*coefficient
    assert not any(residual.values())
    matrix=[[-h,i,z,z,z],[e/2,h,z,z,z],[z,z,z,z,z],
            [-2*e*h,2*e*i,z,h,-e/2],[2*e*i,4*i*h,z,-i,-h]]
    delta=h*h+e*i/2
    for row in range(5):
        for column in range(5):
            square=sum((matrix[row][k]*matrix[k][column] for k in range(5)),z)
            assert square==(delta if row==column and row!=2 else z)

    return {'date':'2026-12-08','version':'v0.31','field':'Q',
      'source_certificate':'fivefold_one_branches.json',
      'source_all_generators_reconstructed':len(generators),
      'source_generator_weights':list(map(list,sorted(Counter(generator_weights).items()))),
      'weight3_radical_product_generator_square_membership':True,
      'weight3_changed_equations_independent_of_all_other_positive_variables':True,
      'weight4_on_Azero_radical_equals_intersection_of_two_linear_three_spaces':True,
      'weight4_intersection_generator_squares_lie_in_original_ideal':True,
      'plus_entire_ideal':list(map(str,jp)),
      'plus_reduced_primes':['(L,M,F)','all 2x2 minors of [[-e,2h,L],[2h,2i,M],[L,M,F]]'],
      'plus_entire_ideal_is_the_intersection_of_these_two_primes':True,
      'minus_entire_ideal':list(map(str,jm)),
      'minus_entire_ideal_contains_L_and_M_squares_and_is_contained_in_LM':True,
      'chart_L_M_elimination_is_in_the_actual_125_generators':True,
      'nonzero_A_chart_Groebner_size':53,'normalised_chart_dimension':4,
      'chart_membership_certificates':list(map(str,[p16,p10,p0])),
      'open_chart_parametrisations':branch_data,
      'lowest_weight_SL2_root_matrices':[[[str(v) for v in line] for line in m.tolist()] for m in matrices],
      'lowest_weight_x0_dual_cyclic_determinant':str(dual_span.det()),
      'reduced_positive_fibre_component_dimensions_uses_SL2_cover':[5,4,4,4,3,3],
      'reduced_full_completed_branch_dimensions_uses_previous_zero_base_reduction':[17,16,16,16,15,15,15],
      'all_125_equations_checked_on_each_explicit_branch':True,
      'full_zero_base_thickness_not_reconstructed':True,
      'minus_family_polynomial_stabilizer_in_Lie_basis':[[k,str(v)] for k,v in stabilizer.items()],
      'minus_family_polynomial_stabilizer_matrix':[[str(v) for v in row] for row in matrix],
      'minus_family_stabilizer_bracket_identity_verified':True,
      'minus_family_stabilizer_square':'(h^2+e*i/2)*diag(1,1,0,1,1)',
      'minus_family_Euler_polynomials_sha256':sha256(json.dumps([[k,str(p)] for k,p in sorted(family_row.items())]).encode()).hexdigest(),
      'samples':samples,'formal_proof_assistant_not_used':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--singular',default='Singular')
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute(args.singular)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: all 125 equations; six reduced positive branches; seven completed branches use the equivariant manuscript proof.')
