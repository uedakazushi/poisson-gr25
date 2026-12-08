#!/usr/bin/env python3
"""The entire seven-normal E/F intersection ring, including its primary ideal.

Eliminate the weight-2/4 image variables over the exact four-parameter
zero-weight Poisson family. Only pivots invertible at the origin are used.
The resulting ten-generator ideal is formally isomorphic to
(cu-av,cv,dv,d^2u,v^2,uv-du^2,dt-du^2,ct,ut,vt), with w a smooth factor.
All Jacobi coefficient rows are reconstructed; no exploration files or
finite-jet stabilization are used. The manuscript supplies the formal
implicit-function, primaryness, depth and global-branch arguments.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_ef_intersection_local as M

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_ef_full_local.json'
F,P,V,L=M.F,M.P,M.V,M.L
a,c,d,w,u,v,t=S.symbols('a c d w u v t')
BASE_PARAMETERS=(a,c,d,w)
ZERO=(0,0,0)
CTX=M.flint.fmpq_mpoly_ctx.get(['h','c','w'])
HC,CC,WC=CTX.gens()


def digest_polynomials(polynomials):
    data=[[[list(map(int,mon)),str(co)] for mon,co in sorted(p.to_dict().items())] for p in polynomials]
    return sha256(json.dumps(data,separators=(',',':')).encode()).hexdigest()


def constant(poly):
    return poly.to_dict().get(ZERO,F(0))


def flint_polynomial(expression,parameters,context):
    return context.from_dict({mon:F(str(co)) for mon,co in
        S.Poly(S.cancel(expression),*parameters).terms()})


def zero_family():
    delta=(c+1)*w+2;h=a*d/(2*delta);r=w*d/delta;b=w*(3*c+4-6*h)
    coefficients=[(c-2*h)*r*r/2,r*r,2*r,(2*h-3*c-4)*r/2,
        -2*w*h*r*r,(c+1-2*h)*r*r,-2*(1+w*h)*r,(b-6)*r,0,h,-(c+1)*r*r,2*r,2*w*h]
    row={i:S.Rational(str(co)) for i,co in M.BASE.items()}
    for scalar,normal in zip((a,b,c,d),M.NORMALS[:4]):L.accumulate(row,normal,scalar)
    for scalar,image in zip(coefficients,M.FOUR_FAMILY_IMAGES):L.accumulate(row,image,scalar)
    return delta,{i:S.factor(co) for i,co in row.items() if S.cancel(co)}


def weighted_rows(columns,incoming):
    """Keep every full Jacobi row; h denotes a*d, never an inverted d.

    Each original chart coefficient row is already homogeneous for mu.
    The tuple (target weight, h^k*c^l*w^m) uniquely restores a^k*c^l*
    d^(k+target-incoming)*w^m. All restored d exponents are nonnegative.
    """
    raw={}
    for j,column in enumerate(columns):
        for key,poly in column.items():
            for mon,co in poly.items():
                if not co:continue
                target=int(mon[2]-mon[0]+incoming[j])
                weights,coefficients=raw.setdefault(key,(set(),[{} for _ in incoming]))
                weights.add(target);short=(mon[0],mon[1],mon[3])
                coefficients[j][short]=coefficients[j].get(short,F(0))+co
    rows=[]
    for key,(weights,coefficients) in sorted(raw.items()):
        assert len(weights)==1
        target=next(iter(weights))
        rows.append(((key,target),[CTX.from_dict(poly) for poly in coefficients]))
    return rows


def primitive_unit_row(row):
    """Divide common factors only when their value at h=c=w=0 is nonzero."""
    nonzero=[p for p in row if p]
    if not nonzero:return row
    common=nonzero[0]
    for p in nonzero[1:]:
        common=common.gcd(p)
        if common.is_constant():break
    if constant(common):row=[p//common for p in row]
    elif not common.is_constant():
        scalar,factors=common.factor();unit=CTX.constant(scalar)
        for factor,power in factors:
            if constant(factor):unit*=factor**power
        assert constant(unit)
        row=[p//unit for p in row]
    leading=next(p.leading_coefficient() for p in row if p)
    return [p/leading for p in row]


def eliminate_images(rows,incoming,first_image,ids,reduce_row=None):
    work=[(key,primitive_unit_row(row)) for key,row in rows]
    active=set(range(first_image,len(incoming)));steps=[];report=[]
    while active:
        options=[];counts={j:sum(bool(row[j]) for _,row in work) for j in active}
        for i,(key,row) in enumerate(work):
            for j in active:
                pivot=row[j]
                if key[1]==incoming[j] and constant(pivot):
                    nz=sum(bool(p) for p in row)
                    options.append(((len(pivot.to_dict())-1,(nz-1)*(counts[j]-1),nz,len(str(pivot))),i,j))
        assert options
        _,i,j=min(options);key,pivot_row=work.pop(i);pivot=pivot_row[j]
        assert key[1]==incoming[j] and constant(pivot)
        active.remove(j);new=[]
        for row_key,row in work:
            if row[j]:
                coefficient=row[j]
                row=[pivot*p-coefficient*q for p,q in zip(row,pivot_row)]
                row=reduce_row(row,row_key[1]) if reduce_row else primitive_unit_row(row)
            assert not row[j]
            if any(row):new.append((row_key,row))
        work=new;steps.append((key,j,pivot_row))
        report.append({'image_Euler_index':ids[j-first_image],'mu_weight':key[1],
            'pivot_value_at_origin':str(constant(pivot)),
            'pivot_sha256':digest_polynomials([pivot]),'remaining_rows':len(work)})
    return steps,work,report


def restored_row(row,target,incoming,stage):
    """Polynomial normal form by previously established monomial relations."""
    result=0
    for j,poly in enumerate(row[:2 if stage<4 else 4]):
        for (hp,cp,wp),co in poly.to_dict().items():
            dp=hp+target-incoming[j];assert dp>=0
            if stage<4:
                if j==0 and dp>=2:continue
                if j==1 and (dp>=1 or cp>=1):continue
                if stage>=2 and j==0 and cp>=1 and dp>=1:continue
                if stage>=3 and j==0 and cp>=2:continue
                monomial=u if j==0 else v
            else:
                if j==0 and (dp>=2 or (cp>=1 and dp>=1) or (stage>=5 and cp>=2)):continue
                if j==3:continue
                monomial=(t,u*u,u*v,v*v)[j]
            result+=S.Rational(str(co))*a**hp*c**cp*d**dp*w**wp*monomial
    return S.expand(result)


def trim_base_coefficient(poly,target,incoming):
    result=[0,0,0]
    for (hp,cp,wp),co in poly.to_dict().items():
        dp=hp+target-incoming;assert dp>=0
        if cp+dp>1:continue
        slot=0 if cp+dp==0 else (1 if cp else 2)
        result[slot]+=S.Rational(str(co))*a**hp*w**wp
    return [S.factor(p) for p in result]


def module_backsolve(steps,original,incoming,initial,multiply,invert):
    values=initial.copy()
    for key,j,row in reversed(steps):
        value=[0,0,0]
        for i,coefficient in enumerate(row):
            if i==j or not coefficient:continue
            assert i in values
            term=multiply(trim_base_coefficient(coefficient,key[1],incoming[i]),values[i])
            value=[S.cancel(p+q) for p,q in zip(value,term)]
        values[j]=[S.factor(-p) for p in invert(
            trim_base_coefficient(row[j],key[1],incoming[j]),value)]
    for key,row in original:
        value=[0,0,0]
        for i,coefficient in enumerate(row):
            if coefficient:
                term=multiply(trim_base_coefficient(coefficient,key[1],incoming[i]),values[i])
                value=[S.cancel(p+q) for p,q in zip(value,term)]
        assert all(S.cancel(p)==0 for p in value)
    return values


def intersection(ideals,variables):
    auxiliary=S.Symbol('intersection_parameter');result=ideals[0]
    for other in ideals[1:]:
        basis=S.groebner([auxiliary*p for p in result]+[(1-auxiliary)*p for p in other],
                         auxiliary,*variables,order='lex',domain=S.QQ)
        result=[p.as_expr() for p in basis.polys if not p.as_expr().has(auxiliary)]
    return result


def canonical_algebra():
    variables=(c,t,v,d,u,a)
    ideal=[c*u-a*v,c*v,d*v,d*d*u,v*v,u*v-d*u*u,d*t-d*u*u,c*t,u*t,v*t]
    primes=[[u,v,t],[c,d,v,t],[c,d,u,v]]
    embedded=ideal+[c*c,c*d,d*d,u**3,t*t]
    gb=S.groebner(ideal,*variables,order='lex',domain=S.QQ)
    qgb=S.groebner(embedded,*variables,order='lex',domain=S.QQ)
    primary=intersection(primes+[embedded],variables)
    assert S.groebner(primary,*variables,order='lex',domain=S.QQ).polys==gb.polys
    radical=intersection(primes,variables)
    assert S.groebner(radical,*variables,order='lex',domain=S.QQ).polys==\
        S.groebner(ideal+[v,d*u],*variables,order='lex',domain=S.QQ).polys
    annihilators=[]
    for element in [v,d*u,d*u*u]:
        assert gb.reduce(element)[1]!=0
        inter=intersection([ideal,[element]],variables)
        colon=[S.cancel(p/element) for p in inter]
        assert all(S.denom(p)==1 for p in colon)
        ag=S.groebner(colon,*variables,order='lex',domain=S.QQ)
        expected=[c,d,t,v,u*u] if element!=d*u*u else [c,d,t,v,u]
        assert ag.polys==S.groebner(expected,*variables,order='lex',domain=S.QQ).polys
        annihilators.append(list(map(str,ag)))
    for p in [v,d*u]:
        for q in [v,d*u]:assert gb.reduce(p*q)[1]==0
    assert gb.reduce(u*v-d*u*u)[1]==gb.reduce(u*(v-d*u))[1]==0
    assert all(poly.LM(order='lex').exponents[-1]==0 and poly.LC()==1 for poly in gb.polys)
    assert all(poly.LM(order='lex').exponents[-1]==0 and poly.LC()==1 for poly in qgb.polys)
    qbasis=[1,c,d,u,u*u,t,v,d*u,d*u*u]
    leading=[poly.LM(order='lex').exponents for poly in qgb.polys]
    for p in qbasis:
        mon=S.Poly(p,*variables).monoms()[0]
        assert not any(all(i>=j for i,j in zip(mon,lm)) for lm in leading)
    # Enumerate the finite standard monomials in the five P variables.
    from itertools import product
    standard=[]
    for powers in product(range(4),repeat=5):
        mon=tuple(powers)+(0,)
        if not any(all(i>=j for i,j in zip(mon,lm)) for lm in leading):
            standard.append(S.prod(z**n for z,n in zip(variables,mon)))
    assert set(standard)==set(qbasis)
    return ideal,{'canonical_variable_order':list(map(str,variables)),
        'canonical_generators':list(map(str,ideal)),'lex_Groebner_basis':list(map(str,gb)),
        'minimal_primes':[list(map(str,p)) for p in primes],
        'embedded_primary_generators':list(map(str,embedded)),
        'embedded_primary_Groebner_basis':list(map(str,qgb)),
        'embedded_primary_base_free_basis':list(map(str,qbasis)),
        'embedded_primary_base_free_rank':9,'exact_primary_intersection_checked':True,
        'radical_generators':list(map(str,radical)),
        'nilradical_generators':['v','d*u'],'nilradical_square_zero':True,
        'nilradical_base_free_basis':['v','d*u','d*u**2'],'nilradical_base_free_rank':3,
        'nilradical_annihilators':annihilators,
        'nil_module_decomposition':'B[u]/(u^2)*(d*u) + B*(v-d*u), B=C[[a,w]]',
        'all_reduced_branch_pairwise_and_triple_intersections':['c','d','u','v','t'],
        'full_component_dimensions':[16,15,15],'all_reduced_completed_components_regular':True,
        'all_global_components_through_original_point':['Z1','E','F'],
        'E_and_F_reduced_completions_unibranch_uses_excellence_and_branch_identification':True,
        'full_local_dimension':16,'full_tangent_dimension':19,'full_Hilbert_Samuel_multiplicity':1,
        'full_depth':14,'full_Cohen_Macaulay':False,'full_embedded_associated_prime_dimension':14,
        'full_nilradical_support_dimension':14}


def compute():
    E,_,_,lie=M.C.C.chart_model();base={i:F(co) for i,co in M.BASE.items()}
    q=V.combine(base,E)
    derivative,derivative_certificate=M.X.G.rank_witness([
        P.sparse_column(P.linearized(q,e)) for e in E])
    assert len(derivative)==107
    gw=M.weights([1,-1,-1,-1,1],2);hw=M.weights([1,0,0,-1,0],1)
    ids2=[i for i in derivative.selected if gw[i]==2]
    ids4=[i for i in derivative.selected if gw[i]==4]
    ids0=[i for i in derivative.selected if gw[i]==0]
    assert [len(ids0),len(ids2),len(ids4)]==[37,28,9]
    delta,family=zero_family();ctx4=M.flint.fmpq_mpoly_ctx.get(['a','c','d','w'])
    numerator={i:flint_polynomial(2*delta**3*co,BASE_PARAMETERS,ctx4) for i,co in family.items()}
    family_tensor=V.combine(numerator,E)
    assert not any(P.linearized(family_tensor,family_tensor))
    for i,poly in numerator.items():
        assert gw[i]==0 and all(mon[2]-mon[0]==hw[i] for mon in poly.to_dict())
    assert all(i in ids0 for row in M.FOUR_FAMILY_IMAGES for i in row)
    origin=dict.fromkeys(BASE_PARAMETERS,0)
    assert {i:F(str(co.subs(origin))) for i,co in family.items() if co.subs(origin)}==base

    incoming2=[1,2]+[hw[i] for i in ids2]
    columns2=[P.sparse_column(P.linearized(family_tensor,z)) for z in
              [V.combine(M.NORMALS[i],E) for i in [4,5]]+[E[i] for i in ids2]]
    raw2=weighted_rows([{key:p.to_dict() for key,p in col.items()} for col in columns2],incoming2)
    original2=[(key,primitive_unit_row(row)) for key,row in raw2]
    steps2,residual2,report2=eliminate_images(original2,incoming2,2,ids2)
    assert len(steps2)==28 and all(not any(row[2:]) for _,row in residual2)
    # Four exact module generators, extracted using only units.
    dv_index=next(i for i,(key,row) in enumerate(residual2)
                  if key[1]==3 and not row[0] and row[1]==CTX.constant(1))
    cv_index=next(i for i,(key,row) in enumerate(residual2)
                  if key[1]==2 and not row[0] and row[1]==HC-CC*((CC+1)*WC+2))
    d2u_index=next(i for i,(key,row) in enumerate(residual2) if key[1]==3 and constant(row[0]))
    # dv=0; (ad-c*delta)v=0 gives cv=0; the next row gives d²u=0.
    reduced1=[restored_row(row,key[1],incoming2,1) for key,row in residual2]
    cdu_candidates=[]
    for i,f in enumerate(reduced1):
        if not f:continue
        quotient=S.cancel(f/(c*d*u))
        if S.denom(quotient)==1 and not quotient.has(u,v,t) and quotient.subs(origin)!=0:
            cdu_candidates.append((S.count_ops(quotient),i,quotient))
    _,cdu_index,cdu_unit=min(cdu_candidates)
    # Multiply a mu=1 relation by c; cv=cdu=0 leaves a unit times c²u.
    L2=(w*w-4)*c*u+(2-w)*a*d*u-(w+2)*a*v
    candidates=[]
    for i,(key,row) in enumerate(residual2):
        if key[1]!=1:continue
        f=restored_row(row,key[1],incoming2,3)
        if not f:continue
        coefficient=S.Poly(f,a,c,d,u,v).coeff_monomial(a*v)
        multiplier=S.cancel(-coefficient/(w+2))
        if multiplier.subs(w,0)==0:continue
        assert S.cancel(f-multiplier*L2)==0
        earlier=restored_row(row,key[1],incoming2,2)
        c2_unit=S.cancel(S.diff(earlier,u).subs({d:0,v:0})/c)
        assert S.denom(c2_unit)==1 and not c2_unit.has(u,v,t) and c2_unit.subs(origin)!=0
        candidates.append((S.count_ops(multiplier),i,c2_unit,multiplier))
    _,l2_index,c2_unit,l2_multiplier=min(candidates)

    def multiply2(coefficient,value):
        f0,fc,fd=coefficient;A,B,C=value
        return [S.cancel(f0*A),S.cancel(f0*B+(fc*a/(w+2)+fd)*A),
                S.cancel(f0*C+fc*a*A/(w-2))]
    def inverse2(coefficient,value):
        f0,fc,fd=coefficient;A,B,C=value
        assert f0.subs({a:0,w:0})!=0
        return [S.cancel(A/f0),S.cancel(B/f0-(fc*a/(w+2)+fd)*A/f0**2),
                S.cancel(C/f0-fc*a*A/((w-2)*f0**2))]
    values2=module_backsolve(steps2,original2,incoming2,{0:[S.Integer(1),0,0],1:[0,0,S.Integer(1)]},
                            multiply2,inverse2)
    row2={}
    for scalar,normal in [(u,M.NORMALS[4]),(v,M.NORMALS[5])]:L.accumulate(row2,normal,scalar)
    for j,i in enumerate(ids2,2):L.accumulate(row2,{i:1},values2[j][0]*u+values2[j][1]*d*u+values2[j][2]*v)
    row2={i:S.factor(co) for i,co in row2.items() if S.cancel(co)}
    assert len(row2)==15
    denominator2=S.lcm([S.denom(S.cancel(co)) for co in row2.values()])
    assert denominator2.subs(w,0)!=0

    # Weight four: the degree-two part of the weight-two module is
    # generated by u²,du²,uv,v²; cv=dv=d²u=0 and av²=0 are retained.
    parameters6=BASE_PARAMETERS+(u,v)
    ctx6=M.flint.fmpq_mpoly_ctx.get(list(map(str,parameters6)))
    fp6=lambda expression:flint_polynomial(expression,parameters6,ctx6)
    base6=V.combine({i:fp6(2*delta**3*co) for i,co in family.items()},E)
    q2num=V.combine({i:fp6(denominator2*co) for i,co in row2.items()},E)
    linear4=[P.sparse_column(P.linearized(base6,z)) for z in
             [V.combine(M.NORMALS[6],E)]+[E[i] for i in ids4]]
    columns4=[{} for _ in range(4+len(ids4))]
    for j,column in enumerate(linear4):
        out=0 if j==0 else j+3
        for key,poly in column.items():
            terms=(poly*fp6(denominator2**2)).to_dict()
            assert all(mon[4:]==(0,0) for mon in terms)
            columns4[out][key]={mon[:4]:co for mon,co in terms.items()}
    square2=P.sparse_column(P.linearized(q2num,q2num))
    for key,poly in square2.items():
        for mon,co in (poly*fp6(delta**3)).to_dict().items():
            j={(2,0):1,(1,1):2,(0,2):3}[mon[4:]]
            target=columns4[j].setdefault(key,{})
            target[mon[:4]]=target.get(mon[:4],F(0))+co
    incoming4=[2,2,3,4]+[hw[i] for i in ids4]
    raw4=weighted_rows(columns4,incoming4);unit_denominator=WC*WC-4
    def reduce_module4(row,target):
        result=[p*unit_denominator for p in row]
        result[1]=CTX.constant(0);result[2]=CTX.constant(0);result[3]=CTX.constant(0)
        for j in (1,2,3):
            for (hp,cp,wp),co in row[j].to_dict().items():
                dp=hp+target-incoming4[j];assert dp>=0
                monomial=CTX.from_dict({(hp,0,wp):co})
                if j==1:
                    if cp+dp>1:continue
                    if cp==0:result[1]+=monomial*unit_denominator
                    else:
                        result[1]+=monomial*HC*(WC-2)
                        result[2]+=monomial*HC*(WC+2)
                elif j==2:
                    if cp==0 and dp==0:result[2]+=monomial*unit_denominator
                elif cp==0 and dp==0 and hp==0:result[3]+=monomial*unit_denominator
        return primitive_unit_row(result)
    original4=[(key,reduce_module4(row,key[1])) for key,row in raw4]
    steps4,residual4,report4=eliminate_images(original4,incoming4,4,ids4,reduce_module4)
    assert len(steps4)==9 and all(not any(row[4:]) for _,row in residual4)
    v2_index=next(i for i,(key,row) in enumerate(residual4)
                  if key[1]==4 and not any(row[:3]) and row[3]==CTX.constant(1))
    d2t_index=next(i for i,(key,row) in enumerate(residual4)
                   if key[1]==4 and constant(row[0]) and not row[1] and not row[2])
    cdt_index=next(i for i,(key,row) in enumerate(residual4)
                   if key[1]==3 and row[0]==HC-2*CC*((CC+1)*WC+2) and not any(row[1:]))
    c2t_candidates=[]
    for i,(key,row) in enumerate(residual4):
        if key[1]!=2:continue
        f=restored_row(row,key[1],incoming4,4)
        unit=S.cancel(S.diff(f,t).subs(d,0)/c)
        if S.denom(unit)==1 and unit.subs(origin)!=0:c2t_candidates.append((S.count_ops(unit),i,unit))
    _,c2t_index,c2t_unit=min(c2t_candidates)
    reduced4=[S.factor(restored_row(row,key[1],incoming4,5)) for key,row in residual4]
    mu3=[(i,f) for i,((key,_),f) in enumerate(zip(residual4,reduced4)) if key[1]==3 and f]
    matrix3=S.Matrix([[S.Poly(f,d,t,u,v).coeff_monomial(z) for z in [d*t,d*u*u,u*v]]
                      for _,f in mu3])
    assert all(S.cancel(f-sum(matrix3[j,k]*z for k,z in enumerate([d*t,d*u*u,u*v])))==0
               for j,(_,f) in enumerate(mu3))
    selected3=matrix3[:,[0,2]].subs(w,0).T.rref()[1]
    assert len(selected3)==2
    pivot3=matrix3.extract(selected3,[0,2]);rhs3=-matrix3.extract(selected3,[1])
    assert pivot3.subs(w,0).det()!=0
    solved3=(pivot3.inv()*rhs3).applyfunc(S.factor)
    kappa=-2*(w-2)/(3*(w-3)*(w+2));ell=-(w-2)/(12*(w-1))
    mu=(w-2)/(12*(w-3)*(w-1)*(w+2))
    assert S.cancel(solved3[0]-ell)==S.cancel(solved3[1]-kappa)==0
    f=reduced4[c2t_index]
    coefficient=S.Poly(f,a,c,d,u,v,t).coeff_monomial(c*t)
    assert coefficient.subs(w,0)!=0
    remainder=S.cancel(f-coefficient*c*t)
    expected=S.cancel(remainder.subs({t:ell*u*u,v:kappa*d*u},simultaneous=True))
    assert S.cancel(expected+coefficient*mu*a*d*u*u)==0
    c_u2=S.factor(1/(w+2)+kappa/(w-2))
    def multiply4(coefficient,value):
        f0,fc,fd=coefficient;A,B,C=value
        return [S.cancel(f0*A),S.cancel(f0*B),
                S.cancel(f0*C+(fc*mu*a+fd*ell)*A+(fc*c_u2*a+fd)*B)]
    def inverse4(coefficient,value):
        f0,fc,fd=coefficient;A,B,C=value
        assert f0.subs({a:0,w:0})!=0
        return [S.cancel(A/f0),S.cancel(B/f0),
                S.cancel(C/f0-((fc*mu*a+fd*ell)*A+(fc*c_u2*a+fd)*B)/f0**2)]
    values4=module_backsolve(steps4,original4,incoming4,
        {0:[S.Integer(1),0,0],1:[0,S.Integer(1),0],2:[0,0,kappa],3:[0,0,0]},multiply4,inverse4)
    row4={i:t*S.Rational(str(co)) for i,co in M.NORMALS[6].items()}
    for j,i in enumerate(ids4,4):L.accumulate(row4,{i:1},values4[j][0]*t+values4[j][1]*u*u+values4[j][2]*d*u*u)
    row4={i:S.factor(co) for i,co in row4.items() if S.cancel(co)}
    assert len(row4)==5

    # There are only weights six and eight left. No truncation is made.
    parameters_high=(a,d,w,u,v,t)
    ctx_high=M.flint.fmpq_mpoly_ctx.get(list(map(str,parameters_high)))
    denominator4=S.lcm([S.denom(S.cancel(co)) for co in row4.values()])
    assert denominator4.subs(w,0)!=0
    high2=V.combine({i:flint_polynomial(denominator2*co,parameters_high,ctx_high) for i,co in row2.items()},E)
    high4=V.combine({i:flint_polynomial(denominator4*co,parameters_high,ctx_high) for i,co in row4.items()},E)
    def reduce_high(poly):
        result=0
        for (ap,dp,wp,up,vp,tp),co in poly.to_dict().items():
            coefficient=S.Rational(str(co))*a**ap*w**wp
            if vp>=2 or (dp>=1 and vp>=1) or (dp>=2 and up>=1):continue
            if vp==1 and up>=1:
                vp=0;dp+=1;up+=1;coefficient*=kappa
            if dp>=1 and tp>=1:
                up+=2*tp;coefficient*=ell**tp;tp=0
            if (dp>=1 and vp>=1) or (dp>=2 and up>=1):continue
            result+=coefficient*d**dp*u**up*v**vp*t**tp
        return S.factor(result)
    raw6=P.sparse_column(P.linearized(high2,high4))
    residual6=[]
    for poly in raw6.values():
        reduced=S.factor(reduce_high(poly)/(denominator2*denominator4))
        if reduced and reduced not in residual6:residual6.append(reduced)
    high_basis=[u*t,v*t,d*u**3]
    matrix6=S.Matrix([[S.factor(S.Poly(f,u,v,t,d).coeff_monomial(z)) for z in high_basis]
                      for f in residual6])
    assert all(S.cancel(f-sum(matrix6[i,j]*z for j,z in enumerate(high_basis)))==0
               for i,f in enumerate(residual6))
    origin6=matrix6.subs({a:0,w:0});assert origin6.rank()==3
    selected6=origin6.T.rref()[1];minor6=S.factor(origin6[list(selected6),:].det())
    assert minor6!=0
    assert not any(P.linearized(high4,high4))

    original_ideal=[c*u-a*d*u/(w+2)-a*v/(w-2),c*v,d*v,d*d*u,
        v*v,u*v-kappa*d*u*u,d*t-ell*d*u*u,c*t-mu*a*d*u*u,u*t,v*t]
    # du³ follows already from dt-ell*du² and ut, since ell(0) != 0.
    assert ell.subs(w,0)!=0
    canonical,algebra=canonical_algebra()
    gamma=S.factor(mu/ell)
    shift=S.factor((1/(w+2)-gamma)*(w-2))
    K=S.factor(kappa+shift);B=1/(w-2)
    assert gamma==-1/((w-3)*(w+2))
    assert S.cancel(shift-(w-2)**2/((w-3)*(w+2)))==0
    assert S.cancel(K-(w-2)*(3*w-8)/(3*(w-3)*(w+2)))==0 and K.subs(w,0)!=0
    new_coordinates=[B*K*a,c-gamma*a*d,d,u,(v+shift*d*u)/K,t/ell,w]
    old_coordinates=[a,c,d,u,v,t,w]
    coordinate_determinant=S.factor(S.Matrix(new_coordinates).jacobian(old_coordinates).subs(
        dict.fromkeys(old_coordinates,0)).det())
    assert coordinate_determinant!=0
    A,C,D,U,VV,T=S.symbols('A C D U V T')
    inverse={a:A/(B*K),c:C+gamma*A*D/(B*K),d:D,u:U,v:K*VV-shift*D*U,t:ell*T}
    rename={A:a,C:c,D:d,U:u,VV:v,T:t}
    mapped=[S.cancel(f.subs(inverse,simultaneous=True).xreplace(rename)) for f in original_ideal]
    variables=(c,t,v,d,u,a)
    gb=S.groebner(canonical,*variables,order='lex',domain=S.QQ)
    for f in mapped:
        numerator,denominator=f.as_numer_denom()
        assert not denominator.has(*variables) and denominator.subs(w,0)!=0
        # Division by the constant-coefficient Groebner basis never inverts w.
        for coefficient in S.Poly(numerator,w).all_coeffs():assert gb.reduce(S.expand(coefficient))[1]==0
    specialized=[S.cancel(f.subs(w,0)) for f in mapped]
    assert S.groebner(specialized,*variables,order='lex',domain=S.QQ).polys==gb.polys
    # The preceding inclusion plus equality modulo w gives equality by
    # Nakayama: J intersects (w) in wJ, since J is independent of w.
    closed=[S.cancel(f.subs({c:0,d:0})) for f in original_ideal]
    assert S.groebner(closed,t,v,u,a,domain=S.QQ.frac_field(w)).polys==\
        S.groebner([u*t,u*v,t*v,v*v,a*v],t,v,u,a,domain=S.QQ.frac_field(w)).polys

    sources=['verify_fivefold_ef_full_local.py','verify_fivefold_ef_intersection_local.py',
        'verify_fivefold_ef_lower_branches.py','verify_fivefold_ef_component.py',
        'verify_fivefold_ef_linear_family.py','verify_fivefold_ef_global.py',
        'verify_fivefold_constant_strata.py','verify_mixed_pj_seventh_probe.py',
        'verify_mixed_pj_seventh_local.py','polyvectors.py']
    return {
        'date':'2026-12-08','version':'v0.44','field':'Q; completion over C',
        'base_Euler_coefficients':M.encode(base),'full_Jacobi_derivative_rank':derivative_certificate,
        'minimal_normal_coordinates_before_final_change':['a','c','d','w','u','v','t'],
        'zero_weight_family_Euler_coefficients':M.encode(family),
        'zero_weight_denominator':str(delta),'zero_weight_full_Jacobi_identity':True,
        'zero_weight_image_indices':ids0,'zero_weight_elimination_uses_exact_Psi_and_formal_uniqueness':True,
        'first_and_second_normal_weights':list(map(list,M.NORMAL_WEIGHTS)),
        'all_coefficient_rows_individually_mu_homogeneous':True,
        'h_is_product_a_times_d_not_an_inverted_coordinate':True,
        'all_reconstructed_d_exponents_nonnegative':True,
        'all_elimination_pivots_mu_zero_and_units_at_original_origin':True,
        'weight_two':{'full_coefficient_rows':len(raw2),'image_indices':ids2,
            'elimination_pivots':report2,'all_residual_rows':len(residual2),
            'residual_sha256':digest_polynomials([p for _,row in residual2 for p in row]),
            'extraction_row_indices':{'dv':dv_index,'cv':cv_index,'d2u':d2u_index,'cdu':cdu_index,'c2u_and_L':l2_index},
            'd2u_unit_at_origin':str(constant(residual2[d2u_index][1][0])),
            'cdu_unit_at_origin':str(cdu_unit.subs(origin)),
            'c2u_unit_at_origin':str(c2_unit.subs(origin)),
            'last_relation_unit_multiplier':str(S.factor(l2_multiplier)),
            'exact_module_relations':['c*u-a*d*u/(w+2)-a*v/(w-2)','c*v','d*v','d**2*u'],
            'module_base_free_basis':['u','d*u','v'],
            'all_full_rows_checked_after_module_backsubstitution':True,
            'positive_tensor_Euler_coefficients':M.encode(row2)},
        'weight_four':{'full_coefficient_rows':len(raw4),'image_indices':ids4,
            'elimination_pivots':report4,'all_residual_rows':len(residual4),
            'residual_sha256':digest_polynomials([p for _,row in residual4 for p in row]),
            'extraction_row_indices':{'v2':v2_index,'d2t':d2t_index,'cdt':cdt_index,'c2t_and_ct':c2t_index},
            'd2t_unit_at_origin':str(constant(residual4[d2t_index][1][0])),
            'c2t_unit_at_origin':str(c2t_unit.subs(origin)),
            'dt_uv_pivot_rows':[mu3[j][0] for j in selected3],
            'dt_uv_pivot_minor_at_origin':str(pivot3.subs(w,0).det()),
            'kappa':str(S.factor(kappa)),'ell':str(S.factor(ell)),'mu':str(S.factor(mu)),
            'module_base_free_basis':['t','u**2','d*u**2'],
            'all_full_rows_checked_after_module_backsubstitution':True,
            'positive_tensor_Euler_coefficients':M.encode(row4)},
        'weight_six':{'all_coefficient_rows':len(raw6),'distinct_nonzero_reduced_rows':list(map(str,residual6)),
            'residual_basis':list(map(str,high_basis)),'selected_rows':list(selected6),
            'nonzero_minor_at_origin':str(minor6),'all_three_residuals_generate_locally':True},
        'weight_eight_entire_Schouten_tensor_identically_zero':True,
        'entire_seven_normal_ideal_before_final_change':list(map(str,original_ideal)),
        'du_cubed_is_a_consequence_of_dt_relation_and_ut':True,
        'normalizing_coordinate_order':list(map(str,old_coordinates)),
        'normalizing_coordinate_formulas':list(map(str,new_coordinates)),
        'normalizing_coordinate_Jacobian_determinant_at_origin':str(coordinate_determinant),
        'normalization_checked_by_inclusion_and_equality_mod_w_Nakayama':True,
        'entire_completion':'C[[s1,...,s12,w,a,c,d,u,v,t]]/J',
        'w_is_an_additional_smooth_factor':True,'algebra':algebra,
        'closed_c_d_zero_ideal_agrees_with_previous_entire_restriction':True,
        'global_component_count_increase':0,'finite_jet_stabilization_used':False,
        'source_sha256':{name:sha256((ROOT/'scripts'/name).read_bytes()).hexdigest() for name in sources}}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: entire E/F seven-normal ideal; exactly Z1/E/F, one embedded primary, square-zero nil of base rank 3.')
