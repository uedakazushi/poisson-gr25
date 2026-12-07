#!/usr/bin/env python3
"""Exact three-branch decomposition off E104=0 at the zero resonance.

Starting from every equation of the 23-variable finite etale model, only
constant row operations and division by E104 or by units at q0 are used.
The three closures are two smooth surfaces and a pinch-point surface.
The locus E104=0 itself is NOT exhausted. Requires SymPy and python-flint.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
from flint import fmpq_mat
import sympy as S
import verify_fivefold_rho_zero as Z

T,C,R,L,P,V,F=Z.T,Z.C,Z.R,Z.L,Z.P,Z.V,Z.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_zero_decomposition.json'
ELIMINATION_ORDER=[55,86,56,29,19,52,10,7,62,78,13,82,26,45,15,23]


def check_d_zero_factor(raw,x,y):
    """Membership in the full ideal SPECIALIZED to d=0, with one local unit."""
    rows=[S.expand(p.subs(x[3],0)) for p in raw]
    # F_i below always means the i-th row after the preceding substitutions.
    specifications=[
        (15,0,{64:S.Rational(1,16)},1),
        (14,0,{67:S.Rational(1,32),53:-S.Rational(1,32),71:-S.Rational(1,32)},1),
        (12,0,{67:S.Rational(1,32)},1),
        (5,-y[2],{70:S.Rational(1,32)},1),
        (11,0,{68:S.Rational(1,32)},1),
        (13,0,{13:S.Rational(1,64),61:-S.Rational(1,64),65:S.Rational(1,64)},1),
        (4,-y[8],{13:-S.Rational(1,2),24:S.Rational(1,4),37:S.Rational(1,4),45:-S.Rational(1,4)},x[2]-S.Rational(1,2))]
    steps=[]
    for index,solution,coefficients,unit in specifications:
        unit=S.sympify(unit)
        assert unit.subs(dict.fromkeys(x+y,0))!=0
        combination=sum(c*rows[i] for i,c in coefficients.items())
        assert S.expand(combination-unit*(y[index]-solution))==0
        steps.append({'image_variable':str(y[index]),'solution':str(solution),
                      'generator_combination':[[i,str(c)] for i,c in coefficients.items()],
                      'unit':str(unit)})
        rows=[S.expand(p.subs(y[index],solution)) for p in rows]
    a,b,c,_,e,f,_=x
    target=b*(b+2*c-2*c*c+2*a*(e+2*f))
    assert S.expand(-b*rows[34]-(1-2*c)*(rows[23]+rows[60])-target)==0
    u,s=S.symbols('u s')
    assert S.expand((b+2*c-2*c*c+2*a*(e+2*f)).subs(
        {a:s,b:2*u*u-S.Rational(1,2),c:S.Rational(1,2)-u,e:0,f:0}))==0
    return {'scope':'full 72-generator ideal specialized to d=x3=0, localized at q0',
            'relation':'b*(b+2*c-2*c^2+2*a*(e+2*f))=0',
            'sequential_linear_eliminations':steps,
            'final_identity_after_eliminations':'P=-b*F34-(1-2*c)*(F23+F60)',
            'rho_family_lies_in_second_factor':True,
            'does_not_determine_components_or_nonreduced_structure':True}


def compute(verbose=False):
    old=Z.compute()
    assert old==json.loads((ROOT/'certificates/fivefold_rho_zero.json').read_text())
    x=S.symbols('x0:7');y=S.symbols('y0:16');variables=x+y
    raw=[sum(S.Rational(a)*S.prod(variables[i] for i in mon) for mon,a in row)
         for row in old['fixed_slice_quadratic_generators']]
    # These identities belong to the FULL quadratic ideal.
    assert raw[64]==16*y[15]
    assert S.expand(raw[0]+x[0]*raw[64]/8)==8*x[0]*x[3]
    d_zero_factor=check_d_zero_factor(raw,x,y)
    ids=[i for i in old['fixed_Euler_indices'] if i not in [95,103,119]]
    z={i:S.Symbol('z'+str(i)) for i in ids};d=z[104]
    base={i:S.Rational(a) for i,a in old['base_Euler_coordinates']}
    normals=[{i:S.Rational(a) for i,a in row} for row in old['normal_Euler_coordinates']]
    euler={i:base.get(i,0)+sum(a*n.get(i,0) for a,n in zip(x,normals)) for i in ids}
    for a,i in zip(y,old['fixed_image_indices']):euler[i]+=a
    M,b=S.linear_eq_to_matrix([euler[i]-z[i] for i in ids],variables)
    assert M.det()!=0
    change=dict(zip(variables,M.inv()*b))
    assert all(S.expand(change[a]-b)==0 for a,b in zip(x,[z[125],z[88]-S.Rational(1,2),z[99]+S.Rational(1,2),z[104],z[77],z[93],z[41]]))
    polys=[S.expand(f.subs(change,simultaneous=True).subs(z[125],0)) for f in raw]
    origin={z[i]:base.get(i,0) for i in ids}
    steps=[];substitutions=[]

    def removable(f):
        return f==d or f.subs(origin)!=0

    def primitive(f):
        numerator=S.cancel(f).as_numer_denom()[0]
        if not numerator:return S.Integer(0)
        factors=S.factor_list(numerator)[1]
        return S.expand(S.prod(p**k for p,k in factors if not removable(p)))

    def clean(rows):
        # Removing only units and powers of d preserves the localized ideal.
        rows=list(dict.fromkeys(f for f in map(primitive,rows) if f))
        variables=sorted(set().union(*(f.free_symbols for f in rows)),key=str)
        data=[S.Poly(f,*variables).terms() for f in rows]
        monomials=sorted(set(m for rr in data for m,c in rr),key=lambda m:(-sum(m),m))
        positions={m:j for j,m in enumerate(monomials)}
        matrix=fmpq_mat(len(rows),len(monomials))
        for i,rr in enumerate(data):
            for m,c in rr:matrix[i,positions[m]]=str(c)
        reduced,rank=matrix.rref()
        rows=[sum(S.Rational(str(reduced[i,j]))*S.prod(v**a for v,a in zip(variables,m))
                  for j,m in enumerate(monomials) if reduced[i,j]) for i in range(rank)]
        return list(dict.fromkeys(f for f in map(primitive,rows) if f))

    for index in ELIMINATION_ORDER:
        polys=clean(polys);variable=z[index];options=[]
        for j,f in enumerate(polys):
            coefficient=f.coeff(variable)
            if not coefficient or coefficient.has(variable):continue
            remainder=S.expand(f-coefficient*variable)
            if remainder.has(variable):continue
            if all(removable(p) for p,k in S.factor_list(coefficient)[1]):
                options.append((int(S.count_ops(coefficient)*3+S.count_ops(remainder)),
                                len(f.free_symbols),j,coefficient,remainder))
        assert options,index
        score,_,j,coefficient,remainder=min(options)
        solution=S.factor(-remainder/coefficient)
        steps.append({'Euler_index':index,'equations_before':len(polys),'solution':str(solution)})
        substitutions.append((variable,solution))
        polys=[f.subs(variable,solution) for k,f in enumerate(polys) if k!=j]
        if verbose:print('exact open elimination',index,len(polys),flush=True)
    assert len(polys)==32
    # Four relations already in the final list give a Chinese-remainder
    # splitting into three disjoint choices once d is invertible.
    e,f,g=z[77],z[93],z[41]
    B=z[88]-S.Rational(1,2);D=z[99]+S.Rational(1,2)
    required=[e,(B-2*d)*(B+2*d),(D-2*d)*(D+2*d),(B+2*d)*(D+2*d)]
    short=[S.factor(p) for p in polys if S.count_ops(p)<=16]
    for target in required:
        assert any(S.cancel(p/target).is_number and p!=0 for p in short)
    choices=[(-1,-1),(-1,1),(1,-1)];branch_checks=[]
    for bb,cc in choices:
        replacement={e:0,z[88]:S.Rational(1,2)+2*bb*d,
                     z[99]:-S.Rational(1,2)+2*cc*d}
        residual=[S.factor(p.subs(replacement,simultaneous=True)) for p in polys]
        target=f if bb==-1 else (4*d+1)*f*f-8*d*d*g
        vanish={f:0} if bb==-1 else {g:(4*d+1)*f*f/(8*d*d)}
        assert all(S.cancel(p.subs(vanish))==0 for p in residual)
        ratios=[S.cancel(p/target) for p in residual if p]
        witnesses=[p for p in ratios if p!=0 and p.free_symbols<={d}]
        assert witnesses
        # Every nonzero polynomial in d is d^k times a unit at d=0.
        branch_checks.append({'B_sign':bb,'D_sign':cc,'residual_generator':str(target),
                              'invertible_univariate_witness':str(witnesses[0])})
    # Recover regular Euler graphs; all denominators below are units at q0.
    Dvar,t=S.symbols('d t');families=[]
    for bb,cc in choices:
        env={z[125]:0,d:Dvar,e:0,z[88]:S.Rational(1,2)+2*bb*Dvar,
             z[99]:-S.Rational(1,2)+2*cc*Dvar,
             f:0 if bb==-1 else Dvar*t,
             g:t if bb==-1 else (4*Dvar+1)*t*t/8}
        for variable,expression in reversed(substitutions):
            env[variable]=S.factor(S.cancel(expression.subs(env,simultaneous=True)))
        row={i:env[v] for i,v in z.items() if env.get(v,0)!=0}
        row.update({103:S.Integer(8),119:S.Rational(-1,2)})
        assert all(S.denom(c).subs({Dvar:0,t:0})!=0 for c in row.values())
        families.append(row)
    E,_,_,lie=R.W.C.chart_model();samples=[]
    torus_generator=[P.add(a,b,-1) for a,b in zip(lie[13],lie[12])]
    for k,row in enumerate(families):
        q=V.combine(row,E)
        assert C.exact_zero(P.linearized(q,q))
        assert C.exact_zero(P.lie_derivative(torus_generator,q))
        other=[P.add(a,b,(1-4*Dvar)/(2*t) if k<2 else 4/t**2)
               for a,b in zip(lie[6],lie[2])]
        assert C.exact_zero(P.lie_derivative(other,q))
        point={i:F(str(c.subs({Dvar:S.Rational(1,10),t:S.Rational(1,5)}))) for i,c in row.items()}
        qq=V.combine(point,E);image=L.Span();orbit=L.Span()
        for i,ee in enumerate(E):image.add(P.sparse_column(P.linearized(qq,ee)),i)
        for i,vv in enumerate(lie):orbit.add(P.sparse_column(P.lie_derivative(vv,qq)),i)
        assert len(image)==111 and len(orbit)==13
        relations=list(orbit.relations);orbit.add(P.sparse_column(qq),15)
        assert len(orbit)==14
        for j,a in enumerate([Dvar,t],16):
            rr={i:F(str(S.diff(c,a).subs({Dvar:S.Rational(1,10),t:S.Rational(1,5)}))) for i,c in row.items()}
            orbit.add(P.sparse_column(V.combine(rr,E)),j)
        assert len(orbit)==15
        samples.append({'d':'1/10','t':'1/5','full_tangent':15,'G_H_orbits':[13,14],
                        'family_plus_orbit_rank':15,
                        'stabilizer_Lie_relations':[[[i,str(c)] for i,c in sorted(rr.items())] for rr in relations]})
    line={i:F(str(c.subs({Dvar:0,t:1}))) for i,c in families[0].items()}
    line_q=V.combine(line,E);line_image=L.Span();line_orbit=L.Span()
    assert not any(P.linearized(line_q,line_q))
    for i,ee in enumerate(E):line_image.add(P.sparse_column(P.linearized(line_q,ee)),i)
    for i,vv in enumerate(lie):line_orbit.add(P.sparse_column(P.lie_derivative(vv,line_q)),i)
    assert len(line_image)==107 and len(line_orbit)==13
    line_orbit.add(P.sparse_column(line_q),15);assert len(line_orbit)==14
    contraction_weights=T.weights([1,1,0,-1,-1],2)
    assert all(contraction_weights[i]==0 for i,c in old['base_Euler_coordinates'])
    assert all(contraction_weights[i]==4 for i,c in old['normal_Euler_coordinates'][6])
    return {'version':'v0.30','date':'2026-12-07','field':'Q',
      'full_model_input':'fivefold_rho_zero.json, reconstructed and exactly checked',
      'exact_full_ideal_relation':'x0*x3=0','localized_normal':'d=x3=Euler coefficient 104',
      'all_16_fixed_image_directions_eliminated':True,
      'allowed_divisors':'d and polynomials with nonzero value at q0',
      'elimination_steps':steps,'final_variable_Euler_indices':[104,88,99,77,93,41],
      'final_equation_count':32,'exact_three_branch_checks':branch_checks,
      'branch_dimensions': [2,2,2],'open_three_branches_reduced_and_smooth':True,
      'regular_Euler_families':[{str(i):str(c) for i,c in sorted(row.items())} for row in families],
      'pinch_equation':'(4*d+1)*f^2=8*d^2*g',
      'pinch_normalization':{'f':'d*t','g':'(4*d+1)*t^2/8'},
      'three_closures_are_formal_irreducible_components_uses_manuscript_dimension_proof':True,
      'generic_samples':samples,'generic_stabilizer_identity_component_type':'maximal torus of Sp4; radical relative character trivial',
      'global_equality_among_three_saturations_not_decided_by_this_verifier':True,
      'd_zero_factor_membership':d_zero_factor,
      'd_zero_locus_and_entire_zero_resonance_not_exhausted':True}

if __name__=='__main__':
    ap=ArgumentParser(description=__doc__);ap.add_argument('--write',action='store_true');ap.add_argument('--verbose',action='store_true');args=ap.parse_args()
    result=compute(args.verbose)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: exact three reduced branches on d!=0, regular closures and pinch-point normalization.')
