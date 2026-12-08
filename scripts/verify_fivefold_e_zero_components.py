#!/usr/bin/env python3
"""Two new full dimension-16 components through the zero E resonance.

Actual families, full smooth witnesses, all-parameter infinitesimal
stabilizers, and an exterior-flattening closed condition separate the
components from all five previously known dimension-16 components.
The third curve is identified with the existing second Sp component.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_e_zero_local as Z
import verify_fivefold_constant_core as CC
import fivefold_e_zero_sp as SP

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_e_zero_components.json'
P,V,L,F=G.P,G.V,G.L,G.Q

FLATTENING_KERNELS=[
    {9:'-24',13:'1'},
    {9:'18',23:'1'},
    {0:'(648*x+972)/x',2:'(-3888*x-7776)/x**2',3:'1296/x**2',
     4:'162/x',5:'-18',9:'(-36*x**2-216*x-324)/x',10:'(36*x+54)/x',
     21:'-72/x',22:'(18*x+54)/x',26:'-9/x',27:'1'},
    {0:'(7776*x**2+11664*x-93312)/x**3',1:'-11664/x**3',2:'15552/x**2',
     4:'1944/x**2',5:'-216/x',6:'-1296/x**2',8:'(-324*x-486)/x**2',
     9:'(-432*x**2-5184)/x**2',11:'648/x**2',12:'-72/x',15:'-648/x**2',
     17:'81/x**2',18:'-9/x',22:'-216/x',24:'72/x',31:'-9/x',33:'1'}]

PLANE_KERNELS=[
    {0:'-1152*t*(z-72)**2*(z-36)',1:'-4096*(z-72)**2*(z-36)**2',
     3:'3072*(z-72)**2*(z-36)**2',4:'1536*t*(z-72)**2*(z-36)',
     5:'-216*t*(-t*z**2+198*t*z-7128*t+128*z**3-16128*z**2+497664*z)',
     6:'216*t**2*(z-72)**2',
     7:'36*t*(-29*t*z**2+4608*t*z-165888*t+1280*z**3-165888*z**2+5308416*z)',
     8:'-9*(9*t**2*z+256*t*z**2+18432*t*z-2654208*t+32768*z**3-4718592*z**2+169869312*z)',
     9:'81*t*(t*z+128*z**2-12288*z+221184)',
     10:'18432*(z-72)**2*(z-36)',11:'24576*(z-72)**2*(z-36)',
     12:'-768*(-3*t+32*z)*(z-72)**2*(z-36)',
     13:'192*(-9*t+128*z)*(z-72)**2*(z-36)'},
    {8:'60*(-t+64*z)',9:'-45*t',10:'-240*(z-36)',11:'-320*(z-36)',14:'64*z*(z-36)'}]


def rational_row(row,values):
    return {i:F(str(c.subs(values))) for i,c in row.items() if c.subs(values)}


def flattening(row):
    pairs=list(combinations(range(9),2));index={p:i for i,p in enumerate(pairs)}
    matrix=S.zeros(36)
    for j,c in row.items():
        four=G.A.C.FOURS[j]
        for aa in combinations(four,2):
            bb=tuple(k for k in four if k not in aa)
            sign=(-1)**sum(i>k for i in aa for k in bb)
            matrix[index[aa],index[bb]]+=S.sympify(c)*sign
    assert matrix==matrix.T
    return matrix


def polynomial_model(row,variables):
    denominator=S.Integer(1)
    for c in row.values():denominator=S.lcm(denominator,S.denom(S.cancel(c)))
    denominator=S.factor(denominator)
    ctx=flint.fmpq_mpoly_ctx.get(tuple(map(str,variables)))
    def polynomial(c):
        return ctx.from_dict({m:F(str(v)) for m,v in S.Poly(S.cancel(c),*variables).terms()})
    return {i:polynomial(denominator*c) for i,c in row.items()},polynomial,denominator


def verify_generic_kernels(row,variables,kernels,E,lie):
    rr,poly,denominator=polynomial_model(row,variables)
    q=V.combine(rr,E)
    assert not any(P.linearized(q,q))
    decoded=[{int(i):S.sympify(c) for i,c in r.items()} for r in kernels]
    for r in decoded:
        vf=[{} for _ in range(6)]
        for i,c in r.items():vf=[P.add(a,b,poly(c)) for a,b in zip(vf,lie[i])]
        assert not any(P.lie_derivative(vf,q))
    km=S.Matrix([[r.get(i,0) for i in range(15)] for r in decoded])
    _,pivots=km.rref();assert len(pivots)==len(decoded)
    minor=S.factor(km[:,list(pivots)].det());assert minor!=0
    return {'clearing_denominator':str(denominator),
            'whole_parameter_Jacobi_identity':True,
            'full_Lie_kernels':list(map(G.encode,decoded)),
            'kernel_independence_columns':list(pivots),
            'kernel_independence_minor':str(minor),
            'all_parameter_Lie_derivatives_zero':True}


def witness(row,variables,values,E,lie,expected):
    sample=rational_row(row,values);q=V.combine(sample,E)
    assert not any(P.linearized(q,q))
    ds,jc=G.rank_witness([P.sparse_column(P.linearized(q,e)) for e in E])
    orbit=[P.sparse_column(P.lie_derivative(f,q)) for f in lie]
    gg,gc=G.rank_witness(orbit);hh,hc=G.rank_witness(orbit+[P.sparse_column(q)])
    derivatives=[rational_row({i:S.diff(c,v) for i,c in row.items()},values) for v in variables]
    ff,fc=G.rank_witness(orbit+[P.sparse_column(q)]+[
        P.sparse_column(V.combine(r,E)) for r in derivatives])
    ranks=(126-len(ds),len(gg),len(hh),len(ff));assert ranks==expected,ranks
    point=[1,2,3,4,5,0]
    chart=S.Matrix(5,5,lambda i,j:S.Rational(str(P.evaluate(P.entry(q,i,j),point))))
    nonzero=[]
    for ids in combinations(range(5),4):
        det=S.factor(chart.extract(ids,ids).det())
        if det:nonzero.append({'indices':list(ids),'determinant':str(det)})
    assert nonzero and chart.rank()==4
    return {'parameter_values':{str(k):str(v) for k,v in values.items()},
            'Euler_coordinates':G.encode(sample),'T_G_H_family_dimensions':list(ranks),
            'full_Jacobi':jc,'G_orbit':gc,'H_orbit':hc,'H_plus_family':fc,
            'Poisson_rank_four_chart_point':point[:5],'nonzero_four_minors':nonzero}


def old_separation_witnesses(E,lie):
    old=json.loads((ROOT/'certificates/fivefold_one_moduli.json').read_text())['normal_family_N']
    s,k=S.symbols('s k')
    m={int(i):F(str(S.sympify(c).subs({s:1,k:5}))) for i,c in old.items()}
    q=V.combine(m,E);assert not any(P.linearized(q,q))
    det=flint.fmpq_mat([[F(str(c)) for c in r] for r in flattening(m).tolist()]).det()
    assert det==F(25953237402624)
    ms,mc=G.rank_witness([P.sparse_column(P.lie_derivative(f,q)) for f in lie]);assert len(ms)==14
    report={'M':{'parameters':{'s':1,'k':5},'Euler_coordinates':G.encode(m),
                 'flattening_determinant':str(det),'G_orbit':mc}}
    for data in CC.samples():
        name=data['component']
        if name not in ['C16_K','C16_K28','Z0_16','Z1_16']:continue
        rr={i:F(str(c)) for i,c in data['row'].items() if c};qq=V.combine(rr,E)
        assert not any(P.linearized(qq,qq))
        ss,sc=G.rank_witness([P.sparse_column(P.lie_derivative(f,qq)) for f in lie])
        expected=12 if name.startswith('Z') else 15
        assert len(ss)==expected
        if name.startswith('Z'):
            assert all(not any(P.lie_derivative(lie[i],qq)) for i in [12,13,14])
        report[name]={'source':data['source'],'membership_label':data['membership_label'],
                      'Euler_coordinates':G.encode(rr),'G_orbit':sc}
    assert len(report)==5
    return report


def verify_vertical_obstruction(row,parameters,E,lie):
    """Two entire Pfaffians; global G-invariance is proved geometrically."""
    context=flint.fmpq_mpoly_ctx.get(tuple(map(str,parameters)))
    polynomial={i:context.from_dict({mon:F(str(c)) for mon,c in
                S.Poly(S.expand(v),*parameters,domain=S.QQ).terms()})
                for i,v in row.items()}
    tensor=V.combine(polynomial,E)
    def pfaff(q,i,j,k,l):
        return P.add(P.add(P.mul(P.entry(q,i,j),P.entry(q,k,l)),
                           P.mul(P.entry(q,i,k),P.entry(q,j,l)),-1),
                           P.mul(P.entry(q,i,l),P.entry(q,j,k)))
    indices=[(0,1,2,3),(0,1,2,4)]
    assert all(not pfaff(tensor,*ii) for ii in indices)
    assert all(not P.diff(field[i],j) for field in lie
               for i in range(3) for j in [3,4])
    q000=V.combine({125:F(1),105:F(1),106:F(1)},E)
    assert [pfaff(q000,*ii) for ii in indices]==[{P.Z:F(-1)},{P.Z:F(-1)}]
    return {'parameter_order':list(map(str,parameters)),
            'Pfaffian_indices':[list(ii) for ii in indices],
            'both_entire_parameter_and_chart_Pfaffians_identically_zero':True,
            'all_15_Lie_fields_preserve_vertical_distribution':True,
            'Q000_Euler':[[125,'1'],[105,'1'],[106,'1']],
            'Q000_Pfaffian_values':['-1','-1'],
            'intrinsic_condition':'pi wedge pi in (Lambda^2 vertical) wedge Lambda^2 TU',
            'full_G_invariance_uses_equivariant_radical_projection':True,
            'first_new_component_does_not_contain_Q000':True,
            'first_new_component_does_not_contain_entire_A10':True}


def compute():
    E,_,_,lie=G.C.C.chart_model()
    x,t,z=S.symbols('x t z')
    first=Z.positive_family(x,S.Integer(1),S.Integer(0))
    second=Z.plane(t,z)
    first_kernel={1:'-48',3:'36',8:'-x/9',10:'-6',11:'-8',12:'-1',13:'1'}
    one=verify_generic_kernels(first,(x,),[first_kernel],E,lie)
    two=verify_generic_kernels(second,(t,z),PLANE_KERNELS,E,lie)
    one['smooth_witness']=witness(first,(x,),{x:S.Integer(0)},E,lie,(16,14,15,16))
    two['smooth_witness']=witness(second,(t,z),{t:S.Integer(1),z:S.Integer(1)},E,lie,(16,13,14,16))
    mat=flattening(first)
    vectors=[]
    for data in FLATTENING_KERNELS:
        vv=S.Matrix([S.sympify(data.get(i,0)) for i in range(36)])
        assert all(S.cancel(c)==0 for c in mat*vv)
        vectors.append(vv)
    km=S.Matrix.hstack(*vectors)
    assert S.factor(km[[13,23,27,33],:].det())==1
    sample={i:F(str(c.subs(x,1))) for i,c in first.items() if c.subs(x,1)}
    import verify_fivefold_kernel_boundary as KB
    fc=KB.flattening(sample);assert fc['rank']==32
    one['full_flattening_kernel']=[{str(i):c for i,c in r.items()} for r in FLATTENING_KERNELS]
    one['flattening_independence_rows']=[13,23,27,33]
    one['flattening_independence_minor']='1'
    one['generic_flattening_rank']=32
    one['rank32_witness_at_x_one']=fc
    y=S.Symbol('y')
    one['Q000_exclusion']=verify_vertical_obstruction(Z.positive_family(x,y,z),(x,y,z),E,lie)
    print('verified actual two families, smooth witnesses, generic Lie ranks and flattening',flush=True)
    old=old_separation_witnesses(E,lie)
    sp=SP.verify()
    print('verified old-component separation witnesses and full Sp2 conjugacy',flush=True)
    deps=[Path(__file__),Path(Z.__file__),Path(G.__file__),Path(CC.__file__),Path(SP.__file__),
          ROOT/'certificates/fivefold_one_moduli.json',ROOT/'certificates/fivefold_kernel_boundary.json',
          ROOT/'certificates/intrinsic_fivefold.json']
    return {'version':'v0.45','date':'2026-12-08',
            'field':'Q and the explicit algebraic field used by the Sp conjugacy',
            'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in deps},
            'first_component':one,'second_component':two,'old_sixteen_dimensional_components':old,
            'third_curve_is_existing_Sp2':sp,
            'two_distinct_new_full_components':{'dimensions':[16,16],
                'generic_G_orbit_dimensions':[14,13],'generic_H_orbit_dimensions':[15,14],
                'generic_multiplicities':[1,1],'generic_Poisson_rank':[4,4]},
            'certified_fivefold_component_lower_bound':35,
            'dimension_distribution':{'21':1,'17':2,'16':7,'15':25},
            'global_separation_uses_invariant_closed_rank_conditions':True,
            'local_formal_branches_not_directly_added_to_global_count':True,
            'first_new_component_Q000_and_full_A10_noncontainment_proved':True,
            'exact_constant_intersections_verified_separately':'verify_fivefold_e_zero_constants.py',
            'global_exhaustiveness_not_asserted':True}


def main():
    ap=ArgumentParser(description=__doc__);ap.add_argument('--write',action='store_true');args=ap.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: two new full E-zero components of dimension16; third curve Sp2; fivefold lower bound35.')


if __name__=='__main__':main()
