#!/usr/bin/env python3
"""Generic full groups and rational quotients for the six S-type families.

2026-12-10 / v0.56. Every isomorphism statement is restricted to the
nonempty open where the full connected G stabilizer equals S, together
with the displayed nonvanishing conditions. Full normalizer reduction,
not just Lie algebra comparison, gives the finite parts.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_s_torus_components as NEW
import verify_fivefold_qstar_boundary_p1 as OLD

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_s_torus_moduli.json'
B,A,P,V,L,F=NEW.B,NEW.A,NEW.P,NEW.V,NEW.L,NEW.F
FIXED=[19,34,43,45,52,54,62,64,73,75,77,82,93,95,97,102]


def old_normal(a,j):
    return {45:-a,52:a,75:S.Integer(1),77:j/2,82:a,93:a,
            95:j/2,97:(j/2+3*a)**2}


def s1(d,f):
    return NEW.family(S.Integer(1),S.Integer(1),d/2,-d/2,f/4)


def s2(r,d):
    return NEW.family(S.Integer(1),r,d/2,-d/2,S.Integer(0))


def s3(p,q):
    return {43:S.Integer(-2),73:S.Integer(1),45:p,52:q,54:p*(p-q),
            77:-q,82:(p+q)/2,95:-q,102:p*(p-q)/2}


def s4(t,a):
    return {43:t,73:S.Integer(1),45:(t+1)*a,52:(t-1)*a,54:t*a*a,
            77:3*a,82:-2*a,95:3*a,102:-a*a}


def s5(d,n):
    return {43:S.Integer(1),45:d/2,52:-d/2,54:-(d/2-n/3)**2,
            77:n,82:-n/3,93:-n/3,95:n}


def torus(chi):
    return S.diag(1,1,chi,1,1)


def shear(tau):
    g=S.eye(5);g[2,4]=tau
    return g


def weyl():
    g=S.zeros(5);g[3,0]=-1;g[0,3]=1
    g[1,1]=g[2,2]=g[4,4]=1
    return g


def move(g,row):
    return A.pullback(g,row,S.factor(g.det()))


def clean(row):
    return {i:S.cancel(c) for i,c in row.items() if S.cancel(c)!=0}


def poisson(row,variables,E):
    ctx=flint.fmpq_mpoly_ctx.get(tuple(map(str,variables)))
    polynomial={i:ctx.from_dict({m:F(str(c)) for m,c in
               S.Poly(S.cancel(f),*variables).terms()}) for i,f in row.items()}
    tensor=V.combine(polynomial,E)
    assert not any(P.linearized(tensor,tensor))


def universal_normalizer():
    aa,bb,rho,tau=S.symbols('aa bb rho tau',nonzero=True)
    x={i:S.Symbol('x'+str(i)) for i in FIXED}
    diagonal=S.diag(aa,bb,rho,1/aa,1/bb)
    matrices={'T':diagonal,'U':shear(tau),'W':weyl()}
    expected={
      'T':{i:(bb*rho*x[i] if i in (43,73,75) else
                    x[i]/(bb*rho) if i in (34,54,64,97,102) else x[i]) for i in FIXED},
      'U':{19:x[19],34:x[34]+tau*x[19],43:x[43],45:x[45]+tau*x[43],
           52:x[52]+tau*x[43],54:x[54]+tau*(x[45]+x[52])+tau*tau*x[43],
           62:x[62],64:x[64]-tau*x[62],73:x[73],75:x[75],
           77:x[77]-tau*x[75],82:x[82]-tau*x[73],
           93:x[93]+tau*x[73],95:x[95]+tau*x[75],
           97:x[97]+tau*(x[77]-x[95])-tau*tau*x[75],
           102:x[102]+tau*(x[82]-x[93])-tau*tau*x[73]},
      'W':{19:-x[62],34:x[64],43:x[73],45:x[93],52:-x[82],
           54:-x[102],62:-x[19],64:x[34],73:x[43],75:x[75],
           77:-x[95],82:-x[52],93:x[45],95:-x[77],97:x[97],102:-x[54]}}
    for tag,g in matrices.items():
        assert g.T*B.omega_matrix()*g==B.omega_matrix()
        A.equal(move(g,x),expected[tag])
    return {'whole_fixed_indices':FIXED,'matrices':{k:OLD.GEO.encode_matrix(v) for k,v in matrices.items()},
            'whole16_action':{k:A.encode(v) for k,v in expected.items()},
            'full_normalizer_exhaustion_reference':'lem:fivefold-s-new-normalizer'}


def gauges():
    a,b,c,d,e,i,j,k,m,n,r,t,u,v,z=S.symbols('a b c d e i j k m n r t u v z')
    # k != 0, r != 0: kill u+v and then set k=1.
    family=NEW.family(k,r,u,v,z)
    out=move(torus(1/k),move(shear((u+v)/(2*r*k)),family))
    ff=4*k*r*r*z+(u+v)**2
    expected=NEW.family(S.Integer(1),r,(u-v)/2,-(u-v)/2,ff/(4*r*r))
    A.equal(out,expected)
    # Original Cbrho displayed family has k=1 already.
    old=OLD.family(a,b,c)
    A.equal(move(shear((b-c)/2),old),old_normal(a,b+c))
    # S3 in its c=-2i chart.
    f3=(d+m)*(d-e+2*m)/i
    raw3={43:-2*i,73:i,45:d,52:e,93:m,82:m+(d+e)/2,
          77:-e-2*m,95:-e-2*m,54:f3,102:f3/2}
    A.equal(move(torus(1/i),move(shear(-m/i),raw3)),s3(d+2*m,e+2*m))
    # S4: the doubled fixed component, with c*i*(c+i) != 0.
    mm=-(c*d-c*e-d*i-e*i)/(2*c)
    raw4={43:c,45:d,52:e,54:(d+e)**2/(4*c),73:i,
          77:3*(d-e)/2,82:-(c*d-c*e+d*i+e*i)/(2*c),93:mm,
          95:3*(d-e)/2,102:-i*(d+e)**2/(4*c*c)}
    A.equal(move(torus(1/i),move(shear(-mm/i),raw4)),s4(c/i,(d-e)/2))
    raw5={43:c,45:d,52:e,54:d*e/c+(d-e)*n/(3*c)-n*n/(9*c),
          77:n,82:-n/3,93:-n/3,95:n}
    A.equal(move(torus(1/c),move(shear(-(d+e)/(2*c)),raw5)),s5(d-e,n))
    return {'old_Cbrho':{'shear':'(b-c)/2','parameters':['a','b+c']},
            'S1_S2':{'shear':'(u+v)/(2*r*k)','torus_chi':'1/k',
                'normal_parameters':['r','u-v','4*k*r^2*z+(u+v)^2']},
            'S3':{'raw_Euler':A.encode(raw3),'shear':'-m/i','torus_chi':'1/i',
                  'normal_parameters':['d+2*m','e+2*m']},
            'S4':{'raw_Euler':A.encode(raw4),'shear':'-x93/i','torus_chi':'1/i',
                  'normal_parameters':['c/i','(d-e)/2']},
            'S5':{'raw_Euler':A.encode(raw5),'shear':'-(d+e)/(2*c)','torus_chi':'1/c',
                  'normal_parameters':['d-e','n']},
            'all_full_Euler_gauges_checked':True}


def finite_and_scalar_actions():
    a,j,d,f,r,p,q,t,n,sigma=S.symbols('a j d f r p q t n sigma')
    w=weyl()
    A.equal(move(w,old_normal(a,j)),old_normal(-a,-j))
    A.equal(move(w,s2(r,d)),s2(-r,-d))
    out4=move(torus(1/t),move(shear(-(t+1)*a/t),move(w,s4(t,a))))
    A.equal(out4,s4(1/t,-a))
    # Other chosen charts are sent to different chart components.
    assert clean(move(w,s1(d,f)))[73]==-1
    moved3=clean(move(w,s3(p,q)))
    assert moved3[43]/moved3[73]==-S.Rational(1,2)
    moved5=clean(move(w,s5(d,n)))
    assert moved5.get(43,0)==0 and moved5[73]==1
    specs=[('old',old_normal(a,j),old_normal(sigma*a,sigma*j)),
           ('S1',s1(d,f),s1(sigma*d,sigma*sigma*f)),
           ('S2',s2(r,d),s2(r,sigma*d)),
           ('S3',s3(p,q),s3(sigma*p,sigma*q)),
           ('S4',s4(t,a),s4(t,sigma*a)),
           ('S5',s5(d,n),s5(sigma*d,sigma*n))]
    for tag,row,expected in specs:
        A.equal(move(torus(1/sigma),{i:sigma*c for i,c in row.items()}),expected)
    # The old family's H finite component has multiplier -1.
    eta=S.diag(1,S.I,S.I,1,-S.I)*w
    assert eta.T*B.omega_matrix()*eta==B.omega_matrix()
    assert eta**2==-S.eye(5)
    A.equal(move(eta,old_normal(a,j)),{i:-c for i,c in old_normal(a,j).items()})
    ss,tt=S.symbols('ss tt',nonzero=True)
    tor=S.diag(ss,1/tt,tt,1/ss,tt)
    assert S.simplify(eta*tor*eta.inv()-S.diag(1/ss,1/tt,tt,ss,tt))==S.zeros(5)
    return {'residual_G_identifications':{
        'old':'(a,j) ~ (-a,-j)','S1':'identity',
        'S2':'(r,d) ~ (-r,-d)','S3':'identity',
        'S4':'(t,a) ~ (1/t,-a)','S5':'identity'},
      'normalized_H_scalars':{
        'old':'(a,j)->(sigma*a,sigma*j)','S1':'(d,F)->(sigma*d,sigma^2*F)',
        'S2':'(r,d)->(r,sigma*d)','S3':'(p,q)->(sigma*p,sigma*q)',
        'S4':'(t,a)->(t,sigma*a)','S5':'(d,n)->(sigma*d,sigma*n)'},
      'old_H_finite_generator':OLD.GEO.encode_matrix(eta),
      'old_H_finite_generator_multiplier':'-1',
      'old_H_finite_generator_square_is_minus_I':True,
      'old_H_action_on_S_cover':'(s,t)->(1/s,t)',
      'S1_W_changes_r_sign':True,'S3_W_changes_c_over_i_to_minus_one_half':True,
      'S5_W_exchanges_nonzero_c_and_nonzero_i_charts':True}


def compute():
    E,_,_,lie=B.O.G.C.C.chart_model()
    a,j,d,f,r,p,q,t,n=S.symbols('a j d f r p q t n')
    specs=[('old',old_normal(a,j),(a,j),(1,5),15),
           ('S1',s1(d,f),(d,f),(-1,45),15),
           ('S2',s2(r,d),(r,d),(2,-1),15),
           ('S3',s3(p,q),(p,q),(S.Rational(4,7),S.Rational(4,7)),15),
           ('S4',s4(t,a),(t,a),(S.Rational(2,3),-1),16),
           ('S5',s5(d,n),(d,n),(-1,4),15)]
    samples=[]
    ss,tt=S.symbols('ss tt',nonzero=True)
    tor=S.diag(ss,1/tt,tt,1/ss,tt)
    for tag,row,variables,values,tdim in specs:
        row=clean(row);poisson(row,variables,E)
        A.equal(move(tor,row),row)
        numeric=B.ratrow({i:c.subs(dict(zip(variables,values))) for i,c in row.items()})
        _,_,_,_,_,report=B.linear_data(numeric,E,lie)
        assert report['T_G_H_dimensions']==[tdim,13,14],(tag,report['T_G_H_dimensions'])
        assert report['G_Lie_kernel']==[[[12,'1']],[[13,'5'],[14,'1']]]
        witness={key:report[key] for key in ('T_G_H_dimensions','full126_Jacobi_rank',
                    'full_G_orbit','full_H_orbit','G_Lie_kernel','H_Lie_kernel')}
        samples.append({'family':tag,'canonical_Euler':A.encode(row),'parameters':list(map(str,variables)),
                        'witness':list(map(str,values)),'whole_family_Poisson_and_S_fixed':True,
                        'full126_witness':witness})
    normalizer=universal_normalizer()
    gauge=gauges()
    actions=finite_and_scalar_actions()
    sources=[Path(__file__),Path(NEW.__file__),Path(OLD.__file__),Path(B.__file__)]
    return {'date':'2026-12-10','version':'v0.56','field':'Q and Q(i)',
      'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
      'canonical_families':samples,'universal_normalizer':normalizer,
      'all_normalization_gauges':gauge,'residual_actions':actions,
      'generic_open':{'common':'full G stabilizer Lie algebra equals Lie(S)',
          'old':'a!=0','S1':'d*F!=0','S2':'r*d*(r^2-1)!=0',
          'S3':'q!=0','S4':'t*a*(t^2-1)*(t+2)*(2*t+1)!=0','S5':'d!=0'},
      'invariant_fields':{
          'old':{'G':['a^2','j/a'],'H':['j/a']},
          'S1':{'G':['d','F'],'H':['F/d^2']},
          'S2':{'G':['r^2','r*d'],'H':['r^2']},
          'S3':{'G':['p','q'],'H':['p/q']},
          'S4':{'G':['t+1/t','a*(t-1/t)'],'H':['t+1/t']},
          'S5':{'G':['d','n'],'H':['n/d']}},
      'full_generic_stabilizers':{'old':{'G':'S','H':'S semidirect mu2; multiplier -1 on nonidentity coset'},
          **{tag:{'G':'S','H':'S'} for tag in ('S1','S2','S3','S4','S5')}},
      'proof_scope':{'full_transporter_reduction_uses_connected_stabilizer':True,
          'whole_generic_G_H_isomorphism_conditions':True,
          'special_stabilizer_jumps_classified':False,
          'full_component_boundary_orbits_classified':False,
          'new_component_count_claimed_by_this_checker':False}}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: six S-type generic normal forms, full G/H groups, exact isomorphism conditions and rational quotients')


if __name__=='__main__':main()
