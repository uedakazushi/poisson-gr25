#!/usr/bin/env python3
"""The entire negative F resonance at u=0, and a finite positive probe.

Three actual smooth surfaces form a clean chain.  Their tangent-plane ideals
intersect in the full quadratic obstruction ideal.  Simultaneous straightening
and Nakayama identify the ENTIRE reduced three-branch completion; the manuscript
supplies the formal argument.  The positive-resonance calculation is explicitly
only through ordinary degree four and does not determine its entire ideal.
"""
from argparse import ArgumentParser
from copy import deepcopy
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_f_minus_component as FM
import verify_fivefold_ef_intersection_local as EF

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_f_zero_resonance.json'
P,V,L,Q=G.P,G.V,G.L,G.Q


def positive_parts(w):
    """The three positive-degree corrections, in full Euler coordinates."""
    w=S.sympify(w);r=(w+1)/(w-1)
    q2={5:-5*w/4,14:r*r*(w+4)/4,17:3*w*r/2,19:3*r/2,
        20:S.Rational(1,2),25:-r*(w+8)/4,
        26:r*r*(w*w+2*w+4)/4,27:-3*r*r*(w+1)/2,28:-3*r/2,
        30:-r*(2*w+1),33:S.Integer(1),39:-w*r**3/4,42:-w*r*r/2,
        44:-r*r/2,45:3*r/2,46:-w*r**3,47:r*r,49:-r*r,
        52:-3*r,60:S.Integer(1),61:r*(w+1),62:-3*r/2,
        63:S.Rational(3,2),66:6/r,74:r*r,77:3*r,81:-r*r,
        91:r*r,92:-3*r*r/2,93:-3*r/2,96:S.Integer(1)}
    q3={1:r**3*(w+4)/4,2:-w*r*r,3:-r*r,4:-3*r,10:-3*r**3/2,
        11:r**4*(w+2)/2,12:-r**4,16:2*r*r,
        21:-r**4*(3*w+2)/4,22:-r**3*(w+2),24:r*r,
        36:w*r**5/2,38:-r**4,40:-2*r**4,41:-3*r**3,56:-3*r**3/2}
    q4={0:-r**4,6:-r**6}
    return {d:{i:S.cancel(c) for i,c in row.items()} for d,row in [(2,q2),(3,q3),(4,q4)]}


def surfaces(u,w,z,degrees):
    source=FM.curve(w)
    eprime={i:S.cancel(c*(u if degrees[i]==0 else 1)) for i,c in source.items()}
    third={i:c for i,c in source.items() if degrees[i]==1}
    for d,row in positive_parts(w).items():
        assert all(degrees[i]==d for i in row)
        third.update({i:S.cancel(c)*z**(d-1) for i,c in row.items()})
    return eprime,third


def verify_jacobi(row,parameters,E):
    denominator=S.lcm([S.denom(S.cancel(c)) for c in row.values()])
    ctx=flint.fmpq_mpoly_ctx.get(tuple(map(str,parameters)))
    rr={i:ctx.from_dict({m:Q(str(c)) for m,c in
        S.Poly(S.cancel(v*denominator),*parameters,domain=S.QQ).terms()})
        for i,v in row.items()}
    tensor=V.combine(rr,E)
    assert not any(P.linearized(tensor,tensor))
    return str(S.factor(denominator))


def at(row,values):
    return {i:Q(str(v)) for i,c in row.items() if (v:=S.cancel(c.subs(values)))!=0}


def encode_monomials(row):
    return [[list(m),str(c)] for m,c in sorted(row.items())]


def identify_third_branch_with_v(sample):
    source=ROOT/'certificates/fivefold_one_stabilizers.json'
    data=json.loads(source.read_text())
    canonical={i:S.Rational(c) for i,c in
        data['representatives']['veronese']['canonical_Euler_coordinates']}
    change=S.Matrix([
        [-S.Rational(2,15),S.Rational(5,6),0,1,-S.Rational(2,25)],
        [S.Rational(2,45),S.Rational(5,18),0,S.Rational(1,6),S.Rational(4,75)],
        [0,0,1,0,0],[-S.Rational(4,5),S.Rational(5,2),0,0,0],
        [-S.Rational(6,5),-15,0,0,0]])
    a,d,rho0=16*S.sqrt(26)*S.I/65,5*S.sqrt(2)*S.I/2,-24*S.sqrt(26)*S.I/13
    normalizer=S.Matrix([[a,0,0,-15*a/8,0],[0,d,0,0,6*d/125],
        [0,0,rho0,5*rho0/8,-rho0/30],[0,0,0,1/a,0],[0,0,0,0,1/d]])
    g=(change*normalizer.inv()).applyfunc(S.simplify)
    rho,scalar=S.sqrt(26)*S.I/48,144/S.sqrt(13)
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert (g.T*omega*g-omega).applyfunc(S.simplify)==S.zeros(5)
    assert S.simplify(g.det()-rho)==0
    G.A.equal(G.A.pullback(g,{i:S.Rational(str(c)) for i,c in sample.items()},rho),
              {i:S.simplify(scalar*c) for i,c in canonical.items()})
    return {'target_component':'C^V_15','canonical_V_Euler':G.encode(canonical),
        'rational_symplectic_change':G.matrix_encode(change),
        'normalizer_matrix':G.matrix_encode(normalizer),
        'full_conjugating_matrix':G.matrix_encode(g),
        'determinant_character':str(rho),'pullback_scalar':str(scalar),
        'all_126_Euler_identity_verified':True,
        'input_certificate':str(source.relative_to(ROOT)),
        'input_certificate_sha256':sha256(source.read_bytes()).hexdigest()}


def setup(v,E,lie,ec):
    row={i:Q(str(c)) for i,c in G.family('F',0,v).items()};q=V.combine(row,E)
    D,jcert=G.rank_witness([P.sparse_column(P.linearized(q,e)) for e in E])
    orows=[ec(P.lie_derivative(field,q)) for field in lie]+[row]
    H,hcert=G.rank_witness(orows);hcert=deepcopy(hcert)
    normals=[]
    candidates=[{i:Q(str(c)) for i,c in G.DATA['F'][key].items()}
                for key in ('linear','constant')]+D.relations
    for r in candidates:
        if H.add(r,16+len(normals))[0]:normals.append(r)
    full,fullcert=G.rank_witness(orows+normals+[{i:Q(1)} for i in D.selected])
    assert len(full)==126
    return row,q,D,orows,H,normals,jcert,hcert,fullcert


def compute():
    E,degrees,_,lie=G.C.C.chart_model()
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    def ec(tensor):
        rem,row=coordinates.solve(P.sparse_column(tensor));assert not rem;return row
    row,q,D,orows,H,normals,jcert,hcert,fullcert=setup(-2,E,lie,ec)
    assert (len(D),hcert['rank'],len(normals))==(109,13,4)
    assert [sorted({degrees[i] for i in r}) for r in normals]==[[1],[0],[1],[2]]
    N=[V.combine(r,E) for r in normals];residual={};lifts={}
    for i,j in combinations_with_replacement(range(4),2):
        col=P.sparse_column(P.linearized(N[i],N[j]))
        if i==j:col={k:c/2 for k,c in col.items()}
        rem,lift=D.solve(col);lifts[str((i,j))]=G.encode(lift)
        for key,c in rem.items():residual.setdefault(key,{})[i,j]=c
    x=S.symbols('x0:4')
    polynomials=[sum(S.Rational(str(c))*x[i]*x[j] for (i,j),c in r.items())
                 for r in residual.values()]
    expected=[x[0]*x[2],x[0]*x[3],x[1]*x[3]]
    gb=S.groebner(polynomials,*x,order='grevlex',domain=S.QQ)
    assert gb.polys==S.groebner(expected,*x,order='grevlex',domain=S.QQ).polys
    # Squarefree monomial primary decomposition, checked without guessing.
    from verify_fivefold_f_positive_resonance import intersection
    primes=[[x[2],x[3]],[x[0],x[3]],[x[0],x[1]]]
    inter=intersection(intersection(primes[0],primes[1],x),primes[2],x)
    assert S.groebner(inter,*x,order='grevlex',domain=S.QQ).polys==gb.polys

    u,w,z=S.symbols('u w z');ep,third=surfaces(u,w,z,degrees)
    fplane=G.family('F',u,-2+w)
    den_ep=verify_jacobi(ep,(u,w),E)
    den_third=verify_jacobi(third,(w,z),E)
    den_f=verify_jacobi(fplane,(u,w),E)
    G.A.equal({i:c.subs(w,0) for i,c in ep.items()},G.family('F',u,-2))
    G.A.equal({i:c.subs(u,0) for i,c in ep.items()},
              {i:c.subs(z,0) for i,c in third.items()})
    G.A.equal({i:c.subs({w:0,z:0}) for i,c in third.items()},
              {i:S.Rational(str(c)) for i,c in row.items()})
    projected={}
    for name,family,parameters,values in [
        ('F',fplane,(w,u),{u:0,w:0}),
        ('Eprime',ep,(u,w),{u:0,w:0}),
        ('third',third,(w,z),{w:0,z:0})]:
        directions=[]
        for t in parameters:
            tangent=at({i:S.diff(c,t) for i,c in family.items()},values)
            rem,coord=H.solve(tangent);assert not rem
            directions.append([str(coord.get(16+i,Q(0))) for i in range(4)])
        projected[name]=directions
    assert projected=={'F':[['1','0','0','0'],['0','1','0','0']],
                       'Eprime':[['0','1','0','0'],['0','0','1','0']],
                       'third':[['0','0','1','0'],['0','0','0','1']]}
    sample=at(third,{w:S.Rational(1,2),z:1});sq=V.combine(sample,E)
    assert not any(P.linearized(sq,sq))
    _,sJ=G.rank_witness([P.sparse_column(P.linearized(sq,e)) for e in E])
    orbit=[ec(P.lie_derivative(field,sq)) for field in lie]
    og,sG=G.rank_witness(orbit);_,sH=G.rank_witness(orbit+[sample])
    assert (sJ['rank'],sG['rank'],sH['rank'])==(111,14,15)
    matrix=G.B.lie_matrix(og.relations[0])
    assert matrix.rank()==2 and matrix*matrix==S.zeros(5)
    v_identification=identify_third_branch_with_v(sample)

    # A genuinely limited probe at the other u=0 resonance.
    pp,pq,pD,po,pH,pN,pJ,pHC,pFC=setup(-S.Rational(3,2),E,lie,ec)
    assert (len(pD),pHC['rank'],len(pN))==(108,13,5)
    stages,pres=EF.minimal_jets(pq,E,pD,pN,degree_limit=4)
    xx=S.symbols('x0:5');gbs=[]
    for stage in stages:
        polys=[sum(S.Rational(c)*S.prod(xx[i] for i in mon) for mon,c in r)
               for r in stage['initial_rows']]
        gbs.append(S.groebner(polys,*xx,order='grevlex',domain=S.QQ))
    quadrics=[xx[0]*xx[2],xx[0]*xx[3],xx[1]*xx[3],
              xx[3]**2+S.Rational(3,2)*xx[3]*xx[4],xx[0]*xx[4]]
    quartic=xx[1]*xx[2]*xx[4]**2
    assert gbs[0].polys==S.groebner(quadrics,*xx,order='grevlex',domain=S.QQ).polys
    assert gbs[-1].polys==S.groebner(quadrics+[quartic],*xx,order='grevlex',domain=S.QQ).polys
    assert gbs[0].reduce(quartic)[1]!=0
    supports=[{i for i,e in enumerate(p.LM(order=gbs[-1].order).exponents) if e}
              for p in gbs[-1].polys]
    codimension=next(k for k in range(6) if any(
        all(set(cut)&support for support in supports) for cut in combinations(range(5),k)))
    assert 5-codimension==2
    deps=[Path(__file__),Path(G.__file__),Path(FM.__file__),Path(EF.__file__),
          Path(G.C.C.__file__),Path(G.A.__file__)]
    return {'version':'v0.43','date':'2026-12-08','field':'Q; Q(i,sqrt(2),sqrt(13)) for the V conjugacy',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in deps},
        'negative':{'base_Euler':G.encode(row),'Jacobi_rank':jcert,'H_orbit_rank':hcert,
        'orbit_normal_image_basis_rank':fullcert,'normal_Euler':list(map(G.encode,normals)),
        'quadratic_residual_rows':[{'Jacobi_key':[k[0],list(k[1])],
            'polynomial':encode_monomials(r)} for k,r in sorted(residual.items())],
        'quadratic_image_lifts':lifts,'quadratic_ideal':list(map(str,expected)),
        'linear_prime_intersection':[[str(p) for p in pr] for pr in primes],
        'Eprime_surface_Euler':G.encode(ep),'third_surface_Euler':G.encode(third),
        'positive_corrections':{str(d):G.encode(r) for d,r in positive_parts(w).items()},
        'cleared_denominators':[den_f,den_ep,den_third],
        'all_surface_Jacobi_identities':True,'two_shared_axis_identities':True,
        'projected_tangent_columns':projected,
        'entire_completion':'C[[s1,...,s13,x0,x1,x2,x3]]/(x0*x2,x0*x3,x1*x3)',
        'full_ideal_proof':'actual clean chain of three smooth surfaces; simultaneous straightening; quadratic generation; Nakayama',
        'full_dimension':15,'embedding_dimension':17,'Hilbert_Samuel_multiplicity':3,
        'reduced':True,'Cohen_Macaulay':True,'complete_intersection':False,
        'three_smooth_formal_branches':True,'pairwise_intersection_dimensions':[14,14,13],
        'three_global_components':['C^F_15','C^Eprime_15','C^V_15'],
        'embedded_associated_primes':[],
        'third_sample_parameters':['1/2','1'],'third_sample_Euler':G.encode(sample),
        'third_sample_Jacobi_rank':sJ,'third_sample_G_orbit_rank':sG,'third_sample_H_orbit_rank':sH,
        'third_sample_G_Lie_generator':G.matrix_encode(matrix),
        'third_sample_G_Lie_generator_rank':2,'third_sample_G_Lie_generator_square_zero':True,
        'third_branch_V_identification':v_identification,
        'third_global_component_not_added_to_known_count':True,
        'finite_jet_stabilization_used_for_full_ideal':False},
        'positive_probe':{'base_v':'-3/2','full_tangent_dimension':18,'H_orbit_dimension':13,
            'normal_Euler':list(map(G.encode,pN)),'quadratic_initial_generators':list(map(str,quadrics)),
            'additional_degree_four_initial_generator':str(quartic),
            'quartic_not_in_quadratic_ideal':True,
            'finite_initial_ideal_dimension':2,
            'full_local_dimension':15,
            'dimension_proof':'degree-four initial ideal gives upper bound 13+2; the known F component gives lower bound 15',
            'finite_initial_stages':stages,
            'entire_formal_ideal_and_primary_structure_not_determined':True},
        'formal_proof_assistant_used':False}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();data=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:assert data==json.loads(CERTIFICATE.read_text())
    print('PASS: entire u=0 negative F resonance, three reduced branches; positive probe only through degree four.')
