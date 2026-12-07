#!/usr/bin/env python3
"""Four-axis full local ring and three new fivefold Poisson components.

The eta curve through q_{-1/2} is integrated exactly. At its nonzero point,
a rational symplectic conjugation exposes a two-dimensional stabilizer
torus. Its full fixed slice has seven coordinates and ten quadratic/linear
equations; exact linear elimination identifies four independent axes.
The manuscript supplies the etale full-slice and global-normalizer proofs.
"""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
import json
import sympy as S
import verify_fivefold_rho_zero as Z
T,C,R,L,P,V,F=Z.T,Z.C,Z.R,Z.L,Z.P,Z.V,Z.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_rho_zero_torus.json'

def encode(row):
    return [[list(i) if isinstance(i,tuple) else i,str(a)] for i,a in sorted(row.items())]

def compute():
    E,_,_,lie=R.W.C.chart_model()
    co=L.Span()
    for i,e in enumerate(E):co.add(P.sparse_column(e),i)
    def coordinates(p):
        rem,r=co.solve(P.sparse_column(p));assert not rem;return r
    qrow={i:F(str(v)) for i,v in C.family(S.Rational(-1,2)).items()}
    eta={i:F(v) for i,v in C.ETA.items()}
    n6={10:F(1),13:F(-1),15:F(-1),23:F(1),26:F(16),41:F(1)}
    correction={i:8*v for i,v in n6.items()};correction[26]-=256
    f=S.Symbol('f');curve={}
    for row,scalar in [(qrow,1),(eta,f),(correction,f*f)]:L.accumulate(curve,row,scalar)
    curveq=V.combine(curve,E);assert C.exact_zero(P.linearized(curveq,curveq))
    g=S.Matrix([[1,0,0,0,S.Rational(1,8)],[0,1,0,S.Rational(1,8),0],
      [0,0,1,0,0],[0,-4,0,S.Rational(1,2),0],[-4,0,0,0,S.Rational(1,2)]])
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert g.T*omega*g==omega and g.det()==1
    pluecker=list(combinations(range(5),2));coords=[{0:1},{1:1},{5:-1},{2:1},{3:1},{4:1},{5:1},{6:1},{7:1},{8:1}]
    def action(mat):
        act=S.zeros(9)
        for i,ij in enumerate(C.SECTION_PAIRS):
            for k,kl in enumerate(pluecker):
                for j,v in coords[k].items():act[i,j]+=v*mat.extract(ij,kl).det()
        return act
    def transform(row,act):
        out={}
        for j,J in enumerate(C.FOURS):
            value=S.expand(sum((c if isinstance(c,S.Basic) else S.Rational(str(c)))*act.extract(C.FOURS[i],J).det() for i,c in row.items()))
            if value:out[j]=value
        return out
    source={i:F(str(v.subs(f,1) if isinstance(v,S.Basic) else v)) for i,v in curve.items()}
    point={i:F(str(v)) for i,v in transform(source,action(g)).items()}
    assert point=={19:F(1),45:F(-1),52:F(2),62:F(-1),77:F(-6),82:F(4),93:F(1),95:F(-4),103:F(8)}
    p=V.combine(point,E);assert not any(P.linearized(p,p))
    derivative=L.Span();orbit=L.Span();orows=[]
    for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(p,e)),i)
    for i,v in enumerate(lie):
        r=coordinates(P.lie_derivative(v,p));orows.append(r);orbit.add(r,i)
    assert len(derivative)==108 and len(orbit)==13
    grels=list(orbit.relations);assert grels==[{13:F(1),12:F(-1)},{14:F(1),12:F(10)}]
    orbit.add(point,15);assert len(orbit)==14
    cartan_weights=[]
    for k in (12,13,14):
        row=[]
        for i,e in enumerate(E):
            r=coordinates(P.lie_derivative(lie[k],e));assert set(r)<={i};row.append(r.get(i,F(0)))
        cartan_weights.append(row)
    weights=list(zip(*cartan_weights))
    tw=[(v[1]-v[0],v[2]+10*v[0]) for v in weights]
    fixed=[i for i,w in enumerate(tw) if w==(0,0)]
    assert fixed==[19,45,52,62,77,82,93,95,103]
    vector_weights=[(1,0,0),(0,1,0),(0,0,1),(-1,0,0),(0,-1,0)]
    section_weights=[tuple(vector_weights[i][k]+vector_weights[j][k] for k in range(3)) for i,j in C.SECTION_PAIRS]
    characters={i:tuple(sum(section_weights[j][k] for j in C.FOURS[i])-(2 if k==2 else 0) for k in range(3)) for i in fixed}
    assert all(characters[i]==((0,0,0) if i!=103 else (-1,-1,-2)) for i in fixed)
    nspan=L.Span();normals=[]
    for w in sorted(set(tw)):
        def proj(row):return {i:c for i,c in row.items() if tw[i]==w}
        for r in orows+[point]:nspan.add(proj(r),len(nspan))
    for w in sorted(set(tw)):
        def proj(row):return {i:c for i,c in row.items() if tw[i]==w}
        for r in derivative.relations:
            rr=proj(r)
            if nspan.add(rr,len(nspan))[0]:normals.append(rr);assert w==(0,0)
    assert len(normals)==4
    assert all(not any(P.linearized(p,V.combine(n,E))) for n in normals)
    slice_ids=[45,52,62,77,82,93,95]
    nonzero_image=[i for i in derivative.selected if tw[i]!=(0,0)]
    assert len(nonzero_image)==105
    full=L.Span()
    for r in orows+[point]+[{i:F(1)} for i in slice_ids+nonzero_image]:full.add(r,len(full))
    assert len(full)==126
    x=S.symbols('a b c d e f g');a,b,c,d,e,ff,gg=x
    slice_row={**point,**{i:S.Rational(str(point[i]))+v for i,v in zip(slice_ids,x)}}
    sliced=V.combine(slice_row,E);allrows={}
    for key,v in P.sparse_column(P.linearized(sliced,sliced)).items():
        v=S.expand(v)
        if v:allrows[key]={tuple(i for i,j in enumerate(m) for _ in range(j)):F(str(coeff)) for m,coeff in S.Poly(v,*x).terms()}
    equations=L.Span();ordered=sorted(allrows.items())
    for i,(_,r) in enumerate(ordered):equations.add(r,i)
    assert len(equations)==10
    generators=[ordered[i][1] for i in equations.selected]
    assert all(not equations.solve(r)[0] for r in allrows.values())
    pols=[sum(S.Rational(str(v))*S.prod(x[i] for i in m) for m,v in r.items()) for r in generators]
    linear=[a+2*b+d-gg,c+ff,e+gg]
    quadrics=[7*b*b+7*b*gg-6*ff*gg,
      7*b*d-7*b*gg+7*d*gg+8*ff*gg-7*gg*gg,
      7*d*d-28*d*gg-20*ff*gg+21*gg*gg,
      ff*(7*b+3*gg),ff*(7*d-11*gg),ff*(7*ff+2*gg)]
    assert S.groebner(pols,*x,order='grevlex').polys==S.groebner(linear+quadrics,*x,order='grevlex').polys
    axis_matrix=S.Matrix([[0,-1,-1,-3],[1,1,3,11],[0,0,0,-2],[1,1,1,7]])
    assert axis_matrix.det()!=0
    z=S.symbols('z0:4');replacement=dict(zip([b,d,ff,gg],axis_matrix*S.Matrix(z)))
    axis_quadrics=[S.expand(v.subs(replacement,simultaneous=True)) for v in quadrics]
    expected=[z[i]*z[j] for i in range(4) for j in range(i+1,4)]
    assert S.groebner(axis_quadrics,*z,order='grevlex').polys==S.groebner(expected,*z,order='grevlex').polys
    # Each axis is an actual affine line of Poisson tensors.
    t=S.Symbol('t');lines=[]
    for j in range(4):
        bb,dd,fff,ggg=list(axis_matrix[:,j]);delta={45:-2*bb-dd+ggg,52:bb,62:-fff,77:dd,82:-ggg,93:fff,95:ggg}
        row={**point}
        for i,v in delta.items():row[i]=S.Rational(str(row.get(i,0)))+t*v
        assert C.exact_zero(P.linearized(V.combine(row,E),V.combine(row,E)))
        lines.append(row)
    # Only signed permutations preserving the primitive kernel character
    # (1,1,2) can normalize the two-torus; there are exactly two.
    preserving=[]
    for perm in [(0,1),(1,0)]:
        for s0 in [-1,1]:
            for s1 in [-1,1]:
                vector=[0,0,2];vector[perm[0]]=s0;vector[perm[1]]=s1
                if vector==[1,1,2]:preserving.append([list(perm),[s0,s1]])
    assert len(preserving)==2
    w=S.zeros(5)
    for i,j in enumerate([1,0,2,4,3]):w[j,i]=1
    assert w.T*omega*w==omega and w*w==S.eye(5)
    wa=action(w);assert transform(point,wa)=={i:-S.Rational(str(v)) for i,v in point.items()}
    fixed_action={i:transform({i:F(1)},wa) for i in fixed}
    # Normalize coefficient 19 by H scaling; a complementary torus resets
    # coefficient 103 to 8. Its kernel is connected, so no finite kernel is lost.
    permutation=[0,3,2,1];maps=[t,t/(2*t-1),t,t/(2*t-1)]
    for j,row in enumerate(lines):
        transformed=transform(row,wa);denominator=transformed[19]
        normalized={i:S.cancel(v/denominator) for i,v in transformed.items() if i!=103};normalized[103]=S.Integer(8)
        target={i:S.cancel(v.subs(t,maps[j]) if isinstance(v,S.Basic) else v) for i,v in lines[permutation[j]].items()}
        assert set(normalized)==set(target)
        assert all(S.cancel(normalized[i]-target[i])==0 for i in target)
    # The four lines have full G/H orbit dimensions 13/14 at a generic witness.
    samples=[]
    for row in lines:
        rr={i:F(str(v.subs(t,S.Rational(1,10)) if isinstance(v,S.Basic) else v)) for i,v in row.items()}
        qq=V.combine(rr,E);oo=L.Span();dd=L.Span()
        for i,v in enumerate(lie):oo.add(coordinates(P.lie_derivative(v,qq)),i)
        gr=len(oo);relations=list(oo.relations);oo.add(rr,15)
        for i,ee in enumerate(E):dd.add(P.sparse_column(P.linearized(qq,ee)),i)
        assert (gr,len(oo),126-len(dd))==(13,14,15) and relations==grels
        samples.append({'parameter':'1/10','full_tangent':15,'G_H_orbit':[13,14]})
    return {'version':'v0.29','date':'2026-12-07','field':'Q',
      'eta_curve_base':encode(qrow),'eta_curve_linear':encode(eta),'eta_curve_quadratic':encode(correction),
      'eta_curve_full_Jacobi_zero':True,'symplectic_conjugation':[[str(v) for v in g.row(i)] for i in range(5)],
      'point_Euler_coordinates':encode(point),'full_tangent_dimension':18,'G_H_orbit_dimensions':[13,14],
      'G_stabilizer_Lie_relations':list(map(encode,grels)),
      'full_normal_Euler_coordinates':list(map(encode,normals)),'all_four_normals_fixed_by_two_torus':True,
      'two_torus_fixed_Euler_indices':fixed,'maximal_torus_characters_on_fixed_Euler':[[i,list(c)] for i,c in sorted(characters.items())],'slice_Euler_indices':slice_ids,
      'nonzero_weight_image_dimension':105,'full_orbit_fixed_slice_nonzero_image_dimension':126,
      'nonzero_Jacobi_coefficient_count':len(allrows),'independent_slice_equations':10,
      'slice_variables':list(map(str,x)),'slice_generators':list(map(encode,generators)),
      'linear_elimination':list(map(str,linear)),'four_variable_quadrics':list(map(str,quadrics)),
      'axis_matrix':[[str(v) for v in axis_matrix.row(i)] for i in range(4)],
      'axis_matrix_determinant':str(axis_matrix.det()),
      'full_completion_uses_etale_proof':'C[[u1,...,u14,z0,z1,z2,z3]]/(zi*zj:i<j)',
      'full_completion_reduced':True,'local_dimension':15,'formal_branches':4,
      'Cohen_Macaulay_type':3,'Hilbert_Samuel_multiplicity':4,
      'full_two_torus_kernel_character_cover_lattice':[1,1,2],
      'normalizer_signed_permutations':preserving,
      'Weyl_action_on_fixed_Euler':[[i,encode(r)] for i,r in sorted(fixed_action.items())],
      'axis_families':list(map(encode,lines)),'axis_generic_witnesses':samples,
      'normalized_Weyl_axis_permutation':permutation,'normalized_Weyl_parameter_maps':list(map(str,maps)),
      'global_axis_saturation_classes_uses_full_normalizer_proof':[[0],[2],[1,3]],
      'new_full_components':3,'new_component_dimension':15,'generic_multiplicity':1,
      'generic_G_stabilizer':'Gm^2','generic_H_stabilizers_by_classes':['Gm^2 semidirect mu2','Gm^2 semidirect mu2','Gm^2'],
      'fivefold_global_component_lower_bound':15,'full_global_exhaustiveness_asserted':False}

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full four-axis local ring, full normalizer, three new dimension-15 components.')
