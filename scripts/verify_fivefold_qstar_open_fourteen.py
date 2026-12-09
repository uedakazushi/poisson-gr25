#!/usr/bin/env python3
"""Two distinct dimension-14 components through p_open and qstar.

Version 0.50, 2026-12-10. Each displayed point has full tangent dimension15
and H-orbit dimension14. The one remaining normal direction has nonzero
quadratic obstruction. The manuscript's one-variable formal argument gives
C[[14 variables,z]]/(z^2), so each reduced H-orbit closure is a genuine full
component of dimension14 and generic multiplicity2. Their two-dimensional
square-zero stabilizer pencils have respectively one and zero projective
rank-one members, proving separation. Exact Euler contractions put both
p_open and qstar on both components. No full local decomposition at p_open
or new Q000/whole-constant-space containment is inferred.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_open as O

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_qstar_open_fourteen.json'
P,V,L,F=O.P,O.V,O.L,O.Q
CURVE_COEFFICIENTS=[
    {0:O.AFFINE_POINT,1:O.NORMAL[6],2:{44:-1},
     3:{72:F(-1,2),14:F(1,2),42:F(1,2)},
     4:{40:F(-1,4),26:F(-1,4),71:F(-1,4),38:F(1,4)}},
    {0:O.AFFINE_POINT,1:O.NORMAL[6],
     2:{44:F(-1,2),92:F(1,2),29:F(-1,2),81:1},
     3:{72:F(-3,4),14:F(3,4),42:F(-1,4),47:-1},
     4:{40:F(-3,16),26:F(5,16),71:F(-3,16),38:F(3,16)},
     5:{11:F(-3,4)},6:{6:F(3,16)}},
]
LINE_DIRECTIONS=[
    {115:1,50:1,39:F(1,2),37:F(-1,4)},
    {115:1,37:F(5,16),50:1,39:F(-3,4),36:F(5,8),46:F(1,2),48:F(-1,2)},
]
EXPECTED_KERNELS=[
    [{0:1},{10:1,9:F(1,2),5:F(-1,4),3:1}],
    [{5:1,0:1},{10:1,0:F(-5,16),9:F(-1,4),3:1}],
]


def curve(index,u):
    result={}
    for degree,row in CURVE_COEFFICIENTS[index].items():
        L.accumulate(result,row,u**degree)
    return result


def rational(row):
    return {i:F(c) for i,c in row.items() if c}


def symrow(row):
    return {i:S.Rational(str(c)) for i,c in row.items() if c}


def matrix_from_lie(row):
    matrices=V.POSITIVE_ROOTS+[{(j,i):a for (i,j),a in m.items()} for m in V.POSITIVE_ROOTS]
    matrices += [{(2,j):1} for j in [0,1,3,4]]
    matrices += [{(i,i):a for i,a in enumerate(r)} for r in V.DIAGONALS]
    result=S.zeros(5)
    for j,c in row.items():
        for ij,a in matrices[j].items():result[ij]+=S.Rational(str(c))*a
    return result


def compute():
    E,_,_,lie=O.G.C.C.chart_model()
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    def euler(tensor):
        remainder,row=coordinates.solve(P.sparse_column(tensor));assert not remainder
        return row
    R=flint.fmpq_mpoly_ctx.get(('u','v'));u,v=R.gens()
    t=S.Symbol('t',nonzero=True);torus=S.diag(1,t**2,t**-1,1,t**-2)
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert torus.T*omega*torus==omega and S.simplify(torus.det()-t**-1)==0
    a,b=S.symbols('a b');reports=[]
    for index in range(2):
        c=curve(index,u)
        assert not any(P.linearized(V.combine(c,E),V.combine(c,E)))
        base=rational(curve(index,F(1)));direction=rational(LINE_DIRECTIONS[index])
        line={i:R.constant(c) for i,c in base.items()}
        L.accumulate(line,direction,v)
        assert not any(P.linearized(V.combine(line,E),V.combine(line,E)))
        row=dict(base);L.accumulate(row,direction,F(1));tensor=V.combine(row,E)
        assert not any(P.linearized(tensor,tensor))
        derivative_columns=[P.sparse_column(P.linearized(tensor,e)) for e in E]
        derivative,jacobi_certificate=O.compact_rank(derivative_columns)
        orbit_columns=[P.sparse_column(P.lie_derivative(f,tensor)) for f in lie]
        gspan,gcertificate=O.compact_rank(orbit_columns)
        hcolumns=orbit_columns+[P.sparse_column(tensor)]
        hspan,hcertificate=O.compact_rank(hcolumns)
        assert [126-len(derivative),len(gspan),len(hspan)]==[15,13,14]
        assert gspan.relations==[rational(r) for r in EXPECTED_KERNELS[index]]

        # Exact tangent decomposition and one-dimensional normal obstruction.
        orbit_euler=[euler(P.lie_derivative(f,tensor)) for f in lie]+[row]
        tangent=L.Span()
        for i,column in enumerate(orbit_euler):tangent.add(column,i)
        normals=[]
        for relation in derivative.relations:
            if tangent.add(relation,16+len(normals))[0]:normals.append(relation)
        assert len(normals)==1
        normal=normals[0];nt=V.combine(normal,E)
        assert not any(P.linearized(tensor,nt))
        augmented_tangent,tc=O.compact_rank(hcolumns+[P.sparse_column(nt)])
        assert len(augmented_tangent)==15
        fullsource=O.compact_rank(hcolumns+[P.sparse_column(nt)]+[
            P.sparse_column(E[i]) for i in derivative.selected])[1]
        assert fullsource['rank']==126
        bracket=P.sparse_column(P.linearized(nt,nt))
        remainder,_=derivative.solve(bracket)
        assert remainder
        enlarged,obstruction_certificate=O.compact_rank(derivative_columns+[bracket])
        assert len(enlarged)==112

        # Full two-dimensional stabilizer pencils, not selected subalgebras.
        matrices=[matrix_from_lie(r) for r in EXPECTED_KERNELS[index]]
        assert all(A*B==S.zeros(5) for A in matrices for B in matrices)
        pencil=a*matrices[0]+b*matrices[1]
        minors=[S.expand(pencil.extract(I,J).det()) for I in combinations(range(5),2)
                for J in combinations(range(5),2)]
        ideal=S.groebner([f for f in minors if f],a,b,order='lex')
        wanted=[a*a-b*b/4,a*b-b*b/2] if index==0 else [a*a,a*b,b*b]
        assert list(ideal)==wanted

        # A rank-four chart witness.
        point=[F(0),F(0),F(0),F(0),F(1),F(0)]
        matrix=[[P.evaluate(P.entry(tensor,i,j),point) for j in range(5)] for i in range(5)]
        pfaffians=[matrix[i][j]*matrix[k][ell]-matrix[i][k]*matrix[j][ell]+matrix[i][ell]*matrix[j][k]
                   for i,j,k,ell in combinations(range(5),4)]
        assert pfaffians==list(map(F,[0,0,-2,0,0]))
        chart_minor=None
        for ids in combinations(range(5),4):
            determinant=flint.fmpq_mat([[matrix[i][j] for j in ids] for i in ids]).det()
            if determinant:
                chart_minor={'indices':list(ids),'determinant':str(determinant)};break
        assert chart_minor

        # The complete orbit curve has no negative powers and limit p_a.
        moved=O.G.A.pullback(torus,symrow(row),t**-1)
        assert all(S.cancel(c).is_polynomial(t) for c in moved.values())
        limit={i:S.expand(c).subs(t,0) for i,c in moved.items() if S.expand(c).subs(t,0)}
        O.G.A.equal(limit,symrow(O.AFFINE_POINT))
        reports.append({
            'component':'C14_q_'+str(index+1),
            'curve_coefficients':{str(k):O.G.encode(r) for k,r in CURVE_COEFFICIENTS[index].items()},
            'curve_entire_Jacobi_checked':True,'line_direction':O.G.encode(direction),
            'whole_line_Jacobi_checked':True,'representative':O.G.encode(row),
            'full_T_G_H_dimensions':[15,13,14],
            'all126_Jacobi_rank':jacobi_certificate,'full_G_orbit':gcertificate,
            'full_H_orbit':hcertificate,'normal_Euler_coordinates':O.G.encode(normal),
            'full_orbit_plus_normal':tc,'full_source_direct_sum':fullsource,
            'Jacobi_image_plus_normal_square_rank':obstruction_certificate,
            'nonzero_quadratic_obstruction':True,
            'full_completed_ring_uses_manuscript_one_variable_argument':'C[[s1,...,s14,z]]/(z^2)',
            'generic_component_dimension':14,'generic_multiplicity':2,
            'full_G_Lie_kernel':list(map(O.G.encode,EXPECTED_KERNELS[index])),
            'Lie_matrix_basis':list(map(O.G.matrix_encode,matrices)),
            'all_Lie_matrix_products_zero':True,
            'all_two_by_two_minor_ideal':list(map(str,ideal)),
            'projective_rank_one_members':1 if index==0 else 0,
            'rank_four_chart_point':list(map(str,point[:5])),'nonzero_four_minor':chart_minor,
            'five_chart_Pfaffians':list(map(str,pfaffians)),
            'contracting_G_torus':O.G.matrix_encode(torus),'torus_radical_multiplier':str(t**-1),
            'whole_orbit_curve_Euler':O.G.encode(moved),'orbit_curve_limit':'p_a',
        })

    # p_a is G-conjugate to p_open; the latter contracts to qstar under H.
    go=S.eye(5);go[1,1],go[1,4],go[4,1],go[4,4]=1,S.Rational(1,2),-1,S.Rational(1,2)
    O.G.A.equal(O.G.A.pullback(go,symrow(O.OPEN_POINT),S.Integer(1)),symrow(O.AFFINE_POINT))
    qstar={103:S.Integer(-1),125:S.Integer(1)}
    grading=S.diag(t,t,t,t**-1,t**-1)
    contraction={i:S.expand(t**4*c) for i,c in O.G.A.pullback(grading,symrow(O.OPEN_POINT),t).items()}
    expected=dict(qstar);expected.update({48:-t**2,85:t**2,111:-t**4})
    O.G.A.equal(contraction,expected)
    assert all(c.is_polynomial(t) for c in contraction.values())
    dependencies=[Path(__file__),Path(O.__file__),Path(O.G.__file__)]
    return {
        'version':'0.50','date':'2026-12-10','field':'Q; complex geometric conclusions use manuscript',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'components':reports,'two_distinct_new_genuine_full_components':True,
        'distinctness_uses_rank_one_pencil_invariant_and_dense_H_orbits':True,
        'all_previously_certified_components_have_dimension_at_least_15':True,
        'certified_fivefold_component_lower_bound':38,
        'dimension_distribution':{'21':1,'17':3,'16':7,'15':25,'14':2},
        'certified_rank_four_components_through_qstar':37,
        'p_open_to_p_affine_matrix':O.G.matrix_encode(go),
        'qstar_contraction':{'G_matrix':O.G.matrix_encode(grading),'radical_multiplier':str(t),
                             'Poisson_scalar':str(t**4),'full_Euler_curve':O.G.encode(contraction),
                             'limit':O.G.encode(qstar),'all_coefficients_checked':True},
        'both_new_components_contain_p_open_and_qstar_uses_closedness':True,
        'Q000_containment_newly_claimed':False,'whole_constant_space_containment_newly_claimed':False,
        'full_global_exhaustion_claimed':False,
    }


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: two distinct genuine14 components, full generic double rings, full126 ranks and Jacobi, stabilizer separation, p_open/qstar containment; fivefold lower bound38.')

if __name__=='__main__':main()
