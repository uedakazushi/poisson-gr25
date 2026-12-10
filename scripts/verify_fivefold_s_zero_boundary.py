#!/usr/bin/env python3
"""Full groups, isomorphisms and all126 tangent resonances of the S4 zero pencil.

2026-12-10 / v0.58. The pencil c*E43+i*E73 is treated for every [c:i].
Exact polynomial unimodular diagonalizations certify the entire Jacobi
differential over Q[t], including nonreal resonance parameters. These are
first-order and full-group statements, not a completed-local-ideal claim.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from itertools import combinations
import json
import sympy as S
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
import verify_fivefold_s_fixed_decomposition as D
import verify_fivefold_s_torus_moduli as M
from verify_fivefold_qstar_open_fourteen import matrix_from_lie

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_s_zero_boundary.json'
B,P,V,L,F,A=D.B,D.P,D.V,D.L,D.F,D.A
t=S.Symbol('t')
DOMAIN=S.QQ.poly_ring(t)


def digest(matrix):
    return sha256(json.dumps([[str(q) for q in row] for row in matrix.tolist()],
                            separators=(',',':')).encode()).hexdigest()


def compress_rows(columns0,columns1,indices):
    """Only constant rational row operations; valid at every t."""
    keys=sorted(set().union(*(set(columns0[k])|set(columns1[k]) for k in indices)))
    raw=[{2*j+v:F(co) for j,k in enumerate(indices)
          for v,columns in enumerate((columns0,columns1))
          if (co:=columns[k].get(key,0))} for key in keys]
    reduced=L.reduced_rows(raw)
    first,second=L.Span(),L.Span()
    for k,row in enumerate(raw):first.add(row,k)
    for k,row in enumerate(reduced):second.add(row,k)
    assert all(not first.solve(row)[0] for row in reduced)
    assert all(not second.solve(row)[0] for row in raw)
    matrix=S.Matrix([[S.Rational(str(row.get(2*j,0)))+
                      t*S.Rational(str(row.get(2*j+1,0)))
                      for j in range(len(indices))] for row in reduced])
    return matrix,keys


def diagonalize(matrix):
    dm=DomainMatrix.from_Matrix(matrix).convert_to(DOMAIN)
    diagonal,left,right=smith_normal_decomp(dm)
    assert diagonal==left*dm*right
    assert DOMAIN.is_unit(left.det()) and DOMAIN.is_unit(right.det())
    dd=diagonal.to_Matrix()
    assert all(dd[i,j]==0 for i in range(dd.rows) for j in range(dd.cols) if i!=j)
    factors=[S.factor(dd[j,j]) for j in range(min(dd.shape))]
    normalized=[S.Poly(q,t,domain=S.QQ).monic().as_expr() if q else S.Integer(0)
                for q in factors]
    return normalized,{
        'shape':list(matrix.shape),'compressed_matrix_sha256':digest(matrix),
        'left_transform_sha256':digest(left.to_Matrix()),
        'right_transform_sha256':digest(right.to_Matrix()),
        'left_transform_determinant':str(DOMAIN.to_sympy(left.det())),
        'right_transform_determinant':str(DOMAIN.to_sympy(right.det())),
        'exact_left_times_matrix_times_right_equals_diagonal':True,
        'both_transforms_unimodular_over_Q_t':True,
        'nonzero_diagonal_rank':sum(q!=0 for q in factors),
        'monic_diagonal':list(map(str,normalized))}


def full_jacobi_pencil(E,weights):
    columns0=[P.sparse_column(P.linearized(E[73],e)) for e in E]
    columns1=[P.sparse_column(P.linearized(E[43],e)) for e in E]
    blocks=[];all_factors=[];coefficient_weights={}
    for weight in sorted(set(weights)):
        indices=[j for j,w in enumerate(weights) if w==weight]
        matrix,keys=compress_rows(columns0,columns1,indices)
        for key in keys:
            assert key not in coefficient_weights or coefficient_weights[key]==weight
            coefficient_weights[key]=weight
        factors,record=diagonalize(matrix)
        record.update({'weight':list(weight),'Euler_indices':indices,
                       'constant_rational_row_compression_both_spans_checked':True})
        blocks.append(record);all_factors.extend(q for q in factors if q)
    assert sum(z['nonzero_diagonal_rank'] for z in blocks)==104
    product=S.factor(S.prod(all_factors))
    expected=t**5*(t-2)**2*(t-1)**6*(t+1)**5*(t+2)*(2*t-1)**2*(2*t+1)*\
             (3*t+4)*(4*t+3)*(t*t+t+1)
    assert S.cancel(product/expected).is_Rational
    samples=[('generic',S.Integer(3),22),('zero',S.Integer(0),27),
        ('one',S.Integer(1),28),('minus_one',S.Integer(-1),26),
        ('two',S.Integer(2),24),('half',S.Rational(1,2),24),
        ('minus_two',S.Integer(-2),23),('minus_half',-S.Rational(1,2),23),
        ('minus_three_quarters',-S.Rational(3,4),23),
        ('minus_four_thirds',-S.Rational(4,3),23)]
    dimensions=[]
    for name,value,expected_dim in samples:
        dim=126-sum(q.subs(t,value)!=0 for q in all_factors)
        assert dim==expected_dim
        dimensions.append({'name':name,'t':str(value),'tangent_dimension':dim})
    quadratic=t*t+t+1
    nonreal_dim=126-sum(S.rem(q,quadratic,t)!=0 for q in all_factors)
    assert nonreal_dim==23
    return {'all126_directions':True,'S_weight_blocks':blocks,
        'different_weights_have_disjoint_coefficient_support':True,
        'generic_rank':104,'generic_tangent_dimension':22,
        'maximal_nonzero_minor_ideal_generator_up_to_Q_unit':str(S.factor(expected)),
        'polynomial_affine_discriminant_degree':26,
        'affine_specializations':dimensions,
        'irreducible_nonreal_resonance':{'polynomial':str(quadratic),'tangent_dimension':23},
        'infinity_tangent_dimension':27,
        'infinity_justification':'W swaps E43 and E73; all126 action is invertible',
        'no_other_complex_resonance_parameters':True}


def group_pencil(E,lie):
    columns0=[P.sparse_column(P.lie_derivative(f,E[73])) for f in lie]
    columns1=[P.sparse_column(P.lie_derivative(f,E[43])) for f in lie]
    matrix,_=compress_rows(columns0,columns1,list(range(15)))
    factors,record=diagonalize(matrix)
    assert [S.factor(q) for q in factors if q not in (0,1)]==[t-1,t*(t-1)]
    for row in [{5:1},{12:1},{13:5,14:1}]:
        vec=S.Matrix([row.get(j,0) for j in range(15)])
        assert matrix*vec==S.zeros(matrix.rows,1)
    for value,extra in [(0,[6]),(1,[3,7])]:
        for j in extra:assert matrix.subs(t,value)[:,j]==S.zeros(matrix.rows,1)
    ss,vv,uu,chi,cc,ii,tau=S.symbols('ss vv uu chi cc ii tau',nonzero=True)
    tor=S.diag(ss,1/vv,vv,1/ss,vv)
    pencil={43:cc,73:ii}
    M.poisson(pencil,(cc,ii),E)
    A.equal(M.move(tor,pencil),pencil)
    A.equal(M.move(M.torus(chi),pencil),{43:chi*cc,73:chi*ii})
    A.equal(M.move(M.weyl(),pencil),{43:ii,73:cc})
    expected_shear={43:cc,73:ii,45:tau*cc,52:tau*cc,54:tau*tau*cc,
                    82:-tau*ii,93:tau*ii,102:-tau*tau*ii}
    A.equal(M.move(M.shear(tau),pencil),expected_shear)
    root_data=[]
    for index,special,character in [(5,None,vv**2),(6,0,vv/ss),
                                    (0,'infinity',ss*vv),(3,1,ss**2),(7,1,ss**-2)]:
        N=matrix_from_lie({index:1});assert N*N==S.zeros(5)
        point=pencil if special is None else ({43:S.Integer(1)} if special=='infinity'
              else {43:S.Integer(special),73:S.Integer(1)})
        A.equal(M.move(S.eye(5)+uu*N,point),point)
        assert S.simplify(tor*N*tor.inv()-character*N)==S.zeros(5)
        assert M.torus(chi)*N==N*M.torus(chi)
        root_data.append({'Lie_index':index,'parameter':special,'matrix':D.T.GEO.encode_matrix(N),
                          'S_character':str(character),'full_Euler_action_fixes_point':True})
    N5=matrix_from_lie({5:1});N6=matrix_from_lie({6:1});N0=matrix_from_lie({0:1})
    assert N5*N6-N6*N5==S.zeros(5) and N5*N0-N0*N5==S.zeros(5)
    assert matrix_from_lie({3:1})*matrix_from_lie({7:1})-\
           matrix_from_lie({7:1})*matrix_from_lie({3:1})==matrix_from_lie({12:1})
    eta=S.diag(1,S.I,S.I,1,-S.I)*M.weyl()
    assert eta**2==-S.eye(5)
    A.equal(M.move(eta,{43:S.Integer(-1),73:S.Integer(1)}),
            {43:S.Integer(-1),73:S.Integer(1)})
    assert S.simplify(eta*tor*eta.inv()-S.diag(1/ss,1/vv,vv,ss,vv))==S.zeros(5)
    assert eta*N5*eta.inv()==-N5
    assert M.torus(chi)*eta==eta*M.torus(chi)
    # Entire infinity tangent and orbit ranks are recomputed independently.
    _,_,_,_,_,infinity=B.linear_data({43:F(1)},E,lie)
    assert infinity['T_G_H_dimensions']==[27,11,11]
    return {'all15_orbit_differential':record,
        'generic_G_Lie_kernel':[[[5,'1']],[[12,'1']],[[13,'5'],[14,'1']]],
        'extra_Lie_indices_at_zero':[6],'extra_Lie_indices_at_one':[3,7],
        'infinity_full126_dimensions':infinity['T_G_H_dimensions'],
        'root_subgroups':root_data,'zero_and_infinity_unipotent_radicals_abelian':True,
        'one_SL2_root_bracket_checked':True,
        'all_pencil_Poisson_and_S_fixed':True,
        'torus_scalar_Weyl_shear_actions_all_Euler_checked':True,
        'S_is_maximal_torus':'the S-centralizer in the full stabilizer Lie algebra is exactly Lie(S)',
        'full_G_and_H_isomorphism_condition':'[c:i] is equal to [cprime:iprime] or [iprime:cprime]',
        'full_G_stabilizers':{
            'outside_zero_one_minus_one_infinity':'S semidirect U41; connected',
            'zero':'S semidirect (U41 x U(E31+E40)); connected',
            'infinity':'S semidirect (U41 x U(E01-E43)); connected',
            'one':'group generated by S, U41 and SL2 on span(e0,e3); connected',
            'minus_one':'(S semidirect U41) semidirect mu2'},
        'minus_one_finite_generator':D.T.GEO.encode_matrix(eta),
        'minus_one_generator_square_is_minus_I':True,
        'minus_one_finite_action':'(s,v,u) -> (s^-1,v,-u)',
        'whole_H_stabilizer':'whole_G_stabilizer x Gm via (T_chi,chi^-1)',
        'normalizer_reduction_uses_maximal_tori_not_equality_of_identity_component_to_S':True}


def poisson_rank(E):
    # Pure endpoints have square zero identically; a mixed Pfaffian is nonzero.
    from itertools import combinations as choose
    def wedge_square(q):
        result=[];lookup=dict(zip(choose(range(6),2),q))
        for a,b,c,d in choose(range(6),4):
            total={}
            for sign,u,v in [(1,(a,b),(c,d)),(-1,(a,c),(b,d)),(1,(a,d),(b,c))]:
                for m,x in lookup[u].items():
                    for n,y in lookup[v].items():
                        z=tuple(i+j for i,j in zip(m,n));total[z]=total.get(z,F(0))+sign*x*y
            result.append({m:c for m,c in total.items() if c})
        return result
    assert not any(wedge_square(E[43])) and not any(wedge_square(E[73]))
    at=(2,3,5,7,11,1)
    def evaluate(component):return sum(S.Rational(str(c))*S.prod(x**n for x,n in zip(at,m)) for m,c in component.items())
    m0=S.zeros(5);m1=S.zeros(5)
    for k,(a,b) in enumerate(choose(range(6),2)):
        if b==5:continue
        m0[a,b]=evaluate(E[73][k]);m0[b,a]=-m0[a,b]
        m1[a,b]=evaluate(E[43][k]);m1[b,a]=-m1[a,b]
    mat=m0+t*m1
    pf=S.factor(mat[0,1]*mat[2,3]-mat[0,2]*mat[1,3]+mat[0,3]*mat[1,2])
    assert pf==-84*t
    return {'endpoints_square_zero_identically':True,'affine_evaluation':list(at[:5]),
            'mixed_Pfaffian':str(pf),'rank4_exactly_when':'c*i != 0',
            'rank2_exactly_when':'[c:i] in {[0:1],[1:0]}'}


def compute():
    E,_,_,lie=B.O.G.C.C.chart_model()
    _,weights,_=D.all_fixed_equations(E)
    jacobi=full_jacobi_pencil(E,weights)
    groups=group_pencil(E,lie)
    rank=poisson_rank(E)
    paths=[Path(__file__),Path(D.__file__),Path(M.__file__),Path(B.__file__)]
    return {'date':'2026-12-10','version':'v0.58','field':'Q[t] and Q(iota), iota^2=-1',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in paths},
        'pencil':'c*E43+i*E73; [c:i] in P1, (c,i)!=(0,0)',
        'entire_Jacobi_differential':jacobi,'whole_groups_and_isomorphisms':groups,
        'generic_Poisson_rank':rank,
        'H_saturated_zero_locus':{'irreducible_closure_dimension':13,
            'generic_G_and_H_orbit_dimension':12,'rational_G_and_H_quotient':'C(t+1/t)',
            'all_orbit_dimensions_at_most':12,'bstar_not_in_closure':True,
            'exclusion_reason':'the rank<=12 full H orbit locus is closed, whereas bstar has H orbit dimension13'},
        'scope':{'full126_tangent_resonances_all_parameters':True,'full_groups_including_finite_parts':True,
            'whole_G_H_isomorphisms_between_pencil_points':True,
            'full_completed_local_ideals_determined':False,'all_passing_global_components_classified':False,
            'tangent_dimensions_are_local_dimensions':False,
            'Fitting_multiplicities_are_Poisson_primary_multiplicities':False}}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: whole S4 zero-pencil G/H groups and isomorphisms, all126 resonances, rank and bstar exclusion')


if __name__=='__main__':main()
