#!/usr/bin/env python3
"""Closed-condition exclusions for the full P1 germ.

The normal radical-shear subgroup gives a closed stabilizer-rank condition,
excluding E/F/E-prime/F-plus at once. Constant contraction also excludes
L/V/L-prime, and independently F. Generic-multiplicity exclusions and the
remaining component list use the precise local-ring argument in the paper.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from itertools import combinations
import json
import flint
import sympy as S
import verify_fivefold_qstar_p1_local as Q
import verify_fivefold_ef_global as EF
import verify_fivefold_ef_constants as EC
import verify_fivefold_f_minus_component as EP
import verify_fivefold_f_plus_local as FP

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_p1_component_exclusions.json'
P,V,L,F=Q.P,Q.V,Q.L,Q.F


def encode(row):
    return [[int(i),str(c)] for i,c in sorted(row.items()) if c]


def compute():
    old=json.loads(Q.CERTIFICATE.read_text())
    row={i:F(c) for i,c in old['point_Euler']}
    E,_,_,lie=Q.B.O.G.C.C.chart_model()
    q=V.combine(row,E)
    assert not any(P.linearized(q,q))
    euler=L.Span()
    for i,e in enumerate(E):euler.add(P.sparse_column(e),i)
    columns=[]
    for j in (8,9,10,11):
        remainder,c=euler.solve(P.sparse_column(P.lie_derivative(lie[j],q)))
        assert not remainder
        columns.append(c)
    action,rank_certificate=EF.rank_witness(columns)
    assert len(action)==4
    generators=[Q.B.F14.matrix_from_lie({j:F(1)}) for j in (8,9,10,11)]
    for j,m in zip((0,1,3,4),generators):
        expected=S.zeros(5);expected[2,j]=1
        assert m==expected

    # Verify a nonzero radical-shear stabilizer on the entire displayed
    # families; H invariance and closedness extend this to their closures.
    u,v,t=S.symbols('u v t')
    context=flint.fmpq_mpoly_ctx.get(('u','v','t'))
    data=[('E',EF.family('E',u,v),{10:F(3,4),11:F(1)}),
          ('F',EF.family('F',u,v),{10:F(1),11:F(1)}),
          ('Eprime',EP.curve(t),{10:F(1),11:F(1)}),
          ('Fplus',FP.curve(t),{10:F(1),11:F(1)})]
    family_witnesses=[]
    for name,family,kernel in data:
        denominator=S.lcm([S.denom(S.cancel(c)) for c in family.values()])
        coeffs={i:context.from_dict({mon:F(str(c)) for mon,c in
            S.Poly(S.cancel(denominator*z),u,v,t).terms()})
            for i,z in family.items()}
        tensor=V.combine(coeffs,E)
        generator=V.combine(kernel,lie)
        assert not any(P.lie_derivative(generator,tensor))
        family_witnesses.append({'component':name,'Lie_U_generator':encode(kernel),
            'common_denominator':str(denominator),
            'all_family_parameters_radical_shear_action_zero':True})

    chart=S.symbols('a b c d e')
    evaluation=[0,0,1,0,0]
    matrix=Q.T.GEO.chart_matrix(q,chart).subs(dict(zip(chart,evaluation)))
    assert matrix==S.Matrix([[0,-1,-2,0,0],[1,0,-3,1,-3],[2,3,0,0,4],
                             [0,-1,0,0,2],[0,3,-4,-2,0]])
    A,B,C,D,EE,FF,GG,HH,I,J=[matrix[i,j] for i,j in
        [(0,1),(0,2),(1,2),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4),(3,4)]]
    incidence=S.Matrix([[A,0,D],[B,A,EE+2*FF],[C,B,2*GG+HH],[0,C,I]])
    minors=[incidence[list(rs),:].det() for rs in combinations(range(4),3)]
    assert minors[0]==-10
    variables,phi,_=EC.decic()
    decic_value=S.expand(phi.subs(dict(zip(variables,[A,B,C,D,EE,FF,GG,HH,I])),simultaneous=True))
    assert decic_value==56960

    sources=[Path(__file__),Q.CERTIFICATE,Path(EF.__file__),Path(EC.__file__),
             Path(EP.__file__),Path(FP.__file__)]
    return {'date':'2026-12-10','version':'v0.55','field':'Q and polynomial rings over Q',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
        'P1_Euler':encode(row),'all_Jacobi_zero':True,
        'normal_radical_shear_subgroup':{
            'Lie_basis_indices':[8,9,10,11],
            'Lie_basis_matrices':[EF.matrix_encode(m) for m in generators],
            'definition':'U=Hom(V/R,R), R=ker(omega)',
            'P1_Lie_U_action_Euler_columns':list(map(encode,columns)),
            'P1_action_rank':4,'rank_certificate':rank_certificate,
            'P1_Lie_stabilizer_intersects_Lie_U_trivially':True,
            'all_family_witnesses':family_witnesses,
            'excluded_components_by_H_invariant_closed_rank_condition':['E','F','Eprime','Fplus'],
            'closure_argument_proved_in_manuscript':True},
        'constant_evaluation':{
            'chart_point':evaluation,'matrix':EF.matrix_encode(matrix),
            'Xi8_incidence_matrix':EF.matrix_encode(incidence),
            'all_Xi8_three_minors':list(map(str,minors)),
            'outside_Xi8':True,'excluded_components':['L','V','Lprime'],
            'F_decic_value':str(decic_value),'independent_F_exclusion':True,
            'constant_contraction_uses_existing_manuscript_theorem':True},
        'additional_multiplicity_exclusion_uses_manuscript':{
            'if_any_15_component_passes_full_ring':'C[[s1,...,s14,u,v]]/(uv,v^2)',
            'then_the_unique_15_component_is_generically_reduced':True,
            'generic_nonreduced_15_components_cannot_pass':True,
            'not_a_computational_claim_of_dimension15':True},
        'remaining_known_15_candidates':['rho_p4','rho_pminus','T_1','T_2','T_n','Sp_1','Sp_2']+
            ['Tstar_'+str(i) for i in range(2,9)],
        'remaining_known_15_candidate_count':14,
        'P1_dimension_or_component_membership_not_decided_by_this_checker':True}


def main():
    parser=ArgumentParser();parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert json.loads(CERTIFICATE.read_text())==result
    print('PASS: P1 radical-shear action has rank4; E/F/Eprime/Fplus and L/V/Lprime excluded; Phi=56960')


if __name__=='__main__':main()
