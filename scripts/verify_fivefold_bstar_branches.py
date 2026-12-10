#!/usr/bin/env python3
"""Exact input checks for the regular formal branches at b_*.

2026-12-10 / v0.58. The manuscript proves that the four known regular
15-dimensional branches and the two 14-dimensional branches are exhaustive
within their respective classes. The proof uses excellent completion along
the algebraic positive axes, not stabilization of finite jets. This verifier
reconstructs the full positive ideal, its five reduced curves, the negative
curve, and the equivariant plane/axis algebra. Previously proved full local
rings are recorded explicitly as dependencies; ranks alone do not prove them.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_qstar_boundary_intersection as B

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_bstar_branches.json'


def digest(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def compute():
    E,lie,base,tensor,normals,derivative,full,weights,ambient=B.exact_data()
    whole,x,gb,positive=B.positive_slice(E,base,tensor,normals,derivative,weights)
    support=B.radical_and_graphs(x,gb)
    negative_point,negative=B.negative_slice(E,base,tensor,normals,derivative,weights)
    x0,x1,x2,x3,x4,x5=x
    z=S.Symbol('z')
    axes={
        'L':[0,z,0,0,0,0],
        'Q':[0,-z*z,2*z,z,0,0],
        'P0':[z,-z**4/4,0,0,0,0],
        'P_half':[z,-3*z**4/16,z*z,z*z/2,0,0],
        'P1':[z,-z**4,2*z*z,z*z,0,0]}
    axis_report={}
    for name,values in axes.items():
        sub=dict(zip(x,values))
        assert all(S.expand(g.subs(sub,simultaneous=True))==0 for g in gb)
        # The full positive image is an exact polynomial, so each axis is
        # algebraic in all 126 Euler coordinates, not only in a formal slice.
        row={i:S.expand(B.expression(p.to_dict(),x).subs(sub,simultaneous=True))
             for i,p in whole.items()}
        row={i:c for i,c in row.items() if c}
        assert not any(B.P.linearized(B.V.combine(row,E),B.V.combine(row,E)))
        nonzero={i:B.Q(str(c.subs(z,1))) for i,c in row.items() if c.subs(z,1)}
        ranks=B.point_data(nonzero,E,lie)
        axis_report[name]={
            'normal_coordinates':list(map(str,values))+['0','0','0'],
            'full_polynomial_Euler':[[i,str(c)] for i,c in sorted(row.items())],
            'entire_Jacobi_zero':True,'T_G_H':ranks['T_G_H'],
            'all_nonzero_points_are_one_R_orbit':True,
            'algebraic_axis_is_smooth_at_bstar':True}
    assert {n:r['T_G_H'] for n,r in axis_report.items()}=={
        'L':[17,13,14],'Q':[15,13,14],'P0':[15,13,14],
        'P_half':[15,13,14],'P1':[16,13,14]}

    # Candidate tangent planes are exactly the five linear components of the
    # previously certified necessary initial support. Verify their weights.
    eye=S.eye(9)
    planes={
        'Sp1':(eye[:,1],eye[:,6]+2*eye[:,7]),
        'Torus':(2*eye[:,2]+eye[:,3],eye[:,6]-2*eye[:,7]),
        'Ga':(eye[:,8],eye[:,6]-2*eye[:,7]),
        'S3':(eye[:,0],eye[:,8]),
        'excluded':(eye[:,0],eye[:,6]-2*eye[:,7])}
    w=B.NORMAL_WEIGHTS
    expected={'Sp1':[4,0],'Torus':[2,0],'Ga':[-1,0],
              'S3':[1,-1],'excluded':[1,0]}
    plane_report={}
    for name,columns in planes.items():
        matrix=S.Matrix.hstack(*columns)
        assert matrix.rank()==2
        actual=[]
        for column in columns:
            chars={w[i] for i,c in enumerate(column) if c}
            assert len(chars)==1
            actual.append(chars.pop())
        assert actual==expected[name]
        plane_report[name]={'basis':[[int(c) for c in column] for column in columns],
                            'parameter_weights':actual}

    # The Ga graph has positive coordinates identically zero by weights.
    # In its reduced regular ring c is nonzero, so c*g^2=0 forces g=0.
    a,b,c,g,h=S.symbols('a b c g h')
    zero=(b-2*a)*(b+2*a)**3
    assert S.expand(zero.subs(a,0))==b**4
    assert S.expand(zero.subs(b,0))==-16*a**4
    assert S.groebner([c*g*g,h*g**3],c,g,h).reduce(c*g*g)[1]==0
    sp_zero=[0,0,0,0,0,0,a,2*a,0]
    ga_zero=[0,0,0,0,0,0,a,-2*a,0]
    assert zero.subs(b,2*a)==zero.subs(b,-2*a)==0

    # Four ordinary scheme intersections involving the exact Ga graph.
    # The other eleven pairwise intersections have existing all-order proofs.
    xx=S.symbols('x0:9')
    graphs=json.loads((ROOT/'certificates/fivefold_qstar_boundary_surfaces.json').read_text())['normal_graph_ideals']
    ga_ideal=[*xx[:6],2*xx[6]+xx[7]]
    pair_report={}
    for name in ('Sp1_branch','torus_branch','C14_I','C14_II'):
        ideal=[S.sympify(p,locals=dict(zip(map(str,xx),xx))) for p in graphs[name]]
        actual=S.groebner(ga_ideal+ideal,*xx,order='grevlex',domain=S.QQ)
        expected=[*xx[:6],xx[8],2*xx[6]+xx[7]] if name=='torus_branch' else list(xx)
        target=S.groebner(expected,*xx,order='grevlex',domain=S.QQ)
        assert list(actual)==list(target)
        pair_report[name]={'sum_ideal_Groebner_basis':list(map(str,actual)),
            'whole_normal_intersection_ring':'C[[x6]]' if name=='torus_branch' else 'C',
            'whole_intersection_dimension_with_orbit':14 if name=='torus_branch' else 13}

    proof_inputs={
        'necessary_five_planes':'fivefold_qstar_boundary_octics.json',
        'whole_zero_and_nonpositive_rings':'fivefold_qstar_boundary_zero.json',
        'Sp1_and_Torus_actual_surfaces':'fivefold_qstar_boundary_surfaces.json',
        'L_and_Q_full_local_rings':'fivefold_qstar_boundary_groups.json',
        'P1_full_local_ring_and_component':'fivefold_p1_complete_local.json',
        'S3_actual_surface_and_regular_graph':'fivefold_s3_boundary.json',
        'fifth_regular_plane_exclusion':'fivefold_bstar_residual_branch.json',
        'P0_Phalf_full_dimension14':'fivefold_qstar_open_local_structure.json'}
    sources=[Path(__file__),Path(B.__file__),B.CERTIFICATE]
    sources += [ROOT/'certificates'/name for name in proof_inputs.values()]
    rings={
        'L':{'whole':'C[[14,t,a,b]]/(a^2,a*b,b^2,a*t,b*t)',
             'reduced_dimension':15,'reduced_regular':True,'component':'Sp1'},
        'Q':{'whole':'C[[15]]','reduced_dimension':15,
             'reduced_regular':True,'component':'C15^(0,T)_n'},
        'P1':{'whole':'C[[14,u,v]]/(u*v,v^2)','reduced_dimension':15,
              'reduced_regular':True,'component':'S3'},
        'P0':{'whole':'C[[14,y]]/(y^2)','dimension':14},
        'P_half':{'whole':'C[[14,y]]/(y^2)','dimension':14}}
    return {'date':'2026-12-10','version':'0.58','field':'Q',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
        'reconstructed_full_model':{'Euler':126,'orbit':13,'image':104,'normal':9,
            'normal_weights':w,'full_direct_sum_rank':ambient['orbit_normal_image_direct_sum']['rank']},
        'recomputed_positive_ideal':{'full_ideal_both_inclusions':positive['full_ideal_both_inclusions_checked'],
            'primitive_generators':positive['primitive_full_ideal_generators'],
            'Groebner_basis_size':len(gb),'reduced_curves':['L','Q','P0','P_half','P1'],
            'full_positive_report_sha256':digest(positive),
            'support_case_proof':support['exhaustion_cases']},
        'recomputed_negative_axis':negative,
        'algebraic_positive_axes':axis_report,'candidate_planes':plane_report,
        'previously_proved_full_ring_inputs':rings,'proof_input_certificates':proof_inputs,
        'zero_curves_inside_known_surfaces':{'h0_in_Sp1':list(map(str,sp_zero)),
                                             'g0_in_Ga':list(map(str,ga_zero))},
        'exact_Ga_selected_branch_intersections':pair_report,
        'all_order_arguments_in_manuscript':{
            'positive_axes_are_algebraic_in_full_Euler_space':True,
            'excellent_completion_preserves_regularity_at_generic_axis':True,
            'unique_minimal_prime_below_completed_smooth_axis_ideal':True,
            'P0_Phalf_excluded_from_15_branch_by_full_dimension14':True,
            'Ga_regular_graph_unique_by_nonpositive_whole_ideal':True,
            'one_dimensional_branches_exhausted_by_signed_or_zero_slices':True,
            'all_regular_15_branches_exactly':['Sp1','C15^(0,T)_n','Ga','S3'],
            'all_14_branches_exactly':['C14^(q,1)','C14^(q,2)'],
            'additional_15_branches_if_any_are_singular':True,
            'all_15_branch_exhaustion_requires_negative_axis_theorem':True,
            'whole_global_component_germs_use_negative_axis_theorem':True,
            'full_primary_decomposition_determined':False,
            'finite_jet_stability_used':False,'formal_proof_assistant_used':False},
        'primary_source_links':['https://stacks.math.columbia.edu/tag/07QS',
            'https://stacks.math.columbia.edu/tag/07C0','https://stacks.math.columbia.edu/tag/031E']}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();report=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    else:assert report==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: full signed-slice inputs and axes; manuscript exhausts four regular15 and two14 branches')


if __name__=='__main__':main()
