#!/usr/bin/env python3
"""Complete intrinsic tangent strata of the E/F affine two-planes.

Smith forms of the full polynomial matrices over Q[v] retain every rank-drop
parameter.  The grading cocharacter reduces u to 0 or 1.
Rational specializations are checked directly; the two E roots over Q(sqrt(3))
are checked independently by restriction of scalars to a doubled Q matrix.
No Singular, finite-field computation, or floating-point arithmetic is used.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
from sympy.matrices.normalforms import smith_normal_form
import verify_fivefold_ef_global as G

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_ef_strata.json'
P,V,L,Q = G.P,G.V,G.L,G.Q


def mix(left,right,value):
    result = dict(left)
    L.accumulate(result,right,Q(value))
    return result


def smith_pencil(left,right,v):
    keys = sorted(set().union(*left,*right))
    matrix = S.Matrix([[S.Rational(str(a.get(k,0)))+v*S.Rational(str(b.get(k,0)))
                        for a,b in zip(left,right)] for k in keys])
    diagonal = smith_normal_form(matrix,domain=S.QQ[v])
    nonzero = [S.Poly(diagonal[i,i],v,domain=S.QQ).monic()
               for i in range(min(diagonal.shape)) if diagonal[i,i] != 0]
    factors = [S.factor(p.as_expr()) for p in nonzero if p.degree() > 0]
    return {'full_matrix_shape':[len(keys),len(left)],
            'generic_rank':len(nonzero),
            'nonunit_invariant_factors':list(map(str,factors))},factors


def rational_rank(left,right,value):
    span = L.Span()
    for i,(a,b) in enumerate(zip(left,right)):
        span.add(mix(a,b,value),i)
    return len(span)


def quadratic_rank(left,right,a,b):
    """Rank at v=a+b*sqrt(3), through the underlying Q-linear map."""
    span = L.Span()
    for i,(c,d) in enumerate(zip(left,right)):
        real,irr = mix(c,d,a),{k:Q(b)*value for k,value in d.items()}
        first,second = {},{}
        for k in set(real)|set(irr):
            if real.get(k,0):
                first[k,0] = real[k]
                second[k,1] = real[k]
            if irr.get(k,0):
                first[k,1] = irr[k]
                second[k,0] = 3*irr[k]
        span.add(first,2*i)
        span.add(second,2*i+1)
    assert len(span)%2 == 0
    return len(span)//2


def compute():
    E,weights,_,lie = G.C.C.chart_model()
    v,t = S.Symbol('v'),S.Symbol('t',nonzero=True)
    change = S.diag(t,t,t,1/t,1/t)
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    assert change.T*omega*change == omega and change.det() == t
    reports = {}
    expected_points = {'E':{'0':(18,18),'+1':(17,16),'-1':(17,16)},
                       'F':{'-1':(17,16),'0':(16,16),'+1':(18,17)}}
    for name in ('E','F'):
        rows = [{i:Q(str(value)) for i,value in G.DATA[name][key].items()}
                for key in ('theta','constant','linear')]
        tensors = [V.combine(row,E) for row in rows]
        for row,power in zip(rows,[-2,-4,-2]):
            G.A.equal(G.A.pullback(change,{i:S.Rational(str(c)) for i,c in row.items()},t),
                      {i:t**power*S.Rational(str(c)) for i,c in row.items()})
        D = [[P.sparse_column(P.linearized(q,e)) for e in E] for q in tensors]
        O = [[P.sparse_column(P.lie_derivative(field,q)) for field in lie]
             +[P.sparse_column(q)] for q in tensors]
        parameters = []
        for u in (0,1):
            left = [mix(a,b,u) for a,b in zip(D[0],D[1])]
            right = D[2]
            blocks,allfactors = [],[]
            degrees = range(5) if u == 0 else ['all']
            for degree in degrees:
                print('Smith Jacobi:',name,'u=',u,'degree=',degree,flush=True)
                ids = [i for i,w in enumerate(weights) if degree == 'all' or w == degree]
                block,factors = smith_pencil([left[i] for i in ids],[right[i] for i in ids],v)
                block['degree'] = degree
                assert block['generic_rank'] == (111 if degree == 'all' else [6,27,42,31,5][degree])
                blocks.append(block);allfactors += factors
            qpoly = v*v+48*v+528
            expected = ([qpoly,v+24,v+24,(v+24)*qpoly] if u == 0 else
                        [v+24,v+24,(v+24)*qpoly]) if name == 'E' else (
                        [(v+2)*(2*v+3)/2,(2*v+3)/2,(v+2)*(2*v+3)*(4*v+7)/8]
                        if u == 0 else [(2*v+3)/2,(v+2)*(2*v+3)*(4*v+7)/8])
            assert len(allfactors) == len(expected)
            assert all(S.expand(a-b) == 0 for a,b in zip(allfactors,expected))
            specialized = []
            for theta,tangents in expected_points[name].items():
                if name == 'E':
                    coefficient = {'0':0,'+1':4,'-1':-4}[theta]
                    value = -24+coefficient*S.sqrt(3)
                    rank = (rational_rank(left,right,-24) if coefficient == 0 else
                            quadratic_rank(left,right,-24,coefficient))
                else:
                    value = {'-1':-S.Integer(2),'0':-S.Rational(7,4),'+1':-S.Rational(3,2)}[theta]
                    rank = rational_rank(left,right,str(value))
                tangent = 126-rank
                predicted = 15+sum(S.simplify(f.subs(v,value)) == 0 for f in allfactors)
                assert tangent == predicted == tangents[u]
                specialized.append({'theta':theta,'v':str(value),'full_tangent_dimension':tangent,
                                    'independent_exact_rank':rank})
            orbital_left = [mix(a,b,u) for a,b in zip(O[0],O[1])]
            orbital_right = O[2]
            orbital = []
            for count,rank in [(15,13),(16,13 if u == 0 else 14),(18,15)]:
                print('Smith orbit:',name,'u=',u,'columns=',count,flush=True)
                aa,bb = orbital_left[:count],orbital_right[:count]
                if count == 18:
                    aa = aa+[P.sparse_column(tensors[1]),P.sparse_column(tensors[2])]
                    bb = bb+[{},{}]
                data,ff = smith_pencil(aa,bb,v)
                assert data['generic_rank'] == rank and not ff
                data['type'] = {15:'G',16:'H',18:'H plus two-plane'}[count]
                orbital.append(data)
            parameters.append({'normalized_u':u,'Jacobi_blocks':blocks,
                               'specialized_exact_rank_checks':specialized,
                               'all_v_orbit_and_family_Smith':orbital})
        reports[name] = {
            'arithmetic_parameter_theta':'sqrt(3)*(v+24)/12' if name == 'E' else '4*v+7',
            'grading_conjugation':G.matrix_encode(change),
            'grading_rho':'t','grading_H_scalar':'t^2',
            'transformed_parameters':['u/t^2','v'],
            'all_u_reduced_to_zero_or_one_over_C':True,
            'normalized_parameter_tables':parameters,
            'full_tangent_dimension_off_theta_0_plus_minus_1':15,
            'off_exceptional_set_full_regular_uses_component_dimension':True,
            'all_parameter_G_orbit_dimension':13,
            'H_orbit_dimension_u_zero_nonzero':[13,14],
            'all_parameter_H_plus_plane_rank':15,
            'jump_values_do_not_determine_additional_branches_or_thickness':True,
        }
    deps = [Path(__file__),Path(G.__file__),Path(G.C.C.__file__)]
    return {'date':'2026-12-08','version':'v0.39','field':'Q[v], with exact Q(sqrt(3)) specializations',
            'direct_source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in deps},
            'all_126_Jacobi_and_all_15_G_directions_retained':True,
            'families':reports,'Singular_required':False,'finite_fields_used':False,
            'formal_proof_assistant_used':False}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: exact complete E/F tangent strata, cocharacter reduction and all-parameter orbit/family ranks.')
