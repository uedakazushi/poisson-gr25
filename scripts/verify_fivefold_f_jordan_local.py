#!/usr/bin/env python3
"""Entire local ring along the F-plane Jordan divisor.

Every one of the 126 Jacobi directions is used, at u=0 and u=1.
The two quadratic obstruction classes span (x*y,y^2), with the constant
family direction unobstructed at u=0.  The exact affine family and constant
full tangent rank along its Jordan line imply that the ENTIRE residual
ideal is y*(x,y), by the divisibility and Nakayama argument in the paper.
No stabilization of a finite jet is used to claim a complete local ring.
"""
from argparse import ArgumentParser
from copy import deepcopy
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_f_minus_component as FM

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_f_jordan_local.json'
P,V,L,F = G.P,G.V,G.L,G.Q


def encode_monomials(row):
    return [[list(m),str(c)] for m,c in sorted(row.items())]


f_minus_curve = FM.curve


def remaining_resonance_probes(E,lie,euler,linear):
    """A full node at theta=-1, and quadratic starting data at theta=+1."""
    reports = []
    for v in (S.Integer(-2),S.Rational(-3,2)):
        row = {i:F(str(c)) for i,c in G.family('F',1,v).items()}
        q = V.combine(row,E)
        derivative = L.Span()
        for i,e in enumerate(E):
            derivative.add(P.sparse_column(P.linearized(q,e)),i)
        orbit_rows = [euler(P.lie_derivative(field,q)) for field in lie]+[row]
        orbit = L.Span()
        for i,r in enumerate(orbit_rows):
            orbit.add(r,i)
        assert len(orbit) == 14
        normals = []
        for r in [linear]+derivative.relations:
            if orbit.add(r,16+len(normals))[0]:
                normals.append(r)
        assert len(normals) == (2 if v == -2 else 3)
        full = L.Span()
        for r in orbit_rows+normals+[{i:F(1)} for i in derivative.selected]:
            full.add(r,len(full))
        assert len(full) == 126
        tensors = [V.combine(r,E) for r in normals]
        rows = {}
        for i,j in combinations_with_replacement(range(len(normals)),2):
            column = P.sparse_column(P.linearized(tensors[i],tensors[j]))
            if i == j:
                column = {k:c/2 for k,c in column.items()}
            residual,_ = derivative.solve(column)
            for key,c in residual.items():
                rows.setdefault(key,{})[i,j] = c
        x = S.symbols('x0:'+str(len(normals)))
        polynomials = [sum(S.Rational(str(c))*x[i]*x[j] for (i,j),c in r.items())
                       for r in rows.values()]
        expected = ([x[0]*x[1]] if v == -2 else
                    [18*x[0]*x[1]-3*x[1]*x[2]+2*x[2]**2,
                     3*x[0]*x[2]-x[2]**2])
        gb = S.groebner(polynomials,*x,order='grevlex',domain=S.QQ)
        assert gb.polys == S.groebner(expected,*x,order='grevlex',domain=S.QQ).polys
        # Each quadratic ideal has dimension one.  Together with the known
        # C_F_15 through the point, this gives full local dimension exactly15.
        supports = [{i for i,e in enumerate(p.LM(order=gb.order).exponents) if e}
                    for p in gb.polys]
        from itertools import combinations
        codimension = next(k for k in range(len(x)+1) if any(
            all(set(cut)&support for support in supports)
            for cut in combinations(range(len(x)),k)))
        assert len(x)-codimension == 1
        report = {'u':1,'v':str(v),'full_tangent_dimension':126-len(derivative),
                  'H_orbit_dimension':14,'normal_Euler_coordinates':list(map(G.encode,normals)),
                  'quadratic_obstruction_generators':list(map(str,expected)),
                  'quadratic_initial_cone_dimension':1,'full_local_dimension':15}
        if v == -2:
            w = S.Symbol('w')
            curve = f_minus_curve(w)
            G.A.equal({i:c.subs(w,0) for i,c in curve.items()},G.family('F',1,-2))
            G.A.equal({i:S.diff(c,w).subs(w,0) for i,c in curve.items()},
                      {i:4*S.Rational(str(c)) for i,c in normals[1].items()})
            actual = P.sparse_column(P.linearized(V.combine(curve,E),V.combine(curve,E)))
            assert all(S.cancel(c) == 0 for c in actual.values())
            parameter = 4*w/(1+w)**2
            image_correction = {i:S.factor(curve.get(i,0)-S.Rational(str(row.get(i,0)))
                                      -parameter*S.Rational(str(normals[1].get(i,0))))
                                for i in range(126)}
            image_correction = {i:c for i,c in image_correction.items() if c != 0}
            assert set(image_correction) <= set(derivative.selected)
            assert all(c.subs(w,0) == 0 and S.diff(c,w).subs(w,0) == 0
                       for c in image_correction.values())
            sample = {i:F(str(c.subs(w,S.Rational(1,2)))) for i,c in curve.items()}
            tensor = V.combine(sample,E)
            _,jacobi_certificate = G.rank_witness([
                P.sparse_column(P.linearized(tensor,e)) for e in E])
            orbits = [euler(P.lie_derivative(field,tensor)) for field in lie]
            _,g_certificate = G.rank_witness(orbits)
            _,h_certificate = G.rank_witness(orbits+[sample])
            assert (jacobi_certificate['rank'],g_certificate['rank'],h_certificate['rank']) == (111,13,14)
            report.update({'second_curve_Euler_coefficients':G.encode(curve),
                           'second_curve_parameter':'w, w^2 != 1',
                           'normal_parameter_y':str(parameter),
                           'all_full_Jacobi_coefficients_identically_zero':True,
                           'full_image_correction':G.encode(image_correction),
                           'image_correction_has_no_orbit_or_x_component':True,
                           'second_curve_half_Jacobi_rank_certificate':jacobi_certificate,
                           'second_curve_half_G_rank_certificate':g_certificate,
                           'second_curve_half_H_rank_certificate':h_certificate,
                           'entire_completion_for_all_u_nonzero':'C[[s1,...,s14,x,y]]/(x*y)',
                           'full_formal_ideal_proof':'two actual transverse smooth branches and nonzero quadratic obstruction',
                           'two_reduced_formal_branches':True,
                           'second_branch_global_component':'C_Eprime_15',
                           'global_identification_uses_f_minus_component_verifier_and_manuscript':True})
        else:
            report['full_formal_ideal_and_branch_structure_not_determined'] = True
        reports.append(report)
    return reports


def compute():
    E,degrees,_,lie = G.C.C.chart_model()
    coordinates = L.Span()
    for i,e in enumerate(E):
        coordinates.add(P.sparse_column(e),i)
    def euler(tensor):
        rem,row = coordinates.solve(P.sparse_column(tensor))
        assert not rem
        return row
    base_rows = [{i:F(str(c)) for i,c in G.DATA['F'][key].items()}
                 for key in ('theta','constant','linear')]
    base_tensors = [V.combine(row,E) for row in base_rows]
    assert all(not any(P.linearized(a,b))
               for a,b in combinations_with_replacement(base_tensors,2))
    tau = S.Symbol('tau',nonzero=True)
    matrix = S.diag(tau,tau,tau,1/tau,1/tau)
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    assert matrix.T*omega*matrix == omega and matrix.det() == tau
    for row,power in zip(base_rows,[-2,-4,-2]):
        G.A.equal(G.A.pullback(matrix,{i:S.Rational(str(c)) for i,c in row.items()},tau),
                  {i:tau**power*S.Rational(str(c)) for i,c in row.items()})
    cases = []
    for u in (0,1):
        qrow = {i:F(str(c)) for i,c in G.family('F',u,S.Rational(-7,4)).items()}
        q = V.combine(qrow,E)
        assert not any(P.linearized(q,q))
        columns = [P.sparse_column(P.linearized(q,e)) for e in E]
        derivative,dcert = G.rank_witness(columns)
        assert len(derivative) == 110
        orbit_rows = [euler(P.lie_derivative(field,q)) for field in lie]
        gorbit,gcert = G.rank_witness(orbit_rows)
        orbit,hcert = G.rank_witness(orbit_rows+[qrow])
        hcert = deepcopy(hcert)
        assert len(gorbit) == 13 and len(orbit) == 13+u
        orbit_dimension = len(orbit)
        # x is the actual v-family direction; z is the u-direction when u=0.
        candidates = [base_rows[2]]+([base_rows[1]] if u == 0 else [])
        candidates += derivative.relations
        normals = []
        for row in candidates:
            if orbit.add(row,16+len(normals))[0]:
                normals.append(row)
        assert len(normals) == 3-u and normals[0] == base_rows[2]
        if u == 0:
            assert normals[1] == base_rows[1]
        full_columns = orbit_rows+[qrow]+normals+[
            {i:F(1)} for i in derivative.selected]
        full,fcert = G.rank_witness(full_columns)
        assert len(full) == 126
        N = [V.combine(row,E) for row in normals]
        obstruction_rows = {}
        lifts = []
        for i,j in combinations_with_replacement(range(len(normals)),2):
            column = P.sparse_column(P.linearized(N[i],N[j]))
            if i == j:
                column = {k:c/2 for k,c in column.items()}
            rem,lift = derivative.solve(column)
            for key,c in rem.items():
                obstruction_rows.setdefault(key,{})[i,j] = c
            lifts.append({'monomial':[i,j],'image_lift':G.encode(lift),
                          'residual_nonzero':bool(rem)})
        quadratic = L.Span()
        ordered = sorted(obstruction_rows.items())
        for i,(_,row) in enumerate(ordered):
            quadratic.add(row,i)
        assert len(quadratic) == 2
        y = len(normals)-1
        expected = [{(0,y):F(1)},{(y,y):F(1)}]
        expected_span = L.Span()
        for i,row in enumerate(expected):
            expected_span.add(row,i)
        assert all(not expected_span.solve(row)[0] for row in obstruction_rows.values())
        witnesses = []
        for row in expected:
            rem,expression = quadratic.solve(row)
            assert not rem
            witnesses.append({'monomial_polynomial':encode_monomials(row),
                              'combination_of_all_residual_rows':G.encode(expression)})
        cases.append({
            'u':u,'v':'-7/4','base_Euler_coordinates':G.encode(qrow),
            'full_Jacobi_rank_certificate':dcert,
            'G_orbit_rank_certificate':gcert,'H_orbit_rank_certificate':hcert,
            'full_tangent_dimension':16,'H_orbit_dimension':orbit_dimension,
            'normal_order':['x=v+7/4','z=u','y=extra'] if u == 0 else ['x=v+7/4','y=extra'],
            'normal_Euler_coordinates':list(map(G.encode,normals)),
            'full_orbit_normal_image_basis_certificate':fcert,
            'all_quadratic_image_lifts':lifts,
            'quadratic_residual_rows':[
                {'Jacobi_key':[key[0],list(key[1])],'polynomial':encode_monomials(row)}
                for key,row in ordered],
            'quadratic_ideal_generators':['x*y','y^2'],
            'quadratic_generator_combination_witnesses':witnesses,
        })
    # The elementary primary decomposition and nilpotent module are checked
    # algebraically; identification with the full germ uses the paper lemma.
    x,y,t = S.symbols('x y t')
    gb = S.groebner([t*y,(1-t)*x,(1-t)*y*y],t,x,y,order='lex')
    intersection = [p.as_expr() for p in gb.polys if not p.as_expr().has(t)]
    assert S.groebner(intersection,x,y).polys == S.groebner([x*y,y*y],x,y).polys
    probes = remaining_resonance_probes(E,lie,euler,base_rows[2])
    deps = [Path(__file__),Path(G.__file__),Path(G.C.C.__file__),Path(FM.__file__)]
    return {
        'date':'2026-12-08','version':'v0.40','field':'Q, completed over C',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in deps},
        'all_126_Jacobi_directions_retained':True,
        'all_six_affine_family_compatibility_brackets_zero':True,
        'all_Euler_scaling_identity_checked':True,
        'all_nonzero_u_H_conjugate_to_one':True,
        'all_u_Jordan_full_tangent_dimension':16,
        'cases':cases,
        'full_completion_for_every_u':'C[[s1,...,s14,x,y]]/(x*y,y^2)',
        'full_completion_proof':'exact smooth affine family; full constant tangent rank along Jordan line; residual divisibility; Nakayama',
        'finite_jet_stabilization_not_used':True,
        'reduced_completion':'C[[s1,...,s14,x]]',
        'nilradical':'(y), square-zero and isomorphic to C[[s1,...,s14]]',
        'primary_decomposition':['(y)','(x,y^2)'],
        'associated_prime_dimensions':[15,14],
        'unique_reduced_local_component':'C_F_15',
        'Hilbert_Samuel_multiplicity':1,
        'remaining_F_resonance_starting_data':probes,
        'formal_proof_assistant_used':False,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: F Jordan all-u completion (xy,y^2), negative resonance u!=0 node (xy), positive resonance dimension15.')
