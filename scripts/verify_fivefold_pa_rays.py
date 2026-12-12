#!/usr/bin/env python3
"""Exact inputs to the seven-branch theorem at p_a and p_o.

Retain all 126 directions at L and S_-, check the common ambient slice,
torus rescaling, the polynomial surface for the third fourteen-component
and 21 ordinary intersections. Formal descent, multiplicity comparison
and exhaustion use the arguments in fivefold_pa_rays.tex.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_pa_p1_local as P1
import verify_fivefold_qstar_boundary_intersection as BI
import verify_fivefold_qstar_boundary_negative_geometry as NEG
import verify_fivefold_qstar_boundary_surfaces as SUR

B, J, O = P1.B, P1.J, BI.O
P, V, L, F = B.P, B.V, B.L, B.F
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_pa_rays.json'


def decode(row):
    return {int(i): F(c) for i, c in row}


def initial_relations(q, derivative, normals, E, name):
    """Close the image of the ideal modulo m^(bound+1), lowest degree first."""
    bound = 3 if name == 'L' else 5
    n = len(normals)
    variables = ('a','b','c','d','e')[:n]
    ctx = flint.fmpq_mpoly_ctx.get(variables)
    first = {}
    for x, normal in zip(ctx.gens(), normals):
        L.accumulate(first, normal, x)
    rows, residual = P1.recursive_image(q, derivative, first, E, bound)
    whole = {}
    for r in residual.values():
        L.accumulate(whole, r, 1)
    span = J.JetSpan()
    for f in whole.values():
        span.add({(sum(m), tuple(m)): c for m, c in f.to_dict().items()})
    index = 0
    while index < len(span.queue):
        row = span.queue[index]
        index += 1
        if min(row)[0] == bound:
            continue
        for i in range(n):
            product = {}
            for (k, m), c in row.items():
                if k < bound:
                    u = list(m)
                    u[i] += 1
                    product[k+1, tuple(u)] = c
            if product:
                span.add(product)

    xx = S.symbols(' '.join(variables))
    dims, leading = [], []
    for k in range(2, bound+1):
        vectors = [r for (deg, _), r in span.pivots.items() if deg == k]
        dims.append(len(vectors))
        for r in vectors:
            leading.append(BI.expression({m:c for (d,m),c in r.items() if d == k}, xx))
    if name == 'L':
        a,b,c,d = xx
        expected = [9*a*a+4*d*d, a*b, b*d, a*d*c, a*d*d, d*d*c, d**3]
        assert dims == [3,14]
    else:
        a,b,c,d,e = xx
        beta = 18*b+c
        expected = [a*a, a*beta, a*c, beta*(2*beta**2-8*beta*c+5*c*c),
                    beta**2*c*c, beta*c**3, c**4*e]
        assert dims == [3,13,37,82]
    gb = S.groebner(leading, *xx, order='grevlex', domain=S.QQ)
    assert list(gb) == list(S.groebner(expected, *xx, order='grevlex', domain=S.QQ))
    result = {'order':bound, 'initial_dimensions':dims,
              'image_sha256':[J.digest_rows(rows[i]) for i in range(1,bound+1)],
              'obstruction_sha256':[J.digest_rows(residual[i]) for i in range(2,bound+1)],
              'initial_generators':list(map(str,expected)),
              'grevlex_basis':list(map(str,gb))}
    if name != 'L':
        h = S.Symbol('h')
        gg = S.groebner([f.subs(e,h-c) for f in expected],a,b,c,d,h,
                        order='grevlex',domain=S.QQ)
        lm = [p.LM(order=gg.order).as_expr() for p in gg.polys]
        assert set(lm) == {a*a,a*b,a*c,b**3,b*b*c*c,b*c**3,c**5}
        result.update({'free_parameters':['d','h=c+e'], 'leading_monomials':list(map(str,lm)),
                       'rank':11, 'numerator':[1,3,3,3,1]})
    return result


def ray_germs(E, lie, reps, weights, old):
    reports = {}
    for name, axis, dims, power, chars in [
            ('L','L',[17,13,13],1,[(-2,3),(-2,2),(2,2),(-2,1)]),
            ('negative_slant','negative',[18,13,13],3,
             [(-4,0),(-2,0),(-2,0),(2,0),(0,0)])]:
        row = reps[name]
        q, derivative, _, _, normals, linear = B.linear_data(row,E,lie)
        assert linear['T_G_H_dimensions'] == dims
        wt = [(a-power*b, a%(4 if name == 'L' else 1)) for a,b in weights]
        assert {wt[i] for i in row} == {(0,0)}
        assert all({wt[i] for i in r} == {expected} for r,expected in zip(normals, chars))
        positive = normals[2 if name == 'L' else 3]
        assert positive == ({115:F(1),37:F(1)} if name == 'L' else {115:F(1),105:F(2,3)})
        endpoint = dict(row)
        L.accumulate(endpoint, positive, F(1))
        assert endpoint == old[axis]
        assert not any(P.linearized(V.combine(positive,E),V.combine(positive,E)))
        assert not any(P.linearized(q,V.combine(positive,E)))
        reports[name] = {'full_linear_data':linear,'characters':[list(c) for c in chars],
                         'positive_direction':O.G.encode(positive),'old_axis':axis,
                         'positive_line_all_Jacobi_zero':True,
                         'jet':initial_relations(q,derivative,normals,E,name)}
    return reports


def chart(E, star, normals, ds, weights, reps, old):
    pa = O.AFFINE_POINT
    derivative = L.Span()
    for j,e in enumerate(E):
        derivative.add(P.sparse_column(P.linearized(V.combine(pa,E),e)),j)
    assert len(derivative) == len(ds) == 104
    dp, db = set(derivative.selected), set(ds.selected)
    assert dp-db == {81,94,116} and db-dp == {62,84,104}
    common = L.Span()
    for i in dp:
        common.add({i:F(1)},1000+i)
    for i,n in enumerate(O.NORMAL):
        if i != 7:
            common.add(n,i)
    assert len(common) == 113
    for i in db:
        assert not common.solve({i:F(1)})[0]
    for n in normals:
        assert not common.solve(n)[0]
    assert star == reps['bstar_axis']
    complete = L.Span()
    for i in dp:
        complete.add({i:F(1)},1000+i)
    for i,n in enumerate(O.NORMAL):
        complete.add(n,i)
    assert len(complete) == 114

    def project(row, base=pa):
        r = dict(row)
        L.accumulate(r,base,-1)
        remainder, coeff = complete.solve(r)
        assert not remainder
        return {i:c for i,c in coeff.items() if i < 10}

    change = [project(n,{}) for n in normals]
    for name, target in [('P0','P0'),('P_half','P_half'),('P1','P1'),
                         ('Q','Q'),('L','L'),('negative_slant','negative')]:
        r = old[target]
        assert project(r) == {**project(reps[name]),7:F(1)}
        a,b = {'P0':(1,1),'P_half':(1,1),'P1':(1,1),
               'Q':(2,2),'L':(4,4),'negative_slant':(-3,-1)}[name]
        assert all(y%b == 0 and y//b >= 0 and (x-a*(y//b))%2 == 0
                   and x-a*(y//b) >= 0 for x,y in [weights[i] for i in r])
        assert {i:c for i,c in r.items() if weights[i][0]*b == weights[i][1]*a} == reps[name]
    axes = {name:O.G.encode(project(r)) for name,r in reps.items()}

    source = json.loads(SUR.SOURCE.read_text())
    K,t,z = S.symbols('K t z')
    symbols = {'K':K,'t':t,'z':z}
    sp = SUR.symrow(source['quartic_weight_point_full_local_ring']['actual_curve']['whole_Euler_row'], symbols)
    tor = SUR.symrow(source['second_boundary_point_regular_and_rho_torus_component']
                     ['polynomial_curve_Euler_coefficients'],symbols)
    gamma = t*(t*t+2*t-4)/((t-1)*(t+2))
    beta = (3*t+2)*(2*t**3-7*t*t-8*t-4)/((t-1)**2*(t+2)**3)
    assert S.diff(gamma,t).subs(t,0) == 2 and beta.subs(t,0) == -1
    ga = NEG.family(t,z)
    coordinates = {}
    pivots = [62,71,84,92,102,104,114,115,118,120]
    for i,k in enumerate(pivots):
        assert k not in dp
        assert [n.get(k,0) for n in O.NORMAL] == [int(i == j) for j in range(10)]
    for label,row,step,den,expected in [
            ('Sp1',sp,4,S.Integer(1),{1:z,5:-t/2,7:1,8:t}),
            ('Torus',tor,2,(1-t)**3*(1+t/2)**4,{0:z*gamma,1:beta*z**2,3:z,7:1,8:t}),
            ('Ga',ga,None,S.Integer(1),{7:1,8:-2*t,9:z})]:
        surface = {}
        for i,c in row.items():
            if step is not None:
                assert weights[i][1]%step == 0
                c = c*z**(weights[i][1]//step)
            surface[i] = S.cancel(c/den)
        actual = {j:S.factor(surface.get(i,0)-S.Rational(str(pa.get(i,0))))
                  for j,i in enumerate(pivots)}
        O.G.A.equal(actual,expected)
        coordinates[label] = O.G.A.encode(actual)
    bad = []
    for i,(a,b) in enumerate(P1.RAYS.NORMAL_WEIGHTS):
        if i in (6,7,9):
            continue
        assert (a-b)%2 == 0 and (a-b)//2 >= -1
        if a < b:
            bad.append(i)
    assert bad == [0,2,4,5] and not set(bad)&set(project(old['P1']))
    q3 = decode(json.loads(P1.CERTIFICATE.read_text())['actual_axes']['negative_representative'])
    ctx = flint.fmpq_mpoly_ctx.get(('u','r'))
    u,r = ctx.gens()
    family = {}
    for i,k in q3.items():
        a,b = weights[i]
        assert (a+b)%2 == 0 and b >= abs(a)
        family[i] = k*u**((a+b)//2)*(-4*r)**((b-a)//2)
    assert {i:f(1,0) for i,f in family.items() if f(1,0)} == reps['P1']
    assert {i:f(0,1) for i,f in family.items() if f(0,1)} == reps['antidiagonal']
    tensor = V.combine(family,E)
    assert not any(P.linearized(tensor,tensor))
    projected = {}
    for exponent in {m for f in family.values() for m in f.to_dict()}:
        column = {i:f.to_dict().get(exponent,F(0)) for i,f in family.items()}
        component = project(column,pa if exponent == (0,0) else {})
        L.accumulate(projected,component,u**exponent[0]*r**exponent[1])
    assert projected == {0:2*u*r,1:-u**4,2:r,3:u**2,4:-4*r,6:u}
    return {'pa_image':derivative.selected,'bstar_image':ds.selected,
            'common_slice_dimension':len(common),'normal_pivots':pivots,
            'bstar_M_in_pa_normal_coordinates':list(map(O.G.encode,change)),
            'ten_axes':axes,'old_family_projections':coordinates,
            'S3_only_possible_poles_at_z0':bad,
            'C14_III_polynomial_surface':P1.encode_polynomial_row(family),
            'C14_III_all_Jacobi_zero':True}


def intersections():
    (v,b,r,c,f,m,u,h,t,z) = xx = S.symbols('V B R C F M U H T Z')
    ideals = {
        'Sp1':[v,r,c,f,u,t,z], 'Torus':[b+c*c,r,f,m,u,z,v*h-2*c*t],
        'Ga':[v,b,r,c,f,m,u], 'S3':[v,b+u**4,r,c-u*u,f,m,t],
        'I':[v,b+u**4/4,r,c,f,m,t,z], 'II':[v,b+3*u**4/16,r,c-u*u/2,f,m,t,z],
        'III':[v-2*u*r,b+u**4,c-u*u,f+4*r,m,h,t,z]}
    special = {('Torus','Ga'):[h,t], ('Ga','S3'):[h,z], ('S3','III'):[u]}
    pairs = {}
    for i,j in combinations(ideals,2):
        gb = S.groebner(ideals[i]+ideals[j],*xx,order='lex',domain=S.QQ)
        free = special.get((i,j), [h] if j!='III' else [])
        double = i in ('S3','I','II') and j in ('I','II','III') and (i,j)!=('S3','III')
        expected = [q if q != u or not double else u**2 for q in xx if q not in free]
        if (i,j) == ('S3','III'):
            expected = [v,b+u**4,r,c-u*u,f,m,h,t,z]
        assert list(gb) == list(S.groebner(expected,*xx,order='lex',domain=S.QQ)),(i,j,gb,expected)
        pairs[i+'/'+j] = {'free':list(map(str,free)), 'U_square_zero':double}
    assert len(pairs) == 21
    return {'normalized_ideals':{k:list(map(str,v)) for k,v in ideals.items()},
            'pair_intersections_without_12_orbit_variables':pairs}


def compute():
    E,lie,star,_,normals,ds,_,_,_ = BI.exact_data()
    original = json.loads(P1.INPUT.read_text())
    weights = original['torus_weight_data']['all126_Euler_weights']
    assert all({tuple(weights[i]) for i in n} == {w} for n,w in
               zip(O.NORMAL,P1.RAYS.NORMAL_WEIGHTS))
    reps = {k:decode(v['representative_Euler'])
            for k,v in original['ten_nonzero_curve_representatives'].items()}
    old = {k:decode(v['Euler']) for k,v in
           json.loads(BI.CERTIFICATE.read_text())['all_nonzero_curve_representatives'].items()}
    sources = [Path(__file__),Path(P1.__file__),Path(B.__file__),Path(J.__file__),Path(BI.__file__),
               Path(NEG.__file__), P1.INPUT,P1.CERTIFICATE,BI.CERTIFICATE,SUR.SOURCE,BI.C.CERTIFICATE]
    return {'version':'v0.61','date':'2026-12-12','field':'Q',
            'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
            'common_chart':chart(E,star,normals,ds,weights,reps,old),
            'ray_germs':ray_germs(E,lie,reps,weights,old),
            'reduced_formal_model_by_manuscript':intersections(),
            'full_dimension':15,'tangent_dimension':22,'multiplicity_by_associativity':14,
            'reduced_formal_branches':7,'passing_global_components':7,
            'full_nonreduced_primary_decomposition_claimed':False}


def main():
    parser = ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: L and S_- full-direction inputs, common slice, seven reduced graphs, 21 intersections')


if __name__ == '__main__':
    main()
