#!/usr/bin/env python3
"""Full-component membership of the rank-four affine-linear strata.

This file retains exact families, full Jacobi checks, and full normal
obstructions.  Membership of a dense H orbit is promoted to its entire
irreducible affine stratum only after checking the orbit dimension.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement, product
from pathlib import Path
import json
import sympy as S
from flint import fmpq as Q

import verify_intrinsic_fourfold as F
import verify_fourfold_affine_components as A
import verify_fourfold_affine_classification as C
import verify_fourfold_residual as R
import verify_fourfold_rank_two_local as W
import verify_fourfold_R1_membership as E

L, P = F.L, F.P
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'fourfold_affine_membership.json'


def rational_row(row):
    return {i: Q(str(a)) for i, a in row.items() if a}


def symbolic_row(row):
    return {i: S.Rational(str(a)) for i, a in row.items() if a}


def add_rows(*rows):
    result = {}
    for row in rows:
        for i, a in row.items():
            result[i] = S.expand(result.get(i, 0)+a)
    return {i: a for i, a in result.items() if a}


def scale_row(row, scalar):
    return {i: S.expand(E.rational(a)*scalar) for i, a in row.items() if a}


def act(row, action):
    result = {}
    for i, a in row.items():
        for j, b in action[i].items():
            result[j] = S.expand(result.get(j, 0)+E.rational(a)*b)
    return {i: a for i, a in result.items() if a}


def orbit_dimensions(basis, fields, row, tangent=False):
    q = F.linear_combination(basis, rational_row(row))
    assert not any(P.linearized(q, q))
    orbit = [P.sparse_column(P.lie_derivative(f, q)) for f in fields]
    result = [L.rank(orbit), L.rank(orbit+[P.sparse_column(q)])]
    if tangent:
        result.insert(0, 56-L.rank([P.sparse_column(P.linearized(q, b)) for b in basis]))
    return result


def torus_plane(row, plane):
    K = dict(zip(F.TORUS_INDICES, map(S.Integer, F.CARTAN_DIRECTION)))
    ray = dict(zip(F.TORUS_INDICES, map(S.Integer, F.TORUS_RAYS[plane])))
    alpha = row.get(14, 0)
    pivot = next(i for i, a in ray.items() if a)
    beta = S.simplify((row.get(pivot, 0)-alpha*K[pivot])/ray[pivot])
    E.equal_rows(row, add_rows(scale_row(K, alpha), scale_row(ray, beta)))
    return S.simplify(alpha), beta


def encode(row):
    return F.encode(row)


def decode(row):
    return {i: Q(a) for i, a in row}


def degree(bivector):
    return A.degree(bivector)


def coordinates(span, bivector):
    remainder, row = span.solve(P.sparse_column(bivector))
    assert not remainder
    return row


def full_obstructions(basis, fields, point):
    q = F.linear_combination(basis, point)
    assert not any(P.linearized(q, q))
    image = L.Span()
    for i, b in enumerate(basis):
        image.add(P.sparse_column(P.linearized(q, b)), i)
    orbit = L.Span()
    for i, field in enumerate(fields):
        orbit.add(P.sparse_column(P.lie_derivative(field, q)), i)
    gdim = len(orbit)
    stabilizer = list(orbit.relations)
    orbit.add(P.sparse_column(q), 8)
    hdim = len(orbit)
    normals = []
    for row in image.relations:
        b = F.linear_combination(basis, row)
        if orbit.add(P.sparse_column(b), 9+len(normals))[0]:
            normals.append(row)
    polynomials = [F.linear_combination(basis, row) for row in normals]
    obstruction = {}
    for i, j in combinations_with_replacement(range(len(polynomials)), 2):
        remainder, _ = image.solve(P.sparse_column(
            P.linearized(polynomials[i], polynomials[j])))
        for target, coefficient in remainder.items():
            obstruction.setdefault(target, {})[i, j] = coefficient*(1 if i == j else 2)
    return {
        'full_tangent_dimension': 56-len(image), 'G_orbit_dimension': gdim,
        'H_orbit_dimension': hdim, 'G_stabilizer_Lie_basis': stabilizer,
        'normal_basis': normals,
        'normal_quadratic_obstructions': L.reduced_rows(list(obstruction.values())),
        'full_image_Euler_indices': image.selected,
    }


def weighted_positive_extension(basis, span, fields, point, cocharacter):
    """Exact positive slice for a displayed diagonal stabilizer.

Nonpositive normal coordinates are fixed to zero.  The returned graph
therefore gives actual Poisson points whenever its residual equations
vanish, whether or not it is the entire normal model.
    """
    scalar, hco, zco = cocharacter
    weights = []
    for i, b in enumerate(basis):
        h = coordinates(span, P.lie_derivative(fields[6], b))
        z = coordinates(span, P.lie_derivative(fields[7], b))
        assert set(h) <= {i} and set(z) <= {i}
        weights.append(scalar+hco*h.get(i, 0)+zco*z.get(i, 0))
    assert all(weights[i] == 0 for i in point)
    q = F.linear_combination(basis, point)
    image = L.Span()
    for i, b in enumerate(basis):
        image.add(P.sparse_column(P.linearized(q, b)), i)
    orbit = L.Span()
    for i, field in enumerate(fields):
        orbit.add(coordinates(span, P.lie_derivative(field, q)), i)
    orbit.add(point, 8)
    normals, normal_weights = [], []
    all_normal_weights = []
    for row in image.relations:
        if not orbit.add(row, 9+len(all_normal_weights))[0]:
            continue
        ws = {weights[i] for i in row}
        assert len(ws) == 1
        weight = ws.pop()
        all_normal_weights.append(weight)
        if weight > 0:
            normals.append(row)
            normal_weights.append(weight)
    positive = [i for i in image.selected if weights[i] > 0]
    rows = [{i: Q(1)} for i in positive]+normals
    ws = [weights[i] for i in positive]+normal_weights
    polynomials = [q]+[F.linear_combination(basis, row) for row in rows]
    equations = A.expanded_parameter_equations(polynomials)
    images = list(range(len(positive)))
    pivots, residual = {}, []
    for equation in equations:
        row = {m: Q(a) for m, a in equation.items()}
        while True:
            i = next((i for i in images if row.get((i,), 0)), None)
            if i is None:
                if row:
                    residual.append(row)
                break
            a = row[i,]
            if i not in pivots:
                pivots[i] = {m: b/a for m, b in row.items()}
                break
            L.accumulate(row, pivots[i], -a)
    assert len(pivots) == len(images)
    for i in reversed(images):
        for j in images:
            if i != j and pivots[j].get((i,), 0):
                L.accumulate(pivots[j], pivots[i], -pivots[j][i,])
    for row in list(pivots.values())+residual:
        assert len({sum(ws[i] for i in m) for m in row}) == 1
    substitution = {i: {(j,): Q(1)}
                    for j, i in enumerate(range(len(images), len(rows)))}
    cache = {}
    for i in sorted(images, key=lambda i: (ws[i], i)):
        row = dict(pivots[i])
        del row[i,]
        assert all(ws[j] < ws[i] for m in row for j in m)
        substitution[i] = {
            m: -a for m, a in W.evaluate_quadratic(row, substitution, cache).items()}
    assert all(not W.evaluate_quadratic(row, substitution, cache)
               for row in pivots.values())
    remaining = L.reduced_rows([
        W.evaluate_quadratic(row, substitution, cache) for row in residual])
    graph = {i: {(): Q(a)} for i, a in point.items()}
    for j, row in enumerate(rows):
        for i, a in row.items():
            L.accumulate(graph.setdefault(i, {}), substitution[j], a)
    variables = S.symbols('x0:'+str(len(normals)))
    expression = lambda row: S.expand(sum(
        S.Rational(str(a))*S.prod(variables[i] for i in m)
        for m, a in row.items()))
    return {
        'variables': variables, 'expressions': [expression(row) for row in remaining],
        'graph': {i: expression(row) for i, row in graph.items() if row},
        'normal_weights': normal_weights, 'all_normal_weights': all_normal_weights,
        'cocharacter': cocharacter, 'normals': normals,
    }


NEW_DOUBLE_POINT = {
    17: Q(8), 19: Q(1), 20: Q(2), 32: Q(4), 34: Q(5), 35: Q(-8),
    43: Q(9), 44: Q(4), 45: Q(-8), 48: Q(2), 50: Q(-2), 51: Q(5), 55: Q(1),
}


def new_double_component(basis, fields):
    result = full_obstructions(basis, fields, NEW_DOUBLE_POINT)
    assert (result['full_tangent_dimension'], result['G_orbit_dimension'],
            result['H_orbit_dimension']) == (9, 6, 7)
    assert len(result['normal_basis']) == 2
    assert result['normal_quadratic_obstructions'] == [
        {(0, 0): Q(1)}, {(0, 1): Q(1)}, {(1, 1): Q(1)}]
    q = F.linear_combination(basis, NEW_DOUBLE_POINT)
    assert R.pfaffian(q)
    assert A.divergence(q) == A.constant_vector([0, 27, 0, 0])
    assert result['G_stabilizer_Lie_basis'] == [
        {1: Q(1)}, {3: Q(1), 2: Q(-1, 2), 0: Q(-1, 8)}]
    result.update({
        'point': NEW_DOUBLE_POINT, 'name': 'A7_mod2',
        'full_component_dimension': 7, 'generic_Poisson_rank': 4,
        'completed_local_ring': 'C[[t1,...,t7,x,y]]/(x^2,x*y,y^2)',
        'transverse_Hilbert_function': [1, 2], 'generic_multiplicity': 3,
        'unique_component_through_point': True,
        'dense_H_orbit': True,
    })
    return result


NEW_VERTICAL_POINT = {
    19: Q(-2, 15), 35: Q(-8, 15), 42: Q(1),
    43: Q(1, 3), 48: Q(-4, 15),
}


def artin_hilbert(groebner, variables):
    """Compute the actual maximal-ideal filtration, not degree counts."""
    leading = [g.monoms(order=groebner.order)[0] for g in groebner.polys]
    bounds = []
    for i in range(len(variables)):
        bounds.append(min(m[i] for m in leading
                          if m[i] and all(not a for j, a in enumerate(m) if j != i)))
    standard = [m for m in product(*(range(b) for b in bounds))
                if not any(all(a >= b for a, b in zip(m, n)) for n in leading)]
    expression = lambda row: sum(S.Rational(str(a))*S.prod(v**e for v, e in zip(variables, m))
                                 for m, a in row.items())
    maximal = [{m: Q(1)} for m in standard]
    dimensions = [len(maximal)]
    while maximal:
        span = L.Span()
        for row in maximal:
            for variable in variables:
                reduced = groebner.reduce(S.expand(variable*expression(row)))[1]
                if reduced:
                    span.add({m: Q(str(a)) for m, a in S.Poly(reduced, *variables).terms()}, len(span))
        maximal = [row[0] for row in span.pivots.values()]
        dimensions.append(len(maximal))
        assert len(dimensions) < 20, 'not an Artin local ring at the origin'
    return standard, [a-b for a, b in zip(dimensions, dimensions[1:])]


def new_vertical_component(basis, span, fields):
    result = full_obstructions(basis, fields, NEW_VERTICAL_POINT)
    assert (result['full_tangent_dimension'], result['G_orbit_dimension'],
            result['H_orbit_dimension']) == (11, 7, 7)
    model = weighted_positive_extension(basis, span, fields, NEW_VERTICAL_POINT, (6, 1, 1))
    assert model['normal_weights'] == model['all_normal_weights'] == [6, 6, 4, 4]
    a, b, c, d = model['variables']
    generators = [
        a*a-Q(2, 5)*a*b-Q(16, 5)*b*b,
        a*c+Q(40, 133)*b*c+Q(4077, 2660)*b*d,
        a*d-Q(8, 25)*b*d, d*d,
        c**3-Q(6265, 82944)*a*b-Q(2765, 10368)*b*b,
        b*c*c, c*c*d,
    ]
    generators = list(map(S.expand, generators))
    original = S.groebner(model['expressions'], a, b, c, d, order='grevlex', domain=S.QQ)
    compact = S.groebner(generators, a, b, c, d, order='grevlex', domain=S.QQ)
    assert all(not original.reduce(g)[1] for g in generators)
    assert all(not compact.reduce(g)[1] for g in model['expressions'])
    standard, hilbert = artin_hilbert(compact, (a, b, c, d))
    assert len(standard) == 11 and hilbert == [1, 4, 5, 1]
    q = F.linear_combination(basis, NEW_VERTICAL_POINT)
    assert R.pfaffian(q) and result['G_stabilizer_Lie_basis'] == [{1: Q(1)}]
    result.update({
        'point': NEW_VERTICAL_POINT, 'name': 'A7_vert',
        'full_component_dimension': 7, 'generic_Poisson_rank': 4,
        'normal_model': model, 'normal_ideal_generators': generators,
        'normal_ideal_Groebner_basis': list(compact),
        'transverse_standard_monomials': standard,
        'transverse_Hilbert_function': hilbert, 'generic_multiplicity': 11,
        'unique_component_through_point': True, 'dense_G_orbit': True,
    })
    return result


def torus_degenerations(basis, fields, actions, original):
    """Eight entire affine strata, via polynomial limits of torus planes."""
    q = S.Rational
    data = [
        ('S1', 0,
         {5:q(1,6),7:1,8:-q(1,3),9:1,14:q(1,6),15:-q(4,3),16:q(8,3),18:q(5,3),
          22:q(1,2),24:q(1,6),29:q(1,6),30:-q(1,6),31:q(5,6),33:q(1,2),36:-q(5,3),
          37:q(1,3),38:-q(4,3),46:-1,47:q(8,3),49:1},
         {7:1,9:1,15:-1,16:3,18:1,22:q(1,2),24:q(1,2),30:-q(1,2),31:q(3,2),
          33:q(1,2),36:-1,38:-1,46:-1,47:3,49:1},
         [2,-q(4,3),q(4,3),-2], [(4,(-1+S.sqrt(-3))/2),(5,-1/S.sqrt(-3))]),
        ('S3', 0,
         {5:q(1,9),7:-1,8:q(1,9),16:q(25,9),18:-q(13,9),24:-q(2,9),29:-q(1,9),
          30:-q(2,9),36:-q(13,9),37:q(1,9),47:-q(25,9),49:1},
         {7:-1,8:q(1,3),16:3,18:-1,36:-1,37:q(1,3),47:-3,49:1},
         [-q(11,32),q(1,32),q(1,32),-q(11,32)], [(4,1),(5,-q(1,2))]),
        ('S6', 1, {14:4,15:1,31:2,38:1}, {15:1,31:2,38:1},
         [-q(1,9),0,0,q(1,9)], []),
        ('H1', 2, {14:-q(1,2),15:1,31:-1,38:1}, {31:1},
         [0,-q(1,3),0,-q(2,3)], []),
        ('H3', 4,
         {5:-q(1,2),7:q(3,4),8:1,9:-q(3,4),14:1,15:-2,16:1,22:-q(3,2),
          24:q(5,2),31:-4,36:-1,38:1},
         {7:q(1,4),9:-q(1,4),22:-q(1,2),24:q(1,2),36:-1,38:1},
         [0,-q(1,3),-q(1,6),-q(1,12)], [(5,q(1,2))]),
        ('H4', 4, {14:q(1,4),15:-q(1,2),31:-1,38:1}, {38:1},
         [0,-q(1,3),0,q(4,3)], []),
        ('H7', 1,
         {5:1,8:-q(1,2),16:-q(1,2),18:-2,24:-q(1,2),29:-2,30:-1,36:-1,37:-1,47:1},
         {5:9,29:-18}, [-q(1,3),0,0,0], [(4,S.sqrt(2)),(5,-S.sqrt(2)/4)]),
        ('H9', 4,
         {14:-q(4,3),15:q(8,3),18:q(8,3),29:q(2,3),30:q(4,3),31:q(16,3),
          37:q(10,3),38:q(20,3),46:3,47:q(14,3),49:1},
         {49:q(4,45),37:q(8,45),38:q(16,45),46:q(4,15),47:q(8,15)},
         [-q(3,8),-q(3,2),0,0], [(4,q(1,2))]),
    ]
    result = []
    t = S.symbols('t')
    for name, plane, eta, rho, v, word in data:
        eta, rho = symbolic_row(eta), symbolic_row(rho)
        derivative = lambda row: add_rows(*(scale_row(act(row, actions[i]), v[i]) for i in range(4)))
        linear = derivative(eta)
        assert not derivative(linear)
        constant = scale_row(derivative(derivative(rho)), q(1,2))
        point = add_rows(linear, constant)
        curve = add_rows(point, scale_row(add_rows(eta, derivative(rho)), t), scale_row(rho, t*t))
        pure = add_rows(eta, scale_row(rho, t))
        assert not E.Z.G7.equations_in_coordinates(original, pure)
        assert not E.Z.G7.equations_in_coordinates(original, curve)
        translated = scale_row(pure, t)
        for i in range(4):
            translated = E.exponential(translated, actions[i], v[i]/t)
        E.equal_rows(translated, curve)
        moved = pure
        for index, parameter in word:
            moved = E.exponential(moved, actions[index], parameter)
        alpha, beta = torus_plane(moved, plane)
        dimensions = orbit_dimensions(basis, fields, point)
        assert dimensions[1] == 7 and degree(F.linear_combination(basis, rational_row(point))) == 1
        if name.startswith('S'):
            expected = symbolic_row(A.ORIGIN)
            for value, direction in zip(C.SIMPLE[int(name[1:])-1], A.SIMPLE_DIRECTIONS):
                expected = add_rows(expected, scale_row(direction, value))
            E.equal_rows(linear, expected)
        assert R.pfaffian(F.linear_combination(basis, rational_row(point)))
        result.append({'stratum':name, 'target':'Z'+str(min(plane,3)),
                       'point':E.encode(point), 'eta':E.encode(eta), 'rho':E.encode(rho),
                       'translation_vector':list(map(str,v)), 'curve':E.encode(curve),
                       'normalizing_word':[[i,str(a)] for i,a in word],
                       'torus_plane':plane, 'torus_K_ray_coefficients':[str(alpha),str(beta)],
                       'G_H_orbit_dimensions':dimensions, 'whole_stratum_inclusion':True})
    return result


def additional_quadratic_memberships(basis, span, fields, actions, original):
    q = S.Rational
    s, t = S.symbols('s t')
    K = dict(zip(F.TORUS_INDICES, F.CARTAN_DIRECTION))
    r0 = dict(zip(F.TORUS_INDICES, F.TORUS_RAYS[0]))
    r2 = dict(zip(F.TORUS_INDICES, F.TORUS_RAYS[2]))
    # H2: retain its entire leading parameter, then the dense constant fiber.
    linear = {43:q(1,3),19:q(1,6),35:t,48:q(1,3)}
    eta = {14:-q(1,2),15:1,31:3*t,38:1}
    E.equal_rows(scale_row(act(eta,actions[1]),-q(1,3)),linear)
    assert not act(linear,actions[1])
    curve = add_rows(linear,scale_row(eta,s))
    E.equal_rows(E.exponential(scale_row(eta,s),actions[1],-1/(3*s)),curve)
    assert not E.Z.G7.equations_in_coordinates(original,curve)
    E.equal_rows(eta,scale_row(add_rows(K,scale_row(r2,4-6*t)),-q(1,2)))
    at1 = {i:a.subs(t,1) if isinstance(a,S.Basic) else a for i,a in linear.items()}
    poly = F.linear_combination(basis,rational_row(at1))
    assert L.rank([P.sparse_column(P.lie_derivative(f,poly)) for f in fields[:4]]) == 3
    constant_rank = L.rank([P.sparse_column(P.linearized(poly,basis[i])) for i in A.CONSTANT])
    assert constant_rank == 3
    result = [{'stratum':'H2','target':'Z2','curve':E.encode(curve),
               'whole_leading_parameter_retained':True,'generic_constant_fiber_is_translation_orbit':True}]
    # S7: a nonzero resonant constant survives a diverging translation.
    eta = scale_row(add_rows(K,scale_row(r0,q(3,2))),-q(1,2))
    derivative = lambda row:add_rows(scale_row(act(row,actions[0]),-q(1,9)),
                                     scale_row(act(row,actions[3]),q(1,9)))
    linear = derivative(eta)
    expected = symbolic_row(A.ORIGIN)
    for value,direction in zip(C.SIMPLE[6],A.SIMPLE_DIRECTIONS):
        expected=add_rows(expected,scale_row(direction,value))
    E.equal_rows(linear,expected)
    C0={54:S.Integer(1),44:q(1,6)}
    E.equal_rows(scale_row(derivative(linear),q(1,2)),scale_row(C0,-q(1,18)))
    curve=add_rows(linear,scale_row(eta,s))
    moved=E.exponential(E.exponential(scale_row(eta,s),actions[0],-1/(9*s)),actions[3],1/(9*s))
    E.equal_rows(curve,add_rows(moved,scale_row(C0,1/(18*s))))
    assert not E.Z.G7.equations_in_coordinates(original,curve)
    assert orbit_dimensions(basis,fields,linear)==[7,7]
    result.append({'stratum':'S7','target':'C2_8_0','point':E.encode(linear),
                   'curve':E.encode(curve),'nonzero_resonant_constant':'C0/(18*s)'})
    # V3: the generic highest term is nonresonant on torus plane 1.
    alpha=(9*t*t-t)/2
    curve={14:alpha,15:t,31:2*t,38:t,19:q(1,6)+3*t/2,
           35:q(2,3),43:q(1,3),48:q(1,3)-3*t,53:S.Integer(1)}
    assert not E.Z.G7.equations_in_coordinates(original,curve)
    point={i:a.subs(t,0) if isinstance(a,S.Basic) else a for i,a in curve.items()}
    point={i:a for i,a in point.items() if a}
    assert orbit_dimensions(basis,fields,point)==[6,7]
    leading={i:a for i,a in curve.items() if degree(basis[i])==2}
    aa,bb=torus_plane(leading,1)
    assert S.simplify(bb/aa-18*t/(9*t-1))==0
    result.append({'stratum':'V3','target':'Z1','point':E.encode(point),'curve':E.encode(curve),
                   'generic_torus_ratio':str(S.cancel(bb/aa)),'nonresonant_generic_fiber':True})
    return result


def vertical_resonant_memberships(basis, span, fields, actions, original):
    q=S.Rational
    t=S.symbols('t')
    records=[
        ('V1',{19:Q(1,6),35:Q(-5,6),42:Q(1),43:Q(1,3),48:Q(1,3)},
         (6,1,1),[0,-8,1],[(4,S.I/4),(5,2*S.I)],1,q(9,5),'C2_oo'),
        ('V4',{19:Q(2,3),35:Q(8,3),43:Q(1,3),48:Q(4,3),54:Q(1)},
         (10,5,1),[-q(3,4),1,q(15,256),-q(3,256)],[(5,q(1,16))],0,q(3,2),'C2_8_0'),
    ]
    result=[]
    for name,point,cocharacter,values,word,plane,ratio,target in records:
        model=weighted_positive_extension(basis,span,fields,point,cocharacter)
        divisor=S.igcd(*map(int,model['normal_weights']))
        sub={x:v*t**int(w/divisor) for x,v,w in zip(model['variables'],values,model['normal_weights'])}
        assert all(not S.expand(e.subs(sub,simultaneous=True)) for e in model['expressions'])
        curve={i:S.expand(a.subs(sub,simultaneous=True)) for i,a in model['graph'].items()}
        assert not E.Z.G7.equations_in_coordinates(original,curve)
        E.equal_rows({i:a.subs(t,0) for i,a in curve.items()},point)
        endpoint={i:a.subs(t,1) for i,a in curve.items() if a.subs(t,1)}
        assert orbit_dimensions(basis,fields,endpoint,tangent=True)==[8,7,8]
        assert orbit_dimensions(basis,fields,point)[1]==7
        top={i:a for i,a in endpoint.items() if degree(basis[i])==2}
        assert max(degree(basis[i]) for i in endpoint)==2
        for index,parameter in word:top=E.exponential(top,actions[index],parameter)
        alpha,beta=torus_plane(top,plane)
        assert S.simplify(beta/alpha-ratio)==0
        full_moved=endpoint
        for index,parameter in word:full_moved=E.exponential(full_moved,actions[index],parameter)
        translations=([q(1,64),S.I/96,q(1,48),S.I/8] if name=='V1'
                      else [0,-q(4,3),-q(1,6),q(1,48)])
        for i,value in enumerate(translations):
            full_moved=E.exponential(full_moved,actions[i],-value)
        constant=({54:q(1,16),44:q(1,48)} if name=='V1' else {54:1,44:q(1,6)})
        E.equal_rows(full_moved,add_rows(top,constant))
        scalar,hco,zco=cocharacter
        weighted={}
        for i,value in endpoint.items():
            weight=scalar+hco*actions[6][i].get(i,0)+zco*actions[7][i].get(i,0)
            exponent=S.Rational(weight,divisor)
            assert exponent.is_Integer and exponent>=0
            weighted[i]=value*t**int(exponent)
        E.equal_rows(weighted,curve)
        result.append({'stratum':name,'target':target,'point':E.encode(point),
                       'curve':E.encode(curve),'positive_slice_cocharacter':list(cocharacter),
                       'all_normal_weights':list(map(str,model['all_normal_weights'])),
                       'chosen_positive_normal_weights':list(map(str,model['normal_weights'])),
                       'normal_endpoint':list(map(str,values)),'endpoint':E.encode(endpoint),
                       'endpoint_T_G_H':[8,7,8],'normalizing_word':[[i,str(a)] for i,a in word],
                       'translation_to_remove_after_Levi':list(map(str,translations)),
                       'normalized_quadratic_and_constant':E.encode(full_moved),
                       'normalized_highest_ratio':str(ratio),'whole_stratum_inclusion':True})
    return result


def H6_cubic_membership(basis, fields, actions, original):
    q=S.Rational
    t=S.symbols('t')
    point={19:q(1,24),35:q(1,6),43:q(1,3),48:q(1,12),50:S.Integer(1)}
    eta={14:-q(1,48),15:q(1,24),31:q(1,12),33:-2,38:q(1,6),46:1}
    cubic={12:-q(1,4),28:-1}
    curve=add_rows(point,scale_row(eta,t),scale_row(cubic,t*t))
    assert not E.Z.G7.equations_in_coordinates(original,curve)
    assert orbit_dimensions(basis,fields,point)==[7,7]
    endpoint={i:a.subs(t,1) for i,a in curve.items()}
    moved=endpoint
    for index,parameter in [(4,1),(5,-1),(4,1)]:
        moved=E.exponential(moved,actions[index],parameter)
    moved=scale_row(moved,-1)
    moved=E.exponential(E.exponential(moved,actions[0],-q(1,6)),actions[2],-2)
    target={2:1,6:q(1,4),14:q(1,48),31:-q(1,12),51:-q(1,288),52:-q(1,72)}
    E.equal_rows(moved,target)
    assert orbit_dimensions(basis,fields,target,tangent=True)==[8,7,8]
    return {'stratum':'H6','target':'C3_8_b','point':E.encode(point),'curve':E.encode(curve),
            'normalized_cubic_point':E.encode(target),'normalized_cubic_parameter':'-1/12',
            'whole_stratum_inclusion':True}


def unimodular_membership(basis, original):
    """The full rank-one determinantal family, including its boundary."""
    t,lam=S.symbols('t lambda')
    u,v,w,c3,c4,c5=S.symbols('u v w c3 c4 c5')
    f0={7:1,6:t,2:lam*t*t,0:lam*t**3}
    k1={4:1};k2={6:1,0:lam*t*t}
    k3={5:-1,4:-lam*t,1:lam*t*t}
    k4={3:1,2:lam,0:2*lam*t}
    wedge=lambda rows:{i:S.expand(S.det(S.Matrix([[r.get(j,0) for j in choice] for r in rows])))
                       for i,choice in enumerate(F.CHOICES)}
    directions=[wedge([f0,k4,k1]),wedge([f0,k4,scale_row(k3,-1)]),wedge([f0,k4,k2]),
                wedge([f0,k1,scale_row(k3,-1)]),wedge([f0,k1,k2]),
                wedge([f0,scale_row(k3,-1),k2])]
    family=add_rows(*(scale_row(row,a) for row,a in zip(directions,[u,v,w,c3,c4,c5])))
    assert not E.Z.G7.equations_in_coordinates(original,family)
    limit={i:S.expand(a.subs(t,0)) for i,a in family.items()}
    expected={48:u,50:v,51:w,42:lam*u,44:lam*v,45:lam*w,53:c3,54:c4,55:c5}
    E.equal_rows(limit,expected)
    # Check the actual section identities in the translated C10 space.
    a,b,c,d=S.symbols('a b c d')
    sections=[a*c-b*b,a*d-b*c,a,b*d-c*c,b,-d,c,1]
    expression=lambda row:S.expand(sum(E.rational(z)*sections[i] for i,z in row.items()))
    translated=[S.sympify(z).subs({a:a+1/(lam*t*t),c:c+1/t},simultaneous=True) for z in sections]
    identities=[expression(f0)-lam*t**3*translated[0],
                expression(k2)+lam*t*translated[2]-lam*t*t*translated[0],
                expression(k3)-lam*t*t*translated[1],
                expression(k4)-translated[3]-2*expression(k2)/t-lam*translated[2]]
    assert all(S.cancel(z)==0 for z in identities)
    return {'stratum':'U8_aff','target':'C10','family':E.encode(family),'limit':E.encode(expected),
            'section_f0':E.encode(f0),'section_k1':E.encode(k1),'section_k2':E.encode(k2),
            'section_k3':E.encode(k3),'section_k4':E.encode(k4),
            'section_translation':['1/(lambda*t^2)','0','1/t','0'],
            'whole_determinantal_family_by_closure':True,'all_parameter_Jacobi_identity':True}


def verify_affine_labels(basis, torus_records, other_records):
    """Check the affine-stratum labels against the independent global atlas."""
    model=next(d for d in A.modular_models(basis) if d['modular_type']=='double')
    q=S.Rational
    parameters={
        'H1':[1,0,-q(1,3),q(1,3),0,0],
        'H3':[-q(1,2),1,-q(4,3),-q(2,3),0,0],
        'H4':[1,0,-q(1,3),-q(1,6),0,0],
        'H6':[0,0,q(1,6),q(1,12),1,0],
        'H7':[0,0,q(1,6),q(1,3),1,0],
        'H9':[0,0,q(4,15),q(2,15),q(1,10),q(1,10)],
        'V1':[0,0,-q(5,6),q(1,3),0,0],
        'V3':[0,0,q(2,3),q(1,3),0,0],
        'V4':[0,0,q(8,3),q(4,3),0,0],
    }
    records={r['stratum']:r for r in torus_records+other_records}
    for name,values in parameters.items():
        actual=decode(records[name]['point'])
        actual={i:a for i,a in actual.items() if degree(basis[i])==1}
        expected,_=C.tensor(basis,model,values)
        if name=='H9':expected={i:30*a for i,a in expected.items()}
        E.equal_rows(actual,expected)
    expected,_=C.tensor(basis,model,[q(8,27),q(4,27),-q(8,27),q(2,27),-q(2,27),q(5,27)])
    E.equal_rows({i:a for i,a in NEW_DOUBLE_POINT.items() if degree(basis[i])==1},scale_row(expected,27))
    expected,_=C.tensor(basis,model,[0,0,-q(8,15),-q(4,15),0,0])
    E.equal_rows({i:a for i,a in NEW_VERTICAL_POINT.items() if degree(basis[i])==1},expected)
    return True


def component_certificate(result):
    data={k:result[k] for k in [
        'name','full_tangent_dimension','G_orbit_dimension','H_orbit_dimension',
        'full_component_dimension','generic_Poisson_rank','generic_multiplicity',
        'transverse_Hilbert_function','unique_component_through_point']}
    for k in ['point']:
        data[k]=encode(result[k])
    for k in ['normal_basis','G_stabilizer_Lie_basis','normal_quadratic_obstructions']:
        data[k]=[encode(r) for r in result[k]]
    data['full_image_Euler_indices']=result['full_image_Euler_indices']
    if 'completed_local_ring' in result:
        data['completed_local_ring']=result['completed_local_ring']
    if 'normal_model' in result:
        model=result['normal_model']
        data.update({'all_normal_weights':list(map(str,model['all_normal_weights'])),
                     'cocharacter':list(model['cocharacter']),
                     'normal_model_graph':E.encode(model['graph']),
                     'normal_ideal_generators':list(map(str,result['normal_ideal_generators'])),
                     'normal_ideal_Groebner_basis':list(map(str,result['normal_ideal_Groebner_basis'])),
                     'transverse_standard_monomials':[list(m) for m in result['transverse_standard_monomials']],
                     'full_model_not_a_finite_jet':True})
    return data


def compute():
    basis,span,fields=F.model()
    actions=E.euler_actions(basis,span,fields)
    original=L.reduced_rows(F.coefficient_equations(basis))
    assert len(original)==128
    mod2=new_double_component(basis,fields)
    vertical=new_vertical_component(basis,span,fields)
    torus=torus_degenerations(basis,fields,actions,original)
    others=additional_quadratic_memberships(basis,span,fields,actions,original)
    others+=vertical_resonant_memberships(basis,span,fields,actions,original)
    others.append(H6_cubic_membership(basis,fields,actions,original))
    unimodular=unimodular_membership(basis,original)
    assert verify_affine_labels(basis,torus,others)
    table=[['S1','Z0'],['S2','A7_dbl'],['S3','Z0'],['S4','A7_cub'],['S6','Z1'],['S7','C2_8_0'],
           ['H1','Z2'],['H2','Z2'],['H3','Z3'],['H4','Z3'],['H6','C3_8_b'],['H7','Z1'],
           ['H8','A7_mod2'],['H9','Z3'],['V1','C2_oo'],['V2','A7_vert'],['V3','Z1'],['V4','C2_8_0'],
           ['cube_horizontal','Z0'],['cube_vertical_2/3','E9'],
           ['cube_vertical_-5/6','C3_8_a intersection C3_8_b'],['cube_quadric','C3_9'],['U8_aff','C10']]
    assert len(table)==23
    return {'date':'2026-12-07','version':'v0.22','field':'Q, with displayed quadratic extensions for normalization',
            'whole_affine_rank_four_membership_table':table,
            'cube_memberships_verified_separately':'scripts/verify_fourfold_affine_cube_membership.py',
            'old_simple_components_verified_separately':'scripts/verify_fourfold_affine_components.py',
            'new_full_components':[component_certificate(mod2),component_certificate(vertical)],
            'uniform_torus_limits':torus,'other_nonzero_modular_limits':others,
            'unimodular_limit':unimodular,
            'all_56_Jacobi_directions_retained':True,
            'no_new_component_inferred_from_a_restricted_fiber':True}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: all 19 simple/double/unimodular affine strata have whole-family memberships; '
          'cube-four references complete the 23-stratum table; two new full sevenfold components '
          'have exact transverse lengths 3 and 11.')
