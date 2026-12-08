#!/usr/bin/env python3
"""The entire five-branch completion at Pi_F(0,-3/2).

Five actual surfaces and an actual square-zero ribbon are placed in one
linear slice transverse to all 13 orbit directions. All 108 image variables
are removed by the formal implicit-function theorem. The resulting ideal is
contained in four plane ideals and one explicit primary ribbon ideal. Their
intersection has five generators with independent quadratic initial forms;
the full quadratic obstruction has dimension five, so Nakayama proves equality.
No stabilization of finite jets is used to determine the entire formal ideal.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
from sympy.polys.matrices import DomainMatrix
import verify_fivefold_f_zero_resonance as Z
import verify_fivefold_f_plus_local as FP
import verify_fivefold_f_positive_resonance as FT
import verify_fivefold_lprime_stabilizers as LP

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_f_positive_zero.json'
G,P,V,L,F=Z.G,Z.P,Z.V,Z.L,Z.Q

# The coefficient of E_i in the positive-degree part of Q(t,d,e).
# The degree-one part is the degree-one part of FP.curve(t).
EXTENSION_COEFFICIENTS={
    0: '-d*e*(26*d*t - 26*d - 15*e)/(36*(t - 1))',
    1: 'e*(4*d*t - 4*d - 3*e)/(6*(t - 1)**2)',
    2: 'e*(4*d*t - 4*d - 3*e)/(6*(t - 1))',
    3: 'e*(4*d*t - 4*d - 3*e)/(3*(t - 1))',
    5: '-(d*t - d - 3*e)/6',
    6: 'd*e*(26*d*t - 26*d - 15*e)/(36*(t - 1)**2)',
    11: '(26*d**2*t**2 - 52*d**2*t + 26*d**2 - 39*d*e*t + 39*d*e + 18*e**2)/(36*(t - 1)**2)',
    12: '-(34*d**2*t**2 - 68*d**2*t + 34*d**2 - 51*d*e*t + 51*d*e + 18*e**2)/(18*(t - 1)**2)',
    14: '-d/3',
    16: '-(26*d**2*t**2 - 52*d**2*t + 26*d**2 + 33*d*e*t - 33*d*e - 36*e**2)/(36*(t - 1))',
    17: '(d*t - d + 3*e)/(6*(t - 1))',
    20: '-(d*t - d - 3*e)/3',
    21: '-d*(22*d*t - 22*d - 9*e)/(72*(t - 1))',
    22: '(2*d**2*t**2 - 4*d**2*t + 2*d**2 - 39*d*e*t + 39*d*e + 36*e**2)/(36*(t - 1)**2)',
    24: '-(26*d**2*t**2 - 52*d**2*t + 26*d**2 + 9*d*e*t - 9*d*e - 36*e**2)/(36*(t - 1))',
    25: '(4*d*t - 4*d - 3*e)/(6*(t - 1))',
    26: '(d*t**2 - 7*d*t + 6*d - 3*e*t + 12*e)/(12*(t - 1)**2)',
    27: 'd/2',
    28: 'd/2',
    30: '(4*d*t - 4*d - 9*e)/(6*(t - 1))',
    31: '(2*d*t - 2*d - e)/2',
    33: '2*d*(t - 1)/3',
    36: 'd*(2*d*t - 2*d - e)/(6*(t - 1)**2)',
    38: '-d*(2*d*t - 2*d - e)/(3*(t - 1))',
    39: 'd/(6*(t - 1))',
    40: '-d*(22*d*t - 22*d - 9*e)/(18*(t - 1))',
    42: '-(5*d*t - 5*d - 3*e)/(6*(t - 1))',
    44: 'd/3',
    46: '(2*d*t - 2*d - e)/(2*(t - 1)**2)',
    47: '-(4*d*t - 4*d - 3*e)/(6*(t - 1))',
    49: '(4*d*t - 4*d - 3*e)/(3*(t - 1))',
    57: '(2*d*t - 2*d - 3*e)*(13*d*t - 13*d - 12*e)/(36*(t - 1))',
    60: '(4*d*t - 4*d - 3*e)/3',
    61: '-(5*d*t - 5*d - 9*e)/(6*(t - 1))',
    63: 'd*(t - 1)',
    65: '2*d*t - 2*d - 3*e',
    71: '-d*(2*d*t - 2*d - 3*e)/(9*(t - 1))',
    74: '-2*d/3',
    81: '2*(d*t - d - e)/(t - 1)',
    91: '(d*t - d - 3*e)/(6*(t - 1))',
    92: 'd',
    96: 'e',
}

# The monomials refer to the stated parameter order after multiplying
# family-q by its least common polynomial denominator over Q.
SLICE_IMAGE_SEEDS=[
    ('plus',(2,0)),('plus',(2,1)),
    ('torus',(1,2)),('torus',(1,1)),('torus',(1,3)),('torus',(0,2)),('torus',(1,4)),
    ('A',(1,2)),('A',(1,1)),('A',(2,1)),
    ('D',(1,2)),('D',(1,1)),('D',(2,1)),('D',(2,0)),('D',(2,2)),('D',(3,1)),('D',(3,0)),
]


def extension(t,d,e,degrees):
    result={i:S.cancel(c) for i,c in FP.curve(t).items() if degrees[i]==1}
    result.update({i:S.factor(S.sympify(value,locals={'t':t,'d':d,'e':e}))
                   for i,value in EXTENSION_COEFFICIENTS.items()})
    return {i:c for i,c in result.items() if c!=0}


def surfaces(u,t,z,d,e,degrees):
    plus={i:S.cancel(u**(1-degrees[i])*c) for i,c in FP.curve(t).items()}
    torus={i:S.cancel(u**(1-degrees[i])*c.subs(t,u*z)) for i,c in FT.curve(t).items()}
    extra={i:S.cancel(u**(2-degrees[i])*c) for i,c in FP.extra_kernel(t).items()}
    ext=extension(t,d,e,degrees)
    first={i:S.factor(c.subs(d,0)) for i,c in ext.items() if c.subs(d,0)!=0}
    second={i:S.factor(c.subs(d,3*e/(2*(t-1)))) for i,c in ext.items()
            if c.subs(d,3*e/(2*(t-1)))!=0}
    return plus,torus,extra,first,second


def coefficient_rows(row,base,parameters):
    difference={i:S.sympify(row.get(i,0))-S.Rational(str(base.get(i,0)))
                for i in range(126)}
    denominator=S.lcm([S.denom(S.cancel(value)) for value in difference.values()])
    columns={}
    for i,value in difference.items():
        for mon,c in S.Poly(S.cancel(denominator*value),*parameters,domain=S.QQ).terms():
            if c:columns.setdefault(mon,{})[i]=F(str(c))
    return columns,S.factor(denominator)


def polynomial_tensor(row,parameters,E):
    denominator=S.lcm([S.denom(S.cancel(value)) for value in row.values()])
    ctx=flint.fmpq_mpoly_ctx.get(tuple(map(str,parameters)))
    rational={i:ctx.from_dict({mon:F(str(c)) for mon,c in
        S.Poly(S.cancel(denominator*value),*parameters,domain=S.QQ).terms()})
        for i,value in row.items()}
    return V.combine(rational,E),S.factor(denominator)


def surface_conjugacy(name):
    """Return g,rho,scalar,target-name; g^*sample=scalar*target."""
    s=S.sqrt(2);alpha=S.Integer(2)**S.Rational(1,4)
    if name=='A':
        change=S.Matrix([
            [-s/2,-S.Rational(1,2),0,-S.Rational(1,2),-s/2],
            [-S.Rational(1,2),s/4,0,s/4,-S.Rational(1,2)],
            [-S.Rational(1,2)+s/4,S.Rational(1,8)+s/8,1,
             S.Rational(1,4)+s/4,-S.Rational(1,4)+s/8],
            [1,0,0,-s/2,0],[0,1,0,0,s]])
        rho=S.Integer(1)/(8*alpha)
        b=-25*alpha*(s+1)
        g=(change*S.diag(1,b,rho,1,1/b)).applyfunc(S.simplify)
        return g,rho,-s/4,'Lprime'
    if name=='D':
        g=S.Matrix([
            [s*S.I/8,S.Rational(1,8),0,-S.Rational(2,3),-2*s*S.I/3],
            [-S.Rational(1,8),-s*S.I/16,0,-s*S.I/3,-S.Rational(2,3)],
            [S.Rational(1,8)+s*S.I/16,-S.Rational(1,16)-s*S.I/16,
             -alpha*S.I/8,S.Rational(1,3)-s*S.I/3,S.Rational(2,3)-s*S.I/3],
            [S.Rational(1,2),-s*S.I/8,0,-2*s*S.I/3,S.Rational(8,3)],
            [-s*S.I/2,S.Rational(1,4),0,-S.Rational(4,3),8*s*S.I/3]])
        return g,-alpha*S.I/8,-3*S.I,'L'
    raise ValueError(name)


def target_row(name,root=ROOT):
    if name=='A':
        return LP.canonical_row()
    source=root/'certificates/fivefold_one_stabilizers.json'
    rows=json.loads(source.read_text())['representatives']['flat']['canonical_Euler_coordinates']
    return {i:S.sympify(c) for i,c in rows}



def identify_surface(name,row):
    g,rho,scalar,target=surface_conjugacy(name)
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert (g.T*omega*g-omega).applyfunc(S.simplify)==S.zeros(5)
    assert S.simplify(g.det()-rho)==0
    rr={i:S.Rational(str(c)) for i,c in row.items()}
    canonical=target_row(name)
    transformed=G.A.pullback(g,rr,rho)
    assert all(S.simplify(transformed.get(i,0)-scalar*canonical.get(i,0))==0
               for i in range(126))
    return {'target_component':target,'omega_preserving_matrix':G.matrix_encode(g),
            'radical_multiplier':str(rho),'pullback_scalar':str(scalar),
            'canonical_target_Euler':G.encode(canonical),
            'all_126_Euler_coordinates_checked':True,
            'omega_preservation_and_determinant_checked':True}


def groebner(polys, variables):
    return S.groebner(polys, *variables, order='grevlex', domain=S.QQ)


def same(left, right, variables):
    return groebner(left, variables).polys == groebner(right, variables).polys


def intersection(ideals, variables):
    result = list(ideals[0])
    h = S.Symbol('intersection_parameter')
    for other in ideals[1:]:
        gb = S.groebner([h*f for f in result] + [(1-h)*f for f in other],
                        h, *variables, order='lex', domain=S.QQ)
        result = [f.as_expr() for f in gb.polys if not f.as_expr().has(h)]
    return result


def encode_matrix(matrix):
    return [[str(S.factor(f)) for f in row] for row in matrix.tolist()]


def verify_commutative_algebra():
    a,b,c,d,e = S.symbols('a b c d e')
    variables = (a,b,c,d,e)
    t = 1+c
    # Reordered generators: this is the order of the signed Pfaffian vector.
    f = S.Matrix([a*c-b*d, a*d, b*d-b*c*e, d*d+d*e, a*e])
    ideal = list(f)
    matrix = S.Matrix([
        [0,e*t,0,0,-d*t],
        [-e*t,0,d,-b,c*t],
        [0,-d,0,a,-d],
        [0,b,-a,0,-b*c],
        [d*t,-c*t,d,b*c,0],
    ])
    assert matrix + matrix.T == S.zeros(5)
    assert all(S.expand(z)==0 for z in matrix*f)
    assert all(S.expand(z)==0 for z in f.T*matrix)
    pfaffians=[]
    for i in range(5):
        j=[k for k in range(5) if k!=i]
        pf=(matrix[j[0],j[1]]*matrix[j[2],j[3]]
            -matrix[j[0],j[2]]*matrix[j[1],j[3]]
            +matrix[j[0],j[3]]*matrix[j[1],j[2]])
        pfaffians.append(S.factor((-1)**i*pf))
        assert S.expand(pfaffians[-1]-t*f[i])==0
    # All 25 fourth minors, including nonprincipal minors.  Consequently
    # I_4(matrix)=t^2*J^2, not merely equality of radicals.
    for i in range(5):
        for j in range(5):
            minor=matrix.extract([k for k in range(5) if k!=i],
                                 [k for k in range(5) if k!=j]).det()
            assert S.expand(minor-(-1)**(i+j)*t*t*f[i]*f[j])==0
    assert matrix.det()==0
    assert all(z.subs(dict.fromkeys(variables,0))==0 for z in matrix)
    assert all(z.subs(dict.fromkeys(variables,0))==0 for z in f)

    labels=['F','Tstar6','Lprime','L','Fplus']
    primes=[[c,d,e],[a,c,d],[a,b,d],[a,b,d+e],[a,d,e]]
    primary=primes[:4]+[[a-b*e,d-c*e,e*e]]
    assert same(ideal, intersection(primary,variables), variables)
    radical=intersection(primes,variables)
    assert same(radical, ideal+[b*d], variables)
    gb=groebner(ideal,variables)
    assert gb.reduce(b*d)[1]!=0 and gb.reduce(b*b*d*d)[1]==0
    inter=intersection([ideal,[b*d]],variables)
    colon=[S.cancel(z/(b*d)) for z in inter]
    assert all(S.denom(z)==1 for z in colon)
    assert same(colon,[a,d,e],variables)
    # The five radicals are distinct linear codimension-three primes.
    assert all(S.linear_eq_to_matrix(p,variables)[0].rank()==3 for p in primes)
    assert len({tuple(map(str,groebner(p,variables).polys)) for p in primes})==5

    reduced_intersections=[]
    for count in range(2,6):
        for inds in combinations(range(5),count):
            generators=sum((primes[i] for i in inds),[])
            gg=groebner(generators,variables)
            codim=S.linear_eq_to_matrix(generators,variables)[0].rank()
            dimension=5-codim
            assert dimension in (0,1)
            if count==3:
                assert (dimension==1)==(inds in [(0,1,4),(2,3,4)])
            if count>=4:assert dimension==0
            reduced_intersections.append({'branches':[labels[i] for i in inds],
                'ideal':[str(p.as_expr()) for p in gg.polys],
                'transverse_dimension':dimension,'full_dimension':13+dimension})

    # Intersections with the primary (rather than reduced) Fplus component.
    qc=primary[4]
    thick_expected=[[a,c,d,e],[a,c,d,b*e,e*e],
                    [a,b,d,c*e,e*e],[a,b,d,e]]
    thick_intersections=[]
    for i in range(4):
        generators=primary[i]+qc
        if i==3:
            # In the completed local ring, 1+c is a unit.  The sum contains
            # (1+c)e, hence e and d.  This is the only localization used here.
            gg=groebner(generators,variables)
            assert gg.reduce((1+c)*e)[1]==0
            assert same(generators+[e],thick_expected[i],variables)
        else:assert same(generators,thick_expected[i],variables)
        thick_intersections.append({'branches':[labels[i],'primary Fplus'],
            'ideal':list(map(str,thick_expected[i])),
            'unit_used':'1+c' if i==3 else None})
    assert same(primes[1]+primes[2]+qc,[a,b,c,d,e*e],variables)

    # A concrete Artin reduction, useful as an independent type-one witness.
    # b+c=a+c+e=0 gives b=-c, a=-c-e.
    reduced=[S.expand(z.subs({a:-c-e,b:-c})) for z in ideal]
    artin=S.groebner(reduced,c,d,e,order='lex',domain=S.QQ)
    expected=[c*c-e*e-e**3,c*d-e**3,c*e+e*e,d*d-e**3,d*e+e**3,e**4]
    assert artin.polys==S.groebner(expected,c,d,e,order='lex',domain=S.QQ).polys
    basis=[S.Integer(1),c,d,e,e*e,e**3]
    exponents=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(0,0,2),(0,0,3)]
    def coords(z):
        poly=S.Poly(artin.reduce(z)[1],c,d,e,domain=S.QQ)
        assert set(poly.monoms())<=set(exponents)
        return S.Matrix([poly.coeff_monomial(m) for m in exponents])
    multiplication=[S.Matrix.hstack(*[coords(z*h) for h in basis]) for z in (c,d,e)]
    socle=S.Matrix.vstack(*multiplication).nullspace()
    assert socle==[S.Matrix([0,0,0,0,0,1])]
    pairing=S.Matrix([[coords(left*right)[5] for right in basis] for left in basis])
    assert pairing.det()!=0

    return {
        'version':'v0.44','date':'2026-12-08',
        'ring':'R=C[[a,b,c,d,e]], with 1+c invertible',
        'reordered_generators':list(map(str,f)),
        'alternating_matrix':encode_matrix(matrix),
        'signed_principal_four_pfaffians':list(map(str,pfaffians)),
        'pfaffian_common_unit':'1+c',
        'complex_maps_right_to_left':['f^T','M','f'],
        'all_complex_products_zero':True,'all_25_four_minors_verified':True,
        'all_four_minors_formula':'delete row i,column j: (-1)^(i+j)*(1+c)^2*f_i*f_j',
        'fitting_ideals_right_to_left':['J','(1+c)^2*J^2','J'],
        'map_ranks_right_to_left':[1,4,1],
        'grades_of_fitting_ideals':[3,3,3],
        'required_grades':[1,2,3],
        'minimal_resolution_Betti':[1,5,5,1],
        'exactness_input':'BuchsbaumEisenbud1973, Section 1, Theorem and Corollary 1, pp.260-261',
        'all_matrix_entries_in_maximal_ideal':True,
        'transverse_dimension':2,'full_dimension_after_thirteen_smooth_factors':15,
        'Cohen_Macaulay_and_Gorenstein':True,'complete_intersection':False,
        'primary_labels':labels,'primary_ideals':[[str(z) for z in p] for p in primary],
        'radical_ideal':[str(p.as_expr()) for p in groebner(radical,variables).polys],
        'generic_primary_lengths':[1,1,1,1,2],
        'Hilbert_Samuel_multiplicity_by_associativity':6,
        'embedded_associated_primes':[],
        'nilradical_generator':'b*d','nilradical_square_zero':True,
        'nilradical_annihilator':['a','d','e'],
        'nilradical_module':'C[[b,c]] free rank one; support the reduced Fplus branch',
        'all_reduced_branch_intersections':reduced_intersections,
        'primary_Fplus_pair_intersections':thick_intersections,
        'primary_Tstar6_Lprime_Fplus_triple_intersection':['a','b','c','d','e**2'],
        'Artin_reduction_parameters':['b+c','a+c+e'],
        'Artin_reduction_Groebner_basis':[str(p.as_expr()) for p in artin.polys],
        'Artin_reduction_basis':list(map(str,basis)),
        'Artin_reduction_length':6,'Artin_reduction_socle_basis':['e**3'],
        'Artin_reduction_Frobenius_pairing':encode_matrix(pairing),
        'Artin_reduction_pairing_determinant':str(pairing.det()),
        'formal_Poisson_germ_identification_is_separate_input':True,
    }




def compute():
    E,degrees,_,lie=G.C.C.chart_model()
    coordinates=L.Span()
    for i,ee in enumerate(E):coordinates.add(P.sparse_column(ee),i)
    def ec(tensor):
        rem,rr=coordinates.solve(P.sparse_column(tensor));assert not rem;return rr
    base,q,D,orbit,H,oldnormals,jcert,hcert,_=Z.setup(-S.Rational(3,2),E,lie,ec)
    assert (len(D),hcert['rank'],len(oldnormals))==(108,13,5)
    # All fifteen polarized normal brackets, reduced modulo the full image.
    tensors=[V.combine(n,E) for n in oldnormals];quadratic={}
    for i,j in combinations_with_replacement(range(5),2):
        column=P.sparse_column(P.linearized(tensors[i],tensors[j]))
        if i==j:column={key:c/2 for key,c in column.items()}
        remainder,_=D.solve(column)
        for key,c in remainder.items():quadratic.setdefault(key,{})[(i,j)]=c
    xx=S.symbols('x0:5')
    polys=[sum(S.Rational(str(c))*xx[i]*xx[j] for (i,j),c in rr.items())
           for rr in quadratic.values()]
    expected=[xx[0]*xx[2],xx[0]*xx[3],xx[1]*xx[3],
              xx[3]**2+S.Rational(3,2)*xx[3]*xx[4],xx[0]*xx[4]]
    assert S.groebner(polys,*xx,order='grevlex',domain=S.QQ).polys==S.groebner(
        expected,*xx,order='grevlex',domain=S.QQ).polys
    qspan=L.Span()
    for j,rr in enumerate(quadratic.values()):qspan.add(rr,j)
    assert len(qspan)==5

    u,t,z,d,e,a=S.symbols('u t z d e a')
    plus,torus,extra,first,second=surfaces(u,t,z,d,e,degrees)
    families={'F':G.family('F',u,-S.Rational(3,2)+a),'plus':plus,'torus':torus,
              'A':first,'D':second}
    parameter_orders={'F':(a,u),'plus':(t,u),'torus':(u,z),'A':(e,t),'D':(e,t)}
    reports={}
    coefficient_columns={}
    for name,family in families.items():
        parameters=parameter_orders[name]
        denominator=Z.verify_jacobi(family,parameters,E)
        assert S.sympify(denominator).subs(dict.fromkeys(parameters,0))!=0
        assert Z.at(family,dict.fromkeys(parameters,0))==base
        coefficient_columns[name],coefficient_denominator=coefficient_rows(family,base,parameters)
        assert coefficient_denominator.subs(dict.fromkeys(parameters,0))!=0
        reports[name]={'parameter_order':list(map(str,parameters)),
            'all_Euler_coefficients':G.encode(family),'cleared_Jacobi_denominator':denominator,
            'coefficient_span_denominator':str(coefficient_denominator),
            'both_denominators_are_units_at_origin':True,
            'all_Jacobi_coefficients_zero':True}
    G.A.equal({i:c.subs(t,0) for i,c in plus.items()},G.family('F',u,-S.Rational(3,2)))
    G.A.equal({i:c.subs(z,0) for i,c in torus.items()},G.family('F',u,-S.Rational(3,2)))
    G.A.equal({i:c.subs(u,0) for i,c in torus.items()},
              {i:c.subs(t,0).subs(e,z) for i,c in first.items()})
    for family in (first,second):
        G.A.equal({i:c.subs(e,0) for i,c in family.items()},
                  {i:c.subs(u,0) for i,c in plus.items()})
    qpoly,qden=polynomial_tensor(plus,(u,t),E)
    epoly,eden=polynomial_tensor(extra,(u,t),E)
    assert qden.subs({u:0,t:0})!=0 and eden.subs({u:0,t:0})!=0
    assert not any(P.linearized(qpoly,epoly))
    assert Z.at(extra,{u:0,t:0})=={i:c/3 for i,c in oldnormals[4].items()}

    # A single affine slice contains every entire surface, not just its tangent.
    nc=Z.at({i:S.diff(value,t) for i,value in plus.items()},{u:0,t:0})
    normals=[oldnormals[0],oldnormals[1],nc,oldnormals[3],oldnormals[4]]
    image=[coefficient_columns[name][mon] for name,mon in SLICE_IMAGE_SEEDS]
    image_span=L.Span()
    for j,rr in enumerate(image):
        assert image_span.add(P.sparse_column(P.linearized(q,V.combine(rr,E))),j)[0]
    assert len(image_span)==17
    extra_indices=[]
    for i in D.selected:
        if image_span.add(P.sparse_column(P.linearized(q,E[i])),len(image))[0]:
            image.append({i:F(1)});extra_indices.append(i)
    assert len(image)==108
    orbit_span,ocert=G.rank_witness(orbit);orbit_ids=ocert['selected_columns']
    assert len(orbit_ids)==13
    third_difference={i:nc.get(i,F(0))+oldnormals[2].get(i,F(0))/2
                      for i in set(nc)|set(oldnormals[2])}
    rem,third_normal_orbit_relation=orbit_span.solve(third_difference)
    assert not rem
    orbit_basis=[orbit[j] for j in orbit_ids]
    full,fullcert=G.rank_witness(orbit_basis+normals+image)
    assert len(full)==126
    projections=[]
    for i in range(126):
        rem,sol=full.solve({i:F(1)});assert not rem;projections.append(sol)
    def project(rr,size=18,subtract_base=False):
        result=[S.Integer(0)]*size
        for i in range(126):
            value=S.sympify(rr.get(i,0))
            if subtract_base:value-=S.Rational(str(base.get(i,0)))
            if value==0:continue
            for j,c in projections[i].items():
                if j<size:result[j]+=value*S.Rational(str(c))
        return S.Matrix([S.factor(value) for value in result])
    common_c=-t/(t-1)
    expected_coordinates={
        'F':[a,u,0,0,0], 'plus':[0,u,common_c,0,0], 'torus':[0,u,0,0,z],
        'A':[0,0,common_c,0,e/(t-1)**2],
        'D':[0,0,common_c,-3*e*(t*t+t+1)/(2*(t-1)**2),e*(t*t+t+1)/(t-1)**2]}
    for name,family in families.items():
        pp=project(family,subtract_base=True)
        assert all(value==0 for value in pp[:13])
        assert all(S.cancel(value-ex)==0 for value,ex in zip(pp[13:],expected_coordinates[name]))
        reports[name]['orbit_coordinates_identically_zero']=True
        reports[name]['five_normal_coordinates']=list(map(str,pp[13:]))
        differentials=[Z.at({i:S.diff(value,s) for i,value in family.items()},
                            dict.fromkeys(parameter_orders[name],0)) for s in parameter_orders[name]]
        _,origin_certificate=G.rank_witness(orbit+differentials)
        assert origin_certificate['rank']==15
        reports[name]['origin_H_plus_family_rank']=origin_certificate

    # Project the ACTUAL full ribbon into the same affine slice by infinitesimal
    # group action. The selected 13 orbit directions have determinant one at 0.
    action_columns=[]
    for j in orbit_ids:
        if j==15:column=project(plus)
        else:
            column=S.zeros(18,1)
            for i,value in plus.items():column+=value*project(ec(P.lie_derivative(lie[j],E[i])))
            column=column.applyfunc(S.factor)
        action_columns.append(column)
    action=S.Matrix.hstack(*action_columns);rhs=project(extra)
    orbit_matrix=action[:13,:]
    assert orbit_matrix.subs({u:0,t:0})==S.eye(13)
    dm=DomainMatrix.from_Matrix(orbit_matrix).to_field()
    correction=dm.inv().matmul(DomainMatrix.from_Matrix(rhs[:13,:]).convert_to(dm.domain)).to_Matrix().applyfunc(S.factor)
    assert all(S.cancel(value)==0 for value in orbit_matrix*correction-rhs[:13,:])
    corrected=(rhs-action*correction).applyfunc(S.factor)
    assert all(value==0 for value in corrected[:13])
    nu=list(corrected[13:])
    expected_nu=[-u*(2*t-1)/(6*(t-1)),u*u*(7*t*t-8*t+2)/(12*(t-1)),
        u*(5*t-4)/(6*(t-1)),t*(t*t+t+1)/(4*(t-1)**2),
        -(t**3+t*t+2*t-2)/(6*(t-1)**2)]
    assert all(S.cancel(vv-ww)==0 for vv,ww in zip(nu,expected_nu))
    assert nu[4].subs({u:0,t:0})==S.Rational(1,3)
    alpha=S.factor(nu[0]/nu[4]);delta=S.factor(nu[3]/nu[4])
    a,b,c,d,e=S.symbols('a b c d e')
    AA=-(c-1)*(c+1)/(2*c**3-c*c-4*c-2)
    DD=-3*c*(3*c*c+3*c+1)/(2*(2*c**3-c*c-4*c-2))
    assert S.cancel(alpha.subs({u:b,t:c/(c+1)},simultaneous=True)-b*AA)==0
    assert S.cancel(delta.subs(t,c/(c+1))-DD)==0
    assert AA.subs(c,0)==-S.Rational(1,2) and S.diff(DD,c).subs(c,0)==S.Rational(3,4)

    # In final coordinates: a_new=a_old/A(c_old), c_new=2D(c_old)/3,
    # d_new=2d_old/3, with b,e unchanged.
    variables=(a,b,c,d,e)
    primary=[[c,d,e],[a,c,d],[a,b,d],[a,b,d+e],[a-b*e,d-c*e,e*e]]
    ideal=[a*c-b*d,a*d,a*e,b*d-b*c*e,d*d+d*e]
    current=primary[0]
    for pr in primary[1:]:current=FT.intersection(current,pr,variables)
    gb=S.groebner(ideal,*variables,order='grevlex',domain=S.QQ)
    assert gb.polys==S.groebner(current,*variables,order='grevlex',domain=S.QQ).polys
    initial=[a*c-b*d,a*d,a*e,b*d,d*d+d*e]
    coefficient_matrix=S.Matrix([[S.Poly(f,*variables).coeff_monomial(mon)
         for mon in (a*c,a*d,a*e,b*d,d*d)] for f in initial])
    assert coefficient_matrix.det()!=0
    final_linear_substitution=dict(zip(xx,[-a/2,b,-c,3*d/2,e]))
    assert S.groebner([f.subs(final_linear_substitution,simultaneous=True) for f in expected],
                      *variables,order='grevlex',domain=S.QQ).polys==S.groebner(
                      initial,*variables,order='grevlex',domain=S.QQ).polys
    sample_reports={}
    for name,family in [('A',first),('D',second)]:
        values={t:S.Rational(1,2),S.Symbol('e'):S.Integer(1)}
        sample=Z.at(family,values);qt=V.combine(sample,E)
        _,jc=G.rank_witness([P.sparse_column(P.linearized(qt,ee)) for ee in E])
        orows=[ec(P.lie_derivative(field,qt)) for field in lie]
        gg,gc=G.rank_witness(orows);_,hc=G.rank_witness(orows+[sample])
        differentials=[Z.at({i:S.diff(value,s) for i,value in family.items()},values) for s in (t,S.Symbol('e'))]
        _,tc=G.rank_witness(orows+[sample]+differentials)
        assert (jc['rank'],gc['rank'],hc['rank'],tc['rank'])==(111,14,15,15)
        sample_reports[name]={'parameters':['1/2','1'],'Euler_coordinates':G.encode(sample),
            'full_Jacobi_rank':jc,'G_rank':gc,'H_rank':hc,'H_plus_family_rank':tc,
            'full_Euler_identification':identify_surface(name,sample)}

    algebra=verify_commutative_algebra()
    dependencies=[Path(__file__),Path(Z.__file__),Path(FP.__file__),Path(FT.__file__),Path(LP.__file__),
        Path(G.__file__),Path(G.A.__file__),Path(G.C.__file__),Path(G.C.C.__file__),
        Path(P.__file__),Path(V.__file__),Path(L.__file__),
        ROOT/'certificates/fivefold_one_stabilizers.json']
    return {'date':'2026-12-08','version':'v0.44',
        'field':'Q and rational function fields; Q(i,2^(1/4)) for Lprime/L identifications',
        'source_SHA256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'base_Euler_coordinates':G.encode(base),'full_Jacobi_rank':jcert,'H_orbit_rank':hcert,
        'original_five_normals':list(map(G.encode,oldnormals)),
        'quadratic_obstruction_ideal':list(map(str,expected)),'full_quadratic_obstruction_rank':5,
        'actual_five_surfaces':reports,'all_shared_axis_identities_verified':True,
        'whole_ribbon_Euler':G.encode(extra),'whole_ribbon_Jacobi_kernel_identity_verified':True,
        'ribbon_and_base_denominators':list(map(str,[qden,eden])),
        'ribbon_denominators_units_at_origin':True,
        'common_slice_normals':list(map(G.encode,normals)),
        'common_third_normal_relation':{'old_normal_coefficient':'-1/2',
            'orbit_coefficients':G.encode(third_normal_orbit_relation)},
        'common_slice_image_seed_table':[[name,list(mon)] for name,mon in SLICE_IMAGE_SEEDS],
        'common_slice_first_seventeen_images':list(map(G.encode,image[:17])),
        'common_slice_extra_image_Euler_indices':extra_indices,
        'common_slice_orbit_Lie_indices':orbit_ids,'common_slice_full_basis_rank':fullcert,
        'ribbon_orbit_projection_matrix':G.matrix_encode(orbit_matrix),
        'ribbon_orbit_projection_matrix_at_origin':'identity 13x13',
        'ribbon_orbit_correction':list(map(str,correction)),
        'ribbon_corrected_normal_vector':list(map(str,nu)),
        'ribbon_before_final_change':['a-b*A(c)*e','d-D(c)*e','e^2'],
        'ribbon_A':str(AA),'ribbon_D':str(DD),
        'normalizing_units_at_origin':['-1/2','3/4'],
        'final_coordinate_change':['a_new=a_old/A(c_old)','b_new=b_old',
            'c_new=2*D(c_old)/3','d_new=2*d_old/3','e_new=e_old'],
        'full_entire_ideal_generators':list(map(str,ideal)),
        'primary_order':['F','Tstar6','Lprime','L','Fplus'],
        'entire_primary_decomposition':[list(map(str,pr)) for pr in primary],
        'five_generator_independent_quadratic_initial_minor':str(coefficient_matrix.det()),
        'whole_ideal_recognition':'actual five surfaces and closed ribbon imply I subset J; five independent quadratic initial forms generate J/mJ; Nakayama',
        'full_dimension':15,'embedding_dimension':18,'Hilbert_Samuel_multiplicity':6,
        'exactly_five_smooth_reduced_formal_branches':True,
        'generic_branch_lengths':[1,1,1,1,2],'embedded_associated_primes':[],
        'new_surface_witnesses':sample_reports,
        'full_commutative_algebra':algebra,
        'exact_global_components_through_point':['F','Tstar6','Fplus','Lprime','L'],
        'global_component_lower_bound_unchanged':33,
        'finite_jet_stabilization_used_for_full_ideal':False,
        'formal_proof_assistant_used':False}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: entire positive F zero-constant completion; five actual branches, full ribbon, primary decomposition and all global identifications.')
