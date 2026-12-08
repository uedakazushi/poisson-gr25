#!/usr/bin/env python3
"""The full positive model at q*=E125-E103 and exact closed restrictions.

Version 0.47, 2026-12-09.  All 126 Euler directions are reconstructed.
There are 22 weight-one and 7 weight-two normal parameters, and the entire
ideal has 7,49,66,15 retained equations at weights 2,3,4,5.  Bianchi makes
all higher equations consequences; no Taylor-order cutoff is used.

The seven first quadrics are a regular sequence.  The pure weight-two
closed restriction has four reduced lines and a four-dimensional square-zero
socle.  Ordinary quadratic obstructions give the full local dimension bound 28.
These are statements about a closed restriction, not a decomposition
of the full positive or full Poisson scheme.  Four actual pencils are checked
in all Euler directions.  A separate exact cubic obstruction proves that
E34+E64 has a second-order jet but no third-order extension in the full scheme.

Only this reconstruction recipe and compact exact certificates are retained.
--export FILE can write the large reproducible polynomial presentation.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import time
import flint
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_cubic_obstructions as C

L, P, V, F = C.L, C.P, C.V, flint.fmpq
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_positive.json'
NAMES = tuple('x'+str(i) for i in range(22))+tuple('y'+str(i) for i in range(7))
PARAMETER_WEIGHTS = [1]*22+[2]*7


def digest_polynomials(polynomials):
    h = sha256()
    for polynomial in polynomials:
        h.update(str(polynomial).encode())
        h.update(b'\n')
    return h.hexdigest()


def local_basis():
    E,weights,Q,lie=C.C.chart_model()
    q=V.combine({125:F(1),103:F(-1)},E)
    D=L.Span();coordinates=L.Span()
    for i,b in enumerate(E):
        D.add(P.sparse_column(P.linearized(q,b)),i)
        coordinates.add(P.sparse_column(b),i)
    O=L.Span();orbit=[];normal=[]
    for field in lie:
        rem,row=coordinates.solve(P.sparse_column(P.lie_derivative(field,q)))
        assert not rem
        if O.add(row,len(orbit))[0]:orbit.append(row)
    for row in D.relations:
        if O.add(row,len(orbit)+len(normal))[0]:normal.append(row)
    deg=lambda row: C.C.C.degree(row,weights)
    N1=[r for r in normal if deg(r)==1]
    N2=[r for r in normal if deg(r)==2]
    assert (len(D),len(orbit),len(normal),len(N1),len(N2))==(84,9,33,22,7)
    return E,weights,[q],D,N1,N2


def reconstruct():
    start = time.monotonic()
    ctx = flint.fmpq_mpoly_ctx.get(NAMES)
    variables, zero = ctx.gens(), ctx.constant(0)
    E, weights, Q, derivative, N1, N2 = local_basis()
    q = Q[0]

    def next_differential(row):
        trivector = [{} for _ in P.triples]
        for (i, monomial), coefficient in row.items():
            trivector[i][monomial] = coefficient
        out = []
        for indices in combinations(range(5), 4):
            polynomial = {}
            for j, k in enumerate(indices):
                ti = P.triples.index(indices[:j]+indices[j+1:])
                for ell in range(5):
                    polynomial = P.add(polynomial, P.mul(
                        P.entry(q, k, ell), P.diff(trivector[ti], ell)), (-1)**j)
            out.append(polynomial)
        return P.sparse_column(out)

    assert all(not next_differential(P.sparse_column(P.linearized(q, e))) for e in E)
    coefficients = {i: zero for i in range(126)}
    for j, row in enumerate(N1+N2):
        for i, coefficient in row.items():
            coefficients[i] += coefficient*variables[j]

    equations, stages = {}, []
    for weight in range(2, 9):
        sources, target = [], L.Span()
        for i in range(126):
            if not coefficients[i]:
                continue
            for j in range(i, 126):
                if not coefficients[j] or weights[i]+weights[j] != weight:
                    continue
                column = P.sparse_column(P.linearized(E[i], E[j]))
                remainder, lift = derivative.solve(column)
                if not column:
                    continue
                target.add(remainder, len(sources))
                sources.append((i, j, remainder, lift))
        nxt = L.Span()
        next_columns = {}
        for index in target.selected:
            next_columns[index] = next_differential(sources[index][2])
            nxt.add(next_columns[index], index)
        next_rows = sorted(nxt.pivots)
        next_minor = flint.fmpq_mat([[next_columns[j].get(k,F(0))
            for j in nxt.selected] for k in next_rows]).det() if next_rows else F(1)
        assert next_minor
        cohomology = [index for index in target.selected if index not in nxt.selected]
        print("LINEAR",weight,len(target),len(nxt),len(cohomology),flush=True)
        stage = {'weight': weight, 'bracket_pairs': len(sources),
                 'residual_target_dimension': len(target),
                 'next_differential_rank': len(nxt),
                 'cohomology_dimension': len(cohomology),
                 'target_basis_pairs': [list(sources[k][:2]) for k in target.selected],
                 'next_image_basis_indices': nxt.selected,
                 'retained_coordinate_indices': cohomology,
                 'next_selected_rows': [[k[0],list(k[1])] for k in next_rows],
                 'next_nonzero_minor': str(next_minor)}
        if weight > 5:
            assert not cohomology and all(not source[3] for source in sources)
            stages.append(stage)
            continue

        residual = {k: zero for k in cohomology}
        lift_polynomials = {}
        for i, j, remainder, lift in sources:
            rem, coordinates = target.solve(remainder)
            assert not rem
            product = coefficients[i]*coefficients[j]*(F(1, 2) if i == j else F(1))
            for k, coefficient in coordinates.items():
                if k in residual:
                    residual[k] += coefficient*product
            for k, coefficient in lift.items():
                lift_polynomials[k] = lift_polynomials.get(k, zero)+coefficient*product
        lift_polynomials = {k: p for k, p in lift_polynomials.items() if p}
        if weight <= 4:
            for i, polynomial in lift_polynomials.items():
                assert weights[i] == weight
                coefficients[i] -= polynomial
        else:
            assert not lift_polynomials
        assert all(residual.values())
        equations[weight] = [residual[k] for k in cohomology]
        degrees = Counter()
        for polynomial in equations[weight]:
            for exponents in polynomial.to_dict():
                assert sum(a*b for a, b in zip(exponents, PARAMETER_WEIGHTS)) == weight
                degrees[int(sum(exponents))] += 1
        stage.update({'explicit_equation_count': len(equations[weight]),
                      'equation_monomial_count': sum(len(p) for p in equations[weight]),
                      'equation_terms_by_ordinary_degree': sorted(map(list, degrees.items())),
                      'equations_sha256': digest_polynomials(equations[weight]),
                      'image_correction_count': len(lift_polynomials),
                      'image_correction_monomials': sum(len(p) for p in lift_polynomials.values()),
                      'image_corrections_sha256': digest_polynomials(
                          [lift_polynomials[k] for k in sorted(lift_polynomials)])})
        stages.append(stage)
        print('weight %d: %d equations, %d terms (%.2fs)' %
              (weight, len(equations[weight]), stage['equation_monomial_count'],
               time.monotonic()-start), flush=True)


    all_equations = [p for w in range(2, 6) for p in equations[w]]

    certificate = {
        'version': '0.47', 'date': '2026-12-09',
        'fixed_constant_Euler': [[103,'-1'],[125,'1']],
        'positive_parameter_names': list(NAMES),
        'positive_parameter_weights': PARAMETER_WEIGHTS,
        'positive_normal_Euler_basis': {
            'weight_one': [C.encode(r) for r in N1],
            'weight_two': [C.encode(r) for r in N2]},
        'all_Euler_directions': 126, 'linearized_Jacobi_rank': len(derivative),
        'full_G_orbit_dimension': 9, 'positive_orbit_dimension': 3,
        'positive_transverse_dimension': 29,
        'stages': stages, 'full_ideal_generator_count': len(all_equations),
        'all_next_after_linearized_differential_zero': True,
        'ideal_generation_scope': 'entire fixed-constant positive scheme by weighted Bianchi induction; not a jet truncation',
    }
    assert [(s['residual_target_dimension'],s['next_differential_rank'],
             s['cohomology_dimension']) for s in stages] == [
        (12,5,7),(73,24,49),(134,68,66),(105,90,15),(39,39,0),(3,3,0),(0,0,0)]
    assert len(all_equations)==137
    model = {'E': E, 'weights': weights, 'q': q, 'derivative': derivative,
             'N1': N1, 'N2': N2, 'ctx': ctx, 'coefficients': coefficients,
             'equations': equations}
    return certificate, model


def first_quadrics(model):
    """A Gröbner basis and exhaustive vertex covers certify height seven."""
    X=S.symbols('x0:22')
    quadrics=[S.sympify(str(f)) for f in model['equations'][2]]
    gb=S.groebner(quadrics,*X,order='grevlex',domain=S.QQ)
    monomials=[S.Poly(f,*X).LM(order='grevlex').exponents for f in gb]
    supports=[{j for j,e in enumerate(m) if e} for m in monomials]
    used=sorted(set.union(*supports))
    checked=0
    for cover in combinations(used,6):
        assert not all(set(cover)&edge for edge in supports)
        checked+=1
    witness=[1,2,3,4,7,8,17]
    assert all(set(witness)&edge for edge in supports)
    assert (len(gb),len(used),checked)==(21,16,8008)
    assert L.rank([{m:F(str(c)) for m,c in S.Poly(f,*X).terms()}
                   for f in quadrics])==7
    return {'equations':list(map(str,quadrics)),
        'grevlex_Groebner_basis':list(map(str,gb)),
        'initial_exponents':[list(m) for m in monomials],
        'initial_used_variables':used,'all_size_six_covers_rejected':checked,
        'minimal_vertex_cover':witness,'height':7,'dimension':15,
        'regular_sequence_length':7,'Hilbert_series':'(1+t)^7/(1-t)^15',
        'multiplicity_at_vertex':128,
        'scope':'necessary weight-two equations in the 22 weight-one parameters only'}


def pure_weight_two(model):
    """Identify the entire closed ideal, including its embedded primary part."""
    Y=S.symbols('y0:7');s,t,u=Y[0],Y[2],Y[3]
    Z=[Y[i] for i in [1,4,5,6]]
    def restrict(f):
        return sum(S.Rational(str(c))*S.prod(y**e for y,e in zip(Y,m[22:]))
            for m,c in f.to_dict().items() if not any(m[:22]))
    for w in [2,3,5]:
        assert all(not restrict(f) for f in model['equations'][w])
    pure=[restrict(f) for f in model['equations'][4]]
    pure=[f for f in pure if f]
    f1=-s*s+8*s*t+6*s*u-12*t*t+3*u*u
    f2=(s-2*t)*(s-6*t-3*u)
    expected=[f1,f2]+[z*y for z in Z for y in Y]
    A=S.groebner(pure,*Y,order='grevlex',domain=S.QQ)
    B=S.groebner(expected,*Y,order='grevlex',domain=S.QQ)
    assert list(A)==list(B)
    rank=L.rank([{m:F(str(c)) for m,c in S.Poly(f,*Y).terms()} for f in pure])
    assert rank==24
    zeta=S.Symbol('_elimination')
    def intersection(left,right):
        gb=S.groebner([zeta*f for f in left]+[(1-zeta)*f for f in right],
                     zeta,*Y,order='lex',domain=S.QQ)
        return [f for f in gb if not f.has(zeta)]
    slopes=[(2,0),(2,-4),(6,0),(0,-2)]
    lines=[[s-a*t,u-b*t]+Z for a,b in slopes]
    radical=lines[0]
    for line in lines[1:]:radical=intersection(radical,line)
    assert S.groebner(radical,*Y,order='lex',domain=S.QQ)==S.groebner(
        [f1,f2]+Z,*Y,order='lex',domain=S.QQ)
    m2=[Y[i]*Y[j] for i in range(7) for j in range(i,7)]
    assert S.groebner(intersection(radical,m2),*Y,order='grevlex',domain=S.QQ)==A
    # The nonlinear reconstruction correction vanishes already in this ring.
    for i,f in model['coefficients'].items():
        linear=sum(S.Rational(str(row.get(i,0)))*Y[j]
                   for j,row in enumerate(model['N2']))
        assert A.reduce(S.expand(restrict(f)-linear))[1]==0
    return {'variables':list(map(str,Y)),
        'base_variables':['s=y0','t=y2','u=y3'],
        'socle_variables':list(map(str,Z)),
        'base_quadrics':[str(f1),str(f2)],
        'ideal':'(f1,f2)+m*(y1,y4,y5,y6)',
        'independent_quadrics':rank,'Groebner_basis':list(map(str,A)),
        'reduced_line_slopes_s_t_u':[[a,1,b] for a,b in slopes],
        'primary_decomposition':'intersection of the four line primes and m^2',
        'all_ideal_equalities_checked':True,
        'nonlinear_Euler_correction_vanishes_modulo_restricted_ideal':True,
        'dimension':1,'embedding_dimension':7,'multiplicity':4,'depth':0,
        'Hilbert_series':'(1+6*t-3*t^2)/(1-t)',
        'nilradical_dimension':4,'nilradical_square_zero':True,
        'nilradical_annihilator':'m',
        'associated_primes':'four minimal line primes and the maximal ideal',
        'scope':'closed restriction x0=...=x21=0; not the full-scheme primary decomposition'}


def pencil_checks(model):
    """All-parameter Jacobi and full 126-direction tangent/orbit certificates."""
    E,weights,q=model['E'],model['weights'],model['q']
    _,_,_,lie=C.C.chart_model()
    ctx=flint.fmpq_mpoly_ctx.get(('tau',));tau=ctx.gen(0)
    base={125:F(1),103:F(-1)};curves=[]
    expected=[(16,14,15,15),(16,14,15,15),(17,14,15,15),(15,14,15,15)]
    for which,(a,b) in enumerate([(2,0),(2,-4),(6,0),(0,-2)]):
        point=[F(0)]*29;point[22]=F(a);point[24]=F(1);point[25]=F(b)
        row={i:ctx.constant(c) for i,c in base.items()}
        for i,f in model['coefficients'].items():
            p=ctx.constant(0)
            for mon,c in f.to_dict().items():
                if any(mon[:22]):continue
                value=c
                for j,e in enumerate(mon):
                    if e:value*=point[j]**e
                if value:p+=value*tau**sum(mon)
            if p:row[i]=row.get(i,ctx.constant(0))+p
        row={i:p for i,p in row.items() if p}
        assert all(p.total_degree()<=1 for p in row.values())
        tensor=V.combine(row,E)
        assert not any(P.linearized(tensor,tensor))
        sample={i:p(F(1)) for i,p in row.items() if p(F(1))}
        actual=V.combine(sample,E)
        ds,dc=G.rank_witness([P.sparse_column(P.linearized(actual,e)) for e in E])
        orbit=[P.sparse_column(P.lie_derivative(f,actual)) for f in lie]
        gg,gc=G.rank_witness(orbit)
        hh,hc=G.rank_witness(orbit+[P.sparse_column(actual)])
        tangent={i:p.derivative(0)(F(1)) for i,p in row.items()
                 if p.derivative(0)(F(1))}
        ff,fc=G.rank_witness(orbit+[P.sparse_column(actual),
                                    P.sparse_column(V.combine(tangent,E))])
        ranks=(126-len(ds),len(gg),len(hh),len(ff))
        assert ranks==expected[which]
        curves.append({'slope_s_t_u':[a,1,b],
            'Euler_pencil':[[i,str(p)] for i,p in sorted(row.items())],
            'all_parameter_full_Jacobi_zero':True,
            'T_G_H_family_dimensions':list(ranks),
            'full_Jacobi_rank':dc,'G_orbit_rank':gc,
            'H_orbit_rank':hc,'H_plus_pencil_rank':fc})
    return {'pencils':curves,
        'fourth_H_orbit_closure_is_a_generically_reduced_dimension_15_component':True,
        'global_component_identification':'not asserted by this certificate'}


def cubic_obstructions(model):
    """Unit identities on six axes; a full third-order obstruction at E34+E64."""
    Y=S.symbols('y0:7')
    def specialize(f,axis):
        return sum(S.Rational(str(c))*S.prod(y**e for y,e in zip(Y,m[22:]))
            for m,c in f.to_dict().items()
            if not any(e for j,e in enumerate(m[:22]) if j!=axis))
    witnesses={4:{1:F(1,6),5:F(-2,3)},
               11:{13:F(-3,4),24:F(-3,4)},
               12:{1:F(14),5:F(4)},15:{13:F(-1),24:F(3)},
               16:{1:F(-1,4),5:F(1,2)},21:{13:F(-1),18:F(3)}}
    axes=[]
    for axis,witness in witnesses.items():
        polynomials=[specialize(f,axis) for f in model['equations'][3]]
        assert S.expand(sum(S.Rational(str(c))*polynomials[i]
                            for i,c in witness.items()))==1
        assert all(not specialize(f,axis) for f in model['equations'][2])
        axes.append({'axis':axis,'weight_three_unit_combination':C.encode(witness),
            'selected_equations':[[i,str(polynomials[i])] for i in witness]})
    E,q=model['E'],model['q'];xi={34:F(1),64:F(1)};eta={65:F(4)}
    assert model['N1'][4]==xi
    tensor_xi,tensor_eta=V.combine(xi,E),V.combine(eta,E)
    assert not any(P.linearized(q,tensor_xi))
    assert not any(P.badd(P.linearized(q,tensor_eta),
                         P.linearized(tensor_xi,tensor_xi),F(1,2)))
    D=model['derivative']
    assert len([r for r in D.relations if C.C.C.degree(r,model['weights'])==2])==7
    assert not any(P.linearized(tensor_eta,tensor_eta))
    obstruction=P.sparse_column(P.linearized(tensor_xi,tensor_eta))
    rem,_=D.solve(obstruction);assert rem
    # The unavoidable cubic class survives all seven degree-two tangent choices.
    direction_images=[D.solve(P.sparse_column(P.linearized(tensor_xi,
                        V.combine(row,E))))[0] for row in model['N2']]
    span=L.Span()
    for j,col in enumerate(direction_images):span.add(col,j)
    residual,_=span.solve(rem);assert residual
    # An additional integrable family on the x13 axis is retained as useful data.
    sub={Y[0]:-Y[3]/2,Y[1]:0,Y[2]:-Y[3]/4-S.Rational(1,2),
         Y[4]:0,Y[5]:0,Y[6]:0}
    assert all(S.expand(S.sympify(specialize(f,13)).subs(sub))==0
               for w in range(2,6) for f in model['equations'][w])
    return {'axes_with_no_weight_three_extension':axes,
        'full_jet_obstruction':{
            'first_order_Euler':C.encode(xi),'second_order_Euler':C.encode(eta),
            'Jacobi_zero_mod_t_cubed':True,
            'degree_two_tangent_dimension':7,
            'rank_of_cubic_changes_from_all_degree_two_tangents':len(span),
            'unavoidable_cubic_class_not_in_their_span':True,
            'no_third_order_extension_in_all_126_Euler_directions':True,
            'proof_scope':'degree splitting reduces arbitrary second-order corrections to the seven degree-two tangent vectors'},
        'integrable_x13_axis':{'x13':1,'other_x':0,
            'y_values':['-r/2','0','-r/4-1/2','r','0','0','0'],
            'all_137_equations_identically_zero':True}}


def ordinary_quadratic_bound(model):
    """The full positive quadratic obstruction cone has dimension fifteen."""
    yy=[]
    for f in model['equations'][4]:
        ordinary={m:c for m,c in f.to_dict().items() if sum(m)==2}
        pure={m:c for m,c in f.to_dict().items() if not any(m[:22])}
        assert ordinary==pure
        assert all(sum(m[22:])==2 for m in ordinary)
        yy.append(ordinary)
    assert L.rank(yy)==24
    xy=[]
    for f in model['equations'][3]:
        row={m:c for m,c in f.to_dict().items() if sum(m)==2}
        assert all(sum(m[:22])==sum(m[22:])==1 for m in row)
        xy.append(row)
    strata=[]
    for (a,b),expected in zip([(2,0),(2,-4),(6,0),(0,-2)],[16,16,15,17]):
        values=list(map(F,[a,0,1,b,0,0,0]))
        columns=[{} for _ in range(22)]
        for j,row in enumerate(xy):
            for mon,c in row.items():
                xi=next(i for i,e in enumerate(mon[:22]) if e)
                yi=next(i for i,e in enumerate(mon[22:]) if e)
                columns[xi][j]=columns[xi].get(j,F(0))+c*values[yi]
        columns=[{i:c for i,c in col.items() if c} for col in columns]
        span,witness=G.rank_witness(columns)
        assert len(span)==expected
        strata.append({'nonzero_y_line_s_t_u':[a,1,b],
            'xy_linear_rank':expected,'x_kernel_dimension':22-expected,
            'stratum_dimension_upper_bound':23-expected,'rank_certificate':witness})
    assert all(not any(sum(m)==2 for m in f.to_dict())
               for f in model['equations'][5])
    assert L.rank(xy)==49
    return {'yy_quadratic_parts_equal_pure_y_specialization':True,
        'yy_quadratic_vector_space_rank':24,
        'xy_quadratic_vector_space_rank':L.rank(xy),
        'total_independent_ordinary_quadratic_parts':80,
        'nonzero_y_strata':strata,
        'y_zero_stratum_dimension':15,
        'entire_positive_quadratic_obstruction_cone_dimension':15,
        'entire_positive_scheme_dimension_upper_bound':15,
        'zero_weight_parameter_count':4,'orbit_factor_dimension':9,
        'entire_Poisson_local_dimension_upper_bound':28,
        'proof':'ordinary initial ideal contains the quadratic parts; pure yy support is the four lines, and each nonzero line has the displayed xy rank; quotienting by four zero-weight parameters reduces dimension by at most four'}


def compute():
    certificate,model=reconstruct()
    certificate['first_quadrics']=first_quadrics(model)
    certificate['pure_weight_two_closed_restriction']=pure_weight_two(model)
    certificate['actual_pencils']=pencil_checks(model)
    certificate['cubic_obstructions']=cubic_obstructions(model)
    certificate['ordinary_quadratic_dimension_bound']=ordinary_quadratic_bound(model)
    return certificate,model


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--export',type=Path)
    args=parser.parse_args()
    certificate,model=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(certificate,indent=2)+'\n')
    else:
        assert certificate==json.loads(CERTIFICATE.read_text())
    if args.export:
        args.export.write_text(json.dumps({
            'parameter_names':list(NAMES),
            'Euler_reconstruction':{str(i):str(p) for i,p in model['coefficients'].items() if p},
            'equations':{str(w):list(map(str,polynomials))
                         for w,polynomials in model['equations'].items()}},indent=2)+'\n')
    print('PASS: qstar full 137-equation positive model; seven-quadric CI; pure-two primary decomposition; four full pencils; full cubic jet obstruction; full local dimension at most 28.')


if __name__=='__main__':
    main()
