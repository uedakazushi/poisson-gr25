"""A small full family and the exact constant image of the second E-zero component.

Current v0.46 input, 2026-12-08.  The four-parameter linear Euler family is
identified with C^{E,2}_{16} by a full group conjugacy and a regular witness.
Its constant evaluation has rank eight and satisfies the two vertical
Pfaffian equations identically.  The manuscript supplies the full-group
evaluation argument and the prime complete-intersection proof for Omega_8.
Only current scripts are read; there are no build or pickle dependencies.
"""
from itertools import combinations
import flint
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_e_zero_local as Z
import verify_fivefold_constant_core as K
import verify_fivefold_rho_leaves as R

P,V,F=G.P,G.V,G.Q


def family(h,k,m,n):
    """The full Poisson family R(h,k,m,n), in the 126 Euler coordinates."""
    h,k,m,n=map(S.sympify,(h,k,m,n))
    return {i:v for i,v in {19:h,45:h,62:k,65:m,81:n,
                            82:2*h,93:-h,95:2*h}.items() if v!=0}


def conjugating_matrix():
    return S.Matrix([[S.Rational(-3,2),S.Rational(-1,12),0,S.Rational(1,24),0],
                     [0,S.Rational(-1,12),0,S.Rational(1,18),-1],
                     [1,0,1,0,0],
                     [0,0,0,S.Rational(-2,3),0],
                     [0,1,0,0,0]])


def upper(matrix):
    return S.Matrix([matrix[i,j] for i,j in combinations(range(5),2)])


def pfaff(matrix,indices):
    i,j,k,l=indices
    return S.factor(matrix[i,j]*matrix[k,l]-matrix[i,k]*matrix[j,l]
                    +matrix[i,l]*matrix[j,k])


def constant_line(kappa):
    """P_kappa = ea^ec + ea^ed + ec^ee + kappa ed^ee."""
    matrix=S.zeros(5)
    for i,j,c in [(0,2,1),(0,3,1),(2,4,1),(3,4,S.sympify(kappa))]:
        matrix[i,j],matrix[j,i]=c,-c
    return matrix


def verify():
    E,degrees,_,lie=G.C.C.chart_model()
    h,k,m,n=parameters=S.symbols('h k m n')
    a,b,c,d,e=chart=S.symbols('a b c d e')
    row=family(*parameters)
    context=flint.fmpq_mpoly_ctx.get(tuple(map(str,parameters)))
    def polynomial(value):
        return context.from_dict({mon:F(str(coefficient)) for mon,coefficient
                                  in S.Poly(value,*parameters,domain=S.QQ).terms()})
    tensor=V.combine({i:polynomial(v) for i,v in row.items()},E)
    assert not any(P.linearized(tensor,tensor))
    assert all(degrees[i]==2 for i in row)

    matrix=R.chart_matrix(row,E,chart)
    closed=[-b*(a*h+a*k-b*n),-b*(a*m-c*n),-a*d*(3*h-k),
            -e*(4*a*h-b*n),-b*(b*m-c*h-c*k),
            a*e*h+a*e*k-3*b*d*h+b*d*k-b*e*n,-b*e*(3*h-k),
            a*e*m-3*c*d*h+c*d*k-c*e*n,e*(b*m-4*c*h),
            -e*(d*h+d*k-e*n)]
    assert all(S.expand(x-y)==0 for x,y in zip(upper(matrix),closed))
    indices=list(combinations(range(5),4))
    pfaffians=[pfaff(matrix,ii) for ii in indices]
    expected=[0,0,-4*e*h*(a*e-b*d)*(a*h+a*k-b*n),
              -4*e*h*(a*e-b*d)*(a*m-c*n),
              -4*e*h*(a*e-b*d)*(b*m-c*h-c*k)]
    assert all(S.expand(x-y)==0 for x,y in zip(pfaffians,expected))

    # Every one of the 126 Euler coordinates is checked in this equality.
    g=conjugating_matrix()
    omega=S.zeros(5)
    omega[0,3]=omega[1,4]=1
    omega[3,0]=omega[4,1]=-1
    assert g.T*omega*g==omega and g.det()==1
    witness_parameters=(S.Integer(1),S.Integer(5),S.Integer(-108),S.Rational(-1,12))
    sample=family(*witness_parameters)
    source=Z.plane(S.Integer(0),S.Integer(18))
    transformed=G.A.pullback(g,source,S.Integer(1))
    assert all(S.cancel(transformed.get(i,0)-144*sample.get(i,0))==0
               for i in range(126))
    q=V.combine({i:F(str(v)) for i,v in sample.items()},E)
    jacobian,jacobian_certificate=G.rank_witness([
        P.sparse_column(P.linearized(q,f)) for f in E])
    orbit=[P.sparse_column(P.lie_derivative(f,q)) for f in lie]
    gspan,g_certificate=G.rank_witness(orbit)
    hspan,h_certificate=G.rank_witness(orbit+[P.sparse_column(q)])
    derivatives=[P.sparse_column(V.combine({i:F(str(S.diff(v,x)))
                       for i,v in row.items() if S.diff(v,x)!=0},E)) for x in parameters]
    total,total_certificate=G.rank_witness(orbit+[P.sparse_column(q)]+derivatives)
    ranks=[126-len(jacobian),len(gspan),len(hspan),len(total)]
    assert ranks==[16,13,14,16]

    # A particularly small dominance witness needs no additional L columns.
    evaluation_parameters=(1,1,1,1)
    evaluation_point=(0,1,1,1,1)
    substitution=dict(zip(parameters,evaluation_parameters))|dict(zip(chart,evaluation_point))
    evaluation=matrix.subs(substitution)
    derivative=upper(matrix).jacobian(chart+parameters).subs(substitution)
    selected_rows=[0,1,2,3,4,5,6,9]
    selected_columns=list(range(8))
    determinant=derivative.extract(selected_rows,selected_columns).det()
    assert determinant==-32 and derivative.rank()==8 and evaluation.rank()==4

    # The complete seven-dimensional linear image L of a point stabilizer.
    def chart_polynomial(poly):
        return sum((S.Rational(str(v))*S.prod(x**j for x,j in zip(chart,mon[:5]))
                    for mon,v in poly.items()),S.Integer(0))
    jets=[S.Matrix([chart_polynomial(v) for v in lie[i][:5]]).jacobian(chart)
          .subs(dict.fromkeys(chart,0)) for i in K.LINEAR_LIE_INDICES]
    kappa=S.Symbol('kappa')
    pk=constant_line(kappa)
    assert all(pfaff(pk,ii)==0 for ii in indices[:2])
    pk0=pk.subs(kappa,0)
    line_derivative=S.Matrix.hstack(*[upper(j*pk0+pk0*j.T) for j in jets],
                                  upper(pk.diff(kappa)))
    line_rows=list(line_derivative.T.rref()[1])
    line_minor=S.factor(line_derivative[line_rows,:].det())
    assert len(line_rows)==8 and line_minor!=0

    # Symbolic equations in all ten constant coefficients, and the excluded point.
    AA,BB,CC,DD,EE,FF,GG,HH,II,JJ=S.symbols('A B C D E F G H I J')
    constants=S.zeros(5)
    values=[AA,BB,DD,EE,CC,FF,GG,HH,II,JJ]
    for (i,j),value in zip(combinations(range(5),2),values):
        constants[i,j],constants[j,i]=value,-value
    equations=[AA*HH-BB*FF+CC*DD,AA*II-BB*GG+CC*EE]
    assert [pfaff(constants,ii) for ii in indices[:2]]==equations
    q000=K.standard_constant(0,0,0)
    excluded=[pfaff(q000,ii) for ii in indices[:2]]
    assert excluded==[-1,-1]

    return {
        'version':'v0.46','date':'2026-12-08',
        'family_parameter_order':list(map(str,parameters)),
        'linear_Euler_family':G.encode(row),
        'all_parameter_full_Jacobi_identity':True,
        'all_Euler_terms_have_chart_degree_two':True,
        'chart_coordinate_order':list(map(str,chart)),
        'chart_matrix':G.matrix_encode(matrix),
        'all_five_Pfaffian_indices':[list(ii) for ii in indices],
        'all_five_entire_Pfaffians':list(map(str,pfaffians)),
        'conjugacy_from_existing_plane':{
            'plane_parameters':['0','18'],
            'matrix':G.matrix_encode(g),'radical_multiplier':'1',
            'symplectic_and_determinant_checks':True,
            'model_parameters':list(map(str,witness_parameters)),
            'identity':'g^*plane(0,18)=144 R(1,5,-108,-1/12)',
            'all_126_Euler_coordinates_verified':True},
        'regular_full_component_witness':{
            'Euler_coordinates':G.encode(sample),
            'T_G_H_H_plus_family_dimensions':ranks,
            'full_Jacobi_derivative':jacobian_certificate,
            'G_orbit':g_certificate,'H_orbit':h_certificate,
            'H_plus_family':total_certificate},
        'constant_evaluation_dominance':{
            'parameter_values':list(map(str,evaluation_parameters)),
            'chart_point':list(evaluation_point),
            'constant_matrix':G.matrix_encode(evaluation),
            'derivative_column_order':list(map(str,chart+parameters)),
            'derivative_matrix':G.matrix_encode(derivative),
            'selected_rows':selected_rows,'selected_columns':selected_columns,
            'nonzero_eight_minor':str(determinant),'rank':8,'Poisson_rank':4,
            'no_point_stabilizer_columns_needed':True},
        'dense_constant_line':{
            'matrix':G.matrix_encode(pk),'point_kappa':'0',
            'linear_Lie_indices':K.LINEAR_LIE_INDICES,
            'L_plus_parameter_derivative':G.matrix_encode(line_derivative),
            'selected_rows':line_rows,'nonzero_eight_minor':str(line_minor),
            'L_plus_parameter_rank':8,
            'normalization_on_semisimple_open':'y=z=0, xw!=0, kappa=h/(xw)'},
        'constant_intersection_equations':list(map(str,equations)),
        'constant_intersection_name':'Omega_8',
        'constant_intersection_dimension':8,
        'Q000_two_vertical_Pfaffians':list(map(str,excluded)),
        'Q000_and_entire_A10_noncontainment':True,
        'full_group_invariance_prime_ideal_and_exact_intersection_use_manuscript':True,
        'no_finite_jet_extrapolation_used':True}


if __name__=='__main__':
    import json
    print(json.dumps(verify(),ensure_ascii=False,indent=2))
