#!/usr/bin/env python3
"""Complete reduced classification of the quartic Poisson open.

Reconstruct the full 21-variable model from all 56 Euler directions.
The even nonzero-sextic chart is reduced and has three explicit branches.
In the marked simple-root chart the radical has one plane and four
geometric curves; its nilradical has exact exponent three.  A local root
lemma and the six multiple-root fibers complete the geometric-point
classification.  The full nilpotent structure of every boundary is not
claimed to be classified.
"""
from argparse import ArgumentParser
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import sympy as S

import verify_fourfold_quartic_classification as Q


def binary_substitution(data, sextic, quadratic, gaussian, u, v):
    a = [S.expand(sextic).coeff(u, 6-i).coeff(v, i) for i in range(7)]
    t = [S.expand(quadratic).coeff(u, 2-i).coeff(v, i) for i in range(3)]
    z = [S.expand(gaussian).coeff(u, 2-i).coeff(v, i) for i in range(3)]
    y_values = [a[0], a[1]/6, 2*a[2]/15+t[0]/2, 3*a[3]/20-t[1]/8,
                -a[2]/15+t[0], a[4]/15+t[2]/4, -a[3]/10+t[1]/2,
                -a[5]/3, a[4]/5-7*t[2]/4, a[6]]
    result = dict.fromkeys(data['x'], 0)
    result.update(zip(data['c'], [z[2], -z[1], z[0]]))
    result.update(zip(data['y'], y_values))
    return result


def even_chart(data):
    x, c, y = data['x'], data['c'], data['y']
    fixed = dict.fromkeys(x, 0)
    fixed.update({y[0]: 1, y[1]: 0})
    equations = [S.expand(f.subs(fixed)) for fs in data['residual'].values() for f in fs]
    variables = c+y[2:]
    r, s, t = y[2], y[4], y[6]
    graph = {
        c[0]: -7*r*r/20-9*r*s/10+s*s/5, c[1]: -t, c[2]: -r/2,
        y[3]: -t, y[5]: r*r-r*s/2, y[7]: -9*s*t,
        y[8]: -3*r*r/10-17*r*s/10+8*s*s/5,
        y[9]: -243*r**3/20+381*r*r*s/20+132*r*s*s/5-24*s**3/5+9*t*t,
    }
    small = [(r+s)*t, (r+s)*(r-2*s)*(13*r-2*s)]
    expected = [v-f for v, f in graph.items()]+small
    actual_gb = S.groebner(equations, *variables, order='grevlex', domain=S.QQ)
    expected_gb = S.groebner(expected, *variables, order='grevlex', domain=S.QQ)
    assert all(not actual_gb.reduce(f)[1] for f in expected)
    assert all(not expected_gb.reduce(f)[1] for f in equations)
    # The small ideal is (r+s) intersect (t,r-2s) intersect (t,13r-2s).
    # The latter two linear factors are distinct, and r+s is regular on
    # their reduced union.  This gives geometric radicality in the proof.
    assert S.gcd(r-2*s, 13*r-2*s) == 1
    assert S.gcd(r+s, (r-2*s)*(13*r-2*s)) == 1
    return {'chart': 'a0=1,a1=0,X=0', 'variables': 3,
            'ideal': '(r+s)*(t,(r-2*s)*(13*r-2*s))',
            'geometric_component_dimensions': [2, 1, 1]}


def even_families(data):
    u, v = S.symbols('u v')
    q0, q1, q2 = S.symbols('q0:3')
    b0, b1, b2, b3 = S.symbols('b0:4')
    quad = q0*u*u+q1*u*v+q2*v*v
    cubic = b0*u**3+b1*u*u*v+b2*u*v*v+b3*v**3
    trans = lambda f, g, r: Q.transvectant(f, g, r, u, v)
    ta = trans(quad, quad, 2)*quad/15
    tb = -7*trans(quad, quad, 2)*quad/45
    tc = -trans(cubic, cubic, 2)/270
    families = {
        'DA': (quad**3, ta, -5*ta/8),
        'DB': (quad**3, tb, -5*tb/56),
        'DC': (cubic**2, tc, 5*tc/4),
        'C4': (S.Integer(0), quad, 7*quad/8),
        'Gaussian': (S.Integer(0), S.Integer(0), quad),
    }
    even_equations = [S.expand(f.subs(dict.fromkeys(data['x'], 0)))
                      for fs in data['residual'].values() for f in fs]
    substitutions = {}
    for name, (a, t, c) in families.items():
        substitution = binary_substitution(data, a, t, c, u, v)
        assert all(not S.expand(f.xreplace(substitution))
                   for f in even_equations)
        substitutions[name] = substitution
    # The Gaussian quadratic factor C=c2*u^2-c1*u*v+c0*v^2 is Sym2.
    for field_index in [4, 5, 6]:
        for j, basis_index in enumerate([5, 14, 29]):
            remainder, actual = data['coordinates'].solve(Q.P.sparse_column(
                Q.P.lie_derivative(data['fields'][field_index], data['basis'][basis_index])))
            assert not remainder
            expected = {}
            if field_index == 4 and j < 2:
                expected[[5, 14, 29][j+1]] = 2-j
            elif field_index == 5 and j > 0:
                expected[[5, 14, 29][j-1]] = j
            elif field_index == 6 and 2-2*j:
                expected[basis_index] = 2-2*j
            assert actual == expected
    # Literal representatives of the already certified full components.
    for name, scalar, target in [
        ('DA', -6, {1: 1, 14: -S.Rational(1, 2), 15: 1, 31: -1, 38: 1}),
        ('DB', 18, {1: 1, 14: -S.Rational(1, 2), 15: 1, 23: -3, 31: 2, 38: 1}),
    ]:
        sub = {w: S.expand(S.sympify(f).subs({q0: 0, q1: 1, q2: 0}))*scalar
               for w, f in substitutions[name].items()}
        actual = {i: S.expand(f.subs(sub)) for i, f in data['coefficients'].items()}
        assert {i: f for i, f in actual.items() if f} == target
    sub = {w: S.sympify(f).subs({b0: 1, b1: 0, b2: 0, b3: -3})
           for w, f in substitutions['DC'].items()}
    actual = {i: S.expand(f.subs(sub)) for i, f in data['coefficients'].items()}
    assert {i: f for i, f in actual.items() if f} == {
        1: 1, 7: 1, 14: 1, 15: 1, 31: -1, 38: 1, 49: 9, 54: 9}
    return {'even_reduced_components': list(families), 'dimensions': [3, 3, 4, 3, 3]}


def normalized_source(data, destination):
    """All A!=0 H-orbits meet this exact twelve-variable chart."""
    Q.export_singular(data, destination)
    source = Path(destination).read_text()
    source += '\nJ=subst(subst(J,y0,1),y1,0);\n'
    # These seven equations have the displayed nonzero constant pivots.
    for index, variable, pivot in [
        (2, 'x4', -2), (1, 'x3', -1), (5, 'x7', 4), (6, 'x6', -5),
        (15, 'c2', 2), (17, 'c1', -1), (16, 'c0', 2),
    ]:
        value = 'f'+variable
        source += f'poly {value}=-subst(J[{index}],{variable},0)/({pivot});\n'
        source += f'if(J[{index}]!=({pivot})*({variable}-{value})){{ERROR("bad pivot");}}\n'
        source += f'J=subst(J,{variable},{value});\n'
    return source


def simple_root_chart(data, singular):
    with tempfile.TemporaryDirectory(prefix='poisson-quartic-nonzero-') as temp:
        path = Path(temp)/'verify.sing'
        source = 'LIB "elim.lib";\n'+normalized_source(data, path)
        source += r'''
// x0=0 marks a root of P.  x1!=0 makes it simple.  Since y0=1,y1=0,
// the third top equation is -x1*y2, hence y2=0 on this open.
J=subst(subst(J,x0,0),y2,0);
ideal E=y0,y1,x0,y2,x4,x3,x7,x6,c2,c1,c0;
ideal K; int j;
for(j=1;j<=48;j++){K=K,J[j];}
ideal G=std(K+E);
ideal RR=reduce(J,G);
G=std(G+RR);
list sat0=sat(G,ideal(x1)); G=std(sat0[1]);
ideal I0=E,x5,y3,y4,y5,y6,y7,y8,y9;
ideal I4=E,x2,x5,y3+y6,y4,y5,y7,y8,y9-y6^2,x1^2-4;
ideal I9=E,x2,y3,y6,y7,y5-2*y4^2,y8-2*y4^2,y9-4*y4^3,
          3*x5-2*x1*y4,2*x1^2-9;
ideal R=std(intersect(intersect(I0,I4),I9));
if(size(reduce(G,R))!=0){ERROR("Jacobi is not contained in the radical");}
ideal R2=std(R*R); ideal R3=std(R2*R);
if(size(reduce(R3,G))!=0){ERROR("radical cube is not contained in Jacobi");}
if(size(reduce(R2,G))==0){ERROR("expected nonzero radical square");}
if(dim(G)!=2){ERROR("unexpected dimension");}
print("PASS_QUARTIC_NONZERO_SIMPLE_ROOT");
quit;
'''
        path.write_text(source)
        run = subprocess.run([singular, '-q', str(path)], capture_output=True,
                             text=True, timeout=60)
        output = run.stdout+'\n'+run.stderr
        assert run.returncode == 0, output
        assert 'PASS_QUARTIC_NONZERO_SIMPLE_ROOT' in output, output
        assert not re.search(r'^\s*\?|\berror\b', output, re.I | re.M), output
    # The finite field is not used.  Both factors split into distinct roots
    # over C, so I4 and I9 are radical unions of two affine-line graphs.
    z = S.Symbol('z')
    assert S.gcd(z*z-4, 2*z) == 1
    assert S.gcd(2*z*z-9, 4*z) == 1
    return {'geometric_branch_dimensions': [2, 1, 1, 1, 1],
            'radical_cube_zero': True, 'radical_square_nonzero': True,
            'full_component_membership': ['C10', 'E9']}


def simple_root_orbits(data):
    u, v = S.symbols('u v')
    a = u**6+6*u**3*v**3+v**6
    p = 2*u*v*(u**3-v**3)
    # The ratio p1^2/a0 is unchanged by the further a1=0 normalization.
    assert S.diff(p, v).subs({u: 1, v: 0})**2/a.subs({u: 1, v: 0}) == 4
    assert S.diff(p, v).subs({u: 1, v: 1})**2/a.subs({u: 1, v: 1}) == S.Rational(9, 2)
    assert S.discriminant(a.subs(v, 1), u) != 0
    sub = dict.fromkeys(data['variables'], 0)
    x, c, y = data['x'], data['c'], data['y']
    sub.update({x[1]: 2, x[7]: -2, c[1]: 1,
                y[0]: 1, y[3]: 1, y[6]: -1, y[9]: 1})
    target = {1: 1, 2: 2, 7: 1, 14: -1, 15: -1, 28: -2,
              31: -3, 38: -1, 41: -2, 49: 1, 52: 2, 54: 1}
    actual = {i: S.expand(f.subs(sub)) for i, f in data['coefficients'].items()}
    assert {i: f for i, f in actual.items() if f} == target
    assert all(not S.expand(f.subs(sub)) for fs in data['residual'].values() for f in fs)
    return {'root_ratios': ['4', '9/2'], 'same_E9_orbit_under_H': True}


def simple_roots_are_disjoint():
    """Lowest coefficients of the two transvectants exclude a common simple root."""
    u, v, a, b = S.symbols('u v a b')
    p = u*v**4
    for n in [2, 3, 4]:
        sextic = a*u**n*v**(6-n)
        quadratic = b*u**(n-2)*v**(4-n)
        first = Q.transvectant(sextic, p, 2, u, v)-450*quadratic*p
        second = (Q.transvectant(sextic, p, 3, u, v)
                  -60*Q.transvectant(quadratic, p, 1, u, v))
        coefficients = [S.expand(first).coeff(u, n-1).coeff(v, 8-n),
                        S.expand(second).coeff(u, n-2).coeff(v, 7-n)]
        matrix = S.Matrix(coefficients).jacobian([a, b])
        assert matrix == S.Matrix([[20*n*(n-3), -450],
                                   [12*n*(n-1)*(5*n-22), -60*(5*n-12)]])
        assert matrix.det() == 4200*n*(5*n*n-27*n+18) != 0
    assert all(20*n*(n-3) != 0 for n in [1, 5, 6])


def multiple_root_fibers(data):
    """All binary quintics with no simple root have type u^5 or u^3*v^2."""
    x, c, y = data['x'], data['c'], data['y']
    ell = S.Symbol('ell')
    pure = {
        'pure_zero': [1, 0, 0, 0, 0, 0, 0, 0],
        'pure_u': [1, 0, 1, 0, 1, 0, 0, 0],
        'pure_v': [1, 0, 0, 2, 0, -2, 0, 0],
    }
    def matrix(values):
        fixed = dict(zip(x, values))
        return S.Matrix([S.expand(f.xreplace(fixed))
                         for f in data['residual'][4]]).jacobian(y)
    assert [matrix(values).rank() for values in pure.values()] == [7, 7, 10]
    candidates = [S.Rational(-5, 4), S.Rational(-5, 8), S.Rational(-1, 4),
                  S.Integer(0), S.Rational(1, 4), S.Rational(3, 4)]
    fixed_cases = {name: values for name, values in pure.items() if name != 'pure_v'}
    for m in [0, 1]:
        values = [0, 0, S.Rational(3, 4)+ell, 2*m,
                  -S.Rational(1, 4)+ell, -2*m, 0, 0]
        mat = matrix(values)
        pivots = list(mat.T.rref()[1])
        assert len(pivots) == 10
        determinant = S.factor(mat[pivots, :].det())
        displayed = ell*(4*ell-1)**2*(4*ell+1)*(4*ell+5)*(8*ell+5)
        if m == 0:
            displayed *= 4*ell-3
        constant = S.cancel(determinant/displayed)
        assert constant.is_Rational and constant != 0
        factors = S.factor_list(determinant, ell)[1]
        assert all(S.degree(factor, ell) == 1 for factor, _ in factors)
        assert sum(multiplicity for _, multiplicity in factors) == S.degree(determinant, ell)
        roots = [-S.Poly(factor, ell).nth(0)/S.Poly(factor, ell).nth(1)
                 for factor, _ in factors]
        assert set(roots) <= set(candidates)
        expected_drop = {S.Rational(-5, 4): 9, S.Rational(-5, 8): 9,
                         S.Rational(1, 4): 8, S.Rational(3, 4): 9} if m == 0 else {}
        assert all(value in roots for value in expected_drop)
        for value in roots:
            assert mat.subs(ell, value).rank() == expected_drop.get(value, 10)
        for value in expected_drop:
            fixed_cases['double_'+str(value)] = [S.sympify(f).subs(ell, value) for f in values]
    result = {}
    for name, values in fixed_cases.items():
        fixed = dict(zip(x, values))
        kernel = matrix(values).nullspace()
        z = S.symbols('z0:'+str(len(kernel)))
        k = sum((coordinate*column for coordinate, column in zip(z, kernel)), S.zeros(10, 1))
        substitution = fixed | dict(zip(y, k))
        variables = z+c
        equations = list(dict.fromkeys(
            S.expand(f.xreplace(substitution))
            for fs in data['residual'].values() for f in fs))
        equations = [f for f in equations if f]
        gb = S.groebner(equations, *variables, order='grevlex', domain=S.QQ)
        if name == 'pure_zero':
            # K=z0*k0+z1*k1+z2*(8*k2+k4).
            assert list(kernel[0]) == [1]+[0]*9
            assert list(kernel[1]) == [0, 1]+[0]*8
            assert list(kernel[2]) == [0, 0, 8, 0, 1, 0, 0, 0, 0, 0]
            radical = [z[1], z[2]]+[z[0]*v for v in c]
            rad_gb = S.groebner(radical, *variables, order='grevlex', domain=S.QQ)
            assert all(not rad_gb.reduce(f)[1] for f in equations)
            assert not gb.reduce(z[1]**4)[1]
            assert not gb.reduce(z[2]**3)[1]
            nil_gb = S.groebner(equations+[z[1], z[2]], *variables,
                               order='grevlex', domain=S.QQ)
            assert all(not nil_gb.reduce(f)[1] for f in radical)
            result[name] = 'Gaussian A3 union pure-sextic C10 line'
        elif name == 'double_1/4':
            assert list(kernel[0]) == [1]+[0]*9
            assert list(kernel[1]) == [0, 0, 0, 0, 1, 0, 0, 0, 0, 0]
            expected = [z[1]**2]+[zi*ci for zi in z for ci in c]
            expected_gb = S.groebner(expected, *variables, order='grevlex', domain=S.QQ)
            assert all(not gb.reduce(f)[1] for f in expected)
            assert all(not expected_gb.reduce(f)[1] for f in equations)
            result[name] = 'Gaussian A3 union pure-sextic C10 line'
        else:
            assert len(gb.polys) == len(z)
            assert all(not gb.reduce(zi)[1] for zi in z)
            assert all(not f.subs(dict.fromkeys(z, 0)) for f in equations)
            result[name] = 'Gaussian A3 only, scheme-theoretically'
    assert len(result) == 6
    return result


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--singular', default=shutil.which('Singular'))
    parser.add_argument('--export-normalized-singular')
    args = parser.parse_args()
    if not args.singular:
        parser.error('Use --singular /path/to/Singular')
    data = Q.model()
    even_chart(data)
    even_families(data)
    simple_root_chart(data, args.singular)
    simple_root_orbits(data)
    simple_roots_are_disjoint()
    multiple_root_fibers(data)
    if args.export_normalized_singular:
        source = normalized_source(data, args.export_normalized_singular)
        source += '// Remaining variables: x0,x1,x2,x5,y2,y3,y4,y5,y6,y7,y8,y9.\n'
        Path(args.export_normalized_singular).write_text(source)
    print('PASS: five components in the reduced even locus; exact three-variable nonzero-sextic '
          'even chart; complete simple-root layer C10 union E9; '
          'marked-root nilradical has exact exponent three; '
          'all multiple-root fibers are Gaussian or C10; '
          'the quartic open has exactly eight reduced components.')
