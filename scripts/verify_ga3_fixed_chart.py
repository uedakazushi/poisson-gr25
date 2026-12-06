#!/usr/bin/env python3
"""A rational 14-dimensional fixed chart for C_(26,Ga^3).

The specified 24-dimensional linear space is fixed by
<E15,E25,E34>, with one-based matrix indices.  All its Jacobi equations
are exactly fourteen displayed quadrics.  On a nonempty open set those
equations have the rational parameterization below.  A conjugate of the
known smooth point lies in this chart, placing its whole H saturation in
the new 26-dimensional component.

The full 40-dimensional Ga3-fixed space has further directions.  This
verifier does not classify that entire fixed Poisson scheme or all
components of the 24-dimensional restriction outside the chosen chart.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import lcm
from pathlib import Path
import json
import sympy as S

import polyvectors as P
from verify_mixed_branch_a import conjugate_B, from_B, matrix_product
from verify_mixed_fixed_directions import coordinates_in_span
from verify_mixed_pj_half_four import FOUR_B
from verify_bd_components import rational_kernel
from verify_pure_twenty import exact_rank_certificate

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'ga3_fixed_chart.json'
ROWS=[
 {2:1},{23:1},{45:1},{47:1,27:-1},{49:1},{52:1},
 {57:1,32:1},{68:1},{69:1},{72:1},{73:1},
 {83:1,6:-2},{85:1,6:-2,84:1},{88:1},{105:1},{123:1},
 {126:1},{131:1,110:1},{142:1},{143:1},
 {152:1,66:2},{155:1,66:2,154:1},{185:1},{196:3,197:-3},
]
FREE=(0,5,6,8,9,13,14,16,17,18,20,21,22,23)
SAMPLE=(0,0,2352,0,3528,588,-384,-1176,384,130,0,96,96,
        360,-153120,1764,609,240,49,0,-480,240,0,-40)


def equations(x):
    ell=2*x[11]+2*x[12]+x[6]
    u=x[11]-x[6];r=x[17]-x[20];s=x[17]+2*x[20]+2*x[21]
    a=x[17]+x[20]+3*x[21];b=x[11]+3*x[12]+x[6]
    return [
      x[0]*x[13]-ell*s,
      x[0]*x[14]-x[1]*(x[17]+4*x[21])-x[3]*(3*x[11]+6*x[12]+x[6]),
      x[0]*x[15]+x[1]*x[19]+x[10]*x[3]+(x[12]-x[6])*x[4]-ell*x[7]+(x[20]-x[21])*x[2],
      x[0]*x[16]+x[1]*x[22]+(x[12]-x[6])*x[5]+3*x[2]*x[23],
      x[0]*r+u*ell,
      x[1]*x[13]-(4*x[12]+x[6])*x[14]-(x[17]+3*x[20]+6*x[21])*x[3],
      x[10]*x[14]+(x[11]-x[12])*x[15]+x[13]*x[2]+s*x[4]+(x[17]-x[21])*x[7]+x[19]*x[3],
      ell*x[16]+(x[20]-x[21])*x[5]+x[22]*x[3]-3*x[23]*x[4],
      (x[11]-x[12])*x[16]+s*x[5]+x[22]*x[3]+3*x[23]*x[7],
      x[13]*x[5]+x[14]*x[22]+3*x[15]*x[23]-(x[17]-x[21])*x[16],
      u*x[13]+r*s,
      -a*x[10]+b*x[19],
      -3*x[23]*x[10]+b*x[22],
      a*x[22]-3*x[23]*x[19],
    ]


def chart(x):
    """Return all 24 coordinates from the fourteen coordinates in FREE."""
    y=list(x)
    r=x[17]-x[20];s=x[17]+2*x[20]+2*x[21]
    t=x[17]+4*x[21];w=x[17]+3*x[20]+6*x[21]
    y[11]=x[6]-r*s/x[13]
    y[12]=(x[0]*x[13]/s-3*x[6]+2*r*s/x[13])/2
    k=3*y[11]+6*y[12]+x[6];v=4*y[12]+x[6]
    det=t*w+k*x[13]
    y[1]=x[14]*(k*v+w*x[0])/det
    y[3]=x[14]*(x[13]*x[0]-t*v)/det
    den=3*x[23]
    y[10]=x[22]*(y[11]+3*y[12]+x[6])/den
    y[19]=x[22]*(x[17]+x[20]+3*x[21])/den
    y[2]=-(x[0]*x[16]+y[1]*x[22]+(y[12]-x[6])*x[5])/den
    y[4]=((2*y[11]+2*y[12]+x[6])*x[16]+(x[20]-x[21])*x[5]+x[22]*y[3])/den
    y[7]=-((y[11]-y[12])*x[16]+s*x[5]+x[22]*y[3])/den
    y[15]=((x[17]-x[21])*x[16]-x[13]*x[5]-x[14]*x[22])/den
    return y,(x[13],s,x[23],det)


def polynomial_row(e,x):
    result={}
    for powers,c in S.Poly(e,*x,domain=S.QQ).terms():
        mon=tuple(i for i,p in enumerate(powers) for _ in range(p))
        result[mon]=F(c)
    return result


def combination(basis,coefficients):
    out=[{} for _ in P.pairs]
    for v,c in zip(basis,coefficients):out=P.badd(out,v,c)
    return out


def compute():
    basis=[from_B(row) for row in ROWS]
    rank,project=coordinates_in_span([P.sparse_column(v) for v in basis]);assert rank==24
    radicals=[P.vf(0,4),P.vf(1,4),P.vf(2,3)]
    assert all(not any(P.lie_derivative(a,v)) for a in radicals for v in basis)
    _,indices,_=P.rank_columns([P.sparse_column(v) for v in P.B],keep_certificate=True)
    actions=[{(j,r):c for j,a in enumerate(radicals)
              for r,c in P.sparse_column(P.lie_derivative(a,P.B[i])).items()}
             for i in indices]
    assert len(indices)==252 and rational_kernel(actions)[0]==212
    normalizer=[P.vf(i,j) for i in range(3) for j in (3,4)]
    normalizer += [P.vf(0,1),P.vf(1,0)]+P.vectors[-4:]
    assert all(not project(P.sparse_column(P.lie_derivative(a,v)))[0]
               for a in normalizer for v in basis)

    x=S.symbols('x0:24')
    stated=[polynomial_row(e,x) for e in equations(x)]
    rank,reduce_equation=coordinates_in_span(stated);assert rank==14
    actual={}
    for i,j in combinations_with_replacement(range(24),2):
        for row,c in P.sparse_column(P.linearized(basis[i],basis[j])).items():
            actual.setdefault(row,{})[(i,j)]=c*(1 if i==j else 2)
    assert all(not reduce_equation(row)[0] for row in actual.values())
    rank,reduce_actual=coordinates_in_span(list(actual.values()));assert rank==14
    assert all(not reduce_actual(row)[0] for row in stated)

    y,denominators=chart(x)
    y=[S.factor(e) for e in y]
    assert all(not S.factor(e) for e in equations(y))
    assert all(y[i]==x[i] for i in FREE)
    sample=[F(c) for c in SAMPLE]
    recovered,den_values=chart(sample)
    assert tuple(recovered)==tuple(sample)
    assert tuple(den_values)==(360,-240,-40,460800)

    # Move the known smooth point to <E15,E25,E34>.
    identity=[[F(i==j) for j in range(5)] for i in range(5)]
    un=[r[:] for r in identity];ui=[r[:] for r in identity]
    un[3][0]=9;un[2][4]=36;ui[3][0]=-9;ui[2][4]=-36
    perm=(3,0,1,4,2)
    pm=[[F(i==perm[j]) for j in range(5)] for i in range(5)]
    pinv=[list(row) for row in zip(*pm)]
    g=matrix_product(pm,ui);gi=matrix_product(un,pinv)
    q=combination(basis,sample)
    assert not any(P.badd(q,conjugate_B(FOUR_B,g,gi),-1))
    subs={variable:S.Rational(value.numerator,value.denominator)
          for variable,value in zip(x,sample)}
    derivatives=[]
    for i in FREE:
        coefficients=[F(S.diff(e,x[i]).subs(subs)) for e in y]
        derivatives.append(combination(basis,coefficients))
    orbit=[P.sparse_column(P.lie_derivative(a,q)) for a in P.vectors]
    columns=orbit+[P.sparse_column(q)]+[P.sparse_column(v) for v in derivatives]
    integral=[]
    for column in columns:
        den=lcm(*(F(c).denominator for c in column.values()))
        integral.append({r:int(F(c)*den) for r,c in column.items()})
    saturation=exact_rank_certificate(integral)
    assert saturation['rank_Q']==26

    # The stabilizer degeneration is a matrix identity, not yet a Poisson
    # degeneration of arbitrary points fixed by its special fiber.
    z=S.symbols('z')
    gt=S.Matrix([[1,0,14,0,0],[0,1,0,0,0],[0,0,z,0,0],
                 [0,0,0,1,-25/z],[0,0,0,0,1]])
    def unit(i,j):
        m=S.zeros(5);m[i,j]=1;return m
    special=14*unit(0,3)+25*unit(2,4)+z*unit(2,3)
    assert gt*unit(0,4)*gt.inv()==unit(0,4)
    assert gt*unit(1,4)*gt.inv()==unit(1,4)
    assert S.simplify(gt*unit(2,3)*gt.inv()-special-350*unit(0,4)/z)==S.zeros(5)

    return json.loads(json.dumps({
      'schema_version':1,'field':'Q','linear_space_dimension':24,
      'whole_Ga3_fixed_bivector_space_dimension':40,
      'basis_B':[[[i,str(c)] for i,c in sorted(row.items())] for row in ROWS],
      'fixed_one_based_roots':[[1,5],[2,5],[3,4]],
      'normalizer_Lie_dimension':12,'normalizer_invariance':True,
      'full_Jacobi_ideal_generator_count':14,
      'Jacobi_generators':[[[list(m),str(c)] for m,c in sorted(row.items())] for row in stated],
      'free_coordinates':FREE,'rational_chart_dimension':14,
      'all_Jacobi_chart_identities_zero':True,'sample_coordinates':SAMPLE,
      'sample_denominators':[str(c) for c in den_values],
      'conjugation_matrix':[[str(c) for c in row] for row in g],
      'orbit_plus_chart':saturation,
      'stabilizer_degeneration_verified':True,
      'q30_Poisson_degeneration_claimed_by_this_script':False,
    }))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: Ga3-fixed 24-space, full 14 quadrics, rational A14 chart, saturation dimension 26')
