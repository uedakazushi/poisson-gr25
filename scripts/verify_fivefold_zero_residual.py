#!/usr/bin/env python3
"""The three reduced branches on d=b=0 in the full zero-resonance model.

All 72 equations are retained.  The seven previous local eliminations are
checked, then two more local linear relations are proved explicitly.  The
open a!=0 and closed a=0 pieces exhaust the reduced support.  Nilpotents are
discarded only where an explicit square is in the current ideal; this does
not assert a primary decomposition of the whole zero-resonance scheme.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_fivefold_zero_decomposition as D

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_zero_residual.json'
Y9={13:S.Rational(3,2),24:-S.Rational(1,2),37:-S.Rational(1,4),50:S.Rational(1,2)}
Y3={16:-S.Rational(3,2),19:-S.Rational(1,2),25:S.Integer(1),
    29:S.Rational(1,2),38:S.Rational(1,2),42:S.Rational(1,4),
    51:-S.Rational(1,2),54:-S.Rational(1,2)}
AY0={19:S.Rational(1,2),25:S.Rational(1,2),29:S.Rational(1,2)}


def combination(rows,coefficients):
    return sum(c*rows[i] for i,c in coefficients.items())


def eliminate(rows,variable,solution,coefficients,unit,steps):
    """Check a linear elimination identity, preserving all row indices."""
    assert S.cancel(combination(rows,coefficients)-unit*(variable-solution))==0
    steps.append({'variable':str(variable),'solution':str(solution),
                  'generator_combination':[[i,str(c)] for i,c in coefficients.items()],
                  'coefficient':str(unit)})
    return [S.factor(S.cancel(p.subs(variable,solution))) for p in rows]


def compute(rebuild=True):
    old=json.loads((ROOT/'certificates/fivefold_rho_zero.json').read_text())
    if rebuild:assert D.Z.compute()==old
    x=S.symbols('x0:7');y=S.symbols('y0:16');variables=x+y
    a,b,c,d,e,f,g=x;h=y[10]
    raw=[sum(S.Rational(v)*S.prod(variables[i] for i in mon) for mon,v in rr)
         for rr in old['fixed_slice_quadratic_generators']]
    previous=D.check_d_zero_factor(raw,x,y)
    assert previous==json.loads((ROOT/'certificates/fivefold_zero_decomposition.json').read_text())['d_zero_factor_membership']
    fixed={d:0,b:0,y[15]:0,y[14]:0,y[12]:0,y[5]:-y[2],
           y[11]:0,y[13]:0,y[4]:-y[8]}
    closed=[S.expand(p.subs(fixed,simultaneous=True)) for p in raw]
    common_steps=[]
    closed=eliminate(closed,y[9],0,Y9,2*c-1,common_steps)
    closed=eliminate(closed,y[3],0,Y3,4*c-1,common_steps)
    assert S.expand(combination(closed,AY0)-(a*y[0]-(e+2*f)**2))==0
    assert all(S.sympify(rr['coefficient']).subs(dict.fromkeys(variables,0))!=0
               for rr in common_steps)

    # On a!=0 only a and units at q0 are inverted.  Keep h=y10 to expose
    # its exact nilpotence; no normal/image truncation is made.
    opened=list(closed);open_steps=[]
    Et=-(c*c+(1-2*c)*h)/a
    opened=eliminate(opened,e,Et-2*f,{34:1},-2*a,open_steps)
    opened=eliminate(opened,y[8],(h-c*c)/(2*a),{23:1},2*a,open_steps)
    opened=eliminate(opened,y[1],Et*h/a,{24:1},2*a,open_steps)
    opened=eliminate(opened,y[2],-c*Et/a,{13:-S.Rational(1,2),50:-S.Rational(1,2)},a,open_steps)
    opened=eliminate(opened,y[0],Et*Et/a,AY0,a,open_steps)
    Gt=(c*c-(1-2*c)*h*(1-2*h))/(2*a*a)
    opened=eliminate(opened,g,Gt,{13:1},2*a,open_steps)
    nil_unit=4*(h-1)*(2*c-1)/a**2
    assert S.cancel(opened[41]-nil_unit*h*h)==0
    assert S.cancel(opened[47]-2*nil_unit*c*h)==0
    # The two displayed factors of nil_unit have nonzero value at q0.
    assert (h-1).subs(h,0)!=0 and (2*c-1).subs(c,0)!=0
    reduced=[S.factor(p.subs(h,0)) for p in opened]
    matrix,rhs=S.linear_eq_to_matrix([reduced[53],reduced[56]],[y[6],y[7]])
    unit=4*a*f+2*c*c+2*c-1
    assert S.expand(matrix.det()-16*unit)==0
    assert unit.subs({a:0,c:0,f:0})==-1
    solutions=dict(zip([y[6],y[7]],map(S.factor,matrix.inv()*rhs)))
    reduced=[S.factor(S.cancel(p.subs(solutions,simultaneous=True))) for p in reduced]
    factors=[2*a*f+c*c,4*a*f+2*c*c+c,4*a*f+4*c*c-c]
    product=S.prod(factors)
    assert {i for i,p in enumerate(reduced) if p}=={57,59}
    assert S.cancel(reduced[57]+128*product/(a**3*unit))==0
    assert reduced[59]==-reduced[57]

    # The entire omitted closed locus a=0.  A square is discarded only
    # after the full-ideal membership identity has been checked.
    boundary=[p.subs(a,0) for p in closed];boundary_steps=[]
    boundary=eliminate(boundary,h,-c*c/(1-2*c),{34:1},-2*(1-2*c),boundary_steps)
    assert S.cancel(boundary[23]-2*c*c*(c-1)/(2*c-1))==0
    boundary=[S.factor(p.subs(c,0)) for p in boundary]
    boundary=eliminate(boundary,y[8],0,{13:1},2,boundary_steps)
    boundary=eliminate(boundary,y[1],0,{41:1},2,boundary_steps)
    boundary=eliminate(boundary,y[2],0,{16:1},-2,boundary_steps)
    assert S.expand(combination(boundary,AY0)+(e+2*f)**2)==0
    boundary=[S.factor(p.subs(e,-2*f)) for p in boundary]
    boundary=eliminate(boundary,y[0],0,{17:1},3,boundary_steps)
    boundary=eliminate(boundary,y[7],0,{53:1},4,boundary_steps)
    boundary=eliminate(boundary,y[6],-256*f*f,{56:1},4,boundary_steps)
    assert {i for i,p in enumerate(boundary) if p}=={57,59}
    assert S.expand(boundary[57]-512*f*(8*f*f-g))==0
    assert boundary[59]==-boundary[57]

    # Three regular polynomial maps in all Euler coordinates.  The first
    # is the finite normalization of a pinch surface; the other two are
    # closed embeddings, since t=2e and t=-4(e+f), respectively.
    A,t=S.symbols('a t');families=[];normal_families=[];full_substitutions=[]
    choices=[(0,-A*t*t/2,0,0),
             (t/2,-t/4-A*t*t/2,-16*t*t,0),
             (A*t*t-t/2,t/4-A*t*t,-16*t*t,-16*A*t*t)]
    for ev,fv,y6v,y7v in choices:
        substitution=dict(zip(x,[A,0,A*t,0,ev,fv,t*t/2]))
        substitution.update(dict.fromkeys(y,0))
        substitution.update({y[0]:A*t**4,y[2]:A*t**3,y[4]:A*t*t/2,
                             y[5]:-A*t**3,y[6]:y6v,y[7]:y7v,y[8]:-A*t*t/2})
        assert all(S.expand(p.subs(substitution,simultaneous=True))==0 for p in raw)
        row={i:S.Rational(v) for i,v in old['base_Euler_coordinates']}
        for xx,nn in zip(x,old['normal_Euler_coordinates']):
            for i,v in nn:row[i]=row.get(i,0)+substitution[xx]*S.Rational(v)
        for yy,i in zip(y,old['fixed_image_indices']):row[i]=row.get(i,0)+substitution[yy]
        families.append({str(i):str(S.expand(v)) for i,v in sorted(row.items()) if S.expand(v)!=0})
        normal_families.append([str(substitution[xx]) for xx in x])
        full_substitutions.append(substitution)
    ideals=[[b,d,e,f+a*g,c*c-2*a*a*g],
            [b,d,c-2*a*e,g-2*e*e,f+e/2+2*a*e*e],
            [b,d,c+4*a*(e+f),g-8*(e+f)**2,e+2*f+16*a*(e+f)**2]]
    for ideal,substitution in zip(ideals,full_substitutions):
        assert all(S.expand(p.subs(substitution,simultaneous=True))==0 for p in ideal)
    assert S.expand(2*full_substitutions[1][e]-t)==0
    assert S.expand(-4*(full_substitutions[2][e]+full_substitutions[2][f])-t)==0
    # Every first-family Euler coefficient is a polynomial in a,c,g.
    pinch={a:A,c:A*t,g:t*t/2}
    pinch_image={y[0]:4*a*g*g,y[2]:2*c*g,y[4]:a*g,y[5]:-2*c*g,y[8]:-a*g}
    for yy in y:
        expression=pinch_image.get(yy,S.Integer(0))
        assert S.expand(expression.subs(pinch,simultaneous=True)-full_substitutions[0][yy])==0
    # Boundary containment: the first family covers the g-line, and the
    # other families cover the eta curve with f=-t/4 and t/4.
    for k,substitution in enumerate(full_substitutions):
        q=[S.expand(S.sympify(substitution[xx]).subs(A,0)) for xx in x]
        if k==0:assert q==[0,0,0,0,0,0,t*t/2]
        else:assert q[4]==-2*q[5] and S.expand(q[6]-8*q[5]**2)==0
    # At a general point a*d=0 first forces d=0.  In that specialization
    # the second factor of the certified b-relation is nonzero, forcing
    # b=0 scheme-theoretically.  Together with c*h=0 this proves full
    # generic reducedness, rather than only reducedness of a closed cut.
    second_factor=b+2*c-2*c*c+2*a*(e+2*f)
    for substitution in full_substitutions:
        assert S.expand(second_factor.subs(substitution,simultaneous=True)-2*A*t*(1-2*A*t))==0

    return {'version':'v0.31','date':'2026-12-08','field':'Q',
      'full_model_input':'fivefold_rho_zero.json, reconstructed and exactly checked by the default verifier',
      'scope':'reduced support of the full formal model restricted to d=b=0',
      'normal_variables':['a','b','c','d','e','f','g'],
      'normal_variable_symbols':list(map(str,x)),
      'previous_seven_eliminations_checked':True,'additional_local_eliminations':common_steps,
      'a_y0_identity_combination':[[i,str(v)] for i,v in AY0.items()],
      'a_nonzero_eliminations':open_steps,
      'a_nonzero_nilpotent_relations':{'F41':str(nil_unit*h*h),'F47':str(2*nil_unit*c*h)},
      'a_nonzero_after_h_zero_matrix_determinant':str(S.factor(matrix.det())),
      'last_two_image_solutions':{str(k):str(v) for k,v in solutions.items()},
      'a_nonzero_reduced_cubic_factors':list(map(str,factors)),
      'a_zero_eliminations':boundary_steps,
      'a_zero_radical_steps':['x2^2=0 implies x2=0','(x4+2*x5)^2=0 implies x4=-2*x5'],
      'a_zero_final_equation':'f*(g-8*f^2)=0',
      'a_zero_entire_reduced_locus_contained_in_three_closures':True,
      'normal_prime_ideals':[[str(p) for p in ideal] for ideal in ideals],
      'normalized_family_parameters':['a','t'],'normal_families':normal_families,
      'polynomial_Euler_families':families,
      'first_closure_pinch':{'equation':'c^2=2*a^2*g','normalization':['c=a*t','g=t^2/2'],
                             'conductor_in_pinch':'(a,c)','conductor_in_normalization':'(a)'},
      'other_closures_smooth_parameter_recoveries':['t=2*e','t=-4*(e+f)'],
      'exactly_three_reduced_formal_branches_uses_manuscript_proof':True,
      'each_is_a_full_formal_component_uses_known_local_dimension_two':True,
      'full_generic_multiplicities':[1,1,1],
      'full_primary_decomposition_at_q0_not_claimed':True,
      'global_component_identification_not_decided_by_this_verifier':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: all three reduced branches on d=b=0, their closed boundary, and full generic multiplicity one.')
