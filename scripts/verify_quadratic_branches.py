#!/usr/bin/env python3
"""The seven reduced branches of the quadratic obstruction cone at D20.

This is a decomposition of the *quadratic obstruction cone*, not of the
actual local Poisson scheme.  The script recomputes the 18-variable ideal
from the chart and verifies a fixed seven-prime decomposition over Q.
Primality of the two nonlinear ideals follows from their saturated
Laurent graph presentations, which are also checked.  No primary
decomposition algorithm is needed in the verification.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import re
import shutil
import subprocess
import tempfile

import polyvectors as P
from verify_pure_twenty import open_orbit_point
from verify_nilpotent_component import from_B, obstruction_projection, quadratic_obstructions

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'quadratic_branches.json'
FREE = {
    1: [6, 12, 14, 16, 17],
    2: [12, 13, 14, 15, 16, 17],
    3: [0, 4, 5, 12, 13, 14],
    4: [4, 12, 13, 14, 17],
    6: [1, 6, 11, 14, 16, 17],
}
NONLINEAR = {
    5: [
        'x13*x16+x12*x17', 'x11*x16+x6*x17', '-x11*x12+x6*x13',
        '-x11*x13+x5*x17', 'x11*x12+x5*x16', '-x11*x13+x4*x16',
        'x4*x12+x5*x13', 'x4*x6+x5*x11', 'x11^2+x1*x17',
        '-x6*x11+x1*x16', 'x5*x11+x1*x13', 'x5*x6+x1*x12',
        '-x4*x11+x0*x17', '-x5*x11+x0*x16', '-x4*x5+x0*x13',
        'x5^2+x0*x12', 'x1*x4+x0*x11', '-x1*x5+x0*x6',
        'x15', 'x10', 'x9', 'x8', 'x7', 'x3', 'x2'],
    7: [
        '4*x13*x16+x12*x17', '-2*x11*x13+x5*x17',
        'x11*x12+2*x5*x16', 'x15', 'x10', 'x9', 'x8', 'x7',
        'x6', 'x4', 'x3', 'x2', 'x1', 'x0'],
}


def polynomial_string(poly):
    return '+'.join(str(c)+''.join('*x'+str(i) for i in mon)
                    for mon, c in sorted(poly.items())) or '0'


def compute(binary):
    witness = json.loads((ROOT/'certificates'/'nilpotent_component.json').read_text())[
        'dimension_bound_witness']
    normals = [from_B(row) for row in witness['normal_B_coefficients']]
    q = open_orbit_point()
    rank, project = obstruction_projection([
        P.sparse_column(P.linearized(q, b)) for b in P.B])
    assert rank == 214
    quadrics = quadratic_obstructions(normals, project)
    stored = [{tuple(mon): c for mon, c in row}
              for row in witness['quadratic_obstruction_generators']]
    assert quadrics == stored
    primes = {i: ['x'+str(j) for j in range(18) if j not in free]
              for i, free in FREE.items()}
    primes.update(NONLINEAR)
    s = 'LIB "elim.lib";\nring r=0,('+','.join('x'+str(i) for i in range(18))+'),dp;\n'
    s += 'option(redSB);\nideal I='+','.join(map(polynomial_string, quadrics))+';\n'
    for i in range(1, 8):
        s += 'ideal P'+str(i)+'='+','.join(primes[i])+';\n'
    s += '''ideal B=x2,x3,x7,x8,x9,x10,x15,
        x4*x1+x0*x11,x4*x6+x5*x11,x0*x12+x5^2,
        x0*x13-x4*x5,x0*x16-x5*x11,x0*x17-x4*x11;
ideal A=x0,x1,x2,x3,x4,x6,x7,x8,x9,x10,x15,
        2*x5*x16+x11*x12,x5*x17-2*x11*x13;
ideal SB=std(sat(B,ideal(x0*x4*x5*x11)));
ideal SA=std(sat(A,ideal(x5*x11)));
if(size(reduce(P5,SB))!=0 || size(reduce(SB,std(P5)))!=0){ERROR("graph B");}
if(size(reduce(P7,SA))!=0 || size(reduce(SA,std(P7)))!=0){ERROR("graph A");}
list PP=P1,P2,P3,P4,P5,P6,P7;
int i,j;ideal K=P1;ideal G;
for(i=2;i<=7;i++){K=intersect(K,PP[i]);}
K=std(K);ideal GI=std(I);
if(size(reduce(I,K))!=0){ERROR("I containment");}
for(i=1;i<=size(K);i++){
  if(reduce(K[i]^4,GI)!=0){ERROR("radical power membership");}
}
for(i=1;i<=7;i++){
  G=std(PP[i]);print("DIM "+string(i)+" "+string(dim(G)));
  for(j=1;j<=7;j++){
    if(i!=j && size(reduce(PP[j],G))==0){ERROR("nonminimal prime");}
  }
}
print("RADICAL_GB "+string(size(K)));
print("EXACT_QUADRATIC_BRANCHES_OK");
quit;
'''
    with tempfile.TemporaryDirectory(prefix='gr25-qbranches-') as temp:
        path = Path(temp)/'verify.sing'
        path.write_text(s)
        result = subprocess.run([binary, '-q', str(path)], capture_output=True,
                                text=True, check=True)
    output = result.stdout+'\n'+result.stderr
    assert '?' not in output, output
    assert 'EXACT_QUADRATIC_BRANCHES_OK' in output, output
    dims = {int(i): int(d) for i, d in re.findall(r'^DIM (\d+) (\d+)$', output, re.M)}
    assert dims == {1: 5, 2: 6, 3: 6, 4: 5, 5: 5, 6: 6, 7: 5}
    assert re.search(r'^RADICAL_GB 42$', output, re.M)
    return {
        'schema_version': 1, 'arithmetic': 'Q, then scalar extension to C',
        'object': 'quadratic obstruction cone at the D20 open orbit point',
        'jacobi_linear_rank_Q': rank, 'normal_variables': 18,
        'quadratic_generators': len(quadrics),
        'prime_generators': {str(i): primes[i] for i in range(1, 8)},
        'prime_dimensions': {str(i): dims[i] for i in range(1, 8)},
        'nonlinear_prime_graph_localizers': {'5': 'x0*x4*x5*x11', '7': 'x5*x11'},
        'nonlinear_prime_graph_free_variables': {'5': [0, 4, 5, 11, 14],
                                                '7': [5, 11, 12, 13, 14]},
        'radical_groebner_generators': 42,
        'each_radical_groebner_generator_power_in_I': 4,
        'pairwise_noncontainment_checked': True,
        'full_local_poisson_decomposition_claimed': False,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--singular', default='Singular')
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    binary = shutil.which(args.singular)
    if binary is None:
        parser.error('Singular is required; use --singular /path/to/Singular')
    data = compute(binary)
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(data, indent=2, ensure_ascii=False)+'\n')
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print('PASS: quadratic obstruction cone = three dimension-six and four dimension-five prime branches')
