#!/usr/bin/env python3
"""Exact checks for exhaustion of the two pure Poisson sectors.

Python recomputes the rational linear algebra, all quadratic obstruction
coefficients, and the rank-two deformations.  Singular verifies
I_2 = A intersect (J:(x0*x3)^infinity) over Q.  The geometric passage from
these identities to exhaustion is in papers/sections/pure-exhaustiveness.tex.

Run with Singular 4.4.1 on PATH, or pass --singular /path/to/Singular.
--singular-input FILE also writes the reproducible ideal calculation.
Only a run with Singular available may write the certificate.
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
import re
import shutil
import subprocess
import tempfile

import polyvectors as P
from verify_borel_reduction import reflection
from verify_nilpotent_component import obstruction_projection, quadratic_obstructions
from verify_pure_twenty import exact_rank_certificate

DEFAULT_CERTIFICATE = Path(__file__).resolve().parents[1]/'certificates'/'pure_exhaustiveness.json'
INDICES = [0,1,2,3,4,5,6,7,9,10,11,13,14,15,17,18,19,20,21,23,24,25,
           27,28,29,31,32,33,36,37,40,41,42,45,46,49,50,53,54,57,58,62,
           66,70,74,86,87,88,90,91,92,94,95,96,98,99,100,101,102,103,
           105,106,108,109,110,112,114,116,118,119,120,123,125,127,129,
           131,133,136,141,145,156,157,158,160,161,162,164,165,166,167,
           169,171,172,175,176,179,180,181,183,185,188,189,192,194,200,
           210,211,212,214,215,216,217,221,222,225,226,227,231,235,236,
           248,249,250,255,256,261]
NORMALS = [{19:1},{20:1},{21:2,0:-1},{22:1},{23:1},{25:1},{26:1},
           {32:1,31:-1,4:1},{34:2,1:-1},{39:1,6:1},{41:1,5:1},
           {42:2,2:-1},{45:1,4:2},{63:1},{64:1},{70:2,69:-2,0:1},
           {99:1},{101:1,78:-1,43:-1},{103:1,72:-1,36:-2}]
GRAPH_GENERATORS = [
    'x0*x4-x1*x3',
    '2*x0*x12-x3*(3*x15-x2)',
    'x3*(x7-x12)-2*x0*(x15-x2)',
    'x3*x6-x0*(2*x11+x14)',
    'x0*(x9-x6)-x3*(x14-x11)',
    '2*x0*x3*x10-x0^2*(2*x8+x13)+x3^2*(x8-x13)',
    'x0*(x5-x10)-x3*(x8-x13)', 'x16', 'x17', 'x18']


def zero():
    return [{} for _ in P.pairs]


def wedge(i,j,k,l):
    return P.wedge(P.vf(i-1,j-1),P.vf(k-1,l-1))


def rank_certificate(vectors):
    return exact_rank_certificate([P.sparse_column(v) for v in vectors])


def pure_minus():
    basis = [P.badd(P.B[i],reflection(P.B[i]),-1) for i in INDICES]
    assert rank_certificate(basis)['rank_Q'] == 126
    q = P.badd(wedge(1,4,1,5),wedge(2,4,2,5))
    assert P.badd(q,reflection(q)) == zero()
    normals = []
    for row in NORMALS:
        vector = zero()
        for i,c in row.items():
            vector = P.badd(vector,basis[i],c)
        normals.append(vector)
    orbit = [P.lie_derivative(f,q) for f in P.vectors]
    orbit_certificate = rank_certificate(orbit)
    kernel_certificate = rank_certificate(orbit+normals)
    assert orbit_certificate['rank_Q'] == 11
    assert kernel_certificate['rank_Q'] == 30
    assert not any(P.linearized(q,q))
    assert all(not any(P.linearized(q,n)) for n in normals)
    jacobi = [P.linearized(q,v) for v in basis]
    jacobi_certificate = rank_certificate(jacobi)
    linear_rank,project = obstruction_projection([P.sparse_column(v) for v in jacobi])
    assert jacobi_certificate['rank_Q'] == linear_rank == 96
    obstructions = quadratic_obstructions(normals,project)
    assert len(obstructions) == 25
    assert sum(map(len,obstructions)) == 89

    # This actual arc lies in D20 by the cross-annihilation construction.
    # Its normal class has x7=1/2, hence is outside V(A).
    direction = wedge(1,1,1,3)
    assert not any(P.linearized(q,direction))
    assert not any(P.linearized(direction,direction))
    residual = P.badd(direction,normals[7],-Fraction(1,2))
    assert rank_certificate(orbit+[residual])['rank_Q'] == 11

    # q belongs to the closure of the pure rank-six locus.
    rank_six_direction = wedge(3,4,3,5)
    for u,v in combinations_with_replacement([q,rank_six_direction],2):
        assert not any(P.linearized(u,v))
    assert P.bivector_pfaffian(P.badd(q,rank_six_direction))
    return obstructions, {
        'pure_basis_B_indices':INDICES,
        'normal_pure_basis_coefficients':NORMALS,
        'orbit':orbit_certificate,
        'orbit_plus_normals':kernel_certificate,
        'pure_jacobi':jacobi_certificate,
        'quadratic_obstruction_generators':[
            [[list(m),c] for m,c in sorted(f.items())] for f in obstructions],
        'linear_component_generators':['x2','x7','x12','x15'],
        'other_component_graph_generators':GRAPH_GENERATORS,
        'saturation_polynomial':'x0*x3',
        'other_component_free_variables':[0,1,2,3,8,11,13,14,15],
        'D20_arc_normal_coefficients':{'7':'1/2'},
    }


def pure_plus():
    basis = [P.badd(b,reflection(b)) for b in P.B]
    q4 = P.badd(wedge(1,4,2,4),wedge(1,5,2,5))
    q9 = wedge(1,5,2,5)
    q10 = P.badd(q9,wedge(3,5,4,5))
    q11 = wedge(1,1,2,1)
    data = {}
    for name,q,tangent_dim,orbit_dim in [
            ('q4',q4,26,None),('q9',q9,47,9),
            ('q10',q10,26,10),('q11',q11,47,11)]:
        assert P.badd(q,reflection(q),-1) == zero()
        assert not any(P.linearized(q,q))
        jacobi = rank_certificate([P.linearized(q,b) for b in basis])
        assert jacobi['rank_Q'] == 126-tangent_dim
        data[name] = {'pure_jacobi':jacobi,'pure_tangent_dimension':tangent_dim}
        if orbit_dim is not None:
            orbit = rank_certificate([P.lie_derivative(f,q) for f in P.vectors])
            assert orbit['rank_Q'] == orbit_dim
            data[name]['orbit'] = orbit
            for ids in combinations(range(6),4):
                assert not P.polynomial_pfaffian(
                    [[P.entry(q,i,j) for j in ids] for i in ids])
    pencil_checks = []
    for name,q,direction,point,ids,expected in [
        ('q11',q11,wedge(2,3,4,3),[1,2,3,4,5,6],[0,1,2,3],-16),
        ('q10',q10,P.badd(wedge(1,2,3,5),wedge(1,5,3,2)),
         [1,0,0,1,2,3],[0,1,2,4],-32)]:
        assert P.badd(direction,reflection(direction),-1) == zero()
        for u,v in combinations_with_replacement([q,direction],2):
            assert not any(P.linearized(u,v))
        sample = P.badd(q,direction)
        assert not P.bivector_pfaffian(sample)
        value = P.pfaffian([[P.evaluate(P.entry(sample,i,j),point)
                             for j in ids] for i in ids])
        assert value == expected
        pencil_checks.append({'base':name,'parameter':1,'chart_point':point,
                              'pfaffian_indices':ids,'pfaffian_value':value})
    data['rank_four_pencils'] = pencil_checks
    return data


def singular_polynomial(f):
    return '+'.join(str(c)+''.join('*x'+str(i) for i in mon)
                    for mon,c in sorted(f.items())) or '0'


def singular_source(obstructions):
    return ('LIB "elim.lib";\n'
            'ring R=0,('+','.join('x'+str(i) for i in range(19))+'),dp;\n'
            'ideal I='+',\n'.join(map(singular_polynomial,obstructions))+';\n'
            'ideal A=x2,x7,x12,x15;\nideal H=x0*x3;\n'
            'ideal J='+',\n'.join(GRAPH_GENERATORS)+';\n'
            # sat changed return type; sat_with_exp explicitly returns a list.
            'ideal N=sat_with_exp(J,H)[1];\nideal K=intersect(A,N);\n'
            'ideal GI=std(I); ideal GN=std(N); ideal GK=std(K);\n'
            'int ok=(size(reduce(I,GK))==0 && size(reduce(K,GI))==0 '
            '&& dim(GI)==15 && dim(GN)==9 && size(GI)==76 && size(GN)==45);\n'
            'if(ok){"PURE_IDEAL_CERTIFIED dimensions=15,9 bases=76,45";}\n'
            'else{ERROR("pure-sector ideal certificate failed");}\nquit;\n')


def run_singular(executable,source):
    with tempfile.TemporaryDirectory(prefix='gr25-pure-') as temp:
        input_file = Path(temp)/'pure.sing'
        input_file.write_text(source)
        process = subprocess.run([executable,'-q',str(input_file)],
                                 capture_output=True,text=True,check=False)
    output = process.stdout+'\n'+process.stderr
    marker = 'PURE_IDEAL_CERTIFIED dimensions=15,9 bases=76,45'
    # Singular can return zero and continue after ERROR: never trust exit status alone.
    assert process.returncode == 0 and marker in output, output
    assert not re.search(r'^\s*\?',output,re.MULTILINE), output
    return {'field':'Q','identity':'I2 = A intersect (J:(x0*x3)^infinity)',
            'component_dimensions':[15,9],'groebner_basis_sizes':[76,45],
            'both_ideal_containments_verified':True}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--singular',default=shutil.which('Singular'))
    parser.add_argument('--singular-input',type=Path)
    parser.add_argument('--certificate',type=Path,default=DEFAULT_CERTIFICATE)
    parser.add_argument('--write-certificate',action='store_true')
    args = parser.parse_args()
    obstructions,minus = pure_minus()
    plus = pure_plus()
    source = singular_source(obstructions)
    if args.singular_input:
        args.singular_input.write_text(source)
    result = {'version':'2026-12-06 / v0.6','pure_minus':minus,'pure_plus':plus}
    if args.singular:
        result['ideal_decomposition'] = run_singular(args.singular,source)
    else:
        assert not args.write_certificate, '--write-certificate requires Singular'
    # JSON also normalizes integer keys of the sparse normal vectors.
    result = json.loads(json.dumps(result))
    if args.write_certificate:
        args.certificate.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    elif args.certificate.exists():
        expected = json.loads(args.certificate.read_text())
        if not args.singular:
            expected.pop('ideal_decomposition',None)
        assert result == expected, 'The recomputed certificate differs.'
    print('PASS: exact pure-sector ranks, normal slice, obstructions and rank-two pencils')
    if args.singular:
        print('PASS: characteristic-zero pure-sector ideal decomposition (dimensions 15 and 9)')
    else:
        print('NOT RUN: Singular ideal decomposition; only the Python checks were executed')


if __name__ == '__main__':
    main()
