"""All-Euler identification of the E theta-zero curve with C^{0,Sp}_{15,2}.

Current v0.45 certificate input, 2026-12-08.  verify() reconstructs the
source from verify_fivefold_e_zero_local.curve(1/5) and the target from
verify_fivefold_zero_global.curves(d)[2].  No build data or pickle is read.
The first pullback uses exact arithmetic in Q(sqrt(21)); the final radical
scaling is checked by the existing full Euler action.
"""
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_zero_global as SP

SP_DIAGONALIZING_MATRIX=[['86515/1148 + 190333*sqrt(21)/11480', '190333*sqrt(21)/23162440 + 1263119/5790610', '0', '-55/912 + 125*sqrt(21)/9576', '55/912 - 365*sqrt(21)/4788'], ['328757*sqrt(21)/12300 + 882453/7175', '1193907/28953050 - 9533953*sqrt(21)/173718300', '0', '-7/72 + 17*sqrt(21)/798', '-29/72 - 23*sqrt(21)/1596'], ['-34859*sqrt(21)/25830 - 801757/137760', '45287*sqrt(21)/416923920 + 167233/277949280', '1', '15845/3227796 - 364435*sqrt(21)/361513152', '20585/25822368 - 76015*sqrt(21)/361513152'], ['92650*sqrt(21)/861 + 711478/1435', '-568522/2895305 + 92650*sqrt(21)/1737183', '0', '-1158125/2958813 + 1778695*sqrt(21)/20711691', '1421305*sqrt(21)/20711691 + 1158125/2958813'], ['1', '1', '0', '1025*sqrt(21)/5917626', '-2068075*sqrt(21)/5917626']]

def sp_conjugacy_data():
    s=S.sqrt(21)
    g=S.Matrix([[S.sympify(v) for v in row] for row in SP_DIAGONALIZING_MATRIX])
    w=S.zeros(5)
    for i,j in enumerate([1,0,2,4,3]):w[j,i]=1
    rho_squared=(-399+209*s)/S.Integer(1797120)
    rho=S.sqrt(rho_squared)
    scalar=-919296*(21+11*s)/S.Integer(190333)
    parameter=(-121+11*s)/S.Integer(200)
    return g,w,rho,scalar,parameter


def quadratic_field_pullback(matrix,row):
    # All 126 coefficients, using exactly the exterior-four Euler action.
    K=S.QQ.algebraic_field(S.sqrt(21));zero=K.zero
    m=[[K.from_sympy(v) for v in r] for r in matrix.tolist()]
    section=[[zero for j in range(9)] for i in range(9)]
    for i,(ii,jj) in enumerate(G.A.C.SECTION_PAIRS):
        for k,(kk,ll) in enumerate(G.A.PLUECKER):
            val=m[ii][kk]*m[jj][ll]-m[ii][ll]*m[jj][kk]
            for j,c in G.A.COORDINATES[k].items():section[i][j]+=c*val
    out={}
    for index,coefficient in row.items():
        terms={():K.from_sympy(S.sympify(coefficient))}
        for i in G.A.C.FOURS[index]:
            nt={}
            for inds,value in terms.items():
                for j,entry in enumerate(section[i]):
                    if not entry or j in inds:continue
                    ni=tuple(sorted(inds+(j,)));sign=(-1)**sum(k>j for k in inds)
                    nt[ni]=nt.get(ni,zero)+sign*value*entry
            terms={ii:c for ii,c in nt.items() if c}
        for inds,value in terms.items():
            i=G.A.FOUR_INDEX[inds];out[i]=out.get(i,zero)+value
    return {i:S.factor(K.to_sympy(c)) for i,c in out.items() if c}


def verify_curve_sp_identification(sample):
    g,w,rho,scalar,parameter=sp_conjugacy_data()
    assert S.simplify(rho**2) != 0 and scalar != 0
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert (g.T*omega*g-omega).applyfunc(S.simplify)==S.zeros(5)
    assert S.simplify(g.det()-1)==0
    assert w.T*omega*w==omega and w.det()==1
    diagonal=S.diag(1,1,rho,1,1)
    assert diagonal.T*omega*diagonal==omega and diagonal.det()==rho
    first=quadratic_field_pullback(g,sample)
    second=G.A.pullback(w,first,S.Integer(1))
    final=G.A.pullback(diagonal,second,rho)
    target=SP.curves(parameter)[2]
    assert all(S.simplify(final.get(i,0)-scalar*S.sympify(target.get(i,0)))==0 for i in range(126))
    return {'source_parameter':'1/5','target_component':'C^{0,Sp}_{15,2}',
        'target_family':'verify_fivefold_zero_global.curves(d)[2]',
        'target_parameter':str(parameter),'scalar':str(scalar),
        'matrix_factors':[G.matrix_encode(m) for m in (g,w,diagonal)],
        'matrix_product_order':'g * w * diag(1,1,rho,1,1)',
        'radical_multiplier_squared':str(S.simplify(rho**2)),
        'first_full_Euler_pullback':G.encode(first),'second_full_Euler_pullback':G.encode(second),
        'target_full_Euler':G.encode(target),
        'all_126_Euler_coordinates_verified':True,
        'all_factors_preserve_omega_and_determinants_verified':True}


def verify():
    """Return the self-contained, JSON-serializable conjugacy certificate."""
    from verify_fivefold_e_zero_local import curve
    return verify_curve_sp_identification(curve(S.Rational(1,5)))


if __name__ == '__main__':
    import json
    print(json.dumps(verify(),ensure_ascii=False,indent=2))
