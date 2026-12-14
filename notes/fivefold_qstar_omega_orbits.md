# 七次元成分 B_Ω の軌道次元と第二 E 型成分

2026-12-14 / v0.71

[命題と証明](../papers/sections/fivefold-qstar-omega-orbits.tex) により、**B_Ω と第二 E 型成分の正模型の交叉は次元四** である。[B_E 内の交叉](fivefold_qstar_e_divisor.md) に x₆ = x₁₉ = y₂ = 0 を課すと、B_Ω 内に四次元部分が得られる。従って第二 E 型成分の特殊評価ファイバーで調べるべき五次元の正模型成分が、丸ごと B_Ω に含まれることはない。

[七次元成分 B_Ω](fivefold_qstar_omega18.md) の自由変数を (a,b,c,d,e,u,v) = (x₀,x₁,x₂,x₃,x₉,x₁₅,x₁₆) とする。復元像の G 軌道次元が十三以下となる閉部分のうち、五次元以上の既約成分は次の二つで尽きる。

| 条件 | 正則性を検査した標本 | 全 Jacobi 微分の階数 |
| --- | --- | ---: |
| u = v = 0 | (1,2,3,4,5,0,0) | 108 |
| b = u, c = −v | (1,1,−3,2,3,1,3) | 108 |

両方とも五次元で、一般 G 軌道次元は十三である。標本での全接次元は十八であり、各標本を通る成分は C^Ω₁₈ に限られる。[第二 E 型成分](fivefold_e_zero_components.md) は全点で G 軌道次元が十三以下なので、五次元以上であればこの表のいずれかを含む必要があり、標本の正則性に反する。

[検証器](../scripts/verify_fivefold_qstar_omega_orbits.py) は十五列の G 軌道微分の九つの定数ピボット、残る六列の九行の多項式、両平面上の全行の一般階数、標本の全 Jacobi 微分を有理数上で調べ、[証明書](../certificates/fivefold_qstar_omega_orbits.json) と照合する。

    python scripts/verify_fivefold_qstar_omega_orbits.py
