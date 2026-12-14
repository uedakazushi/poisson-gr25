# 第二 E 型十六次元成分の評価ファイバーの次元の違い

2026-12-14 / v0.71

[定理と証明](../papers/sections/fivefold-qstar-e2-five.tex) では、第二 E 型成分の q* 上の評価ファイバーに、[九次元の一成分](fivefold_qstar_e_divisor.md) に加え、八次元成分が少なくとも三つあることを示した。三つとも復元像の H 飽和はこの十六次元成分に稠密である。

三つの平滑因子を除いた正模型では次の五次元成分となる。

| 成分 | 特徴 |
| --- | --- |
| M₀ | x₁₇ = x₅ = 0。三次元二次錐とアフィン平面の積。唯一の六次元成分との通常交叉はアフィン四次元空間 |
| M₋ | x₁₇ 非零開で Euler 倍率を除くと四変数の多項式グラフ |
| M₊ | M₋ の鏡像。x₅ 非零開で同様の表示を持つ |

二標本で全接次元16、正模型接次元5、G と H の軌道次元13と14、族と作用の微分階数16を確認した。G 安定化群の二次元トーラスと [固定部分の分類](fivefold_torus_exhaustion.md) から全成分を同定した。[全候補の排除](fivefold_qstar_e2_exhaustion.md) によりこの三つで尽きる。

[検証器](../scripts/verify_fivefold_qstar_e2_five.py) は正模型の全137式、復元後の Jacobi 恒等式、両標本の微分と安定化 Lie 環を有理数上で検査し、[証明書](../certificates/fivefold_qstar_e2_five.json) と照合する。

    python scripts/verify_fivefold_qstar_e2_five.py
