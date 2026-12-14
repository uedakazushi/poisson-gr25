# 二つの十七次元成分の評価と交わり

2026-12-14 / v0.68

[核から得た成分](fivefold_kernel_moduli.md) を K、[加法群固定成分](fivefold_affine_moduli.md) を G と略す。ともに被約十七次元大域成分である。[原稿](../papers/sections/fivefold-seventeen-evaluation.tex) は水平評価の判別式 Δ が非零の全域で、境界も含めた両成分の全点を与える。

## 評価に沿うグラフ

原点での ab,ac,bc,ad,ae,bd,be,cd,ce,de の括弧を順に A,B,C,D,E,F,G,H,I,J と書く。Δ=B²−4AC≠0 なら水平評価を (0,1,0) に正規化できる。さらに一次微分が恒等な原点安定化群の三次元因子を除く。残る二つのグラフでは、固定評価ごとに一次部の像は線形空間であり、二次部が一次部から決まる。両者とも三次以上は零となる。

| 成分 | 追加座標 | 関係式 | 一般評価のファイバー次元 | q* 評価のファイバー次元 |
| --- | --- | --- | ---: | ---: |
| K | r,m,v,L | なし | 7 | 7 |
| G | x,y,M,N,L | FM+GN=0 | 7 | 8 |

表の次元は三次元因子込みである。G の評価ファイバーが大きくなる条件は F=G=0 であり、成分自体の特異条件は F=G=M=N=0 となる。両者を区別する。q* では K は平滑、G は平滑十四次元因子と三次元二次錐の積である。各被約成分の完成は整域で、重複度は順に1と2となる。全 Poisson 局所環の [重複度44](fivefold_z_special_fiber.md) には、[最高次元の二枝](fivefold_qstar_top_exhaustion.md) だけが寄与する。

## 通常交叉と極端な四座標

Δ≠0 の範囲で、[C^Ω₁₈](fivefold_qstar_omega18.md) を含む次の三つの通常交叉はいずれも平滑である。L は de 括弧の b 係数である。

| 通常交叉 | グラフ上の方程式 | 次元 |
| --- | --- | ---: |
| K ∩ G | L 以外の追加座標が零 | 14 |
| K ∩ C^Ω₁₈ | F=G=r=m=v=0 | 12 |
| G ∩ C^Ω₁₈ | F=G=0 | 16 |

特に q* 上で三次元因子を除いた G の五次元ファイバーは、全体が C^Ω₁₈ の七次元グラフに含まれる。K の四次元ファイバーと G、C^Ω₁₈、[C^q₁₇](../papers/sections/fivefold-qstar-pencils.tex) の各々との交わりは同じ直線 q*+(L/2)E₂₉ である。従って特殊評価での包含から大域成分間の包含は推定できない。

q*+Eᵢ の i=70,115,67,113 はいずれも両成分の一次部に矛盾する。[トーラス極限](../papers/sections/fivefold-qstar-extremes.tex) を各成分に適用すると、正模型の両ファイバーで x₇=x₁₈=x₅=x₁₇=0 が従う。両グラフを Δ=0 にそのまま延長することや、十七次元成分の尽性はここでは主張しない。

[検証器](../scripts/verify_fivefold_seventeen_evaluation.py) はグラフの Jacobi 恒等式、全126方向への復元、交叉と四点の計算を有理数上で確認する。[証明書](../certificates/fivefold_seventeen_evaluation.json) は両グラフの括弧と Euler 座標も記録する。

```bash
python scripts/verify_fivefold_seventeen_evaluation.py
```
