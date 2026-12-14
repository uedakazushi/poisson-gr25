# q* を通る十八次元成分と最高次元形式枝の尽性

2026-12-14 / v0.68

五様体の全 Poisson スキームで **q* を通る十八次元既約成分は二つで尽き、十八次元形式枝も二つで尽きる**。全局所次元が18であることは [五超平面切断](fivefold_qstar_five_section.md) による。

| 成分 | 通常定数交叉 | q* での評価ファイバー次元 | q* での被約成分の完成 |
| --- | --- | ---: | --- |
| [Cᶻ₁₈](fivefold_s_zero_component.md) | 全 W₀ | 9 | 整域、接次元35以上、重複度43 |
| [C^Ω₁₈](fivefold_qstar_omega18.md) | Ω₈ | 10 | 正則、重複度1 |

両枝の一般長は1。全環の重複度は Cᶻ₁₈ の重複度に1を足した値で、[特殊評価の計算](fivefold_z_special_fiber.md) により44である。全次元を合わせた形式枝数は引き続き [52以上](fivefold_qstar_local.md) である。

## 八次元の評価ファイバーを除外する理由

[成分の尽性の証明](../papers/sections/fivefold-qstar-top-exhaustion.tex) では [三つの場合](fivefold_qstar_z_nine.md) の最後を消去する。第三の成分を仮定すると正模型に純五次元の被約台ができ、一次座標への射影は有限となる。[十座標の消滅](fivefold_qstar_slope_two.md) 後、指標の両端に残る座標への二つの射影像をそれぞれ七つのグラフで覆う。左右の組ごとに調べると、五次元の既約部分には一次七個、二次二個しか残らない。

この七個を (a,b,c,d,e,u,v) と置く。トーラス極限と二標本での重複度一から、(u,b) と (v,c) の像はそれぞれ高々一本の直線になる。有限性と次元により、一次座標の像は (a,d,e) の全空間と二直線との直積でなければならない。正模型の二つの関係式から二次座標が決まり、この直積は (a,d,e)=(1,2,3) で両直線の座標が零の標本を含む。そこを通る十八次元成分は C^Ω₁₈ だけであり、矛盾する。

## 定数点への帰結と限界

[完成の証明](../papers/sections/fivefold-qstar-top-branches.tex) では、評価の一般ファイバーの幾何整性と非負次数を使う。両成分はそれぞれの通常定数交叉の全点で完成整域となる。[定数捕捉条件](fivefold_constant_boundary.md) を満たす点を含む W₀ のある開集合では、Ω₈ 上で二枝、その外で一枝が最高次元となる。一般定数点での全環の重複度は33である。

全 W₀ を含む次元18以上の成分は Cᶻ₁₈ だけである。従って一般定数点で全正模型の唯一の五次元成分は [次数33の錐](fivefold_z_general_fiber.md) となり、[一般の射影四切断](fivefold_general_constant_section.md) は全体で33単純点を与える。切断後の十分高い重みの次元も一様に33となる。具体的な重みの最小値は決めていない。

q* を通る十七次元以下の成分の尽性、全環の重複度の正確な値、q* を通らない成分の分類は残る。[判別式零の成分](fivefold_a3b_component.md) は q* を通らない。

[再現手順](../docs/reproduction/fivefold.md)・[検証器](../scripts/verify_fivefold_qstar_top_exhaustion.py)・[証明書](../certificates/fivefold_qstar_top_exhaustion.json)
