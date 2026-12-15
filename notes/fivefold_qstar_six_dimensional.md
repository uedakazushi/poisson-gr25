# q* 上の評価ファイバーが九次元以上の全成分と形式枝

2026-12-15 / v0.100

標準チャート原点 o での評価を q* に固定する。**この条件を課しても次元が九以上残る大域既約成分は正確に九個、全完成環の形式枝は十三個**である。各大域成分は被約構造で取る。下表の最右列はファイバーの被約台の全既約成分を次元の列で表す。形式枝の数は各行の大域成分一個あたりの値である。

| 大域成分 | 通常の定数交叉 | q* での形式枝数 | 評価固定後の各次元 |
| --- | --- | ---: | --- |
| [C^Ω₁₈](fivefold_qstar_dim18_fiber.md) | Ω₈ | 1 | 10 |
| [Cᶻ₁₈](fivefold_z_special_fiber.md) | W₀ | 1 | 9, 8 |
| [Cᵠ₁₇](fivefold_qstar_p113_graph.md) | Ω₈ | 1 | 9, 9, 9, 9 |
| [Cⁿ₁₇](fivefold_qstar_fifth.md) | Θ₈ | 2 | 9, 9 |
| [第一 E 型十六次元成分](fivefold_qstar_thirteen.md) | Ξ₆ | 1 | 10 |
| [第二 E 型十六次元成分](fivefold_qstar_e2_exhaustion.md) | Ω₈ | 1 | 9, 8, 8, 8 |
| [C^{U,i}₁₆ の三つ](fivefold_qstar_unipotent.md) | Ω₇ | 2 | 9, 9 |

## 網羅性の証明

[大域成分の定理](../papers/sections/fivefold-qstar-six-dimensional.tex) では、評価を固定したファイバーから三次元の加法群を分離する。残る正模型において [七次元成分二個](fivefold_qstar_max_fiber.md) と [六次元成分十三個](fivefold_qstar_thirteen.md) が尽くされている。各六次元部分の復元像の H 飽和と軌道微分を使うと、十五次元以下の大域成分にはこの次元のファイバーは現れない。

六次元部分が七次元成分の中の因子となる場合もある。二つの E 型十六次元成分は [Π_E(0,−24) の局所環](fivefold_e_zero_local.md) で十五次元の交叉を持ち、その評価は Ξ₆ の開軌道に達する。従ってこの交叉は q* 上に九次元部分を与える。逆に B_E 内の任意の因子に五本の一次条件を課すと、法31で別の十六次元成分が通り得るのは一つの射影点だけである。素元と十六切断による長さ二を既知の二成分が使い切る。交叉の方程式は [垂直微分の行列式](fivefold_qstar_e_divisor.md) で求まる。

[形式枝の定理](../papers/sections/fivefold-qstar-large-branches.tex) では [Cᵠ₁₇](fivefold_qstar_q17_general.md) と [第二 E 型](fivefold_qstar_e2_general.md) の一般評価の幾何整性を使う。二枝に分かれる四成分では、定数形式枝の接空間の交わりが六次元であるのに対し、各評価固定成分での軌道微分は評価への射影が一般に七次元以上になる。これが二つの評価固定成分を別の形式枝へ振り分ける。

[全体の集計](topics/fivefold.md) では q* 通過大域成分数205、形式枝数256はいずれも下界である。評価固定後に八次元以下となる他の成分、q* を含まない成分の尽性は未決である。

## 再現

[評価と十六切断の検証器](../scripts/verify_fivefold_qstar_six_dimensional.py) は有理数上での評価と、法31の重み付き射影直線上の全微分、例外点の切断長を [証明書](../certificates/fivefold_qstar_six_dimensional.json) と照合する。全成分数と形式枝数は原稿で証明する。

    python scripts/verify_fivefold_qstar_six_dimensional.py
