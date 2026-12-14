# 三重根の二つの七次元アフィン軌道と全Poisson環

2026-12-14 / v0.66

[三重根型のアフィン成分](fourfold_affine_cube_membership.md) の二つの垂直七次元成分の稠密軌道を調べた。各標本について、[専用原稿](../papers/sections/fourfold-affine-cube-crossings.tex) で全56方向を含む完成環、全通過成分、交叉、準素分解を決定した。境界のさらに低い次元の軌道への延長は未決である。

- q₋ = −5Θ₃₄/6 − Θ₅₁/6 − Θ₅₂/3 + Θ₄₂ は a = −5/6 に対応する。
- q₊ = 2Θ₃₄/3 − Θ₅₁/6 − Θ₅₂/3 + Θ₄₅ は a = 2/3 に対応する。

## 三成分の交叉

両方で [三次最高項の二成分](fourfold_cubic_boundary.md) A = C3_8,a と B = C3_8,b が通る。以下の C を加えた三つが各点を通る全成分で、各被約成分はその点で正則である。

| 点 | 第三の成分 C | 全接次元 | 全局所次元 | 重複度 | 深さ | 冪零根基の冪零指数 |
|---|---|---:|---:|---:|---:|---:|
| q₋ | [二次八次元成分 Z8](fourfold_zero_branch_membership.md) | 12 | 8 | 7 | 7 | 5 |
| q₊ | [四次九次元成分 E9](fourfold_cubic_classification.md) | 13 | 9 | 1 | 7 | 6 |

q₋ では三組の通常交叉はすべて軌道七変数を除いて長さ2の双対数環となる。三枝の一般長は A, B, C の順に 1, 1, 5 である。q₊ では A と B、A と C の通常交叉はともに正則七次元で、B と C の通常交叉は軌道七変数を除いて双対数環となる。q₊ で全環の重複度が1となるのは、九次元の枝が E9 一つで一般に正則であることによる。低次元枝も埋込部分もある。

## 埋込部分と再現

軌道七方向を除き、重みを正にした法核の座標を q₋ で五つ、q₊ で六つ取る。正重みの一意な同変消去により、全法環を有限個の多項式で表示できる。原点に支持される最大の有限長部分は q₋ で長さ110、q₊ で長さ267、冪零指数はともに4である。q₊ ではこのほか E9 内の曲線に沿って一般長3の埋込部分がある。この曲線の原点以外は [E9 の三次境界](fourfold_cubic_boundary.md) の p₋₂ の H 軌道に入る。原稿の `prop:fourfold-affine-cube-primary` で両方の全準素分解を飽和と素イデアルの冪で記述した。

リポジトリ直下から [検証器](../scripts/verify_fourfold_affine_cube_crossings.py) を実行し、[証明書](../certificates/fourfold_affine_cube_crossings.json) と照合する。

```sh
python scripts/verify_fourfold_affine_cube_crossings.py --singular /path/to/Singular
```

Singular が PATH にあればオプションは省略できる。証明書の生成時だけ `--write` を付ける。SymPy、python-flint と Singular を用い、Euler作用、全128式の正重み消去と再代入、グラフ、飽和、先頭単項式と全重みの Hilbert 級数、冪の包含と非包含、各枝の標本の全階数を有理数上で計算する。大域成分の同定と補完後の準素性には原稿の証明も用いる。
