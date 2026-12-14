# 評価像が Ω₇ の三成分の特殊ファイバーでの交叉

2026-12-14 / v0.73

[主原稿の命題](../papers/sections/fivefold-qstar-u-overlap.tex) で [三つの十六次元成分](fivefold_qstar_unipotent.md) について、評価を $q_*$ に固定し、三つの加法群方向を除いた正模型での通常交叉 $B_i\cap\iota(B_i)$ を求めた。$\iota$ は $g_W$ の引戻しから軌道方向を除いた写像である。$a=x_0,\ e=x_{15},\ r=x_{16}$ とすると、三交叉はいずれも被約である。

| $i$ | 交叉の座標環 | 原点を通る既約成分 |
| --- | --- | --- |
| 1 | $\mathbb C[a,e,r]/(ae,ar)$ | $a=0$ の平面と $e=r=0$ の直線 |
| 2 | $\mathbb C[a,e,r]$ | 三次元アフィン空間 |
| 3 | $\mathbb C[a]$ | 直線 |

両側で $d=\ell=q=s=t=0$ となり、$\iota$ を施す前の側では $(a',e',r')=-\sqrt{-1}(a,r,e)$ となる。この座標の対応まで含めて通常交叉の両射影が定まる。異なる番号を含めた九組の交叉イデアルも原稿に示した。結果は正模型の被約成分どうしの交叉に関するもので、全 Poisson スキームの冪零構造を決定するものではない。

## 再現

    OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_u_overlap.py

[検証器](../scripts/verify_fivefold_qstar_u_overlap.py) は Euler 空間の引戻しと三つの軌道方向を求め、重み一の座標を比較する一次式の階数が十三であることを確かめる。残る三変数では全内在的 Schouten 括弧が消え、高い重みの補正は零となる。[証明書](../certificates/fivefold_qstar_u_overlap.json) は重み一の作用、二つの射影、復元像と九組の交叉イデアルを記録する。
