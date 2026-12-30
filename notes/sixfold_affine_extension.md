# 非可換二次元 Lie 代数の第二の延長

2026-12-30 / v0.109

[証明](../papers/sections/sixfold-affine-extension.tex) ・ [五様体の分類と行の記号](fivefold_affine_pairs.md) ・ [六様体の成分表](topics/sixfold.md)

## 一般の Gr(2,N) での構成

交代形式 $\ell$、対称テンソル $Q$、行列 $T$ が
$T^t\ell+\ell T=0$、$TQ+QT^t=\lambda Q$ を満たすとし、$N=Q\ell$ と置く。
$K=\mu(Q,\ell)$ とすると

$$
\Pi_0=\rho(T)\wedge\rho(N),\qquad
\Pi_+=\Pi_0+\lambda K
$$

は同じ超平面切断上で一致する Poisson 構造である。二列 $x,y$ の空間で、
定数双ベクトル $\Theta=\sum Q_{ij}\partial_{x_i}\wedge\partial_{y_j}$ に
$l=x^t\ell y$ を掛けたものが $K$ を与え、$\Theta$ に対する $l$ の Hamilton 場が
$N$ の作用場になる。自己括弧の半分が $s(\lambda-s)\rho(N)\wedge K$ となるので、
$s=0,\lambda$ が解となる。

## 五様体からの全延長と六様体の成分

[五様体の表](fivefold_affine_pairs.md) で $\lambda=2$、$Q$ の根基対角項を零に取る。
A、B、C、D、F、G の各行の一般点で全延長は上の二点を台とする。
G 行の第一延長だけ長さ二、他は全て被約である。
第一延長の一般階数は二、第二延長は A で四、他で六なので、切断を忘れても区別できる。
D、F の第一延長は [二ブロックの外積成分](sixfold_affine_pairs.md) を支配する。

第二延長のうち次の三つの飽和閉包が、一般階数六の相異なる二十三次元混合既約成分となる。
全て零錐に含まれ、一般の安定化群の単位成分は加法群と一次元トーラスの直積である。

| 行 | 成分 | 一般長 | 軌道、パラメータ追加、全接、Jacobi 微分の次元または階数 |
| --- | --- | ---: | --- |
| D | $C^{\mathrm{ext}}_{4,1}$ | 1 | 22,23,23,229 |
| F | $C^{\mathrm{ext}}_{3,2}$ | 1 | 22,23,23,229 |
| C | $C^{\mathrm{ext}}_{2,2,1}$ | 2 | 22,23,24,228 |

C では全パラメータに沿って追加の法方向があり、その自己括弧を Jacobi 微分の像に加えると階数が一増える。この成分の一般点での横断環は双対数環である。

B 行の第二延長では全接次元25であり、軌道に二変数五次の変形を加えて全接空間を張る。
この変形の一点は一般階数六の狭義半安定点で、別の一点は安定化群が有限である。
従ってこの成分は [既知の二十五次元成分](sixfold_axis_regular.md) に一致する。

## 再現

~~~sh
python3 scripts/verify_fivefold_affine_pairs.py
python3 scripts/verify_sixfold_affine_extension.py
~~~

全延長では [一次条件](../papers/sections/sixfold-cut-criterion.tex) により二変数または三変数に絞り、Jacobi 恒等式の各係数を有理数上で判定する。三成分の検証は六様体の全252方向による。B 行の変形は初期二方向から整列した独立列を用いて構成し、全十次まで検査する。
