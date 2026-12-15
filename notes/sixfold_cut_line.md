# 固定平面からの延長と第四軸を持つ六様体成分

2026-12-15 / v0.101

[原稿と証明](../papers/sections/sixfold-cut-line.tex) では、
五様体上の次の九つの軌道に対する全 Poisson 延長スキームを求める。
$\ell=p_{03}+p_{14}$ とし、補正は Euler 延長 $s_L\beta$ との差である。

| 固定平面 | 代表 | 補正 |
| --- | --- | --- |
| 8、13 | [五点](../papers/sections/fivefold-fixed-planes.tex) | 全て延長不能 |
| 15 | [P](../papers/sections/fivefold-fixed-short-root.tex) | $-K_{03}-K_{14}-K_{22}$ |
| 15 | [Q](../papers/sections/fivefold-fixed-short-root.tex) | $-3(K_{03}+K_{14})/2$ |
| 17 | [P](../papers/sections/fivefold-fixed-113.tex) | $(-3+\varepsilon)K_{13}$、$\varepsilon^2=0$ |
| 19 | [四次式零の代表](../papers/sections/fivefold-fixed-111-zero.tex) | 延長不能 |

三つの延長はいずれも一般階数四で、最高外冪は二重点でも零となる。
第15平面からの二点には非零標準極限があり、
[既知の二十四次元成分](../papers/sections/sixfold-cyclic-all.tex) の正則点となる。

## 階数四の延長から階数六の成分へ

第17平面の延長の台 $x$ を通る成分は一つである。
零錐の二十四次元成分で、一般点の安定化群は第四軸のトーラスと
一つの加法群の直積である。原稿の直線 $p_a$ が倍率と自己同型を除く
一般のパラメータを与え、異なる一般の $a$ は同型にならない。

$a\ne0$ の反標準退化因子は

$$
3Z(p_{24})+Z(p_{04}^2+2(a-1)p_{24}p_{34})
$$

である。$a\ne0,1$ では対角変換でこの因子を一定に保てる。
従って退化因子を固定しても非同型な構造が少なくとも一次元残る。
また $a\ne0$ では滑らかな超平面は Poisson 部分多様体にならない。
特殊点での延長を手掛かりに、一般点が同じ方法では得られない成分を検出した。

## 非被約構造

$x$ で倍率込みの軌道方向を除いた接次元は四である。
その全てを第四軸の固定切片で計算できる。
三次までの障害と直線上での線形化の階数により、完成局所環のイデアルを決定した。
二十三個の滑らかな変数を除くと、直線の形式環上の加群として

$$
\mathbb C[[a]]^3\oplus(\mathbb C[[a]]/(a))^4
$$

となる。一般横断環は長さ三で極大イデアルの二乗が消える。
[第18平面の二重延長](sixfold_cut_fixed.md) では一般階数四、一般横断長二であり、
延長ファイバーの長さが同じでも周囲の階数と重複度は異なる。

## 再検算

リポジトリ直下で `python scripts/verify_sixfold_cut_line.py` を実行する。
SymPy と python-flint を用いる。
[検証器](../scripts/verify_sixfold_cut_line.py) は
[証明書](../certificates/sixfold_cut_line.json) と全データの一致を検査する。
全て標数零であり、直線上の階数上界は次数五十一以下の小行列式を
五十二点で検査することで証明する。
