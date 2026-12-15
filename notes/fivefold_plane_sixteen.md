# 正則平面 (32,0) を通る十六次元成分

2026-12-15 / v0.81

[正則平面の表](fivefold_plane_regular.md) の $(32,0)$ で $x_{57}=x_{67}=x_{91}=1$ とした点を $p$ とする。
この軌道の閉包 $A_{32,0}$ を含む既約成分は一つである。
これを $C^{\mathsf A}_{16}$ と書く。[論文該当節](../papers/sections/fivefold-plane-sixteen.tex) に全証明を収録した。

## 全完成環

$p$ の Jacobi 微分の階数は 108、軌道次元は 14 である。
独立な軌道方向を除いた法座標は Euler 列 64, 66, 96, 101 の関係から取り、次数は順に 1, 1, 2, 2 となる。
最初の二係数を $a,b$ とし、後の二係数を

\[
 (2b^2+9ab+9a^2)/6+(c+3d)/4,\qquad
 (-b^2+9ab+9a^2)/3+d
\]

と置く。$x=3a-b,\ y=6a+5b$ とする。
十四個の形式変数を除いた全完成環は $\mathbb C[[x,y,c,d]]/I$、ただし

\[
 I=(cy,c^2,432cd-324d^2-32cx^2-45dxy,dxy^2,
 d^2y,32cx^3+9dx^2y,9d^2x+dx^2y,d^3).
\]

根基は $(c,d)$ であり、さらに $(x,c,d),(y,c,d),(x,y,c,d)$ の三つの埋込素がある。
次数五までで得たイデアルで、残る次数十八までの方程式は全て消える。
係数の最大次数が九なのでこれで全式を尽くす。

## 被約平面と同型

$c=d=0$ の実際の多項式解を $F(a,b)$ とする。
証明書の family は $F(1,t)$ の Euler 係数である。各係数を
$h_i=(6-\langle (3,1,-5),w_i\rangle)/2$ 次に斉次化すれば $F(a,b)$ を復元できる。
この平面の $G$ 飽和は $C^{\mathsf A}_{16}$ の稠密開集合を与える。

|表示点|全接次元|$G,H$ 軌道次元|全 $G$ 安定化群|全 $H$ 安定化群|
|---|---:|---|---|---|
|$p$|18|14, 14|$\mathbb G_a\times\mu_3$|$\mathbb G_a\rtimes\mathbb G_m$|
|$x=0,\ y\ne0$|17|14, 15|$\mathbb G_a$|$\mathbb G_a$|
|$y=0,\ x\ne0$|17|14, 15|$\mathbb G_a$|$\mathbb G_a\rtimes\mu_2$|
|$xy\ne0$|16|14, 15|$\mathbb G_a$|$\mathbb G_a\rtimes\mu_2$|

非零対の $H$ 同型は $[a:b]$ の一致で判定する。
$(a',b')=\kappa(a,b)$ のとき $G$ 同型には $x=0$ なら $\kappa^3=1$、
$x\ne0$ なら $\kappa^6=1$ が必要十分となる。
$(b-3a)(2b+a)\ne0$ では証明書の groups.line の一次族に移る。
このとき $z=(5b+6a)/(2b+a)$ となる。除いた二方向も別に全群を計算した。

## 定数交叉と比較

$F(1,2)$ での評価微分の階数は十であり、通常の定数交叉は全 $W_0$ となる。
特に $q_*$ と $Q_{000}$ を含む。一般 Poisson 階数は四、一般長は一である。
既知の十六次元十成分からは一般軌道次元、安定化群の単位成分、通常の定数交叉で分離する。
定数点での形式枝数は未決である。

## 検証

    python scripts/verify_fivefold_plane_sixteen.py --write
    python scripts/verify_fivefold_plane_sixteen.py

[検証器](../scripts/verify_fivefold_plane_sixteen.py) は SymPy、python-flint と Singular を使う。
[証明書](../certificates/fivefold_plane_sixteen.json) は法基底、低次の独立残差、
被約解、同型判定に用いる正規化した代表、比較係数、評価小行列式を含む。
