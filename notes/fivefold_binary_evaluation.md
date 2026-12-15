# 三根型の十四次元成分の評価と双有理分類

2026-12-15 / v0.80

[第零行の三根型](fivefold_binary_quartic.md) の成分 $X=C^{\mathsf Q}_{14}$ の通常の定数交叉は、符号付き Pfaffian による六次超曲面 $Y=V(\Psi)$ である。[原稿](../papers/sections/fivefold-binary-evaluation.tex) では原点評価と表示曲線上の Poisson 構造の両方を調べた。

## 一般評価ファイバーと形式枝

水平二組を交換すると、曲線 $p(t)$ は線形 Poisson 構造に移る。$\sigma=4t-3,\ \kappa=4t-5$ とすれば、符号付き Pfaffian は $(0,0,\sigma e^2/16,0,-3ce/8)$ である。[六次超曲面の切片](fivefold_jump_sextics.md) の二不変量 $U,V$ は、$z=\kappa(2d+e)/(2e)$ を使うと

$$
V+1=\frac{12c}{\sigma(4a+4b+3c)},\qquad U=-\frac{z^2(V+1)}{\sigma}
$$

を満たす。従って $b,c,e,z$ を自由にして $t,d,a$ を復元できる。全直線安定化群による重複を除くと、$\mathbb C(X)$ は $\mathbb C(Y)$ 上で $z^2,l^2/c$ と対称行列の三成分を変数とする純超越拡大になる。

一般評価ファイバーは有理五次元であり、定数点での形式枝数は $\Omega_8$ 上で $p_1^2-4p_0p_2\ne0$ のとき二つ、それ以外で一つとなる。特に $q_*$ で二枝、$Q_{000}$ で一枝を得る。

## 曲線上の全点の双有理型とシンプレクティック葉

$p=4(a+b)/e,\ y=a-\kappa pd/4$ と置くと、座標 $(p,d,y,c,e)$ の非零になり得る括弧は

$$
\{p,d\}=1,\qquad\{y,c\}=3c/2,\qquad\{y,e\}=\sigma e/4
$$

だけである。全 $t$ で可換な有理 Darboux 対が二組存在する。中心は $t$ が有理なら一変数の有理関数体、非有理なら定数体である。双有理 Poisson 同型の必要十分条件は $[6:4t-3]$ が同じ $\mathrm{GL}_2(\mathbb Z)$ 軌道に属することである。

射影五様体上の葉は、根基を含む閉軌道と二つの境界チャートを含めて決定した。$t$ が有理なら全ての葉は局所閉代数的であり、非有理なら一般の葉は五様体に Zariski 稠密である。これらは表示曲線の全点とその共役についての結果であり、飽和の閉包だけに加わる点の幾何は含めていない。

[検証器](../scripts/verify_fivefold_binary_evaluation.py) は Euler 係数から線形表示を復元し、一般評価の有理逆表示、安定化群の作用、関数体の括弧、射影境界への制限と中心元を [証明書](../certificates/fivefold_binary_evaluation.json) に照合する。

    python scripts/verify_fivefold_binary_evaluation.py
