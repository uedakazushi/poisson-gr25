# 一つの一次中心とアフィン平面のコンパクト化

2026-12-30 / v0.113

[商と重複度](rank_four_quotient.md) ・ [証明と構成](../papers/sections/rank-four-affine.tex)

六様体 $X=\operatorname{Gr}(2,5)$、一般階数四、葉に接する非零大域場がない場合を扱う。
一次中心の元 $\ell\ne0$ に対応する超平面切断を $D$、商曲面 $B$ 上の曲線を $C_0$、その重複度を $e$ とする。$-K_B=IC_0$、$e(I-1)=4-d$ で $d=0,1$ は外積平方の零因子の次数である。

## 商の開部分の決定

**必ず $B\setminus C_0\simeq\mathbb A^2$ である。** 特に商の特異点はすべて $C_0$ 上にある。

* $U=B\setminus C_0$ は類群が零で単元が定数だけのアフィン曲面である。$X\setminus D$ は大セルまたは四次元アフィン二次超曲面上のベクトル束なので単連結である。素因子を点に写さないことと一般ファイバーの幾何学的整性から $U_{\mathrm{reg}}$ も単連結になる。
* $C_0$ の狭義変換と全例外曲線は極小解消の Picard 群の整数基底である。$C_0$ は滑らかな有理曲線で、例外集合は有理曲線の木の和である。この基底を使うと $U$ の正次数有理ホモロジーは全て消え、$U$ 上の各例外集合の交点形式は単模となる。
* $K_B+C_0$ が反豊富なので $U_{\mathrm{reg}}$ の対数小平次元は $-\infty$ である。[Palka, Proposition 3.3(iii)](https://arxiv.org/abs/0806.3110v4) の特異な有理ホモロジー平面の二つの場合は、単連結性と単模性でどちらも除かれる。滑らかな場合は宮西・杉江の定理（[Dubouloz–Kishimoto, Theorem 2](https://arxiv.org/abs/1408.1328v1)）でアフィン直線のファイブレーションがある。類群と単元の条件からアフィン平面を得る。

## 斉次中心の表示

以下では一次中心がちょうど一次元とする。[方向空間の定理](rank_four_directions.md) より $d=0$ である。[Mondal の原始コンパクト化定理](https://arxiv.org/abs/1307.5577v4) を適用する。重み付き射影平面の形で残るのは $e=2,I=3,d=0$、$B=\mathbb P^2$、中心の重み $(1,2,2)$ である。

ほかの場合、中心は正の整数列 $w_0,\ldots,w_n,c=w_{n+1}$（$n\ge1$）による重み付き完全交叉である。
$h_i=\gcd(w_0,\ldots,w_i)$、$\alpha_i=h_{i-1}/h_i$、$h=h_n$ として

$$
\begin{aligned}
 & w_0>w_1,\quad w_1\nmid w_0,\quad h_{n+1}=1,\\
 & w_{i+1}<\alpha_i w_i,\quad \alpha_i w_i=\sum_{j<i}\beta_{ij}w_j,\quad
 \beta_{i0}\ge0,\quad 0\le\beta_{ij}<\alpha_j\ (1\le j<i),\\
 & F=\frac{\sum_{i=1}^n(\alpha_i-1)w_i-w_0}{h}\ge1,\qquad
 c=hF+I-1,\quad \gcd(h,I-1)=1,\quad C_0^2=\frac1{hc}.
\end{aligned}
$$

中心の生成元は $\ell,Y_0,\ldots,Y_{n+1}$、$\deg Y_i=ew_i$ で、全関係は

$$
 Y_i^{\alpha_i}-\theta_i\prod_{j<i}Y_j^{\beta_{ij}}
        =\ell^{e(\alpha_iw_i-w_{i+1})}Y_{i+1}\qquad(1\le i\le n,\ \theta_i\ne0).
$$

たとえば $(w_0,w_1,c)=(3,2,3)$、$e=2,I=3$ では式は $Y_1^3-\theta_1Y_0^2=\ell^6Y_2$ となる。
これは必要条件の例であり、Poisson 構造の実現を意味しない。
同じ $e,I$ の数値条件だけでは $(w_0,w_1)=(2j+1,2)$、$c=2j+1$（$j\ge1$） など重みに無限に多くの可能性が残る。

## 境界での小次数式

定数倍を調整すれば、$D$ 上で生成元は

$$
 Y_i|_D=P^{w_i/h}\ (0\le i\le n),\qquad Y_{n+1}|_D=P^F G,
 \qquad \deg P=eh,\quad \deg G=4-d
$$

となり、$P$ の各素成分は $G$ に含まれる。制限した商 $D\dashrightarrow C_0$ は $G^h/P^{I-1}$ であり、接方向の一形式は $h\,dG-(I-1)G\,d\log P$ となる。これはアフィン座標 $x=Y_0/\ell^{ew_0},y=Y_1/\ell^{ew_1}$ に対し、$dx\wedge dy$ の引戻しの最高極を計算して得る。

$P$ が一次式の冪ならその一次式が切断の錐で中心になり、持ち上げて新たな一次中心が得られる。従って $eh\ge2$ である。[二次中心の持上げ](rank_four_quadratic_lift.md) により、$P$ が被約なら $e=2,h=1$ に限る。滑らかな切断で葉に接する非零大域場がない場合には、[奇数冪の平方の定理](fivefold_quadratic_square.md) から第二型は現れない。

## 逆構成

整数列を固定した後は $\ell,Y_0,Y_1$ から始め、上式で順に定める残りの生成元の正則性、$\ell=0$ の錐上での $Y_0,Y_{n+1}$ の独立性、アフィン平面への写像の支配性と一般ファイバーの幾何学的整性を課す。
$b=e(w_0+w_1-I+1)$ とし $\Theta=\ell^{-b}d\ell\wedge dY_0\wedge dY_1$ が正則で余次元一で消えないことを調べる。
発散零の持上げで $\ell,Y_0,Y_1$ の微分を消すものを線形に解き、外積平方と体積形式の縮約が $\ell^d\Theta$ の非零定数倍であり、非零大域接場を持たないものを残す。
これで全中心が指定した環に一致する。$d=0$ では線形空間全体が Jacobi 式を満たす。
この構成は被覆であり、重みの一様上界、各型の実現、異なる入力が同じ構造を与える場合の整理は別途必要である。
