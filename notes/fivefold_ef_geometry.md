# 五様体の E/F 族と共鳴境界：大域成分・局所環・幾何

2026-12-15 / v0.100。研究全体の入口は [研究方針](../00_research_plan.md)。本ノートは正評価 fiber の三次元族 $D_E,D_F$、対応する二平面族、およびFの負共鳴値から現れる別成分 $C^{E'}_{15}$ の現在の幾何をまとめる。証明の正本は主原稿の [一般族の一次化](../papers/sections/fivefold-ef-linear-family.tex)、[元の二つの大域成分と接層](../papers/sections/fivefold-ef-global.tex)、[E/F二平面の中心と葉](../papers/sections/fivefold-ef-leaves.tex)、[全同型・全群・商体](../papers/sections/fivefold-ef-moduli.tex)、[Jordan・負共鳴の全局所環](../papers/sections/fivefold-f-jordan-local.tex)、[新成分と定数退化](../papers/sections/fivefold-f-minus-component.tex) である。標数零・複素数体上で考え、$G=\operatorname{Aut}(Y_5)$、$H=G\times\mathbb G_m$ とする。

## 1. 現在の結論と根拠

[認証済み223成分](topics/fivefold.md) の次元分布は $21,18\times2,17\times8,16\times17,15\times81,14\times114$。その中でQ000を含むものは正確に171個、全定数A10を含むものは151個である。[E型θ=0](fivefold_e_zero_local.md) と [θ=±1](fivefold_e_resonance.md) の全uの完成環・大域帰属を決定した。[新16二成分](fivefold_e_zero_components.md) の第一成分はQ000と全A10を含まない。新T*型8成分は [専用ノート](fivefold_skew_torus.md)、L/V交叉のL′は [L/V交叉・境界ノート](fivefold_lv_boundary.md) を正本とする。


本ノートで扱う加法群二次元型は、元の二成分 $C^E_{15},C^F_{15}$ と、新しい $C^{E'}_{15}$ の**相異なる三成分**である。三者とも一般階数四、一般長さ一、一般 $G/H$ 軌道次元 $13/14$、一般安定化群の単位成分 $\mathbb G_a^2$ を持つ。E/Fはpencilの非等方・等方性で区別される。EとE′は同じ非等方型だが、全normalizerのEuler係数障害によって別成分と証明した。

元のE/F二成分の構成は、全 Euler 空間内の二つのアフィン平面

\[
\Pi_i(u,v)=\Theta_i+uC_i+vL_i,\qquad i=E,F
\]

の $H$ 飽和の閉包である。各平面の六つの偏極 Jacobi 括弧が恒等的に零であり、指定点で全126方向の接次元15と作用・族の微分階数15が一致する。既知成分との分離は一般安定化群と次元を使い、E/F 相互の分離には下記の埋め込まれた $\mathbb G_a^2$ の等方性を使う。両 $D_i$ の像全体も対応する $C^i_{15}$ に入る。根拠は `thm:fivefold-EF-global-components`、`cor:fivefold-twenty-two-components`。

E′は、$Q(0)=\Pi_F(1,-2)$ を通る実際の有理Poisson曲線 $Q(w)$、$w^2\ne1$ の $H$ 飽和閉包である。$w=1/2$ で全接15、G/H軌道13/14、H軌道と曲線微分の和15を認証し、全成分性を証明した。E二平面との一般H非共役により $C^{E'}_{15}\ne C^E_{15}$ を示し、F負共鳴nodeの第二枝をこの成分へ同定した。根拠は `prop:fivefold-F-minus-not-E`、`thm:fivefold-F-minus-new-component`。

全成分の尽性、または $\overline{H\cdot\Phi(D_i)}=C^i_{15}$ は、この結論に含めない。元の二平面には定数二 cocycle 方向 $uC_i$ が必要である。以下の全群・完全同型条件・中心と葉の結果は元のE/F二平面についてのものであり、E′の全群・完全同型条件・中心と葉は未決である。

## 2. 正評価 fiber の全三次元族を稠密開で一次化する

元の七座標を $(t,s,j,z,\ell,n,k)$ とする。

| 族 | 有理パラメータ | 一次化を証明した開集合 |
|---|---|---|
| E | $(t,s,j,z,\ell,n,k)=(t,s,s-t,z,z-s,t+z-2s,4s)$ | $t\ne0$ |
| F | $t=z=w, s=w\alpha, j=-w\beta, \ell=w\beta, n=w\nu, k=4w\alpha$ | $w\delta\ne0$、すなわち $z(7s-\ell+z)\ne0$ |

F の補助量は

\[
\gamma=\frac{s+\ell-z}{z},\qquad
\delta=\frac{7s-\ell+z}{z},\qquad
\alpha=\frac{\gamma+\delta}{8},\quad
\beta=1+\frac{7\gamma-\delta}{8},\quad
\nu=3-2\beta+\beta^2-2\alpha\beta-3\alpha^2.
\]

交代形式と根基を保つ明示行列 $Q_E,Q_F\in G$ による共役を全 Euler 係数で証明している。行列と Lie 代数の分裂は有理数体上の有理式であり、三つの標本だけの一次化ではない。全十チャート括弧、全 Euler 共役の逆向き、Jacobi 恒等式も記号的に照合する。行列の正本は `eq:fivefold-ef-Q`。

一次 Lie 代数は二次元可換商と三次元可換 ideal の分裂半直積である。E では $q^2=tz\ne0$、F では $\gamma+8\ne0$ のとき、同時固有ベクトルの適切な順序で重み行列は

\[
W_E=\begin{pmatrix}0&2t&2t\\8s&-4q&4q\end{pmatrix},\qquad
W_F=\begin{pmatrix}2w&0&2w\\-4w&w\delta&w(\gamma+4)\end{pmatrix}.
\]

E の対角化には二次拡大が必要となり得るが、一次化と半直積分裂には不要である。F の $\gamma=-8$ は明示した二次 Jordan ブロックを持つ。これは一次化行列が除外する $\delta=0$ と異なる。E の $s=0$ では有限次元 Lie 代数の中心が一次元になり、$s\ne0$ では零である。この中心は有理 Poisson 中心と区別する。根拠は `thm:fivefold-ef-rational-linearization`、`prop:fivefold-ef-split-Lie`。

比較用の三標本も現在の入力として保持する。次の重みは補助検証器の商基底（一次座標a,dの類）であり、上の一般族の商基底とは異なる。

| 七座標 $(t,s,j,z,\ell,n,k)$ | 三つの共同重み | 重みの関係 |
| --- | --- | --- |
| E: $(4,1,-3,3,2,5,4)$ | $(0,24),(72,-24\sqrt3),(72,24\sqrt3)$ | $(-2\sqrt3,-1,1)$ |
| F: $(3,1,-1,3,1,17/3,4)$ | $(54,-36),(0,27),(54,33)$ | $(-1,-23/9,1)$ |
| F: $(1,0,0,1,0,3,0)$ | $(2,-4),(0,1),(2,3)$ | $(-1,-7,1)$ |

各標本の有理群元、可換lift、全Euler係数は [補助証明書](../certificates/fivefold_lv_linear_samples.json) と [補助検証器](../scripts/verify_fivefold_lv_linear_samples.py) から再構成できる。標本の重みは全族の有理一次化とは別に照合する。

## 3. 加法群二次元型を区別する不変量

一次化後の正評価族では、平方零行列の pencil を

\[
N_E=E_{03}-(z/t)E_{14},\quad
N_F=E_{03}-E_{14},\quad M=E_{23}+E_{24}
\]

で取れる。全ての積が零で、$I+aN_i+bM$ が全族を固定する。全 $G$ 軌道階数13の標本と半連続性を併用するため、一般の安定化単位成分は正確に $\mathbb G_a^2$ となる。

この pencil の唯一の階数一の直線から $M$ を復元し、共通核で割った二次元空間に $N$ が与える非退化対称形式を $S$、根基への写像を $r$ と書くと、$rS^{-1}r^T$ の**零・非零**は $G$ 共役不変である。正評価族では E が $(z-t)/z$、F が零となる（E の表示には $tz\ne0$ を仮定）。E の零 locus $t=z$ は元の記法の $n=2\ell$、すなわち $D_E\cap D_F$ に一致する。

大域成分を構成する二平面では、この不変量は E で $-3/16$、F で零である。一般安定化群の共役型が一致しないことから二成分が分離する。単位成分の抽象群がともに $\mathbb G_a^2$ であることだけでは分離できない。根拠は `prop:fivefold-ef-generic-Ga2` と `lem:fivefold-square-zero-pencil-isotropy`。全二平面の安定化単位成分が同じ埋込みのGa²であることを使い、その全normalizerを解くと下記の全群・同型条件を得る。Lie 重みの一致だけから射影五様体の共役を結論しない。

### 同じ非等方pencilでも大域成分は一致しない

曲線 $Q(w)$ の一般単位安定化群は、$\eta=(1-w)/(1+w)$ として

\[
N(w)=E_{03}-\eta^2E_{14},\qquad M=E_{23}+E_{24},\qquad
rS(w)^{-1}r^T=-\frac{4w}{(w-1)^2}
\]

で与えられる。$w\ne0,\pm1$ では非等方的で、埋め込まれたpencilを $U_E$ へ共役できる。しかし、それからPoissonテンソルのE二平面への共役は従わない。

正規化したテンソルにEの全normalizerを作用させ、任意の四shearと二つの連結成分 $\epsilon=\pm1$ を保持すると、全Euler係数の線形結合は

\[
3c_{97}+4c_{83}
=\frac{(97\epsilon-56\sqrt3)(w+1)^2}{4a\rho w^2}\ne0
\]

となる。ここで $a,\rho\ne0$ は群パラメータである。一方、E二平面ではこの線形結合が恒等的に零となる。$(97-56\sqrt3)(97+56\sqrt3)=1$ なので、非零スカラーを含めたH作用でも障害は消えない。一般曲線とE二平面のH飽和が同じ成分に稠密なら、その構成可能な開部分が交わって共役点を持つはずであり、矛盾する。この議論が成分E′とEの分離を与える。単一標本の非共役や抽象的な安定化群の型だけによる推論ではない。正規化行列と全係数は `eq:fivefold-F-minus-E-normalizer-obstruction` および [曲線検証器](../scripts/verify_fivefold_f_minus_component.py) を参照。

### アフィン開の同型から大域同型を判定できない具体例

七座標の点 $p=(2,1,-1,2,1,2,4)\in D_E\cap D_F$ を取る。$Q(2,2,0)$ による大域共役で一次化した後の標準アフィンチャートと、$\Pi_F(0,-5/4)$ の標準チャートは、同じ線形 Lie–Poisson 括弧へ移る。共通の重み行列は

\[
W=\begin{pmatrix}2&0&2\\-3/2&1&1/2\end{pmatrix},\qquad c=0.
\]

一方、全Poisson接次元とG/H軌道次元は、前者が $(19,12,12)$、後者が $(15,13,13)$ である。全Poisson接次元はH作用で不変なので、非零スカラー倍を許しても大域同型ではない。両方の線形座標の行列式 $1/4,-2$ と全126方向の階数を厳密計算した。証明は `prop:fivefold-ef-affine-not-global`、再現は `verify_fivefold_ef_linear_family.py`。したがって重みの一致は、大域の完全同型条件を求める際の十分条件として使えない。

## 4. 元のE/F全アフィン二平面の有理中心と葉

以下の $u,v$ は大域成分を構成する二平面の座標であり、前節の $(t,z,s)$、$(w,\gamma,\delta)$ と混同しない。明示座標 $x_1,x_2,y_1,y_2,y_3$ で

\[
\{x_1,x_2\}=c_i,\qquad
\{x_r,y_j\}=(W_i)_{rj}y_j,\qquad
\{y_j,y_k\}=0
\]

となる。座標変換の正本は `eq:fivefold-E-affine-leaf-coordinates`、`eq:fivefold-F-affine-leaf-coordinates`。

| 族 | 有効範囲 | $c_i$ | $W_i$ | 算術パラメータ |
|---|---|---|---|---|
| E | 全 $u,v\in\mathbb C$ | $3u/4$ | $\begin{pmatrix}0&72&72\\24&-\sqrt3(v+24)&\sqrt3(v+24)\end{pmatrix}$ | $\theta_E=\sqrt3(v+24)/12$ |
| F | 全 $u$、$v\ne-7/4$ | $u$ | $\begin{pmatrix}2&0&2\\-2(v+2)&1&2v+3\end{pmatrix}$ | $\theta_F=4v+7$ |

$U_i=\{y_1y_2y_3\ne0\}\simeq\mathbb A^2\times\mathbb G_m^3$ 上で階数は四である。一般の階数二の重み行列について、全有理中心は整数核 $\ker W\cap\mathbb Z^3$ の単項式で生成される。Hamilton 分布は $\partial_{x_1},\partial_{x_2}$ と重み導分二本で張られるため、定数 $c_i$、従って $u$ は葉の集合を変えない。

- $\theta_i\notin\mathbb Q$ なら全有理中心は $\mathbb C$。$U_i$ を通る全ての葉は $Y_5$ に Zariski 稠密である。
- $\theta_i=m/n\in\mathbb Q$、$(m,n)=1, n>0$ なら中心は $\mathbb C(h_i)$。ここで $h_E=y_3^n/(y_1^m y_2^n)$、$h_F=y_3^n/(y_1^n y_2^m)$。$U_i$ 内の各 $h_i=\lambda\ne0$ は一枚の $\mathbb A^2\times\mathbb G_m^2$ 葉である。
- 有理 Darboux 対は E で $(x_1/(72y_2),y_2)$、F で $(x_1/(2y_1),y_1)$ と取れる。

F の Jordan 値 $v=-7/4$ では別の有理座標 $(x,D,y,w,\zeta)$ で、非零基本括弧が

\[
\{x,D\}=u,\quad\{x,y\}=2y,\quad
\{D,y\}=-y/2,\quad\{D,w\}=w,\quad\{D,\zeta\}=7/8
\]

となる。全有理中心は $\mathbb C$。$yw\ne0$ 上の葉は正則解析関数 $e^{8\zeta/7}/w$ の各非零 fiber であり、解析的に $\mathbb A^3\times\mathbb G_m$ と同型で、Zariski 稠密である。対角形の $\theta_F=0$ への単純な代入で中心を求めてはならない。根拠は `lem:fivefold-affine-weight-centre`、`thm:fivefold-EF-centres-leaves`、`prop:fivefold-F-Jordan-leaves`。

## 5. 元のE/F二平面の有理商と共鳴境界

全 Euler 作用の恒等式

\[
\tau^2g_\tau^*\Pi_i(u,v)=\Pi_i(u/\tau^2,v),\qquad
g_\tau=\operatorname{diag}(\tau,\tau,\tau,\tau^{-1},\tau^{-1})
\]

により、$u\ne0$ では $u=1$ と正規化できる。$H\cdot\Pi_i(1,v)$ が成分に稠密であり、一般軌道次元14なので Rosenlicht の有理商は一次元。その関数体が $\mathbb C(v)$ に埋め込まれることと Lüroth の定理から有理性を得る。さらに全normalizerを使った完全同型条件により、商体の生成元を次のとおり同定した。既知入力の正確な出典は [文献ノート](literature.md) の BGR17、MilneFT2022。

| 族 | 全二平面内のG同型条件 | 全二平面内のH同型条件 | G不変体 / H不変体 |
|---|---|---|---|
| E | $u'=u$、$(v'+24)^2=(v+24)^2$ | $u,u'$の零・非零が一致し、$(v'+24)^2=(v+24)^2$ | $\mathbb C(u,(v+24)^2)$ / $\mathbb C((v+24)^2)$ |
| F | $u'=u$、$v'=v$ | $u,u'$の零・非零が一致し、$v'=v$ | $\mathbb C(u,v)$ / $\mathbb C(v)$ |

全ての有限パラメータと接跳躍値を含む必要十分条件である。E/F相互の同型は存在しない。G商は有理曲面、H商は有理曲線となる。商体は表示族への制限による等式であり、表示族外の全特殊軌道や全域の幾何学的商を分類したものではない。根拠は `thm:fivefold-EF-all-transporters`、`cor:fivefold-EF-complete-isomorphism-conditions`、`cor:fivefold-EF-explicit-rational-quotients`。

全G安定化群はEの$v\ne-24$でGa²、Eの$v=-24$とF全点でGa²×μ2である。Eの有限元は$v\mapsto-v-48$の反射、Fの有限元は全二平面を固定する。いずれもGa²を点ごとに中心化する。$u\ne0$ではH安定化はGと一致し、$u=0$ではGa²をGa²⋊Gmに置き換え、同じ有限直積因子を保持する。Gmは加法二座標へ重み1で作用する。Fの行列代表の平方は−Iだが、射影群での位数は2である。根拠は `cor:fivefold-EF-full-stabilizers`。

元の二成分 $C^E_{15},C^F_{15}$ の very general な構造は中心 $\mathbb C$ と Zariski 稠密な一般葉を持つ。一方、中心が一変数有理関数体になる構造も両成分に Zariski 稠密に存在する。これは $\theta_i\in\mathbb Q$ の可算稠密集合と、その $H$ 飽和による。E′にはこの結論を適用していない。根拠は `cor:fivefold-EF-rational-quotients`。

全126方向の Jacobi 微分を $\mathbb Q[v]$ 上の Smith 標準形で調べると、全有限パラメータの接次元は次で尽くされる。

| 族 | $\theta_i$ | $u=0$ | $u\ne0$ |
|---|---:|---:|---:|
| E | $0$ | 18 | 18 |
| E | $1,-1$ | 17 | 16 |
| F | $-1$ | 17 | 16 |
| F | $0$（Jordan 値） | 16 | 16 |
| F | $1$ | 18 | 17 |
| E,F | 上記以外 | 15 | 15 |

全パラメータで $G$ 軌道次元13、$H$ 軌道次元は $u=0$ で13、$u\ne0$ で14、作用と二平面の微分の和は15次元である。従って接次元15の開は全 Poisson スキームの正則点からなる。根拠は `prop:fivefold-EF-complete-tangent-strata`。

### FのJordan直線の全完成環

全$u$で$v=-7/4$の全完成局所環を

\[
\mathbb C[[s_1,\ldots,s_{14},x,y]]/(xy,y^2)
\]

と決定した。被約部分は正則15次元で、通過する被約成分は$C^F_{15}$だけである。nilradical$(y)$は平方零で、annihilatorは$(x,y)$、支持は滑らかな14次元である。primary分解は$(y)\cap(x,y^2)$、Hilbert–Samuel重複度は1となる。$u\ne0$では支持は局所的に14次元H軌道、$u=0$では13次元軌道に定数cocycle方向を加えたものとなる。

全126方向の二次余核が$(xy,y^2)$であることに加え、実際の族から全残余$I\subset(y)$、Jordan直線上の接階数恒等式から$I\subset y(x,y)$を得る。$y$で割ってNakayamaを用いることで**全ideal**が決まり、有限jetの安定性には依存しない。根拠は `lem:fivefold-divisible-obstruction`、`thm:fivefold-F-Jordan-entire-local`。

### Fの負共鳴nodeと新成分E′

Fの二つの非Jordan共鳴値は、$u\ne0$で全局所次元が共に15である。$u=1,v=-2$では二法の二次障害が$(x_0x_1)$、$v=-3/2$では三法の二次障害が$(18x_0x_1-3x_1x_2+2x_2^2,3x_0x_2-x_2^2)$となる。後者は正則列であり、全局所次元の上界15を与える。既知$C^F_{15}$による下界と一致する。法の全Euler係数をJordan検証器・証明書に保持する。根拠は `prop:fivefold-F-other-resonance-dimension`。

全Euler係数が有理関数である実曲線$Q(w)$は全Jacobi恒等式を満たし、$Q(0)=\Pi_F(1,-2)$、$Q'(0)=4N$となる。$N$はもう一つの法方向である。全110像方向を一意に消去すると、$Q(w)$と既知の$v$方向が二つの形式軸を与えるため、全idealは$(xy)$となる。従って全ての$v=-2,u\ne0$で全完成環は

\[
\mathbb C[[s_1,\ldots,s_{14},x,y]]/(xy)
\]

であり、二つの正則15次元形式枝が14次元で横断的に交わる。その大域帰属は **$C^F_{15}$ と $C^{E'}_{15}$** に確定した。後者を $C^E_{15}$ と取り違えない。曲線の定義は `verify_fivefold_f_minus_component.py` の公開関数 `curve(w)` に一本化し、局所環の検証器もこれをimportする。根拠は `thm:fivefold-F-minus-entire-node`、`thm:fivefold-F-minus-new-component`。$v=-3/2,u\ne0$の全三枝環は [正共鳴](fivefold_f_positive_resonance.md) で決定した。$u=0,v=-2$の全環は [零定数共鳴](fivefold_f_zero_resonance.md) で被約三枝環C[[13,x0..3]]/(x0x2,x0x3,x1x3)と決定した。全大域三成分もF/E′/Vと同定済みである。$u=0,v=-3/2$の全環は [正零点](fivefold_f_positive_zero.md) で五枝F/T*第6/L′/L/F+のGorenstein環と決定した。接18・次元15・重複度6・非CI・埋込素なしで、F+枝上に自由階数1の平方零nilを持つ。

### E′から定数点への退化

$q_*=Q(1/2)$ に対し、交代形式を保ち行列式が$-3/16$の明示有理行列$g(z)$と固定Eulerテンソル$q'$により

\[
\frac{9z}{4096}\,g(z)^*q_*=Q_{000}+zq',\qquad
Q_{000}=E_{125}+E_{105}+E_{106}
\]

が全126係数で成り立つ。$z\ne0$の左辺は$q_*$のH軌道に属し、右辺は$z=0$へ正則に延長するので、$Q_{000}\in C^{E'}_{15}$である。行列・中間の定数テンソル・$q'$は同じ曲線証明書に保持する。元の定数項がrank2であることだけからの退化推論ではなく、チャート並進を含む全群作用の恒等式である。根拠は `prop:fivefold-F-minus-Q000`、`eq:fivefold-F-minus-Q000-degeneration`。全定数空間の包含は別の全評価優越性から[証明済み](fivefold_ef_constants.md)である。

### 元の正評価族の交点の全有限模型

点$p=(2,1,-1,2,1,2,4)\in D_E\cap D_F$は、二平面間の共役点ではない。全接19、G/H軌道12/12を持ち、全完成環は12滑らかな変数と、81変数303式の次数二以下の有限模型の積である。全107像方向のうち負トーラス重みの33方向を同変な形式陰関数定理で消し、法7方向と像74方向を保持する。303式は全954 Jacobi係数式を生成し、一次階数74なので最小形式模型は7変数となる。

二次障害に追加される真正な三次初期式$x_3^2x_4$を認証した。初期部分idealの被約成分は4/3/3次元の三平面であり、全局所次元の上界16を与える。さらに四法を積分する実際の有理Poisson族を構成し、12軌道方向と合わせて階数16を得たため、全局所次元は16と確定した。最高次元形式枝は唯一で正則16次元、全HS重複度は1である。全接19なので全環は正則ではない。最高次元枝は既知Z1と同定済みである（[帰属](fivefold_ef_component.md)）。さらにE/Fに属する正則15次元形式枝を実族から得て、Z1を含む三既知枝の任意の二枝の交叉を同じ正則14次元部分と確定した。閉制限c=d=0の全idealと平方零埋込構造は [低次元枝](fivefold_ef_lower_branches.md) に整理する。さらに全七法idealを決定し、三枝Z1/E/Fの尽性・各成分の単枝性と正則性、共通14次元交叉に支持される唯一の埋込随伴素まで確定した。平方零nilは共通基底上自由階数3、全環のdepthは14である。全環の正本は [全消去と準素分解](fivefold_ef_full_local.md) と [本文](../papers/sections/fivefold-ef-full-local.tex) に置き、有限模型の入力は [交点の模型](fivefold_ef_intersection_local.md) に保持する。

### F正共鳴からの一般に二重な新成分

実曲線q_+(t), t≠1はq_+(0)=Π_F(1,−3/2)を通る。t=1/2を含む非空開上の全完成環はC[[15,y]]/(y²)であり、H飽和は一般Ga²安定化・一般重複度2の新C^{F,+}_15となる。一般被約なE/F/E′および他の既知成分との分離を証明し、この成分までで相異なる25成分を得る。定数評価の優越性から、この成分は全A10を含み、この成分までの全A10包含は18で、T*型8成分とE/E′までを加えると28になる。その後の認証分を合わせた全A10包含は42である。正共鳴t=0の全環はC[[14,U,V,W]]/(UV,W(U+V))であり、第三枝はT*型第6成分である。曲線、全核の恒等式、整除性による全環認識は [F+ノート](fivefold_f_plus_local.md) を参照する。

## 6. 再現と残る範囲

| 内容 | 検証器 | 証明書 |
|---|---|---|
| E/F 全族の一次化・分裂・一般加法群 | [verify_fivefold_ef_linear_family.py](../scripts/verify_fivefold_ef_linear_family.py) | [fivefold_ef_linear_family.json](../certificates/fivefold_ef_linear_family.json) |
| 全二平面の Poisson 性・成分性の階数・等方性 | [verify_fivefold_ef_global.py](../scripts/verify_fivefold_ef_global.py) | [fivefold_ef_global.json](../certificates/fivefold_ef_global.json) |
| 対角形・Jordan 形・座標逆写像・全拡大作用 | [verify_fivefold_ef_leaves.py](../scripts/verify_fivefold_ef_leaves.py) | [fivefold_ef_leaves.json](../certificates/fivefold_ef_leaves.json) |
| 全有限パラメータの接層・軌道階数 | [verify_fivefold_ef_strata.py](../scripts/verify_fivefold_ef_strata.py) | [fivefold_ef_strata.json](../certificates/fivefold_ef_strata.json) |
| 全normalizer・同型・全群・商体 | [verify_fivefold_ef_moduli.py](../scripts/verify_fivefold_ef_moduli.py) | [fivefold_ef_moduli.json](../certificates/fivefold_ef_moduli.json) |
| Jordan・負共鳴の全完成環と正共鳴の二次障害 | [verify_fivefold_f_jordan_local.py](../scripts/verify_fivefold_f_jordan_local.py) | [fivefold_f_jordan_local.json](../certificates/fivefold_f_jordan_local.json) |
| 実曲線・E′成分・全normalizer非共役・Q000退化 | [verify_fivefold_f_minus_component.py](../scripts/verify_fivefold_f_minus_component.py) | [fivefold_f_minus_component.json](../certificates/fivefold_f_minus_component.json) |
| F正共鳴の新二重成分・全A10包含 | [verify_fivefold_f_plus_local.py](../scripts/verify_fivefold_f_plus_local.py) | [fivefold_f_plus_local.json](../certificates/fivefold_f_plus_local.json) |
| 元のE/F交点の全有限模型・四法積分 | [verify_fivefold_ef_intersection_local.py](../scripts/verify_fivefold_ef_intersection_local.py) | [fivefold_ef_intersection_local.json](../certificates/fivefold_ef_intersection_local.json) |

リポジトリ直下で、表の検証器を `python3 scripts/` に続けて一つ指定し実行する。実曲線・新成分・定数退化の通常再計算は次の一行である。

```bash
python3 scripts/verify_fivefold_f_minus_component.py
```

通常実行は保存済み証明書との照合、`--write` は証明書の生成であり、両者を区別する。この曲線検証器は生成・通常照合・独立通常照合を実行済みである。Python、SymPy、python-flintを用い、E′のnormalizer障害では$\mathbb Q(\sqrt3)$上の厳密恒等式を扱う。全Euler恒等式と階数の照合に、本文の開性・既約性・構成可能像・群共役不変量・中心と葉の完全性の証明を併用する。形式証明器による検証ではない。

次の課題は、確定した全局所環と有限模型を区別して進める。

- **解決済みの局所環を入力にする**：元E/F交点は全三枝・全primary構造・nil・depthまで、F正零点は全五枝Gorenstein環まで決定済みである。他の境界点と全正fiberの未分解部分を調べる際には、これらの全環と実族を用いる。
- **全例外層の結果を使う**：Eのθ=0,±1は全uで全局所環と通過成分を決定済みである。[E零固有値](fivefold_e_zero_local.md)・[E非零共鳴](fivefold_e_resonance.md) を入力とし、q*の全相対模型と成分境界の未分解部分へ進む。FのJordan・正負共鳴も全uで解決済みとして用いる。
- **新成分E′とF+**：公開曲線と全Euler群作用を入力に、全有限安定化群、完全G/H同型条件、境界軌道を求める。E′の有理中心・葉は未決。定数交叉は[決定済み](fivefold_ef_constants.md)。F+の全t≠0,1の共通アフィン模型・全有理中心・全アフィン葉・退化スキームと全A10包含は解決済みで、射影境界の葉が残る。元E/F二平面の全群・葉の結果をそのまま移さない。
- **表示族外と全尽性**：元の一次化の除外因子上の構造、射影境界の葉、表示族外の特殊軌道、他成分との交叉、全大域成分の尽性を調べる。包括的な先行性確認も未了である。

標本の共役、全族の開集合上の恒等式、成分への全体包含、二平面の全パラメータ計算、曲線のH飽和による新成分性は、それぞれ上記の異なる根拠による。

F+アフィン模型の正本は [アフィン幾何](fivefold_f_plus_geometry.md)。
