# 楕円 M 型の葉と中心、退化スキーム

2026-12-15 / v0.96

$2\le k\le N-2,\ N\ge5$ とする。[巡回極限](sixfold_low_complete.md) の楕円型で単元 $q\bmod N$ に対応する M 型を扱う。楕円曲線と次数 $N$、階数 $r\equiv -q\bmod N$ の安定束から得る Feigin–Odesskii 構造は基底変換と非零倍率を許してこの型である。

[基本変換の定理](../papers/sections/sixfold-low-hecke.tex) では階数 $N$、次数 $d=r-N$ の安定束 $E$ と原点 $o$ を用いる。$U\subset E_o$ の方向だけ単純極を許す束を $F_U$ とする。葉はちょうど $F_U$ の同型類である。余法線 Lie 代数は大域自己準同型のスカラーによる商、点の階数は $k(N-k)+1-h^0(\operatorname{End}F_U)$ である。

$g=\gcd(N,q-k)$、$n=N/g$、$m=(d+k)/g$ と置く。一般の $F_U$ は相異なる $g$ 個の安定束の直和になる。各因子の行列式を順序を忘れて並べ、全行列式を固定すると $\mathbb P^{g-1}$ になる。この関数体が有理中心で、一般階数は $k(N-k)+1-g$ となる。

[行列式とその微分](../papers/sections/sixfold-low-determinants.tex) では階数 $n$、次数 $m$ の安定束 $A$ ごとに
$$
D_A(U)=\det(\operatorname{Hom}(E,A)\longrightarrow\operatorname{Hom}(U,A_o))
$$
を取る。両空間の次元は $nk$、Plücker 次数は $n$。これらは $g$ 次元を張り、その比が中心を生成する。基点は $F_U$ の不安定な場所で、余次元 $g$ の被約完全交叉である。一般の基点で二つの安定な直和因子の傾きが $m/n$ に隣接することを利用し、微分の独立性を証明した。

基底 $D_1,\ldots,D_g$ を選ぶと最高非零外冪は定数倍を除き
$$
\sum_i(-1)^{i-1}D_i\,dD_1\wedge\cdots\wedge\widehat{dD_i}\wedge\cdots\wedge dD_g
$$
である。$g>1$ で最高非零外冪の零点に因子がないことから比は正則関数になる。$g=1$ の退化因子は既約かつ被約である。

六様体で $q=2$ のとき五つの一次式が階数二の構造そのものを復元する。$q=1,3,4$ なら一つの五次式が最高外冪を与える。[一般階数が次元に等しい楕円 M 型の一意復元](sixfold_low_leaves.md) ではこの五次式が構造も倍率を除いて定める。一般の五次式からの逆問題は別である。[先行研究との関係](literature.md) も参照。
