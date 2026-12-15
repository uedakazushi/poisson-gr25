# 六様体の三重外積の核と Yang–Baxter 持上げ

2026-12-15 / v0.87

[一般 Grassmannian での有限射と軌道閉包](sixfold_lc_lifts.md) により、六様体で一般階数六かつ対数的標準な退化因子を持つ場合は、持上げを持つ全解を十四の因子軌道上で決定した。

[非零修正係数の全表示と同型](../papers/sections/sixfold-bd-exhaustion.tex) ではこの有限性を使い、一般点が該当する成分を17個に限った。三角型について [一般長二の成分](sixfold_torus_three.md) がある。

対象を $X=\operatorname{Gr}(2,V)$、$\dim V=5$、$\mathfrak g=\mathfrak{sl}(V)$ とする。
[全証明](../papers/sections/sixfold-lift-obstruction.tex) は
[従来の有限射と $q_{30}$ の非持上げ](sixfold_q30_dimension.md) を出発点に、
任意の正則 Poisson 構造 $\pi$ について持上げ全体を求める。

## 二種類の障害

作用写像を $\rho_p$、Lie 括弧 $b$ のトレース形式による双対を $\delta$ とする。
$\ker\rho_2=\delta\mathfrak g$ に対し

\[
 \ker\rho_3=(\delta\mathfrak g\wedge\mathfrak g)\oplus V_{(3,1,0,0)},
 \qquad 776=552+224.
\]

最初の項は $X$ と双対射影空間 $\mathbb P(V^*)$ の作用写像の共通核である。
従って第二項の消滅は $\pi$ の双対射影が Poisson であることと同値となる。
これが第一障害で、消えてもなお持上げを持たない例がある。
例えば純成分 $\mathcal C_+$ の一般点では双対射影は零だが持上げはない。

以下の mCYBE では修正係数 $\lambda=0$ も許す。CYBE はその零の場合を指す。
$\Omega$ は標準歪対称 $r$ 行列の自己括弧である。
係数の数値は論文の外積と Schouten 括弧の規約による。

## 全解とファイバーを求める手順

1. 任意の代表 $\widetilde r$ から
   $r=\widetilde r+\delta b\widetilde r/5$ として $br=0$ の代表を取る。
   $L_x=\operatorname{ad}x$、$C$ は恒等作用素とする。
   $A=a\wedge b$ に対応する作用素は
   $R_A(Y)=a\,\operatorname{tr}(bY)-b\,\operatorname{tr}(aY)$ である。
2. 対称テンソル $T$ に対して $\Phi(T)=[r,r]$ を解く。
   $\Phi(a\otimes b)=\delta a\wedge b$ である。
   解の存在は第一障害の消滅と同値であり、あれば一意である。
3. 安定化 Lie 代数 $\mathfrak f=\{x:[x,r]=0\}$ を求める。
   $A=r+\delta x$ の持上げ方程式 $[A,A]=\lambda\Omega$ は
   $x\in\mathfrak f$ および
   $T+2L_xR_r-L_x^2=-2\lambda C/3$ に等しい。
   閉点だけなら $\mathfrak f$ をその中心に置き換えてよい。
4. 対称部分で可逆な $D(a\otimes b)=L_a L_b$ を用いると
   $x\otimes x=D^{-1}(T+2L_xR_r)+\lambda C/15$ となる。
   $\pi\ne0$ では $C\notin\operatorname{Sym}^2\mathfrak f$ を使って $\lambda$ を一次以下の式で消去する。
5. 残る線形条件と、全ての積を一次以下の式に直す乗算表を得る。
   単位元と一次座標の線形包で、線形条件および結合子を含み各座標の乗算で安定な最小部分空間を求める。
   商がファイバー座標環である。単位元が零なら持上げは存在しない。
   残る場合は乗算行列の同時固有値から全ての閉点を得る。

## 持上げの個数と長さ

相異なる持上げはアフィン独立で、修正係数は全て同じである。

|場合|相異なる閉点の上限|ファイバーの長さ|
|---|---:|---|
|$\lambda\ne0$|5|閉点数と同じ|
|$\lambda=0,\ \pi\ne0$|5|16 以下|
|$\pi=0$|1|mCYBE は 26、CYBE は 25|

- 非零の $\pi$ において長さ 16 を得るのは $W_\pm$ の二つの非零最高ウェイト軌道だけである。両方の方程式で局所 Hilbert 関数は $(1,12,3)$ となる。
- Belavin–Drinfeld 表示で標準項の係数が $\sigma\ne0$、部分写像が $\tau:D\to\{1,2,3,4\}$ なら、全ての持上げは $5-|D\cup\tau D|$ 個である。元の表示に
  $\delta(2\sigma(\sum_{i=1}^k E_{ii}-kI/5))$ を加え、$k=0,\ldots,4$ から $D\cup\tau D$ を除けばよい。
- 三角型でも $A=\sum_{j=2}^5(I/5-E_{jj})\wedge E_{1j}$ と $A+\delta E_{1j}$ の五点で上限に達する。
  任意の三角型の持上げの差 $\delta h_i$ では $h_i h_j=0$ が全ての対で成立する。
  五つの独立な差があると仮定すると、二行三列行列空間の超平面の二つの場合に帰着し、どちらも線形方程式の階数で排除できる。

## Heisenberg 固定部分

[固定スキームの分解](../papers/sections/heisenberg-classification.tex) の十二個の三次元線形空間の和集合が mCYBE 持上げの存在する軌跡である。
これは安定化 Lie 代数が非零という条件にも一致する。
CYBE 持上げが存在するのはこの十二空間の六対の共通二次元平面の和集合である。
非零点では前者だけなら五被約点、後者なら一点に支えられた長さ五の平方零環となる。
従って四つの FO 成分と Bring 曲線成分の各一般点は mCYBE の像に含まれない。

この判定は Grassmannian 上の全 Poisson 構造のうち、Lie 代数上の方程式から得られるものを区別する。
持上げを持たない成分の大域的な尽性は未決である。

## 検証

    python scripts/verify_sixfold_lift_obstruction.py --write
    python scripts/verify_sixfold_lift_obstruction.py

[検証器](../scripts/verify_sixfold_lift_obstruction.py) は矩形行列の補題に必要な二つの階数比較を有理数上で実行する。
[証明書](../certificates/sixfold_lift_obstruction.json) の行・列の番号は零から数える。
それ以外の結論の証明は論文内にある。
