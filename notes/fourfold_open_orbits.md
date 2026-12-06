# 四様体の追加二成分と一般同型分類

2026-12-07 / v0.19

## 結論と証明の所在

四様体の全Poissonスキームに、相異なる8次元成分を二つ追加した。両者は一般rank4、G=Aut(Y)軌道次元7、G×Gmの開軌道を持つ。既知のT固定部分からの四成分では全点G軌道≤6なので別であり、新二成分はchart多項式次数2/4で区別する。この節で扱う全成分はGaussian16と8次元六つ。さらに [四次三成分](fourfold_quartic_components.md) と [11次元rank2成分](fourfold_residual.md) があり、さらに [新七次元二成分と階数二尽性](fourfold_rank_two_classification.md) を加え、[rank4の10次元成分](fourfold_quartic_ten_component.md) と [二次型の三成分](fourfold_quadratic_classification.md) を含め、研究全体の下界は17である。rank4の尽性は未証明。

主原稿 `sec:fourfold-open-orbits`、成分性は `thm:fourfold-two-open-orbit-components`、一般同型条件は `prop:fourfold-open-orbit-isomorphism`。証明全文は原稿に置く。

## 最小の再開入力

基底・chart・自己同型作用は [内在的四様体](intrinsic_fourfold.md) と同じ。

```
qA = Theta44 + 3 Theta54
R2 = -5 Theta14 + Theta15 + 2 Theta31 + Theta38
R4 = (7/4) Theta14 + Theta15 - (3/4) Theta23 - (1/4) Theta31 + Theta38
E4 = -(27/16) Theta1
beta2(t) = qA + t R2
beta4(t) = qA + t R4 + t^2 E4
```

R4=(3/4)e_Y∧f_Y。二つの全Q[t] Jacobi恒等式を確認した。t=1で全56方向のJacobi rank48、接次元8。全G作用rank7、スカラー方向込みrank8。Lie安定化群は正確Ch_Y。chart原点のPfaffianは−3。

二次と四次の区別はPoisson階数の区別ではない。全G作用がこの開Ga4 chart上でアフィン線形であることから、多項式次数≤2の条件が不変となる。既知四成分のG軌道上限6は、そのT固定族からの飽和像と無限小作用の閉階数条件によって閉包全体に成立する。

一般元はlambda beta_d(1)、lambda≠0をGで動かせば尽くされ、lambdaとmuが同型である必要十分条件はmu=±lambda。hの一次元トーラスSの正規化群には平行移動がない（Ga4の重みは±1,±3）。Weyl反射は(qA,R2,R4,E4)へ(+,−,−,+)、中心Lie重みは(−10,0,0,10)。この比較が一般同型条件の証明であり、接空間の次元差だけから商を推測していない。一般商はC*/±、次元1。全境界軌道は未分類。

## 全成分をparameter化する八変数模型

`P=( (1/2)L_f R2, R2, L_e R2 )`、`M=( -(3/8)f∧h, R4, (3/14)e∧h )` と置く。

- C2は線形Poisson空間 `a0 qA+a P0+b P1+c P2` のGa4平行移動飽和閉包。
- C4は `a0 qA+a M0+b M1+c M2+e E4`、関係 `a0 e=b²+(4/7)ac` の四次元二次錐のGa4平行移動飽和閉包。

両模型とも四パラメータと四平行移動の微分rank8。C2では二次係数からP方向を、一次係数から一般の平行移動を復元する。C4では最高四次係数からeを、三次係数から平行移動を復元できる（E4の平行移動微分rank4）。従って両成分は有理8次元。C4の被約成分のe≠0は正確にA4×A3×Gmである。a=b=c=0のeE4はGaussian成分にも属するため、この開部分を全Poissonスキームの滑らかな開集合と取り違えない。

全相互括弧、二次錐の唯一方程式、微分rank8と復元rank4を新検証器に収録した。Euler座標の全P/M基底は証明書 `rational_parameterizations` にある。31変数模型の六次元素idealを構成するため、この明示模型を正規化して使える。原稿 `prop:fourfold-open-orbit-rational-models` を参照。

## 構成に用いた二次障害の知識

qAの全接空間は、chart多項式次数0の6方向、次数1の12方向、次数2の6方向からなる。全14二次障害は定数6方向を含まない。`intrinsic_fourfold.json` の接基底番号を使うと、次数2の変数はx1,x3,x6,x7,x8,x16である。有理数上の補助計算では、その純二次障害8式の被約台は

```
(4x1+7x6, 4x3+x8, 7x7+x16)
    と
(2x1-x6, x3-2x8, x7+x16)
```

という二つの3次元線形部分の和となった（Singularによる計算的確認）。上の二族はそれぞれx8=1、他の自由二変数0の方向から得られる。これは族を発見するための補助計算であり、全高次idealの分解としては使用しない。保存した検証器と成分証明はこの二次障害分解に依存せず、表示した族から直接再現できる。

## 次の課題

[qB一点の全有限模型](fourfold_rank_two_local.md)で、Gaussian14次元枝を除いた全枝を調べる。本節の二成分と既知T固定四成分は、それぞれ模型内で6次元の最小素idealに対応するはずであり、その明示化と残余idealの消滅判定を優先する。qAを通る全成分が上の二つだけという主張はまだない。

## 再現・確実性

```bash
python3 scripts/verify_fourfold_open_orbits.py
```

`--write-certificate` は証明書の再生成時だけ使う。SymPy・python-flintを既存Euler/Schouten実装経由で使用する。全族のJacobi、全56方向の線形化、全G作用、反射・中心重みをQ上で毎回再計算する。生成と通常再検証は実行済み。本文の証明、正確計算、組版、GitHub反映は別々に確認する。形式証明器・外部査読・包括的な新規性確認は未実施。
