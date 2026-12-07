# 根基曲線から出る十五次元成分と三重構造

2026-12-08 / v0.35。
証明の正本は `papers/sections/fivefold-cubic-thickness.tex`、
`thm:fivefold-cubic-thickness` と `prop:fivefold-rho-normal-representation`。

## 全十五次元成分

九線形切断の四重外積を辞書式順に並べた全126 Euler基底を E0,…,E125 とする。

`q_lambda=−E55/2+E86/2−E88/(4lambda)−E99/2+8E103+lambda E119`。

これはlambda≠0で全Jacobi恒等式を満たす。
lambda=2では全接16、G/H軌道14/14、lambda方向を加えた微分階数15。
残る一法方向と二次像補正は

`eta=E19−32E29−E45−2E52−E62−2E77+E93`,
`kappa(lambda)=2048lambda/(2lambda−1)^2`。

`F(lambda,t)=q_lambda+t eta+kappa(lambda)t² E26` は厳密に

`[F,F]/2=kappa(lambda)t³[eta,E26]`

を満たす。全lambda方向を残しており、lambda=2で正則である。
右辺の三次係数は全像110方向の商で非零、係数は±32768/9。
全126方向へ戻す相対形式逆関数定理により、全残余idealの両包含 I=(t³) が従う。

**q2の全完成環は C[[u1,…,u14,z,t]]/(t³)、z=lambda−2。**
唯一の全成分は `C^rho_15=closure(H·q_lambda)`、次元15、一般重複度3、
一般全接16、一般Poisson階数4。
一般G/H軌道14/14、一般G安定化単位成分Gm、H側はGm²。
`notes/fivefold_rho_strata.md` により、全lambda≠0のG/H同型条件は
`mu=lambda` または `mu=1/(4lambda)` と決定した。
lambda≠±1/2では全G/H安定化がGm/Gm²であり、有限拡大はない。
既知の次元16以上の全成分とは次元で分離される。

全完成環の証明では、全族上でt³を法としたPoisson恒等式が I⊂(t³) を与え、
像商で非零の三次係数が逆包含を与える。
三次jetだけから高次厚みを推測していない。
一般重複度は被約台の正則性・唯一性とHilbert–Samuel加法式も併用する。

## 深い根基点の全法表現

以前のrho曲線のt=1の点は、原稿・証明書の実際のSp4行列によってq_(1/2)へ移る。
その全接は28、G/H軌道12/12、H安定化Lie代数はsl2⊕C。
中心一パラメータ部分群は五次元行列diag(s,s,1,s^−1,s^−1)と双ベクトルのs²倍の組。
全126方向の中心重みは−2,…,6、重複度3,8,17,22,26,22,17,8,3。
全16法表現は、Vk=Sym^k(C²)として

`V2(0) ⊕ V3(1) ⊕ 2V2(2) ⊕ V1(3) ⊕ V0(4)`。

中心固定の全17変数Jacobi idealは正確18個の独立二次式で生成され、
q_(1/2)での固定スキームの接次元は5。
実際の三族

`uE55−uE86−u²E88/w+uE99+vE103+wE119`, w≠0

とSL2作用の微分階数5から、固定スキームはこの点で滑らか5次元と証明した。
その法零重み部分は3次元。全Poissonスキームの局所環・自由な因子を決定したものではない。

## 四成分が交わる境界

q_(1/2)は新15成分と既存C17^K、C16^Kの境界である。
追加のC16^(K,28)もこの点を含む。
既存の有理同型公式をr=0,c=1,s=1に延長し、作用パラメータu=(8−v)/(7v)とすると、
v≠0,8でq*はP17(r=0,s=v,c=1)へ移る。
v→0の極限がrho点なので、q*を含む第三成分もrho点を含む。
従って少なくとも四成分が交わる。rho点の全通過成分と全完成環は未決である。

## 全局所分類の残存部分

全局所問題は中心重み零のV2と、正重み13変数を合わせた16法問題へ縮まる。
零重みの全固定模型は滑らかなので、相対模型で正重みの像を逐次消去できる。
中心重みの最大値は6、全Jacobiは最大12までとなるが、
零重みへの依存を保持した全相対idealはまだ展開していない。
lambda=1/2の全局所環を、lambda=2の三重環で代用しない。
族の正確八接跳躍値と一般三重環の全成立域、lambda=1,3/2およびその反転対の
全局所交叉は `notes/fivefold_rho_strata.md` に決定した。
全成分数と各群の一般幾何は [五様体の現行整理](topics/fivefold.md) を参照。二トーラス型三成分は [全四軸環と大域同型](fivefold_rho_zero_torus.md)、平方零三重成分と全中心・葉は [負共鳴点の三重構造](fivefold_negative_point.md) を正本とする。
負共鳴lambda=−1と−1/4の全環は [全三成分交叉](fivefold_negative_crossing.md) で決定済み。lambda=−1/2は全局所次元15で、[被約十形式枝と六大域成分](fivefold_zero_exhaustion.md) を決定した。lambda=1/2は全局所次元17・HS重複度1・唯一17次元成分K17を持ち、低次元枝も含む [全七形式枝・七大域成分](fivefold_one_positive.md) が決定済みである。零基底依存を戻した全相対primary構造と交叉の厚みは未決。

## 再現

```sh
python scripts/verify_fivefold_cubic_thickness.py
```

`--write` は証明書を再生成する。SymPy、python-flint、既存Euler/Schouten計算を使用。
Singularは不要。全Q(lambda)恒等式、全126接・軌道・像補空間、三次像商、
実際の共役、全法表現と中心固定の次元上下界を再計算する。
形式証明器と外部査読は未実施。具体族の先行性は未確認。
