# 根基族の全同型・接層と二つの全局所交叉

2026-12-07 / v0.29。
証明の正本は `papers/sections/fivefold-rho-strata.tex` の
`thm:fivefold-rho-strata`、`thm:fivefold-rho-resonant-completions`、
`prop:fivefold-rho-negative-component`、`cor:fivefold-eleven-components`。

## 全パラメータの同型と接層

全126 Euler基底で

`q_lambda=−E55/2+E86/2−E88/(4lambda)−E99/2+8E103+lambda E119`, lambda≠0。

全G同型と全H同型はいずれも `mu=lambda` または `mu=1/(4lambda)` と同値。
したがって `k=(2lambda+1)^2/(8lambda)` が族の完全不変量となる。
二つの非零T重み空間を交換する実Sp4行列が反転を実現し、
全正常化群の二係数 `E26` と `E125` の比較が必要性を与える。
lambda≠±1/2の全G/H安定化は Gm/Gm² であり、有限拡大はない。
除外二点の全有限群はここでは決めていないが、軌道次元で他の全値と分離するので、
族の全同型条件そのものには除外値がない。

| k | lambda | 全接次元 | G/H軌道次元 |
| --- | --- | ---: | --- |
| 1 | 1/2 | 28 | 12/12 |
| 0 | −1/2 | 20 | 13/13 |
| −1/8 | −1, −1/4 | 18 | 14/14 |
| 9/8 | 1, 1/4 | 17 | 14/14 |
| 4/3 | 3/2, 1/6 | 17 | 14/14 |
| 上記以外 | 上記八点以外 | 16 | 14/14 |

これは標本表ではなく、全Jacobi線形化をT重みで分割した Q[lambda] Smith標準形からの厳密な全層である。
八例外点の補集合の全点で、全完成環は `C[[14,z,t]]/(t³)`。
既存三次係数 `[eta,E26]` を追加した行列のSmith因子も計算し、
全lambda≠0で像商が非零であることを証明した。
一般点一つの結果を無条件に全族へ流用していない。

## 全局所交叉と新二成分

`p4=q_(3/2)+E70`、`p3=q_1+2E35+E67` とおく。
両直線 `q_(3/2)+v E70`、`q_1+v(2E35+E67)` は全vでPoisson。

- `C^{rho,1}_15=closure(G·p4)`：全15次元成分、一般に滑らか、一般重複度1、G/H軌道15/15。
- `C^{rho,2}_15=closure(G·p3)`：全15次元成分、一般重複度2、G/H軌道15/15。

既存 `C^rho_15` の一般軌道は14/14であり、三成分は相異なる。
二新成分相互の分離には一般重複度1/2も使う。
さらに下記の負共鳴成分を加え、この節の構成では11成分となり、[平方零三重成分](fivefold_negative_point.md) と [二トーラス三成分](fivefold_rho_zero_torus.md) を加えた現在の下界は15、次元 `21,17×2,16×4,15×8`。
全成分の尽性を主張していない。

全境界完成環は、z=lambda−lambda0、vが共鳴法方向として

`q_(3/2): C[[u1,…,u14,z,t,v]]/(zv,tv,t³)`,

`q_1: C[[u1,…,u14,z,t,v]]/(zv,t²v,t³)`。

m=1,2を対応させると primary分解は

`(zv,t^m v,t³)=(v,t³)∩(z,t^m)`。

各点を通る全成分は正確二つ、既存C^rho_15と対応する新成分である。
被約二成分はそれぞれ滑らか15次元、被約交叉は滑らかな14次元G軌道。
二primary成分のスキーム論的交叉は `C[[14,t]]/(t^m)` であり、
m=2の場合の二重構造と被約交叉を区別する。
反転行列によりlambda=1/6,1/4でも同じ結論が成り立つ。

証明は全lambdaを保つ明示有理模型F4/F3による。
全109像方程式が Q(lambda)[t,v] 上で恒等的に零となり、
全残余Jacobi idealが上記monomial idealに一致する。
十四軌道・三法・百九像方向の全微分階数126と形式逆関数定理により、
この模型が全完成環であると証明する。
有限jet、中心固定スキーム、線形閉制限の計算ではない。

q_lambda,p3,p4の全有理中心と一般葉は `notes/fivefold_rho_leaves.md`、
原稿 `thm:fivefold-rho-leaves` と `thm:fivefold-rho-extra-leaves` を参照する。

## 負の共鳴における別の滑らかな15成分

`zeta=E91−3E42+E75/32−E43/16+E73/16`, `p_minus=q_(-1)+zeta`。
直線 q_(-1)+v zeta は全vでPoisson、非零vは一つのG軌道となる。
p_minusでは全接15・G/H軌道15/15なので、
`C^{rho,-}_15=closure(G·p_minus)` は滑らかな一般点を持つ全15成分である。
q_(-1)とq_(-1/4)を含む。[全交叉環](fivefold_negative_crossing.md) により、この二点の全通過成分は正確三つと決定した。

C^{rho,1}_15との分離には、H安定化Lie直線のスカラー成分を1に正規化し、
G成分の跡零五次元行列の特性多項式を比較する。
p_minusでは `x(x²−1)(x²−4)`、p4では `x(x²−1/4)²`。
これはH共役不変量で、両成分に稠密G軌道があるため成分も相異なる。
ほかの成分とは次元・一般軌道・一般重複度で分離する。
四つの15成分の一般重複度は3,1,2,1。
p_minusの全有理中心と一般葉は `notes/fivefold_rho_leaves.md` と
原稿 `thm:fivefold-rho-negative-leaves` を参照する。

## 残る核心

残る特殊値は lambda=±1/2。lambda=−1,−1/4の全完成環は
[負共鳴の全三成分交叉](fivefold_negative_crossing.md) に決定した。
新しい `C^{rho,0}_15` の全二法環は `(x,y)^2`、一般重複度3である
（[平方零三重成分](fivefold_negative_point.md)）。
四つの稠密軌道の全G/H安定化群は [全安定化群](fivefold_rho_stabilizers.md) に決定した。
族の全同型分類と稠密軌道の全安定化を、原点や族の外の境界を含む全軌道分類と同一視しない。

## 再現と検証範囲

```sh
python scripts/verify_fivefold_rho_strata.py
```

`--write` で `certificates/fivefold_rho_strata.json` を再生成する。
SymPy、python-flint、既存の全Euler/Schouten実装を使用し、Singularは不要。
全126方向、全Smith因子、実Sp4作用、正常化群、相対全恒等式、
全像方程式・残余ideal両包含・座標微分を再計算する。
形式逆関数定理と成分の議論は原稿中の数学的証明であり、形式証明器による検証は未実施。
具体族と局所模型の先行性は未確認。
