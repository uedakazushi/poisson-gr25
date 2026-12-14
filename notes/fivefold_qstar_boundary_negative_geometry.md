# 非正境界面からの新しいGa型十五次元成分

2026-12-14 / v0.66

証明の正本は主原稿 `sec:fivefold-qstar-boundary-negative-geometry`、中心定理は `thm:fivefold-boundary-negative-new-component`。

## 確定した結果

新しい全十五次元既約成分 **C15^(q,−)** を認証した。これは零・負の全sliceに現れる被約面のH飽和であり、既知成分の別の形式枝ではない。

- 一般Poisson階数4、一般G/H軌道次元14/14。
- 一般G安定化群の単位成分はGa。代表族のLie核は `e03`、rank1・平方零である。全有限部分は未決。
- `b*,p_a,p_o,q*` を含む。三つの明示収縮・共役を全126Euler係数で再検証した。
- 通常の定数交叉は正確W0。固定標本Q_−(2,1)一つのH軌道閉包が全W0を含み、Q000も含む。
- S型も含む認証済み53成分のうち、Q000通過47・全W0包含42が正確である。一般階数四の52成分中51成分がq*を通る。[五様体の現行整理](topics/fivefold.md) と主原稿の `cor:fivefold-fiftythree-components` を参照する。
- b*における本成分の完成全体は明示した一つの正則15次元形式枝に一致する。[全六枝の尽性](fivefold_s45_boundary.md) により、b*の全通過成分は正確六つである。p_a,p_oの通過大域成分と被約形式枝は[正確七つ](fivefold_pa_rays.md)である。

## 小さい代表族と成分性

`(a+1)(3a−1)≠0` 上で代表族は

```text
Q_−(a,c)=(1+3a)E85−E103
 −2(3a+1)c/[3(a+1)²(3a−1)] E105
 +c/[3(a+1)] E106+c/(3a−1) E108
 +c²/[3(a+1)(3a−1)] E110
 +E115+aE116+(1−2a)E118+cE120−E121.
```

`Q_−(0,0)=b*`。九法座標は厳密に `x6=a,x7=−2a,x8=c`、他は零で、群補正を必要としない。選択像補空間だけに有理補正が入る。

固定Rトーラスに対し `s² R(s)^* Q_−(a,c)=Q_−(a,c/s)`。したがってc≠0をc=1に標準化できる。全a族のG核にe03があり、H核にはスカラー成分1を持つ第二の明示有理ベクトルがある。両恒等式をQ(a)上で全Euler係数について確認した。

(a,c)=(2,1)では全T/G/H=18/14/14、H作用とa微分の和はrank15で、選択minorは−6912。このためH飽和の既約閉包は次元15。b*における全Poisson局所次元15が既証明なので、この閉包は真正の全成分となる。

分離の認証に用いる25個の15成分の一般型をすべて照合した。14/14はrho三重成分1個だけで、そのG核は半単純なGmである。残りは15/15が4個、14/15がL/V/L′の3個、13/14がT/Sp・E/F/E′/F+・T*の17個。新成分の冪零Ga型はこれら全てと異なる。比較対象のほかの13成分は次元が異なる。現在の認証済み全53成分との分離は、主原稿の `cor:fivefold-fiftythree-components` に集約する。Lie型の一致から帰属を推論したのではなく、一般型の不一致で列挙した候補を排除している。

## 通常の定数交叉

固定標本Q_−(2,1)のチャート点(1,2,3,4,5)で、七線形等方方向と五評価微分から作る10×12行列はrank10。零始まり列(0,1,2,3,4,5,6,8,9,10)の小行列式は `757256192/22143375`。族の微分は不要である。

既存の定数評価優越・収縮補題により、一つのH軌道閉包が全W0を含む。新成分は被約閉集合なのでidealがI(W0)に包含され、通常のscheme交叉もW0そのものとなる。これは閉切片の厚みの主張ではない。証明は `prop:fivefold-boundary-negative-constant-intersection`。

## 全sliceとの関係と未解決点

[全非正slice](fivefold_qstar_boundary_zero.md) の `g=2x6+x7=0` 被約面が本成分の正則形式枝に当たる。`(c g²,h g³)` に見える二重構造・埋込素から、この全大域成分の一般重複度は推定しない。

二つの正15形式枝と比較すると、トーラス型正枝とは零固定直線に沿う14次元交叉、Sp1正枝とは軌道13次元交叉になる。`thm:fivefold-bstar-six-branches-exhaustive` により各大域成分の完成全体が対応する枝に一致するため、これらは全大域成分の完成全体の交叉でもある。全十五対の交叉は `cor:fivefold-bstar-all-pair-intersections` を参照する。

[全一般完成環](fivefold_qstar_negative_local.md)は、a=2を含む非空開で正則15基底上自由階数10、全接18、CM型3、nil四乗零と決定した。全126方向の相対消去で零重みの実パラメータも保持する。a=0,c≠0の全接錐と被約二枝は [負軸の全局所解析](fivefold_s45_boundary.md) で確定した。原点での [b* の全準素分解](fivefold_bstar_cone.md)も決定した。残る優先課題は表示族の全同型と全群、その他の特殊層である。一般開を全パラメータへ延長しない。二次ideal `(x2(105x0+2x3),x1x2,x2²)` の被約3平面は全初期台ではなく、高次によって一般の被約一法方向へ切られる。

## 再現と確認範囲

```sh
python scripts/verify_fivefold_qstar_boundary_negative_geometry.py --write
python scripts/verify_fivefold_qstar_boundary_negative_geometry.py
```

依存は既存のEuler/Schoutenと群作用、SymPy、python-flint。全族・安定化の恒等式、全標本階数、rank4の非零minor、全九法射影・収縮・全定数評価の優越minorを再計算する。必要な入力と既知25成分の証明箇所は [証明書](../certificates/fivefold_qstar_boundary_negative_geometry.json) に収録する。全一般環は別検証器・別節で決定したが、全特殊層の局所環と包括的な新規性調査は未完了である。
