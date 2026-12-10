# 新14二成分の全安定化群とスカラー商

2026-12-10 / v0.52

対象は [新14二成分](fivefold_qstar_open_fourteen.md) の稠密H軌道代表 `r1,r2`。
証明の正本は主原稿の `thm:fivefold-fourteen-full-groups` と
`cor:fivefold-fourteen-scalar-moduli`。
境界点p_aの [既存の全群](fivefold_qstar_open_groups.md) とは別の結果である。

## 確定した結果

| 対象 | 全G安定化群 | 全H安定化群 | 有限元のPoisson倍率 | G同型な非零スカラー倍 |
| --- | --- | --- | --- | --- |
| C14^(q,1)の稠密軌道 | Ga²×μ2 | Ga²×μ2 | 1 | s′=s |
| C14^(q,2)の稠密軌道 | Ga² | Ga²⋊μ2 | −1 | s′=±s |

第一の有限元はGa²を中心化する。第二の有限元はLie基底について
`A2 → A2, B2 → 3A2/8−B2` と作用し、`(A2,B2−3A2/16)` では反射 `(+,−)` となる。
両有限代表の平方は単位行列。全G商体はそれぞれ `C(s)`、`C(s²)`、全H商体はともにC。
これは稠密H軌道上の分類で、軌道閉包の全境界を尽くしたものではない。
両点の一次元法接空間 `T_r Pois / T_r(Hr)` に対する全H安定化群の作用は自明である。
有限元については全Euler係数から商空間での係数1を確認し、Ga²には非自明な文字がないことを使う。
法接表現の情報だけから粗商の全形式環を決定しない。

## 全群の尽性に必要な入力

全安定化Lieは既存の二次元平方零pencilであり、G/Hとも単位成分はGa²。
全normalizerは共通核 `K=<e0,e4,e2>` と根基 `<e2>` を保つ。
水平pencilのtrace直交行列Zは半単純なので、その二固有線を保存または交換する全二型を扱える。
Ga²を除いた剪断は3変数だけになる。

第一のnormalizerでは交換型が不可能。残る全126 Euler条件から
`λ=a²=b²=1, k=m=n=0` を得る。
第二のnormalizerは対角／交換と三乗根ζの計6枝を持つ。
全剪断を残したEuler83係数は `±i(ζ−1)/a²` なのでζ=1が必要。
残りは対角型の単位元と、倍率−1の交換元に限られる。
有限成分をLie代数だけから推定していない。

## 検証・再現

```sh
python3 scripts/verify_fivefold_qstar_fourteen_groups.py
```

[検証器](../scripts/verify_fivefold_qstar_fourteen_groups.py) と
[証明書](../certificates/fivefold_qstar_fourteen_groups.json) が全Lie方向、全normalizerの方程式、
排除用Euler83、残る枝の全126係数、有限元の平方・共役作用を再計算する。
別実装でも9×9切断作用の4×4小行列式から全126係数を再計算し、
両有限代表と原始三乗根枝の排除式を照合した。
共通核による放物群への還元とnormalizer全被覆も独立に点検した。
形式証明器・外部査読・包括的な新規性調査は未実施。

共通境界Γ13の開軌道の全群は[境界群](fivefold_qstar_boundary_groups.md)で決定した。残る課題は他の境界層における有限成分の跳躍、全特殊軌道、一般葉の大域幾何とPoisson双有理分類。
本結果のスカラー条件は大域G同型の条件であり、有理Poisson体の同型条件とは区別する。
