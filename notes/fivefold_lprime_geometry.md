# L′成分の稠密軌道の群・同型・幾何

2026-12-12 / v0.64

五様体の新十五次元成分 `C_Lprime_15` の現行幾何をまとめる。
全成分性は [L/V接跳躍の本文](../papers/sections/fivefold-lv-jump-local.tex)
`thm:fivefold-Lprime-global-component` を参照する。
ここで決定するのは稠密H軌道であり、境界全体の分類とは区別する。

## 1. 稠密軌道の標準形

実際の正ファイバー成分 `D_Lprime` のパラメータ `(t,z,v,r)=(0,0,0,1)` を取る。
この点は全接15・G/H軌道14/15の正則点である。
行列式1の交代形式保存基底変換により、全Euler代表は

```text
q_Lprime = -16 E5/25 -16 E29 -32 E31/25 +4 E45 +200 E50
           +4 E52 +8 E62 +4 E77 +4 E82 -4 E93 +4 E95 +400 E113.
```

代表と基底変換、実際の正ファイバー座標は
[群検証器](../scripts/verify_fivefold_lprime_stabilizers.py) の
`canonical_row()`、`change_of_basis()`、`branch_coordinates(t,z,v,r)` を正本とする。
証明は [全安定化群の本文](../papers/sections/fivefold-lprime-stabilizers.tex)
`prop:fivefold-Lprime-canonical-stabilizer`、証明書は
[fivefold_lprime_stabilizers.json](../certificates/fivefold_lprime_stabilizers.json)。

## 2. 全G/H安定化群と非零スカラー倍

全G安定化群は `Gm`、全H安定化群は反転作用による `Gm ⋊ μ2` である。
トーラスは `diag(t,t²,1,t⁻¹,t⁻²)` で与えられ、有限反転元はPoissonテンソルを符号反転する。
従って、非零スカラー倍 `λ q_Lprime` と `μ q_Lprime` がG同型であるための必要十分条件は
`λ²=μ²` である。稠密H軌道のG幾何学的商は `Gm`、商座標は `λ²`、有理不変体は `C(λ²)`。

全normalizerの必要条件は、安定化Lie生成元の五固有値 `{0,±1,±2}` が相異なり、
それらを保つ倍率が `±1` だけであることから導く。
全対角成分と同時反転成分の126係数を解き、shear・有限群・射影の同時符号の商を省略しない。
本文 `thm:fivefold-Lprime-full-stabilizers` と `cor:fivefold-Lprime-scalar-moduli` に証明を置く。

L型のトーラス生成元は非零固有値が重複し、V型の生成元は冪零である。
従ってL′との大域分離は、稠密軌道のG安定化Lie直線から直接確認できる。
これは全評価fiberの整性による既存の分離とは独立であり、後者の結果自体も保持する。

## 3. 有理Poisson積表示・全中心・葉

上の代表を1/8倍し、標準アフィン座標を `A=a/25, B=b/5, C=c, D=d/5, E=e−2a/25` とする。
`F=AE+C, U=BD−F, V=AB²/F, h=(CF−BCD+2AB²)/F` と置く。
開 `ABFU≠0` は `A1_h × Gm4_(B,F,V,U)` と同型で、非零括弧は `{B,F}=BF, {V,U}=−2VU` だけである。
全有理中心は `C(h)`。この開上の各hファイバーは一枚のGm4葉である。
反復Laurent級数体の定数項は全Poisson括弧で零になるため、全有理関数体にDarboux対は存在しない。
全中心と不存在は有限次数探索でなく本文の証明による。

[葉の本文](../papers/sections/fivefold-lprime-leaves.tex) `thm:fivefold-Lprime-rational-product` に逆写像と証明、
[葉検証器](../scripts/verify_fivefold_lprime_leaves.py) と [証明書](../certificates/fivefold_lprime_leaves.json) に全十括弧・両逆写像・全Casimir恒等式を置く。
中心体・葉の同型型・Darboux対不存在は非零スカラー倍と大域自己同型により稠密H軌道全体へ移る。
非零スカラー倍では対数括弧の二係数も同じ倍率で変わり、固定係数のPoissonトーラスとの同型までを主張しない。射影境界の全葉は未決である。

## 4. 未決の範囲

`C_Lprime_15` の境界全体の軌道と境界の全安定化群は未決である。全定数空間との交叉はΞ8と決定済み（[定数幾何](fivefold_qstar_local.md)）である。
`Q000` 包含を全定数 `A10` の包含へ拡張しない。
検証器は有理数および正規化liftの `Q(i)` 上で入力から再構成する。
形式証明器・包括的新規性確認・外部査読を実施したものではない。
