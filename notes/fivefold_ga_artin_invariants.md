# Ga型の長さ十の代数：二つの完全有理不変量

2026-12-10 / v0.59

## 結論と範囲

[全一般完成環](fivefold_qstar_negative_local.md)に現れる Artin 族の、明示的な非空開上の同型判定を得た。
重みを忘れた複素代数としても `A_a ≅ A_b ⇔ I(a)=I(b), J(a)=J(b)` である。
開条件は既存の関係行列の分母、二元三次形式 F の判別式、下記の trace が非零であること。
この代数的開は a=2,3 を含む。a=3 で全 Poisson 完成環の既存一般式まで成立するとは主張しない。
大域 Poisson 構造や全完成環の抽象同型の分類とも区別する。

証明は [主原稿の節](../papers/sections/fivefold-ga-artin-invariants.tex)の
`lem:fivefold-ga-intrinsic-weight-filtration`、`thm:fivefold-ga-artin-complete-invariants`、
`cor:fivefold-ga-artin-family-isomorphism` にある。

## 内在的構成

代数を `B=C[x,y,z]/(F,xz−p,yz−q,M4)`、重み `(1,1,2)` と書く。
通常の二次積 `Sym²(m/m²) → m²/m³` の radical は z の一次元類である。
その逆像を重み2 filtration、m³ を重み3 filtration にすると、元の重み付き代数が随伴次数環として復元される。
従って任意の非斉次同型が存在すれば、重みを保つ同型も存在する。
通常の m 進随伴次数環による復元ではない。

重みを保つ変換は `(x,y)→g(x,y), z→λz+r₂(x,y)`。
二次式 r₂ の自由度を除く情報は `T=yp−xq mod F·<x,y>` である。
F が相異なる三つの射影根 P_i を持つとき、Hessian H_F はその三点で非零となる。
三つの値 `ρ_i=T(P_i)/H_F(P_i)²` の無順序射影三つ組が完全不変量になる。
和 s1 が非零なら、二つの数値を

\[
 I=\frac{\rho_1\rho_2+\rho_1\rho_3+\rho_2\rho_3}{s_1^2},\qquad
 J=\frac{\rho_1\rho_2\rho_3}{s_1^3}
\]

と取れる。和一に正規化した三つ組は `u³−u²+Iu−J` の根であり、判定の十分性も従う。

## 根を求めない有限計算

`L=Q(a)[u]/F_a(u,1)` で `ρ=T_a/H_F²` を計算し、その3×3乗法行列 M を使う。
`s1=tr M, s2=((tr M)²−tr M²)/2, s3=det M` から `I=s2/s1², J=s3/s1³` を得る。
入力は既存の有理関係行列であり、大きい有理式を二重保存せず、この有限アルゴリズムを正本とする。

| a | I mod 1009 | J mod 1009 |
| --- | ---: | ---: |
| 2 | 397 | 317 |
| 3 | 489 | 455 |

全分母の可逆性を確認し、有理数の完全な値と乗法行列を証明書に保持する。
したがって A2 と A3 は抽象代数として非同型である。
これは既存の [非零 Kodaira–Spencer 類](fivefold_ga_artin_variation.md)と独立の、二つの異なる fiber を区別する計算である。

```sh
python scripts/verify_fivefold_ga_artin_invariants.py
```

[検証器](../scripts/verify_fivefold_ga_artin_invariants.py)と
[証明書](../certificates/fivefold_ga_artin_invariants.json)は有理数体上で再生成・完全比較する。
三つの GL2 変換、z の二次式変更とスカラー変更、F の変更後の不変性も確認する。
内在的 filtration と同型の尽性は本文証明を別担当が読解点検した。形式証明器は用いていない。

## 文献との関係と残る課題

De Stefani, *Artinian level algebras of low socle degree*, [arXiv:1208.3506v1](https://arxiv.org/abs/1208.3506v1),
§2.3 は level 局所代数の同型を逆系の座標変換で扱う。
Theorem 3.3 の通常次数付き代数への同型は compressed を仮定する。
本族の Hilbert 関数 (1,3,3,3) は同じ埋込次元・型での最大値 (1,3,6,3) ではないので、この定理を直接適用しない。
本節は内在的な別の重み filtration を直接構成する。

判別式零・trace零の特殊層、I(a),J(a) の等値条件を a,b の簡単な関係へ直すこと、
全 Poisson 完成環および大域構造の同型分類は残る。
一般の長さ十の代数の新たな包括分類を主張するものではなく、先行性比較もその範囲では未完了である。
