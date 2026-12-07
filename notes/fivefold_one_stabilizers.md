# k=1 の L/V 稠密軌道の全安定化群とスカラー同型

2026-12-08 / v0.32

## 確定した結果と適用範囲

`fivefold_one_positive.md` の標本を用いる。
L は `(e,h,i)=(1,0,1)`、V は `(α,β,γ)=(1,1,1)`。
いずれもその成分の稠密開 H 軌道にあり、G/H 軌道次元は 14/15。
全安定化群は次の通りである。

| 代表 | 全 G 安定化 | 全 H 安定化 | H のスカラー指標像 |
|---|---|---|---|
| L | Gm × μ2 | (Gm ⋊ μ2) × μ2 | μ2 |
| V | Ga | Ga ⋊ μ2 | μ2 |

L の半直積はトーラス反転、最後の μ2 は中央。V の半直積は加法群の符号反転である。
従って両者とも、非零スカラー倍 λp と μp が G 同型である必要十分条件は **λ²=μ²**。
各稠密開 H 軌道の幾何学的 G 商は Gm、商座標は λ²。
境界上の全軌道・特殊安定化の分類はこの結論に含めない。

証明は `papers/sections/fivefold-one-stabilizers.tex` の
`thm:fivefold-one-full-stabilizers`。
全自己同型群の模型と Euler 作用は `fivefold-rho-stabilizers.tex`、
単位成分と稠密 H 軌道の認証は `fivefold-one-positive.tex` に依存する。
今回の計算は全正規化群の有限部分を決める。Lie 代数のみからの有限群の推定ではない。

## 再利用する標準形

証明書 `fivefold_one_stabilizers.json` の `representatives.flat` と
`representatives.veronese` に、それぞれ次を収録した。

- `source_positive_normal_values` と `source_Euler_coordinates`：元の標本。
- `symplectic_change_of_basis`：Q。ω を保ち、det Q=1。
- `canonical_Euler_coordinates`：Q* p の全係数。
- `canonical_Lie_generator`：Q⁻¹ Z Q。
- 全正規化群の両成分の Euler 係数、必要十分条件、生成元と関係。

L の標準形は 8 Euler 項で、安定化トーラスは
`T(t)=diag(t,t,1,t^-1,t^-1)`。
V の標準形は 16 Euler 項で、安定化加法群は `I+tN`、
`N04=N13=1`、他は零。
原稿の `eq:fivefold-one-L-canonical-row`、`eq:fivefold-one-V-canonical-row` に
全式を表示した。これらは中心・葉の計算でも再利用できる。

## 有限部分を落とさない還元

L の全正規化群は `C(A,ρ)=diag(A,ρ,A^-T)` と `W C(A,ρ)`。
非零の二固有空間を保存または交換するため、根基への shear はない。
`A=[[a,b],[c,d]]` とすると、全 Euler 係数の必要十分条件は

- 中央化成分：`b=c=0, d=aρ², ρ⁴=1`、Poisson 倍率 +1。
- 交換成分：`a=d=0, c=−bρ², ρ⁴=1`、Poisson 倍率 −1。

ω を保つ代表の同時符号を割ると中央化成分が二つ、交換成分が二つとなる。
根基を一に正規化した中央対合 `U=diag(1,−1,1,−1,1)` は ω の倍率 −1 を持つ。
Euler作用では ω を保つ lift `iU` と根基倍率 i を用い、twist ρ⁻² を保持する。
この点を無視すると全 G 安定化の μ2 を誤って落とす。

V の全正規化群は原稿に表示した八変数行列 D と P D。
対称 shear の三変数、根基への二変数 x,y をすべて残す。
対角成分では全係数が `u=w=x=y=0, a=ρ, d²=ρ²=1` を強制し、v は自由。
反対角成分では E33 の係数 `a/(2d)` が非零なので解がない。
同時符号の商の後、残る対合 `J=diag(1,−1,1,1,−1)` は N を −N に共役する。

## 再現と確実性

```sh
python scripts/verify_fivefold_one_stabilizers.py
```

依存は Python、SymPy、および既存の Euler 作用計算スクリプト群。
`fivefold_one_positive.json` の標本を読み、全正規化群の 126 Euler 係数を再計算し、
証明書の全内容と比較する。Singular は不要。
標数零の正確計算であり、L では Q(√2) を用いる。有限体計算や数値近似は用いない。
本文には正規化群の尽性、必要条件、全係数による十分性、群構造とスカラー商の証明がある。
形式証明器による検証と包括的な新規性調査は行っていない。
