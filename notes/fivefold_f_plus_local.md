# F正共鳴からの一般二重成分

2026-12-14 / v0.66

## 確定した結果

全Euler表示の実有理曲線 `q_+(t)`（t≠1）は `q_+(0)=Π_F(1,−3/2)` を満たす。
正共鳴の三法で残余座標は正確に `(0,t,0)` であり、二重接線を積分している。
`t=1/2` を含む非空開で全完成環は **C[[s1,…,s15,y]]/(y²)**。
全接16、G/H軌道13/14、Hと曲線の微分15、一般単位安定化Ga²である。

`C^{F,+}_{15}=closure(H·q_+(A1\{1}))` は新しい全十五次元成分であり、一般重複度二。
次元・一般単位安定化・一般重複度により既知二十四成分から分離する。
一般被約E/F/E′との分離にnormalizer計算は必要ない。
評価＋線形等方作用の十次小行列式 `20825/2` により **全定数A10を含む**。
本結果は既存二十四成分に一つを加える構成である。[T*型8成分](fivefold_skew_torus.md)、[E型の新16二成分](fivefold_e_zero_components.md)、[q*の新17成分](fivefold_qstar_local.md) などを含む [認証済み200成分](topics/fivefold.md) のうち、Q000を含むものは少なくとも152個、全A10を含むものは137個である。E型新16二成分と新17成分はQ000と全A10を含まない。

## 全環認証の根拠

全パラメータ追加kernel N(t)の58係数を有理式で与え、全126方向に対する
`[q_+(t),N(t)]=0` を分母を払って検証する。
`t=1/2` の非零小行列式と合わせて、接次元16の開上の恒等性を得る。
有限標本だけから一般階数上界を推測していない。

実際のH飽和曲線を形式座標で `y=0` とする。全Jacobiの110像変数を消去した
残余Iは `(y)` に入り、曲線沿いの全接16からさらに `(y²)` に入る。
全二次余核は正確に `(y²)` なので、単元による生成からI=(y²)となる。
有限jetの安定性を全idealの証明としていない。

主原稿の `prop:fivefold-F-plus-exact-curve`、
`thm:fivefold-F-plus-generic-entire-local`、`thm:fivefold-F-plus-new-component`、
`cor:fivefold-twenty-five-components` が証明の正本。
[検証器](../scripts/verify_fivefold_f_plus_local.py) と
[証明書](../certificates/fivefold_f_plus_local.json) に全式・小行列式・行結合を収録。
定数包含は既存 `lem:fivefold-constant-evaluation-dominance` に依存する。

## 正共鳴点・アフィン幾何と残る問題

正共鳴点t=0の全環は [正共鳴ノート](fivefold_f_positive_resonance.md) のC[[14,U,V,W]]/(UV,W(U+V))と確定した。第三接直線は実多項式族へ積分され、[新トーラス型](fivefold_skew_torus.md) の第6成分に帰属する。三接直線だけから全形式枝を推定せず、実曲線・平方零ribbon・Nakayamaを用いる。

全t≠0,1の標準アフィンA5は共通Poisson模型を持ち、全有理中心C、二組の有理Darboux対、全アフィン葉と階数退化スキームを決定した（[アフィン幾何](fivefold_f_plus_geometry.md)）。全有限安定化群、表示族の全大域同型条件、全特殊軌道と射影境界の葉は残る。

全112変数Jacobiの直接一括消去は負担が大きい。全パラメータkernelと実族・ribbonへの消滅を使う全ideal認識を優先する。有限jetで追加初期制約が見えないことだけでは全完成環を認証できない。

## 再現

```sh
python3 scripts/verify_fivefold_f_plus_local.py --write
python3 scripts/verify_fivefold_f_plus_local.py
```

QとQ(t)の厳密演算を使う。Singular・浮動小数点・形式証明器は不要。
生成と通常照合の実行状況は研究全体の再現手順で別途確認する。
