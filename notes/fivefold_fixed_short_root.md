# 五様体の第十五固定平面の六成分

2026-12-15 / v0.97

[点を固定するトーラス](fivefold_fixed_planes.md) のうち、第十五平面 (1,1,0) を解いた。一般点でこのトーラスが直線安定化群の最大トーラスとなる全 Poisson 既約成分は六つで尽きる。

| 成分 | 次元 | 一般 G・H 軌道次元 | 通常の定数交叉 |
|---|---:|---:|---|
| R,5 | 15 | 14・15 | V(r) |
| R,6 | 15 | 14・15 | Ξ₈ |
| [L](fivefold_one_stabilizers.md) | 15 | 14・15 | Ξ₈ |
| [M](fivefold_one_moduli.md) | 16 | 14・15 | W₀ |
| [E 型第一](fivefold_e_zero_components.md) | 16 | 14・15 | Ξ₆ |
| [第三の pencil](fivefold_qstar_new17.md) | 17 | 14・15 | Ω₈ |

新しい二つは一般階数四、正則な開 H 軌道を持つ。一般評価ファイバーは幾何整で、q* と Q000 ではそれぞれ R,5 から二枝、R,6 から一枝となる。非零倍率を考えた G 同型条件は R,5 では倍率の一致、R,6 では符号を除く一致である。

## 証明と再現

短根の SL₂ を用いて二元二次式の根の数と四次式の有無で規格化する。共線支持を除く全解は十一切片の三十七グラフの閉包で覆える。共線の十三と追加トーラスを持つ十を除き、四つに横断変形を構成する。残る十グラフの重複を正規化群で除いて六成分を得る。

二つの新成分では、一般定数の逆像をパラメータに関する二次方程式で表示する。右辺の有理関数に一次の零点があるため、定数の関数体を代数閉包に拡大しても二次式は既約である。

[原稿](../papers/sections/fivefold-fixed-short-root.tex)・[検証器](../scripts/verify_fivefold_fixed_short_root.py)・[証明書](../certificates/fivefold_fixed_short_root.json)

    python scripts/verify_fivefold_fixed_short_root.py

SymPy、python-flint、Singular を使用する。通常実行で照合し、--write で証明書を再生成する。
