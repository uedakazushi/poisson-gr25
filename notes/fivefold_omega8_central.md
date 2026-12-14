# Ω₈ の一般点で q, z, h, s がすべて零になる解

2026-12-14 / v0.74

[命題と証明](../papers/sections/fivefold-omega8-central.tex) は、幾何学的一般点上で正模型の四つの座標を零としたときの被約解を尽くす。κ は不定元とする。n と t の少なくとも一方が非零なら、鏡映と Euler 倍率で n = 1 にできる。以下で Y = y + u² − uv と置く。

| 正規化 | 追加条件 | 次元 | 閉包への包含 |
| --- | --- | ---: | --- |
| n = t = 0 | B = u = y = 0, c = 4e, d = −2f | 5 | R₂ |
| n = t = 0 | c = d = e = f = u = v = y = 0 | 3 | Pₚₒₗ |
| n = t = 0 | A = B = Y = 0 | 7 | D₀,₃ 自身 |
| n = t = 0 | A = v = Y = 0, c = −2e, d = 4f | 5 | R₂ の鏡像 |
| n = 1 | t = e = f = u = B = y = 0, Ad = 1 − κ, 2a = (κ − 3)v − A(c + 1) | 3 | R₁ |

最初の四行は n = t = 0 の切断の既約成分である。表の次元は正規化後の値で、右端の閉包には Euler 倍率を含める。特に七次元の解では a, c, d, u, v, e, f が自由に動く。

重み三までの残余式を二つの正規化に制限し、各々のイデアルに必要な十式と八式が属することを ℚ(κ) 上で検査した。n = t = A = B = e = f = 0 の場合には、復元した自己括弧の二係数の線形結合から 4(κ − 1)Y² = 0 を得る。ここで被約な解に移り Y = 0 と結論する。

[検証器](../scripts/verify_fivefold_omega8_central.py) は [共通模型](../scripts/verify_fivefold_omega8_model.py) を呼び出し、上の剰余と係数恒等式、五行すべてでの全 Jacobi 恒等式と水平三方向を含む二つの Pfaffian の消滅を再計算し、[証明書](../certificates/fivefold_omega8_central.json) と照合する。各閉包への特殊化のパラメータは原稿に記した。

    python scripts/verify_fivefold_omega8_central.py
