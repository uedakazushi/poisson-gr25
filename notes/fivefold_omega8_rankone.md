# Ω₈ の一般点で q = z = 0、h ≠ 0 となる部分

2026-12-14 / v0.74

[正模型](../papers/sections/fivefold-omega8-model.tex) で κ を不定元とし、評価を固定して三つの加法群方向を除く。h が非零なら Euler 倍率で h = 1 とでき、t = ns となる。h = 0 で s が非零の部分にも鏡映で同じ計算が使える。

[命題と証明](../papers/sections/fivefold-omega8-rankone.tex) は、この切片の垂直条件を満たす全 Poisson 解を十個の表示で覆う。Euler 倍率を戻す前の三次元以上の族は次の四つである。

| 族 | 切片の次元 | 条件 |
| --- | ---: | --- |
| [R₁](../papers/sections/fivefold-omega8-graphs.tex) | 4 | s ≠ 0、As = B/s² = −2、(κ−1)n = −2(e+f/s) と a の指定 |
| [R₂](../papers/sections/fivefold-omega8-graphs.tex) | 5 | s ≠ 0、As = B/s² = −2、n = 2 |
| [M₁](../papers/sections/fivefold-omega8-open.tex) | 3 | s ≠ 0、n = −4、分母 D が非零 |
| [M₀](../papers/sections/fivefold-omega8-open.tex) | 3 | s = 0、n = −4、自由変数 u, A, B |

表は各表示の区別に使う条件を抜き出した。全座標はリンク先に記載した。

## 消去と小さい族

s が非零の部分では α = As、β = B/s² を使う。係数体を ℚ(κ) とする行消去で
(n+2)(n+4)(α+2) = (n+2)(n+4)(β+2) = 0 を得る。α = β = −2 の部分、n = −2 の部分、n = −4 の部分、別に s = 0 の部分を標準基底で調べる。n = −2 と s = 0 の場合は、イデアル商が残余のグラフのイデアルの交叉に一致することも確認した。

残る六族のうち、s = 0 で n = −4 のものは M₁ の閉包に入り、n = −2 のものは [極の族](../papers/sections/fivefold-omega8-polar.tex) の閉包に入る。残る四つは s = 0 で n が 0, 4, −1 の三族と、s ≠ 0 で n = −2、α = β = 6 の一族である。これらは切片上で一次元で、Euler 倍率を戻しても二次元である。全点で H 軌道の次元が十四以上になることも分かる。実際、分母を払った軌道微分の十四次小行列式を適切に選ぶと、κ だけに依存する非零因子を除いて順に A⁷, 1, 1, s⁴⁴ となる。この四族だけで評価像 Ω₈ の新しい成分の一般切片を与えると、成分の次元は 8 + 3 + 2 = 13 以下になり、軌道次元と矛盾する。

[検証器](../scripts/verify_fivefold_omega8_rankone.py) は四つの場合に必要な包含と、六つの小さい族で全 Jacobi 式と二つの Pfaffian の恒等的消滅を再計算する。[証明書](../certificates/fivefold_omega8_rankone.json) に、行消去の階数、式のダイジェスト、イデアル商と標準基底の確認結果、復元のダイジェストを記録した。
