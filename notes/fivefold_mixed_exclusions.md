# ウェイト直線から得られる130閉包の極大性

2026-12-15 / v0.78

五様体の非零 Poisson テンソル $x$ について、$G$ 内の直線 $\mathbb Cx$ の安定化群を取る。一般点でその極大トーラス $S$ が二次元、$x$ への指標が非自明、かつ $Z_G(S)$ が極大トーラスである全既約成分は **ちょうど11個** である。[定理と証明](../papers/sections/fivefold-mixed-exclusions.tex) では [ウェイト直線の全解](fivefold_projective_lines.md) に現れる130種類の飽和閉包を全て判定した。一般点という条件が重要で、特殊点でのみこの対称性を持つ全成分の分類は残る。

## 全成分となる閉包

[直線の表](../certificates/fivefold_projective_lines.json) の case と mixed_orbits の代表添字を $(j,k)$ と記す。どちらも零から数え、$k$ は pieces の添字である。すべての混合点で $G$ 同型と倍率を許す $H$ 同型は一致する。

| $(j,k)$ | 次元 | 一般長 | 一般階数 | 定数交叉と入口 |
| --- | ---: | ---: | ---: | --- |
| (5,1) | 14 | 2 | 2 | [B 曲線](fivefold_nonvertical_e5.md)、階数二以下の錐 |
| (5,2), (5,5) | 14 | 1 | 4 | [L 型第七・第四](fivefold_b_weight.md)、全 $W_0$ |
| (8,0) | 14 | 1 | 2 | [階数二以下の錐](fivefold_mixed_smooth.md) |
| (9,1) | 14 | 2 | 2 | [階数二以下の錐](fivefold_mixed_double.md) |
| (17,0), (17,1), (17,6) | 14 | 1 | 4 | [全 $W_0$](fivefold_mixed_smooth.md) |
| (17,5) | 14 | 2 | 4 | [六次超曲面](fivefold_mixed_sextic.md) |
| (19,0) | 15 | 3 | 4 | [全 $W_0$ と評価の二重被覆](fivefold_mixed_triple.md) |
| (32,6) | 15 | 3 | 4 | [既知の短根成分](fivefold_ab_component.md)、全 $W_0$ |

このうち第5行の三つと第32行の一つが従来の80成分に入っていた。他の七つと [B(±16) で得た四つ](fivefold_b_sixteen.md) を追加して、この段階の下界が91となる。[全体の集計](topics/fivefold.md) にはこれ以降の認証分も含める。第8・9行の二つの表示曲面では [全同型・有理中心と葉](fivefold_mixed_geometry.md) も決めた。

## 残る119閉包に対する反証の読み方

[証明書](../certificates/fivefold_mixed_exclusions.json) の各行で units の二座標を 1 にした一般表示が point である。二つのウェイトが独立なので、この表示の $G$ 飽和は元の閉包に稠密となる。orbit は一般軌道次元、dimension は飽和閉包の次元である。非極大の全行に、追加係数 a, b, c を記録した。これらは Euler 座標による有理関数であり、空欄は零である。

変形 $x+ta+t^2b+t^3c$ の Schouten 自己括弧を各次数で零と確認し、元の群作用と表示の微分に a を加えて階数が一つ増えることを確認する。変形を群で動かした像の閉包が真に大きい既約閉集合となる。これで一次106件、二次12件、三次1件を除外した。標本点だけの接次元に依存しない。広がった像がどの大域成分に含まれるかは別の問題である。

[検証器](../scripts/verify_fivefold_mixed_exclusions.py) は直線の表の130項と突き合わせ、線形方程式から変形係数を復元する。第25行では $\mathbb Q(\sqrt{-3})$ を使う。

    python scripts/verify_fivefold_projective_lines.py
    python scripts/verify_fivefold_mixed_exclusions.py
