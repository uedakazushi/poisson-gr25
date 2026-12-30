# 第六行の三次因子

2026-12-30 / v0.113

[第一係数四の二型](sixfold_split_four.md) のうち、第六行に限る。以下の条件から [第六行を排除](sixfold_split_four_exclusion.md) できる。

- 方向二次式の基点を旗上で数えると、底の素因子を覆う部分の次数は 4m+4−b。方向切断の被約性と Hamilton 場からこれは底の五次退化因子の被約部分の次数以下であり、m=1 になる。
- 二つの一形式の極を比較すると、基点を与える素因子上で四関数は全て正則になる。五次の場合は除外され、b=5、J の第二係数は一、T は四に決まる。g は定数で持上げは正則。
- 基点平面束から三次因子 E が得られ、F は E に降りる。J の特異成分は E 内の二平面を結ぶ直線全体である。三次因子での残留直線は D の正規化上で F の不定点へ収縮する。正規化の有限性だけで F の正則性は言えないため、この事実から排除は主張しない。

[証明](../papers/sections/sixfold-split-four-base.tex) ・ [検算器](../scripts/verify_sixfold_split_four_base.py) ・ [実行手順](../docs/reproduction/sixfold.md)。検算器はサイクルと付値比較の多項式恒等式のみを確認する。

## 四関数から既知軌道への変換

[三次因子と四関数の標準形の証明案](sixfold_split_four_normal.tex) では $e=zab+bx^2+ay^2$、$Q=xy-ab$ まで絞る。$b=1$、$r=a$、$w=x/r$、$v=y$、$S=(z+rw^2+v^2)/(wv-1)^2$ としたとき、残る四関数の候補は

$$
                    S,\quad -r+S(rw^2+2v/r),\quad
                    -1/r+S(v^2/r^2+2w),\quad S/r
$$

である。主原稿に未統合の段階である。[検算器](../scripts/verify_sixfold_split_four_normal.py) はこの候補の Jacobian と Hamilton 場の積分曲線の直線性を確認する。この具体式から得る二錐とその旗上の正則な括弧は [既知の対数的標準な非閉軌道](sixfold_split_four_orbit.md) に対応する。
