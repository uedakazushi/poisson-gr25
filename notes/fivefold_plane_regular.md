# 直線安定化群の一次元トーラスの中央化群が対角群となる場合

2026-12-15 / v0.80

[全体の集計](topics/fivefold.md) の中で、一般点の直線を保つ最大トーラスが一次元、直線への作用が非自明、中央化群が最大トーラスとなる既約成分は **正確に34個** である。

[前段の絞り込み](fivefold_projective_planes.md) を通過した91平面のうち、法線 $(i,j,k)$ が $i>j>0,\ |k|\notin\{i,j\}$ を満たす40枚を取る。各平面を張る解を含む被約既約成分は合計102個で、25枚に分布する。[主原稿](../papers/sections/fivefold-plane-regular.tex) では、このような解の同型が対角群に帰着することも示した。非零倍率を許しても判定は変わらない。

| 飽和閉包の判定 | 14次元成分 | 15次元成分 |
| --- | ---: | ---: |
| 一般に正則 | 18 | 4 |
| 一般長2 | 4 | 4 |
| 一般長3 | 0 | 1 |
| [負ウェイトの横断切片](fivefold_plane_negative.md) で極大性を判定 | 1 | 2 |
| 合計 | 23 | 11 |

残る68個では、表示族と軌道の微分に横断する多項式 Poisson 曲線を有理関数体上で構成した。よってそれらの飽和閉包はいずれも全体の既約成分にはならない。

## 既知の成分との照合

- [十四次元の開軌道の比較](fivefold_plane_comparison.md) で九個の重複を特定した。追加の $A_{6,1}$ は一般長47で、[定数捕捉閉集合](fivefold_plane_images.md) を支配する。
- 十五次元のうち $A_{23,26},A_{38,5}$ は既知の稠密軌道の代表 $p_3,p_-$ の閉包である。平面番号と一般長で一意に決まる。
- [七つの評価像](fivefold_plane_constants.md) のうち $A_{32,1}$ の一般評価ファイバーは楕円曲線と四次元アフィン空間の積に双有理である。$A_{32,19},A_{32,20}$ は $L_7=V(A,B,C)$ を支配し、$q_*$ と $Q_{000}$ のいずれも含まない。

以上から34個のうち23個が従来の110成分と異なる。[主原稿](../papers/poisson-gr25.tex) の系 `cor:fivefold-onehundredthirtyfive-components` が証明をまとめる。

## 証明書

[検証器](../scripts/verify_fivefold_plane_regular.py) の GRAPHS の各行では、平面とグラフの番号、自由添字、従属係数、曲線の情報または法方向数をセミコロンで区切る。最後の欄は M に続く整数が余分な接方向の本数、疑問符が別検証器で扱う三件である。曲線ではコロンが次数を区切り、各次数で係数そのものか、逐次的に係数を復元するための台を記す。

[JSON](../certificates/fivefold_plane_regular.json) の planes は添字数と平面の四整数で整列した一覧である。pieces の label は平面番号とグラフ番号、graph は全表示、section は非共線三座標を一にしたもの、arc は定数項を除く曲線の係数列である。各イデアルの被覆は Singular、階数と全括弧は標数零で再計算する。

    python scripts/verify_fivefold_projective_planes.py
    python scripts/verify_fivefold_plane_regular.py
    python scripts/verify_fivefold_plane_negative.py
