# 四様体の被約分類を読むための証明案内

2026-12-30 / v0.104

[支持六次元の七軌道](sections/fourfold-euler-six.tex) は指数三の四様体に共通する Hitchin の二次共変量による線形判定と、その階数三のファイバーを用いる。全被約分類とは独立に一般階数四を示せる。[七つの層の帰属と同型](sections/fourfold-euler-six-orbits.tex) から、五次元以下の三成分に二成分を加えて支持六次元以下を尽くす。各点の包含先の一意性は主張しない。

[Euler 三形式の支持](sections/fourfold-euler-support.tex) が五次元以下の場合は、基点を許した射影の Jacobian と旗から Gaussian、C10、C11 の三成分を独立に認識できる。[被約交叉と正規化](../notes/fourfold_euler_support.md) は一般重複度の証明と区別する。

[四次切片](sections/fourfold-quartic-high.tex) の被約点には上位48式と一つの二元五次形式だけを使える。単純根では指定した二つの小行列式の最大公約数により全てのパラメータを扱う。非被約構造には全式を残す。

[非 Gaussian 三次の低次補正](sections/fourfold-cubic-cover.tex) の被約被覆は [線形代数の証明書](../certificates/fourfold_cubic_cover.json) で短縮できる。個別の四次成分への帰属と非被約構造には詳細版を使う。

[最高次数二](sections/fourfold-quadratic-cover.tex) では Jacobi 二次式の一次式倍と Gaussian 最高項の補正を用いる。[純三次の行空間と列空間](sections/fourfold-pure-cubic-short.tex) では五つの小行列の核だけで代表が決まる。三次の低次補正と非被約性については詳細版を用いる。

[非零 modular の場合](sections/fourfold-affine-escapes.tex) と [十八の曲線の全係数](sections/fourfold-affine-arcs.tex) により、一次以下の全点被覆を完結できる。個別の包含先が必要な場合は詳細版を用いる。

[被約全点被覆の短縮案](../notes/fourfold_gaussian_lifts.md) では、[Gaussian の二つの極限](sections/fourfold-gaussian-lifts.tex) と [次数一以下の幾何的消去](sections/fourfold-affine-compression.tex) を使える。小階数部分だけの精密な分類と境界の重複判定には既存の節を残す。

独立論文では [内在的な Bott 計算](sections/intrinsic-fourfold.tex) で 56 と 128 の次元を求め、[三十三成分の統一的な証明](sections/fourfold-component-slices.tex) により各族の次元と相異性を先に示せる。以下の最高次数別の議論では全点被覆が引き続き必要である。二次の冪零元の計算にはこの被覆を使う。

滑らかな次数五 del Pezzo 四様体を $Y$ とする。[被約分類の主定理](sections/fourfold-full-classification.tex) は $H^0(Y,\wedge^2 T_Y)$ の中で Jacobi 恒等式を満たす点の集合を、重複のない三十三個の既約閉集合の和として決定する。一般階数二が四個、一般階数四が二十九個である。証明は五・六様体の全分類を必要としない。

## 構成と尽性

[内在的な双ベクトル空間](sections/intrinsic-classification.tex) の五十六次元の模型を使う。開軌道のアフィン座標で係数次数は高々四であり、自己同型群は次数によるフィルトレーションを保つ。各最高項を固定して低次の係数を解き、その族がより高次の族の閉包に入るかを判定する。次表の個数は**一般点の**最高次数で数える。特殊点では次数が下がる。

| 最高次数 | 一般階数二 | 一般階数四 | 全点を覆うための論証 |
| --- | ---: | ---: | --- |
| 四 | 1 | 7 | [最高残余と全補正](sections/fourfold-quartic-nonzero.tex) で根の衝突と特殊な定数項を含める。 |
| 三 | 0 | 5 | [Gaussian 最高項の全ファイバー](sections/fourfold-gaussian-cubic-fibers.tex) と [非 Gaussian 型の境界](sections/fourfold-cubic-boundary.tex) を分ける。三枝のうち四次成分に入る枝は重ねて数えない。 |
| 二 | 3 | 13 | 共変量が [非零半単純](sections/fourfold-quadratic-classification.tex)、[非零冪零](sections/fourfold-nilpotent-corrections.tex)、[零](sections/fourfold-zero-covariant-corrections.tex) の場合を分ける。[R₂ は二次と四次の成分に入り、R₃ は二次の成分を与える](sections/fourfold-zero-branch-membership.tex)。[R₁](sections/fourfold-R1-membership.tex) は三次族に入る。 |
| 一以下 | 0 | 4 | [アフィン階数四の二十三成分](sections/fourfold-affine-classification.tex) を [全空間における包含](sections/fourfold-affine-membership.tex) と [三乗型の包含](sections/fourfold-affine-cube-membership.tex) で整理する。階数二以下は [別の被覆](sections/fourfold-rank-two-classification.tex) で零を含めて扱う。 |

最高次数が同じ族の区別には一般階数と次元を用いる。これらも一致する場合には、三次八次元の二族は一般軌道次元八と七、三次七次元の二族は最高項の Gaussian 性で分かれる。一次の四族では modular ベクトル場の根の型と軌道次元が区別に必要になる。各族の全空間での成分性には Jacobi 微分または完成環による局所次元の上界を使う。

## 同型とスキーム構造

同じ成分に入ることは同型判定ではない。[全点の同型判定](sections/intrinsic-orbit-test.tex) は自己同型群による同型と、非零スカラー倍も許す同型を区別する。閉包の交点を含めた軌道ごとの簡潔な標準形には未決部分がある。

被約分類の証明に使った局所次元の議論は本文に残し、一般重複度、交叉の全完成環と抽象同型の問題は [別の論点](../notes/topics/fourfold.md) として読むことができる。再現の入口は [四様体の検算手順](../docs/reproduction/fourfold.md) にある。[上下の次元との延長関係](../notes/fourfold_cut_extension.md) は分類の応用である。
