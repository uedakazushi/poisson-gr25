# 五様体の再現手順

2026-12-30 / v0.113

## 底の外の特異切断と二次式

[特異切断と十八次元成分](../../notes/fivefold_singular_mixed.md) の検算は Python 3.10 以上で SymPy と python-flint を使う。

~~~sh
python3 scripts/verify_fivefold_singular_mixed.py
~~~

次数別の線形消去の残りは 35、81、52 式。最高成分が零でない場合の正規化と九変数族の恒等式、標本での Jacobi 接次元、軌道、族、評価の階数 (18,14,18,10) を検算する。最高成分が零のときは小行列式の四乗のイデアル所属、実例の九列の階数、標準形ごとの線形系の階数下界を調べる。標準形の幾何学的導出は本文による。全解の既約分解は含まない。

[奇数冪の平方](../../notes/fivefold_quadratic_square.md) は一般の等方直線の空間についての理論証明であり、二次切断の正規性を前提としない。

## 特異な超平面と根基射影

[底に降りない場合の全点](../../notes/fivefold_singular_pole.md) の計算は SymPy と python-flint を使う。四つの最高項の消去、イデアルの包含、開条件と非等方型の垂直二次項の消滅を検算する。例の出力末尾は −11093 と 14731610359684 である。

~~~sh
python3 scripts/verify_fivefold_singular_pole.py
~~~

## 階数四の斉次中心と超平面

[商が曲線となる場合の多項式環](../../notes/rank_four_quotient.md) は理論証明である。[鉛筆の二つの標準形と滑らかな切断での階数低下](../../notes/fivefold_rank_four_pencil.md) では SymPy と python-flint を使う。前者では四通りの残余式と実現例、後者では法方向の式の次元2、7と全 Jacobi 微分の階数111を検算する。

~~~sh
python3 scripts/verify_fivefold_rank_four_pencil.py
python3 scripts/verify_fivefold_rank_four_smooth.py
~~~

## 階数二の一次中心

[二つの超平面](../../notes/fivefold_central_pair.md) の判定を SymPy と python-flint で検算する。二つの退化型で混合項を消去した後の水平項の階数はいずれも五である。

~~~sh
python3 scripts/verify_fivefold_central_pair.py
~~~

## 葉に接する大域場を持つ一般階数二

[二次元 Lie 代数の外積](../../notes/fivefold_affine_pairs.md) と [延長](../../notes/sixfold_affine_extension.md) の検算には Python 3、SymPy、python-flint を使う。大域接場がない場合の次数計算は [六様体と共通](sixfold.md) である。

~~~sh
python3 scripts/verify_fivefold_affine_pairs.py
python3 scripts/verify_sixfold_affine_extension.py
~~~

## 第20固定平面の割線型

~~~sh
python scripts/verify_fivefold_fixed_001_secant.py
~~~

[割線型](../../notes/fivefold_fixed_001_secant.md) の二方向の同時核、Jacobi と一般正則性を照合する。出力は順に110,12,13,16,10。軌道の分離は本文による。

## 第20固定平面の有限性と余接表現

~~~sh
python scripts/verify_fivefold_fixed_001_spinor.py
python scripts/verify_fivefold_fixed_001_finite.py
~~~

[前者](../../scripts/verify_fivefold_fixed_001_spinor.py) は SymPy により無限遠が錐の場合の四次二通り、三次二種類の係数比較を行う。[後者](../../scripts/verify_fivefold_fixed_001_finite.py) は六様体の切断写像、NumPy、python-flint、SymPy を使用する。零ファイバーで次数二と三の商次元21と0、非等方的な両符号での微分の階数7と3、冪零の場合のイデアル所属と変形を検証する。[有限安定化群の場合の排除](../../papers/sections/fivefold-fixed-001-reduction.tex) は本文の平坦条件による。

[三角型の全ての台](../../papers/sections/fivefold-fixed-001-triangular.tex) は根系と明示変形、[跡の条件](../../papers/sections/fivefold-fixed-001-unimodular.tex) は同時中心化代数から得る。[非零水平射影の次元上界12](../../notes/fivefold_fixed_001_critical_values.md) は臨界値、Jordan 型、対数接続で証明する。これらは数値標本に依存しない。第20固定平面の全変数での延長の式は [六様体の手順](sixfold.md) を使う。

[第20固定平面の二つの射影](../../notes/fivefold_fixed_001.md) と [スピノル束の障害](../../notes/fivefold_fixed_001_horizontal.md) は原稿の表現論と幾何学による。数値標本や新規の計算証明書には依存しない。

## 第85–87・89・90平面

~~~sh
python scripts/verify_fivefold_plane_eightyfive.py
python scripts/verify_fivefold_plane_lower.py
python scripts/verify_fivefold_plane_ninety.py
python scripts/verify_fivefold_plane_lie.py
python scripts/verify_fivefold_plane_upper.py
python scripts/verify_fivefold_plane_open.py
python scripts/verify_fivefold_plane_values.py
python scripts/verify_fivefold_plane_closed.py
python scripts/verify_fivefold_plane_algebroid.py
python scripts/verify_fivefold_plane_anchor.py
python scripts/verify_fivefold_plane_quadratic.py
python scripts/verify_fivefold_plane_affine.py
python scripts/verify_fivefold_plane_fermat.py
python scripts/verify_fivefold_plane_fermat_fibers.py
python scripts/verify_fivefold_fixed_planes.py
python scripts/verify_fivefold_fixed_short_root.py
python scripts/verify_fivefold_fixed_113.py
python scripts/verify_fivefold_fixed_101.py
python scripts/verify_fivefold_fixed_100.py
python scripts/verify_fivefold_fixed_100_lower.py
python scripts/verify_fivefold_fixed_111.py
python scripts/verify_fivefold_fixed_111_quartic.py
python scripts/verify_fivefold_fixed_111_zero.py
~~~

通常実行で既存の JSON と照合し、`--write` で再生成する。SymPy、python-flint、Singular を用いる。[第85平面の全除外と隣の二平面](../../notes/fivefold_plane_eightyfive.md) ではグラフの閉包の被覆、追加トーラスと全次数の横断変形を検証する。[第86・87平面](../../notes/fivefold_plane_lower.md) では正の層が零の場合を扱い、[証明書](../../certificates/fivefold_plane_lower.json) と原稿から新しい七成分を得る。[第89・90平面](../../notes/fivefold_plane_ninety.md) では複体と Lie 括弧の係数条件を検証する。[第90平面の旗](../../notes/fivefold_plane_lie.md) では [78候補への絞り込み](../../certificates/fivefold_plane_lie.json) を照合する。[第86・87平面の尽性](../../notes/fivefold_plane_upper.md) と [第90平面の指標二軌道](../../notes/fivefold_plane_open.md) で、[二成分](../../certificates/fivefold_plane_upper.json) と [十四成分](../../certificates/fivefold_plane_open.json) を追加した。さらに [四つの定数交叉](../../notes/fivefold_plane_values.md) と [残る二指標](../../notes/fivefold_plane_closed.md) から、十四次元成分を一つ加え、認証した全成分の二点の通過を決定した。[第89平面の二次のアンカー](../../notes/fivefold_plane_algebroid.md) では六十一グラフの被覆と除外を検査し、[三次のアンカー](../../notes/fivefold_plane_anchor.md) では全定数空間を含む十四次元成分を一つ加えた。[二次の尽性](../../notes/fivefold_plane_quadratic.md) を検証し、[高々一次](../../notes/fivefold_plane_affine.md) と [三単根型](../../notes/fivefold_plane_fermat.md) から三成分を加える。[第89平面の例外値](../../notes/fivefold_plane_fermat_fibers.md) と [点固定の十五平面](../../notes/fivefold_fixed_planes.md) でさらに六成分を加える。[第15固定平面](../../notes/fivefold_fixed_short_root.md) と [第17固定平面](../../notes/fivefold_fixed_113.md) からさらに三成分を得る。[第16固定平面](../../notes/fivefold_fixed_101.md) では全候補を除き、[第18固定平面の正の層](../../notes/fivefold_fixed_100.md) から六成分を加える。[第18固定平面の非正の層](../../notes/fivefold_fixed_100_lower.md) を解き、[第19固定平面の正の層](../../notes/fivefold_fixed_111.md) からは二成分を得る。非正の層では [四次式非零](../../notes/fivefold_fixed_111_quartic.md) を除外し、[四次式零](../../notes/fivefold_fixed_111_zero.md) から一成分を得る。

## 第81・84・88平面

~~~sh
python scripts/verify_fivefold_plane_eightyfour.py
python scripts/verify_fivefold_plane_eightyone.py
~~~

いずれも --write で再生成する。SymPy、python-flint と Singular を用いる。[第84・88平面](../../certificates/fivefold_plane_eightyfour.json) は三つの切片の27表示の被覆、高トーラスまたは弧による除外、横断長13と通常定数交叉を検証する。[第81平面](../../certificates/fivefold_plane_eightyone.json) は二層の58表示、48個の横断変形、重複と障害の階数、定数評価を検証する。一般点への移行と第70平面の二枝を含めた合計257枝以上の根拠は [原稿](../../papers/poisson-gr25.tex) の系 cor:fivefold-twohundredtwentyfour-components とその参照先 による。

## せん断型の第66・74平面の比較と第75・78平面の全判定

~~~sh
python scripts/verify_fivefold_plane_pivot_orbits.py
python scripts/verify_fivefold_plane_last_shear.py
~~~

[第66平面の四成分](../../notes/fivefold_plane_pivot_orbits.md) と [第78平面の三成分](../../notes/fivefold_plane_last_shear.md) を重複なく数える。各コマンドに --write を付けると証明書を生成し、通常実行で照合する。SymPy、python-flint、Singular を使う。全成分との比較、四次形式による評価の復元、形式枝の個数には [主原稿](../../papers/poisson-gr25.tex) の証明を併用する。

## 三次形式と直線外の係数による八平面の判定

~~~sh
python scripts/verify_fivefold_plane_cubic.py
python scripts/verify_fivefold_plane_pivots.py
~~~

[第71・77・80平面](../../notes/fivefold_plane_cubic.md) と [第63・65・66・72・74平面](../../notes/fivefold_plane_pivots.md) は SymPy、python-flint、Singular で検査する。各行に --write を付けると証明書を再生成する。第77平面から一成分を得た。第66・74平面の七つは上の開軌道の比較に使う。

## 第53平面の六候補

    python scripts/verify_fivefold_plane_fiftythree.py

[三つの変形と三つの極大グラフ](../../notes/fivefold_plane_fiftythree.md) の判定には SymPy、python-flint、Singular を使う。--write で再生成する。切片長の上界と一般横断長は区別する。

## 根部分群のある平面と境界からの変形

    python scripts/verify_fivefold_plane_seventeen.py
    python scripts/verify_fivefold_plane_sixteen.py
    python scripts/verify_fivefold_plane_crossings.py
    python scripts/verify_fivefold_quartic_jumps.py
    python scripts/verify_fivefold_plane_shear.py
    python scripts/verify_fivefold_plane_axis.py
    python scripts/verify_fivefold_plane_diagonal.py

各コマンドは同名の JSON 証明書と照合する。生成には末尾に --write を付ける。平面内の分解、横断変形、全微分、特殊値、軌道比較の対象は [主原稿](../../papers/poisson-gr25.tex) の sec:fivefold-planes-with-roots に記した。第53平面の六候補は上の別計算で判定した。対角型の第80・81平面は四次式の根数条件を課している。

## 二元形式、正則平面と二つの特殊点

[全体の集計](../../notes/topics/fivefold.md) は 21,18×2,17×8,16×18,15×81,14×114 の224成分である。q* を正確に206成分、Q000 を正確に172成分が通り、152成分が全 W₀ を含む。q* の形式枝数は257以上となる。

Python、python-flint、SymPy と PATH 上の Singular を用いる。既存の平面除外を照合し、続く12件を実行する。各検証器の --write は certificates 内の対応する JSON を作り、通常実行は再計算して照合する。assert を無効にしない。

    export OPENBLAS_NUM_THREADS=1
    python scripts/verify_fivefold_projective_planes.py
    python scripts/verify_fivefold_jump_plane.py
    python scripts/verify_fivefold_b_special_branches.py
    python scripts/verify_fivefold_binary_cubic.py
    python scripts/verify_fivefold_binary_quadratics.py
    python scripts/verify_fivefold_binary_repeated.py
    python scripts/verify_fivefold_binary_quartic.py
    python scripts/verify_fivefold_binary_evaluation.py
    python scripts/verify_fivefold_plane_regular.py
    python scripts/verify_fivefold_plane_negative.py
    python scripts/verify_fivefold_plane_constants.py
    python scripts/verify_fivefold_plane_images.py
    python scripts/verify_fivefold_plane_comparison.py

[第九行の平面](../../notes/fivefold_jump_plane.md) では評価の二次拡大、[B(−32/3)](../../notes/fivefold_b_special_branches.md) では正負の重みに沿った退化と全通過成分を扱う。二元形式は [三次式](../../notes/fivefold_binary_cubic.md) と、四次式の [零](../../notes/fivefold_binary_quadratics.md)、[一根または二根](../../notes/fivefold_binary_repeated.md)、[三根以上](../../notes/fivefold_binary_quartic.md) に分けて計算し、[三根型の評価と葉](../../notes/fivefold_binary_evaluation.md) も検算する。

[四十平面の検証器](../../notes/fivefold_plane_regular.md) では各平面内のイデアルの被覆、全102グラフの飽和次元、68本の横断弧と31件の極大性を再計算する。残る三件の極大性は [重み付きの法切片](../../notes/fivefold_plane_negative.md) で調べる。[七つの評価](../../notes/fivefold_plane_constants.md) と [二つの評価](../../notes/fivefold_plane_images.md) に必要な多項式恒等式や、[九件の重複](../../notes/fivefold_plane_comparison.md) の比較を照合する。平面の照合は定理の仮定を満たす一般点の大域成分に対するものである。

## 特殊点の開軌道、せん断型、二元形式型と平面

リポジトリ直下で Python、python-flint、SymPy と PATH 上の Singular を使う。先に既存の二十七直線の表を照合し、続く九件を実行する。各検証器で --write を指定すると certificates 以下に同名 JSON を生成する。通常実行では再計算した結果を比較する。Python の assert を有効にする。

    export OPENBLAS_NUM_THREADS=1
    python scripts/verify_fivefold_projective_roots.py
    python scripts/verify_fivefold_jump_smooth.py
    python scripts/verify_fivefold_jump_double.py
    python scripts/verify_fivefold_jump_ribbons.py
    python scripts/verify_fivefold_jump_sextics.py
    python scripts/verify_fivefold_jump_quintic.py
    python scripts/verify_fivefold_b_special_plane.py
    python scripts/verify_fivefold_shear_exclusions.py
    python scripts/verify_fivefold_shear_eight.py
    python scripts/verify_fivefold_projective_planes.py

最初の三件で [十四点](../../notes/fivefold_jump_smooth.md)、[二重成分上の六点](../../notes/fivefold_jump_double.md)、[三枝を持つ二点](../../notes/fivefold_jump_ribbons.md) の全Jacobi微分と高次障害、表示点の比較を行う。[六次](../../notes/fivefold_jump_sextics.md) と [五次](../../notes/fivefold_jump_quintic.md) の二件は、評価の逆表示や射影境界で使う恒等式を再計算する。[B(−32/3)](../../notes/fivefold_b_special_plane.md) では三平面の大域帰属と元の特殊点自身の局所次元を区別する。

[せん断型](../../notes/fivefold_shear_exclusions.md) の分解は Singular で各有理グラフの閉包とイデアルの所属を検証し、横断弧の係数を関数体上で復元する。一般長23の成分では [捕捉閉集合との一致](../../notes/fivefold_shear_eight.md) に使う評価式も検算する。[平面の検証器](../../notes/fivefold_projective_planes.md) は全592枚を列挙し、各平面上で強制される零積と横断方向を再計算する。

## 混合ウェイトの130閉包と階数二の表示曲線の追加三点

Python、python-flint、SymPy と PATH 上の Singular を使う。リポジトリ直下で、先に既存の直線の表を照合し、続く八件を実行する。各検証器は --write を付けると certificates 以下の同名 JSON を生成し、通常は再計算して比較する。Python の assert を有効にしておく。

    export OPENBLAS_NUM_THREADS=1
    python scripts/verify_fivefold_projective_lines.py
    python scripts/verify_fivefold_mixed_smooth.py
    python scripts/verify_fivefold_mixed_double.py
    python scripts/verify_fivefold_mixed_sextic.py
    python scripts/verify_fivefold_mixed_triple.py
    python scripts/verify_fivefold_mixed_exclusions.py
    python scripts/verify_fivefold_mixed_geometry.py
    python scripts/verify_fivefold_b_sixteen.py
    python scripts/verify_fivefold_b_minus_four.py

[混合ウェイトの表](../../notes/fivefold_mixed_exclusions.md) は各検証器の対象と証明の所在を記す。mixed_exclusions は130個全ての次元と119個の横断変形を検算する。残る11個のうち4個の極大性には以前の [B 型固有空間](../../notes/fivefold_b_weight.md) と [短根成分](../../notes/fivefold_ab_component.md) の証明を使う。mixed_sextic は逆表示の恒等式、mixed_geometry は大域ベクトル場と双有理座標を検算する。[B(±16)](../../notes/fivefold_b_sixteen.md) と [B(−4)](../../notes/fivefold_b_minus_four.md) は高次関係と実際の変形を用いた全完成環の決定である。

## 階数二の曲線と二次元トーラスが保つ直線

Python、python-flint、SymPy と PATH 上の Singular を使用する。リポジトリの直下で実行すると、certificates 以下の同名 JSON を再計算して比較する。再生成するには各コマンドに --write を付ける。検査のため Python の assert を有効にしておく。

    export OPENBLAS_NUM_THREADS=1
    python scripts/verify_fivefold_b_orbits.py
    python scripts/verify_fivefold_b_geometry.py
    python scripts/verify_fivefold_b_local.py
    python scripts/verify_fivefold_b_special.py
    python scripts/verify_fivefold_b_constants.py
    python scripts/verify_fivefold_b_weight.py
    python scripts/verify_fivefold_projective_lines.py
    python scripts/verify_fivefold_projective_roots.py
    python scripts/verify_fivefold_quintic_geometry.py

b_orbits と b_geometry は [射影二次曲面](../../notes/fivefold_b_orbits.md) と第五 E 平面の同型・全安定化群・有理中心・葉に使う作用と座標式を扱う。b_local は曲線上の階数降下と追加方向の全係数、b_special は −32/3 の全模型と障害、b_constants は [六次・十次式](../../notes/fivefold_b_constants.md) と評価の逆表示、b_weight は十一座標の根基・飽和の次元・二成分の標本を調べる。

projective_lines は [全156代表](../../notes/fivefold_projective_lines.md) を再列挙し、中央化群が対角トーラスの129代表について、検証器内の候補イデアルを全 Jacobi 係数と照合する。交叉イデアルの Gröbner 基底の各元の四乗が元のイデアルに入ることを検査し、第25行では二次拡大上で分割する。projective_roots は残る [27代表](../../notes/fivefold_projective_roots.md) の全方程式と二元形式またはせん断の作用を扱う。quintic_geometry は [第一の五次族](../../notes/fivefold_quintic_geometry.md) の射影境界も含む葉の計算に使う。

全完成環のイデアルの等号、被約成分の極大性・重複判定、一般評価ファイバーの幾何整性、葉と有理中心の尽性は原稿の証明による。未知の成分の不存在を検査したものではない。

## 六つの曲面の帰属と境界の階数二成分

[帰属表](../../notes/fivefold_nonvertical.md) と [次元別の集計](../../notes/topics/fivefold.md) に対応する。ここでの七件は、一般階数二の曲線 B(t) と垂直切片を横切る諸成分を扱う。

リポジトリ直下で Python、python-flint と SymPy を使う。各コマンドは同名の証明書を再計算して照合する。再生成は --write を付ける。

    export OPENBLAS_NUM_THREADS=1
    python scripts/verify_fivefold_quintic.py
    python scripts/verify_fivefold_quintic_local.py
    python scripts/verify_fivefold_z3.py
    python scripts/verify_fivefold_nonvertical_p1.py
    python scripts/verify_fivefold_nonvertical_p3.py
    python scripts/verify_fivefold_nonvertical_p6.py
    python scripts/verify_fivefold_nonvertical_e5.py

quintic は第一の五次族の三次曲線、Jacobi 核、五次式の変換則、評価の逆表示と射影曲線の端点を調べる。quintic_local は一変数多項式の小行列式、例外値での二次・三次の障害と別成分からの二次曲線を検査する。z3 は同じ五次超曲面を持つ直線族の全微分と障害、群作用と Darboux 座標を調べる。

nonvertical_p1 は二つの横断曲線と正規化群、nonvertical_p3 は既知成分への帰属と退化、nonvertical_p6 は三次曲線と直線の比較および評価の逆表示を扱う。nonvertical_e5 は平面と階数二の曲線、軌道と評価の微分、五つの二次障害を検査する。形式消去後のイデアルの等号、正規化、関数体と全成分への帰属は原稿の証明を併用する。

## 垂直条件と q* 通過の全十五成分

[全次元での尽性](../../notes/fivefold_omega8_vertical.md) と [支配成分の降下](../../notes/fivefold_omega8_descent.md) に対応する。q* を通り垂直条件を満たすものは15成分と22形式枝で尽きる。

リポジトリ直下で Python、python-flint、SymPy、PATH 上の Singular を使う。各コマンドは対応する証明書を再計算して照合する。再生成には --write を付ける。

    export OPENBLAS_NUM_THREADS=1
    python scripts/verify_fivefold_omega8_surfaces.py
    python scripts/verify_fivefold_omega8_small_orbits.py
    python scripts/verify_fivefold_omega8_samples.py
    python scripts/verify_fivefold_omega8_transverse.py
    python scripts/verify_fivefold_omega8_p3.py
    python scripts/verify_fivefold_omega8_e17.py
    python scripts/verify_fivefold_omega8_tori.py

surfaces は q=1 の十六曲面を含む被覆とグラフ上の全 Jacobi、二つの Pfaffian、鏡像を調べる。small_orbits は二成分の二次障害、samples は四標本の正則性に必要な階数を調べる。transverse と p3 は飽和の次元を増やす横断族とその微分、e17 と tori は既知の十五次元成分への帰属に使う座標変換や括弧を検査する。各検査からの成分性の推論、有理性と形式枝の判定は [原稿の定理](../../papers/sections/fivefold-omega8-vertical.tex) とその参照先による。

## 評価像 Ω₈ の十五次元以上の全五成分

[一般評価での切片](../../notes/fivefold_omega8_model.md) と [成分の尽性・形式枝](../../notes/fivefold_omega8_exhaustion.md) に対応する。十五次元以上の五成分に対し、q* では合計六枝を得る。

リポジトリ直下で次を実行する。Python、python-flint、SymPy と PATH 上の Singular を使う。各コマンドは同名の証明書を照合する。再生成には --write を付ける。

    export OPENBLAS_NUM_THREADS=1
    python scripts/verify_fivefold_omega8_model.py
    python scripts/verify_fivefold_omega8_polar.py
    python scripts/verify_fivefold_omega8_p1.py
    python scripts/verify_fivefold_omega8_open.py
    python scripts/verify_fivefold_omega8_graphs.py
    python scripts/verify_fivefold_omega8_rankone.py
    python scripts/verify_fivefold_omega8_central.py

共通の model は一般係数で復元を行い、三次までの必要条件と残余作用を検査する。polar と p1 は q=1 の次元上界と共通因子、open は二つの開軌道、graphs は五・六次元のグラフと大域成分の同定に用いる。rankone は h=1 の全十族と残る四族の軌道次元下界、central は q=z=h=s=0 での四次の障害と五つのグラフを扱う。復元後の全 Jacobi と二 Pfaffian の検査、一般係数での計算と個別標本での階数検査は各ノートの範囲に従う。一般ファイバーの降下と枝数の判定は原稿で証明した。

## 評価像 Ω₇ の全成分と q* の二枝の貼合せ

[開軌道上の分類](../../notes/fivefold_omega7_exhaustion.md) と [完成環](../../notes/fivefold_omega7_gluing.md) に対応する。リポジトリ直下で次を実行する。証明書を再生成するには各コマンドに --write を付ける。

    export OPENBLAS_NUM_THREADS=1
    python scripts/verify_fivefold_omega7_exhaustion.py
    python scripts/verify_fivefold_omega7_family.py
    python scripts/verify_fivefold_qstar_u_overlap.py

omega7_exhaustion は PATH 上の Singular を使い、有理数上で十一変数188式の七候補による被覆を検査する。候補の復元像に対する平行移動と横断直線、二つの標本の階数も検査する。omega7_family は評価定数を動かした三族で Jacobi 恒等式と原点での十八方向の独立性を検査する。qstar_u_overlap は有理数体に虚数単位を加え、鏡像との九つの通常交叉を検査する。完成環の貼合せ、深さ、導手、評価の非平坦性は [原稿](../../papers/sections/fivefold-omega7-gluing.tex) の証明による。

## 垂直条件を満たし特殊ファイバーが八次元以上の七成分と評価像 Ξ₆ の一意性

[垂直条件を課した分類](../../notes/fivefold_qstar_pf_exhaustion.md) と [Ξ₆ の一意性](../../notes/fivefold_qstar_xi_exhaustion.md) の検査をリポジトリ直下で実行する。証明書の再生成には各コマンドに --write を付ける。pf_bound は PATH にある Singular を使う。

    export OPENBLAS_NUM_THREADS=1
    python scripts/verify_fivefold_qstar_pf_bound.py
    python scripts/verify_fivefold_qstar_l_divisors.py
    python scripts/verify_fivefold_qstar_pf_seven.py
    python scripts/verify_fivefold_qstar_u_divisors.py
    python scripts/verify_fivefold_qstar_xi_exhaustion.py

pf_bound は有理数上で三切片の候補への包含とイデアル商の次元を、l_divisors は軌道微分と標本での全微分を検査する。pf_seven と u_divisors は [共通の極化](../../scripts/fivefold_vertical_jacobian.py) を使い、法31で行列式と多項式行列のピボットを求める。pf_seven の五つの商の重み50での係数行列は1738行676列で階数676となる。xi_exhaustion は有理数上で九つの小行列式の係数と二グラフの全式を検査する。次元の比較、完備局所環と形式枝の議論は原稿による。

## q* 上で九次元以上を保つ成分と第二 E 型の特殊評価

[分類表と証明への案内](../../notes/fivefold_qstar_six_dimensional.md) と [第二 E 型の被覆](../../notes/fivefold_qstar_e2_exhaustion.md) に対応する。リポジトリ直下で次を実行する。証明書を再生成する場合は各コマンドに --write を付ける。e2_bound は PATH にある Singular を使用し、有理数上の標準基底で各切片について両包含を検査する。

    export OPENBLAS_NUM_THREADS=1
    python scripts/verify_fivefold_qstar_thirteen.py
    python scripts/verify_fivefold_qstar_six_dimensional.py
    python scripts/verify_fivefold_qstar_q17_general.py
    python scripts/verify_fivefold_qstar_e_divisor.py
    python scripts/verify_fivefold_qstar_e2_general.py
    python scripts/verify_fivefold_qstar_e2_five.py
    python scripts/verify_fivefold_qstar_e2_bound.py
    python scripts/verify_fivefold_qstar_omega_orbits.py
    python scripts/verify_fivefold_qstar_e2_exhaustion.py

thirteen と six_dimensional は法31で正模型と全環の微分、切断を検査する。q17_general と e2_general は一般評価の逆表示の恒等式、e_divisor は垂直五列と通常交叉、e2_five と omega_orbits は軌道次元などを検査する。e2_exhaustion は境界への多項式曲線と全微分、法31の十六切断を検査する。混標数の重複度比較と [形式枝の尽性](../../papers/sections/fivefold-qstar-large-branches.tex) は本文の証明による。

## 特殊評価の十七次元一成分と十六次元三成分

[二点の五切断と第五のグラフ](../../notes/fivefold_qstar_fifth.md)、[階数一の三グラフ](../../notes/fivefold_qstar_rank_one.md)、[第三pencilの評価](../../notes/fivefold_qstar_p113_graph.md)、[新十六次元三成分の分離](../../notes/fivefold_qstar_unipotent.md) を検証する。最初の検証器では法31の各有限打切りで累積長の上界を取る。残る四つでは全係数を有理数上で検査する。

リポジトリ直下で通常実行すると証明書と照合する。再生成には各コマンドに `--write` を付ける。

    python scripts/verify_fivefold_qstar_extreme_rank.py
    python scripts/verify_fivefold_qstar_rank_one.py
    python scripts/verify_fivefold_qstar_p113_graph.py
    python scripts/verify_fivefold_qstar_fifth.py
    python scripts/verify_fivefold_qstar_unipotent.py

五切断の原稿で行列 B の第11列の第3・5行を証明書の値 20,15 に合わせ、Γ₂ の x₁₉ = 0 の点を p₁ に訂正した。p₁ の全接次元は16なので、17次元成分を調べる際の候補には残らない。既存の verify_fivefold_qstar_five_section.py と verify_fivefold_qstar_max_fiber.py も再計算した。

## v0.68 の追加検査

正模型の次元検査は法31、軌道の小行列式と特殊評価の中心・次数は有理数または整数で検査する。[一般三切断](../../notes/fivefold_general_three_section.md) の残余全長を計算する手順は未確立であり、長さ16の判定条件の証明は本文を参照する。

[検証器 fivefold_qstar_max_fiber](../../scripts/verify_fivefold_qstar_max_fiber.py)、[検証器 fivefold_z_special_fiber](../../scripts/verify_fivefold_z_special_fiber.py)、[検証器 fivefold_seventeen_evaluation](../../scripts/verify_fivefold_seventeen_evaluation.py) は通常実行で証明書と照合し、末尾に `--write` を付けると再生成する。

```bash
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_max_fiber.py
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_z_special_fiber.py
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_seventeen_evaluation.py
```

## q* の十八次元成分の尽性

```sh
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_top_exhaustion.py
```

[検証器](../../scripts/verify_fivefold_qstar_top_exhaustion.py) は Singular を PATH から呼び出す。引数 `--write` で [証明書](../../certificates/fivefold_qstar_top_exhaustion.json) を生成し、引数なしで全再計算と照合を行う。両方を実行した。

- 十座標を除いた117式を再構成し、有理数上で両極限の各七グラフの共通イデアルと根基の一致を調べる。共通部分の Gröbner 基底の各元の三乗を元の式で簡約する。
- 証明書の三桁のキーは [原稿](../../papers/sections/fivefold-qstar-top-exhaustion.tex) の左の行、右の行、最初の非零式の番号を表す。112切片の次元の最大は3。四式が全て零なら、さらに四つの切片を調べる。次元 −1 は空を表す。終了記号と出力全行を照合する。
- 全126方向の Jacobi 微分を復元し、法31で三点の十七切断を検査する。`cut.length` は付随次数の値が1に達した次数までの累積長である。以後の上界と標数零での重複度は原稿の証明による。

[形式枝と一般四切断](../../papers/sections/fivefold-qstar-top-branches.tex) は評価の一般ファイバーの幾何整性と次数付き完成の議論から従う。四切断の十分高い重みでの次元33を計算機で直接求めてはいない。

## 六次定数交叉の成分の全定数点での形式枝

```sh
python scripts/verify_fivefold_brho_two_branches.py
```

[検証器](../../scripts/verify_fivefold_brho_two_branches.py) は Euler 係数から十括弧を構成し、逆表示の恒等式と七つの有理切断の原点評価を調べる。一次係数を七つ選んだ行列の行列式は法101で15である。引数 `--write` による [証明書](../../certificates/fivefold_brho_two_branches.json) の生成と引数なしの照合を実行した。[原稿](../../papers/sections/fivefold-brho-two-branches.tex) では評価の一般ファイバーの幾何整性と定数交叉の正規化から全定数点での枝数を決め、この小行列式から各枝の接次元を16以上とする。

## q* の二直線と零pencil成分の二つの評価

```sh
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_z_116.py
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_slope_two.py
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_z_scroll.py
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_z_general_fiber.py
```

証明書の生成時は各コマンドに `--write` を付ける。いずれも生成と通常照合を確認した。

- [二平面](../../certificates/fivefold_qstar_z_116.json) は P₁₁₅ のエタールグラフから二次以上の係数の消滅を確認する。
- [指標の比が二の二直線](../../certificates/fivefold_qstar_slope_two.json) は正模型を有理数上で再構成し、法31の各射影直線の32有理点で十七切断を行う。二通りの核の列の選択と一変数のピボット積の最大公約数で、全拡大体の点も扱う。浮動小数点の行列積は整数の厳密表現範囲を守り剰余を取る。[十座標の消滅](../../notes/fivefold_qstar_slope_two.md) には標数零への移行も用いる。
- [特殊評価](../../certificates/fivefold_qstar_z_scroll.json) は q* での十次錐の表示、二軸交叉、十座標を除いた後の指定点の局所上界を扱う。
- [一般評価](../../certificates/fivefold_z_general_fiber.json) は記号計算で一次係数行列とその特殊化を検査する。[次数33と特殊化](../../notes/fivefold_z_general_fiber.md) の証明には原稿の正規化と射影束の議論が必要である。全正模型の四切断の一重みの上界33は検証対象に含めていない。

## 判別式が消える十四次元成分と二次元トーラス固定部の分類

```sh
python scripts/verify_fivefold_a3b_component.py
python scripts/verify_fivefold_torus_exhaustion.py
```

[十四次元成分の検証器](../../scripts/verify_fivefold_a3b_component.py) は、全126方向の接次元17、G/H 軌道次元13/14、固定切片のイデアルと長さ5の横断環、判別式の消滅と評価階数9を有理数上で再構成し、[証明書](../../certificates/fivefold_a3b_component.json) と照合する。[原稿](../../papers/sections/fivefold-a3b-component.tex) は全完成環への移行と通常の定数交叉 V(Δ) を証明する。Δ(q*)=Δ(Q000)=1 なのでこの一般階数四の成分は両点を通らない。

[トーラスの検証器](../../scripts/verify_fivefold_torus_exhaustion.py) は PATH 上の Singular を用いる。必要なら `--singular /path/to/Singular` を指定する。指標方向、固定方程式、多項式像の閉包のグラフ消去、根基を示す冪所属と逆包含、異なる素イデアル相互の非包含、E 型第二の安定化群の Lie 代数を有理数上で調べ、[証明書](../../certificates/fivefold_torus_exhaustion.json) と照合する。101 と214 の被約分解には [S 型](../../notes/fivefold_s_fixed_decomposition.md) と [非対称型](../../notes/fivefold_skew_torus.md) の結果を使う。[原稿](../../papers/sections/fivefold-torus-exhaustion.tex) は G 安定化群のトーラス階数が2以上の点全体の閉包を27大域成分の和と同定する。両検証器とも証明書を生成するときのみ `--write` を付ける。

上の二つの検証器では証明書生成と通常照合の両方を確認した。この段階までの57成分の次元分布は 21,18×2,17×4,16×10,15×36,14×4 であり、q* 通過55、Q000 通過47、全 W0 包含42 である。ここまでで q* の被約形式枝の下界は60となる。Ω₈ の十五次元二成分で三枝、十四次元六成分で九枝が加わり、下界は72となる。五次超曲面を共有する二成分と全定数空間を含む四成分でさらに八枝以上が加わる。
[B 型と L 型](../../notes/topics/fivefold.md) の八成分で、さらに十枝以上が加わる。

## 二次元トーラスで固定される三族

```sh
python scripts/verify_fivefold_rank_two_tori.py
```

[検証器](../../scripts/verify_fivefold_rank_two_tori.py) は [証明書](../../certificates/fivefold_rank_two_tori.json) と有理数上で照合する。三族の全偏極括弧、標本の全Jacobi微分階数111、G・H・表示込みの各階数13・14・15、定数評価階数10、指標と短根の二元四次式を調べる。生成時のみ `--write` を付ける。大域成分の区別には [原稿](../../papers/sections/fivefold-rank-two-tori.tex) の正規化群の議論も必要である。

[再現手順の入口](../../REPRODUCIBILITY.md) に環境、通常照合と証明書生成、実際の確認範囲を記す。現行の重点はq*の全33相対137式と全29正模型、一般階数四の220成分中206成分の通過と14成分の非通過、L′の通常交叉Ξ8、Ω8のrank4全軌道である。E全例外層と既存の全局所環も保持する。必要課題から手順を選び、全検証器の一括再実行を再開条件にしない。

[課題別ノート](../../notes/topics/fivefold.md) を参照する。全126方向の内在的Jacobiを使う。現在の第一課題は、認証済み224成分と全局所環を踏まえ、Q000外の定数層を含む成分捕捉と残る全正fiberを調べることである。Q000の局所次元18〜24はその点での結果であり、新16二成分はこの点を含まずq*を含む。全尽性は未決。

## q* の次元18と追加の二成分

```bash
OPENBLAS_NUM_THREADS=2 python scripts/verify_fivefold_qstar_five_section.py
python scripts/verify_fivefold_qstar_omega18.py
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_dim18_fiber.py
python scripts/verify_fivefold_ab_component.py
```

- [五切断](../../notes/fivefold_qstar_five_section.md) は四座標を除外した後の全137式から重み8までの生成元と乗法、二曲線の多項式行列消去、例外点の局所切断を検証する。四座標の除外は次項の計算、純重み二の四点の尽性と長さ評価は六・七切断の証明も使う。
- [第二の十八次元成分](../../notes/fivefold_qstar_omega18.md) は七変数の復元式と全 Jacobi、二つの Pfaffian、加法群の作用、実族と群作用の合成階数18、評価階数8を検査する。
- [評価ファイバーの一意性](../../notes/fivefold_qstar_dim18_fiber.md) は六切断の曲線と三孤立点の追加局所計算、三模型の三次までの次元、五切断の第二曲線の109単元と第一曲線の例外点での三次までの計算を検査する。水平閉包の次元・重複度と通常ファイバーの被約性は原稿の証明による。
- [短根の十五次元成分](../../notes/fivefold_ab_component.md) は全パラメータの恒等式と群作用、標本の正則性、通常定数交叉と既知成分との交叉で用いる消去を検証する。

各証明書の再生成には `--write` を加える。

## 十七切断と九次元評価ファイバー

```bash
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_cut.py 18
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_cut.py 17
python scripts/verify_fivefold_qstar_degenerations.py
python scripts/verify_fivefold_qstar_113_tangent.py
python scripts/verify_fivefold_qstar_z_chart.py
```

[二点と特殊ファイバー](../../notes/fivefold_qstar_z_nine.md) の計算である。最初の二引数は法座標の添字であり、18 は E115、17 は E113 に対応する。いずれも十七本で切断する。積表の十次の値は1と3で、後者は十一次の値3と最後の乗法も記録する。単一スレッドで各点に十数分を要し得る。続く三本は両点への有理退化、四つの極限接平面と正重み切片に用いた四恒等式、エタール射影の小行列式と重み三の五係数を検査する。各証明書を作るには `--write` を加える。

重複度の下界には正重み切片の次元、実際の曲線と二次拡大の議論が必要である。[一般定数点の四切断](../../notes/fivefold_general_constant_section.md) は既存の混合行の階数753と重み四の積の階数6からの演繹である。具体的な法 p の全点認証は未実施である。

## q* の極端な指標と局所切断

```bash
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_extremes.py
```

[四方向の除外](../../papers/sections/fivefold-qstar-extremes.tex)では標数零の対角指標と有限元の作用を確認し、法31で全1542行から450行を選ぶ。二点の局所環を18本で切断し、積表を延長して長さ739・796と最終次数8・9での消滅を検証する。3次までは全単項式の計算とも比較する。[証明書](../../certificates/fivefold_qstar_extremes.json) の再生成は `--write` を加える。NumPyの積和の整数範囲は本文に記した。

## q* の六超平面切断、非零負軸の準素分解、十八次元表示族の全同型

```sh
OPENBLAS_NUM_THREADS=3 python scripts/verify_fivefold_qstar_six_section.py
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_six_rays.py
python scripts/verify_fivefold_negative_primary.py
python scripts/verify_fivefold_s_zero_full.py
```

四つの検証器は通常実行で対応する JSON と完全照合し、各コマンドに `--write` を付けると再生成する。Python、SymPy、python-flint、NumPy を用いる。既存の七切断に用いた消去器を共用する。

- [六切断の台](../../scripts/verify_fivefold_qstar_six_section.py) は全137式を再計算し、法31で重み7の補助次数1に22個の生成元を得る。160組の同時非零を排除し、三つの座標空間で補間する。書換え差の部分集合を固定した手順で選び、実際の階数で上界を検証する。選択の確率や全行の独立性は使わない。
- [全方向の局所検査](../../scripts/verify_fivefold_qstar_six_rays.py) は Euler 基底から全1542行を作り、非零パラメータ全域で Laurent 多項式環上の108単元を消去する。残る点で接次元と必要な四切断の長さ 47,31,31,6 を調べる。積和の整数上界は台の検査で 18000×30²+30、局所検査で 126×30² であり、いずれも 2²⁴ 未満である。[原稿](../../papers/sections/fivefold-qstar-six-section.tex)の長さ不等式と射影の固有性で標数零へ移す。875次の行列そのものを出力する必要はない。[上界19と未決の階数判定](../../notes/fivefold_qstar_six_section.md)を参照する。
- [負斜線と負軸](../../notes/fivefold_negative_primary.md) は二軌道での切片と三次関係の有理関数行列を検査する。全準素分解には自由基底・重複度・貼合せの証明も用いる。両原点の準素分解は残る。
- [表示族の全同型](../../notes/fivefold_s_zero_full.md) は例外層を含む行列作用、一般階数2の判定、アフィン閉包の関係と全安定化群の計算を検査する。全同型が因子を保つことの証明を併用する。H 飽和の外の境界は未決である。

## q* の七切断、開標本の七枝、十八次元族の同型と葉

```sh
OPENBLAS_NUM_THREADS=3 python scripts/verify_fivefold_qstar_section.py
OPENBLAS_NUM_THREADS=3 python scripts/verify_fivefold_qstar_section.py --double
python scripts/verify_fivefold_pa_rays.py
python scripts/verify_fivefold_s_zero_moduli.py
```

各検証器は無指定で `certificates/` の同名（先頭の `verify_` を除く）のJSONと完全照合する。再生成には `--write` を付ける。計算はPython、SymPyを用い、七切断と七枝にはpython-flint、七切断にはさらにNumPyを用いる。

- [七切断の証明](../../papers/sections/fivefold-qstar-section.tex)では全正模型の137式を再構成し、法31で重み6の商を六元で張る。六点の補間行列式10、全微分階数、第三点の二次障害、四つのpencilの評価式も検査する。積和の各部分和は絶対値が `18000×30²+30 < 2²⁴` 以下であり、binary32で厳密に計算できる。`--double` ではbinary64で同じ証明書と照合する。重み別の階数比較、形式逆写像と評価ファイバーの議論を併用する。六点の標数零への持ち上げは仮定しない。
- [七枝の証明](../../papers/sections/fivefold_pa_rays.tex)では、共通切片、L・負斜線の全方向の条件、被約七枝の21組の交叉を検査する。全枝の尽性と重複度14には本文のトーラス作用と重複度の結合公式も用いる。全非被約環の準素分解は未決。
- [同型と商](../../papers/sections/fivefold-s-zero-moduli.tex)・[葉](../../papers/sections/fivefold-s-zero-leaves.tex)では、既存の十括弧と座標変換、同型行列の作用、商の式と射影境界の各チャートを確認する。全行列の尽性には基底上の三直線を使う。この検証器での同型の開条件は `(t²−1)(1+ku)(t+ku)≠0`、葉の分類は表示族の `t+1≠0` 全体である。

## 新18成分・正則14成分・十三変数切断・Artin不変量

```sh
python scripts/verify_fivefold_s_zero_component.py
python scripts/verify_fivefold_qstar_open_rays.py
python scripts/verify_fivefold_qstar_bound.py
python scripts/verify_fivefold_ga_artin_invariants.py
python scripts/verify_fivefold_ga_artin_parameter.py
python scripts/verify_fivefold_s_zero_geometry.py
python scripts/verify_fivefold_pa_p1_local.py
```

無指定で通常完全比較、`--write` で再生成する。Python・SymPy・python-flintを用い、`qstar_bound` はNumPyも必要とする。
`qstar_bound` は全137式を再構成し、3185次・4186次の非零minor24586・20974（法32003）による有理関係式の持ち上げを確認する。次数6の13559個の三角pivotと10000×5005圧縮行列の階数5005から全18564単項式の生成を得る。`OPENBLAS_NUM_THREADS=4` を推奨する。今回の再生成は約5分。大きい行列は保存せず、切断と選択証明書から再生成する。binary64の積和は全て2^45未満の厳密整数で、除算は使わずint64変換後に剰余を取る。最終rankはFLINT有限体演算。`--integer-dot` 別経路の全実行は未実施。
`open_rays` は六つの全半直線切片、十実曲線、全126接・G/H・全群、定数評価rank10を扱う。
`s_zero_component` は全六パラメータJacobi、全接18とH+族rank18、評価rank10、零pencilの十法必要初期式を扱う。
`ga_artin_invariants` は既存の有理関係行列から三次代数の乗法行列と二つの有理不変量を計算し、非斉次同型を内在的filtrationへ帰着する本文の証明と併用する。
`ga_artin_parameter` はQ(a)上で二不変量を特殊化・補間なしに計算し、既約分子分母の次数132/199とa=2での対角除去resultantの法1009非零値777を確認する。体拡大次数の乗法性とresultantによる単射開の証明を本文で併用する。
`s_zero_geometry` は全Euler族から十括弧を有理式として再構成し、Darboux表示と双方向逆写像、Hamiltonian補正、Casimir、Plücker二次pencil、U41の平行移動を検証する。全有理中心と明示開の全葉の尽性には本文の偏微分・連結性の証明を併用する。

`pa_p1_local` はp_a側の対角P1で、全126方向のJacobi微分、三次までの全ideal倍、正軸の全Poisson直線、負切片の有限停止と全Jacobi、既知r3への全Euler共役、単項式準素交叉を確認する。全形式環C[[13,u,v,w]]/(uv,u²w)の認識は、実曲線・S3正則性・正軸の接次元16とNakayamaによる本文の証明を併用する。旧b*側P1と区別する。p_a自身の全枝の尽性は上の七枝の証明で独立に示す。

新14/18標本はrootが独立にdense有理行列を組み、Jacobi階数112/108、G/H階数14/14と14/15、後者のH+族階数18を確認した。全曲線・六パラメータ族のJacobi恒等式と評価rank10、rank4のPfaffianも別計算で確認した。q*の上界をQ000へ移さず、一般Artin同型を全Poisson完成環の同型へ移さない。


## b*の全六枝・負軸全接錐・Artin変形・零pencil

```sh
python scripts/verify_fivefold_bstar_branches.py
python scripts/verify_fivefold_s45_boundary.py
python scripts/verify_fivefold_ga_artin_variation.py
python scripts/verify_fivefold_s_zero_boundary.py
```

全て無指定で通常完全比較、`--write` で証明書再生成を行う。Python・SymPy・python-flintを用い、Singularは不要である。探索キャッシュは不要で、入力ソースと証明書のSHA256を保持する。

| 検証器 | 計算と本文の役割 |
| --- | --- |
| `bstar_branches` | 全正切片・五Euler曲線・各全126階数、重み、零負軸の包含、Gaとの四つの追加ideal和を再計算。全次数の枝一意性には本文のexcellent完備化・正則性上昇と同変形式グラフを併用する |
| `s45_boundary` | 全14+4+108分解、五次jetの全理想倍の閉包、初期関係の次数別rank3/10/24/45、七式GB・自由基底11、実Ga微分と二曲面接の全階数を確認。必要錐JのCM性と重複度11、実在する二成分の一般長10+1から全接錐の等式を本文で証明する。有限jetの安定性の推測は用いない |
| `ga_artin_variation` | 既存の全一般環を入力に、重み零の8座標変換とパラメータ微分のQ上rank7/8、非零minor、Euler核、左annihilatorを再生成。独立な微分実装による全30非斉次変換・全12関係120行のrank12/13も含む。非斉次同型と抽象的な積の排除には本文の重み射影・係数環直線化を併用する |
| `s_zero_boundary` | 全126JacobiのQ[t]上重みブロック、全行加群の定数圧縮と両包含、単元Smith分解、無限遠、全Lie核・群生成元・Weyl/shear Euler恒等式を確認。全transporterの尽性は本文の極大トーラス共役と全normalizerを併用する |

正本は [枝一意性](../../notes/fivefold_bstar_branches.md)、[六枝尽性・負軸](../../notes/fivefold_s45_boundary.md)、[Artin変形](../../notes/fivefold_ga_artin_variation.md)、[零pencil](../../notes/fivefold_s_zero_boundary.md)。b*の全被約六枝・全15通常交叉・四接平面支持と全非被約準素分解は区別する。負軸の非零点の全準素分解には上記の負斜線との比較を使う。零pencilの共鳴は一次微分の結果であり、Fitting重数をPoisson成分の重複度とは扱わない。一般法方向10のうち7は非零S重みである。

## b*の残る接平面の正則枝実現を排除する

```sh
python scripts/verify_fivefold_bstar_residual_branch.py
```

無指定で通常完全比較、`--write` で再生成する。全零直線Q0(a)と原点で可逆な104像frameを再生成し、aを残す有理関数体Q(a)上で重み1〜5の全方程式を消去する。重み2の線形帰結、p/kの一意な消去、二つの二次式とSylvester終結式を検証する。終結式の原点値は40/9。通常次数の有限jetを全環へ延長した計算ではない。

本文ではR同変正則グラフからx8=0、全零式h*g³=0からg=0を導き、`B[1/(a*x0)]=0` と矛盾させる。[相対障害ノート](../../notes/fivefold_bstar_residual_branch.md) を正本とする。この計算単独は正則枝の排除を扱う。全六枝の尽性と四平面の被約支持、S4/S5の非帰属は上記の符号付き曲線・負軸全接錐を併用して決定済みである。全接錐・準素分解の検証は末尾に示す。

## 六S型の五交叉層とS4の特別値

```sh
python scripts/verify_fivefold_s_pair_local.py
python scripts/verify_fivefold_s_intersections.py
python scripts/verify_fivefold_s24_local.py
```

無指定で証明書との通常完全比較、`--write` で再生成する。`s_intersections` だけはSingularが必要で、PATH・`SINGULAR` または `--singular /path/to/Singular` で指定する。他の二検証器はPython・SymPy・python-flintのみを使う。

- `s_pair_local`：全39固定式を二つの開で単元pivotにより消去し、S1/S2・旧型/S2の全固定idealをそれぞれ因数分解する。全11+16+99分解、非零層全体のH共役、全二node、normalization/導手、旧側有限元の全チャート作用を確認する。
- `s_intersections`：iを反転しない拡大chartとc−iを反転しない別chartを全飽和両包含で確認する。S3/S4・S4/S5の全(rz²)、S4のt=1全二重環、非零層の全H恒等式、特別t値0/−1/2のWeyl・shear同定を再計算する。
- `s24_local`：単元pivotで全固定idealを(jr,jz,z²)へ移し、全39式の包含と逆包含、係数の単元性を確認する。全T/G/H17/13/14、全11+16+99、全パラメータのH恒等式、P12/P15帰属、準素分解、Hilbert–Burch、長さ3・socle2のArtinian還元を再計算する。

正本は [二node](../../notes/fivefold_s_pair_local.md)、[二重交叉と特別値](../../notes/fivefold_s_intersections.md)、[S2/S4](../../notes/fivefold_s24_local.md)。全Poisson完成環の認識には実群作用・同変陰関数法を使う。固定部分だけの計算、有限jetの安定性、一般二重環の外挿ではない。各零パラメータと全S型境界の尽性は未決である。

## 全S固定部・六S型の一般モジュライ・S3の境界枝

```sh
python3 scripts/verify_fivefold_s_fixed_decomposition.py
python3 scripts/verify_fivefold_s_torus_moduli.py
python3 scripts/verify_fivefold_s3_boundary.py
```

三検証器は無指定で通常照合、`--write` で証明書生成を行う。固定部分の検証器はSingularも必要であり、PATHの `Singular`、環境変数 `SINGULAR`、または `--singular /path/to/Singular` で指定する。今回の計算はSingular 4.4.1を使用した。入力は現行repoのEuler模型・既存証明書のみで、scratchや探索中のprimary分解出力を必要としない。

- `s_fixed_decomposition`：全126重みからS固定16方向を再構成し、全39 Jacobi二次式を求める。明示17idealの幾何学的素性（線形2・階数4二次式5・有理graphとsaturation10）、相互非包含、全39式の所属、交叉の86生成元の平方所属をQQ上で確認する。開上の全idealが `(c+2i)(2c+i)D²` となる両包含、S4の11+16+99全方向分解、S5の全正則標本、両実族とH作用のrank15、定数評価rank10を確認する。8個の5次元固定成分ではU24共役による八T3 rayへの帰属、全接16、固定primeの接5、Hと合わせたrank16を照合する。
- `s_torus_moduli`：全normalizerの16固定座標への作用、六標準族の全Jacobi、中央化群による一意標準化、Weyl残余作用、スカラー作用、全126軌道とLie核、旧型の有限元の倍率−1・射影位数2・共役作用を確認する。全同型と全群の尽性・六商体は本文のtransporter還元と一意標準化を併用する。
- `s3_boundary`：P1の全有理曲線を正負二変数化し、全126重みと負係数の消滅次数、二軸の全Jacobi、負軸の二つの群補正、軌道込みrank15、固定した同変形式群チャートと軸上の交叉idealを確認する。全形式グラフの存在・最小素性と五つの全交叉は本文の形式逆写像・全局所次元・重みを併用する。

正本は [全S固定分解](../../notes/fivefold_s_fixed_decomposition.md)、[六S型モジュライ](../../notes/fivefold_s_torus_moduli.md)、[S3境界枝](../../notes/fivefold_s3_boundary.md)。三つとも証明書生成・通常照合・root通常照合PASS。rootは新二成分の定数評価を別実装でも計算し、八5次元成分のT3帰属と作用込み階数を独立に導いた。全S固定部の被約飽和は正確8成分だが、固定スキームの全primary構造や全Poisson成分の尽性は未決。S3指定枝が完成全体であることは上記の全六枝尽性から従う。

## P1の全局所環と三つのS型成分

```sh
python scripts/verify_fivefold_p1_component_exclusions.py
python scripts/verify_fivefold_s_torus_components.py
python scripts/verify_fivefold_p1_complete_local.py
```

三検証器は無指定で通常照合、`--write`で証明書を再生成する。Python・SymPy・python-flintと現行repo内のEuler模型・既存証明書を使い、scratchや会話履歴を入力にしない。三つとも生成・通常照合・root通常照合が成功した。

| 検証器 | 厳密計算と本文の分担 |
| --- | --- |
| `p1_component_exclusions` | 根基shear四方向の全作用rank、E/F/E′/F+全表示族の固定恒等式、評価Ξ8行列・三次minor・F十次式を確認。全成分閉包への排除は正規部分群と定数収縮の本文を併用 |
| `s_torus_components` | 五変数全Jacobiが(r²−1)(4kr²z+(u+v)²)=0に一致、S固定・全126方向の接/軌道・族rank15、全normalizerとr²不変、二つのrank10評価minorを再計算。成分性・全成分の分離・通常定数交叉W0は本文の正則性・構成可能像・閉性を併用 |
| `p1_complete_local` | Poisson直線Q+zN、全接15/G13/H14・族rank15、全normalizerのx75半不変、Cayley行列、全126重み・負冪消滅・Γ(0)=P1・法微分(1,−3/7)、定数評価rank10、P1→b*→p_aとp_a≃p_oを再計算。実曲線の存在は群作用による式から従い、有限jetの安定性を使わない |

正本は [閉条件](../../notes/fivefold_p1_component_exclusions.md)、[S1/S2](../../notes/fivefold_s_torus_components.md)、[P1全環・S3](../../notes/fivefold_p1_complete_local.md)。作用のsimilitude係数を含む正確な式はΓ_i=t^(1−w_i)(h^−*B(t))_i。独立なチャートLie微分・極消滅・全係数極限も照合した。

全局所次元15から全二法環を(uv,v²)と認識する証明、準素分解(v)∩(u,v)²、nil・深さ・Fittingの帰結は本文に置く。認証済み224成分のうちQ000通過は正確に172、全W0包含は正確に152。一般階数四の220成分中正確に206成分がq*を通り、全q*形式枝は少なくとも257。P1の唯一の通過成分はS3であり、b*の通過成分は正確6、p_a・p_oでは正確7。b*の全準素分解は末尾に示す。p_a と p_o の全準素構造は未決である。

## Ga型の全一般環・六次定数交叉・P1の入力

```sh
python scripts/verify_fivefold_qstar_negative_local.py
python scripts/verify_fivefold_brho_constants.py
python scripts/verify_fivefold_qstar_p1_local.py
```

三検証器とも無指定で証明書照合、`--write`で再生成する。Python・SymPy・python-flintと現行repo入力だけを使う。

| 検証器 | 有限計算と本文の依存 |
| --- | --- |
| `qstar_negative_local` | Q(a)上の全108像・14軌道・実a変形・正三法、a=2で固定した108行frameと全射影の正則な特殊化一致、重み2障害0・重み3障害3、重み4の全9単項式minor、実Euler厚化族のJacobi、長さ10・socle3を確認。全idealは同変IFTと実族による両包含。係数のa依存を保持し、特殊層へ延長しない |
| `brho_constants` | 全8変数評価恒等式、全L生成部分群の相対不変性、rank9 minor、六次式・正規化の三関係・導手商・Hilbert級数・q*の二点を確認。既約性・全正規化・導手・成分全体の形式枝下界には本文の平滑Pfaffian写像、grade2、Euler次数零延長、excellent性を併用 |
| `qstar_p1_local` | P1全接16・H14、評価Pfaffian(-10,4,-2,10,2)とΨ=−320、全14軌道変数を許したPoisson直線の係数から1を作る33項有理線形結合、Ga²固定全27方向の接核7・法像0を確認。C15_brho非帰属は全評価閉条件による。この検証器単独は非線形曲線や全環を扱わず、上のp1_complete_localと本文で決定する |

正本は [Ga型全一般環](../../notes/fivefold_qstar_negative_local.md)、[S型定数交叉と形式枝](../../notes/fivefold_brho_constants.md)、[P1排除](../../notes/fivefold_qstar_p1_local.md)。この三検証器に対応する基礎40成分ではQ000通過36・全W0包含31となる。現行224成分の個数は冒頭に記し、全Poissonの形式枝数と大域成分数を区別する。

## 境界の全閉切片・二つの新15成分・八次障害

```sh
python scripts/verify_fivefold_qstar_boundary_zero.py
python scripts/verify_fivefold_qstar_boundary_surfaces.py
python scripts/verify_fivefold_qstar_boundary_negative_geometry.py
python scripts/verify_fivefold_qstar_boundary_p1.py
python scripts/verify_fivefold_qstar_boundary_octics.py
```

無指定で証明書を照合し、`--write`で再生成する。Python・SymPy・python-flintとrepo内の既存入力を使い、探索キャッシュには依存しない。

| 検証器 | 計算と証明の範囲 |
| --- | --- |
| `boundary_zero` | 零・非正の全Kuranishi再帰、四つの実族/ribbonの全126Jacobi・選択像補空間への所属、原点単元分母、初期係数、準素交叉を検算。全idealの認識には本文の両包含・単元・Nakayamaを併用し、閉切片の厚みを全Poissonの一般厚みへ移さない |
| `boundary_surfaces` | 重み付きのSp1/Torus二実曲面の全Jacobi、同じ九法sliceの正確なグラフ座標、指定五組の素ideal和を確認。全法次元2と実曲面から最小素を認証し、他の形式枝は排除しない |
| `boundary_negative_geometry` | 全負族Jacobi、全一般G/H核、軌道＋族rank15とminor、一般Ga型、全Eulerによるb*/p_a/p_o/q*退化、定数評価rank10の非零minorを確認。既知成分からの分離、通常交叉W0、全成分性は本文の群論・既知全局所次元15・閉性も用いる |
| `boundary_p1` | S=ker(bρ)の全三族Jacobi、全正則標本の接15・G13/H14、族込みrank15、トーラス表現による既知型からの分離、定数評価と全Euler収縮によるq*包含を確認。この検証器単独では通常交叉の正確なidealを扱わない。後述brho_constantsで決定し、qstar_p1_localでP1を排除する。全有限群は未決 |
| `boundary_octics` | 全九法8jetの重み1ブロックを全単項式倍で閉じ、13524×720のexact Macaulay行列の階数656と初期単項式x0^4 x7 x8³を認証。K6にこの一式を加えたidealの根基は五つの二平面の交叉。全8次初期idealや全接錐の同定ではない |

正本は [全閉切片](../../notes/fivefold_qstar_boundary_zero.md)、[二実曲面](../../notes/fivefold_qstar_boundary_groups.md)、[新Ga成分](../../notes/fivefold_qstar_boundary_negative_geometry.md)、[新S成分](../../notes/fivefold_qstar_boundary_p1.md)、[八次障害](../../notes/fivefold_qstar_boundary_local.md)。この群の検証資産は基礎40成分・rank4共通39を支える。追加認証を含む現行全下界は224、q*通過は正確に206、Q000通過は正確に172、全W0包含は152である。既知集合内の通過数と全成分尽性を区別する。

## 新14二成分の定数交叉・全群・共通境界

```sh
python scripts/verify_fivefold_qstar_fourteen_constants.py
python scripts/verify_fivefold_qstar_fourteen_groups.py
python scripts/verify_fivefold_qstar_open_local_structure.py
python scripts/verify_fivefold_qstar_boundary_intersection.py
python scripts/verify_fivefold_qstar_boundary_groups.py
python scripts/verify_fivefold_qstar_boundary_local.py
```

無指定で証明書照合、`--write`で再生成する。元の全Euler代表のJacobi、全原点安定化群の線形像7方向と評価5方向からなる10行12列行列を再計算し、二つの非零minor `120`、`986175/512` を確認する。SymPyと疎多項式・Flintの別経路を照合し、rootの独立SymPy行列計算でも列符号を除き一致した。優越性から全W0への退化・通常scheme交叉を得る論証は本文を用いる。

`fourteen_constants` は二つの全退化曲面、共通軸の共役、共通境界代表の全接22・G/H軌道13も確認する。

`fourteen_groups` は全normalizerの二固有線保存／交換と三剪断変数を保持する。第二型の三乗根による全六枝から四枝を全Euler係数83で排除し、残る有限元の全126作用・位数2・共役・一次元法接作用を確認する。全群の尽性とスカラー分類は本文のnormalizer全被覆を併用する。有限代表と排除係数は別compound determinant実装でも一致した。

`open_local_structure` は二曲面の全u≠0における一定接階数と全二次余核、全グラフ差ideal(u²)、共通接Mを加えた軌道階数13→14を確認する。共通境界b_*の全九法・独立二次15式・grevlex33式、既知Sp1から共通軸への全二変数Euler退化も再生成する。Sp1帰属から下界15、p_aへの収縮から上界15となり、開軌道の全局所次元が正確15と決まる。全二重Poisson環は一定階数から全残余idealを認識する本文の補題による。二つの被約成分の全交叉は、次の全正負切片と形式枝の尽性を加えて決定する。

`boundary_intersection` は全126方向のR重み・直和を確認し、正六法の像消去を次数6まで行って全Jacobiへ再代入する。全正idealの15原始生成元・重み付きgrevlex24本・被約5曲線、全負切片の正確な多項式曲線を再生成する。六代表の全接・G/H軌道・全Lie核共同像、既知二曲面との全Euler一致、二素idealの和と交叉を有理数上で照合する。本文のR同変形式枝の尽性と合わせ、両被約成分の正則14次元性、全交叉C[[13,u]]/(u²)、被約和集合のA3型、導手・δ=2を得る。証明書には全正Euler多項式行と小生成系・階数証人を保持し、214中間式は再計算して個数・hash・生成性を照合する。

`boundary_groups` は全H/G安定化群、九法の有限トーラス・冪単作用、全中心化群残差を再計算する。重み4軸の非零点では全126方向の接17/G13/H14、全三法二次5式、実曲線F(t,K)=0への全Jacobi消滅、次数8多項式曲線、正則15次元標本とSp1への全126係数共役を確認する。実曲線への消滅と二次余核・Nakayamaで全ideal(a²,ab,b²,at,bt)を認識する。全群の尽性には本文の極大トーラス共役と中心化群還元を用いる。正切片Qの実有理曲線についても、全Jacobi・全接15・H14＋横断導関数の階数15、t=3標本の全Euler共役から既知C^{0,T}_{15,n}への帰属を確認する。曲線の分子40係数は検証器に固定入力として収録し、分母の原点値1と全多項式恒等式を再計算する。b_*への重み収縮と既存p_a/p_oへの退化により既知四成分通過を得る。

`boundary_local` は全九法Kuranishi再帰を6次まで行い、Q[x]/m^7の全残余idealを単項式倍で閉じる。R重みごとのexact Macaulay行列から最小生成数15/9/3/7/3、各次数初期部分の階数15/116/427/1204/2905、jet Hilbert関数1,9,30,49,68,83,98を再計算する。37式のgrevlex基底・Hilbert級数と、A3および二つのA2の素idealの交叉を求め、根基の両包含をべき乗所属でも確認する。これは全初期idealの次数6以下を生成する必要idealK6であり、全初期idealや全Poisson枝の認証ではない。巨大な全jet展開や探索キャッシュを入力にせず、コードから再生成する。

正本は [全定数交叉と共通境界](../../notes/fivefold_qstar_fourteen_constants.md)・[稠密軌道の全群](../../notes/fivefold_qstar_fourteen_groups.md)・[全交叉とA3型和集合](../../notes/fivefold_qstar_open_local_structure.md)・[境界群とSp1局所環](../../notes/fivefold_qstar_boundary_groups.md)・[六次必要ideal](../../notes/fivefold_qstar_boundary_local.md)。b*における全六枝・全通過成分・全15組の通常交叉は上記の全尽性で確定した。交叉の全大域境界は未決である。b*の全準素分解は末尾に示す。

## 開標本の次元15・新14二成分・群・葉閉包

```sh
python scripts/verify_fivefold_qstar_open_local.py
python scripts/verify_fivefold_qstar_open_components.py
python scripts/verify_fivefold_qstar_open_fourteen.py
python scripts/verify_fivefold_qstar_open_groups.py
python scripts/verify_fivefold_qstar_open_pencil.py
```

五検証器はPython・SymPy・python-flintを使い、無指定で証明書照合、`--write`で再生成する。Singularや探索時の出力を実行入力にしない。

| 検証器 | 計算と本文の証明の分担 |
| --- | --- |
| `qstar_open_local` | 全104像の五次消去、全jet idealの積閉包、40初期生成元、唯一の四次元支持の一般長さ1、全同変曲線三本と全接階数。上界15は重複度公式と同変正則枝の背理法を併用し、有限jetだけから全環を推定しない |
| `qstar_open_components` | 実二族の全Jacobi・接/G/H/族の階数、既知Sp1族への全126 Euler共役。H飽和と収縮によりp_oのSp1帰属と下界15を証明 |
| `qstar_open_fourteen` | 二代表の全接15/G13/H14、一法の二次非零障害、全安定化Lie内の全2次minor、rank4標本、p_aとq*への全Euler収縮。本文の一変数全ideal認識と軌道閉包の議論から相異なる真正14成分・一般全二重環を証明 |
| `qstar_open_groups` | 全126作用、法重みと冪単作用、全normalizer係数、Casimir作用。全群の尽性は極大トーラス共役と本文の中心化群計算を用いる |
| `qstar_open_pencil` | 全EulerからCasimirと五Pfaffian、Grチャート式、有限正規化の消去と行列式ideal、特異台の包含、導手恒等式を計算。正規性・導手逆包含・Stein分解・K_Z.C=1と非Q-Gorenstein性は本文の証明を併用 |

正本は [局所次元](../../notes/fivefold_qstar_open_local.md)・[新14成分](../../notes/fivefold_qstar_open_fourteen.md)・[全群](../../notes/fivefold_qstar_open_groups.md)・[葉閉包](../../notes/fivefold_qstar_open_pencil.md)。新14二成分の通常定数交叉は全W0と認証済みである。現行224成分の定数交叉の判定状況と包含数は冒頭を参照する。p_oの正確次元15とq*の18を区別する。

## 基礎開標本・新17幾何・捕捉閉集合

```sh
python scripts/verify_fivefold_qstar_open.py
python scripts/verify_fivefold_qstar_new17.py
python scripts/verify_fivefold_qstar_new17_pencil.py
python scripts/verify_fivefold_constant_capture_reduction.py
```

全て無指定は通常照合、`--write` は対応する小証明書の再生成。Python・SymPy・python-flintを使い、探索用Singular出力・build・旧会話には依存しない。

- `qstar_open`：全137式を再構成して基点を確認し、全Euler共役、全126接とG/H軌道、10法と104像の直和、全55組の括弧から14二次障害を再計算する。七平面への包含と標数0のHilbert次元4を確認する。逆包含は本文の全場合分け、全局所上界16は初期ideal包含を使う。七平面を全高次枝と認証する検算ではない。
- `qstar_new17`：全二平面のJacobi・全チャート括弧、対数座標と逆変換、全パラメータのLie非零minor、normalizer全係数・同型の十分性・有限代表の平方を確認する。全同型・群の必要性と有理不変体は本文の証明を用いる。
- `qstar_new17_pencil`：独立にEulerテンソルからCasimir・全五Pfaffian・大域二次式・既約性の係数を再計算し、pencil判別式・二次作用素恒等式・一般/特殊葉閉包の全Grチャート方程式を確認する。小さいcrepant解消、正規性、葉の閉包は本文の幾何的証明による。
- `constant_capture_reduction`：Segreの15小行列式のlex消去、七生成素idealとの両包含、追加元の6積と導手の27恒等式、Hilbert級数、半単純横断での正確な二平面idealを確認する。正規性・導手の逆包含・全étale完成環は本文の証明を併用する。

正本は [開標本](../../notes/fivefold_qstar_open.md)・[新17幾何](../../notes/fivefold_qstar_new17.md)・[捕捉閉集合](../../notes/fivefold_constant_capture_reduction.md)。基礎検証器の二次上界16は上記の五次・同変曲線とSp1帰属により正確15へ改善した。q*の全局所次元18は別点の結果である。

## 四pencil・全定数交叉・三次適合の検証

```sh
python scripts/verify_fivefold_qstar_pencils.py
python scripts/verify_fivefold_qstar_compatibility.py
python scripts/verify_fivefold_qstar_capture.py
python scripts/verify_fivefold_ef_constants.py
```

無指定が通常照合、`--write` が証明書生成。Python・SymPy・python-flintのみを用い、旧会話・探索キャッシュ・巨大展開式を入力としない。

- `qstar_pencils`：全126接方向と実法平面、全G/H軌道、四pencil全パラメータのJacobi、E16第一/M16/L15への全Euler共役、新17成分の全二Pfaffianと定数評価minorを検証する。成分性と既知成分からの分離、通常交叉Ω8には本文の幾何・非負gradingを併用する。
- `qstar_compatibility`：全137式を再構成する。7×7ブロック行列式−Δopen/3、全7変数の消去と非空基点、固定11変数切断、2002×3234のsyzygy係数行列と3003×3234の五次Macaulay行列を検証する。選択minorは32003を法として25400/18187。有理syzygyをQ上の逆行列で先に定義し、その全分母が同素数で可逆なことを用いる。全初期idealへのI8包含と射影切断により全局所上界24となる。全正模型の非空22変数開は重み4・5も全て保持する。
- `qstar_capture`：全L共変式、Δ・K、共通根条件A*、正規形での明示退化とrank4反例を確認する。全G/H軌道閉包からの捕捉の必要十分条件は、原点評価の連続性とétale正規化・付値の本文証明を併用する。
- `ef_constants`：Φを二元形式から生成し、判別式の除算、七Lie方向の指標、全F族の評価恒等式、E/E′/Fの10/10/9次minor、正規形移送を確認する。F横断正規化のscroll六minor・平方自由Gröbner初期ideal・導手六積も照合する。Φ既約性、全次数導手、被約F成分の非正規性は本文の証明による。

正本は [q*模型](../../notes/fivefold_qstar_local.md)、[全定数捕捉](../../notes/fivefold_constant_boundary.md)、[E/F交叉](../../notes/fivefold_ef_constants.md)。この部分の基礎40成分・rank4共通点39・全W0包含31は認証済み成分についての数であり、全相対準素分解と未知成分捕捉は未決である。

## q*の全相対模型・全正模型・定数幾何

```sh
python scripts/verify_fivefold_qstar_full.py
python scripts/verify_fivefold_qstar_positive.py
python scripts/verify_fivefold_qstar_geometry.py
python scripts/verify_fivefold_e_zero_boundary.py
```

全て無指定は通常照合、`--write` は対応JSONの再生成。Python・SymPy・python-flintを用い、ネットワーク、探索用build出力、展開済み巨大ideal、旧会話を入力としない。

`qstar_full`は全126の9+33+84直和、零重み4変数を保持する像行列と原点単元、全Euler対の残余標的366・保持座標137を再構成する。`--full-determinants`は任意の大きな行列式展開であり、通常の単元検証には不要。

`qstar_positive`は全29正方向の137式を毎回生成し、7二次CI、通常二次80式、三次延長障害、純重み2の全準素分解と四pencil、dim P*+≤15・二次式だけの中間上界28の入力を照合する。全三次適合を使う上記検証器により現行上界は24。全イデアル生成には本文のBianchi帰納を併用する。閉cutのnilや四枝を全模型へ読み替えない。

`qstar_geometry`は全接層38/39/40/42、L′の全評価・優越定数族・q*退化、E/F評価を検証する。この検証に対応する一般階数四の34成分の共通点とL/V/L′の通常scheme交叉Ξ8は、全群評価・非負gradingの本文証明と既存成分定理に依存する。

`e_zero_boundary`はΩ8のrank4全軌道、非零冪零rank2三軌道、全残余作用・除外条件、全Lie軌道、Ga5一意性の共通核、Ξ6四軌道と四退化曲線を照合する。全transporter還元と尽性は本文の群論を使う。水平零rank2全体は未分類。

正本は [q*の現行ノート](../../notes/fivefold_qstar_local.md) と [定数境界](../../notes/fivefold_constant_boundary.md)。全33相対primary分解と未知成分捕捉は未決である。

## 新二成分の定数交叉と定数軌道

```sh
python scripts/verify_fivefold_e_zero_constants.py
```

`--write` は `certificates/fivefold_e_zero_constants.json` の再生成、無指定は入力からの通常照合。Python・SymPy・python-flintを使い、探索キャッシュ・外部CAS・旧会話・ネットワークは不要。`fivefold_e_zero_second_model.py` は同じ検証器が呼ぶ再構成モジュールである。

第一族の九小行列式の全恒等式、全GL2・shear共変性、q*への全126 Euler収縮と軌道minor−20を検証する。第二では全二次四族R、明示5×5共役、全126方向の正則標本16/13/14/16、全五Pfaffian、評価minor−32、κ族のminor−60を再計算する。q*の全接42・軌道9・次数別接核、全安定化群の生成元の全Euler保存、Ω8の半単純水平層の五軌道型と全κでのG軌道10のminor−120も照合する。

交叉idealの整性は非負gradingの本文証明、全H飽和上の上界は点安定化群の全一次jetと評価の本文証明を併用する。Ξ6のSegre同定、Ω8の素性・特異台・正規性、全群の尽性とκ分類も本文の代数・群論を使う。計算器だけで全Poissonのprimary構造やq*の完成環を認証したものではない。正本は `sec:fivefold-e-zero-constants` と [現行ノート](../../notes/fivefold_e_zero_constants.md)。

## E全例外層の全環・新二成分・Q000非包含

```sh
python3 scripts/verify_fivefold_e_zero_local.py
python3 scripts/verify_fivefold_e_zero_components.py
python3 scripts/verify_fivefold_e_resonance.py
```

`e_zero_local`はθ=0の全126方向と13/14軌道・5/4法・108像、全実四族/三族、分母の原点可逆性、全初期式、正確法座標と次数、最小素交叉・正則列のcolonを再計算する。全環(ac,ad,ae,bcd,bce)および(AB,AC,BC,AD,CD)は、本文の全初期idealの両包含、gradingによるscheme交叉、同時平坦化とNakayamaを併用する。有限jetの安定化を使わない。

`e_zero_components`は新二族の全Jacobi、一般Lie核と独立minor、全接/G/H/族微分の正則標本、flatteningの4核と階数32、既知Mの行列式25953237402624およびK/Z標本を再計算する。`fivefold_e_zero_sp.py`の明示数体行列を入力に、第三曲線の全126 Euler共役を照合する。さらに全正三族の垂直二Pfaffian恒等零とQ000での両値−1を再計算する。全H不変性・閉性とQ000非包含は、根基を含まない二平面の開からLG(2,V/radω)へのG同変写像の証明による。コードでの15Lie場の保存は補助照合である。

`e_resonance`はQ(√3)上でθ=±1の全126方向・全二次余核、全実曲線と三曲面、共有軸、一般E′共役の全Euler係数とgrading保存を再計算する。u≠0の二枝nodeとu=0の三枝鎖の全idealは本文の同時平坦化・Nakayama、大域帰属E/E′/Vは次数一部分と閉性の論証を併用する。

三検証器はいずれも `--write` が証明書生成、無指定が通常照合。Python・SymPy・python-flintのみを用い、探索pickle・旧チャット・有限体・Singular・ネットワークを必要としない。

## 元E/F交点の全完成環・三枝尽性・埋込構造

```sh
python3 scripts/verify_fivefold_ef_full_local.py
```

既存の全81変数303二次式と零重み族Ψを全Eulerチャートから再構成する。重み二272行と重み四142行を第二トーラスで圧縮し、原点で非零のpivotだけで全28像・9像を消去する。dの指数が常に非負となることも確認し、dを逆にした計算へ置き換えない。全重み六17行のminor9/4と重み八の恒等零、十生成idealへの両包含、wを平滑化する座標変換、準素交叉・nilの階数3とannihilatorを照合する。形式消去の一意性、準素性・depth14、三大域成分Z1/E/Fの尽性と各成分の正則性は本文の証明を併用する。有限jet、c=d=0閉制限、探索pickleを全環の代用にしない。

Python・SymPy・python-flintのみを用い、`--write`が証明書生成、引数なしが通常照合である。全演算は有理数係数で行い、Singularを必要としない。

## F零定数正共鳴の全五枝Gorenstein環

```sh
python3 scripts/verify_fivefold_f_positive_zero.py
```

全126方向で13軌道・5法・108像の共通直和を再構成し、五実Poisson曲面と平方零ribbon、軌道補正の可逆行列、全法座標、非線形座標変換、旧法との関係と全二次余核を照合する。分母が原点で単元であることもassertする。L′/Lへの帰属はQ(i,2^(1/4))上の明示的な交代形式保存行列で全126 Euler係数を比較する。全idealの認識は実族・ribbonからの包含とNakayamaによる逆包含の証明を併用する。

五primary idealの交叉、nil=(bd)とannihilator、全被約・primary交叉、5×5交代行列のPfaffian・非主を含む全25個の四次小行列式、長さ6のArtin商を再計算する。最小自由解像・CM・Gorenstein性は本文とBuchsbaum–Eisenbudの完全性判定から導く。Python・SymPy・python-flintを用い、探索キャッシュとSingularには依存しない。`--write`が生成、引数なしが通常照合である。

## T*型八表示族の全同型・全群・有理幾何

```sh
python3 scripts/verify_fivefold_skew_moduli.py
python3 scripts/verify_fivefold_skew_geometry.py
```

前者は全15Lie方向の重みブロック・全パラメータrank条件、全Weyl作用、純χ冪単群、零χ有限跳躍、族間交叉を検証する。全transporterの尽性にはMilne Theorem17.10と本文の最大トーラス・正規化群の証明を併用する。後者は七log開と混合型の双方向逆写像・全十括弧・核・階数・全Casimir・Darboux対を確認する。全有理中心と葉の尽性は本文の整数格子・指数関数・定数項の論証による。第6・7族の全パラメータ以外は各定理の指定開に限る。

両検証器はPython・SymPy・python-flintのみを使い、`--write`で生成、引数なしで通常照合する。探索キャッシュを要しない。

## T*型第1/6/7三重交点の全環

```sh
python3 scripts/verify_fivefold_skew_triple_local.py
```

全126 Eulerの重みとJacobi微分、12根軌道＋11固定＋103非零重み像の直和、全固定21式を入力ソースから再構成する。新pivot64による五像変数の全有理消去、単元操作と形式平方根、三表示族の同座標制限、primary交叉とnilのannihilatorを照合する。全環へ戻す同変陰関数定理と大域枝の尽性は本文の証明を併用する。指定点と共通平面uw≠0のH軌道に適用し、uw=0へ延長しない。Python・SymPy・python-flintで再現し、`--write`が生成、引数なしが通常照合である。

## T*型四二枝交点の全環と埋込成分

```sh
python3 scripts/verify_fivefold_skew_pair_local.py
```

四標本の全126 Jacobi方向、全G/H軌道、12+11+103直和を再構成する。全固定21式から単元pivotで消去し、j=3,4は(ry²)、j=2,5は(rz,yz,z²,ry²)という全idealを認識する。両包含は全係数の所属と、逆向きの係数小行列式48/1572864等で検証する。準素交叉、nilのannihilator、二実枝の同座標表示、共通uw≠0のH正規化も再計算する。全環への同変消去とdepth・大域枝尽性は本文を併用し、uw=0を除外する。Python・SymPy・python-flintのみを使う。

## F零定数負共鳴の全三枝環

```sh
python3 scripts/verify_fivefold_f_zero_resonance.py
```

全126 Jacobi列、H軌道13・四法・109像の直和、二次idealと三線形primeの交叉、三実曲面の全Jacobi・共有軸・法微分、第三曲面の全正則標本を有理数上で確認する。全環の決定は本文の同時平坦化とNakayamaを併用する。第三曲面からVへの明示共役はQ(i,√2,√13)上で全126 Eulerを確認する。この検証器の正共鳴u=0側は四次までの初期障害と次元15を扱う。全ideal・五枝尽性は上記の専用検証器で決定する。探索pickleやSingularは不要。

## E/F交点の二つの低次元枝・共通交叉・閉制限

```sh
python3 scripts/verify_fivefold_ef_lower_branches.py
```

全七法模型のc=d=0を全Jacobiから有理消去し、重み2/4の28/9像行列・非零定数行列式・全残余idealとprimary分解を照合する。二つの実三族では全Jacobi・原点rank15・正則標本を再計算し、Q(√3,√6)上の明示群元で既知E/Fへの全126 Euler共役を確認する。三形式素の最小性は本文の次元論と唯一の最高次元Z1枝を併用し、共通交叉は同じ七法座標でidealの和を比較する。全七法ideal・三枝尽性・E/F単枝性は上記の全環検証器と本文で決定する。閉制限のnilをそのまま全環のnilmoduleと同一視しない。

Python・SymPy・python-flintを使い、`--write`で生成、引数なしで通常照合する。有限jetの延長推測や探索キャッシュを要しない。

## T*型8成分・F正共鳴全環・F+幾何・E/F交点の帰属

```sh
python3 scripts/verify_fivefold_skew_torus.py
python3 scripts/verify_fivefold_f_positive_resonance.py
python3 scripts/verify_fivefold_f_plus_geometry.py
python3 scripts/verify_fivefold_ef_component.py
```

全てPython・SymPy・python-flintによる有理数または有理関数の厳密演算であり、Singularと探索キャッシュを要しない。`--write` が証明書再生成、引数なしが入力からの通常照合である。

| 検証器 | 厳密計算 | 本文で併用する証明・適用範囲 |
| --- | --- | --- |
| `skew_torus` | 全126重みと固定11方向、全Jacobi21式、8個A3と既知8個A4の根基交叉、全接とG/H/族微分、二重成分の全固定消去と非零重み直和、全8の評価rank10 | 全方向の正則性・同変陰関数定理から15次元8成分。全normalizer T3と埋め込まれたトーラス型から相互・既知25成分との分離。7一般正則＋1一般二重。全A10包含は収縮補題を併用 |
| `f_positive_resonance` | 次数4の79係数実曲線の全Jacobiと法射影、全109像・14軌道・3法の直和、全二次余核、F+の全ribbon恒等式、第三枝の正則標本と全評価 | 三独立実曲線とribbonの閉埋込み、二次初期空間とNakayamaから全環(UV,W(U+V))。全u≠0へH移送。第三枝は新T*型第6成分に含めて数える。u=0には適用しない |
| `f_plus_geometry` | 全tでのEuler Jacobi、元の全十括弧、線形座標変換と有理Darboux変換の両逆、全Pfaffian・退化ideal、解析的第一積分、スカラー正規化 | 全t≠0,1の標準A5を扱い、有理導分の固有多項式から全中心C、Hamilton分布と指数多項式独立性から全アフィン葉。射影境界・全大域同型は未分類 |
| `ef_component` | 実四族の全Jacobi、全接16標本、群行列と逆元の全126Euler作用、Cartan外積とL1への完全一致 | 全空間の正則点の成分唯一性でH飽和=Z1。excellentな局所整域の被約等次元完備化から元交点のZ1自体の正則性。低次元枝の尽性・全primary構造は `ef_full_local` とその本文で決定する |

本文は `sec:fivefold-skew-torus`、`sec:fivefold-f-positive-resonance`、`sec:fivefold-f-plus-geometry`、`sec:fivefold-ef-component`。各証明書・現行ノートは同じ接尾語のファイルである。全8の評価優越性を含むこの入力から全定数A10包含26成分が得られ、E/E′・新14二成分・新Ga成分の優越評価を加えた基礎集合では31成分である。旧S型の六次交叉も加えた基礎40成分内ではQ000通過36、rank4共通39となる。新S1〜S5も含めた現行の全下界57と各包含数は冒頭を参照する。

## F正共鳴の一般二重成分とL′稠密軌道の全幾何

```sh
python3 scripts/verify_fivefold_f_plus_local.py
python3 scripts/verify_fivefold_lprime_stabilizers.py
python3 scripts/verify_fivefold_lprime_leaves.py
```

いずれもPython・SymPy・python-flintを用い、Singularは不要。`--write` が再生成で、引数なしは入力からの通常照合である。

| 検証器 | 厳密計算 | 全結果へ必要な証明・限界 |
| --- | --- | --- |
| `f_plus_local` | 全パラメータJacobiと追加kernel N(t)、全接16・G13/H14・群と曲線のrank15、全二次余核(y²)、全Ga²作用、評価優越minor20825/2 | 実族と一様接階数からI⊂(y²)、非零二次から全環を認識。一般厚み2で既知24成分から分離し下界25。全A10包含は既存収縮補題を併用。正共鳴t=0の全環は上記専用検証器と三曲線・ribbonの証明を併用 |
| `lprime_stabilizers` | 全Euler復元と正則標本、12項代表への共役、全normalizer二成分の必要十分式、射影の符号商と反転積法則 | 全G=Gm、全H=Gm⋊μ2、非零倍の同型λ²。安定化Lieの固有値重複によるL/Vとの独立な分離。境界群は未分類 |
| `lprime_leaves` | 全十括弧、二段の座標変換と全逆写像、全五方向Casimir、非退化log行列 | 純超越体から全中心C(h)、積開の連結性からGm4葉、Laurent定数項から有理Darboux対なし。任意scalar倍ではlog係数も同比率で変わる。射影境界の葉は未決 |

本文は `sec:fivefold-f-plus-local`、`sec:fivefold-lprime-stabilizers`、`sec:fivefold-lprime-leaves`、現行ノートは [F+](../../notes/fivefold_f_plus_local.md) と [L′](../../notes/fivefold_lprime_geometry.md)。

## 全二平面の同型・全局所環・E′/L′成分

全同型条件・全安定化群、FのJordanと負共鳴の全環、新E′成分は次で再現する。

```sh
python scripts/verify_fivefold_ef_moduli.py
python scripts/verify_fivefold_f_jordan_local.py
python scripts/verify_fivefold_f_minus_component.py
```

Python、SymPy、python-flintを用い、Singularは不要。いずれも `--write` が証明書再生成である。`ef_moduli`は全normalizerの126 Euler作用から必要十分なtransporter条件・有限元を検査し、本文のnormalizer尽性と一般有限写像の次数論を併用する。`f_jordan_local`は全126方向・全二次余核・実族・全Jordan直線の接階数を扱う。負共鳴の曲線は `f_minus_component.curve` を共有し、110像方向だけの補正という全Euler分解により全残余idealを(xy)と認識する。この検証器は正共鳴u≠0の局所次元15と二次余核を与える。全idealの決定には上記 `f_positive_resonance` と実曲線・ribbon認識を用いる。

`f_minus_component`は曲線全Jacobi、全接15・G/H13/14・Hと曲線のrank15、全Ga²作用、E normalizerの両成分に対する非零線形係数障害、Q000への退化の全126係数を再計算する。新C^{E′}_15の成分性と他の全既知成分との分離には、本文の稠密構成可能像と全安定化normalizerの議論を併用する。

L/Vのh=0一般部分と第三枝は次で再現する。

```sh
python scripts/verify_fivefold_lv_jump_local.py --singular /path/to/Singular
python scripts/verify_fivefold_lv_jump_local.py --singular /path/to/Singular --export-uniform build/lv-jump-uniform.sing
```

全127式を再構成し、19像・6法の三次消去、真正三次式、三つの実枝、二次元交叉上の一様な二次階数、全環のprimary分解、第三正fiber枝の全126方向での正則標本・G/H14/15を検証する。Singular 4.4.1を用いる。一様階数はQ(B)上の全行簡約と非零minor、重み作用により証明し、有限標本の一致だけで済ませない。実三枝のidealへの包含・一様階数・Nakayamaから全P+環(ab,rw,a²r,ar²)を得る。新C^{L′}_15の大域分離には、既知成分の一般軌道次元とL/Vの稠密軌道評価fiber成分唯一性を併用する。この構成とF+で得る25成分に、T*型8成分とE型新16二成分を合わせると35成分となる。q*の新17成分を含む現行下界は40であり、全体の整理は本書冒頭と課題別ノートを参照する。

元D_E∩D_Fの全接19の交点は次で扱う。

```sh
python scripts/verify_fivefold_ef_intersection_local.py
python scripts/verify_fivefold_ef_intersection_local.py --export build/ef-intersection-full.sing
```

通常照合とexportはSingularを要しない。全126方向を12軌道・7法・107像へ分け、二トーラスの重みにより負33像を正確に除く。残る81変数の全954係数式の線形spanは303二次式、線形階数74である。二次・真正三次初期式と三平面の根基に加え、全Jacobiを満たす実四パラメータ有理族から局所次元16を得る。全補正の像補空間所属と形式逆写像により正則四法枝を構成し、初期idealの一般長さ1から唯一の最高次元枝と全HS重複度1を証明する。この検証器は全81変数模型をexportする。最小七法の全分解・全枝尽性・埋込構造は専用の `ef_full_local` と本文で決定する。G/H階数証人は独立コピーとし、後続の族方向追加によって証明書が変化しないことも検査する。

正本は `sec:fivefold-ef-moduli`、`sec:fivefold-f-jordan-local`、`sec:fivefold-f-minus-component`、`sec:fivefold-lv-jump-local`、`sec:fivefold-ef-intersection-local`、証明書は同じ接尾語の `certificates/fivefold_*.json`。以下の既存計算を入力・比較に用いる。

```sh
python3 scripts/verify_fivefold_ef_linear_family.py
python3 scripts/verify_fivefold_ef_global.py
python3 scripts/verify_fivefold_ef_leaves.py
python3 scripts/verify_fivefold_ef_strata.py
python3 scripts/verify_fivefold_lv_strata.py --singular /path/to/Singular
```

各検証器の再生成は `--write` を付ける。最後の検証器だけSingularを要し、PATH上にあれば `--singular` を省略できる。全正模型を再構成するL/V計算と、全Jacobiの多項式Smith形を計算するE/F接層別は、他の三つより時間を要する。保存JSONは結論の代用品ではなく、全入力から再計算して一致を確認する対象である。

| 検証器 | 厳密計算 | 本文で併用する論証と限界 |
| --- | --- | --- |
| `ef_linear_family` | Eのt≠0、Fのz(7s−ℓ+z)≠0で全Euler往復・Jacobi・分裂Lie作用・同時重み・F Jordan層・全Ga²作用、同じアフィンLie型を持つ二点の全接19/15・軌道比較 | 稠密開の一次化。Lie中心と有理Poisson中心を区別し、除外境界や全同型を扱わない |
| `ef_global` | 全二平面の偏極Jacobi、全126接とG/H・族rank、実Ga²、等方不変量、正fiber出発点 | 全正則点と優越性から二大域成分、一般安定化型で既存20成分および互いを分離。D_E/D_Fの既約性から全体包含、22下界と21 rank4成分のQ000所属 |
| `ef_leaves` | 全(u,v)の十括弧・逆座標・重み核・Pfaffian・Darboux・F Jordan・dilation | Hamilton分布と整数核による全中心・葉、指数多項式独立性、RosenlichtとLürothによるH有理商曲線。明示商体と全同型は別のef_moduliを併用 |
| `ef_strata` | u=0/1の全Jacobi・G/H・族のSmith形、QとQ(√3)の直接特殊化 | dilationにより全u、Smith因子により全複素vを尽くす。接跳躍だけから枝数・全primaryを推定しない |
| `lv_strata` | 全127式、重み付き拡大、二つの核とminor2、先頭52行が全127行を生成すること、余核annihilatorと根基、全Smith、混合Hessian | Nakayamaで全rank跳躍支持、閉nodeと認証補題でP+の正確node開。全126方向のnodeを同じ開全体へ延長しない |

対応する証明書は同じ接尾語の `certificates/fivefold_*.json`、本文は `sec:fivefold-ef-linear-family`、`sec:fivefold-ef-global`、`sec:fivefold-ef-leaves`、`sec:fivefold-lv-strata`。現行の座標・着手法は [E/Fの幾何](../../notes/fivefold_ef_geometry.md) と [L/V境界](../../notes/fivefold_lv_boundary.md) を参照する。

## Q000からの最短再開

全127式を生成する計算と、標本・チャートの適合式を使う計算を選ぶ。これらの通常照合は既存証明書を上書きしない。

```sh
python3 scripts/verify_fivefold_positive_model.py
python3 scripts/verify_fivefold_component_directions.py
python3 scripts/verify_fivefold_lv_positive_local.py
python3 scripts/verify_fivefold_lv_components.py
python3 scripts/verify_fivefold_lv_evaluation_fibers.py
python3 scripts/verify_fivefold_linear_cover.py
python3 scripts/verify_fivefold_global_syzygies.py
```

全idealの作業用出力は次で得る。`build/` は追跡しない。

```sh
mkdir -p build
python3 scripts/verify_fivefold_positive_model.py --export build/q000-positive.sing
```

`component_directions` はL/Vの全25正法座標と像補正を再構成し、全Jacobiと独立再生成した127式への代入をQ(√7)上で確認する。両者ともx19=1/4、x4=0で、重み付き倍率ε=4によりx19=1へ移る。これは実在標本の確認であり、チャート全体の分解ではない。模型の再構成に必要な他スクリプトはPython importで呼ばれるので、先に全検証器を手動実行する必要はない。

## L/Vの局所環と小さい共通消去チャート

```sh
python3 scripts/verify_fivefold_lv_positive_local.py
```

通常実行は全127式を再生成して既存模型と照合し、両標本の全式への所属、全25変数Jacobianの階数21、非零21小行列式と全127行を消す4本のkernelをQまたはQ(√7)上で確認する。選択21行は重み三以下にあり、x19=1切断の接次元は3である。全25座標から全Eulerテンソルを再構成し、既存の厳密共役標本との一致、全126方向の接次元15、G/H軌道14/15、定数評価rank8も照合する。正則性・全スキームGa3積分解・低重みidealの局所一致・成分の帰属と原点完成の整性には [本文の証明](../../papers/sections/fivefold-lv-positive-local.tex) を併用する。

同じ検証器は重み三模型の48×3行列Mから0始まり行(1,3,30)を選び、3×3行列AとΔ=det AをQ上で再構成する。adjugateの全恒等式、5次の3分子、両標本でのΔ=−192とy復元を確認する。全127式の巨大な代入展開を実行したという意味ではない。D(Δ)で全方程式を移す際、残る適合式は高々6次、高重み式をΔ²で払うと高々10次・11次になる。既存のB19による8次・9次より次数は上がる一方、行列と係数は小さい。D(Δ)はx19開全体の被覆ではない。

既存の証明書生成と通常照合は、ともに全再計算を実行してPASSした。小pivotは別実装のSymPy行列式・adjugateでも独立照合し、本文の全スキーム積分解・局所ideal一致・形式枝の論証も別担当が読解監査した。`--write` はこの小さい証明書の再生成であり、再生成後に上の通常照合を行う。Python・SymPy・python-flintを使い、Singularと探索キャッシュは不要である。大きい分子や展開idealは保存せず、選択行、A、Δ、次数・項数・ハッシュを保持する。全x19開の分解、零重みの全相対依存は未実施である。

## L/Vの全成分表示・交叉・稠密軌道の全評価fiber

```sh
python3 scripts/verify_fivefold_lv_components.py
python3 scripts/verify_fivefold_lv_evaluation_fibers.py
```

`lv_components` は全127式を一度再構成し、LのA4多項式グラフとVのVeronese錐の有限多項式表示へ恒等代入する。全25標本座標、七座標の復元、Veronese写像の核と六小行列式の相互ideal簡約、三対角開、Vのt=0の平方零nilradical、L/V交叉を厳密確認する。さらに被約和集合の五二次式・三所属恒等式、t非零でのQw=0への双方向表示、Artin商の三次以上の消失と乗法対を確認する。閉像の成分性、正規性、CM・Gorenstein性、nodeと全P+の区別には [本文](../../papers/sections/fivefold-lv-positive-local.tex) を併用する。

`lv_evaluation_fibers` は元標本からcanonical全126係数への共役を再計算し、原点・評価を固定する全群、gammaの全残留作用不変性、両標準形の全十評価係数、Lのb=0除外とprimitive gcd、Vの二次式の一般非退化性、chart境界上のgood非零gamma点を確認する。有理評価点表示の補助恒等式も保持する。全chart外を含む整性・根順序有限étale被覆・連結torsor・全安定化群商の忠実平坦下降は [本文](../../papers/sections/fivefold-lv-evaluation-fibers.tex) の証明による。

両検証器はv0.37で `--write` と通常照合がPASSし、別担当が本文とコードを独立監査した。Python・SymPy・python-flintのみを使い、Singular、探索キャッシュ、旧ノートを必要としない。全P+の成分尽性・primary構造、全軌道閉包の境界fiberの尽性は証明していない。

## 交叉の全node・境界軌道・頂点・七座標閉制限

```sh
python scripts/verify_fivefold_lv_intersection.py
python scripts/verify_fivefold_lv_orbit_boundary.py
python scripts/verify_fivefold_lv_vertex.py --singular Singular
python scripts/verify_fivefold_lv_graph.py --singular Singular
```

いずれも `--write` が証明書生成、無指定が再構成後の通常照合である。前二つはSingularを使わない。
後二つではPATH上のSingularか実行ファイルの絶対パスを指定する。探索キャッシュは再現入力にしない。

| 検証器 | 実際に再構成する内容 | 全結果へ必要な本文の論証 |
| --- | --- | --- |
| `lv_intersection` | 全127式と交叉被覆の127×25多項式Jacobian、全例外標本、非零20minor、cokernel mixed Hessian、グラフ外接方向、E/F四点の全所属と非零22minor | 閉nodeのidealへの所属から全idealを決める認証補題。E/Fの三次元閉像と全正則標本による成分同定 |
| `lv_orbit_boundary` | 全126 Euler方向、二実曲線の全接、軌道14・全接16・評価rank8、全136二次括弧の余核像、九項標準形と全normalizerの必要十分条件、E/F六標本の全接・軌道・評価 | 実際の群作用族の形式像から全Poisson nodeを決定、Γの既約性・次元による稠密軌道、全群の正規化の尽性。補助E/F標本から大域帰属は推定しない |
| `lv_vertex` | 全127式、全Jacobian rank10と接核15、41二次初期式、Q上177本のGröbner基底、最高標準座標空間・局所長さ1/4/1、根基曲線と全Euler共役 | 二次模型からdim≤4/e≤6、既知L/VとC^K_17固定fiberによる下界、加法式による最高次元三枝と第三枝の正則性。低次元枝は未決 |
| `lv_graph` | 全127制限と16生成元の相互所属、四素idealの交叉、nilradicalのannihilator・平方零、六項primary交叉、t/hによるideal商、Hilbert級数、E/Fの線形・非退化二次形式 | p-primary性、次数付きnilmoduleの直和、全P+成分性にはintersectionのrank22証明書を併用。全閉制限と全P+の厚みを区別 |

数学的証明の正本は [交叉](../../papers/sections/fivefold-lv-intersection.tex)、
[大域境界](../../papers/sections/fivefold-lv-orbit-boundary.tex)、
[頂点](../../papers/sections/fivefold-lv-vertex.tex)、
[七座標閉制限](../../papers/sections/fivefold-lv-graph.tex)。
各新証明を別担当が読解監査した。全方向の理論を有限体や数値近似で置き換えていない。

E/Fの三標本の補助計算は、次で通常照合する。

```sh
python scripts/verify_fivefold_lv_linear_samples.py
```

`--write` が生成である。入力は `certificates/fivefold_lv_orbit_boundary.json` の指定三点の全Euler係数と半単純安定化生成元。
有理な交代形式保存行列、全Euler変換、一次十括弧とJacobi、導来次元3・可換性、中心零・Killing階数2、
可換商liftと三つの同時重みを再構成する。行列変換はQ上、E標本の同時対角化はQ(√3)上で行う。
入力と直接依存ソースのSHA256も照合する。Singularは不要。
この補助検証器は三標本を扱う。全族の稠密開の一次化・大域帰属は、上記の別検証器と本文で証明する。
三標本固有の表示は保持し、稠密開全族の一次化・大域帰属・中心と葉は [E/Fの現行ノート](../../notes/fivefold_ef_geometry.md) を参照する。

## 定数交叉と零基底の実標本

`verify_fivefold_constant_intersection.py` は全原点安定化群の一般行列と一次jet、二元形式の全線形・shear変換、L/V標準形の全評価恒等式、四小行列式、全定数直線の包含と八次元稠密性を検証する。`verify_fivefold_constant_determinantal.py` は小行列式・Hilbert–Burchのsyzygy・全Segre正規化写像・三積式・六導手恒等式・局所根被覆・三単根標本の座標軸idealを有理数上で再構成する。整性・全正規化・導手・一般三単根領域の完成環には本文の証明を併用し、別担当も証明を読解監査した。両検証器は証明書生成と通常照合がPASSした。全正規化の積表・自由加群表示も生成・通常照合がPASSした。別担当も全正規化の証明とコードを独立監査し、通常検証を実行してPASSした。

## x4軸の実点の全局所上界20

`verify_fivefold_x4_point.py` は全126 Euler方向から微分階数97・全接29・G/H軌道11/12・全H法17を再構成する。14二次式、真正な追加35初期三次式、Q上の七閉集合による被覆を全包含と三乗所属で検証する。標数32003で各制限の完全な標準基底を計算し、先頭単項式からも次元8/8/8/6/6/6/7を独立確認する。全分母が同素数と互いに素であることと、各次数の関係行列の階数不等式により、標数零の法次元≤8、全局所次元≤20を得る。全方向からの通常照合を別担当も独立実行し、本文の局所積分解・三次初期式・Q被覆・Hilbert関数比較を読解監査した。通常全再計算・証明書照合はPASSした。七つの全形式枝や正標数と標数零の次元一致を主張しない。


## 全syzygy加群と大域適合式

`verify_fivefold_global_syzygies.py` は全重み三模型を有理数から再構成する。既存753次非零小行列で有理数上のsyzygy基底を定義し、303本の一次係数と103本の選択二次係数の生成性に使う6082次小行列式を標数32003で再計算する。剰余は10370である。303四次式の独立性に使う1081次小行列式の剰余は25127である。全分母は32003と互いに素。Q上の上界6082と生成次数2/3のTor論証を併用し、有限体の非零性をQ上の下界へ用いる。証明書生成・通常照合はPASS、別担当がTor・局所化ideal等式・大域根基一致・四次独立性を読解監査した。最小追加本数103や有限体での消失の標数零への持上げは主張しない。証明書は選択小行列の添字を保持し、巨大な有理係数展開を保存しない。Python・python-flintを使用し、Singularや探索キャッシュは不要。


## 通常照合のコマンド

着手課題に必要な検証器を選ぶ。これは一括実行を必須とする順序ではない。

```sh
python3 scripts/verify_intrinsic_fivefold.py
python3 scripts/verify_fivefold_radical_fixed.py --singular Singular
python3 scripts/verify_fivefold_full_local.py --singular Singular
python3 scripts/verify_fivefold_constant_strata.py
python3 scripts/verify_fivefold_first_obstructions.py --singular Singular
python3 scripts/verify_fivefold_quadratic_obstructions.py --singular Singular
python3 scripts/verify_fivefold_cubic_obstructions.py
python3 scripts/verify_fivefold_radical_direction.py --singular Singular
python3 scripts/verify_fivefold_rank_three.py
python3 scripts/verify_fivefold_linear_cover.py
python3 scripts/verify_fivefold_global_syzygies.py
python3 scripts/verify_fivefold_compatibility_bound.py
python3 scripts/verify_fivefold_positive_model.py
python3 scripts/verify_fivefold_constant_core.py
python3 scripts/verify_fivefold_constant_intersection.py
python3 scripts/verify_fivefold_constant_determinantal.py
python3 scripts/verify_fivefold_component_directions.py
python3 scripts/verify_fivefold_x4_point.py --singular Singular
python3 scripts/verify_fivefold_kernel_boundary.py --singular Singular
python3 scripts/verify_fivefold_kernel_stabilizers.py
python3 scripts/verify_fivefold_kernel_casimirs.py
python3 scripts/verify_fivefold_kernel_moduli.py
python3 scripts/verify_fivefold_casimir_field.py
python3 scripts/verify_fivefold_affine_nonintegrable.py
python3 scripts/verify_fivefold_cubic_thickness.py
python3 scripts/verify_fivefold_affine_thickness.py
python3 scripts/verify_fivefold_affine_moduli.py
python3 scripts/verify_fivefold_rho_strata.py
python3 scripts/verify_fivefold_rho_leaves.py
python3 scripts/verify_fivefold_negative_point.py
python3 scripts/verify_fivefold_negative_crossing.py
python3 scripts/verify_fivefold_rho_stabilizers.py
python3 scripts/verify_fivefold_rho_zero.py
python3 scripts/verify_fivefold_rho_zero_completion.py
python3 scripts/verify_fivefold_rho_zero_torus.py
python3 scripts/verify_fivefold_rho_one.py
python3 scripts/verify_fivefold_torus_geometry.py
python3 scripts/verify_fivefold_torus_moduli.py
python3 scripts/verify_fivefold_zero_decomposition.py
python3 scripts/verify_fivefold_zero_global.py
python3 scripts/verify_fivefold_one_branches.py
python3 scripts/verify_fivefold_one_positive.py --singular Singular
python3 scripts/verify_fivefold_one_moduli.py --check
python3 scripts/verify_fivefold_one_stabilizers.py
python3 scripts/verify_fivefold_one_m_leaves.py
python3 scripts/verify_fivefold_one_leaves.py
python3 scripts/verify_fivefold_zero_residual.py
python3 scripts/verify_fivefold_zero_b_open.py
python3 scripts/verify_fivefold_zero_exhaustion.py
python3 scripts/verify_fivefold_sp_geometry.py
```

## 検証器の範囲

| 検証器 | 厳密計算と本文の証明への入力 |
| --- | --- |
| `verify_fivefold_constant_strata.py` | 全126基底の別開座標、半単純水平定数の群作用、全パラメータの微分行列の単位操作と跳躍ideal(α−1,β−1)、全450括弧像上の次の微分と127次元障害商を検証。Bianchiの全重み帰納法で生成本数上限127を得る。高次生成式全展開・最小素分解は未実施 |
| `verify_fivefold_first_obstructions.py` | 全126基底から22正重み法方向と最初の三二次障害を再生成。Hessian階数18/10/10、共通radical次元1、三つの7×7小行列式のP2上の共通零点不在を三chartのunit idealで検証。incidence次元とCI・Serreの証明を併用し、正規整完全交叉dim19・次数8を得る。全Poisson局所ideal・全通常接錐の既約性は主張しない |
| `verify_fivefold_quadratic_obstructions.py` | 全126方向・全28法・全406偏極対から通常二次57式=3xx+48xy+6yyを再構成。零重み交叉81対の消滅、平方零nilradicalの余核表示、双対行列の二射影chartの加群等式から全M階数3/2/0と支持K≅A3を検証。二次障害環と全接錐を区別 |
| `verify_fivefold_cubic_obstructions.py` | 全126方向から重み三の108係数、raw rank59、二次倍66、新49=48xy+純三次1を再構成しideal生成の両包含を検証。K制限ideal、rank3開の45適合minor、e12の第二jetと第三jet不整合、六次拡大minor値−58/3を確認。零重み復元の全接錐排除と局所上界31は本文の重み証明を併用 |
| `verify_fivefold_radical_direction.py` | K上の全六法閉制限を全重み8まで計算し、h(h+rs)の二A3枝と原点支持の平方零nilradical長さ2を決定。実三族の全126接17/16・G15/H16・族込み17/16から新17/16全成分を認証。既存T固定成分の全点G≤12による分離は本文を併用。rho曲線の全Jacobi、全四法制限と自由因子不存在も検証 |
| `verify_fivefold_rank_three.py` | 全重み三式をQ上で再構成。固定22×6線形切断、全Jacobian小行列式と45六次適合式について、次数10の選択3003次小行列式をmod32003で再計算。分母と非零値を確認し、本文の射影次元・Serre・全接錐の論証により必要CI18の正規整性と全局所次元≤29を得る |
| `verify_fivefold_linear_cover.py` | 次数二759×1056行列の階数753を有理数上の上界と非零小行列式で証明し、十九個のBℓM=ℓ²IをQ上の全係数で照合。全チャートとnilmodule有限核の長さ17は本文の加群論を併用 |
| `verify_fivefold_compatibility_bound.py` | 全重み三を再構成し、22×11切断の単射性、198次小行列式6599と次数五の3003次小行列式28518（mod32003）を再計算。有理定義の330一次syzygy、全非零切断点rank3、射影次元論と全接錐への持上げにより全局所上界24 |
| `verify_fivefold_positive_model.py` | 零基底の全25正法方向と像88方向、全127生成式（重み別3/49/64/11）、全次微分の階数、五つの標本の直接Jacobiを再構成。全ideal生成性は本文のBianchi帰納。`--export build/q000-positive.sing`で全idealを任意出力。全相対零重み依存や最小生成本数は主張しない |
| `verify_fivefold_constant_core.py` | 十七成分のEuler標本・評価写像の十次非零小行列式、Ga成分の全三パラメータ評価、L/Vの全係数変換とγ退化を確認。全A10/定数直線の含有と十九通過成分は本文の優越性・閉性・既存成分認証を併用 |
| `verify_fivefold_kernel_boundary.py` | q*の全126固有方向、像107・軌道15・法4、全重み8までの有限像消去、全ideal=(XY,XZ,XT,YZ,ZT)をSymPy/Singularで確認。三枝の実標本の全接17/16/16、G/H15/16、Euler縮約階数22/32/28と対合を再計算。本文と併せ独立な16次元成分・正確三通過成分・滑らかな交叉を得る |
| `verify_fivefold_kernel_stabilizers.py` | 全126方向からP17を再生成し、Q[r,s,c,c^-1]上のLie恒等式、実大域行列の交代形式保存、有理ODE・初期値・Jと正規化公式を確認。三標本では全チャート多項式の引戻しを照合。同型の十分条件と一パラメータH表示を検証し、必要性と全有限群は次の検証器・本文で扱う |
| `verify_fivefold_kernel_casimirs.py` | 二既存証明書の完全Euler係数から全パラメータJacobiとPfaffianを再計算。三次切断125次元・微分写像rank124、全係数のG、alpha=F dG−3G dF、pi(alpha)=0を確認。三新成分の一般元の大域有理Casimirを本文のH飽和と組み合わせる |
| `verify_fivefold_kernel_moduli.py` | 全126方向からの再構成、全テンソル変換、任意GL2・根基倍率の共変性、二元三次式と判別式、実際のS3生成行列・倍率±1・群関係を有理数上で確認。全同型の必要性・尽性は本文の順序付き二平面の内在的復元と併用し、crs≠0でH分類J、G分類(J,c⁴)、全群μ3/S3を得る |
| `verify_fivefold_casimir_field.py` | 既存Casimir証明書を再生成して完全照合。三族のGの縦次数2、全パラメータの指定基底点での二次式、Q[t]上の非零行列式を確認。本文の幾何学的整性・相対代数閉性から全中心C(f)、一般Uファイバー一葉を得る |
| `verify_fivefold_affine_nonintegrable.py` | 全126方向から五族を再構成、全Jacobi、Ga1固定、Q(p,q,s,t,γ)上のH＋族rank17、全六法方向の三次初期26式とGB・冪所属・Artin長15、Q(p,q)上の全Jacobi微分rank105を確認。本文と併せ新17全成分・一般重複度5≤m≤15を認証。全座標変換も検証し中心C・指数関数の稠密葉の証明を支える |
| `verify_fivefold_cubic_thickness.py` | rhoの全126重み方向と16法表現、実qλ族、全接16・軌道14・族込み15、全パラメータの二次補正とt³可除性・非零三次障害を有理数上で確認。本文の相対陰関数定理と両包含から全完成環C[[14,z,t]]/(t³)、新15全成分・一般重複度3を得る |
| `verify_fivefold_affine_thickness.py` | Q(p,q)上の全105像と4法を再構成。定数Artin環Aの全乗法・Hilbert(1,4,7,3)・長15・socle4、A係数の全Jacobi、全Euler係数の基点正則性と126微分同型を確認。本文の全射と全次数Hilbert上下界から全完成環C[[17]]⊗A、唯一成分・CM型4・一般重複度15を得る |
| `verify_fivefold_affine_moduli.py` | 基底零因子、実大域行列、全十括弧の全パラメータ変換、正規形、H不変量(D,Z)とG不変量(D,A,B)、Gaと特殊反転有限商、t=0の多項式Casimir座標を確認。全同型の必要性は本文の全自己同型還元と併用 |
| `verify_fivefold_rho_strata.py` | Q[lambda]の全重みSmith形から正確8接層。正常化群の全係数と反転、全lambda同型、二共鳴点の109像方程式の厳密消失と残余両包含、primary交叉、新15成分の全接・軌道と負共鳴のH Lie特性多項式を確認。rho由来の成分を認証（現在の下界24は他の認証結果と併合） |
| `verify_fivefold_rho_leaves.py` | qlambda全族と二共鳴代表の多項式積表示・逆写像・全括弧、負共鳴代表の全PfaffianとCasimir・有理逆写像を確認。二次/三次切断表示と本文の有理座標体から四成分の全中心C(h)、指定開の全葉、一般閉包の有理性を得る |
| `verify_fivefold_negative_point.py` | 全126方向の109像・15軌道・2法、全二次像商rank3と非零minor、Poisson直線と各軌道を確認。Nakayamaを併用して全環C[[15,x,y]]/(x,y)²、一般重複度3・CM型2・独立な15次元成分を認証。全多項式座標・中心・標準chart葉・一般有理閉包も確認 |
| `verify_fivefold_negative_crossing.py` | 二トーラス全126重み、108像・14軌道・4法、zv/zwの全二次像商、正重み≤12の全消去・61項Eulerグラフと全95残余係数、ideal=(t³,t²w,v²w,tv)、primary交叉とHilbert/CM型3を検証。零重みの単元持上げを併用し全I=(zv,zw,tv,v²w,t²w,t³)、正確三枝・交叉長1/2/2を得る |
| `verify_fivefold_rho_stabilizers.py` | 四点の全Lie核と全中央化群の126Euler係数を検証。重複固有値とp0の根基shearも保持し、有限部分を含む全G/H群μ3/Gm、μ4/(Gm×μ2)、1/Gm、1/Gmを得る。全非零スカラー同型とp3法方向のμ3作用も確認 |
| `verify_fivefold_rho_zero.py` | 全126方向のT作用、13軌道・7法・106像、非零重み像90方向の消去、固定23変数の全246係数と72式の線形包一致、全二次/三次像消去・八二次と真正三次初期式、根基五線形空間を確認。有限型étale模型と中間評価15〜16・一般安定化Gm包含を本文と併せ証明。下記五次検証で局所次元15を確定し、全被約枝の尽性はzero_exhaustionの本文・検証器で扱う |
| `verify_fivefold_rho_zero_completion.py` | 全106像を五次まで消去し、多項式倍を含む切断Macaulay閉包を再構成。元の残余係数の明示多項式線形結合でx2²x5³をm6を法として証明。必要初期ideal17本GB・法次元2、実二パラメータ族＋G軌道の階数15を確認し、全局所次元15を得る。全被約枝はzero_exhaustionで尽くし、全primary構造は未決 |
| `verify_fivefold_rho_zero_torus.py` | 実eta曲線の全Jacobi、Sp4共役、全126方向とT²固定9方向、105非零重み像消去、全7変数10式から四軸idealへの両包含、全normalizerと原始指標・アンカー正規化、四軸の大域三クラス、一般全群・節点自己交叉を検証。一般15接と実15族により新三全成分を認証 |
| `verify_fivefold_torus_geometry.py` | 三実直線の全Euler/Jacobi、全非零tの双方向有理逆変換と全十括弧、rank4の全Pfaffian、整数核と中心・葉の算術層を支える係数行列階数を確認。全中心・葉の完全性とvery generalへの移行は本文の格子証明、rho積型との双有理非同型はGoodearl--Launoisの一次資料を併用 |
| `verify_fivefold_torus_moduli.py` | 全126Jacobi列・全15G方向のQ[t] Smith形から四軸全tの軌道13/14と全接跳躍を確定。外積Weyl作用・全32 transporter idealの両包含を検証。全同型・有理商・節点正規化の連結二重被覆と符号線束は本文を併用 |
| `verify_fivefold_rho_one.py` | 全16法二次障害41式・225GB、唯一最大標準五座標空間と最高次元素点の一次生成証人を再構成。既知K17所属と併せ局所次元17・HS重複度1・唯一17通過成分を証明。零基底15変数18式と正像80の六ブロックを再構成し、全有限再帰を支える。全零依存を持つ相対残余idealは未展開・未分解。正13法zero fiberの全展開はone_branches検証器で扱う |
| `verify_fivefold_zero_decomposition.py` | 全23変数72式を再構成し、dと原点単元だけを用いて16像を消去。全32残余の正確三枝分解・原点正則Euler族・全Jacobi・全接15・共通線全接19を確認。d=0側の二因子関係も七つの単元消去と明示所属恒等式で検証。飽和・pinch正規化とconductorは本文を併用 |
| `verify_fivefold_zero_global.py` | Sp4最大トーラスへ共役した三直線・全126接・全15Lie方向・一般rank4を検証。W(C2)全8元×9比較の72 transporter idealを厳密に解き、二大域クラス・有理商・全一般安定化群を認証。全成分性と既知成分との分離は本文を併用 |
| `verify_fivefold_zero_residual.py` | 全23変数72式をEuler模型から再構成し、d=b=0の全式をa≠0・a=0へ分け、三つの被約閉包と除外境界の包含を確認。全多項式Euler族、七法素ideal、pinch正規化と全一般重複度1を検証 |
| `verify_fivefold_zero_b_open.py` | d=0,b≠0の全像9方向と法2方向を単元消去し、全idealを(gQ,eH)へ簡約。rho三重枝と三被約枝の分解、全Euler族、全126接・15Lieと族微分を検証 |
| `verify_fivefold_zero_exhaustion.py` | 残余六族のH1PS同変性と、二Sp型・四T型代表族への全係数移送を確認。既存d開三枝と合わせた十形式枝・六大域成分、全HS重複度15への論証は本文を併用 |
| `verify_fivefold_sp_geometry.py` | 三直線全非零パラメータのlog-canonical五トーラス、全10括弧・双方向逆写像・Pfaffian・整数核を検証。零パラメータの中心と非退化行列も別計算。全中心・葉は本文と既知のlog-canonical理論を併用 |
| `verify_fivefold_one_branches.py` | 非零冪零曲線の全Jacobi・全接16/GH14/14・全二法と三次障害、真のSL2零部分表現を再構成。正13法の全像補正262単項式と全715残余を125独立式に圧縮、次数≤9・重み≤10を検証。`--export-singular`で全有限idealを出力。全(t³)と全被約枝帰着は同変性・重み・本文証明を併用 |
| `verify_fivefold_one_positive.py` | 上記全125式を再構成し、重み3/4の根基、零Sym³上の二閉制限の全ideal等式、非零Sym³チャートの三所属証人と二グラフを有理数上で確認。全六枝への全式代入、全126接・15Lie・外積縮約とPoisson rank4の標本、M全族の安定化恒等式、L/Vの全Lie核を照合。SL2による全チャート捕捉・六正枝から七形式枝・七大域成分・新三成分の分離は本文の証明を併用。Singular 4.4.1を使用 |
| `verify_fivefold_one_moduli.py --check` | M全模型・125式、shearとSL2同変性、全zでG/H/族14/15/16のSmith、全正規化群の列と比率の排除、四全係数ideal・z±1の全群関係を検証。全同型の必要性と一般商の降下は本文。通常照合は--check、無指定は証明書生成 |
| `verify_fivefold_one_stabilizers.py` | L/V標本の全Euler共役、全正規化群の両成分、根基shearを含む必要十分条件、中央μ2商と全群の積法則・スカラー指標像を厳密検証 |
| `verify_fivefold_one_m_leaves.py` | M全正規形のEuler復元、全Jacobi・五Pfaffian・中心微分・双方向有理逆写像・全六相対括弧・非退化PfaffianをQ(s,k)上で検証。対数部分体の全括弧と二次拡大式、s=0のDarboux対も検証。全中心・全fiber・拡大次数は本文を併用 |
| `verify_fivefold_one_leaves.py` | L/Vの全126 Euler共役とJacobi、対数積型／有理fiber型の全括弧、双方向逆写像、相対行列式、VのDarboux対をQ(√2)上で確認。全中心・全fiberとLのDarboux不存在は本文を併用 |
| `verify_fivefold_full_local.py` | 全126基底の次数分解10/35/45/31/5、指定定数点の全接38・軌道10、全像88のブロック行列と全28法、有限再帰の有理標本評価を検証。Ga4標本の37二次障害と三層の飽和・Hilbert計算から全局所次元≤24。全362式の単項式展開・最小素分解は未実行 |
| `verify_intrinsic_fivefold.py` | 全126 Euler基底、全8001偏極括弧のrank450、Borelの8生成元の共通核2、全接79/68。全T固定ideal7式と8直線のscheme一致をHilbert級数と評価階数で検証。Weyl二軌道、二標本の全接16・軌道12・族込み16、Gaussian全接21、Ga4固定25方向と35二次式を検証 |
| `verify_fivefold_radical_fixed.py` | Ga4固定全25方向、Sp4同変三次式座標、35/45式・Hessian表示、J0²⊂I、Veronese annihilator、144加群関係、正確Hilbert級数、scroll sliceの全ideal一致、全接35/48と非Gaussian rank2標本を再生成。素性・正規性・全次数module同定は本文の幾何証明を併用 |

## 証明書と確認状態

`verify_fivefold_one_moduli.py` だけは**通常照合に `--check` が必要**であり、無指定は証明書生成となる。ほかの五様体検証器は原則として無指定が通常照合、`--write` が再生成である。正13法の全idealは `python3 scripts/verify_fivefold_one_branches.py --export-singular build/k1-positive.sing` で出力できる。個別の引数はCLIの `--help` でも確認する。

Q000の十九線形チャート、全適合条件、全正fiber、共通定数退化、上記の定数交叉・全正規化・実標本・大域syzygy・x4実点は生成と通常照合がPASSした。十九個のBℓM=ℓ²IはQ上の全57加群恒等式を確認する。nilmoduleの有限核の長さ17は次数二の一致と低次数生成性の証明を併用する。全正fiberは重み6/7の次微分の単射と重み8の標的零を確認し、Bianchi帰納で全idealの生成性を得る。十九チャート上の消去後次数2/3/5/8/9も確認済みである。全相対零重み依存の分解はこれらの計算に含まれない。

適合条件の330一次syzygyはQ上の逆行列で定義し、分母が32003で可逆なことを確認する。198次・3003次の小行列式6599/28518から、全非零切断点のrank3と射影次元論を経て全局所上界24を得る。rank_three検証器の3003次小行列式30475/14038は必要CI18の正規整性と中間上界29を支える。有限体での消失を標数零の階数上界へ移さない。x4実点の上界20をQ000の上界24に置き換えない。

K閉制限とq*の全完成環は、全126方向・重み8までの像消去と平方自由単項式idealの両包含を再計算する。Euler外積縮約階数22/32/28は別実装のQ上のRREFでも一致した。全相対積分解・三枝の大域帰属、K由来成分と既存T固定成分の全点G≤12による分離は本文を独立点検した。rhoへの閉制限の二重線は二被約枝が接する効果であり、一般重複度ではない。

K由来成分の全同型では、基底幾何の復元とGL2共変性・有限群生成を併用する。Lieの有理正規化だけの検証器はJ一致の十分性を扱い、必要性と全有限群はkernel_moduliの本文で補う。Casimir計算は保存した全Euler係数を入力として全パラメータJacobi・Pfaffian・三次切断線形系を再計算し、全中心と一般葉への移行は幾何学的整性・相対代数閉性の証明を用いる。

Ga1固定17成分は、affine_nonintegrableの二・三次障害による上下界と、affine_thicknessのArtin上の全Jacobi解・次数毎Hilbert上下界を区別する。後者で長さ15、唯一成分・一般重複度15が確定する。全同型、全群、t=0の中心と葉、rhoの全接層・共鳴交叉・中心と葉は、それぞれ全パラメータ恒等式、像消去の一意性、全自己同型への還元を独立に点検した。

負共鳴・k=0では、全平方零環へのNakayama、二トーラスと単元による零重み復元、全中央化群（根基shearを含む）からの有限群排除を点検した。全23変数72式のd開、d=b=0、d=0かつb開を合わせた十形式枝・六大域成分は、全有限模型の恒等式と原点正則グラフに基づく。逆元を含む式を形式べき級数へ無条件に代入しない。全H1PS同変性、Sp二族・T四軸への全係数移送、十一段消去と五残余の短形を独立照合した。全primary構造・埋込素は未決。

k=1の全125式は、全チャート・Veronese錐を含む閉制限idealの交叉、SL2同変形式模型の正重みによる代数化と完成後の整性を点検し、六正枝から七形式枝・七大域成分へ進む。M/L/Vで全接16/15/15、G14、H15、外積縮約36/30/26を全Euler標本から別計算した。全零基底への依存を持つ相対primary構造は未決であり、閉fiberの厚みを一般厚みへ移さない。

Mの同型・全群・葉とL/Vの全群・葉は、生成と通常照合がPASSした。Mの四全係数idealと正規形は別のrho作用実装でも一致し、z=±1の異なるH群中心と商の降下を点検した。葉の計算は全有理括弧・双方向逆写像・非退化行列を確認し、全fiberの非空性・連結性は本文の証明による。Mの対数部分体の指数二を全関数体の対数表示と読み替えない。LのDarboux不存在はGoodearl–Launoisの一次結果と本文の定数項証明を併用する。

五様体の固定schemeでは、全次数Schur/Borel–Weil全射、RRの次数上界による七値比較、144加群関係の全次数生成を独立点検した。計算の範囲表にある固定scheme・有限jet・閉制限の結論を全Poissonスキームへ拡張しない。形式証明器・外部査読・包括的新規性確認は未実施。

## b* の全接錐、最小関係式と十項の準素分解

v0.65 で、上記の b* の全非被約準素構造を未決としていた箇所を更新する。
この結果は b* の全完成環についてのものであり、p_a・p_o の全準素分解は別問題である。
[計算の概要](../../notes/fivefold_bstar_cone.md)と[証明](../../papers/sections/fivefold-bstar-cone.tex)を参照する。

Python 3、SymPy、python-flint を用い、リポジトリ直下から通常照合する。

```sh
python scripts/verify_fivefold_bstar_cone.py
python scripts/verify_fivefold_bstar_socle.py
```

- `bstar_cone` は全126方向から九法環の九次積表、Ga と Torus の共通軸上の Q(a) 係数の六次積表を再構成する。既存の六次初期式と五つの追加式から得る被約辞書式 Gröbner 基底63本を照合し、標準単項式の計数と射影接錐の四点での切断長を求める。[証明書](../../certificates/fivefold_bstar_cone.json)を再生成する場合は一行目だけに `--write` を付ける。
- `bstar_socle` は同じ九次積表を再計算し、二つの一次式の像に関する階数127と140、変数倍の行列の階数448、三次元核の重み1,4,4を確認する。独自の証明書は生成しない。

主検証器の証明書生成、通常照合、副検証器の照合はいずれもPASS。
有限次数の計算から全接錐と全次数の最小27式を得るには、本文の固定重みごとの上下界と各軸の局所環を用いる。
極小素六つと埋込素四つに対し、各局所化の有限長部分と指定冪の交わりが零であることから、冪と飽和による準素分解を得る。
冪零根基の六乗が非零であることは `relative_basis` の指数列 `[0,0,6,0,0,0]` で検出し、七乗の消滅には十項の準素分解を用いる。
各準素イデアルの個別の最小生成系は計算していない。
