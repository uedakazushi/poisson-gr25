# 六様体の再現手順

2026-12-30 / v0.113

## 安定性の不等式と五つの三重点

[第六行の排除](../../notes/sixfold_split_four_exclusion.md) は理論証明である。これとは別に、[四関数から既知の非閉軌道への変換](../../notes/sixfold_split_four_orbit.md) を Python 3.10 以上、SymPy と python-flint で検算する。

~~~sh
python3 scripts/verify_sixfold_split_four_orbit.py
~~~

二錐、Wronskian、Jacobi、Pfaffian、旗上の括弧を確認する。軌道、倍率を加えた軌道、接空間の次元は 24、25、25 となる。対角行列 (2,−2,2,2,1) による変換後の全係数を既存証明書の L5 と照合する。これは四関数の標準形の一意性を検証するものではない。

[第一係数三の標構、極、焦点数と曲面の次数](../../notes/sixfold_split_twisted_frame.md) と [滑らかな五様体での二次中心の持上げ](../../notes/rank_four_quadratic_lift.md) は主原稿の理論証明である。[焦点曲面の排除](../../notes/sixfold_split_twisted_focus.md) と [次数二の特性直線](../../notes/sixfold_split_twisted_two.md) は研究ノートである。

## 方向空間と商の境界、第一係数四

[方向空間と線形作用](../../notes/rank_four_directions.md)、[中心の完全交叉表示](../../notes/rank_four_affine.md)、[二次中心の持上げ](../../notes/rank_four_quadratic_lift.md) は理論証明である。[第六行の基点](../../notes/sixfold_split_four_base.md) のサイクルと付値比較の恒等式は SymPy で確認する。第六行の存在や排除を検算器からは判定しない。

~~~sh
python3 scripts/verify_sixfold_split_four_base.py
~~~

## 商曲面、一次中心、第一係数五の排除

[商の構成と中心環](../../notes/rank_four_quotient.md) と [最小次数の葉層のスキーム](../../notes/rank_four_minimal.md) は理論証明である。商曲面が滑らかな場合の必要条件を整数で列挙する。一次中心のある一行を除くと十八通りである。
[三つの一次中心](../../notes/rank_four_net.md) では九十点での必要条件の階数40、41を、滑らかな鉛筆で階数が下がる場合は全 Jacobi 接空間の次元23、25を得る。
[第一係数五の排除](../../notes/sixfold_split_dual_exclusion.md) では方向切断の Hessian 行列式256、対称性、主係数、留数を検算する。Python 3.10 以上、SymPy、python-flint を使う。

~~~sh
python3 scripts/verify_rank_four_plane.py
python3 scripts/verify_rank_four_net.py
python3 scripts/verify_rank_four_pencil.py
python3 scripts/verify_sixfold_split_dual_exclusion.py
~~~

## 階数四の葉層と階数二の一次中心

[余次元二の最小捩り](../../notes/rank_four_minimal.md) では整数で外積を計算し、素数1009による階数下界2485を得る。[有理商の定理](../../notes/rank_four_algebraic.md) と [中心環](../../notes/rank_four_center.md) は理論証明である。
[滑らかな鉛筆](../../notes/rank_two_pencil.md) は四様体の基底を照合し、外積平方の係数空間の次元4、1、7、0を確認する。[任意の三つの一次中心](../../notes/rank_two_net.md) では三次元商での二つの階数25、36と恒等式を確認する。Python 3.10 以上、SymPy、python-flint を使う。

~~~sh
python3 scripts/verify_rank_four_minimal.py
python3 scripts/verify_rank_two_pencil.py
python3 scripts/verify_rank_two_net.py
~~~

## 錐上の中心と階数二の構成

[次数の上界](../../notes/rank_two_degree.md) では交点式と対角の切断数の先頭項を SymPy で検算する。[一次中心の解析](../../notes/rank_two_pencil.md) では錐の接空間で六形式と七形式を評価する。整数行列を python-flint で厳密に処理する。有限個の点での階数から使うのは階数の下界である。

~~~sh
python3 scripts/verify_rank_two_degree.py
python3 scripts/verify_rank_two_central_cut.py
~~~

## 非可換二次元 Lie 代数と最大階数の候補

[第二の延長](../../notes/sixfold_affine_extension.md) は五様体の作用の分類と併せて全252方向で調べる。[第一係数4](../../notes/sixfold_split_four.md) と [第一係数5](../../notes/sixfold_split_dual.md) は局所恒等式と有理関数の検算である。候補の実在を判定するものではない。Python 3、SymPy、python-flint を使う。

~~~sh
python3 scripts/verify_fivefold_affine_pairs.py
python3 scripts/verify_sixfold_affine_extension.py
python3 scripts/verify_sixfold_split_four.py
python3 scripts/verify_sixfold_split_dual.py
python3 scripts/verify_sixfold_split_dual_center.py
~~~

[割線型からの延長](../../notes/sixfold_cut_mixed.md) の Jacobi の全係数の線形包の次元12と二つの Pfaffian 恒等式は、以下で検算する。

~~~sh
python scripts/verify_sixfold_cut_secant.py
~~~

[第一係数一の数値条件](../../notes/sixfold_split_cost.md) はリポジトリの直下で次のように検算する。Python 標準ライブラリで四組、指数7,5,9,11、水平係数の絶対値と第二の切断での全不適合を検算する。必要条件の幾何学的な導出は原稿による。

~~~sh
python scripts/verify_sixfold_split_cost.py
~~~

## 対数的標準な退化因子の変動と混合項の延長

[変動の上界と有限性](../../notes/sixfold_lc_rigidity.md)、[二枝の交点行列](../../notes/sixfold_split_matrix.md)、[六節点の場合](../../notes/sixfold_split_scroll.md) は主原稿で証明した。数値的な一般点の検査は用いていない。

~~~sh
python scripts/verify_sixfold_cut_mixed.py
~~~

[検証器](../../scripts/verify_sixfold_cut_mixed.py) は既存の切断写像、NumPy、python-flint、SymPy により正重みの二写像の階数10と46、冪零の例、半単純な族の二次条件の階数5と12、階数分岐と Pfaffian の表示を検証する。[切断を忘れた同値判定](../../notes/sixfold_cut_mixed.md) には大域因子の議論を併用する。

## 正規因子と正則な留数

[既約な場合の一意復元](../../papers/sections/sixfold-prime-unique.tex) は平面曲線の双対化層と錐の接空間を用いる。可約な全62軌道のファイバー次元と合わせ、対数的標準な全因子の統一公式を得る。[四族による分類](../../notes/sixfold_normal_bring.md) は五次曲面の解消、余接方向の幾何、楕円曲線上の束と既存の Heisenberg 固定部分の尽性を使う。正規性から対称性を導く部分と [主因子格子](../../notes/sixfold_split_weights.md) は本文で証明し、新規の数値判定には依存しない。既知の四曲線の階数、軌道、特異台、対数的標準性の検証については下記を参照。

## 第20固定平面からの延長

~~~sh
python scripts/verify_sixfold_cut_sp.py
python scripts/verify_sixfold_cut_sp.py --write
~~~

前者で [証明書](../../certificates/sixfold_cut_sp.json) と照合し、後者で再生成する。[検証器](../../scripts/verify_sixfold_cut_sp.py) は SymPy、python-flint、NumPy のオブジェクト配列を使う。八写像における Jacobi 式の線形包の一致、独立成分数 $254=164+90$、非零修正型の全延長と Pfaffian を標数零で調べる。[重み零への還元と切断の復元](../../notes/sixfold_cut_sp.md) は本文を併用する。

## 九軌道からの延長と第四軸

~~~sh
python scripts/verify_sixfold_cut_line.py
~~~

SymPy と python-flint により [全延長と一般横断長三](../../notes/sixfold_cut_line.md) の [証明書](../../certificates/sixfold_cut_line.json) を有理数体上で検算する。再生成には --write を付ける。

## 八開軌道からの延長

~~~sh
python scripts/verify_sixfold_cut_fixed.py
~~~

SymPy で [全延長と零錐成分](../../notes/sixfold_cut_fixed.md) の [証明書](../../certificates/sixfold_cut_fixed.json) を検算する。再生成には --write を付ける。標数零の計算と法65521の階数下界を併用する。

## 狭義半安定点と二種類の平面切断

~~~sh
python scripts/verify_sixfold_strict_finite.py
python scripts/verify_sixfold_axis_one_nonnil.py
python scripts/verify_sixfold_low_five_axes.py
~~~

一番目は SymPy と既存の [支持](../../certificates/sixfold_cyclic_all.json)・[階数](../../certificates/sixfold_cyclic_ranks.json) を使い、[25型](../../notes/sixfold_strict_semistable.md) の指標格子、安定化群と反転を検査する。二番目は SymPy と Singular で [非冪零の場合の単位イデアル](../../certificates/sixfold_axis_one_nonnil.json) を検算する。再生成には --write を付ける。三番目は [Schubert 係数と節点五次曲線](../../papers/sections/sixfold-low-five-axes.tex) を二平面への代入、Jacobian イデアルと法方向の微分で検算する。

## 第1軸の共鳴と楕円型の境界

~~~sh
python scripts/verify_sixfold_axis_one_resonance.py
python scripts/verify_sixfold_low_five_nodal.py
~~~

前者は SymPy と Singular で [正則半単純な共鳴](../../papers/sections/sixfold-axis-one-resonance.tex) の消去と同型を [証明書](../../certificates/sixfold_axis_one_resonance.json) に照合する。再生成には --write を付ける。後者は SymPy と既存基底から [節点五次曲線と射影線織面](../../notes/sixfold_low_recognition.md) の93項と77項の Pfaffian を計算する。証明書を入力とする数値標本検査は使わない。

## 第1軸の正則半単純な跡の縮約

~~~sh
python scripts/verify_sixfold_axis_one_regular.py
~~~

[検証器](../../scripts/verify_sixfold_axis_one_regular.py) は SymPy と Singular による有理数上の計算で、[証明書](../../certificates/sixfold_axis_one_regular.json) と照合する。再生成には --write を付ける。対角型の射影像に対して反対の根の対を調べ、規格化後の228件を除き、残りの支持と正になる重みを検査する。[二列の枠による四次式の排除](../../notes/sixfold_axis_frame.md) は論証による。

## 楕円 M 型の葉の数値表

~~~sh
python scripts/verify_sixfold_elliptic_leaves.py
~~~

Python 標準ライブラリで [四族の表](../../notes/sixfold_low_leaves.md) を検算する。傾きの区間で可能な階数と次数を列挙し、半安定な場合の分割は二平面の数値判定と自己準同型の次元で比較する。再生成には --write を付ける。傾きの実現、非半安定で二ブロックの場合の存在と非存在、節点と一意復元の証明は原稿による。

## 第1軸の必要条件

~~~sh
python scripts/verify_sixfold_axis_one.py
~~~

[作用の核と四次式](../../notes/sixfold_axis_one.md) に関する有理線形代数を検査する。再生成には --write を付ける。有限性と特殊化には [本文](../../papers/sections/sixfold-axis-one.tex) を用いる。この検査から得る二場合のうち四次式の場合は上記の議論で排除した。

## 第2軸の閉軌道、零錐の横断曲線と正則な射影トーラス

~~~sh
python scripts/verify_sixfold_axis_two_closed.py
python scripts/verify_sixfold_hexagon_transverse.py
python scripts/verify_sixfold_projective_four.py
python scripts/verify_sixfold_projective_cells.py
python scripts/verify_sixfold_projective_four_local.py
python scripts/verify_sixfold_projective_1773.py
~~~

各検証器に --write を付けて対応する同名の JSON を再生成し、通常実行で照合する。既存の入力証明書は保持する。[第2軸](../../notes/sixfold_axis_two_closed.md) と [第6・10軸](../../notes/sixfold_hexagon_transverse.md) はそれぞれ特殊化と候補の非極大性を調べる。[正則な射影トーラス](../../notes/sixfold_projective_cells.md) では、全同型類の表示と全スキームでの局所次元の認証を区別する。通過成分の相異性には本文の群作用の議論を併用する。

## 巡回極限の積分、閉軌道の制約と射影トーラス

~~~sh
python scripts/verify_sixfold_low_small.py
python scripts/verify_sixfold_low_restriction.py
python scripts/verify_sixfold_one_root_transverse.py
python scripts/verify_sixfold_hexagon_axes.py
python scripts/verify_sixfold_axes_middle.py
python scripts/verify_sixfold_projective_short.py
~~~

[正の振幅](../../notes/sixfold_cyclic_two.md) では従属する指標を含む1613支持の全 Jacobi 係数と、圧縮後に必要な168列の微分の階数を検査する。共通の列挙部分を改めたため既存の verify_sixfold_low_interval.py も再照合する。一般の N への帰着と原始の復元は [本文](../../papers/sections/sixfold-low-restriction.tex) による。

[十三候補](../../notes/sixfold_one_root_transverse.md) の横断曲線、[二軸](../../notes/sixfold_hexagon_axes.md) の固定部分の被覆と除外、[中央の四軸](../../notes/sixfold_axes_middle.md) のうち第3・4軸の線形消去と例外値を検査する。第5・9軸の議論と第2軸の発散の判定には本文を用いる。

[射影トーラスの次数](../../notes/sixfold_projective_short.md) は Python と Singular を使用する。各有理係数イデアルの標準基底を計算し、非空の場合に四つの座標の番号と次元を記録する。四根の場合は [本文](../../papers/sections/sixfold-projective-short.tex) の構成で存在を示す。非空な座標片を全成分の数には加えない。

## 冪単対称性、四つの軸、一般次元での障害

~~~sh
python scripts/verify_sixfold_sl2.py
python scripts/verify_sixfold_sl2_root.py
python scripts/verify_sixfold_one_root_axes.py
python scripts/verify_sixfold_low_interval.py
~~~

各行とも --write で再生成、引数なしで照合する。SymPy、python-flint、Singular を使う。[三つ組](../../notes/sixfold_sl2.md) では二つの分割での核とイデアル帰属、標準表現一つでは三階数の比較を検証する。[四つの軸](../../notes/sixfold_one_root_axes.md) では零錐の被覆、横断変形、残る候補の標本と安定化群を検査する。巡回支持の比較には sixfold_cyclic_all.json も用いる。[円周区間](../../notes/sixfold_cyclic_two.md) では既存の verify_sixfold_cyclic_two.py の厳密な係数計算を用い、5≤N≤20 の必要な範囲を列挙する。

## 二次元トーラスの重複ブロックと正則な一次元トーラス

~~~sh
python scripts/verify_sixfold_221_exhaustion.py
python scripts/verify_sixfold_311_closed.py
python scripts/verify_sixfold_regular_axes.py
~~~

各検証器をリポジトリ直下で実行し、同名の JSON（先頭の verify_ を除く）と照合する。再生成は各行の末尾に --write を加える。SymPy、python-flint、Singular を用いる。[二重ブロック](../../notes/sixfold_221_exhaustion.md) では規格化後の消滅式と標準項上の振幅、[三重ブロック](../../notes/sixfold_311_closed.md) では発散の差、行列の階数と三次式の制約、[正則な軸](../../notes/sixfold_regular_axes.md) では1064通りの規格化と零錐での被覆・横断変形を検証する。極大トーラスの共役性、閉軌道の判定、一般点での排除は原稿の議論を用いる。

## 閉軌道からの被覆と二平面の巡回境界

~~~sh
python scripts/verify_sixfold_one_lifts.py
python scripts/verify_sixfold_311_lower.py
python scripts/verify_sixfold_cyclic_circuits.py
~~~

上二件は通常実行で [一組の根の持上げ](../../certificates/sixfold_one_lifts.json) と [三重ブロックの下位層](../../certificates/sixfold_311_lower.json) を照合し、各々の --write オプションで再生成する。後者には Singular も必要。[118成分による被覆](../../notes/sixfold_311_lower.md) と [修正係数の消滅](../../notes/sixfold_one_lifts.md) には本文の証明を併用する。

三件目は JSON を生成せず、5≦N≦10 のラベル付き全閉路を M, A, E の公式と照合する。下記の cyclic_two による 5≦N≦8 の森の検算と区別する。[任意の N≧5 での証明](../../papers/sections/sixfold-cyclic-integration.tex) では通常の交叉をもつ開集合での解を大域化し、閉路では逆二形式の周期を固定する。

## 非零 Cartan 極限、根のある三種類の重複度と一般の二平面

~~~sh
python scripts/verify_sixfold_torus_one_exhaustion.py
python scripts/verify_sixfold_221_null.py
python scripts/verify_sixfold_311_positive.py
python scripts/verify_sixfold_311_boundary.py
python scripts/verify_sixfold_cyclic_two.py
~~~

三重ブロックの境界の検査は直接の行列階数検算である。他の四件は通常実行で JSON と照合し、`--write` で再生成する。リポジトリ直下で SymPy、python-flint、Singular のある環境を使う。最後の検証器は Python 標準ライブラリで動く。

* [一組の根](../../notes/sixfold_torus_one_exhaustion.md) では sixfold_torus_one_root と mixed_high_weights の証明書を入力に用いる。半単純な六列からの合流、冪零方向と層の線形空間の包含、置換、階数と既報の第6平面の同定を調べる。
* [二重ブロック二つ](../../notes/sixfold_221_null.md) では零錐の20成分を求める。三重ブロックでは [次数と各チャートの次元、四族の標準成分への包含](../../papers/sections/sixfold-311-positive.tex) を調べる。どちらも全固定スキームの既約分解とは区別する。
* [二平面の森](../../notes/sixfold_cyclic_two.md) では N が5から8までの全許容森を検査した。これを超える N の全てで高次残差が消えることはこの計算からは結論しない。

## 階数を問わない標準極限と Heisenberg 成分

~~~sh
python scripts/verify_sixfold_cyclic_all.py
python scripts/verify_sixfold_cyclic_ranks.py
python scripts/verify_sixfold_cyclic_comparison.py
python scripts/verify_sixfold_heisenberg_regular.py
python scripts/verify_sixfold_heisenberg_singular.py
~~~

第三のコマンドは既存データと直接比較して結果を標準出力に示す。他の四つは --write で同名の JSON（verify_ を除く）を certificates/ に再生成できる。SymPy と python-flint を用いる。

- [50組の全列挙と143族の全係数](../../certificates/sixfold_cyclic_all.json) は以下の nonroot と forests の証明書を入力とする。指標が従属する場合も振幅単項式を区別し、有理数上で全 Jacobi 式を解く。[一般階数の係数イデアル](../../certificates/sixfold_cyclic_ranks.json) はその出力を使用する。全パラメータでの四次・六次小 Pfaffian と Gaussian 表示も検証する。
- [重複照合](../../scripts/verify_sixfold_cyclic_comparison.py) は t2_pair、t2_triple、torus_one_root の既存証明書を用い、十八対の同定と十三成分の分離に使う双線形形式・重み・安定化群の計算を検算する。全87成分の尽性と全局所環は [原稿](../../papers/sections/sixfold-cyclic-all.tex) による。
- [接空間と尖点](../../certificates/sixfold_heisenberg_regular.json) では二通りの行列式の最大公約数を厳密計算し、閉路の係数と二次障害を検証する。[四曲線の特異台](../../certificates/sixfold_heisenberg_singular.json) では二種類の平面、判別式、偏微分と四次小 Pfaffian を検査する。留数、正規性、Albanese 多様体および型別の類の論証は [原稿](../../papers/README.md) を参照する。

## 巡回境界への特殊化と Heisenberg 固定点

~~~sh
python scripts/verify_sixfold_torus_nonroot.py
python scripts/verify_sixfold_cyclic_forests.py
python scripts/verify_sixfold_heisenberg_orbits.py
~~~

各コマンドに --write を付けて証明書を再生成できる。第二の検証は SymPy と有理数を用いる。第一の検証の出力から [全45組、森の67型、五閉路](../../certificates/sixfold_cyclic_forests.json) を求める。四辺・五辺への包含判定と二面体移動、各森の構成の全 Jacobi 式を検査する。第三は [Heisenberg 尖点の値と格子指数](../../certificates/sixfold_heisenberg_orbits.json) を検査する。切片での一意性、全完成環の等式、全安定化群の証明には [主原稿](../../papers/README.md) を併用する。

## 巡回小行列式のグラフと Yang–Baxter 持上げ

~~~sh
python scripts/verify_sixfold_lc_lifts.py
~~~

Python 標準ライブラリで [全33写像の証明書](../../certificates/sixfold_lc_lifts.json) を照合する。再生成は --write を加える。Cartan 特解と同次解、85組の Pfaffian、切れ目と逆順による同型、グラフの連結成分を比較する。空写像では標準項そのものを使う。任意の次元の [グラフの判定](../../papers/sections/sixfold-bd-forest.tex) と [全アフィン極限の証明](../../papers/sections/sixfold-lc-lifts.tex) は原稿にある。

## 可約な対数的標準退化因子の分類と非閉軌道

~~~sh
python scripts/verify_sixfold_axis_nine_quadratic.py
python scripts/verify_sixfold_axis_nine_both.py
python scripts/verify_sixfold_nonclosed_arcs.py
~~~

[第9軸の先頭項](../../notes/sixfold_axis_nine_quadratic.md)、[四次行列の合同標準形](../../notes/sixfold_axis_nine_both.md)、[十二の変形と六軌道](../../notes/sixfold_lc_boundary.md) を照合する。最後は下記の二次因子の証明書を使う。SymPy、python-flint、Singular を用い、各行に --write を付けると証明書を再生成する。全群の安定化と切片による尽性の証明は原稿にある。

## 一次元トーラスと二つの素因子

[二成分の場合の表](../../notes/sixfold_axis_regular.md) を再現する。SymPy、python-flint、Singular を使い、各コマンドに --write を加えると証明書を生成する。

~~~sh
python scripts/verify_sixfold_axis_linear.py
python scripts/verify_sixfold_axis_quadratic.py
python scripts/verify_sixfold_axis_five.py
python scripts/verify_sixfold_axis_nine.py
python scripts/verify_sixfold_axis_nine_mixed.py
~~~

最初の二件は第13・20軸の全表示と同型判定を検査する。二件目で二つの次数分割から得た25次元成分の一致も確認する。続いて第5軸の除外、第9軸の二表示と階数四の一次因子の除外を検証する。次節の一件目でも転置後の第二項の外積の順序を修正した。

## 退化因子が二成分の場合

    python scripts/verify_sixfold_divisor_two.py

[指標の整除条件](../../notes/sixfold_divisor_two.md) を満たす五軸を抽出し、第19行の全符号と三乗の消滅を照合する。SymPy と python-flint を使う。--write で再生成する。

## 根を含む二次元トーラス

[証明と結果](../../notes/sixfold_torus_multiroot.md) と合わせ、SymPy、python-flint、Singular を使う。生成には各コマンドに --write を付ける。

~~~sh
python scripts/verify_sixfold_torus_one_root.py
python scripts/verify_sixfold_torus_one_mixed.py
python scripts/verify_sixfold_torus_multiroot.py
python scripts/verify_sixfold_torus_221.py
~~~

根が一組の九表示、正負両方を使う二つの一般横断長、多重ブロックの消去と一表示、[二重ブロックの除外](../../notes/sixfold_torus_221.md) を順に照合する。下の三方向の検証器には第14行の全パラメータの正則性を判定する行列の階数計算も含む。

## 二次元トーラスの候補と根を含まない八平面

リポジトリ直下で次を実行する。各コマンドに --write を付けた証明書の生成と通常照合を実施した。SymPy と python-flint を使用する。

~~~sh
python scripts/verify_sixfold_torus_weights.py
python scripts/verify_sixfold_t2_pair.py
python scripts/verify_sixfold_t2_triple.py
~~~

第一は安定化群の極大トーラスの候補を列挙し、後二件は固定部分の全解を求める。三方向で非零の正負が共存する場合のイデアル比較・対数座標の括弧・留数の階数を第三の検証器に含めた。成分性と同型の判定には [固定部分の移行定理](../../papers/sections/sixfold-torus-transfer.tex) と [主原稿の論証](../../papers/sections/sixfold-torus-two.tex) を併用する。

## 三次元トーラスと退化因子の七軌道

リポジトリ直下で、従来と同じ SymPy、python-flint、Singular の環境を用いる。次の三件はそれぞれ --write を付けて証明書を生成し、続いて下記の通常実行で照合した。

~~~sh
python scripts/verify_sixfold_torus_root.py
python scripts/verify_sixfold_torus_nonroot.py
python scripts/verify_sixfold_torus_double.py
~~~

- root は根の核で固定されるスキームの被約部分と冪零部分、および退化因子を検証する。
- nonroot は二種類の非根指標を扱い、全八行の括弧条件、持上げ候補の判定、Pfaffian と軌道微分および Jacobi 微分を検証する。
- double は三角型の一次変形を整数で検証し、標数 65521 で 21、25、26、226、227 次の小行列式を確認する。法による階数は標数零の下界で、全接次元の一致と完成環の決定には実際の族を併用する。

[三次元トーラスと因子の分類の証明](../../papers/sections/sixfold-torus-three.tex) と [非零修正係数での尽性の証明](../../papers/sections/sixfold-bd-exhaustion.tex) を参照する。全旧証明書の再実行は含まない。

## 退化因子、持上げ、混合射影、切断

リポジトリ直下で次を実行する。各コマンドに `--write` を付けると対応する証明書を再生成する。通常実行は再計算して照合する。SymPy、python-flint、Singular を既存の環境に従って使用する。

~~~sh
python scripts/verify_sixfold_divisor_recovery.py
python scripts/verify_sixfold_lift_obstruction.py
python scripts/verify_sixfold_mixed_projection.py
python scripts/verify_sixfold_cut_criterion.py
~~~

1. [巡回境界](../../notes/sixfold_divisor_recovery.md) では、全 gl₅ の作用の外積から双ベクトルの係数行列と五つの因子の法線成分を作り、有理階数252と245を検証する。一般定理は組合せ・延長定理を用いる論証が本体である。
2. [持上げ](../../notes/sixfold_lift_obstruction.md) では矩形ブロックの二階数、最高ウェイト軌道の長さ、Heisenberg 固定部分の障害を検証する。
3. [混合射影](../../notes/sixfold_mixed_projection.md) は非自明指標の単射性と解の特殊化を検証する。非固定全体の尽性は主張しない。
4. [切断](../../notes/sixfold_cut_criterion.md) は全補正に独立な係数 4/9 と102グラフでの判定を含む。正則平面由来の34成分の一般ファイバーと全境界を区別する。

## v0.70 の追加検査

[三切断の捩れ指数](../../notes/sixfold_q30_torsion.md) を決定する。最初の検査は法101で十次までの上界を求める。次の検査は標数零で s の五乗と極大イデアルの九乗による切断の長さ85を求める。有理数の消去には時間がかかる。

リポジトリ直下で通常実行すると証明書と照合する。再生成には各コマンドに `--write-certificate` を付ける。

    python scripts/verify_sixfold_q30_power_six.py
    python scripts/verify_sixfold_q30_torsion.py

## q30 の26次元成分の尽性

リポジトリ直下で次の二つを実行する。NumPy、SymPy、python-flint を使う。通常実行で証明書と照合し、末尾に `--write-certificate` を付けて生成する。

```bash
python scripts/verify_sixfold_diamond_length.py
OPENBLAS_NUM_THREADS=1 python scripts/verify_sixfold_q30_multiplicity.py
```

[第四成分](../../notes/sixfold_diamond_length.md) では有理関数体上で二次障害像の階数上界1を求め、法65521で微分・判別式・三次生成の非消失を調べる。[三切断](../../notes/sixfold_q30_multiplicity.md) では八法変数と222像方向のうち三法方向を切り、法101の八次までの累積関係階数と s の冪による像を検査する。四者の被約和については [原稿](../../papers/sections/sixfold_q30_four_lines.tex) で法線の計算と追跡できる二次係数を用いる。全通過成分のうち25次元以下は検査の範囲外である。

## v0.68 の追加検査

三成分の分離と平面性、第四成分の族・法線と一般接次元28を検査する。第四成分の次元上界には別途 q30 の局所次元の証明を使う。

[検証器 sixfold_q30_triangle](../../scripts/verify_sixfold_q30_triangle.py)、[検証器 sixfold_q30_diamond](../../scripts/verify_sixfold_q30_diamond.py) は通常実行で証明書と照合し、末尾に `--write-certificate` を付けると再生成する。

```bash
OPENBLAS_NUM_THREADS=1 python scripts/verify_sixfold_q30_triangle.py
OPENBLAS_NUM_THREADS=1 python scripts/verify_sixfold_q30_diamond.py
```

[再現手順の入口](../../REPRODUCIBILITY.md) に環境、通常照合と証明書生成、今回の確認範囲を記す。以下の計算・独立監査の記述は現行資産に対する既存の確認状態であり、v0.66で全検証器を再実行したという意味ではない。コマンドはリポジトリ直下で実行する。

[課題別ノート](../../notes/topics/sixfold.md) を参照する。Gr(2,5)の全252方向を扱う。認証された189成分は下界であり、混合部分の全尽性は未決。純部分の被約尽性と全Poissonスキームの分類を区別する。

[階数一軌跡が三点の二族](../../notes/sixfold_ga3_three_points.md) は次のコマンドで [証明書](../../certificates/sixfold_ga3_three_points.json) と照合する。生成時のみ `--write-certificate` を付ける。

    python3 scripts/verify_sixfold_ga3_three_points.py

| 目的 | 再開先 |
| --- | --- |
| 全混合成分を捕捉する代表族 | `verify_mixed_fixed_atlas.py`、`verify_mixed_fixed_pencils.py` |
| P_J中央・分岐弧 | `verify_mixed_pj_relative.py`、`verify_mixed_pj_cubic.py`、`verify_mixed_pj_integrated.py` |
| 小さい全局所問題 | `verify_sixfold_local_completion.py`、`verify_sixfold_boundary_completion.py`、`verify_sixfold_q30_completion.py` |
| q30 の局所次元と r 型の除外 | `verify_sixfold_q30_dimension.py` |
| q30 での Bring と C25,6 の除外、型 (3,3) の正則性 | `verify_sixfold_q30_candidates.py` |
| q30 の第二の成分と全固定局所環 | `verify_sixfold_q30_new_component.py` |
| q30を含む26成分への実退化 | `verify_ga3_seventh_degeneration.py` |
| 純部分・既知成分の認証 | 以下の各範囲表 |

## 通常照合のコマンド

着手課題に必要な検証器を選ぶ。これは一括実行を必須とする順序ではない。

```sh
python3 scripts/verify_sixfold_intrinsic_step.py
python3 scripts/verify_sixfold_local_completion.py
python3 scripts/verify_sixfold_boundary_completion.py
python3 scripts/verify_sixfold_q30_completion.py
python3 scripts/verify_sixfold_q30_dimension.py
python3 scripts/verify_sixfold_q30_candidates.py
python3 scripts/verify_sixfold_q30_new_component.py
python3 scripts/verify_torus.py
python3 scripts/verify_components.py
python3 scripts/verify_bd_components.py
python3 scripts/verify_heisenberg_families.py
python3 scripts/verify_cg_deformations.py
python3 scripts/verify_cg_heisenberg.py
python3 scripts/verify_elliptic_component.py
python3 scripts/verify_borel_reduction.py
python3 scripts/verify_genus4_component.py
python3 scripts/verify_heisenberg_decomposition.py
python3 scripts/verify_pure_structure.py
python3 scripts/verify_pure_twenty.py
python3 scripts/verify_nilpotent_component.py
python3 scripts/verify_rank_four_component.py
python3 scripts/verify_rank_four_twenty_five.py
python3 scripts/verify_nonlinear_rank_four.py
python3 scripts/verify_pure_exhaustiveness.py --singular Singular
python3 scripts/verify_mixed_finite_stabilizer.py
python3 scripts/verify_quadratic_branches.py --singular Singular
python3 scripts/verify_mixed_high_weights.py
python3 scripts/verify_nonreduced_component.py
python3 scripts/verify_mixed_fixed_directions.py
python3 scripts/verify_mixed_low_weights.py
python3 scripts/verify_mixed_branch_a.py
python3 scripts/verify_mixed_branch_b.py
python3 scripts/verify_mixed_fixed_atlas.py
python3 scripts/verify_mixed_isolated_point.py
python3 scripts/verify_mixed_center_b.py
python3 scripts/verify_mixed_center_b_retractions.py
python3 scripts/verify_mixed_fixed_pencils.py
python3 scripts/verify_mixed_pj_relative.py
python3 scripts/verify_mixed_pj_cubic.py
python3 scripts/verify_mixed_pj_integrated.py
python3 scripts/verify_mixed_pj_half.py
python3 scripts/verify_mixed_pj_half_standard.py
python3 scripts/verify_mixed_pj_half_boundary.py
python3 scripts/verify_mixed_pj_half_two_component.py
python3 scripts/verify_mixed_pj_half_one_component.py
python3 scripts/verify_mixed_pj_half_two_thickness.py
python3 scripts/verify_mixed_pj_half_four.py
python3 scripts/verify_ga3_fixed_chart.py
python3 scripts/verify_mixed_pj_seventh_local.py
python3 scripts/verify_mixed_pj_seventh_probe.py
python3 scripts/verify_ga3_seventh_degeneration.py
python3 scripts/verify_abelian_generic.py
python3 scripts/verify_mixed_isolated_borel.py
python3 scripts/verify_mixed_rank_six_thickness.py
```

## 基本成分とトーラス

`verify_torus.py` は有理数上で核関係、Jacobi idealの9生成元との一致、lex Gröbner基底、12枝、位数10の置換安定化群、Pfaffian因数分解、Casimir、cyclic Gaussian点の係数1/2、軌道次元20を検算する。実行済みでPASS。

`verify_components.py` は整数多項式として全Jacobi恒等式と必要な偏極恒等式を確認し、素数65521上の非零小行列式を再構成する。保存済み `certificates/components.json` との完全一致を実行確認した。一般Gaussian点の計算を含め約40秒。

| 成分 | Jacobi小行列次数 | 行列式 mod65521 | 族＋軌道小行列次数 | 行列式 mod65521 |
| --- | ---: | ---: | ---: | ---: |
| standard | 225 | 29922 | 27 | 3691 |
| gaussian | 226 | 40810 | 26 | 21847 |
| single_arrow | 227 | 35039 | 25 | 17197 |
| disjoint_arrow | 227 | 52238 | 25 | 23923 |

非零の剰余は整数行列式の非零性を証明する。Q上の階数の上界は本文の族の次元と接方向から得る。有限体でのrank値だけに依存する上界ではない。全成分の尽性は検証していない。

証明書の再生成は `python3 scripts/verify_components.py --write-certificate`。通常の検証では上書きせず、defaultの照合モードを使う。JSON内の行列添字は0始まり、原稿の行列添字は1始まり。

`verify_bd_components.py` はA4のadmissible maps全33個を列挙し、採用した17代表についてCartan縮約条件、全self/mixed Jacobi、族・軌道・Jacobi微分の小行列式、中心化群の正則性、D5支持による相違、一般階数を検証する。rank4の6代表については族全体の最高Pfaffianの全三次偏極を検証する。さらにCG点のJacobi、軌道次元23、接空間次元26、軌道＋スカラー方向24を検証する。接空間の下界には26個の独立な有理核方向と整数の零関係を使う。保存済み `certificates/bd_components.json` との完全一致を実行確認した。

同スクリプトの証明書再生成は `python3 scripts/verify_bd_components.py --write-certificate`。再計算は標準ライブラリだけで行い、証明書の18入力（17成分とCG点）についてCartan条件をFractionで確認する。全33候補についての成分性を主張するものではない。各小行列式の値は主原稿の表とJSONに保存している。


## 成分・同定・全成分への還元

下表の成分認証とHeisenberg全固定スキームの分解には通常照合のPASS記録がある。Heisenberg分解はSingular 4.4.1、その他はPython標準ライブラリを用いる。幾何的な成分性・尽性は本文の証明を併用する。

| 検証コード | 確認する内容 |
|---|---|
| `verify_heisenberg_families.py` | H5固定基底12個、Jacobi二次式23個、両純部分のHankel idealとのQ上の一致、四つの五次族の全Jacobi係数、orbit24/family26/Jacobi226の小行列式、一般階数、二つの最大BD点のGaussian/反転Gaussian帰属、Rが一般にはPoissonを保存しない反例 |
| `verify_cg_deformations.py` | CG順逆の次数5多項式族、全パラメータJacobi係数、純性、基点接空間26と軌道23、法方向の重み−5,0,5、一般軌道24 |
| `verify_cg_heisenberg.py` | q(z)=1+z⁵/3を用いた両符号の対角共役式、分母を除いたQ[z]の全係数一致、純五次族の負の転置による一致 |
| `verify_elliptic_component.py` | 二つの純楕円族の全相互括弧、成分性の小行列式、P4と双対P4による純性、Q[a,b]上のČech/Massey公式の全係数比較 |
| `verify_borel_reduction.py` | 三点の正次数付き基底、全Q上の線形Jacobi階数、負根群スライス、94/42/38の残存変数と重み分布 |
| `verify_genus4_component.py` | Bring曲線の整数モデル上の23 Jacobi恒等式、有限体点でのorbit24/family26/Jacobi226の非零小行列式、一般階数6、既存21成分との差、Gaussian基底の2-torsion表示・射影恒等式、Tateの5-isogeny商の係数一致 |
| `verify_pure_structure.py` | 1024/224型の重複度、P4への射影と反例、最小twistの全5階数の根基、14・12次元族、H5射影行列、両純階数6模型の正確な接空間26、9変数Pfaffian=detの全係数恒等式 |
| `verify_pure_twenty.py` | 純20次元成分の全相互Jacobi、開軌道20、一般階数4、純接空間20・全接空間80/38、混合2方向への延長 |
| `verify_nilpotent_component.py` | Ga⁴安定化群、6方向のcompatible族、orbit20/family26、18法方向の40二次障害、30所属恒等式と31824部分集合による局所上界26、一般階数6 |
| `verify_rank_four_component.py` | 六パラメータ族の全12変数Jacobi/Pfaffian恒等式、G＋族の微分26、sample Jacobi226/orbit22、非零4次Pfaffian、Q(κ)上で二つの6次元法方向を交換する有限安定化元 |
| `verify_rank_four_twenty_five.py` | 五パラメータ二次族の全11変数Jacobi/Pfaffian恒等式、G＋族の微分25、局所化した二次障害の上界5を19逐次所属恒等式と18564部分集合で検証、sample orbit22/Jacobi225/非零4次Pfaffian |
| `verify_heisenberg_decomposition.py` | 12平面、4五次錐、Bring錐の再構成、Q(ζ5)からQへの降下、正確なideal両包含、g飽和、51式のモデル代入、全136対のscheme交わりHilbert級数 |

各証明書は同名のJSON（`certificates/`）にある。再生成は各スクリプトの `--write-certificate`。通常は上書きせず照合する。

Heisenberg全分解の検証には `Singular` をPATH上に置くか、`--singular /path/to/Singular` で指定する。Python側は標準ライブラリのみを用い、Singularの `primdec.lib` と正確な標準基底計算を実行する。一時出力は自動で削除される。Bring錐の素性は原稿の完全線形系と飽和の証明を併用し、Hilbert級数一致だけに依存しない。

可換冪零成分の次元証明書はSingularで発見したが、通常の検証にSingularは不要である。30個のideal所属恒等式を全て展開して確認する。指定標本の接空間次元30は有理数上の一点の計算であり、一般非被約性を主張するものではない。

三つの局所問題の方程式は次で生成できる。出力先は任意の一時ディレクトリでよい。

```sh
python3 scripts/verify_borel_reduction.py \
  --write-slice-equations /tmp/gr25-slices \
  --eliminate-pure-slices /tmp/gr25-slices
```

消去前の全係数式は三つとも生成済みで、mixed/純W_-/純W_+について5656/5274/5656個。純二つの高次消去も実行済みで、42変数は906生成式・233594項、38変数は1085生成式・195049項、両方とも最大通常次数6となる。大きな展開出力は再生成できるため追跡しない。コード中のsector名 `pure_plus` は最高ウェイトλのW_-側、`pure_minus` は最高ウェイトμのW_+側に対応する（Cauchy対合の符号とは逆）。本文・研究方針ではW_-/W_+を使う。

**混合94変数idealの完全な高次展開・最小素分解・全成分の尽性は未完成。** 純42・38変数の全面的なGröbner分解は未実行だが、純部分の被約成分の尽性は `verify_pure_exhaustiveness.py` の小さい模型の計算と本文の幾何的証明で決定済み。D20はC_nil・C_4・C_25,4・C_25,4^nlに真に含まれる。906/1085式は定数係数の線形関係を除いた生成系であり、Gröbner基底や最小生成系ではない。


## 純尽性、三つの追加成分と局所スキーム

下表の6本は保存JSONとの通常照合を確認済みである。局所スキームの結論には、明示された全次数の論証を併用する。

| 検証コード | 厳密計算と証明への入力 |
| --- | --- |
| `verify_pure_exhaustiveness.py` | 純−階数4模型のJacobi階数96・軌道11・法19、25二次式89項、SingularによるI2=A∩Nの双方向包含（標準基底76/45）、純＋階数4模型の接空間26、階数2三軌道と二つの階数4への一次族 |
| `verify_nonlinear_rank_four.py` | 五パラメータ有理族の全11変数Jacobi/Pf6恒等式、標本orbit22/族25/Jacobi225、Pf4=456、二つの5変数有理グラフによる局所上界、旧族との正規化群商での階数8対≤7、両族の一般安定化群の単位成分Ga² |
| `verify_mixed_finite_stabilizer.py` | 次数6族の全13次数のJacobi係数、cocharacter恒等式、基点orbit24/族25/Jacobi227、非零Pf4=-50、t=1のPf6恒等0とorbit＋scale25、射影開軌道 |
| `verify_quadratic_branches.py` | D20開軌道点の18変数40二次障害を再計算、指定七素idealの交わりK、二つのLaurentグラフの飽和一致、I2⊂KとKの42標準基底各4乗∈I2、全42順序付き対の非包含。二次障害錐の根基は6次元3枝＋5次元4枝 |
| `verify_mixed_high_weights.py` | 最高二次数の13方向と二次補正を再生成、48二次式＋15三次式の全Jacobi ideal、根基19生成元の各3乗の所属恒等式、四線形枝への恒等代入、平方自由単項式idealの四成分、f²非所属・f³所属による閉制限の位数3冪零元。四指定標本の全Jacobi接空間・G/H軌道・Pf6恒等消滅・非零Pf4も確認。Python標準ライブラリだけで検証 |
| `verify_nonreduced_component.py` | q_nrの全Jacobi、全微分rank224・G軌道22・G×scale軌道23・接空間28、5法方向、13二次障害と二つの5×5乗法行列の一致、全35三次単項式の所属、Hilbert関数(1,5,2)と横断長さ8、Pf6恒等0とPf4=90。通常検証はPython標準ライブラリのみ |

純19変数idealと二次障害錐七枝の検証にはSingular 4.4.1を用いる。非線形25次元成分の通常検証はPython標準ライブラリだけで完結し、別途行ったSingular飽和次元5の検査を証明の入力にしない。

23次元成分に沿う全Poissonスキームの一般非被約性と重複度8は、表の有限計算に、主原稿 `thm:nonreduced-component` の群作用による形式的分離とNakayamaの証明を組み合わせて得る。二次障害の台や一標本の接空間だけによる推測ではない。横断5変数における全三次式の所属が高次idealを二次idealそのものへ確定する。一般開軌道上で大域的な積の自明化は主張しない。

Singularの `sat` と `sat_with_exp` の返り値を区別する。4.4.1では `sat(I,H)` 自体がidealであり、`sat(I,H)[1]` は最初の生成元だけになる。現行コードは `sat(I,H)` または明示的にリストを返す `sat_with_exp(I,H)[1]` を使う。Singularは `ERROR` 後も処理を続け終了コード0を返し得るため、Python側で成功標識とエラー行の不在を確認する。

純＋の117変数rank≤2スキームから(ac,bc)への消去は現行検証対象に含めない。再開に必要な入力だけを [純部分のノート](../../notes/pure_exhaustiveness.md) に保持し、確定した純尽性定理の入力にはしていない。


楕円族の境界計算は `python3 scripts/verify_elliptic_component.py --boundaries` で再現できる。指定6点の有理数上の接空間次元26,26,26,32,32,36を実行確認した。幾何学的なtheta group同定、Borel退化、負根群の多項式積分解は原稿の証明を入力とし、数値計算だけの結論としない。


## 法錐の固定方向と二つの階数6成分

下表の4本は通常照合がPASSし、法錐のBorel固定点定理による捕捉と各族の成分性を独立点検した。全てPython標準ライブラリのみを使う。

| 検証コード | 厳密計算と証明への入力 |
| --- | --- |
| `verify_mixed_fixed_directions.py` | 全Jacobi階数146、H軌道12、94法基底、四単純正根の同時作用階数87、U_+不変空間7次元、T0指標の重複度1,2,2,2、各固定方向族の全Jacobi恒等式。全混合成分の射影法錐が四族に交わる結論は本文のBorel固定点定理の証明を併用 |
| `verify_mixed_low_weights.py` | 元240変数5656式から低次数7変数閉部分を再生成。283式・6015項・次数4〜12、全式がDeltaで割れること、Delta³の5項所属恒等式、Delta²非所属をQ上で検証。探索時のSingularに依存しない |
| `verify_mixed_branch_a.py` | 3パラメータ有理族の分母払い後の全Jacobi係数、接26/G・H軌道22/族微分25、二・三次障害零と四次d⁴の係数16875/32、rank6、一般安定化群の単位成分Ga²、A³a全体包含の共役・トーラス式。独立な補空間による四次障害と有理族全Jacobiの再検算も行った |
| `verify_mixed_branch_b.py` | 全21変数ansatzのJacobi234係数行と26式の全行空間一致、4パラメータ有理族の分母払い後の26恒等式、接27/G22/H23/族微分27、Pf6=32、A³b全体包含。全族のE15不変性を全パラメータ係数で検証し、別標本のG/H軌道23/24と合わせて一般軌道23/24、一般安定化群の単位成分Gaを決定 |

低次数閉部分の式は `python3 scripts/verify_mixed_low_weights.py --write-equations /tmp/gr25-low-weights.json` で再生成できる。一般の94変数idealの完全展開や最小素分解を実行済みとは扱わない。C_25,6の一般重複度4には、四次障害に加えて以下の全パラメータ三次jetを用いる。全境界・特殊軌道の分類は未完成。


## 実際の代表族による全混合成分の捕捉

下表の4本と `verify_mixed_branch_b.py` は保存JSONとの通常照合がPASSし、捕捉定理と群作用の代表選択も点検済みである。

| 検証コード | 正確な計算と証明への入力 |
| --- | --- |
| `verify_mixed_fixed_atlas.py` | 元240座標の四cocharacterに対する全非負重み、零重み方向、実際のLie微分との一致、四線形族の全自己・相互Jacobi。全成分との実際の交差は本文の法錐・縮約の証明と併用 |
| `verify_mixed_isolated_point.py` | q+B2のJacobi階数155、接97、G/H軌道13、239横断方向の正次数、84法変数の次数別個数18/48/18、339二次障害。標準成分への包含と生成式次数上限10は本文の行列退化と標的ウェイトの証明と併用 |
| `verify_mixed_center_b.py` | Q(τ)上の全Jacobi階数168と最大小行列式、τ=0,1,−1,∞の有理数上の厳密階数、安定化Lie代数・正規形の外積恒等式、Poisson階数、Q(c)上の相対法70次元と冪単作用階数58・12固定指標。全G軌道分離は内在的な旗と行列式比の証明と併用 |
| `verify_mixed_fixed_pencils.py` | 四A1族と六点の全Jacobi、群作用の模型の一致、Q(t)上の核恒等式・最大小行列式とgcd、全有理例外点と5s²−9s+1の二次体での正確な階数、全G/H軌道次元とPoisson階数の層。代表の被覆性は二次形式とベクトルの正規形の証明と併用 |

最初の2本はPython標準ライブラリのみ、後2本はSymPy 1.14.0を用いる。四pencilの六つの有理標本は独立な有限体計算とも一致したが、この標本照合を有理関数体上の上界や全パラメータの証明の代わりにはしない。

系 `cor:mixed-five-pencils` は、五つの実際のA1族と八点で全混合成分を捕捉する。二次元固定族の有限比率と無限遠をP1の軌道パラメータにまとめる場合は、P1＋四A1＋七点となる。これらの代表での全高次局所成分は未分解であり、接空間が一定の開部分でも局所枝が一定とは結論しない。一般比率での12相対固定方向と三つの実際のA7への縮約は、その14次元飽和閉包を含む成分だけに適用する。


## 共通21次元冪零族への縮約と中央方向

下表の5本は証明書生成・通常照合の双方がPASSした。
本文のétale作用写像、法錐上の非零関数と縮約後の非消滅、次元の上下界、
二つの冪零族の相違の証明も点検した。qJ節と反例弧、PJの通常三次jetの必要十分性、二つの17次元軌道閉包と18次元への拡大は独立の監査でも確認した。

| 検証コード | 正確な計算と証明への入力 |
| --- | --- |
| `verify_mixed_center_b_retractions.py` | Q(c)上の252次minor、相対238座標での三cocharacterの全非負重み・各零7座標、全Jacobi零、正次数分布。四21次元族の標本の全接・G/H軌道・族微分、Poisson階数、二つのN族の全安定化Lie代数と交換子、総像・共通核を厳密計算。次元上界と一般値・相違は本文の旗の議論と併用 |
| `verify_mixed_pj_relative.py` | Q(u)上の全法56基底、冪単8作用、同時階数47、9不変方向と三指標。両端の全非負重みまたは唯一の負軌道方向、15/12次元固定空間の全Jacobi恒等式。全Wの重み−1〜11、Y接の非正方向被覆、正相対236基底と像180階数、全56法重みを再生成。通常次数≤18の全多項式模型は本文の正重み消去証明を併用。一般族を含む成分だけに適用 |
| `verify_mixed_isolated_borel.py` | qJの全84法方向、8冪単作用と10不変方向、全239スライスの二cocharacter、二A7の全Jacobi。中央二変数の全次数12までの計算からideal=x(x−2y)(x,y)^2を両包含で検証。具体的Poisson弧の一次中央方向と、二次に現れる7追加法座標の2χ指標も確認 |
| `verify_mixed_pj_cubic.py` | 全2χ核8・3χ核0、91三次残差・1462項、Q(u,v)上の係数8/拡大9、30個の9次minorのgcd、三候補と無限遠のQ(u)線形系。候補三方向の全Jacobiをt³まで復元。全91式の係数辞書roundtripも検証。通常三次jetを分岐弧の法錐排除と混同しない |
| `verify_mixed_pj_integrated.py` | 二族の全Q[u,t] JacobiとPf6、t指標同次性、Q(u)でG/H=17とduの軌道表示、標本の全接41/44・階数4。全安定化Lie7、導来列・下中心列・中心2・導来代数の中心化子、compatible中心外積と微分18、追加標本のG17/H18・全接41/44を再計算。18次元H軌道閉包の同定は外積線の非自明指標と併用し、四21族の非包含はproper incidence像と本文のLie代数の証明を併用 |

孤立代表の検証はPython標準ライブラリのみ、他はSymPy 1.14.0を使い、PJ三次jetの最大公約数にはpython-flint 0.9.0も用いる。
この5本における四つの21次元族の全接60/61/65/64は指定標本での値である。A2/A3については以下の追加検証と一様上界により一般値65/61も決定した。N24/N13については標本値のままである。
中央閉切断の根基を全法錐の方向排除へ使えないことは、全Jacobiを満たす弧で確認した。
各21次元族を通る全局所枝、中央方向の全高次枝、特殊比率だけを通る成分は未決である。通常三次jetの可能方向は三点と決定したが、ramifiedな法錐方向をそれらへ限定していない。二つの実際の族から17次元軌道閉包を得て、その一般全接空間は41/44と確定した。開軌道は四21族すべての外であり、17次元閉包自体は中心外積による18次元H軌道閉包に真に含まれるため全成分ではない。18次元閉包も後続の実際族に真に含まれるため全成分ではない。Lie代数による四族との分離は独立の密行列計算でも監査した。


## 正重み切片・標準成分への同定と一般可換族

現行の検証資産は次の通り。以下の各検証器で証明書生成・通常照合の双方がPASSした。補助点の四次計算も全8法変数から再生成して照合した。通常照合でも入力から式を再生成し、保存した結論だけを読むものではない。

| 検証コード | 正確な計算と証明への入力 |
| --- | --- |
| `verify_mixed_pj_half.py` | 半中央点の正規化・全安定化Lie代数・全23法表現と5不変方向。全正9法変数の像補正と全Jacobi、四生成式との両包含、五素idealの交わりとのidealそのものの一致。五枝の全接・軌道・族微分・階数。最大A7の全パラメータGa4固定恒等式、P1/P2の全4安定化行列のQ[a,b,c,d,z]恒等式と一般独立性、標準退化の標本との一致。全P0〜P3の標準包含は本文のH軌道上界・横断性を併用 |
| `verify_mixed_pj_half_standard.py` | P0/P1/P2/P3四標本への二次Cartan退化の全係数恒等式・全Jacobi。P0/P3は全接27から滑らかさ・唯一性を得て、全枝包含を既約性と併用。P1/P2は全接28・全7法の唯一二次式a1z、法重み0の6方向と1の1方向、全局所次元27。全枝包含や高次尽性とは区別 |
| `verify_mixed_pj_half_boundary.py` | P1/P2標本から出る二つの実Poisson直線、正指標・全Jacobi、非零点のG21/H22・全接27、全5法二次idealが平方一本であること、局所上界26。全非標準成分の実点捕捉と唯一27次元成分は本文の零切片正則性・弧の縮約を併用 |
| `verify_mixed_pj_half_four.py` | P4標本の全4法方向を積分する有理族、分母払い全Jacobi恒等式、全族共通Ga3の18Lie恒等式・全行列積零、G21/H22・族微分26・Jacobi階数226・rank6。全局所環正則26と新成分の分離は本文の幾何的証明を併用 |
| `verify_mixed_pj_half_two_component.py` | 型(2,3)のGa³を全族共通に固定する三次四変数族、36単項式の全Jacobi恒等式、全5法二次ideal(d²)、H22+4微分26、固定48空間の全接16・正規化群軌道12、正直線との明示共役。Borel不変25次元線形包の全不変性と第一基点の非零剰余も検証。基点と別標本のG21/H22・全接27・rank6。全成分性と型(3,3)からの分離は本文の次元論と一般安定化群を併用 |
| `verify_mixed_pj_half_one_component.py` | 第一境界点の12次元固定模型と全Jacobi12式の双方向係数包一致、七座標消去と二次関係、有理再parameter化の全式・原点正則性・法微分det、全5法二次平方、H22+4微分26、Ga³型(2,3)。第二成分との分離はtwo検証器のBorel安定25次元線形空間とproper incidenceを併用 |
| `verify_sixfold_local_completion.py` | 60方向の圧縮表示・53有理係数から次数34のηを再構成し、全[Φ,η]=0、全[Φ,Φ]=0、原点rank22/26/27、全Jacobi225、自己括弧の非零余像を確認。形式逆関数定理と組み合わせs1のC[[26,d]]/(d²)・唯一性・一般重複度2、r1の正確二成分を得る |
| `verify_mixed_pj_half_two_thickness.py` | 保存した次数10・104単項式・1556 B係数の多項式ηを入力とし、全[F,η]=0を直接確認。原点の第五法方向との一致、H22+四族+ηの階数27を検証。全二次平方との形式逆関数定理からC[[26,d]]/(d²)・唯一成分・一般重複度2を得る。外部CAS・探索jet不依存 |
| `verify_ga3_fixed_chart.py` | Ga3全固定空間の次元40、指定24基底・正規化群に関する不変性、全Jacobiと14二次式のideal一致、自由14座標からの全有理恒等式、q4共役・分母非零・H込み微分26。全40固定問題の分類はしない |
| `verify_mixed_pj_seventh_local.py` | 第七中央点の全26法基底、7次元冪単安定化代数、全36二次障害、根基八枝の両包含を支える所属恒等式・素性・非包含。全高次局所枝の八成分分解ではない。実際の不変A4とA7の全相互Jacobi、軌道＋A7微分25、rank6標本 |
| `verify_mixed_pj_seventh_probe.py` | 補助点q30の全8法変数・222像方向から四次までの初期式を再生成し、その根基を(x5,x6,x7)と決定。全局所次元上界27と実族による下界25を得る。三変数を高次消去した全形式idealの決定とは異なる |
| `verify_ga3_seventh_degeneration.py` | Q[r,t]上の有理族を14自由座標から再生成。全14式、44B係数の分母消去、分母(r−280)²(t+1225)(t+2450)、t分子次数5、全Jacobiとt=0で直線q+r(q30−q)への一致を直接確認。直線全体・E_(1/7)の新26成分帰属を証明し、q30局所下界を26へ改善 |
| `verify_abelian_generic.py` | A2/A3の全15次元線形族の相互Jacobi、一般全接65/61・相対44/40の重み別階数と一様上界。正規化した第一成分の全9係数についてPf=tr K+2δ−1、四次外冪の対称成分Γ=J−AJAᵀを恒等確認し、階数低下の代表でも全4Pfaffian消滅と非零2/6階数を照合。最大階数の旗復元・Jordan型による同型分類は本文の証明を併用 |

全て有理数上の計算であり、SymPy 1.14.0とpython-flint 0.9.0を使う。通常照合にSingularは不要である。新26次元成分の全法有理積分・次元上下界・一般安定化群と既知成分との分離は独立にも点検した。弧の最大重み/消失次数による実点捕捉、étale横断と法錐の対応、正重み像変数の有限多項式消去は本文に証明し、独立の論理点検も行った。A2/A3の一般軌道のW(D3)判定・一般全接65/61・相対44/40変数と次数上限7も独立に点検した。全相対idealは未展開・未分解であり、除外した特殊パラメータの局所枝は別問題である。


## C_25,6の全形式環と一般重複度4

`verify_mixed_rank_six_thickness.py` を生成・通常照合の双方で実行しPASSした。Q(t,c)上の六線形系（大きさ24、3、35、7、36、14）を毎回解き、合計116個の有理係数の原点正則性、固定補空間への所属、d³までのa⁰・a¹・a²の全九Jacobi恒等式を確認する。この三次jetを、三つの被約パラメータまで全次数3に切り詰めるものと混同しない。

演算にはpython-flint 0.9.0と `scripts/rational_functions.py` を使い、浮動小数点や有限体への特殊化を用いない。約5MBの再生成可能な係数式は追跡せず、`certificates/mixed_rank_six_thickness.json` に固定基底、係数ハッシュ、原点値と四次障害を保持する。通常実行でも全式を再生成して恒等式を検査し、ハッシュだけの照合にはしない。`verify_mixed_branch_a.py` の通常照合もPASSした。

別の検算でも全116係数の補空間所属・正則性と全九Jacobi恒等式を確認した。主原稿 `thm:mixed-rank-six-thickness` の法座標を保つグラフと形式解の一意性がI6⊂(d⁴)を与え、既存の非零四次係数16875/32が逆包含を与える。この論理を独立に点検した。従って完成局所環はC[[u1,…,u25,d]]/(d⁴)。一般重複度4には、被約台の正則性・唯一成分とHilbert–Samuel加法式を併用する。全境界での同じ厚みは主張しない。


## q30と全局所環の検証範囲

| 検証器 | 厳密計算と本文の証明への入力 |
| --- | --- |
| `verify_sixfold_q30_completion.py` | 全222像・8法の五次2853残差、全単項式倍530次元、次数別2/24/116/388、六つの真正な五次単項式と法Hilbert関数(1,8,34,96,214,404)をQ上で再生成。根基は不変、五次だけでは上界27 |
| `verify_sixfold_q30_dimension.py` | 全222像消去と四線形式の切断でHilbert関数(1,4,8,5,3,2,1,0)・長さ24を再生成。一パラメータを二乗零まで残した切断は長さ46。局所次元26、非CM、最高次元形式枝は高々22。修正古典Yang–Baxter錐の有限射性に用いる階数300と対称行列式5、全33部分写像、q30の分離係数−1225000をQ上で検証 |
| `verify_sixfold_q30_candidates.py` | 標準持上げの独立性、C25,6 の共通外積因子、q30 の Pfaffian −3125000、可換条件二行を加えた切断の長さ13、固定24空間の極限と Jacobi 微分階数10、補正接方向での交換子微分 (0,245000) を Q 上で検証 |
| `verify_sixfold_q30_new_component.py` | 固定40空間、四パラメータ全 Jacobi 恒等式、t=0 での追加一次変形、全252方向の標本の226次小行列式51341 mod 65521、固定 Jacobi 微分の階数24と二次障害を加えた階数26を再生成。C26,* の成分性と全固定環の二関係 tv,v² を認証 |
| `verify_sixfold_ga3_three_points.py` | 二つの十一パラメータ族の大域性、全 Jacobi 恒等式、軌道・微分の階数、全252方向の226次小行列式 20081・32116（法65521）、第二族から D への有理退化の全係数を再計算。二族の分離は主原稿の正規化群の議論も用いる |
| `verify_sixfold_boundary_completion.py` | r1/r2の全7法三次jet、線形形ℓとa5²、正直線の全224像の定行列式・全252接同型を検証。重み、Nakayama、形式Morseによる全次数の証明と合わせ、全完成環C[[25,u,d,z]]/(uz,zd²)、二primary成分・交叉・nilradical・Hilbert級数を得る |

六様体の四次計算は `verify_sixfold_intrinsic_step.py` に保持する。全五次の再現先は `verify_sixfold_q30_completion.py` であり、全五次初期ideal K5=K4+x7²(x3,x4)³+x4²x6x7(x3,x4) を決定する。法Hilbert関数は(1,8,34,96,214,404)、軌道22方向を加えた全環では(1,30,463,4892,39770,265196)。実装は全法二次括弧と全Jacobi線形化で既存辞書表示との一致を確認し、FLINTで有理数の全計算を行う。標数65521の六次Hilbert値678は有限体の観察にとどまり、標数0の証明書には含めない。[四線形式の切断](../../notes/sixfold_q30_dimension.md)が与える上界26と、型(3,3)成分への実退化の下界26が一致する。[共変量による判定](../../notes/sixfold_q30_candidates.md)と[第二の成分](../../notes/sixfold_q30_new_component.md)の構成から、既知34成分中で通るものは C26,Ga³ と C26,* の二つだけで、通常の交叉は正則25次元。全完成環と未知成分の有無は未決。

六様体の全二重環・境界環は、全双数族の接同型からのI⊂(d²)、非零二次障害による逆包含、重み付き全像消去・Nakayama・形式Morseを本文と独立監査で確認した。全完成環を有限jetだけから推測しない。全五次jetの通常照合は約5分で、Q上の全再計算と証明書照合がPASSしている。形式証明器・外部査読・包括的新規性確認は未実施。

## 第六行の標準形の候補

[研究ノートの証明案](../../notes/sixfold_split_four_normal.tex) の末尾の一候補について、SymPy で Jacobian の係数4と一般の Hamilton 直線の加速度の消滅を確認する。標準形の導出と実現可能性はこの計算の対象外である。

~~~sh
python3 scripts/verify_sixfold_split_four_normal.py
~~~
