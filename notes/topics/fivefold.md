# 五様体：全成分尽性の現行課題

2026-12-30 / v0.114

全体の尽性は [残余の計算手順](../exhaustion.md) から再開する。階数二の全評価軌道は十二型。評価条件付きの消去後は1〜20変数である。階数四では q* を避ける成分もあるため、個別の局所解析には別途被覆が必要である。

**[一般点で葉に接する非零大域場を持つ一般階数二成分は正確に五つ](../fivefold_affine_pairs.md)** である。二次元 Lie 部分代数の外積から生じる三つと、根基上および根基外の射影から生じる二つで尽きる。外積の三成分の一般点は [六様体への延長](../sixfold_affine_extension.md) が二点あり、一方は一般階数二、他方は六である。

**六様体の一般階数四で、一般葉に接する非零大域場がないとする。外積平方が因子上で消えることと、錐の斉次中心が重み (1,1,2) の多項式環であることは同値である。** [方向空間からの第一積分の延長](../rank_four_directions.md) と線形作用の解析で示した。一次中心が一つだけなら、[商はアフィン平面のコンパクト化](../rank_four_affine.md) で、中心は重み (1,2,2) の多項式環または重み付き完全交叉である。[滑らかな五様体への制限](../rank_four_quadratic_lift.md) で大域接場がなお零なら、[等方直線の二次切断](../fivefold_quadratic_square.md) の平方根の性質により前者に限られ、二つの二次生成元が制限の全中心を生成する。

五・六様体で同じ大域場の消滅の下、[有理商の Cox 環と重複度](../rank_four_quotient.md) から中心を復元する。五様体の生成次数は (1,2)、(1,3)、(2,2) に限る。(1,2) で一次中心が根基射影の底から来て括弧が底に降りない全点は [八変数の族と自己同型](../fivefold_singular_pole.md) で尽きる。底の外で切断が特異なら、根基を含む二平面上で四形式が非零の全点は [九変数の族とその移動](../fivefold_singular_mixed.md) で尽き、閉包は既知の十八次元成分となる。滑らかな四様体への階数低下は [五様体では一軌道](../fivefold_rank_four_pencil.md)、[六様体では中心の鉛筆による切断で二軌道](../rank_four_net.md) である。

[一般葉の代数性](../rank_four_algebraic.md) は同じ大域場の消滅を仮定して一般の Gr(k,N)（N≥5、2≤k≤N−2）にも及ぶ。五・六様体で [一次中心がそれぞれ一つ、二つ以上](../rank_four_center.md) あれば、大域場の有無を問わず中心は一次式と次数三以下の一式の多項式環となる。外積平方の零因子の次数は一般に高々二で、等号では [線形射影の葉層](../rank_four_minimal.md) となる。余次元一・二の次数零葉層のスキームを、余次元二の Lagrange Grassmannian を除く Picard 数一の既約 cominuscule 等質空間で決定した。

**五・六様体の [一般階数二の構成と重複判定](../rank_two_cone.md)** を得た。[葉に接する非零大域場](../rank_two_algebraic.md) がない全点は、錐上の [共通次数48以下の第一積分](../rank_two_degree.md) から復元できる。一般葉の閉包の次数は五様体で30以下、六様体で37以下。この場合、独立な Poisson 超平面が [五様体で二つ](../fivefold_central_pair.md)、[六様体で三つ](../rank_two_net.md) あれば Euler 族に入る。六様体では [滑らかな四様体を切る二つ](../rank_two_pencil.md) でも十分である。五様体からの階数二を保つ延長は空または被約一点である。一般の Gr(k,N) にも次元に応じた次数評価がある。この有限次数の表示でどの既約成分が現れるかは未決である。

**[根基からの射影による十九次元成分](../fivefold_radical_projection.md)** は一般階数二、横断環は四変数の極大イデアルを二乗して割った一般長5の環である。全点が六様体の旗からの成分に延び、一般点の全延長は互いに非同値な被約直線となる。

[葉に接する非零大域ベクトル場がある全構造](../../papers/sections/global-tangent-fields.tex) は二次元 Lie 部分代数の外積、根基上・根基外の射影による二型、補空間の選択による例外一型から得られる。射影による二型はともに十九次元成分を与え、例外型は一般階数四へ変形する。二次元 Lie 部分代数の外積が与えるのは [第八行・第九行](../fivefold_mixed_geometry.md) と [B 曲線](../fivefold_nonvertical_e5.md) の十四次元三成分である。

**[一点からの射影による十九次元成分](../fivefold_projection.md)** は一般階数二で、一般点の直線安定化群は加法群である。根基外の一点から Gr(2,4) への射影が双ベクトルを零に送るとき、底の射影変換とファイバーの平行移動から全解を構成できる。[六様体の二十九次元成分](../sixfold_projection.md) からの制限でこの成分を支配でき、一般の全延長スキームは一本の被約アフィン直線となる。

**第20固定平面の尽性を証明した。** 一般点の直線安定化群の極大トーラスがこの平面を与え、指標が自明な全成分は [割線型の十六次元成分](../fivefold_fixed_001_secant.md) 一つである。[最後の一次元の階数一型](../../papers/sections/fivefold-fixed-001-rankone.tex) は上の十九次元成分と [通常定数交叉が Θ₈ の十七次元成分](../fivefold_qstar_fifth.md) の和に含まれ、どちらも一般点の極大トーラスが自明である。

第20固定平面の [接線型の全延長](../sixfold_cut_tangent.md) は各符号の一般点で交わらない二直線である。正符号は全て一般階数四、負符号は各直線の一点を除いて一般階数六となる。特殊ファイバーには二次錐も現れる。

[第20固定平面の有限射と同時冪零性](../fivefold_fixed_001_finite.md) により、一般点でこの平面が極大トーラスを与え指標自明な成分では、補正は非零平方零、水平成分の安定化 Lie 代数は非零で全元が平方零である。その Lie 代数は可換で一次元二型と二次元二型に限られる。[二次元の割線型](../fivefold_fixed_001_secant.md) は一つの16次元成分で尽くした。[接線型の両符号](../fivefold_fixed_001_tangent.md) と [一次元の階数二型](../fivefold_fixed_001_ranktwo.md) も未知成分の候補から除いた。

[第20固定平面](../fivefold_fixed_001.md) が極大トーラスを与え指標自明な成分の一般点では、三角型も非零修正型も除かれ、補正と括弧がともに非零となる。個々の点での対称性とは区別する。[六様体への延長](../sixfold_cut_sp.md) は修正型では全ファイバーを記述できる。

[第20固定平面の二つの射影](../fivefold_fixed_001.md) を使う。射影三空間側は高々二つの補正と一次式で判定でき、二次超曲面側では [水平射影の射影像の次元は高々11](../fivefold_fixed_001_spinor.md) である。固定部分のスキーム構造や特殊点の全軌道は未決である。

直線安定化群の極大トーラスが一般点で一次元で、指標が第89平面を与える成分は [高々一次の三成分](../fivefold_plane_affine.md)、[二次の四成分](../fivefold_plane_quadratic.md)、[三次の五成分](../fivefold_plane_fermat_fibers.md) の合計十二成分で尽きる。指標が自明な場合は [最初の十五平面](../fivefold_fixed_planes.md) と [第15](../fivefold_fixed_short_root.md)・[第17](../fivefold_fixed_113.md) に続き、[第16](../fivefold_fixed_101.md) と [第18の正の層](../fivefold_fixed_100.md) を完了した。[第18の非正の層](../fivefold_fixed_100_lower.md) と [第19の正の層](../fivefold_fixed_111.md) も解いた。第19の非正の層は [四次式非零](../fivefold_fixed_111_quartic.md) と [四次式零](../fivefold_fixed_111_zero.md) に分けた。[第20の最後の型](../fivefold_projection.md) も解き、指標自明な場合の全固定平面を扱った。

五様体では [第85平面を除外](../fivefold_plane_eightyfive.md) し、第86・87平面は [正の層が零の場合](../fivefold_plane_lower.md) と [残りの層](../fivefold_plane_upper.md) を合わせ、それぞれ十成分、六成分で尽くした。[第89・90平面の複体](../fivefold_plane_ninety.md) と [第90平面の候補](../fivefold_plane_lie.md) に続き、第90平面では [指標 p₀ または p₁ の場合](../fivefold_plane_open.md) を二十成分で尽くし、[指標 p₂・p₃](../fivefold_plane_closed.md) まで含む全体は二十一成分となる。対象は一般点で直線を保つ極大トーラスが一次元かつ直線への作用が非自明な場合である。

五様体では **226成分以上**、q* では **257形式枝以上** を認証した。[第90平面の四つの定数交叉](../fivefold_plane_values.md)を決定し、[指標 p₂・p₃](../fivefold_plane_closed.md)の解析から一般長16の十四次元成分を加えた。第89平面では [二次のアンカー](../fivefold_plane_algebroid.md) の[十六候補を全て除外](../fivefold_plane_quadratic.md)し、[高々一次](../fivefold_plane_affine.md) を三成分で尽くした。[三次のアンカー](../fivefold_plane_anchor.md) のうち [三単根型](../fivefold_plane_fermat.md) から二成分を加えた。認証した226成分のうち q* を通るものは206個、Q000 を通るものは172個、全 W₀ を含むものは152個である。一般点で直線を保つ最大トーラスが一次元で、その作用が非自明な場合、[三単根型の例外値](../fivefold_plane_fermat_fibers.md) を解決し、第89平面の全十二成分を確定した。点を固定する場合も [固定空間が22次元以下の十五平面](../fivefold_fixed_planes.md) で五成分、[第15固定平面](../fivefold_fixed_short_root.md) と [第17固定平面](../fivefold_fixed_113.md) で三成分を加えた。[第16固定平面](../fivefold_fixed_101.md) を全て除外し、[第18固定平面の正の層](../fivefold_fixed_100.md) から六成分を得た。[第18固定平面の非正の層](../fivefold_fixed_100_lower.md) を全て除外し、[第19固定平面の正の層](../fivefold_fixed_111.md) から二成分を加えた。第19固定平面の非正の層では [二元四次式が非零の場合](../fivefold_fixed_111_quartic.md) を除外し、[零の場合](../fivefold_fixed_111_zero.md) からさらに一成分を得た。

[第71・77・80平面の判定](../fivefold_plane_cubic.md) で、通常定数交叉が三次超曲面の十六次元成分を得た。[せん断型五平面](../fivefold_plane_pivots.md) で得た七成分のうち三つは既出である。[第66平面の四成分](../fivefold_plane_pivot_orbits.md) と [第78平面の三成分](../fivefold_plane_last_shear.md) を重複を除いて加えた。[対数的標準な六様体からの制限](../sixfold_smooth_residue.md) の像閉包は八成分である。

[第53平面の六候補](../fivefold_plane_fiftythree.md) のうち三つは十六次元成分で、残る三つには十七次元成分への変形がある。いずれも通常の定数交叉が判別式の零集合に入るため q* を通らない。

[第83平面からの十七次元成分](../fivefold_plane_seventeen.md) は q* を通らず、通常定数交叉は八次元である。[十六次元成分](../fivefold_plane_sixteen.md)、[二つの境界枝](../fivefold_plane_crossings.md)、[四次式の特殊値](../fivefold_quartic_jumps.md)、[せん断](../fivefold_plane_shear.md)、[軸](../fivefold_plane_axis.md)、[対角](../fivefold_plane_diagonal.md) と合わせ、重複を除いて二十成分を得た。

[特殊点の二枝](../fivefold_jump_plane.md) と [二元四次式の三根型](../fivefold_binary_quartic.md) から各一成分、[四十平面の解族](../fivefold_plane_regular.md) から重複を除いて二十三成分を加えた。一般点の直線を保つ最大トーラスの作用が非自明な場合、二次元トーラスでは正確16成分、一次元で根基を除いた四次元表現の四指標が相異なれば正確55成分である。後者は中央化群が対角トーラスの34成分とせん断が一本の21成分に分かれる。

[B(−32/3) を通る全成分](../fivefold_b_special_branches.md) は15個で尽きる。[二つの十五次元成分](../fivefold_plane_constants.md) は q* も Q000 も通らず、評価の幾何一般ファイバーは六つの有理な成分に分かれる。

[接次元の跳躍](../fivefold_jump_smooth.md) と [二重成分の特殊点](../fivefold_jump_double.md) から一般に正則な十二成分、[さらに一般長二の三成分](../fivefold_jump_ribbons.md) を得た。[せん断型の七直線](../fivefold_shear_exclusions.md) では五十片のうち四片だけが全成分を与える。このうち一般長23の成分の定数交叉は [捕捉閉集合](../fivefold_shear_eight.md) に一致する。

一般点の直線を非自明に保つ最大トーラスについて、[二元形式型の十直線を二本、一次元トーラスの592平面を91枚に絞った](../fivefold_projective_planes.md)。[B(−32/3)](../fivefold_b_special_plane.md) では局所次元を16と確定した。

五様体で、直線安定化群の極大トーラスが二次元で直線に非自明に作用し、その中央化群が極大トーラスとなる場合を調べた。[130種類の飽和閉包のうち全既約成分になるのは正確に11個](../fivefold_mixed_exclusions.md) である。残る119個には一般点を通る横断変形を与えた。

この11個のうち七つが従来の80成分と異なる。[B(±16)](../fivefold_b_sixteen.md) を通る四つとともに集計した。[B(−4) の全四枝](../fivefold_b_minus_four.md) の帰属と、[新しい階数二の二曲面](../fivefold_mixed_geometry.md) の全表示点での同型・有理中心・葉も決定した。

五様体では、一般階数二の曲線 [B(t) の特殊点から六成分](../fivefold_b_local.md)、[曲線を含む固有空間から二成分](../fivefold_b_weight.md) を得た。八つとも十四次元で一般階数四である。うち六つは全定数空間を含み、二つは [六次・十次超曲面](../fivefold_b_constants.md) を定数交叉に持つ。

[直線安定化群の極大トーラスが二次元で、直線に非自明に作用する全点](../fivefold_projective_lines.md) は Weyl 共役を除き82通りのウェイト直線に分かれる。これは成分数とは別の集計である。

五様体で [六つの切片を含む全成分](../fivefold_nonvertical.md) を決定した。新たに十五次元六成分を得て、さらに [E₅ の境界](../fivefold_nonvertical_e5.md) から **一般階数二の十四次元成分** を得た。後者は Gaussian 成分と同じ定数錐を持ち、一般長は二である。

五様体で [評価像が Ω₈ となる全 Poisson スキームの既約成分](../fivefold_omega8_vertical.md) は、**次元によらず11個で尽き、すべて有理である**。q* での形式枝は計15本である。 [十五次元以上の五成分](../fivefold_omega8_exhaustion.md) に十四次元の六成分が加わった。

評価像が [Ξ₆](../fivefold_qstar_xi_exhaustion.md) または [Ω₇](../fivefold_omega7_exhaustion.md) に等しい成分は、**次元によらずそれぞれ一つ、三つで尽きる**。後者の三成分では [q* における完成環](../fivefold_omega7_gluing.md) を決定した。特殊ファイバーは被約であり、評価写像は q* で平坦でない。

従って全 Poisson スキームの既約成分のうち、**q* を通り [垂直条件](../fivefold_qstar_pf_exhaustion.md) を満たすものは15個、対応する形式枝は22本** で尽きる。

垂直条件を課さない場合にも、[評価固定後に九次元以上を保つ九成分と十三枝](../fivefold_qstar_six_dimensional.md) は決定済みである。[第二 E 型](../fivefold_qstar_e2_exhaustion.md) には九次元一つと八次元三つのファイバー成分がある。

五様体では q* での [全環の重複度は44](../fivefold_z_special_fiber.md)。[正模型の七次元成分](../fivefold_qstar_max_fiber.md) は二つで尽きる。[既知の17次元成分の評価](../fivefold_seventeen_evaluation.md) を使い、全定数空間を含む17次元成分の尽性を [一般三切断の残余長が16かどうか](../fivefold_general_three_section.md) に帰着した。長さの確定は残る。

| 評価像 | 全 Poisson スキームのうち垂直条件を満たす既約成分 | 成分数 | q* の形式枝数 |
| --- | --- | ---: | ---: |
| Ξ₆ | 第一 E 型 | 1 | 1 |
| Ω₇ | U 型三成分 | 3 | 6 |
| Ω₈ | C^Ω₁₈、C^q₁₇、第二 E 型、C(M₁)、C(M₀)、下表の十四次元六成分 | 11 | 15 |
| 合計 | q* を通り垂直条件を満たすもの | 15 | 22 |

この表では次元を制限しない。[q* での評価ファイバー F が八次元以上の垂直七成分・十枝](../fivefold_qstar_pf_exhaustion.md) や、垂直条件を課さず F が九次元以上の九成分・十三枝とは集計条件が異なる。

幾何一般評価ファイバーから三つの加法群の作用を除いた切片の次元は、大域成分の次元から11を引いた数となる。下表では複数の成分をまとめた行も、幾何一般ファイバーの既約成分数と q* での形式枝数は大域成分一つ当たりで示す。

| Ω₈ 上の成分 | 幾何一般ファイバーの切片 | 切片の次元 | 幾何一般ファイバーの成分数 | q* の形式枝数 |
| --- | --- | ---: | ---: | ---: |
| C^Ω₁₈ | D₀,₃ | 7 | 1 | 1 |
| C^q₁₇ | R₂ | 6 | 1 | 1 |
| 第二 E 型 | R₁ | 5 | 1 | 1 |
| C(M₁) | M₁ | 4 | 1 | 1 |
| C(M₀) | M₀ ∪ ι(M₀) | 4 | 2 | 2 |
| C(Zⱼ)（j = 2, 4, 6） | Zⱼ と ι(Zⱼ) | 3 | 2 | 2 |
| C(P₂)、C(E₂)、C(E₄) | P₂、E₂、E₄ | 3 | 1 | 1 |

最初の五成分で q* における評価ファイバー F の次元は順に10、9、9、7、7である。C(M₀) と C(Zⱼ) では鏡映 ι が幾何一般ファイバーの二つの既約成分を交換する。ここで Zⱼ、Pⱼ、Eⱼ は [曲面の表](../fivefold_omega8_surfaces.md) の記号であり、切片の欄では Euler 倍率を戻した閉包を表す。第二 E 型は十六次元で、十四次元の C(E₂) とは異なる。

[垂直条件を課した閉スキームで Ω₈ を支配する成分](../fivefold_omega8_descent.md) は22個である。上表の十五次元以上の五成分、[Pₚₒₗ からの成分 Dₚₒₗ](../fivefold_omega8_p1.md)、Z 型5、P 型4、E 型7の計16曲面からの十六成分である。全 Poisson スキームでも既約成分となるのは、五成分と十六曲面からの六成分を合わせた11個である。

証明は [一般評価の正模型](../fivefold_omega8_model.md) から、[両端に会う族](../fivefold_omega8_polar.md) と [その H 飽和](../fivefold_omega8_p1.md)、[四座標が消える部分](../fivefold_omega8_central.md)、[q = z = 0 かつ h ≠ 0 の部分](../fivefold_omega8_rankone.md)、[二つのグラフ](../fivefold_omega8_graphs.md)、[開軌道](../fivefold_omega8_open.md)、[十五次元以上の尽性](../fivefold_omega8_exhaustion.md) へ進む。

十四次元では [一般長3の二成分](../fivefold_omega8_small_orbits.md) と [正則な開 H 軌道を持つ四成分](../fivefold_omega8_samples.md) を得る。残る十曲面は [横断曲線による五つの排除](../fivefold_omega8_transverse.md)、[P₃](../fivefold_omega8_p3.md)、[E₁ と E₇](../fivefold_omega8_e17.md)、[E₃ と E₈](../fivefold_omega8_tori.md) に分けて判定した。

**全126方向で認証済みの全成分は少なくとも226個で、全尽性は未決である。** 次元分布は `21,19×2,18×2,17×8,16×18,15×81,14×114`。一般階数二は6成分、一般階数四は220成分であり、後者のうち正確に206成分がq*を通る。q*の全完成環を9平滑因子・33法変数・137式で表示し、全29正模型・7二次CI・三次延長障害・純2閉cut四直線と平方零socleを決定した。全局所環と完成環は非被約・非CMで、次元は18。L/V/L′の通常の定数交叉はΞ8。新17成分と全四pencilの帰属、一般階数四の全220成分の通常定数交叉を決定した。十七次元以下の通過成分の尽性、全相対準素分解、q* を通らない成分の捕捉が残る。[22変数開の標本](../fivefold_qstar_open.md)の正確な全局所次元15とSp1/新14二成分帰属・非被約非CM性、[捕捉閉集合の正規化・導手](../fivefold_constant_capture_reduction.md)、[新17表示族の全群・同型・有理体と葉閉包](../fivefold_qstar_new17.md)を次の分解入力に使う。

**[q* を通る十八次元成分](../fivefold_qstar_top_exhaustion.md) は C^Ω₁₈ と Cᶻ₁₈ で尽きる。** 両成分の q* での完成は整域で、十八次元形式枝も正確に二つである。前者は正則、後者は特異であり、[全環の重複度](../fivefold_z_special_fiber.md) は 1 + 43 = 44 である。[q* に退化できる定数点](../fivefold_constant_boundary.md) を含む W₀ のある開集合では、局所次元は18で、十八次元形式枝は Ω₈ 上で二つ、その他で一つである。この尽性は q* を通らない十八次元成分の有無を決めない。

[判別式が消える十四次元成分](../fivefold_a3b_component.md) は **一般階数四で q* を通らない**。通常の定数交叉は正規な二次超曲面 Δ=B²−4AC=0 であり、Δ(q*)=Δ(Q000)=1 である。開 H 軌道の全安定化群は ker(a³b) に共役で、一般横断環は長さ5、Hilbert 関数 (1,3,1) となる。

[二次元トーラス固定部の分類](../fivefold_torus_exhaustion.md) により、G 安定化群が二次元トーラスを含む点全体の閉包は **27成分の和** である。内訳は16次元が Z₀, Z₁ と E 型第二、15次元が23成分、14次元が判別式の成分である。未知成分の一般点での G 安定化群のトーラス階数は高々1である。

[第二の十八次元成分](../fivefold_qstar_omega18.md) C^{Ω}_{18} は正模型の七次元成分から得られる。一般に正則で、一般階数四、G/H軌道次元14/15であり、両安定化群の単位成分は加法群である。通常の定数交叉はΩ8なので、q*を含みQ000を含まない。全W0を含む [零pencilの十八次元成分](../fivefold_s_zero_component.md) とは異なる。

[短根の円錐から得た十五次元成分](../fivefold_ab_component.md) の一般G/H軌道次元は13/14、両方の全安定化群は ker(ab) である。既知の三重成分との交叉には全W0を含む十四次元部分があり、その表示点 X(5) を含む非空開で全完成環は C[[s₁,…,s₁₄,u,v]]/(u³v) となる。[非零ウェイトの全解](../intrinsic_weight_ranks.md) についても各点の一般階数と少なくとも一つの大域帰属を決定した。

[S固定部の二族](../fivefold_s_torus_components.md) と [P1を含む第三族](../fivefold_p1_complete_local.md) から、新しい十五次元成分 `C^{S,1}_{15},C^{S,2}_{15},C^{S,3}_{15}` を認証した。全て一般正則・一般G/H軌道13/14・連結安定化S=ker(bρ)である。全normalizerにはT3と根基へのE24 shear、a反転を含める。固定部の枝数だけで成分数を加算せず、全126接と実族・作用の微分階数を併用した。三成分とも通常定数交叉は全W0である。

[全S固定16方向39式の被約分解](../fivefold_s_fixed_decomposition.md) は正確17成分（4次元9・5次元8）であり、H飽和閉包は旧C^{bρ}_{15}・新S1〜S5・既知Z0/Z1の正確8成分となる。S4の一般全環はC[[15,ε]]/(ε²)、S5は一般正則15で、両者の通常定数交叉は全W0。[六S型の一般G/H同型・全群・商体](../fivefold_s_torus_moduli.md) を決定した。固定部の全primary構造や他の一般安定化型の成分尽性は未決である。

**P1の全完成環は C[[s1,…,s14,u,v]]/(uv,v²)** であり、唯一の通過大域成分はC^{S,3}_{15}である。被約枝は正則十五次元、平方零nilは十四次元H軌道上に支持される。新C^{S,3}_{15}はb*・p_a・p_oも含み、b*では正確六つ、p_a/p_oでは正確七つの通過大域成分を得る。非線形な実有理曲線で下界十五を証明している。[旧成分排除・非直線性](../fivefold_qstar_p1_local.md)、[根基shearと評価の閉条件](../fivefold_p1_component_exclusions.md) を保持する。六次式の値−320が排除するのは旧C^{bρ}_{15}だけであり、S型全体ではない。

旧C^{bρ}_{15}の [通常定数交叉・全正規化・導手](../fivefold_brho_constants.md) は整な六次超曲面 Ψ=p0 p4²−p1 p3 p4+p2 p3²=0、導手(p3,p4)、特異台Ω8である。この被約大域成分も非正規で、q*では [正確に二つの特異な十五次元形式枝](../../papers/sections/fivefold-brho-two-branches.tex) を持つ。既知の一般階数四の220成分中正確に206成分がq*を通り、このうち旧 S 型、Cⁿ₁₇、三つの U 型、C(M₀)、C(Z₂)、C(Z₄)、C(Z₆)、五次超曲面上の二成分、B 型第四・第五、D(17,5)、D(19,0)、J2、J4、J10、せん断型 (7,7)、P9、四次式の三根型、A(32,1)、A(6,1)、A(17,3) の計二十四成分が各二枝を持つ。

q* の各通過成分でまず一枝を数える。上の二十四成分に加え、V(r) を通常定数交叉に持つ六成分でも各二枝以上がある。第66平面の追加四成分に順に4,2,2,1枝、第78平面の十四次元の二成分に各二枝がある。[第81平面](../fivefold_plane_eightyone.md) で V(r) 上の D₅ を除くと、D₄、T₄、T₅、T₆ に各二枝以上がある。ここまでで **206 + 24 + 6 + 5 + 2 + 4 = 247** 枝を得る。

さらに [第70平面の成分](../fivefold_plane_axis.md) では、通常定数交叉 V(Ψ) の q* での完成環が [通常二重点と平滑八変数の積](../fivefold_brho_constants.md) である。定数の包含が評価の切断を与えるので、交叉の完成環は成分の完成環へ単射で入る。従って二つの冪零でない元の積が零となり、成分の完成環の被約化も整域にはならない。この成分に少なくとも二枝があり、上で数えた一枝との差は一枝である。さらに [第90平面の三超曲面](../fivefold_plane_values.md) と [追加の十四次元成分](../fivefold_plane_closed.md) で一、四、二、二枝を得る。さらに [点固定の五成分](../fivefold_fixed_planes.md) 中の R,3 と R,4 でも各二枝である。[第18固定平面](../fivefold_fixed_100.md) の V(Ψ) 上の二成分も各二枝以上を持つ。基準の一枝ずつを超える五枝と二枝と二枝を加えると形式枝の下界は **247 + 1 + 5 + 2 + 2 = 257** となる。既知226成分のうち Q000 を通るものは正確に172個、全 W₀ を含むものは152個である。全成分の尽性は未決である。

**b*の全被約枝と通過成分は正確に六つで尽くされる。** 十五次元のSp1・Torus・Ga・S3の四枝と十四次元の二枝であり、各被約大域成分の完成全体が対応する一つの正則枝になる。全環の次元は15、接次元22、Hilbert–Samuel重複度13、深さ13である。[全接錐と準素分解](../fivefold_bstar_cone.md)により、九法環の最小関係式27本、接錐の最小斉次生成元42本、六極小素と四埋込素、冪零指数7を決定した。四埋込素の台は L 軸、P1 軸、Ga と Torus の共通軸、九法原点である。全接錐の被約台は四つの既知接平面であり、第五の必要平面は現れない。全15組の通常交叉も決定した。S4/S5はb*を含まない。p_a/p_oには、一般に全Poisson環が正則な新しい14次元成分も通り、別の尽性証明で正確七つとなる。 [全尽性と負軸](../fivefold_s45_boundary.md)・[軸一意性](../fivefold_bstar_branches.md) を参照する。

負軸の非零点Q_−(0,c)では、全四法の五次初期関係が与える重複度上界11と、実在するGa/S3の一般長10+1が一致する。このため全接錐を決定でき、全環は次元15・接次元18・CM・重複度11・埋込素なしとなる。被約全環は十四平滑因子とnodeの積、nilは四乗零で、横断nilの冪の自由階数は9,6,3である。さらに非零負斜線 S− との[全完成環の同型と準素分解](../fivefold_negative_primary.md)を得た。横断交叉の長さは4、全環のCM型は3である。原点 b* の準素分解は九法環で独立に決定した。p_a の全準素分解は未決である。

Ga型の一般全環は正則十五次元基底上自由階数10、CM型3、nil四乗零である。a=2を含む非空開でKodaira–Spencer類が非零であり、重み付き8変換の階数7にパラメータ微分を加えると8になる。全30非斉次変換を許す独立確認でも階数12から13へ上がる。基底とnilの座標を混ぜる抽象的同型も含め、固定Artin環との積は存在しない。判別式とtraceが非零の開では二つの有理不変量が抽象代数同型を完全に判定する。二不変量の写像次数132・199から一般パラメータは復元でき、明示的な非空開では同型はパラメータ一致と同値となる。除外特殊層と全Poisson完成環の同型分類は未決である。 [Artin変形](../fivefold_ga_artin_variation.md) を参照する。

S4の零パラメータpencil q_t=Q4(t,0), t∈P1では、全G/H同型がt↔1/tで尽くされ、両有理商体はC(t+1/t)となる。全安定化群と全126接階数を決定し、一般接22から跳ぶ点は正確12点、商上7値である。H飽和閉包は13次元でb*を含まない。接共鳴のFitting重数を全Poisson環の準素重数とは解釈しない。全完成環の準素構造は未決である。 [零pencil](../fivefold_s_zero_boundary.md) を参照する。

**新しい18次元成分と、一般に全Poisson環が正則な14次元成分を認証した。** [零pencilからの成分](../fivefold_s_zero_component.md) `C^z_18` は六パラメータ族とH作用で一般全接18を張る。[開標本からの第三14成分](../fivefold_qstar_open_rays.md) `C^{q,3}_{14}` は稠密G/H軌道を持ち、全群はGa／Ga⋊Gmである。両者の通常定数交叉は全W0。第三14成分はp_a/p_oを通るがb*を含まないので、退化の特殊点で通過成分が増える具体例となる。

零pencilから得た十八次元成分の六パラメータ族とその[アフィン閉包の全同型・全安定化群](../fivefold_s_zero_full.md)を決定した。G は自己同型、H は非零倍率も許す。同閉包の H 飽和は定数点を含まず、成分全体の境界には未分類の軌道がある。[指定開の全同型・安定化群と有理商](../fivefold_s_zero_moduli.md)も得ている。一般安定化群はG,HともにGa、商体はそれぞれ超越次数4,3の純超越体である。[表示族全域の葉と有理中心](../fivefold_s_zero_geometry.md)も求めた。t−cu≠0なら階数4の点は p12≠0 と一致し、各四次元葉は A⁴ に同型である。

q* を通る18次元成分のうち [q* での評価ファイバーが最大のもの](../fivefold_qstar_dim18_fiber.md) は C^Ω₁₈ 一つである。q* を含む Ω8 の開集合 U 上で U × A¹⁰ と同型であり、q* で正則である。[評価ファイバーが9次元のもの](../fivefold_qstar_z_nine.md) も一意で Cᶻ₁₈ である。q*+E113 と q*+E115 の全局所次元は18、重複度は3と1である。8次元の場合を仮定すると、[十座標の消滅](../fivefold_qstar_slope_two.md) の後、正負の指標への射影を七つずつのグラフで調べられる。五次元以上の部分を九変数に絞り、三標本での重複度一を使って矛盾を得る。

従って全 W₀ を含む十八次元成分は Cᶻ₁₈ のみである。[一般定数点での射影四切断](../fivefold_general_constant_section.md) の全スキームは [この成分の錐から来る33単純点](../fivefold_z_general_fiber.md) に一致する。ある非空開上で一様に、十分大きい全ての重みで四切断後の斉次環の次元は33である。一般の定数点で全環の重複度も33である。Q000 では Cᶻ₁₈ 自身の重複度33と全環の重複度を区別する。

**q* の全局所次元は18である。** [正模型](../fivefold_qstar_section.md)は次元7、全評価ファイバーは次元10。[五超平面切断](../fivefold_qstar_five_section.md)では、安定化トーラスと二点での全局所環の切断を使って四方向を除いた。法31で残る二曲線と純重み二の四点を調べ、19次元成分を排除した。九平滑因子を除いた相対環の次元は9。[六切断](../fivefold_qstar_six_section.md)の有限加群 M′ の階数は零である。Q000 での独立な範囲は18〜24である。

[p_a,p_oの全七枝](../fivefold_pa_rays.md)を決定した。通過大域成分も被約形式枝も正確に七つ。Torusだけが三次元二次錐と十二平滑因子の積、残る六枝は正則。全環の重複度は14で、全21組の通常交叉のうち五組が非被約である。全非被約環の準素分解は残る。

Ga型の厚化は[二つの完全有理不変量](../fivefold_ga_artin_invariants.md)で、判別式とtraceが非零の開上の抽象代数同型を判定できる。さらに二不変量の写像次数132・199の互いに素性から `C(I,J)=C(a)` を証明した。a=2を含む明示的な非空開では `A_a≅A_b ⇔ a=b` となり、一般パラメータを復元できる。全Poisson完成環や大域構造の同型分類へは拡張しない。

## 六S型の指定非零交叉層

下表の各非零パラメータ層は一つの14次元H軌道であり、全126方向の完成環と全通過成分を決定した。`C[[14,…]]` は十四の平滑変数を含む。一般点や有限jetだけの結果ではない。

| 全通過成分 | 代表族と範囲 | 全完成環 | 全環の性質・正本 |
| --- | --- | --- | --- |
| 旧C^{bρ}/S2 | Q0(u,−6u), u≠0 | C[[14,x,y]]/(xy) | 被約node、Gorenstein、HS2。[二node](../fivefold_s_pair_local.md) |
| S1/S2 | Q1(u,0), u≠0 | C[[14,x,y]]/(xy) | 同上。全H群S。旧型側はS⋊μ2 |
| S3/S4 | Q3(u,3u), u≠0 | C[[14,r,z]]/(rz²) | 二重S4、Gorenstein、HS3。[交叉](../fivefold_s_intersections.md) |
| S4/S5 | Q5(u,3u/2), u≠0 | C[[14,r,z]]/(rz²) | 同上。primary交叉は横断長さ2 |
| S2/S4 | Q4(−1,u), u≠0 | C[[14,r,z,j]]/(jr,jz,z²) | CM型2、非Gorenstein、HS3。[全環](../fivefold_s24_local.md) |

全ての被約二枝は正則15次元、通常交叉は正則14次元である。S2/S4ではprimary交叉も被約14次元であり、S3/S4・S4/S5と異なる。S4の `Q4(1,u),u≠0` は全二重環 `C[[15,z]]/(z²)` を持ち、唯一の通過成分はS4。Weylとshearの全Euler恒等式により、旧一般表示で除外した非零uの特別t値0,±1,−2,−1/2を全て扱う。零パラメータ、他の全特殊軌道、Sを持たない成分の尽性は未決である。

## 個別の局所問題における次の作業

一般点でのトーラスの直線への作用が自明な場合とトーラスのない場合も調べる。

その後は [q*の全模型](../fivefold_qstar_local.md) と [定数交叉](../fivefold_e_zero_constants.md) を読み、既知全環の比較には [E/F大域成分と幾何](../fivefold_ef_geometry.md) と [L/V交叉・頂点・七座標閉制限](../fivefold_lv_boundary.md) の該当項目を読む。
成分全体・評価fiberの入力は [L/V成分](../fivefold_lv_positive_local.md)、全式は [全正fiber](../fivefold_positive_model.md) にある。

L/V交叉の一般点では、**全Poisson環はC[[14,a,b]]/(ab)、全P+も通常二重交叉**である。
一般点は一つの14次元境界軌道に入り、全G/H安定化はGa×μ2と(Ga⋊Gm)×μ2。
共通頂点の非零点では、P+の局所次元4・接15・重複度6、最高次元三枝L/V/D_Kを確定した。
七座標への全閉制限の被約台はL/V/E/Fの四成分で、E≅A3、Fは三次元二次錐。
E/Fも全25方向の正則標本によりP+の成分と同定できる。閉制限の平方零nilradicalは`C(−2)⊕C[n](−2)`である。
E/Fはそれぞれ新しい十五次元大域成分に全体として含まれ、一般安定化単位成分Ga²の等方性が異なる。全族の稠密開の一次化、二平面族の全有理中心・葉・接層別・全同型条件・全群とG/H商体を決定した。Fの全Jordan直線は全完成環C[[14,x,y]]/(xy,y²)を持つ。L/V交叉被覆(A,B,k)上のP+のnode開は、(A,B)≠(0,0)、4AB−k≠0、(k,A²−B²)≠(0,0)と正確に記述できる。

Fの負共鳴Π_F(u,−2),u≠0では全環C[[14,x,y]]/(xy)を得て、二枝をFと新E′成分へ同定した。L/Vのh=0一般部分ではC[[a,b,r,w,s,τ]]/(ab,rw,a²r,ar²)を得て、三枝L/V/L′と二次元支持の平方零nilradicalを確定した。第三正fiber成分D_L′≅A4は七座標グラフ外にあり、その稠密H軌道を持つ新大域成分を認証した。

1. **q* で十七次元以下の枝を尽くす。** [全33法137式](../fivefold_qstar_local.md) の零重み四方向と重み4/5を保持する。q*を通る既知206成分と形式枝下界257を反映し、低次元の最小素・埋込素・nilを決める。一般三切断で次数33の曲線を除いた残余全長と、特殊評価ファイバーが七・八次元となる十七次元成分の尽性を調べる。b*の全六枝、全15交叉、全接錐、最小27式、十項の準素分解、冪零指数7を入力として使う。負軸の全接錐11とnil四乗零、Ga一般Artin族の非自明性も入力になる。S4零pencilの12共鳴点を商上7値へ整理し、固定部外の法方向を保持して全局所環を求める。
2. **q* を通らない成分を別の定数層から調べる。** [捕捉条件](../fivefold_constant_boundary.md) を満たす定数点を含む成分なら q* を通る。残る候補では通常の定数交叉がこの捕捉集合に会わない。判別式が消える定数層と、一般点の G 安定化群のトーラス階数が高々1という条件を使う。

具体的入力は [E/F全完成環](../fivefold_ef_full_local.md)、[F正零点](../fivefold_f_positive_zero.md)、[F負零点](../fivefold_f_zero_resonance.md)、[T*二枝交叉](../fivefold_skew_pair_local.md)・[三重交叉](../fivefold_skew_triple_local.md)・[全同型と群](../fivefold_skew_moduli.md)。解決済みの全環を使い、残る層と全正fiberの被覆へ進む。

D_L≅A4、D_V≅(A3/±1)×A1、その被約Gorenstein和集合・Vの二重切断、各稠密軌道内の全評価fiberの整性は保持する。
これらの既存結果と新しい全局所環・閉制限の結論を、それぞれの適用範囲で使う。

## Q000 の現在の模型と限界

| 対象 | 確定事項 | 正本・限界 |
| --- | --- | --- |
| b* | 正確六つの正則被約形式枝、通過大域成分も正確六つ。dim15・接22・HS13・深さ13、四接平面支持、全15通常交叉。最小27式、準素分解十項、冪零指数7 | [全尽性](../fivefold_s45_boundary.md)・[全接錐と準素分解](../fivefold_bstar_cone.md)。p_a/p_oの七枝は別証明 |
| 負軸Q_−(0,c), c≠0 | 全接錐を七斉次式で決定、dim15・接18・HS11・CM・埋込素なし、被約node、Ga/S3正確二成分、nil四乗零 | [負軸全接錐](../fivefold_s45_boundary.md)。[全準素分解と横断交叉](../fivefold_negative_primary.md) |
| P1 | 全完成環C[[14,u,v]]/(uv,v²)、唯一の正則十五次元被約枝C^{S,3}_{15}、十四次元H軌道上の平方零nil | [実有理曲線・全環・第三S成分](../fivefold_p1_complete_local.md)。有限jetの安定性ではなく全Jacobiを満たす実曲線による |
| E型θ=0 | u≠0/0の全被約3/4枝、dim16・接18・depth15・HS1/2。新16二成分の定数交叉Ξ6⊂Ω8、両方Q000非包含・q*包含 | [全環](../fivefold_e_zero_local.md)・[成分認証](../fivefold_e_zero_components.md)・[定数交叉](../fivefold_e_zero_constants.md)。被約成分との交叉自体は整、全Poissonのprimary厚みは別問題 |
| E型θ=±1 | u≠0は全C[[14,x,y]]/(xy)でE/E′二枝、u=0は全C[[13,x0..3]]/(x0x2,x0x3,x1x3)でE/E′/V三枝。被約・CM・HS2/3、各成分は単枝正則15 | [全環と帰属](../fivefold_e_resonance.md)。全uと両符号を扱う。θ=0・全大域尽性は別問題 |
| L/V交叉の全局所環・接層別 | 全Poisson一般node C[[14,a,b]]/(ab)。P+の全S接層別と正確node開 C[[3,a,b]]/(ab)。稠密14次元境界軌道と全安定化群 | [交叉・境界](../fivefold_lv_boundary.md)。全Poisson nodeをP+のnode開全体へ延長しない |
| L/Vのh=0一般部分 | 標本(1,2,8)を含む開で全P+環 C[[a,b,r,w,s,τ]]/(ab,rw,a²r,ar²)。三つの正則4次元枝と二次元支持の平方零nilradical(ar) | [交叉・境界](../fivefold_lv_boundary.md)。全h=0や全126方向へ延長しない。第三枝は新大域L′へ帰属 |
| F零定数負共鳴 | 全C[[13,x0..3]]/(x0x2,x0x3,x1x3)。被約CM・正確三正則15枝・HS3、交叉14/14/13 | [全環](../fivefold_f_zero_resonance.md)。大域三成分はF/E′/V。正側は下記の五枝環 |
| 新T*型8成分 | 7個は一般全正則15次元、1個は全C[[15,y]]/(y²)。全固定11方向21式・根基8A3＋8A4、全normalizerによる大域分離。全8が全A10を含む | [T*型](../fivefold_skew_torus.md)。全八表示族の同型・群・一般商体は[決定済み](../fivefold_skew_moduli.md)。一般中心・葉と第6・7全パラメータは[幾何ノート](../fivefold_skew_geometry.md)。他の除外層と射影境界は未決 |
| T*型第1/6/7三重交点 | 共通平面uw≠0で全C[[14,r,y,z]]/(ry,y²−z²)。正確三枝、重複度2/1/1、HS4、CI・CM・埋込素なし。共通14次元交叉 | [三重交点](../fivefold_skew_triple_local.md)。uw=0は未決。F正共鳴との形式同型から大域同型を推定しない |
| F零定数正共鳴 | 全C[[13,a,b,c,d,e]]/(ac−bd,ad,ae,bd−bce,d²+de)。正確五正則被約枝F/T*6/L′/L/F+、一般重複度1/1/1/1/2。dim15・接18・HS6、CM・Gorenstein・非CI、埋込素なし。nil=(bd) | [五枝全環](../fivefold_f_positive_zero.md)。F+枝上のnilは自由rank1。非零uの三枝環への代入から得たものではない |
| F正共鳴u≠0 | 全C[[14,U,V,W]]/(UV,W(U+V))、三正則被約枝F/T*第6/F+、一般重複度1/1/2、HS4、埋込素なし | [正共鳴](../fivefold_f_positive_resonance.md)。u=0には適用しない |
| 新F+一般点とアフィン幾何 | 全C[[15,y]]/(y²)、一般Ga²・G/H13/14・全A10包含。全t≠0,1で共通A5模型・全中心C・二Darboux対・全アフィン葉・退化スキーム | [局所環](../fivefold_f_plus_local.md)・[幾何](../fivefold_f_plus_geometry.md)。全大域同型・全有限群・射影境界の葉は未決 |
| T*型四二枝交点 | uw≠0でD1/D3・D1/D4はC[[14,r,y]]/(ry²)、D1/D2・D1/D5はC[[14,r,y,z]]/(rz,yz,z²,ry²)。正確二枝、一般重複度2/1、HS3。後者は共通14次元軌道に埋込素・depth14 | [二枝交叉](../fivefold_skew_pair_local.md)。各表示族の非零χ・非零零指標交叉を全被覆。uw=0・表示族外は未決 |
| F Jordanと負共鳴 | Jordanは全uでC[[14,x,y]]/(xy,y²)。負共鳴v=−2,u≠0はC[[14,x,y]]/(xy)、F/E′二枝 | [E/Fの幾何](../fivefold_ef_geometry.md)・[負零点](../fivefold_f_zero_resonance.md)。零定数の両共鳴もそれぞれの全環を決定済み |
| 元E/F交点 | 13平滑因子＋六変数10生成の全環。三正則被約枝Z1/E/F、dim16・接19・HS1・depth14。共通14次元交叉に唯一の埋込素、平方零nilは共通基底上自由rank3 | [全環と準素分解](../fivefold_ef_full_local.md)。各成分の単枝性も確定。[実枝と帰属](../fivefold_ef_lower_branches.md) を入力とする |
| E/F二成分の大域帰属 | 全P+三次元成分を新しい十五次元大域二成分に包含。一般G/H単位安定化Ga²、等方性で分離、一般被約・rank4 | [E/Fの幾何](../fivefold_ef_geometry.md)。全二平面の同型・全群・商体は決定済み。表示族外の特殊軌道は未決。定数交叉は[決定済み](../fivefold_ef_constants.md) |
| 共通頂点の非零点 | P+の次元4・接15・HS重複度6、最高次元三枝L/V/D_K。第三はC^K_17由来の正則枝 | 低次元枝・埋込素・全primaryは未決。全Poissonでは既知q_(1/2)に同型 |
| 七座標の全閉制限 | 1二次＋15三次の全ideal、L/V/E/F四被約成分、平方零nilradical `C(−2)⊕C[n](−2)` | E/Fは全P+の三次元成分。全P+の尽性・厚みと閉制限を区別 |
| L/Vの被約成分・交叉 | A4とVeronese錐×A1、交叉は二次錐×A1。被約和集合は五二次式・Gorenstein4次元・重複度5 | [全表示と境界](../fivefold_lv_positive_local.md)。全P+のideal・厚みとは区別 |
| 各稠密H軌道内の評価fiber | 全スキームが整な7次元、正sliceは整な4次元で閉包はD_LまたはD_V | 元chart外も含む。軌道閉包境界だけの追加fiber成分は未決 |
| L/V標本の全正fiber | 正則4次元、x19=1切断は正則3次元。局所idealは重み三以下の選択21式で生成 | [局所枝と成分](../fivefold_lv_positive_local.md)。全x19開や全相対環の尽性は未決 |
| 全相対法模型 | 軌道を除いた全28法、零重み三方向は H 同型でも消せない | [全局所模型](../fivefold_full_local.md)、[定数軌道と接層](../fivefold_constant_strata.md) |
| 零基底の全正 fiber | 全25法、重み2/3/4/5の3/49/64/11式、計127式で全 Jacobi ideal を生成 | [全正 fiber](../fivefold_positive_model.md)。有限 jet ではないが零基底固定である |
| K 外の線形消去 | 十九チャート、Q[x] 上で `BℓM=ℓ²I`。x のみ・次数≤9の式へ移す | [線形被覆](../fivefold_linear_cover.md) |
| 重み三の大域適合 | 全 syzygy は303一次係数＋103選択二次係数で生成。共通式は3二次・1三次・303四次・103五次 | [大域 syzygy](../fivefold_global_syzygies.md)。103の最小性、K 上の scheme 同値、全正 fiber との同一視は主張しない |
| 全局所次元 | `18≤dim_Q000 Pois(Y5)≤24` | [全適合閉集合の上界](../fivefold_compatibility_bound.md)。適合閉集合は dim≤11 |
| 低次障害 | 三二次は正規整 CI19・次数8、純三次を加えると正規整 CI18・次数24。全通常二次57式、追加重み三49式、e12 の接錐からの排除 | [第一障害](../fivefold_first_obstructions.md)、[二次](../fivefold_quadratic_obstructions.md)、[三次](../fivefold_cubic_obstructions.md)、[CI18](../fivefold_rank_three.md) |

二次模型の nilmodule は R/I_K への全射を持ち、核は原点支持で Hilbert 関数 `2+15t`、長さ17である。これは全 Poisson 環の一般重複度ではない。有限体の非零小行列式は標数零の階数下界へ使い、消失から上界を推論しない。

### 定数交叉と別点の局所上界

認証した226成分の通常の定数交叉を集計する。各点の通過数は認証済みの成分内で正確である。全W0を含む成分は [13次元のG飽和閉包](../fivefold_constant_core.md) も含む。

| 通常の定数交叉 | 成分 | 個数 | Q000 | q* |
| --- | --- | ---: | --- | --- |
| W0 | [短根の成分](../fivefold_ab_component.md)・[零pencilの十八次元成分](../fivefold_s_zero_component.md)・[第86・87平面の七成分](../fivefold_plane_lower.md)・[第86・87平面の二成分](../fivefold_plane_upper.md)・[第90平面の十成分](../fivefold_plane_open.md)・[第89平面の一成分](../fivefold_plane_anchor.md)・[高々一次の一成分](../fivefold_plane_affine.md)・[三単根の二成分](../fivefold_plane_fermat.md)・[三単根の例外値](../fivefold_plane_fermat_fibers.md)・[点固定の二成分](../fivefold_fixed_planes.md)・[第17固定平面](../fivefold_fixed_113.md)・[第18固定平面の三成分](../fivefold_fixed_100.md)・[第19固定平面の二成分](../fivefold_fixed_111.md)・[非正の層の一成分](../fivefold_fixed_111_zero.md)・[割線型](../fivefold_fixed_001_secant.md) ほか | 152 | 含む | 含む |
| 七次元（核が水平な平方を含む） | [第90平面の f0_4.1](../fivefold_plane_values.md) | 1 | 含まない | 含まない |
| 八次超曲面 | [第90平面の s0_3_6.0](../fivefold_plane_values.md) | 1 | 含まない | 含む |
| 十六次超曲面 | [第90平面の s0_3_6.2](../fivefold_plane_values.md) | 1 | 含まない | 含む |
| Ξ8 | [L/V/L′](../fivefold_qstar_local.md)、[R,6](../fivefold_fixed_short_root.md) | 4 | 含む | 含む |
| 十次超曲面 V(Φ) | [F](../fivefold_ef_constants.md) | 1 | 含む | 含む |
| 六次超曲面 V(Ψ) | [旧S型](../fivefold_brho_constants.md)、[B 型第四と D(17,5)](../fivefold_mixed_sextic.md)、[J2 と J4](../fivefold_jump_sextics.md)、[四次式の三根型](../fivefold_binary_evaluation.md)、[軸上の成分](../fivefold_plane_axis.md)、[第18固定平面の二成分](../fivefold_fixed_100.md) | 9 | 含む | 含む |
| 十次超曲面 V(χ) | [B 型第五](../fivefold_b_constants.md) | 1 | 含まない | 含む |
| 五次超曲面 V(Θ) | [Z₉](../fivefold_quintic.md)、[Z₃](../fivefold_z3.md)、[J10](../fivefold_jump_quintic.md)、[A(32,1)](../fivefold_plane_constants.md)、[A(17,3)](../fivefold_plane_images.md)、[第78平面の十四次元二成分](../fivefold_plane_last_shear.md)、[第81平面の T₄](../fivefold_plane_eightyone.md)、[第90平面の f1_10.0](../fivefold_plane_values.md)、[R,3](../fivefold_fixed_planes.md) | 10 | 含まない | 含む |
| 捕捉閉集合 A_* | [せん断型 (7,7)](../fivefold_shear_eight.md)、[A(6,1)](../fivefold_plane_images.md)、[第90平面の f2_10.1](../fivefold_plane_closed.md) | 3 | 含まない | 含む |
| 五次超曲面 V(r) | [A(49,7)](../fivefold_plane_shear.md)、[A(81,12,3)](../fivefold_plane_diagonal.md)、[第81平面の D₅](../fivefold_plane_eightyone.md)、[第84平面の開軌道](../fivefold_plane_eightyfour.md)、[R,2](../fivefold_fixed_planes.md)、[R,5](../fivefold_fixed_short_root.md) | 6 | 含む | 含む |
| 十次超曲面 V(3Φ+9S²−NS) | [R,4](../fivefold_fixed_planes.md) | 1 | 含まない | 含む |
| 十五次超曲面 V(Υ) | [第81平面の D₄](../fivefold_plane_eightyone.md) | 1 | 含まない | 含む |
| 十五次超曲面 V(Λ₈₁) | [第81平面の D₁](../fivefold_plane_eightyone.md) | 1 | 含まない | 含まない |
| 三次超曲面 V(𝒦) | [第77平面の横断変形](../fivefold_plane_cubic.md)、[第18固定平面の一成分](../fivefold_fixed_100.md) | 2 | 含まない | 含まない |
| Λ8 | [第83平面からの変形](../fivefold_plane_seventeen.md) | 1 | 含まない | 含まない |
| N₈ | [第53平面の十六次元二成分](../fivefold_plane_fiftythree.md) | 2 | 含まない | 含まない |
| L₇ = N₇ = V(A,B,C) | [A(32,19) と A(32,20)](../fivefold_plane_constants.md)、[第53平面の四成分](../fivefold_plane_fiftythree.md) | 6 | 含まない | 含まない |
| Θ8 | [新17次元成分](../fivefold_qstar_fifth.md) | 1 | 含まない | 含む |
| Ω7 | [加法群を持つ16次元三成分](../fivefold_qstar_unipotent.md) | 3 | 含まない | 含む |
| Ξ6 | [E型第一16次元成分](../fivefold_e_zero_constants.md) | 1 | 含まない | 含む |
| Ω8 | [E型第二16次元成分](../fivefold_e_zero_constants.md)・[17次元成分](../fivefold_qstar_local.md)・[第二の18次元成分](../fivefold_qstar_omega18.md)・[十五次元二成分](../fivefold_omega8_open.md)・[十四次元六成分](../fivefold_omega8_vertical.md) | 11 | 含まない | 含む |
| 二次超曲面 V(Δ) | [ker(a³b) の十四次元成分](../fivefold_a3b_component.md) | 1 | 含まない | 含まない |
| 垂直方向と交わる直線の五次元錐 | [根基からの射影](../fivefold_radical_projection.md) | 1 | 含まない | 含まない |
| 三次スクロールに交わる直線の六次元錐 | [一点からの射影による十九次元成分](../fivefold_projection.md) | 1 | 含まない | 含まない |
| 階数二以下のPfaffian錐 | [Gaussian成分](../fivefold_constant_core.md)、[B(t)](../fivefold_nonvertical_e5.md)、[D(8,0) と D(9,1)](../fivefold_mixed_geometry.md) | 4 | 含まない | 含まない |

L/V の被約定数交叉は、二元二次式 U と三次式 T の可除性を閉包した同じ Ξ8 である（[定数交叉](../fivefold_constant_intersection.md)）。全定数 A10 は含まない。Ξ8 は既約8次元・次数6・Cohen–Macaulay・非正規で、被約特異集合は A7、全正規化は3×3階数一行列錐×A3、導手は U の三係数 ideal である（[行列式構造と全正規化](../fivefold_constant_determinantal.md)）。7変数の中核では正規化環を元の環で割った加群が、T の四係数環上の次数1・階数2の自由加群となる。Ξ8 全体ではさらに自由三変数を付加する。

U=0 で T が三単根を持つ点の完成環は、七つの平滑変数と三座標軸の積である。U=T=0 の正規化 fiber は平方零の長さ3である。いずれも **被約定数交叉**の結果で、全 Poisson 環の枝数・重複度へ流用しない。全28法相対模型の L/V 由来部分は α=β=0 に支持される。

別の実 Poisson 点 `p=Q000+E32+E67` では全接29、G/H 軌道11/12、安定化単位成分 Ga4、全 H 法17で、14二次と真正な追加35三次初期式から全局所次元≤20を得た（[x4 軸上の点](../fivefold_x4_point.md)）。七閉集合は二次障害の被覆であり全形式枝ではない。この上界は **p における上界**で、Q000 の上界24を変更しない。

## 認証済み226成分と一般幾何への入口

B 曲線とその射影トーラス飽和では [全同型・安定化群](../fivefold_b_orbits.md) と [双有理型・全葉](../fivefold_b_geometry.md) を決定した。[−32/3](../fivefold_b_special.md) は全接次元23、[局所次元16](../fivefold_b_special_plane.md) であり、[通過十五成分と形式枝数の上下界](../fivefold_b_special_branches.md) を得た。直線安定化群では [根部分群を含む中央化群](../fivefold_projective_roots.md) にも注意する。[第一の五次族の全葉](../fivefold_quintic_geometry.md) は第二の五次族との双有理比較にも使える。

下表の個数は相異なる全成分として認証した群ごとの数である。全成分数の上界ではない。指定開や一般点の結果を、全特殊軌道・射影境界へ延長しない。

| 成分群 | 個数・次元 | 現行結果の入口 |
| --- | --- | --- |
| 根基からの射影 | 1×19 | [一般階数二の有理成分](../fivefold_radical_projection.md)。一般長5、G,H 軌道次元14,15。一般の全安定化群はともに加法群。 |
| 一点からの射影 | 1×19 | [一般階数二の有理成分](../fivefold_projection.md)。一般点は全スキームの正則点で、G,H 軌道次元は14,15。一般の全安定化群はともに加法群。 |
| 第20固定平面の割線型 | 1×16 | [全割線型と一般同型](../fivefold_fixed_001_secant.md)。全 W₀ を含み、一般の G,H 軌道次元は12,13。[指標自明な第20固定平面の尽性](../fivefold_projection.md) を証明した。 |
| 第19固定平面 | 3×15 | [正の層の二成分](../fivefold_fixed_111.md) と [非正の層の一成分](../fivefold_fixed_111_zero.md)。いずれも全 W₀ を含む。正の層の開 H 軌道では倍率の符号を同一視する |
| 第18固定平面 | 6×15 | [根基ウェイト正の層](../fivefold_fixed_100.md) と [非正の層の除外](../fivefold_fixed_100_lower.md)。五成分が q* と Q000 を通る。 [第16固定平面](../fivefold_fixed_101.md) は全て除外 |
| 第15・17固定平面 | 2×15、1×14 | [第15の二成分](../fivefold_fixed_short_root.md)・[第17の一成分](../fivefold_fixed_113.md)。全て q* と Q000 を通る |
| 点固定の十五平面 | 5×15 | [正則な五開軌道](../fivefold_fixed_planes.md)。三成分は q* で各二枝 |
| 第89平面の例外値 | 1×14 | [三次アンカーの全例外](../fivefold_plane_fermat_fibers.md)。全 W₀ を含む |
| 第89平面の高々一次と三単根 | 2×16, 1×15 | [高々一次](../fivefold_plane_affine.md)・[三単根](../fivefold_plane_fermat.md)。全 W₀ を含む |
| 第89平面の三次のアンカー | 1×14 | [正則開軌道](../fivefold_plane_anchor.md)。全 W₀ を含む |
| 第90平面の指標 p₂ | 1×14 | [指標 p₂・p₃](../fivefold_plane_closed.md)。一般長16、通常定数交叉は A_*、q* で二枝 |
| 第90平面の追加分 | 14×14 | [指標 p₀・p₁](../fivefold_plane_open.md)。十個は全 W₀。一般長は 1 が六個、2 が五個、3 が二個、4 が一個 |
| 第86・87平面の正の層 | 2×14 | [両平面の尽性](../fivefold_plane_upper.md)。全 W₀、一般長は順に 1、3 |
| 第86・87平面の追加分 | 7×14 | [正の層が零の場合](../fivefold_plane_lower.md)。全 W₀、一般長は 1 が四個、2 が二個、3 が一個 |
| 第84平面の開軌道 | 1×14 | [第84・88平面の判定](../fivefold_plane_eightyfour.md)。一般長13、定数交叉 V(r)、q* と Q000 に各二枝 |
| 第81平面の追加分 | 1×15、6×14 | [四単根型と三重根型](../fivefold_plane_eightyone.md)。三根型の三成分と P9 を除いた七成分。q* を通る六成分に計11枝以上 |
| 第78平面の追加分 | 1×15、2×14 | [第75・78平面の全八軌道](../fivefold_plane_last_shear.md)。十五次元は全 W₀、十四次元の二つは V(Θ) 上で q* に各二枝 |
| 第66平面の追加分 | 4×14 | [第66・74平面の七軌道の比較](../fivefold_plane_pivot_orbits.md)。全 W₀、q* に順に4,2,2,1枝、Q000 に6,3,3,1枝 |
| 第77平面の横断変形 | 1×16 | [三次超曲面と双有理同型](../fivefold_plane_cubic.md) |
| 第53平面の六候補 | 3×17、3×16 | [三つの変形と三つの極大グラフ](../fivefold_plane_fiftythree.md) |
| 非極大な平面内の族の変形 | 1×17、1×16、2×15 | [第83平面](../fivefold_plane_seventeen.md)、[第32平面](../fivefold_plane_sixteen.md)、[第25平面](../fivefold_plane_crossings.md) |
| 四次式の特殊値 | 1×15、8×14 | [有限パラメータでの全成分](../fivefold_quartic_jumps.md) |
| 根部分群のある平面からの追加分 | 3×15、4×14 | [せん断](../fivefold_plane_shear.md)、[軸](../fivefold_plane_axis.md)、[対角](../fivefold_plane_diagonal.md) |
| P9 | 1×15 | [第九行の平面](../fivefold_jump_plane.md)。全 W₀、q* と Q000 で各二枝 |
| 二元形式型 | 1×14 | [三根型の開集合](../fivefold_binary_quartic.md)。六次超曲面を支配 |
| 正則平面の十四次元の追加分 | 14×14 | [九件の重複を除いた十三個](../fivefold_plane_comparison.md) と [一般長47の一個](../fivefold_plane_negative.md) |
| 正則平面の十五次元の追加分 | 9×15 | [開 G 軌道五個と曲線四個](../fivefold_plane_regular.md)。全 W₀ 六個、五次超曲面一個、L₇ 二個 |
| J1〜9 | 9×14 | [十四点の全環](../fivefold_jump_smooth.md)。七つは全 W₀、二つは六次超曲面 |
| J10〜12 | 3×14 | [五つの二枝点と埋込素](../fivefold_jump_double.md)。一つは五次超曲面、二つは全 W₀ |
| J13〜15 | 3×14 | [三つの二重開軌道](../fivefold_jump_ribbons.md)。全 W₀ |
| せん断型 | 1×15、3×14 | [一般長2,2,1,23](../fivefold_shear_exclusions.md)。初めの三つは全 W₀、最後は A_* |
| 混合ウェイトの一般正則成分 | 4×14 | [第八行と第十七行](../fivefold_mixed_smooth.md)。一つは一般階数二、三つは全 W₀ |
| 混合ウェイトの二重成分 | 2×14 | [第九行と第十七行](../fivefold_mixed_double.md)。前者は一般階数二、後者は六次超曲面を支配 |
| 混合ウェイトの三重成分 | 1×15 | [第十九行](../fivefold_mixed_triple.md)。全 W₀、判別式が非零の各定数点で二枝 |
| B 型第七〜第十 | 4×14 | [開 H 軌道と二点の全完成環](../fivefold_b_sixteen.md)。全 W₀、一般 G 軌道次元13 |
| B 型六成分 | 6×14 | [開 G 軌道と曲線上の全局所環](../fivefold_b_local.md)。第一〜第三・第六は全 W₀、[第四と第五](../fivefold_b_constants.md) は q* で各二枝 |
| L 型二成分 | 2×14 | [十一方向の固有空間の飽和](../fivefold_b_weight.md)。一般 G 軌道次元14と13、全 W₀ |
| 五次超曲面を評価像とする二成分 | 2×15 | [第一](../fivefold_quintic.md) と [第二](../fivefold_z3.md)。両者は一般長2、q* で各二枝。一般 G 軌道次元13と14 |
| P₁ を含む二成分 | 2×15 | [一般に正則な二成分の通常二重点](../fivefold_nonvertical_p1.md)。全 W₀ を含む |
| P₆ を含む成分 | 1×15 | [全群と評価ファイバー](../fivefold_nonvertical_p6.md)。全 W₀、全定数点で一枝 |
| E₅ を含む成分と B(t) | 1×15、1×14 | [境界での全完成環](../fivefold_nonvertical_e5.md)。一般階数は4と2、一般長は1と2 |
| Ω₈ 上の C(Z₂)、C(Z₄) | 2×14 | [一般長3の開 H 軌道](../fivefold_omega8_small_orbits.md)。有理、q* で各二枝 |
| Ω₈ 上の C(Z₆)、C(P₂)、C(E₂)、C(E₄) | 4×14 | [正則な開 H 軌道](../fivefold_omega8_samples.md)。有理、q* で C(Z₆) は二枝、他は各一枝 |
| Ω₈ 上の C(M₁), C(M₀) | 2×15 | [開 H 軌道と分離](../fivefold_omega8_open.md)。一般正則、G 軌道次元14。[幾何一般評価ファイバーと q* での形式枝](../fivefold_omega8_exhaustion.md) |
| 定数交叉V(Δ)のC^{a³b}_{14} | 1×14 | [全一般環・開軌道の全群と同型・通常の定数交叉](../fivefold_a3b_component.md)。一般階数四、一般G/H軌道13/14、一般重複度5、q*とQ000を含まない |
| 定数交叉Ω8のC^{Ω}_{18} | 1×18 | [全成分認証と通常定数交叉](../fivefold_qstar_omega18.md)。一般正則、一般階数四、一般G/H軌道14/15、q*で正則・Q000非包含 |
| 二次元トーラス固定部からの三成分 | 3×15 | [三成分の構成と分離](../fivefold_rank_two_tori.md)。全て一般正則、一般 G/H 軌道13/14、全 W0 包含 |
| 短根の円錐からのC^{ab}_{15} | 1×15 | [全成分認証・一般同型と全群・通常交叉](../fivefold_ab_component.md)。一般正則、全W0包含。C^ρ_15 と交わる十四次元部分の一般点では被約二枝の交叉は正則で、準素成分の交叉は三重構造を持つ |
| 零pencilからのC^z_18 | 1×18 | [六パラメータ族・一般全正則・全W0](../fivefold_s_zero_component.md)。一般G/H14/15、全有理中心・二Darboux対・明示開の全葉は[有理幾何](../fivefold_s_zero_geometry.md)で決定。[指定開の全同型・全群](../fivefold_s_zero_moduli.md)と表示族全域の葉も決定。q3を含む零pencilの非空開で局所次元18と最高次元枝を認識 |
| 開標本の第三14成分C^{q,3}_14 | 1×14 | [三次曲線・一般全正則・全W0・全群](../fivefold_qstar_open_rays.md)。稠密G/H軌道14、G=Ga、H=Ga⋊Gm。p_a/p_oを通りb*を含まない |
| 負境界面からのC^{q,−}_{15} | 1×15 | [成分認証・全実族・q*通過](../fivefold_qstar_boundary_negative_geometry.md)。一般G/H14/14、G連結安定化Ga、rank4。通常定数交叉は全W0。[全一般環](../fivefold_qstar_negative_local.md)は長さ10、接18、CM型3、nil四乗零。一般Artin族は非自明。負軸a=0の非零点は全準素分解・CM型3・重複度11を決定済み。残る特殊層・全群は未決 |
| 旧C^{bρ}型 | 1×15 | [全正則標本・一般トーラスの分離・q*捕捉](../fivefold_qstar_boundary_p1.md)。一般G/H13/14、一般正則・rank4。[六次通常交叉・全正規化・導手](../fivefold_brho_constants.md)を決定。P1はこの旧成分に非帰属。旧成分はb*に非帰属。一般同型・群は六S型の節、表示族外の全同型は未決 |
| 新S=ker(bρ)型三成分 | 3×15 | [S固定部の二族](../fivefold_s_torus_components.md)・[P1と第三族](../fivefold_p1_complete_local.md)。全normalizerによる相互・既知型からの分離、一般正則、一般G/H13/14、全W0包含。P1は第三成分だけを通り全環C[[14,u,v]]/(uv,v²)。全S固定被約尽性と一般同型は解決済み。指定五交叉層は上表、零境界と全特殊同型は未決 |
| 開標本p_oの同変曲線からの新14二成分 | 2×14 | [全一般二重環・分離・p_o/q*通過](../fivefold_qstar_open_fourteen.md)。通常定数交叉は全W0。[全群](../fivefold_qstar_fourteen_groups.md)とスカラー同型s′=s／±s、二つの13次元共通境界、非定数境界の開軌道で[正確な長さ2の全交叉とA3型被約和集合](../fivefold_qstar_open_local_structure.md)を決定。[全境界群とSp1特殊軌道の全環](../fivefold_qstar_boundary_groups.md)も得た。[b*の全準素分解](../fivefold_bstar_cone.md)を決定。交叉全体の尽性は未決 |
| 極端な点 P115 の第五のグラフ | 1×17 | [一般正則、通常定数交叉 Θ8、二形式枝](../fivefold_qstar_fifth.md) |
| 階数一の三グラフ | 3×16 | [一般長1,2,1、通常定数交叉 Ω7、各二形式枝](../fivefold_qstar_unipotent.md) |
| q*の純2第三pencilからの新17成分 | 1×17 | [全正則性・分離・通常定数交叉Ω8](../fivefold_qstar_local.md)。一般rank4、q*包含・Q000非包含。全表示族の群・同型・有理中心と対数開の葉、共通pencilの射影葉閉包は[決定済み](../fivefold_qstar_new17.md)。表示族外の境界は未決 |
| E型θ=0からの新16二成分 | 2×16 | [全成分認証と捕捉障害](../fivefold_e_zero_components.md)。一般G/H14/15と13/14、一般正則・rank4。両者ともQ000と全A10を含まない。第二の一般G安定化群の単位成分は [ker(ab) に共役](../fivefold_torus_exhaustion.md) |
| S固定部からのS4/S5 | 2×15 | [全固定分解・全成分認証](../fivefold_s_fixed_decomposition.md)。S4一般全環はC[[15,ε]]/(ε²)、S5一般正則。双方全W0。旧S型とS1〜S5を合わせた六族の一般同型・群・商は[決定済み](../fivefold_s_torus_moduli.md) |
| Gaussian と基礎二成分 Z0/Z1 | 1×21、2×16 | [全126方向・基礎三成分](../intrinsic_fivefold.md) |
| K 由来三成分 | 1×17、2×16 | [K 上の閉制限](../fivefold_radical_direction.md)、[K境界基点の全完成環](../fivefold_kernel_boundary.md)、[17成分の全同型](../fivefold_kernel_moduli.md)、[全中心](../fivefold_kernel_casimirs.md) |
| Ga 固定成分 | 1×17 | [非可積分族](../fivefold_affine_nonintegrable.md)、[一般厚み15](../fivefold_affine_thickness.md)、[全同型・t=0 の葉](../fivefold_affine_moduli.md) |
| rho と正負共鳴由来 | 5×15 | [三重構造](../fivefold_cubic_thickness.md)、[共鳴層](../fivefold_rho_strata.md)、[負の平方零成分](../fivefold_negative_point.md)、[全群](../fivefold_rho_stabilizers.md)、[中心と葉](../fivefold_rho_leaves.md) |
| 零共鳴の T 型 | 3×15 | [成分認証](../fivefold_rho_zero_torus.md)、[全同型と群](../fivefold_torus_moduli.md)、[中心・葉](../fivefold_torus_geometry.md) |
| 零共鳴の Sp 型 | 2×15 | [二成分と同型](../fivefold_zero_global.md)、[全表示族の中心・葉](../fivefold_sp_geometry.md) |
| k=1 の M/L/V | 1×16、2×15 | [全七枝・七成分](../fivefold_one_positive.md)、[M の同型](../fivefold_one_moduli.md)、[L/V の全群](../fivefold_one_stabilizers.md)、[M の葉](../fivefold_one_m_leaves.md)、[L/V の葉](../fivefold_one_leaves.md) |
| E/Fの加法安定化二成分 | 2×15 | [全族一次化・大域成分・全二平面の中心と葉](../fivefold_ef_geometry.md)。H商体はEでC((v+24)²)、FでC(v)。一般G/H全安定化はEでGa²、FでGa²×μ2 |
| F負共鳴からのE′ | 1×15 | [全normalizerによるEとの分離・Q000退化](../fivefold_ef_geometry.md)。一般Ga²、G/H軌道13/14、一般重複度1。全有限群・中心・葉は未決 |
| L/V接跳躍からのL′ | 1×15 | [稠密軌道の全幾何](../fivefold_lprime_geometry.md)。G/H14/15、全群Gm/Gm⋊μ2、スカラー商λ²、中心C(h)、開上Gm4葉、有理Darboux対なし。一般重複度1 |
| F正共鳴からのF+ | 1×15 | [一般二重環と成分](../fivefold_f_plus_local.md)。一般Ga²・G/H13/14、一般重複度2。全定数A10を一つのH軌道閉包に含む。[共通アフィン模型](../fivefold_f_plus_geometry.md)の全中心C・全アフィン葉も決定 |
| T*=ker(ab²/ρ)型 | 8×15 | [全固定部分・全一般環・大域分離](../fivefold_skew_torus.md)。一般G/H13/14、一般重複度2が1成分、1が7成分。全8が全A10を含む。第6はF正共鳴の第三枝 |

一般幾何を利用する際には、次の仮定・未解決部分を保持する。

- **E/F：** 二平面Π_i(u,v)の対角表示でθ_E=√3(v+24)/12、θ_F=4v+7。θ∈Qでは有理中心C(h)、指定開の各fiberはA2×Gm2の葉。非有理値では中心C・葉稠密。Fのθ=0は非自明Jordan型で中心C・葉稠密となり、対角公式へ代入しない。両成分は有理Darboux対を持つ。全二平面のH同型はuの零・非零と、Eで(v+24)²、Fでvにより分類できる。全群も決定済みだが、表示族外の特殊軌道と全境界の葉は未決。FのJordan値の全完成環はC[[14,x,y]]/(xy,y²)である。

- **K 由来：** 当該節の境界基点（定数q*とは別点）の全完成環は `C[[u1,…,u15,X,Y,Z,T]]/(XY,XZ,XT,YZ,ZT)`。三通過成分と各15次元二成分交叉は滑らか。17成分の `crs≠0` では H 同型は J 一致、G 同型は (J,c⁴) 一致、全群は μ3/S3。三成分の中心は C(G/F³)、表示チャート F≠0 の一般 fiber は一枚の滑らかな葉。`crs=0`、二16成分の全有限群、特殊 fiber・極上の葉とその有理性は残る（[安定化計算](../fivefold_kernel_stabilizers.md) も参照）。
- **Ga17：** 一般 Artin 横断環は Hilbert (1,4,7,3)、長さ15、基点の全完成環は `C[[17]]⊗A` で CM 型4。`p q t(q−p)≠0` で H 不変量は D=(q−p)/t、Z=(p+q)²/t²、G 不変量は D、A=t(p+q)、B=t⁴。全 G 群は Ga、全 H 群は p+q=0 のときだけ Ga⋊μ2。t≠0 で中心 C・一般葉稠密、t=0 では多項式座標 f0=e−d+(q−p)ac+s b²/2+γb の各 chart fiber が A4 葉。除外境界の局所層は残る。
- **rho 五成分：** 一般重複度は3/2/1/1/3。全 λ≠0 の同型は λ′=λ または1/(4λ)、完全不変量 k=(2λ+1)²/(8λ)、接跳躍は正確八値である。λ≠±1/2 の全 G/H 群は Gm/Gm²、稠密四軌道の有限群も決定済み。全中心 C(h) と有理な一般葉閉包を持つが、この結論を新 T/Sp 型へ一様に拡張しない。
- **T/Sp 型：** 表示族の非零パラメータでは log-canonical な Gm5 開を持つ。有理値は中心 C(h)・Gm4 葉・一般葉閉包有理、非有理値は中心 C・葉稠密となる。非可積分性を一様な非空 Zariski 開の性質とはしない。T 型には有理 Darboux 対がなく rho 積型と双有理 Poisson 非同型。Sp 共通零点は中心 C(ac/b²)、指定開の fiber は Gm2×A2 葉。表示族外と射影境界は残る。
- **M/L/V：** M の δ=h²+ei/2≠0 では正規形 αN(1/4,8z)、α²=16δ、z=(j−16ei)/(147δ)。H 同型は z′=z または zz′=1、G では α′²=α²を加える。z=±1 の有限群の跳躍と全 H 群の積法則も保持する。L/V は稠密 H 軌道、非零倍の G 同型は倍率の二乗一致。全中心は C(h)、指定開の fiber は一枚の有理葉。L は Darboux 対なし、V はあり。M の s≠0 の対数部分体は正確二次部分体で、全関数体の Darboux 不存在は意味しない。δ=0 と軌道境界は残る。

## 共鳴点の被約尽性と残る厚み

| 点・模型 | 確定した全局所結果 | 残る問題・再開先 |
| --- | --- | --- |
| k=0、q_-1/2 | 全23変数72式から正確十被約形式枝（七正則・三 pinch point）、正確六大域成分へ帰属。全 HS 重複度15・被約化13 | [全被約尽性](../fivefold_zero_exhaustion.md)。全 primary 構造・埋込素・交叉の厚みは未決 |
| k=0 の d≠0 開 | 二正則曲面と `(1+4d)f²=8d²g`。pinch の正規化 f=dt、g=(1+4d)t²/8、導手 (d,f) | [開分解](../fivefold_zero_decomposition.md)、[全模型](../fivefold_rho_zero.md)、[次元15](../fivefold_rho_zero_completion.md)、[残余](../fivefold_zero_residual.md) |
| k=1、q_1/2 | 正13法の全125式を六枝 T/B0/B1/M/L/V へ分解。零切断・12軌道因子を戻して正確七形式枝・七大域成分（17,16×3,15×3） | [被約尽性](../fivefold_one_positive.md)、[全十六法](../fivefold_rho_one.md)、[零基底の全非零点](../fivefold_one_branches.md)。相対 primary 構造は未決 |
| 負共鳴 q_-1、q_-1/4 | 全完成環 `C[[14,z,t,v,w]]/(zv,zw,tv,v²w,t²w,t³)`、正確三成分、CM 型3、HS 重複度7 | [負共鳴交叉](../fivefold_negative_crossing.md)。これは初期 ideal だけの結果ではない |

k=1 での HS 重複度1は正則性を意味せず、異なる次元の七枝が交わる。正13法の厚みを零基底依存を戻した全相対環へ流用しない。k=0 の T 型 node と Sp 型 pinch の大域同一性は、形式枝数だけでなく全正規化群の比較から決めている。

## 失わずに保持する別の入口

跳躍直線 α=β=1 は全29法として別に扱う。水平成分が非半単純・零の層、rank2、[Ga4 固定全 scheme](../fivefold_radical_fixed.md)、全接35標本の局所上界24も保持する。固定 Ga4 の唯一12次元正規被約台と平方零 nilradical は固定部分の結果であり、全成分の尽性とは異なる。これらの特殊定数層を Q000 の一般的な解析から除外しない。

証明の正本は [主原稿](../../papers/poisson-gr25.tex)、実行手順と確認範囲は [五様体の再現手順](../../docs/reproduction/fivefold.md)。元E/F交点の全環・全三枝と埋込構造、F正零点の全五枝Gorenstein環、T*型四二枝交叉に対する生成・通常照合・独立点検と、既存結果の確認範囲を区別する。全既存証明・検証器を今回一括再検証したとの主張ではない。
