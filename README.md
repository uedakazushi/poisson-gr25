# poisson-gr25

本リポジトリは大川新之介・植田一石の共同研究プロジェクトです。個々の論文の著者欄は未確定です。

**次数5 del Pezzo 四・五・六様体の正則Poisson構造の分類**

2026-12-30 / v0.114

**六様体の全被約成分の尽性を優先する。** 一般点での評価と Jacobi 式を同時に使い、六様体の混合階数二を四型（14〜23変数）、五様体の階数二を十二型（1〜20変数）に還元した。六様体で未知の混合成分は二直線と四点のいずれかを通る。残余の分解は未決。 [研究方針の第3節](00_research_plan.md) と [残余の計算手順](notes/exhaustion.md) から再開する。

**六様体の一般階数四で、一般葉に接する非零大域場がないとする。外積平方が因子上で消えることと、錐の斉次中心が重み (1,1,2) の多項式環であることは同値である。** [方向空間からの第一積分の延長](notes/rank_four_directions.md) と線形作用の解析で示した。一次中心が一つだけなら、[商はアフィン平面のコンパクト化](notes/rank_four_affine.md) で、中心は重み (1,2,2) の多項式環または重み付き完全交叉である。[滑らかな五様体への制限](notes/rank_four_quadratic_lift.md) で大域接場がなお零なら、[等方直線の二次切断](notes/fivefold_quadratic_square.md) の平方根の性質により前者に限られ、二つの二次生成元が制限の全中心を生成する。

五・六様体で同じ大域場の消滅の下、[有理商の Cox 環と重複度](notes/rank_four_quotient.md) から中心を復元する。五様体の生成次数は (1,2)、(1,3)、(2,2) に限る。(1,2) で一次中心が根基射影の底から来て括弧が底に降りない全点は [八変数の族と自己同型](notes/fivefold_singular_pole.md) で尽きる。底の外で切断が特異なら、根基を含む二平面上で四形式が非零の全点は [九変数の族とその移動](notes/fivefold_singular_mixed.md) で尽き、閉包は既知の十八次元成分となる。滑らかな四様体への階数低下は [五様体では一軌道](notes/fivefold_rank_four_pencil.md)、[六様体では中心の鉛筆による切断で二軌道](notes/rank_four_net.md) である。

[一般葉の代数性](notes/rank_four_algebraic.md) は同じ大域場の消滅を仮定して一般の Gr(k,N)（N≥5、2≤k≤N−2）にも及ぶ。五・六様体で [一次中心がそれぞれ一つ、二つ以上](notes/rank_four_center.md) あれば、大域場の有無を問わず中心は一次式と次数三以下の一式の多項式環となる。外積平方の零因子の次数は一般に高々二で、等号では [線形射影の葉層](notes/rank_four_minimal.md) となる。余次元一・二の次数零葉層のスキームを、余次元二の Lagrange Grassmannian を除く Picard 数一の既約 cominuscule 等質空間で決定した。

**五・六様体の [一般階数二の構成と重複判定](notes/rank_two_cone.md)** を得た。[葉に接する非零大域場](notes/rank_two_algebraic.md) がない全点は、錐上の [共通次数48以下の第一積分](notes/rank_two_degree.md) から復元できる。一般葉の閉包の次数は五様体で30以下、六様体で37以下。この場合、独立な Poisson 超平面が [五様体で二つ](notes/fivefold_central_pair.md)、[六様体で三つ](notes/rank_two_net.md) あれば Euler 族に入る。六様体では [滑らかな四様体を切る二つ](notes/rank_two_pencil.md) でも十分である。五様体からの階数二を保つ延長は空または被約一点である。一般の Gr(k,N) にも次元に応じた次数評価がある。この有限次数の表示でどの既約成分が現れるかは未決である。

一般階数二の既約成分のうち、一般点で葉に接する非零大域場があるものは [六様体では四つ](notes/sixfold_affine_pairs.md)、[五様体では五つ](notes/fivefold_affine_pairs.md) で尽きる。非可換二次元 Lie 代数の [第二の延長](notes/sixfold_affine_extension.md) で六様体の一般階数六の三成分を得た。五様体の [根基射影成分](notes/fivefold_radical_projection.md) の一般点では全延長は被約直線となる。

研究を再開するときは、まず [現行研究方針](00_research_plan.md) と [作業・保存指示](AGENTS.md) を読み、着手する課題だけを下表から開く。
正本はこのリポジトリの **main**。本文と証明を持つ主原稿は [papers/poisson-gr25.tex](papers/poisson-gr25.tex) である。

## 現在の到達点と再開先

**[楕円 M 型の葉と退化因子](notes/sixfold_low_leaves.md) を決定した。** Gr(k,N) では基本変換後の束の傾きで滑らかな既約層に分け、階数低下の全成分と滑らかな点を決定した。一般階数が次元に等しければ、同じ退化因子を持つ全 Poisson 構造は元の構造の非零倍である。六様体では滑らかな楕円曲線に付随する四族の全シンプレクティック葉を分類した。一般階数二の族では、[中心の閉ファイバー](notes/linear_sections.md) は全て次数五の正規 del Pezzo 曲面である。

**六様体の [対数的標準な退化因子の変動を決定した](notes/sixfold_lc_rigidity.md)。** 一般階数六では、自己同型を除いて四曲線のほかは有限個の因子となる。この範囲に一点でも会う既約成分は既知の55個と、未決の有限集合に対応する25次元成分で尽きる。後者では半安定部分全体が自己同型と倍率で一軌道である。一般の Picard 数一の偶数次元有理斉次多様体でも、自己同型を除く因子の変動の次元は各成分の解消の不正則数の和以下である。

**六様体で [対数的標準な退化因子からの復元](notes/sixfold_split_weights.md) を解決した。** 一般階数六の構造で因子を固定すると、倍率と因子を保つトーラスのベクトル場の外積の加算で全構造を得る。因子の成分数を s とすると、射影ファイバーの次元は (s−1)(s−2)/2 であり、非零倍を除く一意復元は s が二以下のとき、かつそのときに限る。既約な場合の証明には一般の Grassmannian に適用できる平面切断による降下を用いた。どの既約因子が実現するかは未解決である。

**六様体の [正則な留数を持つ全構造を四族で分類した](notes/sixfold_normal_bring.md)。** 一般階数六、退化因子が既約被約で対数的標準なら、解消の不正則数が正であることと全二重留数が零であることは同値である。不正則数が正の場合、正規なら Bring、非正規なら [楕円型三族](notes/sixfold_linear_leaves.md) の尖点外となる。トーラス対称性や軌道の閉性は仮定しない。正規な場合は特異台から平面族を取り出して Heisenberg 対称性を証明した。一般の有理斉次多様体でも Picard 数一なら正則留数から軌道閉性を導ける。

一般階数六で退化因子が対数的標準な場合の **未決の有限集合では、特異台の第一係数3と第一係数4の第三行だけが残る。** [第一係数2](notes/sixfold_split_flag.md)、[第一係数5](notes/sixfold_split_dual_exclusion.md) に加え、[固定点を通る直線に沿う重複度](notes/sixfold_split_four_exclusion.md) から第一係数4の第六行を除いた。具体的な四関数は [既知の非閉軌道への変換](notes/sixfold_split_four_orbit.md) でも検算した。第三行では [射影は一般階数二](notes/sixfold_split_four.md) である。第一係数3では [五つの三重点から標構を復元](notes/sixfold_split_twisted_frame.md) し、鉛筆の次数4・6なら焦点曲面が必要となる。[焦点曲面の排除](notes/sixfold_split_twisted_focus.md) は研究ノートの証明案である。次数2と第三行の実現、対数的標準でない場合、零錐、低階数の尽性は未決である。

五様体の [第20固定平面での有限射と冪零性](notes/fivefold_fixed_001_finite.md) により、一般点の極大トーラスがこの平面を与え指標自明なら、補正 B は非零で平方零、水平射影の安定化 Lie 代数は非零で全データが同時に零へ退化する。[混合補正を持つ延長](notes/sixfold_cut_mixed.md) では一般階数六の二つの非同値な延長を持つ族を得た。四様体の [Euler 支持六次元](notes/fourfold_euler_six.md) は七つの支持軌道に分かれ、全て一般階数四である。

[第17固定平面からの延長](notes/sixfold_cut_line.md) を通る六様体の零錐内の24次元成分は一般階数六で、同じ非被約退化因子に非同型な一次元族がある。五様体の [第20固定平面](notes/fivefold_fixed_001.md) は射影三空間上の構造から高々二つの補正と一次方程式に帰着し、[三次元二次超曲面への射影像](notes/fivefold_fixed_001_spinor.md) の射影次元は11以下である。[四様体の四次切片](notes/fourfold_quartic_high.md) では上位48式の後に二元五次形式一つで被約な判定ができる。

**六様体では [既約被約な対数的標準退化因子からの一意復元](notes/sixfold_normal_torus.md) を、全二重留数が零のときに証明した。** Picard 数一の偶数次元有理斉次多様体でも、正規化上のトーラスと混合 Hodge 構造から逆形式の自由度を制限できる。

五様体の [第19固定平面](notes/fivefold_fixed_111_zero.md) を指標自明の場合に三成分で尽くした。第18・19固定平面の正の層の [八開軌道からの全延長](notes/sixfold_cut_fixed.md) は十三軌道で全て一般階数四である。零錐内の一点から六様体の二十四次元成分を得た。[四様体の非 Gaussian 三次補正](notes/fourfold_cubic_cover.md) では被約全点被覆の証明を短縮した。

**六様体の [狭義半安定点を全階数で分類した](notes/sixfold_strict_semistable.md)。** 非零閉軌道の安定化群の階数は 0, 2, 4 に限る。第1軸では [二列から得る平坦接続](notes/sixfold_full_symmetry.md) の平行場と一列の Pfaffian を使って階数一を排除した。狭義半安定点を一つでも通る既約成分は正確に118個、一般階数六の狭義半安定点を通るものは76個である。有限安定化群の狭義半安定点は25型で尽きる。未知成分は零錐に含まれるか、全半安定点が安定で次元25以上である。

**[対数的標準な既約退化因子](notes/sixfold_low_recognition.md)** で四次元特異集合の Schubert 係数が一方でも零なら正規か楕円型 Π₄ に限る。各係数が10と異なる場合、一般平面切断から解消の不正則数と逆形式の次元に上界を得た。

[四様体の最高次数二の全点被覆](notes/fourfold_quadratic_cover.md) を三次式までの線形代数で短縮し、純三次の被約分類も小行列式の線形条件に帰着した。

**[退化因子の特異集合による認識](notes/sixfold_low_recognition.md)** では、既約被約な因子の四次元特異成分が一つなら、その Schubert 類から楕円型三族を認識できる。対数的標準なら特異成分が複数でも、一方の係数が10の場合を楕円型二族と二つの境界軌道で尽くした。

[四様体の一次以下の全点被覆](notes/fourfold_affine_escapes.md) では十八族を次数四以下の曲線で扱える。

**[六様体の楕円 M 型の四族](notes/sixfold_low_closures.md)** で葉の閉包順序を決定した。自己同型と非零定数倍を許すと、四族の間では一般階数と零点の被約台の抽象同型類が完全不変量となる。一般階数六の三族では退化因子の正規化の抽象同型類だけでも決まる。

[四様体の全点被覆の短縮](notes/fourfold_gaussian_lifts.md) では Gaussian 最高項の二次と三次の補正を二つの極限で扱う。[四様体の全33成分](notes/fourfold_component_slices.md) は二次消滅式で相互に区別でき、座標環の二次の冪零元はちょうど七次元である。

**[Gr(2,N) の全階数での構造定理](notes/sixfold_low_complete.md)** を得た。アフィン軌道閉包が非零修正型の持上げを持つ点に会う場合、正の支持と振幅で全点を記述できる。この範囲を通る大域成分、各点での局所環、一般階数と持上げを決定した。階数上界を課しても被約である。

**[Gr(k,N) の楕円型](notes/sixfold_low_hecke.md)** では基本変換後の束の同型類が葉を決める。評価の行列式から有理中心と最高非零外冪を復元できる。共通零点は被約完全交叉である。これとは別に、極大トーラス固定スキームは円順序で分類され、横断方向は二次の基底変換で組紐配置の関数環の Rees 環となる。

[第2軸](notes/sixfold_axis_two_closed.md) は全点で対角固定点へ特殊化し、[第6・10軸](notes/sixfold_hexagon_transverse.md) の残り30候補は全てより大きな族に入る。双ベクトルを固定する正次元トーラスがなく、射影類を保つ正則なトーラスがあれば、[68組の全同型類](notes/sixfold_projective_cells.md) を重複なく記述できる。零錐ではこの二軸の横断変形から二成分、[四根の場合](notes/sixfold_projective_four_local.md) から八成分、[第1773片](notes/sixfold_projective_1773.md) から二成分を加えた。

[第86・87平面からの延長](notes/sixfold_plane_seven.md) で七成分、[正則な射影トーラスを使った孤立延長の比較](notes/sixfold_plane_regular.md) で二十七成分、第11軸を離れる変形で一成分を得た。六様体の [認証した195成分](notes/topics/sixfold.md) のうち193成分が混合である。

**六様体で [冪単対称性と閉軌道の関係](notes/sixfold_sl2.md) を決定した。** 非自明な冪単対称性があれば、対応する Jordan ブロックごとの Cartan 項へ特殊化する。零錐外でこの対称性が一度でも現れる成分は正確に36個である。

[第7・8・11・12軸](notes/sixfold_one_root_axes.md) の固定点は全て対角固定点に特殊化する。この四軸を一般点の極大安定化トーラスとする成分はない。五様体の [第90平面の十五開軌道](notes/sixfold_plane_open.md) から得た [零錐内の八成分](notes/sixfold_plane_rigid.md) は、一般点にトーラスがなく、連結安定化群は加法群またはその二乗である。

**六様体で [未知成分に残る対称性](notes/sixfold_regular_axes.md) を絞った。** 一般点が二次元以上のトーラスで固定される全90成分と、この対称性を持つ非零閉軌道を通る全118成分を決定した。[二重ブロック二つ](notes/sixfold_221_exhaustion.md) と [三重ブロック](notes/sixfold_311_closed.md) の固定成分は各15個、11個である。正則な一次元トーラスを極大とする成分は既知の7個に尽きる。未知成分の一般点では極大安定化トーラスが自明か、重複ウェイトのある6種類の一次元トーラスのいずれかとなる。零錐での特殊点の対称性だけでは通過成分を尽くせない。

**[Gr(2,N) の全閉路](notes/sixfold_cyclic_two.md) で、大域成分の重複と不変式環を決定した。** 奇数 N では A と E が同じ成分を与え、位数二の点を指定した楕円曲線が現れる。五様体の [九つの開軌道の全延長](notes/sixfold_plane_upper.md) から得る六様体の七軌道は全て零錐に属する。

**[Gr(2,N) の巡回境界](notes/sixfold_cyclic_two.md) で、最大階数の許容森は全て積分できる。** 三重交叉までの局所解を、隣接因子の導手と基準小行列式を変える際の補正を含めて大域化した。種トーラス上で逆二形式の周期を固定すると閉路も形式的に積分でき、標準極限での全完成局所環が決まる。低階数の基点へも拡張した。

**六様体では [閉軌道を使った被覆](notes/sixfold_311_lower.md) を得た。** 非零の閉軌道が定数型の持上げを許す場合と、零に収縮し二次元以上のトーラスで固定される場合を、既知118成分で覆える。重複度 (3,1,1) の純 Cartan 極限から三成分を得た。[一組の根を持つ22成分の持上げ](notes/sixfold_one_lifts.md) は六成分で一般に存在する。非零の三角型の点では、一般の Grassmannian で修正係数がスキーム上でも消える。

**[非零 Cartan 極限](notes/sixfold_cartan_fiber.md) を持つ全ての点は、最小トーラスで固定される零錐の元に Cartan 項を加えて得られる。** 一般の Grassmannian で商ファイバー、同型、安定化群、持上げを記述した。六様体で [一組の根を持つ二次元トーラス](notes/sixfold_torus_one_exhaustion.md) の全22成分を決定し、既報の第6平面と一般横断長8の成分の重複を訂正した。

五様体では [第85平面を除外](notes/fivefold_plane_eightyfive.md) し、第86・87平面は [正の層が零の場合](notes/fivefold_plane_lower.md) と [残りの層](notes/fivefold_plane_upper.md) を合わせ、それぞれ十成分、六成分で尽くした。[第89・90平面の複体](notes/fivefold_plane_ninety.md) と [第90平面の候補](notes/fivefold_plane_lie.md) に続き、第90平面では [指標 p₀ または p₁ の場合](notes/fivefold_plane_open.md) を二十成分で尽くし、[指標 p₂・p₃](notes/fivefold_plane_closed.md) まで含む全体は二十一成分となる。対象は一般点で直線を保つ極大トーラスが一次元かつ直線への作用が非自明な場合である。

**六様体のアフィン軌道閉包が非零修正型の持上げを持つ点に会う場合、階数を問わず全解を分類した。** [指標と振幅による143型](notes/sixfold_cyclic_all.md) で同型、持上げ、軌道閉包、一般階数、全局所環を決めた。この範囲に一点でも会う既約成分は正確に87個で、未知成分は特殊点でもここに会わない。両ブロックの次元が三以上の Grassmannian では同じ極限条件から巡回単純根の部分対応による分類を得た。

[Heisenberg の五成分の半安定部分](notes/sixfold_heisenberg_regular.md) では全同型を決定した。[既約な対数的標準退化因子](notes/sixfold_prime_residues.md) は正規なら構造を倍率を除き決める。一般階数六の四曲線の尖点外では Bring の族だけが正規である。

**六様体で一般階数六、退化因子が対数的標準、かつアフィン軌道が閉でないか安定化群が無限となる点を含む既約成分は、正確に55個である。** [五角形へ特殊化する全構造](notes/sixfold_cyclic_forests.md) は、空の森を含む67型から構成できる。各点の局所方程式を五角形上で求め、未知成分がこの範囲に特殊点でも会わないことを示した。偶数次元の一般 Grassmannian では、巡回境界への特殊化から固定因子の自由度と素因子の次数が決まる。

[Heisenberg 固定点](notes/sixfold_heisenberg_orbits.md) の全同型と五つの26次元成分の閉軌道も決定した。滑らかな楕円曲線の次数五の安定束からの FO 構造は、倍率を除くと階数の法五の剰余と j 不変量で分類できる。

一般階数六で退化因子が対数的標準な場合、[可約な因子は全62軌道、既約な因子でアフィン軌道が閉でない構造は倍率と同型を除き全6通り](notes/sixfold_lc_boundary.md) である。各軌道の閉包は有限個の軌道からなり、因子の成分数が一つずつ増える列で退化を記述できる。後者の原理は Picard 数一の偶数次元有理斉次多様体で成り立つ。

この階数と対数的標準性の下では [Yang–Baxter 持上げを持つ因子は全14軌道](notes/sixfold_lc_lifts.md) であり、滑らかな Poisson 超平面があれば持上げはない。偶数次元の一般 Grassmannian では、非零修正型の部分写像から作るグラフで、この条件を満たす解の存在と退化因子の次数分割を決められる。

[二成分の全21軌道](notes/sixfold_axis_regular.md) では各因子から倍率を除き一意に復元できる。[三成分](notes/sixfold_torus_multiroot.md) は33軌道、四成分は7軌道、五成分は1軌道で、各因子上の全ファイバーも決定した。根を含む二次元トーラスでは転置時の符号を訂正し、二十四次元十成分と二十五次元二成分を認証した。

[滑らかな超平面への制限](notes/sixfold_smooth_residue.md) の像閉包は上の階数と対数的標準性の仮定の下で五様体の八成分に一致する。五様体では [第71・77・80平面と新しい十六次元成分](notes/fivefold_plane_cubic.md)、[せん断型五平面](notes/fivefold_plane_pivots.md) を判定した。[第66平面の四成分](notes/fivefold_plane_pivot_orbits.md) と [第78平面の三成分](notes/fivefold_plane_last_shear.md) を重複を除いて加えた。[四様体の33成分](notes/fourfold_cut_extension.md) では一般点がある五様体に延長できるものは22、六様体に直接延長できるものは21、両方に延長できるものは19である。

[二次元以上のトーラスによる分類](notes/sixfold_torus_two.md) では、一般 Grassmannian で固定部分の各成分から全成分を得る条件を証明した。六様体で一般点の安定化群の極大トーラスが二次元かつ中心化群が最大トーラスの場合は **54成分で尽きる**。対数的標準な三成分の退化因子はこの場合28軌道である。

六様体では [三次元以上のトーラスが双ベクトルを固定する場合](notes/sixfold_torus_three.md) を尽くした。一般点がこの条件を満たす既約成分は **正確に10個**、修正係数が非零の持上げを一般点で持つ成分は **正確に17個** である。両者には重なりがある。対数的標準な四成分の退化因子は七軌道に分かれ、各射影ファイバーは $\mathbb A^2\times\mathbb C^\times$ である。全体で **195成分以上** を認証した。未知成分の一般点では安定化群のトーラス階数は一以下である。

[退化因子からの復元](notes/sixfold_divisor_recovery.md) は一般の被約因子を線形行列の核で扱う。対数的標準なら接する全双ベクトルが適合し、巡回境界では任意の Gr(k,N) で標準＋Cartan に尽きる。[持上げ](notes/sixfold_lift_obstruction.md) は全点で有限判定でき、相異なる解は高々五個である。[混合射影](notes/sixfold_mixed_projection.md) では Heisenberg 固定値に対する位数五固定ファイバーを決定した。[五様体への制限像](notes/sixfold_cut_criterion.md) は非閉かつ非稠密で、一般 Gaussian 構造の滑らかな Poisson 線形切断は旗で尽きる。

五様体では **226成分以上**、q* では **257形式枝以上** を認証した。[第90平面の四つの定数交叉](notes/fivefold_plane_values.md)を決定し、[指標 p₂・p₃](notes/fivefold_plane_closed.md)の解析から一般長16の十四次元成分を加えた。第89平面では [二次のアンカー](notes/fivefold_plane_algebroid.md) の[十六候補を全て除外](notes/fivefold_plane_quadratic.md)し、[高々一次](notes/fivefold_plane_affine.md) を三成分で尽くした。[三次のアンカー](notes/fivefold_plane_anchor.md) のうち [三単根型](notes/fivefold_plane_fermat.md) から二成分を加えた。認証した226成分のうち q* を通るものは206個、Q000 を通るものは172個、全 W₀ を含むものは152個である。一般点で直線を保つ最大トーラスが一次元で、その作用が非自明な場合、[三単根型の例外値](notes/fivefold_plane_fermat_fibers.md) を解決し、第89平面の全十二成分を確定した。点を固定する場合も [固定空間が22次元以下の十五平面](notes/fivefold_fixed_planes.md) で五成分、[第15固定平面](notes/fivefold_fixed_short_root.md) と [第17固定平面](notes/fivefold_fixed_113.md) で三成分を加えた。[第16固定平面](notes/fivefold_fixed_101.md) を全て除外し、[第18固定平面の正の層](notes/fivefold_fixed_100.md) から六成分を得た。[第18固定平面の非正の層](notes/fivefold_fixed_100_lower.md) を全て除外し、[第19固定平面の正の層](notes/fivefold_fixed_111.md) から二成分を加えた。第19固定平面の非正の層では [二元四次式が非零の場合](notes/fivefold_fixed_111_quartic.md) を除外し、[零の場合](notes/fivefold_fixed_111_zero.md) からさらに一成分を得た。

[特殊点の二枝](notes/fivefold_jump_plane.md) と [二元四次式の三根型](notes/fivefold_binary_quartic.md) から各一成分、[四十平面の解族](notes/fivefold_plane_regular.md) から重複を除いて二十三成分を加えた。一般点の直線を保つ最大トーラスの作用が非自明な場合、二次元トーラスでは正確16成分、一次元で根基を除いた四次元表現の四指標が相異なれば正確55成分である。後者は中央化群が対角トーラスの34成分とせん断が一本の21成分に分かれる。

[B(−32/3) を通る全成分](notes/fivefold_b_special_branches.md) は15個で尽きる。[二つの十五次元成分](notes/fivefold_plane_constants.md) は q* も Q000 も通らず、評価の幾何一般ファイバーは六つの有理な成分に分かれる。

[接次元の跳躍](notes/fivefold_jump_smooth.md) と [二重成分の特殊点](notes/fivefold_jump_double.md) から一般に正則な十二成分、[さらに一般長二の三成分](notes/fivefold_jump_ribbons.md) を得た。[せん断型の七直線](notes/fivefold_shear_exclusions.md) では五十片のうち四片だけが全成分を与える。このうち一般長23の成分の定数交叉は [捕捉閉集合](notes/fivefold_shear_eight.md) に一致する。

一般点の直線を非自明に保つ最大トーラスについて、[二元形式型の十直線を二本、一次元トーラスの592平面を91枚に絞った](notes/fivefold_projective_planes.md)。[B(−32/3)](notes/fivefold_b_special_plane.md) では局所次元を16と確定した。

五様体で、直線安定化群の極大トーラスが二次元で直線に非自明に作用し、その中央化群が極大トーラスとなる場合を調べた。[130種類の飽和閉包のうち全既約成分になるのは正確に11個](notes/fivefold_mixed_exclusions.md) である。残る119個には一般点を通る横断変形を与えた。

この11個のうち七つが従来の80成分と異なる。[B(±16)](notes/fivefold_b_sixteen.md) を通る四つとともに集計した。[B(−4) の全四枝](notes/fivefold_b_minus_four.md) の帰属と、[新しい階数二の二曲面](notes/fivefold_mixed_geometry.md) の全表示点での同型・有理中心・葉も決定した。

五様体では、一般階数二の曲線 [B(t) の特殊点から六成分](notes/fivefold_b_local.md)、[曲線を含む固有空間から二成分](notes/fivefold_b_weight.md) を得た。八つとも十四次元で一般階数四である。うち六つは全定数空間を含み、二つは [六次・十次超曲面](notes/fivefold_b_constants.md) を定数交叉に持つ。

[直線安定化群の極大トーラスが二次元で、直線に非自明に作用する全点](notes/fivefold_projective_lines.md) は Weyl 共役を除き82通りのウェイト直線に分かれる。これは成分数とは別の集計である。

五様体で [六つの切片を含む全成分](notes/fivefold_nonvertical.md) を決定した。新たに十五次元六成分を得て、さらに [E₅ の境界](notes/fivefold_nonvertical_e5.md) から **一般階数二の十四次元成分** を得た。後者は Gaussian 成分と同じ定数錐を持ち、一般長は二である。

五様体で [評価像が Ω₈ となる全 Poisson スキームの既約成分](notes/fivefold_omega8_vertical.md) は、**次元によらず11個で尽き、すべて有理である**。q* での形式枝は計15本である。

評価像が [Ξ₆](notes/fivefold_qstar_xi_exhaustion.md) または [Ω₇](notes/fivefold_omega7_exhaustion.md) に等しい成分は、**次元によらずそれぞれ一つ、三つで尽きる**。後者の三成分では [q* における完成環](notes/fivefold_omega7_gluing.md) を決定した。特殊ファイバーは被約であり、評価写像は q* で平坦でない。

従って全 Poisson スキームの既約成分のうち、**q* を通り [垂直条件](notes/fivefold_qstar_pf_exhaustion.md) を満たすものは15個、対応する形式枝は22本** で尽きる。垂直条件を課した閉スキーム自体には [Ω₈ を支配する22成分](notes/fivefold_omega8_descent.md) があり、このうち全 Poisson スキームでも極大なものが上の11成分である。

四様体で [第二の交叉の二軌道の完成環](notes/fourfold_nine_e_local_iso.md) は同型である。三次九次元成分の最高次数三の部分では、w ≠ 0 の全域で ξ = s²/w が全完成環の抽象同型を判定する。w = 0 の六軌道で未判定なのは軌道表の第5行と第7行の組だけである。

六様体の q30 で [三切断の捩れの全長は45](notes/sixfold_q30_torsion.md) である。切断前から来る捩れの像の長さは22以上45以下で、低次元の随伴素が極小か埋め込まれているかは未決である。

六様体で **[q30 を通る26次元成分と同次元の形式枝](notes/sixfold_q30_multiplicity.md) は正確に四つ**である。[第四成分](notes/sixfold_q30_diamond.md) の [一般横断長は5](notes/sixfold_diamond_length.md) で、他の三成分の寄与と合わせると全重複度は8になる。[四者の被約和](notes/sixfold_q30_four_lines.md) の接次元は28、全環では30である。25次元以下の通過成分と全準素構造は未決であり、大域成分数195は下界である。

五様体では q* での [全環の重複度は44](notes/fivefold_z_special_fiber.md)。[正模型の七次元成分](notes/fivefold_qstar_max_fiber.md) は二つで尽きる。[既知の17次元成分の評価](notes/fivefold_seventeen_evaluation.md) を使い、全定数空間を含む17次元成分の尽性を [一般三切断の残余長が16かどうか](notes/fivefold_general_three_section.md) に帰着した。長さの確定は残る。

[全点の同型判定](notes/intrinsic_orbit_test.md)を与えた。自己同型だけの G と非零倍率も許す H を区別し、軌道閉包への所属も有限次数の線形代数に帰着した。ある極大トーラスが直線を保つ構造では、零ウェイトに加えて非零ウェイトの13・12・4軌道を分類した。[有理係数の二点の比較](docs/reproduction/intrinsic-orbits.md)も実行できる。一般の点の一様上界は極めて大きい。五・六様体の全大域成分の尽性は引き続き未決である。

[非零ウェイトの全53被約成分](notes/intrinsic_weight_ranks.md)に一般階数と大域包含先を与えた。五様体では [新しい十五次元成分](notes/fivefold_ab_component.md) を得た。一般の G・H 安定化群はともに ker(ab) であり、既知成分との交叉の一開集合で横断環は C[[u,v]]/(u³v) となる。

**新しい18次元成分と、一般に全Poisson環が正則な14次元成分を認証した。** [零pencilからの成分](notes/fivefold_s_zero_component.md) `C^z_18` は六パラメータ族とH作用で一般全接18を張る。[開標本からの第三14成分](notes/fivefold_qstar_open_rays.md) `C^{q,3}_{14}` は稠密G/H軌道を持ち、全群はGa／Ga⋊Gmである。両者の通常定数交叉は全W0。第三14成分はp_a/p_oを通るがb*を含まないので、退化の特殊点で通過成分が増える具体例となる。

十八次元成分の六パラメータ族とその[アフィン閉包の全同型・全安定化群](notes/fivefold_s_zero_full.md)を決定した。G は自己同型、H は非零倍率も許す。同閉包の H 飽和は定数点を含まず、成分全体の境界には未分類の軌道がある。[指定開の全同型・安定化群と有理商](notes/fivefold_s_zero_moduli.md)も得ている。一般安定化群はG,HともにGa、商体はそれぞれ超越次数4,3の純超越体である。[表示族全域の葉と有理中心](notes/fivefold_s_zero_geometry.md)も求めた。t−cu≠0なら階数4の点は p12≠0 と一致し、各四次元葉は A⁴ に同型である。

[正模型の七次元枝](notes/fivefold_qstar_omega18.md)から第二の十八次元成分を構成した。定数との通常交叉は Ω8 であり、零pencilの成分の全 W0 と区別できる。[一意性と開近傍の直積](notes/fivefold_qstar_dim18_fiber.md)により、q* を通る18次元成分で通常定数交叉が8次元のものはこの一つで尽きる。[評価ファイバーが9次元のもの](notes/fivefold_qstar_z_nine.md) は零pencil成分 Cᶻ₁₈ のみである。この二成分が q* を通る十八次元成分の全てである。全 W₀ を含むものは Cᶻ₁₈ のみで、[一般定数点での四切断](notes/fivefold_general_constant_section.md) の全長は33となる。[共通境界 b*](notes/fivefold_bstar_cone.md) で全接錐と全準素分解を決定した。冪零指数は7、全完成環の深さは13である。

**q* の全局所次元は18である。** [正模型](notes/fivefold_qstar_section.md)は次元7、全評価ファイバーは次元10。[五超平面切断](notes/fivefold_qstar_five_section.md)では、安定化トーラスと二点での全局所環の切断を使って四方向を除いた。法31で残る二曲線と純重み二の四点を調べ、19次元成分を排除した。九平滑因子を除いた相対環の次元は9。[六切断](notes/fivefold_qstar_six_section.md)の有限加群 M′ の階数は零である。Q000 での独立な範囲は18〜24である。

四様体の [八次元交点軌道](notes/fourfold_closed_torsion.md) で全準素分解を得た。九次元境界に沿う埋込部分の一般横断長32に加え、交点軌道自体にも横断長22の平方零の埋込部分がある。六様体では [新しい26次元成分](notes/sixfold_q30_new_component.md) を構成した。初めの34成分のうち q30 を通る二成分は正則で、25次元で交わる。ほかに階数一の射影軌跡が三点の二成分を得た。第二は因子 D を含み、q30 を通る。第一は通らない。

[p_a,p_oの全七枝](notes/fivefold_pa_rays.md)を決定した。通過大域成分も被約形式枝も正確に七つ。Torusだけが三次元二次錐と十二平滑因子の積、残る六枝は正則。全環の重複度は14で、全21組の通常交叉のうち五組が非被約である。全非被約環の準素分解は残る。

Ga型の厚化は[二つの完全有理不変量](notes/fivefold_ga_artin_invariants.md)で、判別式とtraceが非零の開上の抽象代数同型を判定できる。さらに二不変量の写像次数132・199の互いに素性から `C(I,J)=C(a)` を証明した。a=2を含む明示的な非空開では `A_a≅A_b ⇔ a=b` となり、一般パラメータを復元できる。全Poisson完成環や大域構造の同型分類へは拡張しない。

| 対象 | 確定している範囲 | 残る核心・課題別の入口 |
| --- | --- | --- |
| 四様体 | 全Poisson空間の**被約成分は正確33個**。一般階数2が4個、階数4が29個 | 全スキームの厚み、交叉、特殊軌道。[四様体](notes/topics/fourfold.md) |
| 五様体 | 少なくとも226全成分（21,19×2,18×2,17×8,16×18,15×81,14×114）。既知rank4の220成分中正確に206成分がq*を通る。新17成分と四pencilの全帰属を認証。q*の全33法137式・局所次元18、非空22変数開。rank4の全220成分の定数交叉を決定 | **非垂直な切片の極大性と全成分への帰属**、全33相対模型の準素分解と未知成分の捕捉。[五様体](notes/topics/fivefold.md)・[q*の全模型](notes/fivefold_qstar_local.md) |
| 六様体 Gr(2,5) | 相異なる全成分を**少なくとも195個**認証。純部分の被約尽性は決定 | 退化因子の可能性、混合の尽性、トーラスを持たない一般点。[六様体](notes/topics/sixfold.md) |
| 制限・延長 | 全双ベクトルのEuler線形分裂、曲面のPoisson section、V5の全幾何点延長、五様体の非延長例 | 四様体の特殊点と二段階延長、五様体の制限像。[制限・延長](notes/topics/extensions.md) |

[五様体の二次元トーラスによる分類](notes/fivefold_torus_exhaustion.md) で、安定化群のトーラス階数が二以上となる点の閉包を全27成分で尽くした。[判別式が消える14次元成分](notes/fivefold_a3b_component.md) は一般階数四で q* も Q000 も含まない。[q* を通る十八次元成分と形式枝の尽性](notes/fivefold_qstar_top_exhaustion.md) を証明した。いずれも Cᶻ₁₈ と C^Ω₁₈ の二つで尽き、全環の重複度は44である。一般定数点での全射影四切断は [33単純点](notes/fivefold_z_general_fiber.md) からなる。

四様体で [三重根の二軌道](notes/fourfold_affine_cube_crossings.md) の各三成分と全準素分解を決定した。六様体の [安定化代数の階数一の射影軌跡が三点となる二成分](notes/sixfold_ga3_three_points.md) はいずれも26次元である。

[五様体の二次元トーラス固定三族](notes/fivefold_rank_two_tori.md) は相異なる十五次元成分を与え、いずれも全定数空間を含む。[四様体の三次九次元成分](notes/fourfold_cubic_nine_boundary_orbits.md) では、最高次数三の部分で全軌道・安定化群・軌道閉包を決定した。

五・六様体の成分数は下界であり、完全分類は未証明である。一方、**S=ker(bρ)固定部分の被約成分は正確17個（4次元9個・5次元8個）**と決定した。そのH飽和閉包は、旧 `C^{bρ}_{15}` と `C^{S,1}_{15},…,C^{S,5}_{15}`、既知 `Z0,Z1` の正確8成分で尽くされる。[全S固定分解](notes/fivefold_s_fixed_decomposition.md) は、全39二次式・明示17素ideal・全126方向の局所認証を備える。

新 `C^{S,4}_{15}` は一般全完成環 `C[[s1,…,s15,ε]]/(ε²)` を持ち、`C^{S,5}_{15}` は一般正則十五次元である。現在の全成分下界226、既知の一般階数4の220成分のうち正確に206成分がq*を通る。認証226成分内のQ000包含は正確に172、全W0包含は正確に152である。[六S型の一般同型・全群・商体](notes/fivefold_s_torus_moduli.md) も決定した。一般H商は全て有理曲線だが、特殊軌道・成分境界は別課題である。

六S型を結ぶ五つの14次元交叉軌道の**全126方向の完成環**を決定した。[旧型/S2・S1/S2](notes/fivefold_s_pair_local.md) は `C[[14,x,y]]/(xy)`、[S3/S4・S4/S5](notes/fivefold_s_intersections.md) は `C[[14,r,z]]/(rz²)`、[S2/S4](notes/fivefold_s24_local.md) は `C[[14,r,z,j]]/(jr,jz,z²)` である。最後だけCM型2・非Gorensteinとなり、二重成分の接続方法の違いが現れる。各指定非零層の全通過成分・全準素分解・通常交叉を確定した。S4の `t=1,a≠0` でも全二重環が成立する。零パラメータの全非被約局所環と表示族外の境界は残る。

**P1の全局所問題は解決した。** 実際の有理Poisson曲線により `P1∈C^{S,3}_{15}` を示し、全完成環を `C[[s1,…,s14,u,v]]/(uv,v²)` と決定した。被約部分は正則十五次元で、通過する大域成分はこの一つだけである。平方零nilradicalは十四次元H軌道上に支持される。旧 `C^{bρ}_{15}` への非帰属は維持されるが、S型全体からの排除ではない。[閉条件による分離](notes/fivefold_p1_component_exclusions.md) と、非線形な実曲線による解決を区別する。

旧 `C^{bρ}_{15}` の [通常定数交叉・全正規化・導手](notes/fivefold_brho_constants.md) は、整な六次超曲面 `Ψ=p0 p4²−p1 p3 p4+p2 p3²=0`、導手 `(p3,p4)` である。この成分はq*で正確に二つの十五次元形式枝を持つ。旧 S 型、Cⁿ₁₇、三つの U 型、C(M₀)、C(Z₂)、C(Z₄)、C(Z₆)、五次超曲面上の二成分、B 型第四・第五、D(17,5)、D(19,0)、J2、J4、J10、せん断型 (7,7)、P9、四次式の三根型、A(32,1)、A(6,1)、A(17,3) の計二十四成分が各二枝を持ち、V(r) 上の六成分と第70平面の軸の成分も各二枝以上を持つ。第66平面では基準の一枝ずつに五枝、第78平面で二枝、第81平面では V(r) のほかに四枝が加わる。第90平面の新しい四成分からは基準を超えて五枝が加算される。点固定の R,3 と R,4 から二枝、第18固定平面の六次超曲面を支配する二成分からさらに二枝が加わる。合わせて q* の形式枝は少なくとも 206 + 24 + 6 + 1 + 5 + 2 + 4 + 5 + 2 + 2 = 257 本となる。大域成分数と形式枝数を区別する。

**b*の全被約枝と通過成分は正確に六つで尽くされる。** 十五次元のSp1・Torus・Ga・S3の四枝と十四次元の二枝であり、各被約大域成分の完成全体が対応する一つの正則枝になる。全環の次元15・接次元22・Hilbert–Samuel重複度13、非被約・非CM性を得た。全接錐の被約台は四つの既知接平面であり、第五の必要平面は現れない。全15組の通常交叉も決定した。S4/S5はb*を含まない。p_a/p_oには、一般に全Poisson環が正則な新しい14次元成分も通り、別の尽性証明で正確七つとなる。 [全枝の尽性](notes/fivefold_s45_boundary.md) と [軸の一意性](notes/fivefold_bstar_branches.md) に証明を置く。

負軸の非零点Q_−(0,c)では、全四法の五次初期関係が与える重複度上界11と、実在するGa/S3の一般長10+1が一致する。このため全接錐を決定でき、全環は次元15・接次元18・CM・重複度11・埋込素なしとなる。被約全環は十四平滑因子とnodeの積、nilは四乗零で、横断nilの冪の自由階数は9,6,3である。さらに非零負斜線 S− との[全完成環の同型と準素分解](notes/fivefold_negative_primary.md)を得た。横断交叉の長さは4、全環のCM型は3である。原点 b* は極小素6・埋込素4の全準素分解を得た。p_a の全準素分解は未決である。

Ga型の一般全環は正則十五次元基底上自由階数10、CM型3、nil四乗零である。a=2を含む非空開でKodaira–Spencer類が非零であり、重み付き8変換の階数7にパラメータ微分を加えると8になる。全30非斉次変換を許す独立確認でも階数12から13へ上がる。基底とnilの座標を混ぜる抽象的同型も含め、固定Artin環との積は存在しない。判別式とtraceが非零の開では二つの有理不変量が抽象代数同型を完全に判定する。二不変量の写像次数132・199から一般パラメータは復元でき、明示的な非空開では同型はパラメータ一致と同値となる。除外特殊層と全Poisson完成環の同型分類は未決である。 [相対Artin代数](notes/fivefold_ga_artin_variation.md) を参照する。

S4の零パラメータpencil q_t=Q4(t,0), t∈P1では、全G/H同型がt↔1/tで尽くされ、両有理商体はC(t+1/t)となる。全安定化群と全126接階数を決定し、一般接22から跳ぶ点は正確12点、商上7値である。H飽和閉包は13次元でb*を含まない。零pencilのq3を含む非空開では、全局所次元18・接次元22・重複度1を確定し、C18の完成全体は正則18次元となる。一方、全Poisson環はS4の15次元二重成分も含むので非被約・非CMである。低次元枝の尽性と全準素構造は未決であり、接共鳴のFitting重数を全Poisson環の準素重数とは解釈しない。 [零pencil](notes/fivefold_s_zero_boundary.md) を参照する。

q*の全完成環は九平滑因子と全33法137式で表示済みであり、局所次元18、非被約・非Cohen–Macaulayである。[全相対模型](notes/fivefold_qstar_local.md) の準素分解と、q* を通らない成分の分類がともに必要である。個別成分の一般元・同型・群・中心・葉、既知の全局所環と反例は [五様体ノート](notes/topics/fivefold.md) から参照する。

## 資料の役割

| 資料 | 読む目的 |
| --- | --- |
| [00_research_plan.md](00_research_plan.md) | 目標、優先順位、次の具体的な作業、一般原則・保存許可 |
| [notes/research_notes.md](notes/research_notes.md) | 課題別ノート・文献・共通方法への横断案内 |
| [notes/intrinsic_classification.md](notes/intrinsic_classification.md) | 内在的分類の共通方法と、使ってはいけない推論 |
| [papers/README.md](papers/README.md) | 主原稿の構成と各部の読む順序 |
| [papers/poisson-gr25.tex](papers/poisson-gr25.tex) | 数学的主張と証明の正本 |
| [notes/literature.md](notes/literature.md)・[文献情報](papers/references.bib) | 一次資料、参照箇所、既知結果との比較、未確認点 |
| [REPRODUCIBILITY.md](REPRODUCIBILITY.md) | 必要な環境、検証器の実行方法、実際に確認した範囲 |
| [scripts/](scripts/)・[certificates/](certificates/) | 再生成・照合するコードと必要な計算証明書 |

原稿の全通読や、全検証器の一括実行を再開の前提にしない。
詳しい計算手順は [四様体](docs/reproduction/fourfold.md)、[五様体](docs/reproduction/fivefold.md)、[六様体](docs/reproduction/sixfold.md)、[制限・延長](docs/reproduction/linear-sections.md) に分けている。

## 組版と確認状態

日本語LuaLaTeX原稿を、リポジトリ直下から組版する。

```sh
latexmk
```

出力は `build/poisson-gr25.pdf` と同じ場所のSyncTeX。
必要な環境と並行実行時のキャッシュ分離は [再現手順](REPRODUCIBILITY.md) を参照する。
`.latexmkrc` と `.vscode/` はLaTeX Workshopにも対応する。

五様体で直線への指標が非自明な第89平面は高々一次の三成分、二次の四成分、三次の五成分で尽くした。次は指標が自明な場合に残る (001) の全体と、一般点で直線を保つ正次元トーラスがない場合を調べる。

実際の証明書生成・通常照合、独立点検、組版、保存の確認範囲は [REPRODUCIBILITY.md](REPRODUCIBILITY.md) に記す。全既存証明の一括再監査・形式証明器・包括的な新規性確認・外部査読は完了していない。
