# 四様体：全被約分類と残る交叉・軌道

2026-12-30 / v0.112

六様体の一般階数四で葉に接する非零大域場がなく、外積平方に零因子があれば [一次中心が鉛筆を定める](../rank_four_directions.md)。滑らかな基底切断では [四様体の正規形から得た二軌道](../rank_four_net.md) がこの場合を尽くす。独立原稿の応用では鉛筆の存在と滑らかさの仮定を区別する。

四様体上の階数二の全正規形は、より高い階数への延長の尽性にも使える。滑らかな基底切断を定める二式が錐の一次中心に入るとき、[六様体の階数四への延長](../rank_four_net.md) は二軌道である。[五様体](../fivefold_rank_four_pencil.md) でも葉に接する非零大域場がなければ一軌道になる。独立原稿では四様体の分類そのものと、周囲での追加の Jacobi 条件を分ける。

[滑らかな鉛筆での階数二延長](../rank_two_pencil.md) を被約全点で判定した。四様体の階数二以下の六成分から六様体の Euler 延長が階数二以下の Poisson 構造となる部分は Gaussian と十一次元成分の和である。独立原稿では四様体の正規形の応用として扱える。

[支持六次元での通常交叉と軌道閉包](../fourfold_euler_six_intersection.md) を決定した。三次・四次の九次元成分の交叉はこの開集合で既約正則、商の値は $-1/2$ である。

[支持六次元の七層の帰属と全同型条件](../fourfold_euler_six.md) を決定した。支持六次元以下の被約閉集合は正確に五成分となる。

[Euler 支持六次元](../fourfold_euler_six.md) は七軌道の支持に限り、対応する解の層は順に次元9,8,8,7,9,7,8で全て一般階数四である。これらを全既約成分に数え加えない。

[Euler 支持による認識](../fourfold_euler_support.md) で支持五次元以下の部分を Gaussian、C10、C11 の三成分で尽くした。後二者の被約交叉は既約九次元である。

[四次切片の二元五次形式](../fourfold_quartic_high.md) で被約な条件を上位48式と一つの共変量の消滅に短縮した。

[非 Gaussian 三次の短縮](../fourfold_cubic_cover.md) では二つの拡大行列、十例外の行空間と三種類の退化で被約全点被覆を証明する。

[最高次数二の全点被覆](../fourfold_quadratic_cover.md) と [純三次](../../papers/sections/fourfold-pure-cubic-short.tex) では、三次式までの線形代数と九列以下の行列で分類を短縮した。

[非零 modular 部分](../fourfold_affine_escapes.md) の十八族を四次以下の変形で一度に覆う。一次以下の部分について、単独論文で使える全点被覆がそろった。

[四様体の全点被覆を短縮する証明](../fourfold_gaussian_lifts.md) では、次数二・三の Gaussian 最高項を統一的に扱い、アフィン部分の小階数構造も直接覆う。

[一つの方法による三十三成分の検証](../fourfold_component_slices.md) は、各成分の極大性と相異性を全点の被覆から独立に示す。被覆と合わせると二次の冪零元の七次元空間も決まる。

[被約分類の証明案内](../../papers/fourfold-proof-guide.md) に三十三成分の一般最高次数と一般階数、境界での包含判定、全点の同型判定をまとめた。

[四様体の全33成分で一般点の延長可否を判定した](../fourfold_cut_extension.md)。五様体を固定すると7成分、動かすと22成分、六様体への直接延長は21成分である。五様体だけで可能な3成分と六様体だけで可能な2成分がある。23成分では稠密軌道での全ファイバーも決定した。

四様体で [第二の交叉の二軌道の完成環](../fourfold_nine_e_local_iso.md) は同型である。三次九次元成分の最高次数三の部分では、w ≠ 0 の全域で ξ = s²/w が全完成環の抽象同型を判定する。w = 0 の六軌道で未判定なのは軌道表の第5行と第7行の組だけである。

**全被約成分は正確33個であり、被約成分の探索をやり直す必要はない。** 個々の成分名・次元・一般階数・一般最高次数の表と尽性の依存先は [全分類ノート](../fourfold_full_classification.md) を正本とする。本書は残る研究の入口を整理する。

## 次の具体的作業

1. [三次九次元成分の二交叉](../fourfold_intersection_thickness.md) で、r=0 の [九次元境界の一般埋込長32](../fourfold_ten_boundary.md) と [八次元軌道の埋込長22と全準素分解](../fourfold_closed_torsion.md) を決定した。U9 の全通過成分は r=0 が C3_9 と C10、r=−1/2 が C3_9 と E9,4、他は C3_9 のみ。二つの通常交叉はともに正則八次元である。r=−1/2 の埋込構造は決定済み。r=0 の [全六法模型](../fourfold_cubic_nine_intersection.md) は11次までの有理数計算と Hilbert 多項式の上下界から深さ・冪零指数まで求まる。
2. [最高次数三の全軌道と閉包](../fourfold_cubic_nine_boundary_orbits.md) は決定した。[最高次数三の交叉と同型](../fourfold_cubic_nine_local_moduli.md) では w≠0 の全域を扱い、第二交叉上の七次元軌道で全準素分解を求めた。w=0 かつ sJ=0 の全局所環と最高次数低下の境界を解析する。[C3_9 の一般局所環](../fourfold_cubic_nine_local.md) のコンパクトな座標表示が適用される非空開と、[商の定義域](../fourfold_cubic_nine_orbits.md) 全体を区別する。二交叉を除く全 U9 で相対自由階数10・CM 型3を得た。
3. 三次八次元二成分が共有する [三重根の二軌道](../fourfold_affine_cube_crossings.md) は全準素分解まで決定した。その低次元境界と、一次成分の modular 根型が変わる境界を調べる。[全アフィン帰属](../fourfold_affine_membership.md)、[三重根四族](../fourfold_affine_cube_membership.md)、[全安定化](../fourfold_affine_stabilizers.md) の具体族を使う。
4. rank≤2 部分の厚み、成分交叉の全スキーム構造、全特殊軌道を決める。延長 fiber との関係は [制限と延長](extensions.md) の全核模型へ戻す。

全33成分の被約尽性は、全スキームの厚み・全特殊軌道・各交叉の尽性を意味しない。固定最高項の fiber の長さを全成分の一般重複度と呼ばない。

## 尽性の証明を確認するとき

最初に [全分類ノート](../fourfold_full_classification.md) と主原稿 `thm:fourfold-full-reduced-classification` を読む。証明は一般点だけでなく、全最高次数の全点を有限個の閉全成分で覆う。

| 必要な部分 | 個別ノート |
| --- | --- |
| 全56変数・開積・低次数補正 | [基礎模型](../intrinsic_fourfold.md)、[残余模型](../fourfold_residual.md)、[低次数補正](../fourfold_lt_corrections.md) |
| 四次最高項の全八成分 | [四次分類](../fourfold_quartic_classification.md)、[成分認証](../fourfold_quartic_components.md)、[非零四次の尽性](../fourfold_quartic_nonzero.md)、[十次元成分](../fourfold_quartic_ten_component.md) |
| 三次最高項の全 fiber・全境界 | [三次分類](../fourfold_cubic_classification.md)、[Gaussian の全チャート・五例外](../fourfold_gaussian_cubic_fibers.md)、[非Gaussian の全境界](../fourfold_cubic_boundary.md)、[G7 補正](../fourfold_g7_corrections.md) |
| 二次最高項 | [半単純](../fourfold_quadratic_classification.md)、[冪零](../fourfold_nilpotent_corrections.md)、[零共変量](../fourfold_zero_covariant_corrections.md)、[零枝の帰属](../fourfold_zero_branch_membership.md)、[R1 全族の変形](../fourfold_R1_membership.md) |
| 一次以下・rank4 の23部分の帰属 | [アフィン分類](../fourfold_affine_classification.md)、[成分認証](../fourfold_affine_components.md)、[全帰属](../fourfold_affine_membership.md)、[三重根四族](../fourfold_affine_cube_membership.md) |
| rank≤2 | [全被約分類](../fourfold_rank_two_classification.md)、[次数](../fourfold_rank_two_degree.md)、[幾何](../fourfold_rank_two_geometry.md)、[二次](../fourfold_quadratic_rank_two.md)、[アフィン](../fourfold_affine_rank_two.md) |

一般最高次数の別による個数は四次8・三次5・二次16・一次4であり、C11 の一般最高次数は二である。アフィン閉部分の23や rank≤2 部分の六つの被約成分を、全成分33へ加えない。

## 局所環・同型・全安定化を使うとき

| 研究対象 | 正本と適用範囲 |
| --- | --- |
| C3_9 の一般厚みと商 | [全三法局所環](../fourfold_cubic_nine_local.md)：Hilbert 関数 (1,3,3,3)、一般重複度10。[全同型](../fourfold_cubic_nine_orbits.md)：`sJ≠0` 上の商 A1×Gm と全安定化 Ga |
| 一次新二成分 | [全安定化](../fourfold_affine_stabilizers.md)：Ga² と Ga×μ3。前者のスカラー同型は倍率一致、後者の非零スカラーは全て同型。一般重複度は3・11 |
| 既存成分と境界の局所模型 | [開軌道](../fourfold_open_orbits.md)、[rank4 の全22変数 Pfaffian 開](../fourfold_rank_four_local.md)、[rank2 の全局所模型](../fourfold_rank_two_local.md) |

全22変数模型を使う際も特殊定数層を除外しない。一般点での正則性・全安定化を除外境界へ自動的に延長しない。

## 再現と確認範囲

証明は [主原稿](../../papers/poisson-gr25.tex)、実行方法は [四様体の再現手順](../../docs/reproduction/fourfold.md)。各個別ノートの定理ラベル・スクリプト・証明書を入口にする。全既存証明を一括再監査したものではない。
