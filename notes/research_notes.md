# 研究ノートの入口

2026-12-10 / v0.54

全体の目標と優先順位は [研究方針](../00_research_plan.md)、作業・保存規則は [AGENTS.md](../AGENTS.md) を正本とする。本書は、着手する問題に必要な数学的資料を選ぶための索引である。各分野の概況をすべて読んでから作業する必要はない。

## 課題を選ぶ

| 対象 | 最初に読む現行整理 | その先の資料 |
| --- | --- | --- |
| 五様体の全成分尽性 | [五様体](topics/fivefold.md) | [E/F大域成分・中心・葉](fivefold_ef_geometry.md)、Q000 の全正 fiber、十九チャート、[L/V成分・評価fiber](fivefold_lv_positive_local.md)、[交叉・頂点・七座標閉制限](fivefold_lv_boundary.md) |
| 四様体の交叉・特殊軌道 | [四様体](topics/fourfold.md) | 全33被約成分の一覧・証明依存、C3_9 と C10 の交点、境界 |
| 六様体の混合尽性 | [六様体](topics/sixfold.md) | 既知33成分の一覧、q30、実際の全成分捕捉、相対有限模型 |
| 制限・Poisson 延長 | [制限と延長](topics/extensions.md) | 全核を保持した fiber、V5 の幾何点と族の違い |
| 共通の分類方法・誤った還元を避ける | [内在的分類の方法](intrinsic_classification.md) | 全 Jacobi、Borel 捕捉、成分性の判定、P4 射影に極が生じる実例 |

[E型θ=0の全完成環](fivefold_e_zero_local.md) と [新16二成分](fivefold_e_zero_components.md) を保持し、[q*の第三pencil](fivefold_qstar_local.md) からの新17成分、[開標本を通る新14二成分](fivefold_qstar_open_fourteen.md)、下記の新Ga・S型により全成分下界は40となる。[両成分の定数交叉と軌道](fivefold_e_zero_constants.md) は、Ξ6⊂Ω8のスキーム論的同定、両成分のQ000非包含・q*包含、Ω8のrank4全G/H軌道、Ξ6のrank4四軌道と閉包関係、q*の全接42・全G安定化群を与える。境界の正規形は [定数境界](fivefold_constant_boundary.md) を参照する。[q*の全模型](fivefold_qstar_local.md) は既知39rank4成分の共通点定理、全33相対137式、全29正模型と三次障害・純2閉cutを与える。全局所環と完成環の非被約・非CM性、局所次元17〜24も証明済みである。次は全相対準素分解と未知成分の捕捉を優先する。[22変数開の標本](fivefold_qstar_open.md)の正確な全局所次元15、Sp1/新14二成分帰属と非被約・非CM性、[捕捉閉集合](fivefold_constant_capture_reduction.md)の正規化・導手・二枝環、[新17表示族](fivefold_qstar_new17.md)の全群・同型・有理体と共通pencilの葉閉包を入力として使う。[E型θ=±1](fivefold_e_resonance.md) の全二枝・三枝も既知E/E′/Vへ同定済み。[新14二成分の全定数交叉と共通境界](fivefold_qstar_fourteen_constants.md) により、新Ga・S型を含む既知40成分内のQ000通過は正確36、全A10包含は正確31となる。既知rank4の全39成分の通常交叉を決定済みである。[新14全群](fivefold_qstar_fourteen_groups.md)は有限元の倍率1／−1まで決定し、スカラーのG同型条件はs′=s／±sとなる。[共通境界の全交叉](fivefold_qstar_open_local_structure.md)は非定数13軌道でC[[13,u]]/(u²)、両被約成分は正則14次元で、その被約和集合はA3型となる。Γ13はSp1にも含まれ、開軌道の全Poisson局所次元は正確15・非被約・非CM。[全境界群・九法表現とSp1／トーラス型への帰属](fivefold_qstar_boundary_groups.md)、[六次必要ideal](fivefold_qstar_boundary_local.md)を、残る全Poisson枝・準素構造の認識へ使う。b_*とp_oにはSp1・C^{0,T}_{15,n}・14二成分という新Ga成分も含め少なくとも五つの既知成分が通る。[E/E′の全W0包含とF十次交叉](fivefold_ef_constants.md) も参照する。定数点の[全捕捉条件](fivefold_constant_boundary.md) も決定済みである。

[零・非正切片](fivefold_qstar_boundary_zero.md)の全環は、それぞれ C[[g,h]]/(hg³)、C[[g,h,c]]/(cg²,hg³) である。負面から得た [Ga型成分](fivefold_qstar_boundary_negative_geometry.md) は一般G/H軌道14/14、[S=ker(bρ)型成分](fivefold_qstar_boundary_p1.md) は一般G/H軌道13/14を持つ。両者は相異なる真正な15次元全成分で、q*を通る。Ga型は b*・p_a・p_o も含み、通常定数交叉は全W0である。

S型の [通常定数交叉・全正規化・導手](fivefold_brho_constants.md) を決定した。符号付きPfaffianを p0,…,p4 とすると、交叉は整な六次超曲面 Ψ=p0 p4²−p1 p3 p4+p2 p3²=0。特異台は Ω8=(p3,p4)、正規化の導手も (p3,p4) であり、被約大域S成分自体も非正規である。q*での**定数交叉**の完成環は C[[8,u,v]]/(uv)。S型成分はq*で少なくとも二つの15次元形式枝を持ち、全Poisson完成環の被約台の形式枝数は少なくとも40である。次数零正規化の有限双有理延長から導いた下界であり、大域成分数を増やしたものではない。既知40成分の中では、Q000通過が正確36、全W0包含が正確31となる。既知rank4の全39成分の通常定数交叉を決定したが、未知成分の不存在は未証明である。

[Ga型の全一般環](fivefold_qstar_negative_local.md)も決定した。一般全完成環は15変数の正則基底上自由階数10で、全接18、深さ15、CM型3、一般重複度10、冪零根基の四乗が零となる。通常の横断Hilbert関数は(1,3,3,3)。零重みパラメータを保つ全126方向の相対消去と実厚化族から証明し、閉非正切片の二重構造から外挿しない。

[P1の排除結果](fivefold_qstar_p1_local.md) により、正切片の点P1はS型成分に属さない。評価点(0,0,1,0,0)で Ψ=−320 となるためである。従ってS型からP1への接続を課題とせず、P1の実曲線・全局所環・正しい大域帰属を調べる。S型のb*通過は引き続き未決である。

[Sp1・Torusの二実曲面](fivefold_qstar_boundary_groups.md)と負面は、同じ九法slice内の正則二次元形式枝を与える。b*の既知通過大域成分は新負成分を加え少なくとも五つである。八次初期式x0^4 x7 x8³により、[全接錐の必要台](fivefold_qstar_boundary_local.md)は五つの二平面へ絞られた。これは全接錐の根基や全枝数の決定ではない。全九法ideal、残る二平面の実枝、Ga型の特殊層、P1の実曲線・全環・大域帰属が次の核心である。

[元E/F交点の全完成環](fivefold_ef_full_local.md)、[F正零点の全五枝環](fivefold_f_positive_zero.md)、[T*四二枝交点](fivefold_skew_pair_local.md)、[F負零点](fivefold_f_zero_resonance.md)、[T*全同型・群・商](fivefold_skew_moduli.md)・[中心と葉](fivefold_skew_geometry.md)・[三重交点](fivefold_skew_triple_local.md)、[F正共鳴u≠0](fivefold_f_positive_resonance.md)、[F+幾何](fivefold_f_plus_geometry.md) の有効な証明・再現資産は保持する。

## 証明・文献・再現資産の役割

E全例外層の結論は上記三ノートへ分け、全環と大域成分認証、定数捕捉の障害をそれぞれの証明範囲で使う。

- **証明の正本：** [主原稿](../papers/poisson-gr25.tex)。個別ノートが指す定理ラベルから該当箇所へ進む。本文にある長い証明を概況へ重ねて写さない。
- **個別ノート：** 仮定、現行の座標、必要な入力、未解決箇所、本文外の例・障害を保持する。課題別整理のリンクから必要なものだけ読む。
- **一次文献：** [先行研究比較](literature.md)、[線形切断の文献](linear_section_literature.md)、[BibTeX](../papers/references.bib)。未確認の新規性は確認済みと扱わない。
- **楕円型の構成：** [FO・Čech 表示](elliptic_geometry.md)、[Bring 曲線・2-torsion・補助 Tate 表示](bring_geometry.md)。
- **実行と確認範囲：** [再現手順](../REPRODUCIBILITY.md)。scripts/ は生成・照合コード、certificates/ は必要な入力と証人を持つ。スクリプト実行の成功と本文の証明の検証は別に記録する。

## 読み違えないための共通規約

「全成分」は全内在的 bivector 空間の Poisson スキームの既約成分を指す。固定部分・閉切片・初期錐・形式枝の数は、そのまま全成分数へ加えない。一般点の結果、指定開全体の結果、全境界の結果を区別する。G とスカラー倍を加えた H の同型・軌道も各個別ノートの規約で読む。

主張の証明・計算の確認範囲は対応ノートと再現手順を正本とする。L/Vの指定標本での局所環と、x19開全体・零重みを戻した全相対環の尽性を区別する。形式証明器・外部査読・包括的新規性確認は未実施である。
