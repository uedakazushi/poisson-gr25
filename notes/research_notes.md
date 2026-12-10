# 研究ノートの入口

2026-12-10 / v0.55

全体の目標と優先順位は [研究方針](../00_research_plan.md)、作業・保存規則は [AGENTS.md](../AGENTS.md) を正本とする。本書は、着手する問題に必要な数学的資料を選ぶための索引である。各分野の概況をすべて読んでから作業する必要はない。

## 課題を選ぶ

| 対象 | 最初に読む現行整理 | その先の資料 |
| --- | --- | --- |
| 五様体の全成分尽性 | [五様体](topics/fivefold.md) | [E/F大域成分・中心・葉](fivefold_ef_geometry.md)、Q000 の全正 fiber、十九チャート、[L/V成分・評価fiber](fivefold_lv_positive_local.md)、[交叉・頂点・七座標閉制限](fivefold_lv_boundary.md) |
| 四様体の交叉・特殊軌道 | [四様体](topics/fourfold.md) | 全33被約成分の一覧・証明依存、C3_9 と C10 の交点、境界 |
| 六様体の混合尽性 | [六様体](topics/sixfold.md) | 既知33成分の一覧、q30、実際の全成分捕捉、相対有限模型 |
| 制限・Poisson 延長 | [制限と延長](topics/extensions.md) | 全核を保持した fiber、V5 の幾何点と族の違い |
| 共通の分類方法・誤った還元を避ける | [内在的分類の方法](intrinsic_classification.md) | 全 Jacobi、Borel 捕捉、成分性の判定、P4 射影に極が生じる実例 |

## 五様体の現在の重点

全成分の認証下界は43、既知rank4の42成分は全てq*を通る。既知43成分内ではQ000包含39・全W0包含34が正確である。詳細な一覧は [五様体](topics/fivefold.md)、全33法137式と未解決の準素分解は [q*の全模型](fivefold_qstar_local.md) を正本とする。

一般安定化群が `S=ker(bρ)` の成分は、旧 `C^{bρ}_{15}` と新三成分を区別する。[S固定部の二族](fivefold_s_torus_components.md) と [P1を含む第三族](fivefold_p1_complete_local.md) は全126方向の正則標本・実族・全normalizerで認証し、いずれも全W0を含む。旧成分は [六次定数交叉・正規化・導手](fivefold_brho_constants.md) を持ち、q*で少なくとも二つの形式枝に分かれる。全q*の形式成分下界は43である。

P1の全完成環は `C[[s1,…,s14,u,v]]/(uv,v²)`、唯一の通過大域成分は `C^{S,3}_{15}` と確定した。被約枝は正則十五次元、平方零nilは十四次元H軌道上に支持される。[旧成分排除・非直線性](fivefold_qstar_p1_local.md) と [全成分への閉条件](fivefold_p1_component_exclusions.md) は実曲線構成の障害として保持し、旧 `C^{bρ}` への非帰属をS型全体へ広げない。

次の入口はb*の [全境界群・九法表現](fivefold_qstar_boundary_groups.md)、[零・非正切片の全環](fivefold_qstar_boundary_zero.md)、[八次必要初期台](fivefold_qstar_boundary_local.md) である。[Ga型の一般全環](fivefold_qstar_negative_local.md) は長さ10・CM型3・nil四乗零と解決済みだが、その特殊層とb*の全準素構造へは延長していない。新C^{S,3}_{15}はb*・p_a・p_oを全Euler収縮と共役により含むため、三点の既知通過大域成分は少なくとも六つである。新S型の境界と全S固定十六方向のJacobi模型をここへ接続する。

## 保持する主要入力

| 対象 | 現行資料と使う内容 |
| --- | --- |
| 定数捕捉・境界軌道 | [必要十分捕捉条件](fivefold_constant_boundary.md)、[Ξ6・Ω8](fivefold_e_zero_constants.md)、[捕捉閉集合の正規化・導手](fivefold_constant_capture_reduction.md)、[E/F/E′定数交叉](fivefold_ef_constants.md) |
| q*の局所枝と新17成分 | [全模型](fivefold_qstar_local.md)、[新17表示族の同型・群・有理体・葉](fivefold_qstar_new17.md) |
| 新14二成分と非定数境界 | [全二重環と成分](fivefold_qstar_open_fourteen.md)、[全群](fivefold_qstar_fourteen_groups.md)、[定数交叉](fivefold_qstar_fourteen_constants.md)、[長さ2交叉・A3和集合](fivefold_qstar_open_local_structure.md)、[開標本](fivefold_qstar_open.md) |
| E全例外層 | [θ=0全環](fivefold_e_zero_local.md)、[新16二成分](fivefold_e_zero_components.md)、[θ=±1全node・三枝鎖](fivefold_e_resonance.md) |
| 元E/F交点とF共鳴 | [全環・三枝・埋込構造](fivefold_ef_full_local.md)、[負零点](fivefold_f_zero_resonance.md)、[正零点の五枝Gorenstein環](fivefold_f_positive_zero.md)、[正共鳴](fivefold_f_positive_resonance.md)、[F+幾何](fivefold_f_plus_geometry.md) |
| T*型八成分 | [全同型・群・商](fivefold_skew_moduli.md)、[中心と葉](fivefold_skew_geometry.md)、[三重交点](fivefold_skew_triple_local.md)、[四二枝交点](fivefold_skew_pair_local.md) |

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
