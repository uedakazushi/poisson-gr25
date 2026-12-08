# 研究ノートの入口

2026-12-08 / v0.44

全体の目標と優先順位は [研究方針](../00_research_plan.md)、作業・保存規則は [AGENTS.md](../AGENTS.md) を正本とする。本書は、着手する問題に必要な数学的資料を選ぶための索引である。各分野の概況をすべて読んでから作業する必要はない。

## 課題を選ぶ

| 対象 | 最初に読む現行整理 | その先の資料 |
| --- | --- | --- |
| 五様体の全成分尽性 | [五様体](topics/fivefold.md) | [E/F大域成分・中心・葉](fivefold_ef_geometry.md)、Q000 の全正 fiber、十九チャート、[L/V成分・評価fiber](fivefold_lv_positive_local.md)、[交叉・頂点・七座標閉制限](fivefold_lv_boundary.md) |
| 四様体の交叉・特殊軌道 | [四様体](topics/fourfold.md) | 全33被約成分の一覧・証明依存、C3_9 と C10 の交点、境界 |
| 六様体の混合尽性 | [六様体](topics/sixfold.md) | 既知33成分の一覧、q30、実際の全成分捕捉、相対有限模型 |
| 制限・Poisson 延長 | [制限と延長](topics/extensions.md) | 全核を保持した fiber、V5 の幾何点と族の違い |
| 共通の分類方法・誤った還元を避ける | [内在的分類の方法](intrinsic_classification.md) | 全 Jacobi、Borel 捕捉、成分性の判定、P4 射影に極が生じる実例 |

[F零定数負共鳴](fivefold_f_zero_resonance.md)の全被約三枝環、[T*型全表示族の同型・群・商](fivefold_skew_moduli.md)、[八成分の中心と葉](fivefold_skew_geometry.md)、[第1/6/7三重交点の全環](fivefold_skew_triple_local.md)、[残る四二枝交点の全環と埋込成分](fivefold_skew_pair_local.md)を確定した。第6・7族では全表示パラメータの有理幾何を被覆している。[E/F交点の低次元二枝](fivefold_ef_lower_branches.md) と三既知枝の共通14次元交叉も決定した。現在の最優先計算は、同交点の全枝尽性・厚み、残る接跳躍層と全正fiberの分解である。[T*型8成分](fivefold_skew_torus.md) を全方向で認証し、下界は33となった。全A10包含は26成分、Q000通過は既知rank4の32成分。[F正共鳴u≠0](fivefold_f_positive_resonance.md) の全環はC[[14,U,V,W]]/(UV,W(U+V))で、第三枝は新8成分の一つである。[F+の共通アフィンPoisson模型](fivefold_f_plus_geometry.md) から全有理中心・全アフィン葉・退化スキームを決定し、[E/F交点の最高次元枝](fivefold_ef_component.md) は既知Z1へ同定した。残る問題と着手順序は [五様体](topics/fivefold.md#次の具体的作業) に記す。

## 証明・文献・再現資産の役割

- **証明の正本：** [主原稿](../papers/poisson-gr25.tex)。個別ノートが指す定理ラベルから該当箇所へ進む。本文にある長い証明を概況へ重ねて写さない。
- **個別ノート：** 仮定、現行の座標、必要な入力、未解決箇所、本文外の例・障害を保持する。課題別整理のリンクから必要なものだけ読む。
- **一次文献：** [先行研究比較](literature.md)、[線形切断の文献](linear_section_literature.md)、[BibTeX](../papers/references.bib)。未確認の新規性は確認済みと扱わない。
- **楕円型の構成：** [FO・Čech 表示](elliptic_geometry.md)、[Bring 曲線・2-torsion・補助 Tate 表示](bring_geometry.md)。
- **実行と確認範囲：** [再現手順](../REPRODUCIBILITY.md)。scripts/ は生成・照合コード、certificates/ は必要な入力と証人を持つ。スクリプト実行の成功と本文の証明の検証は別に記録する。

## 読み違えないための共通規約

「全成分」は全内在的 bivector 空間の Poisson スキームの既約成分を指す。固定部分・閉切片・初期錐・形式枝の数は、そのまま全成分数へ加えない。一般点の結果、指定開全体の結果、全境界の結果を区別する。G とスカラー倍を加えた H の同型・軌道も各個別ノートの規約で読む。

主張の証明・計算の確認範囲は対応ノートと再現手順を正本とする。L/Vの指定標本での局所環と、x19開全体・零重みを戻した全相対環の尽性を区別する。形式証明器・外部査読・包括的新規性確認は未実施である。
