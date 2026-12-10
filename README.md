# poisson-gr25

本リポジトリは大川新之介・植田一石の共同研究プロジェクトです。個々の論文の著者欄は未確定です。

**次数5 del Pezzo 四・五・六様体の正則Poisson構造の分類**

2026-12-10 / v0.55

研究を再開するときは、まず [現行研究方針](00_research_plan.md) と [作業・保存指示](AGENTS.md) を読み、着手する課題だけを下表から開く。
正本はこのリポジトリの **main**。本文と証明を持つ主原稿は [papers/poisson-gr25.tex](papers/poisson-gr25.tex) である。

## 現在の到達点と再開先

| 対象 | 確定している範囲 | 残る核心・課題別の入口 |
| --- | --- | --- |
| 四様体 | 全Poisson空間の**被約成分は正確33個**。一般階数2が4個、階数4が29個 | 全スキームの厚み、交叉、特殊軌道。[四様体](notes/topics/fourfold.md) |
| 五様体 | 少なくとも43全成分（21,17×3,16×7,15×30,14×2）。既知rank4の42成分は全てq*を通る。新17成分と四pencilの全帰属を認証。q*の全33法137式・局所次元17〜24、非空22変数開。rank4の全42成分の定数交叉を決定 | **全33相対模型の準素分解と未知成分の捕捉**。[五様体](notes/topics/fivefold.md)・[q*の全模型](notes/fivefold_qstar_local.md) |
| 六様体 Gr(2,5) | 相異なる全成分を**少なくとも33個**認証。純部分の被約尽性は決定 | 混合全成分の尽性、q30の全局所環、特殊層。[六様体](notes/topics/sixfold.md) |
| 制限・延長 | 全双ベクトルのEuler線形分裂、曲面のPoisson section、V5の全幾何点延長など | 四・五様体の全Poisson延長可能性等。[制限・延長](notes/topics/extensions.md) |

五・六様体の成分数は下界であり、完全分類は未証明である。五様体では一般安定化群が `S=ker(bρ)` となる新十五次元成分 `C^{S,1}_{15}, C^{S,2}_{15}, C^{S,3}_{15}` を認証した。全126方向の正則標本と実族、根基へのshearを含む全normalizerを使い、三者相互と既知成分から分離している。三者とも通常定数交叉は全W0である。既知43成分内ではQ000包含が正確39、全W0包含が正確34となる（[S型二族](notes/fivefold_s_torus_components.md)・[P1と第三S型](notes/fivefold_p1_complete_local.md)）。

**P1の全局所問題は解決した。** 実際の有理Poisson曲線により `P1∈C^{S,3}_{15}` を示し、全完成環を `C[[s1,…,s14,u,v]]/(uv,v²)` と決定した。被約部分は正則十五次元で、通過する大域成分はこの一つだけである。平方零nilradicalは十四次元H軌道上に支持される。旧 `C^{bρ}_{15}` への非帰属は維持されるが、S型全体からの排除ではない。[閉条件による分離](notes/fivefold_p1_component_exclusions.md) と、非線形な実曲線による解決を区別する。

旧 `C^{bρ}_{15}` の [通常定数交叉・全正規化・導手](notes/fivefold_brho_constants.md) は、整な六次超曲面 `Ψ=p0 p4²−p1 p3 p4+p2 p3²=0`、導手 `(p3,p4)` である。この成分はq*で少なくとも二つの十五次元形式枝を持つ。新三成分もq*を通るので、全Poisson完成環の形式成分数は少なくとも43となる。大域成分の個数と形式枝の個数を同一視しない。

[Ga型の一般全環](notes/fivefold_qstar_negative_local.md) は正則十五次元基底上で自由階数10、全接18、Cohen–Macaulay型3、冪零指数4である。[共通境界の九法模型](notes/fivefold_qstar_boundary_groups.md) と [零・非正切片の全環](notes/fivefold_qstar_boundary_zero.md)、[八次必要初期台](notes/fivefold_qstar_boundary_local.md) を保持する。新C^{S,3}_{15}はb*・p_a・p_oも含み、三点の既知通過大域成分は少なくとも六つとなった。**次はb*の全九法準素構造とS固定十六方向模型の境界を調べる**。五つの必要接平面を全形式枝一覧とは扱わない。

q*の全完成環は九平滑因子と全33法137式で表示済みであり、局所次元17〜24、非被約・非Cohen–Macaulayである。[全相対模型](notes/fivefold_qstar_local.md) の準素分解と、未知成分を含めた共通点への捕捉が全分類の核心である。個別成分の一般元・同型・群・中心・葉、既知の全局所環と反例は [五様体ノート](notes/topics/fivefold.md) から参照する。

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

現行の追加成果は [S型二成分](notes/fivefold_s_torus_components.md)、[P1の全環と第三S型](notes/fivefold_p1_complete_local.md)、[成分排除の閉条件](notes/fivefold_p1_component_exclusions.md)。既存の有効な成果・証明・再現資産は [課題別ノート](notes/research_notes.md) から参照する。

実際の証明書生成・通常照合、独立点検、組版、保存の確認範囲は [REPRODUCIBILITY.md](REPRODUCIBILITY.md) に記す。全既存証明の一括再監査・形式証明器・包括的な新規性確認・外部査読は完了していない。
