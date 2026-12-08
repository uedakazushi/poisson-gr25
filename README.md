# poisson-gr25

**次数5 del Pezzo 四・五・六様体の正則Poisson構造の分類**

2026-12-08 / v0.38

研究を再開するときは、まず [現行研究方針](00_research_plan.md) と [作業・保存指示](AGENTS.md) を読み、着手する課題だけを下表から開く。
正本はこのリポジトリの **main**。本文と証明を持つ主原稿は [papers/poisson-gr25.tex](papers/poisson-gr25.tex) である。

## 現在の到達点と再開先

| 対象 | 確定している範囲 | 残る核心・課題別の入口 |
| --- | --- | --- |
| 四様体 | 全Poisson空間の**被約成分は正確33個**。一般階数2が4個、階数4が29個 | 全スキームの厚み、交叉、特殊軌道。[四様体](notes/topics/fourfold.md) |
| 五様体 | 相異なる全成分を**少なくとも20個**認証。Q000の全局所次元17〜24。L/V交叉一般点の全Poisson環は通常二重交叉。頂点非零点のP+は次元4・重複度6・最高次元三枝。七座標閉制限の全ideal・平方零nilradicalと、全P+の三次元二成分E/Fも決定 | **交叉特殊層・三次元二成分E/Fの全方向解析と大域帰属を最優先**とする。三標本の一次Lie表示を比較の入口にする。頂点の低次元枝・厚み、未知成分・零重み依存・全尽性は未決。[五様体](notes/topics/fivefold.md) |
| 六様体 Gr(2,5) | 相異なる全成分を**少なくとも33個**認証。純部分の被約尽性は決定 | 混合全成分の尽性、q30の全局所環、特殊層。[六様体](notes/topics/sixfold.md) |
| 制限・延長 | 全双ベクトルのEuler線形分裂、曲面のPoisson section、V5の全幾何点延長など | 四・五様体の全Poisson延長可能性等。[制限・延長](notes/topics/extensions.md) |

五・六様体の成分数は下界であり、完全分類を主張しない。
定理・個別ノートへの詳しい参照、一般元の幾何、反例と未解決点は課題別ノートを正本とする。
各表示族の結果を、その補集合や全スキームへ拡張しない。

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

L/Vの [全成分・評価fiber](notes/fivefold_lv_positive_local.md) と、[全交叉局所環・頂点・七座標閉制限](notes/fivefold_lv_boundary.md) を参照する。一般点の全node、頂点の最高次元三枝、閉制限の四成分は異なる範囲の結果である。証明の記載、今回の論理点検・計算・組版と未実施の確認は [再現手順](REPRODUCIBILITY.md) に記す。

研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。
研究の区切りでは本repoを先に保存し、hubには主要到達点・核心・次の一手と再開先を反映する。
