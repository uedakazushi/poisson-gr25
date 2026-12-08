# 再現手順と検証範囲

2026-12-08 / v0.37

研究の再開は [研究方針](00_research_plan.md) → [課題別ノート](notes/research_notes.md) → 必要な計算の順に進む。本書は環境と実行規則の入口であり、全検証器の一括再実行を再開条件にしない。

## 課題から選ぶ

| 対象 | 手順と検証範囲 | 計算の入口 |
| --- | --- | --- |
| **五様体：優先課題** | [fivefold.md](docs/reproduction/fivefold.md) | Q000の全127式、L/V成分・交叉・全評価fiber、x19チャートと全syzygy |
| 四様体 | [fourfold.md](docs/reproduction/fourfold.md) | 全被約33成分の次数別被覆、一般局所環と交叉 |
| 六様体 | [sixfold.md](docs/reproduction/sixfold.md) | 混合成分の捕捉、P_J中央、小さい全局所問題 |
| 線形切断・延長 | [linear-sections.md](docs/reproduction/linear-sections.md) | 全制限核、延長fiber、V5の非被約性・同変障害 |

各手順には通常照合のコマンド、検証器の正確な範囲、証明と計算の依存、未実行部分を置く。計算コードは [scripts](scripts/README.md)、必要な入力・証明書は `certificates/` にある。過去の会話やscratchの探索キャッシュを再現の前提にしない。

## 実行環境

すべてリポジトリ直下から実行する。確認済みの数値計算環境は **Python 3.12.16、SymPy 1.14.0、python-flint 0.9.0、Singular 4.4.1**。Python依存は [requirements.txt](requirements.txt) に固定している。

```sh
python3 -m pip install -r requirements.txt
```

Singularを使う検証器では、標準配布の `primdec.lib`・`elim.lib` なども必要である。PATH上の `Singular` を使うか、対応する検証器に `--singular /path/to/Singular` を指定する。Singularを必要としない検証器へこの引数を付けない。各ファイルのCLIは `--help` で確認できる。

整数・有理数・有理関数体上の計算が基本である。非零の有限体小行列式を標数零の階数**下界**へ使う場合は、分母の可逆性とQ上の別の上界を確認する。有限体での消失だけからQ上の階数上界や次元一致を結論しない。SingularはERROR後も終了コード0を返すことがあるため、終了コードに加えて成功標識とエラー行の不在を確認する。

## 通常照合と再生成

通常照合は入力から式と恒等式を再計算し、保存証明書と比較する。結論のJSONを読むだけの確認とは区別する。多くの検証器は引数なしが通常照合、`--write` または `--write-certificate` が証明書再生成である。**`verify_fivefold_one_moduli.py` は例外で、通常照合は `--check`、無指定は再生成**となる。証明書を比較用に保持する作業では通常照合を選ぶ。

```sh
python3 scripts/verify_fivefold_one_moduli.py --check
python3 scripts/verify_fivefold_positive_model.py
```

新しい証明書を生成する際は各CLIに従い、生成後に通常照合も行う。Q000正fiberの再生成なら次の二段階である。

```sh
python3 scripts/verify_fivefold_positive_model.py --write
python3 scripts/verify_fivefold_positive_model.py
```

大きい展開ideal・Gröbner基底・ログは、各手順のexportで `build/` 等へ再生成し、Gitでは追跡しない。証明を支える非再取得入力、選択小行列の添字、必要な係数・所属証明書は保持する。JSONの行列添字は原則0始まり、論文中は1始まりである。

## LuaLaTeXでの組版

LuaLaTeX・latexmk・BibTeX・日本語フォントを含むTeX Live / MacTeXを用意し、次を実行する。

```sh
latexmk
```

主原稿は `papers/poisson-gr25.tex`、PDFとSyncTeXは `build/` へ出力する。[.latexmkrc](.latexmkrc) は主原稿のディレクトリを基準にinput・文献を解決し、[VS Code設定](.vscode/settings.json) はLaTeX Workshopを使う。program magic commentでレシピを迂回しない。

共有環境で他のTeX処理が動く場合は、LuaTeX-ja共有フォントキャッシュの更新による再実行を避けるため、作業別のキャッシュを指定する。

```sh
mkdir -p build/texmf-var build/tex-cache
TEXMFVAR="$PWD/build/texmf-var" TEXMFCACHE="$PWD/build/tex-cache" latexmk
```

## 確認状態

v0.37の検証対象は [L/V成分と交叉](scripts/verify_fivefold_lv_components.py) と
[各稠密軌道の全評価fiber](scripts/verify_fivefold_lv_evaluation_fibers.py) である。
双方とも証明書生成 `--write` と既定の通常照合を実行し、PASSした。
生成時だけでなく照合時も入力から全式・恒等式を再計算する。

| 確認対象 | 実際に確認したこと |
| --- | --- |
| 全成分表示 | 既存全正模型を全127式から再構成して証明書一致。LのA4グラフ、VのVeronese有限表示へ全127式を多項式として恒等代入。両既知点の全25座標、閉像の逆座標、Veronese核と六小行列式のideal一致を確認 |
| 交叉と被約和集合 | 六小行列式のL制限、五二次式idealへの三所属恒等式、共通七座標グラフ、x19非零でのQw=0模型、Artin商の全三次消失・乗法対det−324を厳密に確認 |
| Vの境界 | 三対角開、頂点での接次元、t=0の全ideal、nilradical(s,j)の平方零、z非零での二重式を確認。D_V自体の被約正規性と切断の二重性を区別 |
| 全評価fiber | 元標本からcanonical標準形への全126 Euler係数の共役、原点・q同時安定化群の全係数、gamma不変性、L/V正規化、除外因子、唯一のchart境界上の非零gamma例を再計算。Lの根を除く式、Vの二つの有理表示も確認 |
| 数学的点検 | 閉像と既存の唯一正則標本による成分等式、ideal交叉・CM・Gorenstein・局所node、Cartier切断の厚み、根順序被覆・連結torsor・忠実平坦下降による全評価fiberの整性を原稿に証明。別担当が新しい本文と検証器を読解監査 |

計算はQ・その正確な代数拡大・有理関数体上で行い、有限体や浮動小数点を用いない。
全成分との等式には、既存の [局所環検証](scripts/verify_fivefold_lv_positive_local.py) と本文の一意性・次元の論証を併用する。
同検証器の全127Jacobian階数21、全126接15・G/H軌道14/15・評価rank8、小pivotの全恒等式は既に生成と通常照合がPASSしており、今回の新しい二検証器と区別する。
被約和集合と全P+のideal等式、軌道閉包境界だけの追加fiber成分、全x19開の尽性、零重みの全相対分解は未確認である。

既存の定数交叉・全正規化・全syzygy・x4実点などの確認範囲は課題別手順に保持する。今回、全検証器を一括再実行したとは扱わない。既存証明全件の新たな数学的監査、形式証明器、外部査読、包括的新規性確認、VS Code UIでの操作も未実施である。

v0.37のソースでは、既存413個のproof本文を保持し、現行419個のproof・981ラベル・130個のinputを確認した。ラベルに重複・未定義参照はなく、Markdownの相対リンク・アンカー631件に欠落なく、横断入口から全124ノートへ到達できる。LuaLaTeX・latexmkは終了コード0で完了し、471頁のPDFとSyncTeXを生成した。未解決参照・引用、文字欠落、overfull・underfull警告はない。全表示・交叉・全評価fiberを掲載する290〜300頁と、概要・第III部入口の1・152頁（計13頁）を画像で確認した。全471頁の目視確認ではない。既存環境のnamerefによるlabel定義警告一件は残るが、参照未解決とは区別してログを確認した。生成、数学的点検、計算、組版、GitHubへの反映、hub更新は別々に報告する。
