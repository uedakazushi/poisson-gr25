# 再現手順と検証範囲

2026-12-08 / v0.36

研究の再開は [研究方針](00_research_plan.md) → [課題別ノート](notes/research_notes.md) → 必要な計算の順に進む。本書は環境と実行規則の入口であり、全検証器の一括再実行を再開条件にしない。

## 課題から選ぶ

| 対象 | 手順と検証範囲 | 計算の入口 |
| --- | --- | --- |
| **五様体：優先課題** | [fivefold.md](docs/reproduction/fivefold.md) | Q000の全127式、L/V標本、x19チャートと全syzygy |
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

[L/V局所環の検証器](scripts/verify_fivefold_lv_positive_local.py) は、v0.36で証明書生成と通常照合をそれぞれ実行し、双方PASSした。既存の全正模型を全127式から再構成し、両標本で次を確認している。

| 確認対象 | 実際に確認したこと |
| --- | --- |
| 全正fiber | 全127式への所属、全25変数Jacobianの階数21、選択21小行列式の非零、全127行を消す独立な4kernel。x19=1切断の接次元3。重み三以下の選択行だけで階数21 |
| 全内在的模型 | 25座標から全Eulerテンソルを再構成し既存の厳密共役標本と一致。全Jacobiの消失、全126方向の接次元15、G/H軌道14/15、定数評価微分rank8 |
| 小さい共通主開 | Mの選択3行からA・Δ・3分子をQ上で再構成。左右のadjugate恒等式、分子の次数5、両点でΔ=−192とy復元。別実装SymPyのdet/adjugateと全ハッシュも独立照合 |
| 数学的点検 | 固定定数評価fiberのGa3×P+同型、評価の平滑性による正則4次元性、低重み21式の局所ideal生成性、成分の帰属、正次数付き整域の完成の整性を本文で証明。計算担当と本文担当に加え、別担当が論証を読解監査 |

接階数はQまたはQ(√7)上の厳密線形代数であり、有限体での消失を標数零の上界へ用いない。局所正則性と全成分の帰属は接次元だけで結論せず、本文の幾何的論証と既存の厳密共役を併用する。全127式を小pivotへ代入した巨大idealの完全展開・全x19開の既約分解・零重みの全相対分解は未実施である。

既存の定数交叉・全正規化・全syzygy・x4実点などの確認範囲は課題別手順に保持する。今回、全検証器を一括再実行したとは扱わない。既存証明全件の新たな数学的監査、形式証明器、外部査読、包括的新規性確認、VS Code UIでの操作も未実施である。

同じv0.36の原稿・ノート・入力について、LuaLaTeX・latexmkは終了コード0で完了し、462頁のPDFとSyncTeXを生成した。未解決参照・引用、文字欠落、overfull・underfull警告はない。新節の全掲載頁287〜291頁と、概要・導入・第III部入口の1・8・152頁（計8頁）を画像で確認した。全462頁の目視確認ではない。既存408個のproof本文を保持し、現行960ラベルに重複・未定義参照なし。Markdownの相対リンク・アンカーに欠落なく、横断入口から全124ノートへ到達できる。既存環境ではLaTeX 2026-11-01とnameref 2023-11-26の組合せによるlabel定義の警告一件があり、参照未解決とは区別してログを確認する。生成、数学的点検、計算、組版、GitHubへの反映、hub更新は別々に報告する。
