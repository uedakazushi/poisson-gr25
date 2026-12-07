# 再現手順と検証範囲

2026-12-08 / v0.35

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

数理資産の現行到達点はv0.34である。定数交叉・全正規化・L/V実標本・全syzygy・x4実点の五検証器は生成と通常照合がPASSし、対応する証明の独立監査もある。ほかの既存検証器の実行・監査範囲は課題別の手順に記す。全検証器をv0.34またはv0.35で一括再実行したとは扱わない。

v0.35では、次の範囲を確認した。これは資料構成と現況表示の整理であり、数理検証器・証明書は変更していない。

| 確認対象 | 実際に確認したこと |
| --- | --- |
| 原稿の内容保全 | 全127分割節を保持し、14節の導入・注意・展望を現行定理への参照へ整合した。全408個のproof環境の本文は整理前後のSHA256多重集合が一致。途中の下界・上界と証明を保持し、定理内の古い後続案内一箇所は環境外へ整理した |
| 原稿の参照 | 旧945ラベルと旧40引用キーを保持。現行951ラベルに重複なし、未定義refなし。全128 inputが実在 |
| 文書の導線 | Markdownの相対リンク・アンカー606件に欠落なし。横断入口から全123ノートへリンクで到達可能 |
| 計算コマンド | 旧手順の139種類の検証器名を保持し、現行149コマンドのファイル・CLI引数を静的照合。3検証器の `--help` を実行して引数を確認 |
| 組版 | LuaLaTeX・latexmkが終了コード0で完了し、457頁のPDFとSyncTeXを生成。参照・引用の未解決、文字欠落、overfull・underfullの警告なし。既存のnameref警告一件は残る |
| 表示 | 導入・目次・各部入口等の16頁を確認した。現況案内修正後の最終PDFでは掲載14頁（33, 105, 123, 129, 152, 175, 189, 194, 213, 339, 390, 394, 397, 417頁）を抜粋確認。全457頁の目視確認ではない |

数学的証明の新たな全件監査、全計算再実行、形式証明器・外部査読・包括的新規性確認、VS Code UIでの操作は未実施。

既存の組版環境ではLaTeX 2026-11-01とnameref 2023-11-26の組合せによるlabel定義の警告一件がある。これを参照未解決と混同せず、実際のログを確認する。生成、論理点検、計算、組版、GitHubへの反映、hub更新は別々に報告する。
