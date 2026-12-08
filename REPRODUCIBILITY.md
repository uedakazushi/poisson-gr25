# 再現手順と検証範囲

2026-12-08 / v0.38

研究の再開は [研究方針](00_research_plan.md) → [課題別ノート](notes/research_notes.md) → 必要な計算の順に進む。本書は環境と実行規則の入口であり、全検証器の一括再実行を再開条件にしない。

## 課題から選ぶ

| 対象 | 手順と検証範囲 | 計算の入口 |
| --- | --- | --- |
| **五様体：優先課題** | [fivefold.md](docs/reproduction/fivefold.md) | Q000の全127式、L/V一般交叉の全node・境界・頂点、七座標全閉制限、全評価fiber・十九チャート |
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

v0.38の対象は次の四検証器と対応する本文である。証明書の生成と、入力から独立に再構成する通常照合を区別する。

| 検証器 | 生成・照合と確認内容 |
| --- | --- |
| [交叉](scripts/verify_fivefold_lv_intersection.py) | `--write` と通常照合PASS。全127式・全25方向、交叉の恒等所属、例外点のrank、20minorとmixed Hessian、E/F四点の全式所属と22minor |
| [大域境界](scripts/verify_fivefold_lv_orbit_boundary.py) | `--write` と通常照合PASS。全126接・軌道・評価、実曲線の接、136二次括弧、九項標準形・全normalizer係数、全有限群。E/Fの補助標本は大域帰属の証明ではない |
| [頂点](scripts/verify_fivefold_lv_vertex.py) | `--write` と通常照合PASS。全127式、rank10、接15、41二次初期式、Q上177標準基底、dim4/degree6を先頭単項式からも独立照合、根基曲線・全Euler共役 |
| [七座標閉制限](scripts/verify_fivefold_lv_graph.py) | `--write` と通常照合PASS。全127式を独立再構成し、短い全ideal・四素分解・平方零nilmodule・六項primary分解・二局所化・E/F二次形式・全正則標本との依存を照合 |

全nodeのideal等式、一般境界軌道の次元と全群、頂点の次元・重複度・第三枝、全閉制限のprimary性・E/F成分性を本文に証明し、別担当が新しい本文・コードを独立に点検した。
これらの主計算はQまたは有理関数体上であり、有限体や浮動小数点を用いない。
重複度の加法式はStacks Tag 0AZXの一次本文を2026-12-08に再確認した。

補助の [E/F三標本](scripts/verify_fivefold_lv_linear_samples.py) も `--write` と通常照合がPASSした。
有理な交代形式保存行列による全Euler変換・一次Lie–Poisson化、導来可換性・中心・Killing階数、
可換商liftと同時重みを再計算する。E標本の同時対角化のみQ(√3)を使い、数値近似は用いない。
別担当が逆Euler変換・Jacobi・同時固有空間の直和も独立に再計算し、通常照合を通過した。
三標本の計算結果を研究ノートへ保持し、族全体の分類や大域帰属の証明として扱わない。

既存のL/V全成分・交叉・評価fiberの二検証器、正則標本・Ga3積分解・小pivotの検証、定数交叉・全正規化・全syzygy・x4実点の確認範囲は、課題別手順と各証明書に保持する。
今回、全既存検証器を一括再実行したとは扱わない。一般nodeの特殊層、頂点の低次元枝・埋込素、E/Fの大域帰属、全x19開・全正fiberの尽性、全零重み相対primary構造は未決である。
形式証明器・外部査読・包括的新規性確認・VS Code UIでの操作も未実施である。

v0.38のLuaLaTeX・latexmk組版は成功し、PDFは483頁、SyncTeXも生成した。
参照・引用の未解決、文字欠落、overfull/underfullはなく、既存のnameref警告一件が残る。
概要・第三部の入口・追加四節の計16頁（通し1、152–153、300–312頁）を実際の画像で確認し、
欠字・切れ・重なりは見つからなかった。式(93.3)の番号は右下の次行に置かれるが、全体を読める。
TeXの1017ラベル・134入力と相対リンク・全125ノートへの到達性を検査し、未定義・重複参照、欠落ファイルはない。
前のmainにあった419個のproof本文が現行433個の中に保持されることを機械照合した。
これは全既存証明の数学的な再監査を意味しない。`git diff --check` も通過した。
生成、数学的点検、計算、組版、GitHub保存、hub反映は別々に確認する。
