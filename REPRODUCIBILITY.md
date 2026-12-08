# 再現手順と検証範囲

2026-12-08 / v0.40

研究の再開は [研究方針](00_research_plan.md) → [課題別ノート](notes/research_notes.md) → 必要な計算の順に進む。本書は環境と実行規則の入口であり、全検証器の一括再実行を再開条件にしない。

## 課題から選ぶ

| 対象 | 手順と検証範囲 | 計算の入口 |
| --- | --- | --- |
| **五様体：優先課題** | [fivefold.md](docs/reproduction/fivefold.md) | E/F全同型・全群・商体、Fの全Jordan完成環、全族一次化・二平面の幾何と接層別、L/V全接層別、全127式・頂点・閉制限 |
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

v0.40で新たに生成・通常照合した検証器と本文は次のとおりである。証明書の生成、入力からの通常照合、証明の読み直しを区別する。

| 検証器 | 生成・照合と確認内容 |
| --- | --- |
| [E/F完全同型・全群](scripts/verify_fivefold_ef_moduli.py) | `--write` と通常照合PASS。全normalizer切片の126 Euler作用、四自由度の強制消去、全transporterの十分性、有限元の射影位数とGa²中心化、トーラスの有効重み。別担当が全normalizerの尽性・gauge・商体の次数論を読み、通常照合PASS |
| [F型Jordanの全局所環](scripts/verify_fivefold_f_jordan_local.py) | `--write` と通常照合PASS。u=0/1の全126 Jacobi・軌道・全法補空間、全二次余核と行結合証明書、実二平面・全拡大作用・primary分解。残るF共鳴二点の全二次障害と局所次元15も再構成。別担当が通常照合と証明を独立点検PASS |

Jordan直線の全idealは二次式だけから推定せず、実二平面への消滅、直線上の接次元16の恒等式、étaleな全方向消去、Nakayamaを併用して証明した。E/Fの同型条件は二平面の全点を扱うが、表示族外の全特殊軌道を尽くすものではない。

以下は保持する既存資産の確認状態であり、この回での一括再実行を意味しない。

| 検証器 | 生成・照合と確認内容 |
| --- | --- |
| [E/F全族一次化](scripts/verify_fivefold_ef_linear_family.py) | `--write` と通常照合PASS。全Euler復元・全Jacobi、有理な群元と逆元の全作用、分裂Lie表示・重み・F Jordan層・全Ga²作用。同一Lie–Poisson開を持つが大域非同型となる二点の全接19/15・G/H軌道を比較。別担当も通常照合と反例の独立再計算PASS |
| [E/F大域成分](scripts/verify_fivefold_ef_global.py) | `--write` と通常照合PASS。二平面の全偏極Jacobi、全126接・G/H軌道・族のrank、Ga²全作用、内在的等方不変量、全正fiberの出発点との対応。別担当も本文・コードを監査して通常照合PASS |
| [E/F中心・葉](scripts/verify_fivefold_ef_leaves.py) | `--write` と通常照合PASS。全二平面の座標変換と逆写像、全十括弧、重み核、Pfaffian、Darboux対、Jordan層、dilation。別担当も本文を監査し通常照合PASS |
| [L/V全接層別](scripts/verify_fivefold_lv_strata.py) | `--write` と通常照合PASS。全127式・全25方向、定数minorを持つ核、全行加群、余核のannihilatorと根基、全Smith、二チャートの混合Hessian。別担当も通常照合PASS |
| [E/F全接層別](scripts/verify_fivefold_ef_strata.py) | 全二平面をu=0/1へ還元し、全Jacobi・G/H・族の一変数Smith形で全複素特殊化を扱う。`--write` と通常照合PASS。別担当が次数ブロックの行支持・特殊化・軌道rankの論理を独立点検 |

新二成分の全成分性と分離には、全正則点・実際の族・一般Ga²安定化の内在的等方性を併用する。閉正fiberの枝数を大域成分数へそのまま加えていない。L/Vの正確node開では、余核の支持と混合Hessianに加えて、既知の閉nodeと全ideal認証補題を用いる。

中心と葉の全性は、Hamilton分布・整数重み核・指数多項式の独立性を本文で証明した。有理商の存在はRosenlichtの古典定理（BGR17 Theorem 1.1）、商曲線の有理性はMilneFT2022 Theorem 9.19を用い、一次本文を2026-12-08に確認した。現在は全二平面の同型条件と一般有限写像の次数により、G/H商体の明示的な生成元も決定している。

主計算はQ、有理関数体、必要箇所のQ(√3)上であり、浮動小数点を用いない。これらの新しい本文・コードは別担当が独立に点検した。形式証明器での検証ではない。

既存の交叉一般node・大域境界・頂点・七座標閉制限、L/V成分・全評価fiber、共通定数退化・全正規化・全syzygy等の確認範囲は、[五様体の手順](docs/reproduction/fivefold.md)と各証明書に保持する。全既存検証器を今回一括再実行したとは扱わない。E/F三標本の補助検証器も保持し、全族への延長には別の全パラメータ検証器を用いる。

FのJordan直線以外の接跳躍層の全完成環、頂点の低次元枝・埋込素、E/Fの表示族外の特殊軌道・定数交叉、全x19開・全正fiberの尽性、全零重み相対primary構造は未決である。全Poissonの一般nodeを、P+の正確node開全体へ延長したとは主張しない。包括的新規性確認・外部査読・VS Code UIでの操作も未実施である。

v0.40のLuaLaTeX・latexmk組版は成功し、PDFは505頁、SyncTeXも生成した。参照・引用の未解決、文字欠落、overfull/underfullはなく、既存のnameref警告一件が残る。全同型条件・全安定化群・商体の表と、Jordan局所環の補題・証明・残る共鳴値の命題を、最終PDFの通し329–334頁で画像点検し、欠け・重なり・はみ出しは見つからなかった。

TeXの1078ラベル・140入力、699相対リンクと全126ノートへの到達性を検査し、未定義・重複参照、欠落ファイルはない。作業開始時の448個のproof本文のうち447個は空白と同値な字体指定を除いて機械照合で一致し、有理商の明示的同定への参照を加えた一つは個別に読み直した。現行のproofは455個である。これは全既存証明の数学的な再監査を意味しない。`git diff --check` も通過した。

生成、数学的点検、計算、組版、GitHub保存、hub反映は別々に確認する。
