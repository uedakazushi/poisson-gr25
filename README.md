# poisson-gr25

2026-12-06 / v0.1

## 現在の到達点

**Gr(2,5) 上の全 Poisson 構造の完全分類は未完成。固定最大トーラス不変部分のスキーム分類と、全 Poisson スキームの四つの既約成分を証明した。**

最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読む。主原稿は [papers/poisson-gr25.tex](papers/poisson-gr25.tex)。正本はこのリポジトリの main。

| 既約成分 | 次元 | 一般階数 | 一般の安定化Lie環の次元 | 一般軌道の商の次元 |
| --- | ---: | ---: | ---: | ---: |
| 標準構造＋Cartan twist の G 飽和閉包 | 27 | 6 | 4 | 7 |
| 5次元 Plücker 線形系からの階数2成分 | 26 | 2 | 0 | 2 |
| 隣接根の単矢印型 | 25 | 6 | 3 | 4 |
| 離れた根の単矢印型 | 25 | 4 | 3 | 4 |

ここで次元はスカラー倍を同一視しないアフィン Poisson スキームの次元。「四つ」は下界であり、これで尽くされるとは証明していない。成分性は全252方向の Jacobi 線形化と整数・有限体の非零小行列式を用いて証明する。

固定最大トーラス T の不変部分は、共通の A⁶ に沿って交わる **12個の A⁷ の被約和**であり、Cohen–Macaulay。12という数は全 Poisson スキームの成分数ではない。標準7次元族では階数2・4・6の軌跡と退化因子も明示した。

階数2成分は cone Gr(5,10) に同型。一般の葉は次数5 del Pezzo曲面から共通の反標準楕円曲線を除いたもの。標準成分との cycle 点では、その基底曲線が五角形に退化する。全階数2構造がこの成分に属するわけではない。

## 現行資料

- [研究方針](00_research_plan.md)：全分類の達成基準、優先課題、一般原則と保存許可。
- [公表用主原稿](papers/poisson-gr25.tex)：定理、証明、明示式、計算証明書の意味。
- [研究ノート](notes/research_notes.md)：障害、次の具体的な計算、本文外の有効な構成。
- [先行研究比較](notes/literature.md) と [BibTeX](papers/references.bib)：一次資料、定理の適用範囲、訂正情報。
- [再現手順と検証範囲](REPRODUCIBILITY.md)。
- [全トーラス不変部分の検証](scripts/verify_torus.py)、[成分性の検証](scripts/verify_components.py)、[有限計算証明書](certificates/components.json)。

標準＋Cartan族、Euler contraction・制限写像、楕円曲線からのFO構成は既知の入力。具体的な網羅性・成分性は本稿に証明を置くが、先行性の包括的な最終確認は未了。形式証明・外部査読は未実施。

## 再生成

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify_torus.py
python3 scripts/verify_components.py
latexmk
```

LuaLaTeX・latexmk・BibTeX・日本語フォントを含む TeX Live / MacTeX を使用する。出力は `build/poisson-gr25.pdf` と同じ場所の SyncTeX。PDFと組版中間物はGitで追跡しない。VS Codeではリポジトリ全体を開き、推奨のLaTeX Workshopレシピを使う。

研究全体の入口：[research-hub](https://github.com/uedakazushi/research-hub)。
