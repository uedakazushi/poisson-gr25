# poisson-gr25

2026-12-06 / v0.3

## 最優先目標

**複素 Gr(2,5) 上の全正則 Poisson 構造を完全分類する。** 全構造を尽くすこと、正確な既約成分と一般元、特殊化・境界、PGL5による同型の条件を明らかにすることを最優先する。成分数の下界や特定の族の分類は中間成果であり、公表用編集よりも尽性の研究を優先する。現在の具体的な着手順序は [研究方針](00_research_plan.md) を参照。

## 現在の到達点

**Gr(2,5) 上の全 Poisson 構造の完全分類は未完成。固定最大トーラス不変部分をスキームとして完全分類し、全 Poisson スキームの18個の相異なる既約成分を明示した。さらに、それらの外の点を構成し、成分総数が少なくとも19であることを証明した。**

最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読む。主原稿は [papers/poisson-gr25.tex](papers/poisson-gr25.tex)。正本はこのリポジトリの main。

| 明示した既約成分 | 個数 | 次元 | 一般階数 | 一般の安定化Lie環の次元 | 一般軌道の商の次元 |
| --- | ---: | ---: | --- | ---: | ---: |
| 標準構造＋Cartan twist の G 飽和閉包 | 1 | 27 | 6 | 4 | 7 |
| 5次元 Plücker 線形系からの階数2成分 | 1 | 26 | 2 | 0 | 2 |
| 単矢印の r 型 | 4 | 25 | 6が3個、4が1個 | 3 | 4 |
| 二矢印の r 型 | 12 | 24 | 6が7個、4が5個 | 2 | 2 |

次元はスカラー倍を同一視しないアフィン Poisson スキームの次元。成分性は全252方向の Jacobi 線形化と整数・有限体の非零小行列式を用いて証明する。17個の r 型成分の相違は、一般安定化トーラスの中心化群と非零ウェイト支持の D5 軌道で判別する。

Cremmer–Gervais 型の明示点は、一般階数6、軌道次元23、Poisson 接空間次元26を持ち、上表の18成分のいずれにも属さない。従って**追加成分が存在し、その少なくとも一つの次元は24〜26**。正確な次元・幾何学的な同定・これ以外の成分の有無は未解決である。

固定最大トーラス T の不変部分は、共通の A⁶ に沿って交わる **12個の A⁷ の被約和**であり、Cohen–Macaulay。12という数は全 Poisson スキームの成分数ではない。標準7次元族では階数2・4・6の軌跡と退化因子も明示した。

階数2成分は cone Gr(5,10) に同型。一般の葉は次数5 del Pezzo曲面から共通の反標準楕円曲線を除いたもの。標準成分との cycle 点では、その基底曲線が五角形に退化する。全階数2構造がこの成分に属するわけではない。

## 現行資料

- [研究方針](00_research_plan.md)：全分類の達成基準、優先課題、一般原則と保存許可。
- [公表用主原稿](papers/poisson-gr25.tex)：定理、証明、明示式、計算証明書の意味。
- [研究ノート](notes/research_notes.md)：障害、次の具体的な計算、本文外の有効な構成。
- [先行研究比較](notes/literature.md) と [BibTeX](papers/references.bib)：一次資料、定理の適用範囲、訂正情報。
- [再現手順と検証範囲](REPRODUCIBILITY.md)。
- [全トーラス不変部分の検証](scripts/verify_torus.py)、[基本四族の成分性の検証](scripts/verify_components.py)、[17成分と追加点の検証](scripts/verify_bd_components.py)。
- [基本四族の証明書](certificates/components.json)、[17成分と追加点の証明書](certificates/bd_components.json)。明示式・入力・小行列の添字・有理核関係を保存。

標準＋Cartan族、Euler contraction・制限写像、楕円曲線からのFO構成は既知の入力。具体的な網羅性・成分性は本稿に証明を置くが、先行性の包括的な最終確認は未了。形式証明・外部査読は未実施。

## 再生成

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify_torus.py
python3 scripts/verify_components.py
python3 scripts/verify_bd_components.py
latexmk
```

LuaLaTeX・latexmk・BibTeX・日本語フォントを含む TeX Live / MacTeX を使用する。出力は `build/poisson-gr25.pdf` と同じ場所の SyncTeX。PDFと組版中間物はGitで追跡しない。VS Codeではリポジトリ全体を開き、推奨のLaTeX Workshopレシピを使う。

研究全体の入口：[research-hub](https://github.com/uedakazushi/research-hub)。
