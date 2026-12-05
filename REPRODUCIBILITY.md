# 再現手順と検証範囲

2026-12-06 / v0.3

## 数学的計算

Python 3.12.16、SymPy 1.14.0で実行。成分性のコードはPython標準ライブラリのみ。

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify_torus.py
python3 scripts/verify_components.py
python3 scripts/verify_bd_components.py
python3 scripts/verify_heisenberg_families.py
python3 scripts/verify_cg_deformations.py
python3 scripts/verify_cg_heisenberg.py
python3 scripts/verify_elliptic_component.py
python3 scripts/verify_borel_reduction.py
```

`verify_torus.py` は有理数上で核関係、Jacobi idealの9生成元との一致、lex Gröbner基底、12枝、位数10の置換安定化群、Pfaffian因数分解、Casimir、cyclic Gaussian点の係数1/2、軌道次元20を検算する。実行済みでPASS。

`verify_components.py` は整数多項式として全Jacobi恒等式と必要な偏極恒等式を確認し、素数65521上の非零小行列式を再構成する。保存済み `certificates/components.json` との完全一致を実行確認した。一般Gaussian点の計算を含め約40秒。

| 成分 | Jacobi小行列次数 | 行列式 mod65521 | 族＋軌道小行列次数 | 行列式 mod65521 |
| --- | ---: | ---: | ---: | ---: |
| standard | 225 | 29922 | 27 | 3691 |
| gaussian | 226 | 40810 | 26 | 21847 |
| single_arrow | 227 | 35039 | 25 | 17197 |
| disjoint_arrow | 227 | 52238 | 25 | 23923 |

非零の剰余は整数行列式の非零性を証明する。Q上の階数の上界は本文の族の次元と接方向から得る。有限体でのrank値だけに依存する上界ではない。全成分の尽性は検証していない。

証明書の再生成は `python3 scripts/verify_components.py --write-certificate`。通常の検証では上書きせず、defaultの照合モードを使う。JSON内の行列添字は0始まり、原稿の行列添字は1始まり。

`verify_bd_components.py` はA4のadmissible maps全33個を列挙し、採用した17代表についてCartan縮約条件、全self/mixed Jacobi、族・軌道・Jacobi微分の小行列式、中心化群の正則性、D5支持による相違、一般階数を検証する。rank4の6代表については族全体の最高Pfaffianの全三次偏極を検証する。さらにCG点のJacobi、軌道次元23、接空間次元26、軌道＋スカラー方向24を検証する。接空間の下界には26個の独立な有理核方向と整数の零関係を使う。保存済み `certificates/bd_components.json` との完全一致を実行確認した。

同スクリプトの証明書再生成は `python3 scripts/verify_bd_components.py --write-certificate`。再計算は標準ライブラリだけで行い、証明書の18入力（17成分とCG点）についてCartan条件をFractionで確認する。全33候補についての成分性を主張するものではない。各小行列式の値は主原稿の表とJSONに保存している。

## 新しい成分・同定・全成分への還元

上の8本をすべて実行し、正常終了を確認した。証明書を持つ7本は保存JSONとの完全一致を確認した。新しい5本もPython標準ライブラリのみを用いる。

| 検証コード | 確認する内容 |
|---|---|
| `verify_heisenberg_families.py` | H5固定基底12個、Jacobi二次式23個、両純部分のHankel idealとのQ上の一致、四つの五次族の全Jacobi係数、orbit24/family26/Jacobi226の小行列式、一般階数、二つの最大BD点のGaussian/反転Gaussian帰属、Rが一般にはPoissonを保存しない反例 |
| `verify_cg_deformations.py` | CG順逆の次数5多項式族、全パラメータJacobi係数、純性、基点接空間26と軌道23、法方向の重み−5,0,5、一般軌道24 |
| `verify_cg_heisenberg.py` | q(z)=1+z⁵/3を用いた両符号の対角共役式、分母を除いたQ[z]の全係数一致、純五次族の負の転置による一致 |
| `verify_elliptic_component.py` | 二つの純楕円族の全相互括弧、成分性の小行列式、P4と双対P4による純性、Q[a,b]上のČech/Massey公式の全係数比較 |
| `verify_borel_reduction.py` | 三点の正次数付き基底、全Q上の線形Jacobi階数、負根群スライス、94/42/38の残存変数と重み分布 |

各証明書は同名のJSON（`certificates/`）にある。再生成は各スクリプトの `--write-certificate`。通常は上書きせず照合する。

三つの局所問題の方程式は次で生成できる。出力先は任意の一時ディレクトリでよい。

```sh
python3 scripts/verify_borel_reduction.py \
  --write-slice-equations /tmp/gr25-slices \
  --eliminate-pure-slices /tmp/gr25-slices
```

消去前の全係数式は三つとも生成済みで、mixed/純W_-/純W_+について5656/5274/5656個。純二つの高次消去も実行済みで、42変数は906生成式・233594項、38変数は1085生成式・195049項、両方とも最大通常次数6となる。大きな展開出力は再生成できるため追跡しない。コード中のsector名 `pure_plus` は最高ウェイトλのW_-側、`pure_minus` は最高ウェイトμのW_+側に対応する（Cauchy対合の符号とは逆）。本文・研究方針ではW_-/W_+を使う。

**混合94変数idealの完全な高次展開、三つの最小素ideal分解、pure成分の包含判定は未実行。** 906/1085式は定数係数の線形関係を除いた生成系であり、Gröbner基底や最小生成系ではない。全成分の尽性を確定したとは報告しない。

楕円族の境界計算は `python3 scripts/verify_elliptic_component.py --boundaries` で再現できる。指定6点の有理数上の接空間次元26,26,26,32,32,36を実行確認した。幾何学的なtheta group同定、Borel退化、負根群の多項式積分解は原稿の証明を入力とし、数値計算だけの結論としない。

## 組版

```sh
latexmk
```

主原稿は `papers/poisson-gr25.tex`、出力は `build/poisson-gr25.pdf`、SyncTeXもbuildに置く。LuaLaTeX、latexmk、BibTeX、日本語フォントを含むTeX Live / MacTeXが必要。`.latexmkrc` と `.vscode/` はresearch-hubの設定を参照した。主原稿にprogram magic commentを置かない。

実行環境で不足していたLuaLaTeX format・LuaTeX-ja等を一時的に補い、LuaLaTeX＋BibTeXによる36頁のPDF生成とSyncTeX生成を確認した。最終PDFは612339 bytes。未解決参照・未解決引用・overfull/underfull・missing glyph・TeX error・Warningがないことと、表紙、新定理、長い数式、成分表、局所還元の表、参考文献のPDF表示を確認した。環境固有のパスは共有設定へ入れていない。通常のTeX Live / MacTeXでは上記の `latexmk` を用いる。VS Code UIでの操作は未確認。

## 検証の意味

原稿に証明を記載し、論理の点検と上記の正確な計算を実行した。形式証明器での形式化・外部査読・包括的な先行性確認は未実施。生成、数学的点検、計算、組版、GitHubへの反映、hub更新は別の確認項目として扱う。
