# 再現手順と検証範囲

2026-12-06 / v0.2

## 数学的計算

Python 3.12.16、SymPy 1.14.0で実行。成分性のコードはPython標準ライブラリのみ。

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify_torus.py
python3 scripts/verify_components.py
python3 scripts/verify_bd_components.py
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

## 組版

```sh
latexmk
```

主原稿は `papers/poisson-gr25.tex`、出力は `build/poisson-gr25.pdf`、SyncTeXもbuildに置く。LuaLaTeX、latexmk、BibTeX、日本語フォントを含むTeX Live / MacTeXが必要。`.latexmkrc` と `.vscode/` はresearch-hubの設定を参照した。主原稿にprogram magic commentを置かない。

実行環境で不足していたLuaLaTeX format・LuaTeX-ja等を一時的に補い、LuaLaTeX＋BibTeXによる18頁のPDF生成とSyncTeX生成を確認した。未解決参照・未解決引用・overfull/underfull・missing glyph・TeX errorがないことと、主要な定理・表・参考文献のPDF表示を確認した。環境固有のパスは共有設定へ入れていない。通常のTeX Live / MacTeXでは上記の `latexmk` を用いる。VS Code UIでの操作は未確認。

## 検証の意味

原稿に証明を記載し、論理の点検と上記の正確な計算を実行した。形式証明器での形式化・外部査読・包括的な先行性確認は未実施。生成、数学的点検、計算、組版、GitHubへの反映、hub更新は別の確認項目として扱う。
