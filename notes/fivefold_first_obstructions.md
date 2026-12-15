# 五様体の最初の三障害は正規既約完全交叉

2026-12-15 / v0.100。
証明の正本は `papers/sections/fivefold-first-obstructions.tex`、
`prop:fivefold-first-obstruction-normal`。

## 結果と適用範囲

`Q_{0,0,0}` の全28法模型で、重み零の三変数を零とする。
全22本の重み一法方向から得られる、重み二の独立な三障害を
`q0,q1,q2` と書く。この三式が定める `X ⊂ A22` は、
**次元19、次数8の幾何学的に整な正規完全交叉**である。
Hilbert級数は `(1-t²)³/(1-t)²²`。

これは重み二の第一段階の結果である。全局所Poissonイデアル、
全28変数の通常接錐、五様体の全成分分解とは異なる。
重み二の三法変数はこの第一段階では自由なので、正の25変数側では
`X × A3`、次元22となる。高い重みの式まで満たすという意味ではない。

## 有限な階数証明書と幾何的証明

`H_i = Hess(q_i)` とし、`H(a,b,c)=aH0+bH1+cH2` を取る。
次の三つの7次小行列式を使う。行列添字は0から21。

| 小行列式 | 行 | 列 |
|---|---|---|
| 1 | 15,3,20,14,12,2,10 | 9,6,17,10,14,5,4 |
| 2 | 6,12,3,2,5,4,10 | 13,10,12,4,0,14,15 |
| 3 | 8,19,12,21,16,17,18 | 20,11,0,15,12,21,17 |

三小行列式の生成イデアルは、`a=1`、`b=1`、`c=1` の各チャートで
単位イデアルである。従って全ての非零 `(a,b,c)` で `rank H(a,b,c)≥7`。
標本での最大階数だけから全パラメータへ外挿したものではない。

Jacobianの階数が3未満となる点は、
`{([a:b:c],v) : H(a,b,c)v=0} ⊂ P2 × A22` の像である。
全ファイバーは次元15以下なので、この退化集合は次元17以下。
三式の零点集合の各成分は次元19以上であるため、各成分はJacobian階数3の点を持ち、
全成分の次元は19となる。三式は正則列で、環はCohen–Macaulay。
特異集合の余次元は2以上なので、Serreの判定で正規である。
全成分は斉次錐の原点を通り、原点の正規局所環は整域であるから、成分は一つしかない。
この証明は複素数への拡大後にも成り立つ。

各Hessianの階数は18,10,10、共通根基は次の一次元である。

`2e0 − e3/2 + e11/2 + 2e12 − e13/2 + e15`。

従ってこの三式だけについては一次元の自由因子を分離できる。
[全通常二次障害](fivefold_quadratic_obstructions.md) と [rho方向](fivefold_radical_direction.md) により、この方向は全模型の平滑一次元因子にはならないことが分かった。一方、実際の次数四のPoisson曲線へ積分する。

## 分類への意味

最初の三式を根基分解して局所枝を分ける方針は、この基点では進展を与えない。
この第一段階は既約であり、被約化によって式が減ることもない。
[重み3の追加49式](fivefold_cubic_obstructions.md) は48本のy線形式と純三次Pへ分かれ、必要CI dim18・次数24を与える。[階数三適合条件](fivefold_rank_three.md) によりこのCIは正規幾何学的整、この必要CIの全成分を保持する。現在の全局所次元は [全適合条件](fivefold_compatibility_bound.md) と [共通定数退化](fivefold_constant_core.md) により17以上24以下である。重み四・五も含む [全127式](fivefold_positive_model.md) と [十九チャート](fivefold_linear_cover.md) は構成済みであり、全fiber分解と零重み依存が残る。
重み4・5の高々64・11式、重み零パラメータ、接跳躍直線の別模型も保持する。

## 再現と文献

```sh
python3 scripts/verify_fivefold_first_obstructions.py --singular Singular
```

`--write` は証明書を再生成する。
通常実行もEuler全126方向、Jacobi像88、軌道10、全法28を再構成し、
22方向の全括弧から三二次式を再計算する。
既存証明書の二次式を読むだけの検証ではない。
SymPy、python-flint、Singular 4.4.1を用いる。
三小行列式と各チャートの単位イデアルを厳密に検証し、保存JSONと照合する。
大量の22変数Gröbner基底は作らず、証明には上の階数評価を使う。

一般可換環論の入力は [Stacks, Tag 00SB](https://stacks.math.columbia.edu/tag/00SB)
（完全交叉のCohen–Macaulay性）と
[Tag 031S](https://stacks.math.columbia.edu/tag/031S)（Serreの正規性判定）。
2026-12-07に一次本文を確認した。
本研究の計算はこの具体的な三障害空間の一様階数と幾何を扱う。
五様体では [K上の全閉制限](fivefold_radical_direction.md) から17・16次元成分を認証し、[共通点の全完成環](fivefold_kernel_boundary.md) と外積縮約階数28/32によって別の16次元成分も分離した。さらに [非可積分17成分](fivefold_affine_nonintegrable.md) と [三重構造を持つ15成分](fivefold_cubic_thickness.md) と [三共鳴成分・全境界環](fivefold_rho_strata.md) と [平方零三重成分](fivefold_negative_point.md) と [二トーラス三成分](fivefold_rho_zero_torus.md) を認証し、さらに [Sp二成分と零共鳴尽性](fivefold_zero_exhaustion.md)、[k=1の全正fiber分解](fivefold_one_positive.md) を合わせ、この部分の構成は二十個の相異なる全成分（21,17×2,16×5,15×12）を与える。追加認証を含む現行の全成分下界は [223成分](topics/fivefold.md) であり、全空間の尽性は未解決である。
