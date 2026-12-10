# 加法群型の長さ十の厚化は定数Artin代数との積にならない

2026-12-11 / v0.60

## 結論と適用範囲

[全一般完成環](fivefold_qstar_negative_local.md)に現れる相対Artin族
`A_a=C[x,y,z]/(R0(a),R1(a),R2(a),M4)` は、a=2を含む非空開上で一次変形が非自明である。
これは重みを忘れた可換代数としての結論である。
さらに全Poisson完成環も、15変数の冪級数環と一つの固定Artin代数との抽象的な積ではない。
基底と冪零方向を混ぜる同型を許しても、この非積性は残る。

証明は[主原稿の節](../papers/sections/fivefold-ga-artin-variation.tex)の
`thm:fivefold-ga-nonisotrivial`、`prop:fivefold-ga-ks-rank`、
`lem:fivefold-artin-product-section`。既存の長さ10・CM型3・nil四乗零・
Hilbert関数(1,3,3,3)と両立し、これらの数値不変量だけでは厚化の代数を決められない。

## 有限な計算証明書

重み(1,1,2)の全八つの無限小座標変換から、
三関係の重み三商における9×8行列T(a)を作る。
パラメータ微分をv(a)とすると、a=2でrank T=7、rank[T|v]=8である。
上界は重み付きEuler変換による恒等的な核から、下界は有理数計算と法1009の
非零minorから証明する。七次minorは202、八次minorは350となる。
任意の非同次な一次変換を重み零へ射影すれば全八変化に戻るため、
この障害は重みを忘れても消えない。
独立の確認として、十元基底に対する全30生成元変化を三つの三次関係と九つの重み四関係へ
作用させると、120×30行列の階数12がパラメータ微分の追加で13となる。
同じ検証器にこの全非同次計算を保持し、係数の微分にも別の記号微分を用いる。

抽象的積表示の排除には、冪級数環と固定Artin環の積内で、被約基底への係数環の任意の持ち上げを
三角的な形式自己同型で標準化できるという補題を用いる。
その結果、仮の抽象的積表示は基底を保つ積表示へ直り、上の一次障害と矛盾する。

## 再現と依存

```sh
python scripts/verify_fivefold_ga_artin_variation.py
```

必要環境はPythonとSymPy。入力は既存の
`certificates/fivefold_qstar_negative_local.json` の有理関係行列で、その生成元は
`scripts/verify_fivefold_qstar_negative_local.py` である。
新[証明書](../certificates/fivefold_ga_artin_variation.json)に入力SHA256を含める。
新検証器は全126の消去を再実装せず、既存の全局所環定理に依存して、その代数の変形を検査する。
a=3の追加照合はArtin族の計算であり、その点で全Poisson完成環が既存一般式と一致することの
別証明とは扱わない。

一次変形を座標変換で割る一般論の参照は
[Stacks Project, Tag 08S3](https://stacks.math.columbia.edu/tag/08S3)。
この研究への適用と非零階数証明書は上の原稿・コードにある。
既存のArtin代数分類との包括的新規性比較は未完了であり、本結果は本Poisson族の
具体的な厚化に関する主張として扱う。

## 残る課題

[完全二不変量](fivefold_ga_artin_invariants.md)により、判別式とtrace非零の開では抽象代数同型を判定できる。
二不変量の写像次数132・199から一般パラメータを復元し、明示開では代数同型とパラメータ一致が同値となる。残るのは除外特殊層と終結式の零点、Ga型の全安定化群と大域同型である。
一般開の結論をa=0,1,−1/3やb*へ延長しない。
