# 四様体：純二次・階数二以下の完全スキーム

2026-12-07 / v0.18。証明は `papers/sections/fourfold-quadratic-rank-two.tex`。
これは全56空間のうち係数が二次斉次の21次元閉部分の分類。
四つの純二次成分を、全Poissonスキームの新四成分と数えない。

## 被約部分を尽くす四つの幾何的素

線形切断の切断空間を二次Q3・一次L4・定数1に分ける。
純二次Euler空間は `Λ²Q3∧1 ⊕ Q3∧Λ²L4`。
Jacobi+Pfaffianの全ideal J は62独立二次式で生成され、根基Rは次の四素の交わり。

| 成分 | 次元 | 次数 | 幾何 |
| --- | ---: | ---: | --- |
| G3 | 3 | 1 | Gaussian `Λ²Q3∧1 = A3` |
| G7 | 7 | 30 | Gaussian `Cone(P² × Gr(2,4))`、Segre–Plücker埋込み |
| L3 | 3 | 1 | `{v∧z : v∈sl2}` |
| T3 | 3 | 4 | `Cone(P¹×P¹,O(2,1))`、scroll S(2,2) |

Gaussian部分は、次数4の固有Plücker点が次数付き3部分空間を定めることから
次数配分 `(2,0,1)` と `(1,2,0)` の二型で尽くされる。
G7のidealは3×6行列の全2-minorsと、各行のPlücker二次式の全6偏極式。
座標環は多項式環と非退化quadricの座標環のSegre積なので、複素数体上でも整域。

Lie部分は `r+v∧z`、r∈Λ²sl2。r=0ならv任意。r≠0ならCYBEはrに対応する元が
nilpotent、かつvが同じ元に比例する条件になる。後者のパラメータ表示は

`lambda*(-2*p*q e∧f + p² e∧h + q² f∧h) + mu*(p² e - q² f + p*q h)∧z`。

T3の6座標は `(lambda*p²,lambda*p*q,lambda*q²;mu*p²,mu*p*q,mu*q²)`。
2×4 Hankel行列の6 minorsが素idealを生成する。Hilbert関数
`(2k+1)(k+1)` と単項式パラメータ像が一致するので、絶対素性も確定。

検証は明示した4素の交わりRを直接作り、**J⊂R、R²⊂J** を確認する。
従ってR=√J。有理数体上のminAss出力から複素素性を推測する手順ではない。

## 原点の全冪零部分

Rは89独立二次式で生成される。N=R/Jは非零平方零idealで、

`H_N(t)=27*t²+71*t³+t⁴`。

従ってNは原点にだけ支持され、長さ99、最小二次生成元27個、m³N=0。
原点以外では全schemeが被約な四成分の和となる。
純二次係数の順序は証明書の21添字を使い、`x0*x20` が非零平方零元の明示例。

さらに `J=R∩(J+m⁵)` なので、四つの幾何的素と原点m-primary ideal `J+m⁵` が
全primary分解を与える。長さ99はnilradical加群の長さであり、
このm-primary商環そのものの長さとは異なる。

## 再現

```sh
python scripts/verify_fourfold_quadratic_rank_two.py --singular /path/to/Singular
```

`--write` は証明書再生成。既存のSymPy、python-flint、Singularに依存。
全21方向の62二次式、4幾何的ideal、包含と平方零性、Hilbert差、非包含性を検証する。
巨大な標準基底やminAssの生出力は保存しない。

## 全分類に向けた使い方と限界

`papers/sections/fourfold-rank-two-degree.tex` の定理
`thm:fourfold-rank-two-degree-bound` により、非Gaussianの全rank2構造の次数≤2は証明済みである。
その非零最高二次項はこの被約四型のいずれかである。
ここには原点以外の追加nilpotent厚みはない。
低次補正の全分類は [G7](fourfold_g7_corrections.md)、[L3/T3](fourfold_lt_corrections.md)、[最高項零](fourfold_affine_rank_two.md) に決定した。これらを合わせた [階数二被約全尽性](fourfold_rank_two_classification.md) が現在の分類の入口である。
純二次成分と全成分を同一視しない。
