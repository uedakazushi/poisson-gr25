# 四様体の二次共変量零：全低次fiber

2026-12-07 / v0.20

## 結論と証明の正本

非零の純二次最高項 τ について、κ(τ)=0 の全16一次・6定数補正を、
**Pfaffian条件を課さず全Jacobiだけで分類した**。
証明の正本は [公表節](../papers/sections/fourfold-zero-covariant-corrections.tex)
`sec:fourfold-zero-covariant-corrections`、`thm:fourfold-zero-covariant-corrections`。
最高二次項自体が零の層は、この結果の範囲外である。

| 最高項の型 | 全fiber・被約台 |
| --- | --- |
| P≃Sym² の半単純・冪零非零軌道 | A4、全て一意な平行移動。既知S1トーラス成分内 |
| 特殊T3錐、e∧(h−7z/5) | A4、全て一意な平行移動。C7,Lie内 |
| G7の通常型 | 全schemeがGaussian A5 |
| G7半単純例外 Θ22、Θ33 | A2×Spec C[x,y,z,v]/(xy²)。Gaussian枝とC10内のrank4枝 |
| G7冪零例外 Θ9、Θ7+Θ16 | 被約A5∪A7、Gaussian∪C11 |
| G7冪零例外 Θ16 | 被約台は同じA5∪A7。nilradicalの冪零指数3 |
| G7冪零例外 Θ7 | 被約五枝の次元7,6,5,5,6。nilradicalの冪零指数4 |

G7の全パラメータ被覆は、半単純二Grassmannianチャート・残るP1×P1、
冪零の四二パラメータチャート、支持内の四Borel軌道による。
一標本での階数から一様性を推測していない。
半単純大チャートでは行列式1の11次minorを消去し、Schur補行列の階数落ちが
原点だけであることを、多項式の冪の逐次包含で検証する。

## Θ7の三つのrank4枝：残る課題

a,b並進を除き、被約代表は

```
Θ7 + AΘ20 + BΘ25 + C(Θ39−Θ32/2) + DΘ40 + EΘ41
 + FΘ42 − BEΘ44 + GΘ45 − (BD+CE/2)Θ53 + HΘ54
 + (AD−2CD)Θ55.
```

三つのrank4枝は次の通り。完全な非被約idealと五primeは公表節・証明書にある。

| 枝 | 条件 | 全群飽和閉包の次元 | 一般点の既知全成分への帰属 |
| --- | --- | ---: | --- |
| R1 | A=C=D=0、H=−2E² | 8 | 未決 |
| R2 | A=D、C=D/2、B=E/2、G=0、H=−2E² | 7 | 未決 |
| R3 | A=D/10、C=−4D、B=5E、H=−2E² | 8 | 未決 |

R1のPfaffianは `−B(a−E)²(a+2E)`。
R2では `−(−3Db−2E²+2Ea)(−9Db−4E²+2Ea+2a²)/8`。
R3でD≠0ならdの係数が `−243D³/10` なので三乗でない。
従って一般点はC10の外である。固定最高項fiberの枝を、新しい全Poisson成分として数えていない。

次は既知四次成分、特に9次元成分D_Cの境界との照合を行う。
一般rank4全成分の次元が8以上とは仮定しない。

### 小さい局所計算の手掛かり

次の結果は全56Jacobiから計算した二次障害であり、高次全局所idealの決定ではない。

- R2の点 `Θ7+Θ20+Θ39/2−Θ32/4+Θ40+Θ42` は全接10、G/H軌道7。
  全3法二次idealは座標変更後 `(x1²,x1(9x0−26x2))`。
  法次元上界2なので、全局所次元は高々9。7次元全成分とはまだ認証できない。
- R3の点 `Θ7+Θ20/10−4Θ39+2Θ32+Θ40+Θ42+2Θ45+81Θ55/10`
  は全接10、G/H軌道8。
  全2法二次idealは非退化二次式一本で、全局所次元は高々9。
  二次錐の二直線を、異なる全成分二つと数えない。
- R1の点 `Θ7+2Θ25+3Θ41+5Θ42+7Θ45−6Θ44−18Θ54`
  は全接14、G/H軌道7。8次元族を保ちつつ全高次障害が残る。

## 再現

```bash
python scripts/verify_fourfold_zero_covariant_corrections.py --singular /path/to/Singular
```

`--write` は [証明書](../certificates/fourfold_zero_covariant_corrections.json) の再生成。
SymPy・python-flintとSingularを使う。SingularはΘ7の9変数idealについて、
指定した五primeの交わりRと `I⊂R, R³⊄I, R⁴⊂I` を検証するために用いる。
全31/22変数模型の分解や巨大primary decompositionは行わない。

Θ22のrank4全枝のC10への包含は、公表節に多項式退化として記載した。
既知rank≤2補正をそのまま全Poisson補正へ流用すると、Θ22とΘ7のrank4枝を失う。
逆にΘ16の追加一次核は新しい被約枝を与えず、全fiberの冪零厚みになる。
