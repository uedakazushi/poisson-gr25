# 四様体の二次共変量零：全低次fiber

2026-12-07 / v0.22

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

## Θ7の三つのrank4枝と全成分への帰属

a,b並進を除き、被約代表は

```
Θ7 + AΘ20 + BΘ25 + C(Θ39−Θ32/2) + DΘ40 + EΘ41
 + FΘ42 − BEΘ44 + GΘ45 − (BD+CE/2)Θ53 + HΘ54
 + (AD−2CD)Θ55.
```

三つのrank4枝は次の通り。完全な非被約idealと五primeは公表節・証明書にある。

| 枝 | 条件 | 全群飽和閉包の次元 | 一般点の既知全成分への帰属 |
| --- | --- | ---: | --- |
| R1 | A=C=D=0、H=−2E² | 8 | 全族が三次九次元全成分C3_9に含まれる |
| R2 | A=D、C=D/2、B=E/2、G=0、H=−2E² | 7 | 一般点を通る全成分はC4、C^(2)_(8,0)、C^(2)_(8,2)の正確三つ |
| R3 | A=D/10、C=−4D、B=5E、H=−2E² | 8 | 全飽和閉包は新しい全成分Z8、一般重複度5 |

R1のPfaffianは `−B(a−E)²(a+2E)`。
R2では `−(−3Db−2E²+2Ea)(−9Db−4E²+2Ea+2a²)/8`。
R3でD≠0ならdの係数が `−243D³/10` なので三乗でない。
従って一般点はC10の外である。R3の全成分性とR2の正確三成分は、[全局所環の解析](fourfold_zero_branch_membership.md) により別途認証する。固定最高項fiberの枝の数だけを全Poisson成分数へ加算しない。

### 全局所解析と残る第一枝

R3の稠密軌道の代表では全完成環が `C[[t1,…,t8,u,v]]/(uv,u³,v³)` であり、通過する全成分はZ8の一つだけである。法二次錐の二直線は二つの被約成分を意味せず、全三次障害が両方向を冪零にする。法Hilbert関数は(1,2,2)、長さ5となる。

R2の稠密軌道の代表では全完成環の法部分が `( (9x−26z)(9x+25z)(27x+7z), (9x−26z)y, y², yz² )` で定義される。被約台は通常三重点、nilradicalは平方零・長さ2である。三つの実曲線を既知成分へ同定して正確三成分を得る。全56方向の有限消去と証明の所在は [全局所環のノート](fourfold_zero_branch_membership.md) を参照する。

R1全族は [全パラメータの変形](fourfold_R1_membership.md) によりC3_9に含まれる。点 `Θ7+2Θ25+3Θ41+5Θ42+7Θ45−6Θ44−18Θ54` は全接14、G/H軌道7であり、R1の飽和は8次元である。全族包含の証明は単一標本の変形に依存せず、Q[B,E,F,G,t]上の全Jacobi恒等式とP2への復元を用いる。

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
