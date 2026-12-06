# 四様体の定数因子を持つ構造と一般同型

2026-12-07 / v0.18

証明の正本は主原稿の `sec:fourfold-rank-two-geometry`。全rank≤2尽性ではなく、定数因子 locus の全被約分類、既知成分の境界、C11 の一般同型を決定した。

## 確定事項

`u=Lie(Ga4)=span(partial_a,...,partial_d)≅Sym³ C²` の非零 v について、`v wedge beta=0` を満たす **全大域Poisson幾何点** は `[v,beta]=0` も満たす。後者を最初から仮定した分類ではなく、全因子空間に Jacobi を課した根基の計算で証明した。非被約な族について同じ含意は主張しない。

| vの型 | 全因子空間 | 全Poisson被約fiber | G飽和閉包 |
| --- | ---: | ---: | --- |
| 純立方、v=partial_a | 15 | L10=span(Theta46,...,Theta55) | C11（全成分、一般重複度5は既存結果） |
| 二重根、v=partial_b | 11 | Ld5=span(Theta43,Theta44,Theta45,U,Theta55) | D7、既存8次元二成分の共通境界因子 |
| 三単根、v=partial_a+partial_d | 8 | Ls4 | E7、全Gaussian |

`U=Theta48+2 Theta35+Theta19/2`。

`Ls4=span(Theta52−Theta41,Theta53−Theta42,Theta54,Theta55+Theta45)` は Euler 表示で `Lambda³<e4,e2+e5,e6,e7>`。全点が分解可能である。

定数因子 locus の被約台は正確に **C11 ∪ D7 ∪ E7** の三成分。E7は `[v]∈P(u)` 上のrank4 bundle `v wedge(C z+u)` のproper像で、全Gaussian。D7は以下の既知rank4成分の境界に入る。従って、**一般点が定数因子を持つ全Poisson成分はC11だけ**。

全fiberの計算は、Jacobi46/35/19二次式の根基を座標idealへ落とす有限な有理数線形代数で再現する。前段までに根基に入った座標を零とした後、次の座標の平方が全二次式の線形包に入ることを確認する。順序は純立方 `(0,1,2,3,4)`、二重根 `(0,1,3,7,2,9)`、三単根 `(0,1,2,3)`。全基底を証明書に保持する。

## 二重根族の位置と一般同型

既存 T 固定五平面の共通Cartan方向を C とし、追加ray0=Theta23、ray4=Theta38を取る。`D=Lie(partial_b)` に対し

`DC=2 Theta43+2 U, D ray0=D ray4=−Theta43, D²C=D²ray0=D²ray4=0`。

したがって `epsilon exp(D/epsilon)(sC+t ray)` は `epsilon(sC+t ray)+D(sC+t ray)` として正則に延び、極限が `span(Theta43,U)` 全体を張る。一般元にpartial_a,c,dの3並進を加えるとLd5へ稠密。D7はT枝0の8次元成分と、Weylで同一になるT枝3/4の8次元成分に含まれる。二成分が相異なりD7は7次元なので、両者の交わりの一つの既約因子である。これらだけがD7を含むとまでは主張しない。

標本のLd係数 `(1,2,3,4,5)` は全接13、G軌道6、族＋軌道微分7、共通定数因子は正確にpartial_b、Euler support次元8。GaussianにもC11にも含まれないが、新しい全Poisson成分ではない。

一般同型は `partial_b wedge(h+rho z)` に正規化でき、rhoが一致するとき、かつそのときに限りG同型。並進による定数消去の例外は `rho=−3/5,1/5,3/5`。h係数が零の層もこの一般normal formの範囲外である。これら特殊層の全軌道は未分類。

## C11の一般同型：四つの有理不変量

L10の座標を `(A,B,D,C,E,F,G,H,I,J)=(z46,...,z55)` とし、

`Delta=BC−A², Xi=BE−AF−CD`。

開 `B Delta Xi != 0` のG飽和では、正確に一つのnormal form

`Theta47+kappa Theta49+Theta50+eta_H Theta53+eta_I Theta54+eta_J Theta55`, `kappa != 0`

を持つ。**G同型 iff 四つの値(kappa,eta_H,eta_I,eta_J)が一致**。平方根の残余による有限同一視はない。

有理不変量を計算する手順は次の通り。

1. `s=A/B, C1=Delta/B, E1=E−sF−s²D, F1=F+2sD, H1=H−sI, J1=J−2sH+s²I`。
2. `rb=(F1−G)/(2B), rc=−D/B, rd=−(F1+G)/(2C1)`。e作用とこの3並進でA=D=F=G=0となる。
3. `E2=Xi/B`, `H2=H1−DG/B+rd E2`, `I2=I−D²/B−(F1+G)²/(4C1)`, `J2=J1−(F1−G)²/(4B)−2DE1/B+C1D²/B²`。
4. 不変量は `kappa=Delta/B⁴`, `eta_H=B⁴ H2/E2²`, `eta_I=B⁵ I2/E2²`, `eta_J=B³ J2/E2²`。

hトーラスのパラメータtでt²=B、一様拡大のパラメータrでr=t^(−5) E2とすればB=E=1。平方根の二つの選択の差はt=r=−1で、chart上では恒等変換となる。正規形間で許されるユニポテントと並進は全て零なので一意性が従う。

有効なトーラス正規化そのものは chart 上で `(a,b,c,d) -> (E2*a/B,E2*b/B²,E2*c/B³,E2*d/B⁴)` と有理的に書ける。

不変量の全6 Lie方向に対する24恒等式、指数作用による正規化式、有理標本を検算した。正規形のPlücker式 `z46 z51−z47 z50+z48 z49` は−1なので全Gaussian外。

追加のスカラー作用lambdaでは4不変量の重みは `(-2,3,4,2)`。これはG同型とG×Gm同型を区別するための式である。B=0、Delta=0、Xi=0の全特殊軌道は未分類。

## 残る幾何的障害

『Gaussianでない全rank2構造は共通定数因子を持つ』は偽。反例 `h wedge z` はPoisson・rank2、Euler support次元8、共通定数因子0で、既存T固定成分のCartan境界にある。`e wedge h` や `e wedge z` も同様である。

定数因子のない場合も [階数二被約全分類](fourfold_rank_two_classification.md) で決定した。h∧zの飽和B7はrank4成分の境界であり、別に二つの新七次元一般rank2全成分が存在する。全rank≤2台の成分と、一般rank2である全Poisson成分を区別する。D7は両者の違いを示す具体的な境界族となる。

## 再現

```bash
python scripts/verify_fourfold_rank_two_geometry.py
```

証明書は `certificates/fourfold_rank_two_geometry.json`。既存のPython依存のみを用い、Singularは不要。全因子fiberの基底・Jacobi・根基消去、D7の退化、C11の全正規化と一般不変量、共通因子説の反例を再計算して照合する。
