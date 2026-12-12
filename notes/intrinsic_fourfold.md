# 次数5 del Pezzo四様体の内在的Poisson分類

2026-12-12 / v0.61

## 現在の到達点

内在的な全56変数のJacobi idealは128個の独立二次式で生成される。全成分はBorel固定点q_Bを含む。[全被約成分](fourfold_full_classification.md) は**正確33個**（16,11,10,9×3,8×14,7×13）であり、一般rank2は正確四つ、rank4は正確29個である。本ノートは全方程式、Gaussianとトーラス固定由来の四成分を扱う。全被覆は [Gaussian三次fiber](fourfold_gaussian_cubic_fibers.md)、[非Gaussian三次境界](fourfold_cubic_boundary.md)、全二次補正、[R1全族](fourfold_R1_membership.md)、[アフィン全帰属](fourfold_affine_membership.md) へ進む。C3_9の [一般局所環](fourfold_cubic_nine_local.md) は決定済みであり、[C10との指定交点](fourfold_cubic_nine_intersection.md) は局所次元10・開上の被約交叉H軌道8となる。[U9の二交叉](fourfold_intersection_thickness.md) の通常交叉と全通過成分は決定済み。r=0 の全非被約準素構造と U9 外の境界・特殊軌道が残る。

証明の正本は `papers/sections/intrinsic-fourfold.tex`。主ラベルは `thm:intrinsic-fourfold-capture`、`thm:intrinsic-fourfold-gaussian-component`、`thm:intrinsic-fourfold-torus`、`thm:intrinsic-fourfold-eight-components`、`cor:intrinsic-fourfold-generic-moduli`、`prop:intrinsic-fourfold-full-equations`、`prop:intrinsic-fourfold-local-data`。

## 全方程式を再開する座標

`Y=Z(p03+p14,p13+p24)` とする。`p34=1` の開chartは、列空間の行を

`(a,b), (b,c), (c,d), (1,0), (0,1)`

とするHankel行列の A4 である。Plücker一次式の商の基底は

`(p01,p02,p04,p12,p14,p23,p24,p34)`

`=(ac−b², ad−bc, a, bd−c², b, −d, c, 1)`。

これら八切断の辞書順の全三外積をEuler写像で56 bivectorにする。体積形式ν=da∧db∧dc∧ddに関し

`i_(Gamma(f∧g∧h)) ν = f dg∧dh+g dh∧df+h df∧dg`

を用いる。内在的JacobiはこのA4上で直接計算する。ambient Euler liftにJacobiを課して得られる、より強い条件へ置き換えない。

全Jacobi係数行は324、行階数128。全二次式は検証器から再生成し、巨大なGröbner基底や一時出力は追跡しない。

## 全成分の正確二点捕捉

四つの行列 `E03, E13+E04, E23+E14, E24` が大域加法群を作り、上のchartで全平行移動となる。従ってGa4不変bivectorは全定数bivector、正確6次元。SL2 raising fieldは `3b∂a+2c∂b+d∂c`。これも消す二つのbivectorは

`q_A=3∂a∧∂d−∂b∧∂c`、`q_B=∂a∧∂b`。

二つの対角群の指標が異なるので、全projective Borel固定部分は正確二点。連結可解群を各成分のprojectivizationへ作用させ、Borel固定点定理を用いる。全成分が二点のいずれかに現れるため、未発見の成分を無制限に探索する必要はなく、全局所minimal primesへ帰着する。さらに [全有限模型](fourfold_rank_two_local.md) では全成分のq_B一点捕捉を証明し、現在の主入口としている。

| 点 | Euler基底（0始まり） | rank | G_Y軌道次元 | 全接次元 | 全二次障害の独立式数 |
| --- | --- | ---: | ---: | ---: | ---: |
| q_A | Theta44+3Theta54 | 4 | 1 | 24 | 14 |
| q_B | Theta55 | 2 | 2 | 33 | 61 |

二点の数を成分数と同一視しない。両点を含む一つの成分や、一点を通る複数成分の可能性を保持する。

## トーラス固定五平面と四つの八次元成分

全T固定部分のEuler添字は `[14,15,23,31,38]`。この順の係数を `(u0,u1,u2,u3,u4)` とすると、全Jacobi idealは

```
(4u0+u3)(u1-u4)
u2(2u0+u4)
(2u0+u1)(u3-2u4)
u2(u1-u4)
u2(u3-2u4)
```

で生成される。共通Cartan方向 `K=(1,-2,0,-4,-2)=-(3/10) h_Y∧z_Y` を除き、
`s=u0`、`(b,c,d,e)=(u1+2u0,u2,u3+4u0,u4+2u0)` と置くと、idealは

`(bc,cd,ce,d(b-e),2be-de)`

となる。その正確な分解は五直線

```
r0=(0,1,0,0), r1=(1,0,2,1), r2=(0,0,1,0),
r3=(1,0,0,0), r4=(0,0,0,1)
```

の被約和。Gröbner基底6本、Hilbert級数 `(1+3h+h²)/(1-h)`、次数1/2の五点評価rank4/5と全点で非零の一次式 `b+2c+3d+4e` からideal一致を証明する。sを加えた全固定schemeは共通A1で交わる五A2、Cohen–MacaulayでHilbert級数 `(1+3h+h²)/(1-h)²`。

五平面内の検証点の元のu座標は順に

```
(1,-2,2,-4,-2), (1,2,0,4,2), (1,-2,0,3,-2),
(1,3,0,-4,-2), (1,-2,0,-4,3).
```

全五点で `(全接次元,G軌道次元,族+軌道の微分rank)=(8,6,8)`。chart点 `(a,b,c,d)=(1,2,3,4)` でrank4。従って各飽和閉包は全スキームの8次元成分となる。

Weyl反射は元のu座標で `(-u0,-u4,-u2,-u3,-u1)`、五平面の置換は `[0,1,2,4,3]`。一般安定化群の単位成分は最大トーラスTであり、Ga4に零T重みがないので `N_G(T)/T=W(A1)`。異なるWeyl軌道の飽和が同一成分なら良い飽和像が交わり、その同型はTを正規化して異なるWeyl軌道を結ぶ矛盾となる。よって正確に四つの相異なる8次元成分が得られる。Gaussian16とは一般rankで区別する。

同じ正規化群の論証は一般構造の同型判定も与える。`sK+tR_i` と書けば i=0,1,2 では `(s,t)~(-s,-t)`、i=3を四番目の成分の代表に選べば一般パラメータは一意。i=4との対応は両パラメータの符号反転である。従って四成分の一般G同型類は各々2パラメータ。全5×5反射行列も証明書に保存した。

## Gaussian成分と局所上界

八基底に対して行列

`[[1,0,0,1,2,3,4,5], [0,1,0,2,3,5,7,11], [0,0,1,3,5,7,11,13]]`

の3×3 minorsをEuler係数とする。全Jacobi線形化のrank40、接次元16。可分解三外積全体は16次元のPoisson錐であるから、この標本で全schemeはregular16で、錐自体が一既約成分となる。これはGaussian族の存在だけでなく、全方向での成分性の証明である。

q_Aの14二次障害は全接24変数のうち定数bivector六方向を含まない。90項のidealのSingularによるGröbner基底は291本、零点次元18なので、全局所次元は≤18。従ってGaussian成分の外にあるq_Aを通る成分は少なくとも一つ存在し、その次元は18以下である。この二次障害の計算自体は高次idealの分解や全成分の正確次元を決めない。別途、一般rank4の全成分として10次元一つ、9次元二つ、8次元十二個、7次元七個を認証している。q_Bの61二次障害も全接33方向で構成し、証明書へ保持する。

## 次の一手

全成分と [q_B一点の全31変数有限模型](fourfold_rank_two_local.md) の105式の極小素は一対一に対応し、Gaussian14枝も素グラフとして明示済みである。[階数二被約尽性](fourfold_rank_two_classification.md) と [四次開の被約尽性](fourfold_quartic_nonzero.md) は完了した。一般rank4の既知22成分以外があるかを、三次最高項の特殊層、Θ7のR1、アフィン23部分の全成分帰属から調べる。全Pfaffian非零部分を覆う [全22変数模型](fourfold_rank_four_local.md) も保持する。以下のq_Aの情報は補助的に使う。

1. q_Aの全24接方向と32像方向を使い、全formal idealを求める。定数bivectorの六方向は重み零なので保持する。二次障害の根基分解だけで終了しない。このノートと開軌道ノートで扱う六つの8次元成分の境界・交点を調べる。新二成分は実際の多項式族でq_Aを含む。
2. q_Bでは全33接方向と23像方向を保持し、Gaussian成分の局所枝を特定した上で、残る全枝を調べる。
3. 中心トーラスのW4重みは `−10^6, −5^16, 0^21, 5^12, 10^1`。固定点の指標を補正すると全非負となる。重み順の像変数消去、零重みの定数Poisson族、SL2表現を併用する。
4. 一般階数4の族を構成し、q_Aの上界18を達成するか確認する。rank4定数bivectorだけの6次元族や、接次元24を全成分の次元と呼ばない。

## 再現と確実性

```bash
python3 scripts/verify_intrinsic_fourfold.py --singular Singular
```

再生成時だけ `--write-certificate` を付ける。SymPy・python-flintとSingularを使う。通常モードも全式・線形包・二次障害・Gaussian標本・トーラス固定ideal・Weyl作用・四つの8次元成分・次元上界を再計算する。証明書のハッシュだけの比較ではない。

二点捕捉は開加法群軌道・連結可解群・Borel固定点定理による幾何的証明。成分性は実際の16次元族と全接16の一致。本文に証明を記載し厳密計算を実施したが、形式証明器・外部査読・包括的な新規性確認は未実施。
