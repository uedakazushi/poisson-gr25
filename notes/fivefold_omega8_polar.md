# Ω₈ の幾何学的一般点で q または z が非零の部分

2026-12-14 / v0.74

[主原稿の命題と証明](../papers/sections/fivefold-omega8-polar.tex) では、原点評価を $P_\kappa$ に固定し、三軌道方向を除いた正模型で全 Jacobi 条件と垂直条件を課す。$q\ne0$ または $z\ne0$ と交わる四次元以上の既約成分は **四次元の $P_{\rm pol}$ 一つ** であり、鏡映 $\iota$ はこの成分を保つ。

$q=1$ に正規化すると、$P_{\rm pol}$ 上の稠密開で $e,B,t$ が自由に動き、$t\ne0$ である。特に

$$
 n=t^3+\frac{2e(2t^3+Bt-1)}{\kappa-1},\qquad
 z=nt,\qquad h=-n/2,\qquad s=-t/2.
$$

重み三までの必要条件から $c=d=u=v=0,\ f=et$ を得て、$a,y$ を消去する。$e=(\kappa-1)\varepsilon$ と書き、$\kappa$ を含まない必要式を二十六本取る。$z\varepsilon\ne0$ なら $z=nt$ かつ $H=h/n=s/t$ である。

| $q=1$ での条件 | 必要式の零点集合の次元 |
| --- | ---: |
| $z=0$ | 2 |
| $\varepsilon=0$ | 2 |
| $z\varepsilon\ne0,\ 2H+1\ne0$ | 2 |
| $z\varepsilon\ne0,\ 2H+1=0$ | 3 |

最終行で得たグラフ上で、復元した全百二十六係数から自己括弧と二つの Pfaffian の恒等的消滅を確認した。Euler 倍率を戻すと次元が一増える。表の上三行の数値は解集合の次元の上界であり、三次元以下の既約成分の有無はこの命題では扱わない。

## 再現

    OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_omega8_polar.py

[検証器](../scripts/verify_fivefold_omega8_polar.py) は [共通模型](../scripts/verify_fivefold_omega8_model.py) を再生成し、$\mathbb Q(\kappa)$ 上で重み三までの標準基底を、$\mathbb Q$ 上で表の四つの標準基底を計算する。各初期単項式イデアルに対して座標部分空間の最大次元を調べ、次元を照合する。[証明書](../certificates/fivefold_omega8_polar.json) に必要式、各行の初期単項式の極小な台、グラフのパラメータと復元像のハッシュ値を収録した。証明書では変数名 x15 が変数変換後の $\varepsilon$、第三行の x11 が $H$ を表す。
