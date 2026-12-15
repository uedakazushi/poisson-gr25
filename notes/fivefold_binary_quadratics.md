# 第零行で四次二元形式が消える場合

2026-12-15 / v0.80

[根部分群のあるウェイト直線](fivefold_projective_roots.md) の第零行で、四次形式が零の部分を調べた。残る形式を順に三つの二次形式 $A,B,C$ と二つの定数 $s,t$ とする。[原稿](../papers/sections/fivefold-binary-quadratics.tex) では全 Jacobi 式の線形包に $(A-B)(A-2B+C)$ の五係数が入ることを使い、次の表を得た。$\Delta$ は二次形式の判別式で、$B\wedge C=0$ は二つの係数ベクトルが一次従属という条件である。

| 条件 | 次元 | 一般長 |
|---|---:|---:|
| $A=B,\ B\wedge C=0,\ s=t=0$ | 4 | 1 |
| $A=2B-C,\ B\wedge C=0,\ s=t,\ \Delta(B-C)=4t^2$ | 4 | 1 |
| $A=B=C=t=0$ | 1 | 1 |
| $A=B=C=s+t=0$ | 1 | 5 |

一般長はこの線形切断内で測った。最後の直線に横断する三変数の二次障害は五次元を張り、商の Hilbert 関数は $(1,3,1)$ となる。

非零の二次形式は全て同じ二次形式に比例する。共通因子を $X^2$ または $XY$ に移せば、それぞれウェイト $(2,0,0)$ または $(1,1,0)$ だけになる。定数が非零の場合には $X^2$ は生じない。従って全非零点で $\tau=3$ である。各ウェイトについて第一、第二行の同型類は一点を共有する二本の射影直線をなし、第三、第四行がさらに一点ずつを与える。全ての $G$ 飽和閉包の次元は十四以下で、[固定部分の尽性](fivefold_torus_exhaustion.md) から全 Poisson 既約成分になるものはない。

[検証器](../scripts/verify_fivefold_binary_quadratics.py) は元の二元形式基底と Jacobi 式を再計算し、各分岐での線形包の一致、一般長の計算と同型判定を [証明書](../certificates/fivefold_binary_quadratics.json) に照合する。

    python scripts/verify_fivefold_binary_quadratics.py
