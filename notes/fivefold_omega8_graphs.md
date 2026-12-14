# Ω₈ 上の二つのグラフと一般ファイバーの有理性

2026-12-14 / v0.74

[命題と証明](../papers/sections/fivefold-omega8-graphs.tex) で、[第二 E 型成分](fivefold_qstar_e2_general.md) と [第三 pencil 由来の成分](fivefold_qstar_q17_general.md) の一般評価ファイバーが **K = ℂ(Ω₈) 上有理** であることを示した。Ω₈ 自身も有理なので、両大域成分は有理である。

| 族 | 大域成分 | 正模型の次元 | 一般ファイバーの次元 | 標本の全 Jacobi 微分の階数 |
| --- | --- | ---: | ---: | ---: |
| R₁ | $C^{E,2}_{16}$ | 5 | 8 | 110 |
| R₂ | $C^q_{17}$ | 6 | 9 | 109 |

## 二族の座標

[共通の正模型](../papers/sections/fivefold-omega8-model.tex) の hs ≠ 0 上で、r = s/h、N = n/h、w = u+v、a′ = a+(κ−2)(u−v)/2 と置く。両族とも

$$
\begin{aligned}
 q&=z=0,\qquad n=Nh,\quad t=Ns,\quad A=-2h/r,\quad B=Ar^3,\\
 u&=r^3v+N(r^2e-rf),\quad c=2Ne+3rv,\quad d=2Nf+3u/r,\\
 y&=-u^2+uv+2vhr^2(N+1)+s(N+1)(2Ne+(N+1)h)
\end{aligned}
$$

を満たす。R₁ は (κ−1)N = −2(e/h+f/s) と a′ = (2e+h)/r + r(2f+s) − w/2 で決まり、R₂ は N = 2 で a′ が自由である。幾何一般点のこの開集合では二つの正模型の通常交叉は正則四次元である。

## 成分の同定と有理性

κ も動かして全126方向の双ベクトルを復元すると、全 Jacobi 方程式と二つの垂直 Pfaffian が多項式として零になる。標本での H 軌道と族の微分を合わせた階数は16と17で、いずれも全接次元に達する。評価の微分はともに階数8なので、[評価像による分類](fivefold_qstar_pf_exhaustion.md) から上表の成分に一致する。

正模型では 1+r³ ≠ 0 のとき w から v を復元できる。従って R₁ は (h,s,e,f,w)、R₂ はこれに a′ を加えた双有理座標を持つ。これらの座標には評価値の線形安定化群が線形に作用する。除いた三つの加法群方向には Galois 作用と可換な線形射影を用い、一般ファイバーの有理性を K に降下させた。

## 再現

[検証器](../scripts/verify_fivefold_omega8_graphs.py) は各族の多項式表示を共通の復元式に代入し、全恒等式と標本の階数を再計算する。[証明書](../certificates/fivefold_omega8_graphs.json) にはパラメータ、全係数のハッシュ、選んだ小行列式と行列の添字を記録した。

    python scripts/verify_fivefold_omega8_graphs.py
