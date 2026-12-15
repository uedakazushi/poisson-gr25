# E₅ を含む十五次元成分と階数二の十四次元成分

2026-12-15 / v0.76

[二つの定理と証明](../papers/sections/fivefold-nonvertical-e5.tex) で、五様体の全 Poisson スキームに次の相異なる二成分を得た。$G$ は自己同型群、$H$ はさらに非零倍率を許す群である。

| 成分 | 次元 | 一般階数 | 一般長 | 通常の定数交叉 |
| --- | ---: | ---: | ---: | --- |
| $C^{\mathsf E_5}_{15}$ | 15 | 4 | 1 | 全 $W_0$ |
| $C^{\mathsf B}_{14}$ | 14 | 2 | 2 | 階数二以下の七次元錐 |

第一の成分は [垂直条件下の E₅](fivefold_omega8_transverse.md) を含む唯一の全成分である。標本をアフィン平面 $Q(u,v)=P+uE_{32}+vE_{109}$ の $v=0,\ u\ne0$ へ明示的に移した。平面の非零対で $G,H$ の同型条件はともに $[u:v]$ の一致である。全安定化群は $G$ で $\mathbb G_a\times\mu_2$、$H$ で $(\mathbb G_a\rtimes\mathbb G_m)\times\mu_2$。両軌道とも十四次元で、原点 $P$ の軌道は十三次元である。この同型条件を平面の飽和の外へ拡張していない。

第二の成分は $P$ を通る有理曲線 $B(t)$ の飽和閉包である。全点で階数二以下となり、[Gaussian 成分](fivefold_constant_core.md) と同じ定数錐を含む。二十一の次元を持つ Gaussian 成分とは異なる。$q_*,Q_{000}$ は階数四なのでこの第二の成分には属さない。

## 原点の全完成環

$P$ の全 Jacobi 微分の階数は109である。十三の軌道方向のほかに、平面の二方向と $B'(0)$、曲線上の追加の Jacobi 核 $R(t)$ の値 $R(0)$ が残る。$[B,B]=[B,R]=0$ から $s^2=0$ で $B(t)+sR(t)$ が実際に積分できる。平面との和集合に全二次障害の独立性を合わせると

$$
 \mathbb C[[z_1,\ldots,z_{13},u,v,s,t]]/(us,ut,vs,vt,s^2)
$$

を得る。二つの極小素 $(s,t)$ と $(u,v,s)$ は相異なる次元を持ち、後者での長さは二である。

[検証器](../scripts/verify_fivefold_nonvertical_e5.py) は二族の Jacobi、曲線の全 Pfaffian、微分と五つの二次障害、作用と標本の引戻しを計算する。非零小行列式を含む [証明書](../certificates/fivefold_nonvertical_e5.json) との照合はリポジトリ直下で行う。

    python scripts/verify_fivefold_nonvertical_e5.py
