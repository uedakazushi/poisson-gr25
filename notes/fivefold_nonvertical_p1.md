# 五様体の等方型二成分と垂直因子 P₁ での交叉

2026-12-15 / v0.76

[定理と証明](../papers/sections/fivefold-nonvertical-p1.tex) で、[十六曲面](fivefold_omega8_surfaces.md) の一つ $\mathsf P_1$ から得る十四次元閉集合 $C(\mathsf P_1)$ を含む全 Poisson 既約成分を $C^{P,1}_{15},C^{P,2}_{15}$ の二つに確定した。いずれも一般に正則で、通常の定数交叉は $W_0$ 全体である。ここでの $\mathsf P_1$ は $\Omega_8$ の一般評価の切片上の曲面であり、[別の境界点 P1](fivefold_p1_complete_local.md) と記号の使用箇所を区別する。

## 交叉と全完成環

第一曲線 $R_1$ は [既知の二次曲線](fivefold_omega8_transverse.md) をパラメータ依存の自己同型で移したもの、第二曲線 $R_2$ はその原点で見つけたもう一つの接直線を積分した有理曲線である。$p=R_1(0)=R_2(0)$ は $C(\mathsf P_1)$ の開 $H$ 軌道上にある。

- $w=1$ で両者の全接次元が15、$H$ 軌道と曲線微分を合わせた階数も15、評価微分の階数は10である。
- $p$ で全接次元は16、$H$ 軌道次元は14。両曲線の接線は軌道を法として独立である。両微分の括弧は全 Jacobi 微分の像の外にあるので、二軸での消滅と合わせて全完成環は $\mathbb C[[s_1,\dots,s_{14},x,y]]/(xy)$ となる。
- 一般安定化群の単位成分は二次元加法群。行列単位 $e_{ij}$ を用いた二生成元は $e_{04}+e_{13},e_{23}$ で、[平方零行列の等方性](fivefold_ef_geometry.md) は零である。同じ等方型で既知の F は [定数交叉が十次超曲面](fivefold_ef_constants.md) なので両者と異なる。

## 一般点の同型判定

$G$ は全自己同型群、$H=G\times\mathbb G_m$ は非零倍率を含む。全正規化群を調べると、第115 Euler 係数の零・非零が二曲線を一般点で区別する。各曲線の一般点で $\sigma g^*R_i(w)=R_i(W)$ を満たす $g\in G$ が存在する条件は次の通りである。

| 曲線 | $(W,\sigma)$ | 一般の $G,H$ 全安定化群 |
| --- | --- | --- |
| 第一 | $(w,1)$ | $\mathbb G_a^2\times\boldsymbol\mu_2$ |
| 第二 | $(w,1)$ または $(36/w,6/w)$ | $\mathbb G_a^2\times\boldsymbol\mu_2$ |

この判定を特殊値や飽和閉包の全境界には拡張しない。

[検証器](../scripts/verify_fivefold_nonvertical_p1.py) は曲線の全 Euler 係数、自己括弧、各微分と二次障害、正規化群の作用とパラメータ変換を検査し、[証明書](../certificates/fivefold_nonvertical_p1.json) と照合する。

    python scripts/verify_fivefold_nonvertical_p1.py
