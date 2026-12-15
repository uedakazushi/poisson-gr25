# Ω₈ の四つの十四次元正則開軌道

2026-12-15 / v0.75

[十六曲面](fivefold_omega8_surfaces.md) のうち次の四つで、$\kappa=2,\ q=1$ として復元した双ベクトル $\pi$ を使う。$G$ は自己同型群、$H$ はさらに非零倍率を許す群である。

| 曲面 | 自由変数 | $\dim G\pi$ | $\dim H\pi$ | 評価階数 | 全 Jacobi 微分階数 |
| --- | --- | ---: | ---: | ---: | ---: |
| Z₆ | $B=3,s=2$ | 14 | 14 | 8 | 112 |
| P₂ | $n=3,t=2$ | 13 | 14 | 8 | 112 |
| E₂ | $B=3,s=2$ | 14 | 14 | 8 | 112 |
| E₄ | $n=3,t=2$ | 14 | 14 | 8 | 112 |

全接次元 $126-112=14$ が軌道次元に等しいので、各点は全スキームの正則点である。[降下](fivefold_omega8_descent.md) で区別した四つの十四次元閉集合がそれぞれこの軌道の閉包であり、全 Poisson 既約成分になる。P₂ の開軌道では同一の $H$ 軌道内に一次元分の $G$ 軌道がある。

[証明](../papers/sections/fivefold-omega8-samples.tex) と [検証器](../scripts/verify_fivefold_omega8_samples.py) を参照。全自己括弧と二つの Pfaffian の消滅、表の各階数を有理数上で再計算し、非零小行列式を含む [証明書](../certificates/fivefold_omega8_samples.json) と照合する。

    python scripts/verify_fivefold_omega8_samples.py
