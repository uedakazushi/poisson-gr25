# 第20固定平面の割線型の全解と一般同型類

2026-12-30 / v0.104

[有限射](fivefold_fixed_001_finite.md) の記号で $B\ne0$、$\mathfrak z_\sigma$ が $\langle b,d\rangle$ に共役な点は、全て同じ十六次元成分 $C^{\mathrm{sec}}_{16}$ に入り、この型の $G$ 飽和が成分に稠密である。
[証明と表示式](../papers/sections/fivefold-fixed-001-secant.tex) は階数一の二直線を固定して同時不変部分を取り、水平射影の持上げを一つの二次行列式に帰着する。標本だけの非共役には依存しない。

- 一般 Poisson 階数は四、一般点は全スキームの正則点である。通常の定数交叉は全 $W_0$。一般の $G,H$ 軌道次元は $12,13$、両安定化群は $\mathbb G_m\times\mathbb G_a^2$。
- 表示の $\alpha\beta U\ne0$ で上記の軌道次元を持つ開集合では $G$ 同型は $g/\alpha,l/\beta,\alpha\beta/t^2,U/t^2$ の一致、$H$ 同型は初めの三量の一致に同値である。ここで $U=u+4tp/\alpha$。境界の全同型類までは扱っていない。
- 第20固定平面で極大トーラスの指標が自明な一般点を持つ未知成分について、残る水平安定化代数の候補は一次元の二型と二次元の接線型である。

## 再現

~~~sh
python scripts/verify_fivefold_fixed_001_secant.py
~~~

[検証器](../scripts/verify_fivefold_fixed_001_secant.py) は二つの Lie 作用の核、必要な二次式の所属、残る全式の代入を有理数体上で確認する。標本 $(\alpha,\beta,p,q,t,u,g,l)=(1,2,3,6,1,0,5,7)$ では全126列の Jacobi 微分、$G,H$ 作用、表示と $G$ の像、チャート評価の階数が $110,12,13,16,10$ となる。
