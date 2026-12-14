# 第三 pencil の特殊評価ファイバーで他成分と共有できる次元

2026-12-14 / v0.72

[主原稿の命題](../papers/sections/fivefold-qstar-l-divisors.tex) は、$q_*$ を通る十六次元以下の各被約大域成分 $C$ について

$$
\dim(B(C)\cap B(C^q_{17}))\le 4,\qquad
\dim(F(C)\cap F(C^q_{17}))\le 7
$$

を与える。従って $F(C)$ の八次元の既約成分は、どれも第三 pencil 由来の $C^q_{17}$ に含まれない。$C$ の評価像に仮定は要らない。

[軌道微分の階数公式](../papers/sections/fivefold-qstar-extreme-rank.tex) を交叉に適用すると、正模型で五次元以上を共有するには $\operatorname{rank}D\le 1$ が必要である。[四つの六次元成分](fivefold_qstar_p113_graph.md) 上でこの条件を満たす各因子に、全 Poisson 環が正則十七次元となる点が存在する。$L_-$ の $x_{17}\ne 0$ と交わる因子には $v=0,\ r=d=e=b=t=1$ の点を用いる。これらの標本での正則性から、因子全体の共有を排除できる。正模型の四次元以下の部分集合での共有には、この命題からは制約が出ない。

## 再現

```sh
OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_l_divisors.py
```

[検証器](../scripts/verify_fivefold_qstar_l_divisors.py) は $L_1,L_2,L_-$ に制限した $D$ の二次小行列式を取り、[既存のグラフ証明書](../certificates/fivefold_qstar_p113_graph.json) から上の標本の Euler 係数を得る。法座標を引いた補正が指定の八十四方向に入り、重み二以上であること、全 Jacobi 恒等式、全百二十六方向での微分階数百九を有理数上で確かめる。[証明書](../certificates/fivefold_qstar_l_divisors.json) にこの補正と非零小行列式を記録した。$L_+$ への移行には原稿で群作用を用いる。
