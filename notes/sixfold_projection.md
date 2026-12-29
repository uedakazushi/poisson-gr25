# 射影と階数一方向から生じる二十九次元成分

2026-12-30 / v0.107

$\operatorname{Gr}(2,E)$ で $\dim E=5$ とする。階数一の冪零行列 $N$ の射影類は旗 $\mathbb C v\subset H\subset E$ と同値である。対応する作用場 $\delta$ に対し

$$
                    \delta\wedge\Pi=0,\qquad [\delta,\Pi]=0
$$

を課す。この二つの一次条件だけで Jacobi 恒等式が従う。**旗を動かした像は零錐内の二十九次元の全既約成分** $C^{\mathrm{pr}}_{29}$ である。

- [成分性と全点の表示](../papers/sections/sixfold-projection.tex) では、$\delta$ に沿う有理商を $\operatorname{Gr}(2,E/\mathbb C v)$ 上の行列式直線の全空間で表す。商のベクトル場は底の射影変換、ファイバーの倍率と平行移動で尽きる。この二十二次元空間を七次元の旗多様体上で動かす。一般点ではシンプレクティック葉の接平面の唯一の階数一方向から旗を復元できる。
- 一般点は全スキームの正則点で、混合、一般階数二である。全安定化群と直線安定化群はいずれも $\exp(\mathbb C N)$ である。一般の構造に対する Poisson 超平面切断は、滑らかなもの一つと特異なもの六つで尽きる。
- [五様体からの延長](../papers/sections/sixfold-cut-projection.tex) では、滑らかな切断への制限は [十九次元成分](fivefold_projection.md) を支配する。制限を固定した一般の全延長スキームは一本のアフィン直線で、切断を忘れても各点は互いに同値ではない。
- 行列式直線の構成は $\operatorname{Gr}(2,N)$ にも適用できる。全接次元による成分性と表示の尽性は $N=5$ で証明した。

[検証器](../scripts/verify_sixfold_cut_projection.py) は有理数体上で全252方向の Jacobi 微分の階数223、軌道次元23と倍率を含む軌道次元24を検算する。

~~~sh
python3 scripts/verify_sixfold_cut_projection.py
~~~
