# q30 を通る第二の26次元成分と固定部分の全局所環

2026-12-15 / v0.101

[主原稿の定理と証明](../papers/sections/sixfold_q30_new_component.tex) により、
六様体の全 Poisson スキームに新たな成分 \(C_{26,*}\) を構成した。
[相異なる既約成分の下界は189](topics/sixfold.md)、混合94変数問題の最小素 ideal は少なくとも187個である。

## q30 での分離

[先の33成分で q30 を通るもの](sixfold_q30_candidates.md) は
\(C=C_{26,\mathbb G_a^3}\) だけである。一般安定化 Lie 代数
\(\mathfrak a_0=\langle E_{15},E_{25},E_{34}\rangle\) が
\(\mathfrak a_*=\langle E_{15},E_{25},14E_{14}+25E_{35}\rangle\)
へ退化したとき、固定24次元部分空間の極限を使って \(C\) の正則性を示した。

今回、\(\mathfrak a_*\) の全固定40次元空間から、三つの法方向
\(M_0,M_1,M_2\) に沿う族をさらに一変数の二次式で延長した。
全四パラメータの Jacobi 恒等式、軌道と族の接階数26、
標本での全 Jacobi 階数下界226から、飽和閉包 \(C_{26,*}\) の成分性が従う。
一般点で全 Poisson スキームは正則、Poisson 階数6、G 軌道21次元、H 軌道22次元。
二成分とも一般の安定化代数の総像・共通核次元は (3,3) だが、
\(\mathfrak a_0\) の階数1の射影軌跡には孤立点があり、\(\mathfrak a_*\) にはない。

q30 では両被約成分が正則で、最初の三法方向に加わる接方向の
\((x_3,x_4)\) 成分はそれぞれ \((-1,1)\) と \((279,1)\) に比例する。
この点の近傍で通常のスキーム交叉は正則25次元の共通因子
\[
 D=\overline{H\cdot(q_{30}+\langle M_0,M_1,M_2\rangle)}
\]
である。交換子の零点との交叉もそれぞれ \(D\) となる。

## 固定部分の厚み

\(U_*=1+\mathfrak a_*\) とすると、固定部分の全完成局所環は
\[
 \widehat{\mathcal O}_{\operatorname{Pois}(X)^{U_*},q_{30}}
 =\mathbb C[[s_1,\ldots,s_{14},t,v]]/(tv,v^2)
\]
と同型。全族を与える二次式に加え、\(t=0\) 上の一次変形を明示して
ideal の一方の包含を得る。全固定40方向での Jacobi 微分の階数24、
二次障害二列を加えた階数26と中山の補題で逆包含も得る。
安定化代数が \(\mathfrak a_*\) に共役な被約軌跡は q30 の近傍で \(C_{26,*}\) に一致する。

[全 Poisson 局所環](sixfold_q30_dimension.md) は非 Cohen–Macaulay である。
固定部分の平方零元から全局所環の非被約性は結論しない。
二成分の被約和集合の完成局所環は
\(\mathbb C[[s_1,\ldots,s_{25},a,b]]/(ab)\) で、接次元27は全環の30より小さい。
[第三の通過成分](sixfold_ga3_three_points.md) も D 全体を含むことを証明した。
別の安定化型を持つ未知の枝、全局所環の準素構造、混合全成分の尽性は未決である。

## 再現

    python3 scripts/verify_sixfold_q30_new_component.py

[検証器](../scripts/verify_sixfold_q30_new_component.py) が
[証明書](../certificates/sixfold_q30_new_component.json) と照合する。
標数65521を使うのは全 Jacobi 微分の非零小行列式による階数下界だけである。
