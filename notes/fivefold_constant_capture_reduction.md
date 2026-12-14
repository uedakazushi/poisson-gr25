# 定数捕捉閉集合 A* の正規化と導手

2026-12-14 / v0.67

全定数点の q* 捕捉条件 A*∩D(ΔK) は [全定数捕捉](../papers/sections/fivefold-qstar-capture.tex) に従う。
[一般階数四の十四次元成分](fivefold_a3b_component.md) の通常定数交叉 V(Δ) はこの捕捉条件を満たす点を持たない。q* の局所環だけで全ての一般階数四の成分を検出することはできない。
本ノートは閉集合 A* の正確な代数構造を記す。A* の二枝と、[捕捉可能な定数点での全 Poisson 完成環の十八次元形式枝](fivefold_constant_boundary.md) は別の対象である。後者は Ω₈ 上では二つ、Ω₈ の外では一つとなる。
証明の正本は [捕捉閉集合の原稿](../papers/sections/fivefold-constant-capture-reduction.tex)
（`thm:fivefold-capture-normalization-conductor`、`prop:fivefold-capture-qstar-local-ring`）。

## 1. 素idealと正規化

M の列を二元二次形式 q_i=a_i ξ²+b_i ξη+c_i η² と読む。独立な垂直係数 J を最後に加える。
A* の素idealは det M と adj(M) C adj(M)^t の上三角六成分で生成される。
C は反対角の二隅が 1/2、中心が −1 の対称行列。三つの対の resultant と det M だけについては、依然として ideal 生成を主張しない。

共通因子を q_i=(sξ+tη)(u_iξ+v_iη) と取り、d_i=sv_i−tu_i を加えると正規化を得る。
その表示は 2×6 行列

\[
\begin{pmatrix}
a_0&(b_0+d_0)/2&a_1&(b_1+d_1)/2&a_2&(b_2+d_2)/2\\
(b_0-d_0)/2&c_0&(b_1-d_1)/2&c_1&(b_2-d_2)/2&c_2
\end{pmatrix}
\]

の全二次小行列式。従って正規化は Segre(P1×P5) のアフィン錐 × A1_J。
追加元の積は d_i d_j=b_i b_j−2(a_i c_j+a_j c_i) であり、加群として 1,d_0,d_1,d_2 で生成される。
これは有限正規化で、共通根を併記する P1 上のベクトル束（零形式上に P1 を残す）とは異なる。

## 2. 導手、特異台、局所環

導手は正確に **I2(M)** であり、元の環と正規化の双方で同じ ideal となる。
特異点集合も正確に rank M≤1。J を含めて dim6 である。
A* は dim8、次数6、Hilbert 級数は

\[
(1+2t+3t^2+3t^3-3t^4)/(1-t)^8.
\]

q* では Δ=K=1 なので捕捉開と閉包の完成環は一致し、全完成環は

\[
\mathbb C[[s_1,\ldots,s_6,x_1,x_2,y_1,y_2]]/(x_i y_j:1\le i,j\le2).
\]

被約・dim8・接10・depth7・重複度2。二つの正則八次元枝は正則六次元で交わる。
根を一つ選ぶ計算ではこの二枝の一方しか見えない。二枝を Poisson 成分の数へ加算してはならない。
捕捉開 A*∩D(ΔK) の特異点集合は正確に六次元定数軌道 Lq* であり、捕捉可能な他の全軌道はこの開の滑らかな点からなる。

## 3. 検証と残る課題

[検証器](../scripts/verify_fivefold_constant_capture_reduction.py) と
[証明書](../certificates/fivefold_constant_capture_reduction.json) は、Segre ideal の三変数消去と七生成idealの両包含、
追加三元の積、導手二十七恒等式、Hilbert級数、半単純正規形での正確な二平面idealを有理数上で再生成する。
正規性・導手の逆包含・特異点集合・局所環の幾何・深さは本文証明による。
形式証明器は用いない。

未知 rank4 Poisson 成分の一般評価像を A*∩D(ΔK) へ到達させることは未解決。
既存の定数軌道捕捉条件と本節の正規化だけから全成分捕捉や全尽性は従わない。
