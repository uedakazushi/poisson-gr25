# 第83平面からの変形と共通定数点を避ける十七次元成分

2026-12-15 / v0.81

第82平面の解空間と第83平面の二つの解族には横断変形がある。第83平面上で $x_3\ne0$ の部分から
$$
 R(s,t,z)=E_3+E_9+(s+t)E_{16}+sE_{24}+(s-t)E_{57}+E_{66}
             +z(E_{18}+E_{58}-2sE_{76})-z^2E_{78}
$$
を得る。[主原稿](../papers/sections/fivefold-plane-seventeen.tex) ではこの $G$ 飽和の被約閉包が十七次元の既約成分であることを証明した。一般に正則、階数四、一般軌道次元は $G$ で十四、$H$ で十五である。両安定化群の単位成分は加法群になる。

通常の定数交叉は、[相対不変式](../papers/sections/fivefold-qstar-capture.tex) を使うと
$$
 \Lambda_8=\overline{V(\mathcal K,\Psi)\cap D(\Delta)}_{\rm red}.
$$
水平二次式が非退化な開集合で標準化すると、$\mathcal K=0$ は $J=-FG$、残る六次式は $(FI-G^2)(DG-F^2)=0$ となる。二つの因子は軸交換で移り合う。従って $\Lambda_8$ は既約八次元である。$\mathcal K=1$ となる $q_*, Q_{000}$ はいずれも含まれない。[共通定数点を通る場合の尽性](fivefold_qstar_fifth.md) と両立する。共通点の完成だけではこの成分を捉えられない。

[検証器](../scripts/verify_fivefold_plane_seventeen.py) は全126方向での Jacobi 微分、軌道微分、評価、および三変数族と五つのチャート変数に関する恒等式を [証明書](../certificates/fivefold_plane_seventeen.json) と照合する。
