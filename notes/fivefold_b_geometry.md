# 階数二の曲面と第五の E 平面の双有理同型と葉

2026-12-15 / v0.77

[証明の正本](../papers/sections/fivefold-b-geometry.tex) は、[階数二の曲面](../papers/sections/fivefold-b-orbits.tex) と [第五の E 平面](fivefold_nonvertical_e5.md) の全表示点について、関数体と五様体上の全てのシンプレクティック葉を扱う。これらの族を飽和した後の閉包に現れる別の軌道には、個別の証明が必要である。

## 階数二の曲面

$[\alpha A(p,q)+\beta D(p,q)]$ に対し $L=p-16q,\ M=3p+32q$ と置く。$B(t)$ は $[p:q]=[t:1]$ に対応する。両端点と、係数 $\alpha,\beta$ の一方が零の場合も含む。

適切な双有理座標 $(s,x,y,z_1,z_2)$ では、非零基本括弧は $\{s,x\}=Lx,\ \{s,y\}=My$ に限られる。$L\ne0$ では $(s/(Lx),x)$ が有理 Darboux 対で、$M\ne0$ でも同様である。

| 条件 | 全有理中心 | 双有理 Poisson 同型 |
| --- | --- | --- |
| $[L:M]=[m:n]$ が有理、$m,n$ が互いに素な整数 | $\mathbb C(z_1,z_2,x^ny^{-m})$ | 全て同じ中心三変数と Darboux 一対の積 |
| $[L:M]$ が非有理 | $\mathbb C(z_1,z_2)$ | $[L:M]$ の $\mathrm{GL}_2(\mathbb Z)$ 軌道の一致が必要十分 |

後者の必要性は中心上の相対閉形式 $M\,dx/x-L\,dy/y$ の素因子に沿う留数で示した。大域の $G,H$ 同型条件は $\alpha,\beta$ の零・非零も区別する。

任意の点で、二つの行列 $X,T$ の作用ベクトルが従属なら点葉である。独立なら葉は $\exp(\mathbb C X)\exp(\mathbb C T)$ の軌道である。後者の対角群をその Zariski 閉包に替えた代数群の軌道次元は二または三であり、二なら葉自体がその軌道に一致する。三なら葉はその中に Zariski 稠密になる。

## 第五の E 平面

原点は $B(0)$ である。非零対 $(u,v)$ では $d'=d-b^2/2,\ e'=e-bc,\ z=vd'+auc$ とし、$f=c/v$ または $v=0$ の場合 $f=-d'/(au)$ とする。$y=b-4fe',\ s=a/z$ と置くと、

- 全有理中心は $\mathbb C(z^5/a^4)$ である。
- $(y/(4s),s)$ と $(f,e')$ は中心上の関数体を生成する相互に可換な Darboux 二対であり、非零対の全てが双有理 Poisson 同型である。
- 射影境界を含む全ての葉は滑らかな局所閉代数部分多様体である。任意の点の葉は、四次元可解群の作用と安定化 Lie 代数の消去空間から、[原稿の原始関数による条件](../papers/sections/fivefold-b-geometry.tex) で判定できる。二重被覆が分裂する場合は単位元を含む側だけを使う。

[検証器](../scripts/verify_fivefold_b_geometry.py) は全チャート係数、座標変換、単項式の指数行列、Darboux 対、群上の原始関数と微分恒等式を再計算し、[証明書](../certificates/fivefold_b_geometry.json) と照合する。

    python scripts/verify_fivefold_b_geometry.py
