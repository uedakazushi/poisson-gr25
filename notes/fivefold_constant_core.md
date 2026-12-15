# 五様体の基礎十九成分の共通定数退化

2026-12-14 / v0.67

## 確定した結論と適用範囲

内在的 Poisson スキームを \(\mathcal P_5\)、全定数双ベクトルの空間を \(W_0\simeq\mathbb A^{10}\) とする。[定数層](fivefold_constant_strata.md) の正規形は

\[
Q_{\alpha,\beta,\gamma}
=\partial_a\wedge\partial_c+\alpha\partial_a\wedge\partial_d
+\partial_b\wedge\partial_d+\partial_b\wedge\partial_e
+\beta\partial_c\wedge\partial_e+\gamma\partial_d\wedge\partial_e.
\]

本ノートで扱う既存二十成分のうち、一般階数四の **十九成分全てが \(Q_{0,0,0}\) を通る**。より強く、\(L,V\) の二つの十五次元成分を除く十七成分は \(W_0\) 全体を含み、\(L,V\) の稠密 \(H\) 軌道の閉包も定数直線 \(\ell_0=\{Q_{0,0,\gamma}\}\) 全体を含む。

従って

\[
\Sigma_{13}=\overline{G\cdot W_0},\qquad
\Sigma_{11}=\overline{G\cdot\ell_0}
\]

はそれぞれ添字の次元を持つ。十七成分は \(\Sigma_{13}\)、十九成分全ては \(\Sigma_{11}\) を共通部分に持つ。

残る Gaussian 成分 \(D_5\) は一般階数二で、全点の階数が二以下なので階数四の \(Q_{0,0,0}\) を含まない。その定数部分の被約台は

\[
(D_5\cap W_0)_{\mathrm{red}}=\operatorname{Cone}\operatorname{Gr}(2,5),
\qquad \dim=7.
\]

[十八次元成分](fivefold_s_zero_component.md) と [全適合条件の上界](fivefold_compatibility_bound.md) を合わせ、

\[
18\le\dim_{Q_{0,0,0}}\mathcal P_5\le24
\]

を得る。[短根の新成分](fivefold_ab_component.md) を含む [認証済みの200成分](topics/fivefold.md) のうち、Q000を通るものは少なくとも152個、全W0を含むものは137個である。一般階数四の196成分のうち少なくとも180成分がq*を含む。非通過を確認した十三成分のうち [一成分](fivefold_a3b_component.md) は定数交叉がV(Δ)であり、Δ(q*)=1なのでq*を含まない。一般階数二のGaussian成分はq*を含まない。未知成分の全捕捉は未決である。

[E型の16次元二成分](fivefold_e_zero_constants.md) はQ000を含まず、通常の定数交叉は順にΞ6、Ω8である。[q*の17次元成分](fivefold_qstar_local.md) と [第二の18次元成分](fivefold_qstar_omega18.md) も通常の定数交叉はΩ8であり、Q000を含まない。L/V/L′の通常の定数交叉はΞ8である。[E/E′の優越評価とFの十次交叉](fivefold_ef_constants.md)・[旧S型の六次交叉](fivefold_brho_constants.md) も決定済みである。E′のQ000包含には全126係数の有理退化、L′には正fiberの原点への閉包も独立の証人となる。

全 W₀ を含む十八次元成分は [Cᶻ₁₈ だけである](fivefold_qstar_top_exhaustion.md)。実際、W₀ を含めば q* を通り、もう一つの十八次元成分の通常定数交叉は Ω₈ である。[一般の定数点](fivefold_z_general_fiber.md) では全局所次元は18、全環の重複度は33で、十八次元形式枝は Cᶻ₁₈ の完成一つとなる。Q000 では Cᶻ₁₈ の重複度は33だが、他の十八次元以上の通過成分があるかは未決である。

基礎十九成分の証明は主原稿の `thm:fivefold-constant-common-core`、`lem:fivefold-constant-evaluation-dominance`、`prop:fivefold-constant-zero-base-obstruction`。再現資産は [検証器](../scripts/verify_fivefold_constant_core.py) と [証明書](../certificates/fivefold_constant_core.json)。原稿に証明があり、全係数恒等式・非零小行列式を厳密有理数演算または \(\mathbb Q(\sqrt2)\) 上で確認した。形式証明器による検証と包括的新規性確認は行っていない。

## 評価から全定数空間を捕捉する判定

チャートの並進群 \(U=\mathbb G_a^5\) の正規化群の線形像を \(L\) とする。\(\dim L=7\) であり、\(S=\left(\begin{smallmatrix}a&b\\b&c\end{smallmatrix}\right)\)、\(r=(d,e)\) に

\[
S\longmapsto ASA^{\mathsf t},\qquad
r\longmapsto\lambda rA^{\mathsf t}+vSA^{\mathsf t}
\]

と作用する。\(H\) 不変閉部分 \(C\) 内の Poisson 代数族 \(\pi_t\) に対して、評価写像

\[
L\times B\times\mathbb A^5\longrightarrow W_0,
\qquad(l,t,x)\longmapsto l\cdot\pi_t(x)
\]

の微分が一点で階数十なら \(W_0\subset C\)。係数を \(f_{ij}\) とすると \(f_{ij}(x+\varepsilon y)\) は非零 \(\varepsilon\) で元の構造の \(H\) 共役、\(\varepsilon=0\) では評価定数である。この収縮と評価写像の優越性・閉性を組み合わせる。族が一点なら一つの \(H\) 軌道閉包だけで十分である。

微分証人は全て同じチャート点 \((1,2,3,4,5)\) で取る。最初の七列は線形作用 \(A_iP+PA_i^{\mathsf t}\)、次の五列は評価点による偏微分。古い二トーラス成分だけは実際の Cartan 族の偏微分も使う。全評価係数を内在的 126 次元 Euler 模型から再生成し、Jacobi を全係数で検証している。

| \(W_0\) を含む成分群 | 個数 | 使用した標本・族 | 帰属の出典 |
| --- | ---: | --- | --- |
| \(C^{\mathbb G_a}_{17}\) | 1 | \(\pi(2,4,4,4,1)\) | `thm:fivefold-seventh-component` |
| \(C^{1,M}_{16}\) | 1 | 正十三法の `minus` 標本 | `thm:fivefold-one-three-new-components` |
| \(C^\rho_{15},C^{\rho,1}_{15},C^{\rho,2}_{15},C^{\rho,-}_{15},C^{\rho,0}_{15}\) | 5 | \(q_{\lambda=2},p_4,p_3,p_-,p_0\) | `fivefold-rho-strata.tex`、`fivefold-negative-point.tex` |
| \(C^{0,T}_{15,1},C^{0,T}_{15,2},C^{0,T}_{15,\mathrm n}\) | 3 | 三直線の \(t=3\) | `thm:fivefold-rho-zero-torus-global` |
| \(C^{0,\mathrm{Sp}}_{15,1},C^{0,\mathrm{Sp}}_{15,2}\) | 2 | \(R_1(2),R_2(2)\) | `thm:fivefold-zero-two-global` |
| \(C^K_{17},C^K_{16},C^{K,28}_{16}\) | 3 | 境界模型の平面、\(X\) 軸、\(Z\) 軸標本 | `thm:fivefold-kernel-boundary-completion` |
| \(Z_0,Z_1\) | 2 | Cartan 係数 \((1,2,-1)\) と族の第一方向 | `thm:fivefold-three-components` |

各群は既存の定理で互いに異なる全成分と認証されている。同一の Sp 成分を与える曲線 0 と 1 は重複していない。最初の十五標本は線形七方向と評価五方向だけで階数十なので、各々一つの \(H\) 軌道閉包が全 \(W_0\) を含む。最後の二つはこの十二列の階数が九であり、Cartan 族の実際の第一方向を追加して十になる。この二つについて固定標本だけの優越性は主張していない。

全十七個の行列式、選択列、Euler 係数は証明書に保存した。例えば \(C^{\mathbb G_a}_{17},Z_0,Z_1\) の十次小行列式は順に \(4480,6619439923200,-9089276620800\) である。

## 全三パラメータを与える非可積分標本

\(\pi_*=\pi(2,4,4,4,1)\) の評価点を

\[
\left(-\frac\alpha2,0,\frac\beta4,0,
\frac{\gamma-1+2\alpha+\beta/2}{4}\right)
\]

とし、許された線形変換

\[
d'=d+\frac\beta2a-2\alpha b,\qquad
e'=e+\frac\beta2b-2\alpha c
\]

を作用させると、全三パラメータで厳密に \(Q_{\alpha,\beta,\gamma}\) となる。従って一つの非可積分構造の \(H\) 軌道閉包が三パラメータ族全体を含む。一般定数の正規形によりこの族の \(L\) 飽和は \(W_0\) に稠密であり、全 \(W_0\) の包含が直接にも従う。

この結果と、次項の「異なる定数軌道間には退化がない」は両立する。評価退化の始点は非定数構造である。

L/Vと全定数空間との被約交叉は [定数交叉ノート](fivefold_constant_intersection.md) で同じΞ8と決定した。その次数6・CM構造、正規化・導手、一般三重枝は [行列式ノート](fivefold_constant_determinantal.md) を参照。ここで構成する全直線の包含が、交叉の逆包含の証明に使われる。

## L/V の稠密軌道から全定数直線への明示退化

[全安定化群の標準形](fivefold_one_stabilizers.md) と [葉の計算](fivefold_one_leaves.md) の \(\Pi_L=Q_L^*p_L/\sqrt2\)、\(\Pi_V=Q_V^*p_V\) を使う。\(\tau\ne0\) とする。

| 操作 | L | V |
| --- | --- | --- |
| 評価点 | \((1,1,1,\tau,0)\) | \((1,0,1,1,\tau)\) |
| \(GL_2\) 部分 | \(\left(\begin{smallmatrix}2&-1\\-1&1\end{smallmatrix}\right)\) | \(\frac12\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\) |
| その後の双ベクトルのスカラー倍 | \(1/2\) | \(1\) |
| 混合成分を消す線形変換 | \(d'=d-2\tau a+\tau b,\ e'=e-2\tau b+\tau c\) | \(d'=d-\tau a/4+\tau b/4,\ e'=e-\tau b/4+\tau c/4\) |
| 最後の五座標の対角変換 | \(\operatorname{diag}(1/2,1,2,1/\tau,2/\tau)\) | \(\operatorname{diag}(1,1,1,-8/\tau,-8/\tau)\) |
| 得られる定数 | \(Q_{0,0,9-16\sqrt2/\tau^2}\) | \(Q_{0,0,16-448/\tau^2}\) |
| \(Q_{0,0,0}\) の明示値 | \(\tau^2=16\sqrt2/9\) | \(\tau^2=28\) |

いずれも許された線形群作用と非零スカラー倍である。二つの \(\gamma\) 写像は非定数なので像の閉包が全直線となり、稠密 \(H\) 軌道の閉包が \(\ell_0\) 全体を含む。有限個の評価点の微分階数だけから、評価定数像の全次元や \(W_0\) の非包含を断定しない。

## 零基底は H 同型でも消えず、未知成分捕捉は残る

定数 \(q\) ではチャートの一様拡大が \(\delta_t^*q=t^{-2}q\) と作用する。従って非零スカラー倍は既に \(G\) 共役であり、定数の \(H\) 軌道は \(G\) 軌道と一致する。三パラメータ族の同型条件は \(\alpha,\beta\) の交換だけなので、\(\alpha+\beta,\alpha\beta,\gamma\) の三変数は \(H\) 標準化でも残る。

全ての \(Q_{\alpha,\beta,\gamma}\) の軌道次元は十である。異なる同次元軌道が軌道閉包の境界に入ることはないから、

\[
(\alpha,\beta,\gamma)\ne(0,0,0)
\quad\Longrightarrow\quad
Q_{0,0,0}\notin\overline{H\cdot Q_{\alpha,\beta,\gamma}}.
\]

これは跳躍直線 \(\alpha=\beta=1\) にも当てはまる。したがって全成分に何らかの定数退化が存在することだけでは、全成分が一つの \(Q_{0,0,0}\) を通るという結論には足りない。今回の十九成分には各成分内の非定数構造の評価退化を個別に構成している。

次の尽性解析では、\(Q_{0,0,0}\) の全零基底依存に加え、跳躍直線 \(\alpha=\beta=1\)、混合係数 \(yz=0\) で三パラメータ正規形の外へ出る部分、水平定数が冪零または零の層を区別する必要がある。上の優越性判定は未知成分にも適用可能だが、その仮定を各々証明する必要があり、全未知成分への無条件な拡張は得ていない。

## 再現

```bash
python scripts/verify_fivefold_constant_core.py
```

Python、SymPy、python-flint と参照先の現行証明書を用いる。全 126 Euler 共役・内在的 Jacobi・十七個の微分小行列式・三パラメータ恒等式・L/V の全係数変換を再生成し、保存済み JSON と照合する。局所次元の上界二十四は別の `verify_fivefold_compatibility_bound.py` の結果を参照する。
