# 楕円型三次元族の幾何と残る同定問題

2026-12-06 / v1.1。主原稿 `papers/sections/elliptic-families.tex` の補助ノート。

## 1. 確定結果と正本

主原稿の「二つの純表現に属する楕円型成分」節で、三次元線形族とその行列転置から得られる二つの 26 次元既約成分を定義し、全 Jacobi 恒等式、全大域 252 方向における成分性、一般階数 6、互いに相補的な純 126 次元表現への包含を証明した。式の完全な有限入力は同節および `scripts/verify_elliptic_component.py`、非零小行列式は `certificates/elliptic_component.json` にある。

同節には FO 構成の階数公式

\[
\operatorname{rank}\Pi=d(n-d)+1-h^0\operatorname{End}E
\]

の証明と、degree 5・rank 1,2,3,4 の stable bundle に対する一般階数 6,6,2,6 の証明を収める。固定した任意の束に対する存在も、Lange–Newstead の coherent system と Atiyah の determinant による分類から説明した。

theta group の作用と純 Heisenberg 固定部分の完全分類により、元の族の成分は純 $+$ の Heisenberg/ reverse Cremmer–Gervais (CG) 成分、転置族は純 $-$ の Heisenberg/ forward CG 成分に一致することも本文で証明した。ここでは本文の証明を重複させず、Čech 式、境界の安定化代数、残る同定問題を保持する。rank 3 の FO 構成と Gaussian 成分の一致は未証明。全 Poisson 構造の完全分類ではない。

## 2. Weierstrass 曲線の Čech/Massey 式

$4a^3+27b^2\ne0$ とし、

\[
C_{a,b}:y^2=x^3+ax+b,\qquad L=\mathcal O_C(5p_\infty)
\]

とおく。$H^0(C,L)$ の基底を

\[
(s_0,s_1,s_2,s_3,s_4)=(1,x,y,x^2,xy)
\]

とする。形式局所座標 $t$ と微分形式を

\[
x=t^{-2},\quad y=t^{-3}\sqrt{1+at^4+bt^6},\quad
\omega=-\frac{dx}{2y}=\frac{dt}{\sqrt{1+at^4+bt^6}}
\]

で選ぶ。$H^1(C,L^{-1})$ の Serre 双対基底は Čech 代表

\[
(e_0,e_1,e_2,e_3,e_4)=
(t^{-1}+\tfrac a2t^3,t,t^2,t^3,t^4)
\]

で与えられる。実際 $\operatorname{Res}(s_i e_j\omega)=\delta_{ij}$。$L^{-1}$ の形式円板上の部分は $t^5\mathbb C[[t]]$ なので、これらは正しい Čech 商に属する。

$A=\mathbb C[x,y]/(y^2-x^3-ax-b)$ を $C\setminus\{p_\infty\}$ の関数環とする。$A$ の基底の先頭極は $1,t^{-2},t^{-3},t^{-4},\ldots$ である。Laurent 級数から順にこれらを引き、定数項は零とする操作 $P_A$ を使う。$s_i e_j$ に対する表は次の通り。

\[
\bigl(P_A(s_i e_j)\bigr)_{i,j}=
\begin{pmatrix}
0&0&0&0&0\\
y&0&0&0&0\\
x^2&x&0&0&0\\
xy&y&x&0&0\\
x^3+ax&x^2&y&x&0
\end{pmatrix}.
\]

例えば $xy e_0$ に対する $x^3+ax$ は、$xy=t^{-5}(1+\frac a2t^4+\cdots)$ と $e_0=t^{-1}+\frac a2t^3$ の二つの $a/2$ の寄与を足したものである。

$\langle s,e\rangle=\langle s',e\rangle=0$ なら、$se,s'e$ は $H^1(\mathcal O_C)$ で零である。$P_A(se)$ を Čech coboundary の原始元の一部に選ぶと、triple Massey product の代表は、全体の符号を除き

\[
MP(s,e,s')=P_A(se)s'-sP_A(s'e)
\]

となる。右辺は $C\setminus\{p_\infty\}$ 上正則であり、形式円板でも同じ coboundary の式から $L$ の正則切断となる。原始元の定数の選択を変えると $s,s'$ の線型結合だけ変化するため、これらを消す $e'$ との pairing は変わらない。

四重線型式を

\[
B_{ijkl}=\operatorname{Res}\left(
\bigl(P_A(s_i e_j)s_k-s_iP_A(s_k e_j)\bigr)e_l\omega
\right)
\]

とおく。Grassmannian のチャート $\phi=[I_2;X]$、余接方向

\[
w_c\otimes\ell_r,
\qquad \ell_r=s_{r+2}-X_{r,0}s_0-X_{r,1}s_1
\]

に対し、[HP25, Lemma 2.2.1, Proposition 2.2.2] は

\[
\pi^{(r,c),(s,d)}=B(\ell_r,\phi(w_d),\ell_s,\phi(w_c))
\]

を与える。この式の反対称性は Grassmannian の余接空間へ制限した後に成立する。一般の $B$ 自体に完全な反対称性を仮定する必要はない。

この有限式で全係数を展開すると、主原稿の行列単位の lift で定義された構造に対して

\[
\pi_{C_{a,b},L}=\Pi_0+a\Pi_a+b\Pi_b
\]

を得る。全体符号は Massey product の規約によるもので、[HP25] 自身の Lemma 2.2.1 も $\pm$ で記載する。上の等式を確認する際は

\[
(1+at^4+bt^6)^{-1/2}
=1-\tfrac a2t^4-\tfrac b2t^6+\tfrac{3a^2}{8}t^8
+\tfrac{3ab}{4}t^{10}+
\left(\tfrac{3b^2}{8}-\tfrac{5a^3}{16}\right)t^{12}+O(t^{14})
\]

までで必要な全 residue を計算できる。形式的に二変数 $a,b$ の多項式として比較済みであり、有限個のパラメータの代入から推測した式ではない。

**検証の状態。** 上の Čech 導出は記載した数学的証明である。式の比較も `scripts/verify_elliptic_component.py` の `cech_formula_certificate` に含め、係数環 $\mathbb Q[a,b]$ の有理数係数多項式として全パラメータで検証する。Python 標準ライブラリのみを使い、SymPy や数値補間には依存しない。形式証明器での検証はしていない。

## 3. 三次元線形族の境界

主原稿の $\pi(\lambda,a,b)$ に対して得た境界値は次の通り。Jacobi 微分と orbit 微分の階数は有理数体上の疎行列消去で確認した。

```sh
python scripts/verify_elliptic_component.py --boundaries
```

| $(\lambda,a,b)$ | 意味 | orbit 次元 | Poisson 接空間次元 | 一般階数 |
|---|---|---:|---:|---:|
| $(1,-1,1)$ | 滑らかな cubic | 24 | 26 | 6 |
| $(1,-3,2)$ | nodal cubic | 24 | 26 | 6 |
| $(1,0,0)$ | cuspidal cubic | 24 | 26 | 6 |
| $(0,1,1)$ | $\lambda=0$ | 20 | 32 | 6 |
| $(0,1,0)$ | $\Pi_a$ | 20 | 32 | 6 |
| $(0,0,1)$ | $\Pi_b$ | 19 | 36 | 6 |

標準試験点 $(1,2,3,5,7,11)$ での Pfaffian は、表の上から $-63,-22,18,-3,3,0$。最後の $\Pi_b$ は Pfaffian 多項式が $x_5-x_0-x_1x_3$ であり、$(0,0,0,0,0,1)$ で値 1 となる。

以下では再び 0 始まりの行列単位 $F_{ij}=E_{i+1,j+1}$ を使う。

\[
N=F_{10}+2F_{31}+F_{42}
\]

に対して、厳密に

\[
\mathcal L_{\rho(N)}\Pi_a=\Pi_b,\qquad
\mathcal L_{\rho(N)}\Pi_b=0
\]

となる。よって $\lambda=0,a\ne0$ の点は $\Pi_a$ と定数倍および unipotent な座標変換を除いて同じ。repo の無限小作用の規約では $\Pi_a+b\Pi_b=\exp(-bN)_*\Pi_a$。

$\Pi_a$ の Lie 安定化代数は

\[
\langle F_{20},\ F_{41},\ F_{21}+F_{43},\
\operatorname{diag}(-4,1,-4,6,1)\rangle.
\]

これは 4 次元可解であり、1 次元 torus と 3 次元 nilpotent 部分を持つ。$\Pi_b$ の Lie 安定化代数は

\[
\langle F_{40},\ F_{20}+F_{41},\ N,\ F_{21}+F_{43},\
\operatorname{diag}(-2,3,-7,8,-2)\rangle.
\]

従って、ここに表示した nodal/cuspidal/無限遠の代表はいずれも、1 次元 regular torus を持つ最大 BD 点そのものではない。CG 点への退化を考える場合には、パラメータだけでなく発散する $G$ 座標変換を併用する必要がある。

## 4. FO 族の相互関係と CG 点

主原稿の二つの射影空間への写像 $\psi_+,\psi_-$ で、forward CG 点は $\psi_+=0,\psi_-\ne0$、reverse CG 点は逆の純性を持つ。今回の元の線形族は $\psi_-=0$、転置族は $\psi_+=0$。

成分の一致は主原稿の定理 `thm:elliptic-heisenberg` で証明した。degree 5 line bundle $L$ は $C[5]$ の平行移動により保存され、その theta group の $H^0(L)$ 上の作用は 5 次元 Schrödinger 表現である（Mumford66, §1 Theorem 1, Proposition 3, Theorem 2）。平行移動は楕円曲線の微分形式、Massey product、Serre pairing を保存するため、FO tensor は射影 Heisenberg 群に不変。純性と純 Heisenberg 固定 Poisson cone の完全分類を使うと、元の族の稠密開部分は純 $+$ Heisenberg 族の $G$ 飽和に入る。双方の成分次元が 26 なので閉包は一致する。転置については、$A\mapsto-A^t$ が $\ker\rho_2=\delta\mathfrak g$ を保存し、$g\mapsto(g^{-1})^t$ が標準 Heisenberg 群を保存することを使う。この論証は転置が任意の Poisson tensor を保存すると仮定しない。

階数 1,2,3,4・次数 5 の FO 構成のうち、rank 3 だけが一般階数 2 となる。これは Gaussian 型との比較を絞り込むが、次のどれも階数だけからは従わない。

- rank 3 の FO 構成が Gaussian 成分に一致すること。
- rank 4 の FO 構成が今回の転置族と一致すること。
- rank 2 の FO 構成が Cauchy 分解の符号反転で得た Gaussian 型の構成と一致すること。
- 三つの full-rank FO 構成が互いに相異なる既約成分を与えること。

### rank 3 の候補となる Casimir 写像

$Y=\operatorname{Pic}^1(C)$ 上で、$L\in Y$ に対し

\[
A_L=H^0(C,\xi\otimes L^{-1}),\qquad B_L=H^1(C,L^{-1})
\]

とおく。rank は 2 と 1。拡張を $L^{-1}$ で捻ると $A_L\to U\otimes B_L$ が生じ、その行列式は拡張 parameter の Plücker 一次式となる。Fourier–Mukai の rank/degree 計算では、正規化した Poincaré bundle に対して $\deg A=-3,\deg B=1$、したがって

\[
N=(\det A)^{-1}\otimes B^{\otimes2}
\]

は degree 5 となる見込みである。五つの Plücker 一次式による $\Gr(2,5)\dashrightarrow\mathbb P H^0(Y,N)$ が Casimir map の候補となる。

ここは**証明未完成**。family と degree 計算を正規化も含めて厳密に構成すること、五つの切断の独立性と写像の一般階数 4、Gaussian bivector との比が定数であることが残る。middle term の同型類が symplectic leaf を決めるという既知記述を使う際も、適用する定理と仮定を別途明示する必要がある。

## 5. 任意の stable bundle に対する Heisenberg 帰着

**補題（証明済み）。** $C$ を滑らかな複素楕円曲線、$\xi$ を degree 5、rank $r$ の stable bundle とし、$\gcd(r,5)=1$ とする。$\Gr(2,\operatorname{Ext}^1(\xi,\mathcal O_C))$ 上の FO 構造は、基底を適切に選ぶと標準射影 Heisenberg 群 $H_5$ に不変である。従って、これらすべての FO 構造は $\operatorname{Pois}(\Gr(2,5))^{H_5}$ の $G$ 飽和に含まれる。

**証明。** $\xi$ は simple なので、$\xi$ を保存する平行移動と束の同型の組からなる群

\[
\mathcal G(\xi)=\{(x,\phi)\mid\phi:\xi\xrightarrow{\sim}t_x^*\xi\}
\]

は、$K(\xi)=\{x\mid t_x^*\xi\simeq\xi\}$ の $\mathbb C^*$ による中心拡大となる。Atiyah57 の determinant による一意性から

\[
K(\xi)=K(\det\xi)=C[5].
\]

この等式には rank と degree の互いに素という仮定を使っている。

determinant は群準同型

\[
\det:\mathcal G(\xi)\longrightarrow\mathcal G(\det\xi),
\qquad (x,\phi)\longmapsto(x,\det\phi)
\]

を与え、中心の $z\in\mathbb C^*$ を $z^r$ に送る。それぞれの交換子 pairing を $e_\xi,e_{\det\xi}$ と書くと

\[
e_\xi(x,y)^r=e_{\det\xi}(x,y).
\]

中心拡大の商 $C[5]$ は可換なので、交換子 pairing は交代的かつ双線型である。また商の指数が 5 なので値は $\mu_5$ に入る。degree 5 line bundle $\det\xi$ の pairing は Mumford66, §1 Theorem 1 により非退化であり、$z\mapsto z^r$ は $\mu_5$ の自己同型である。従って $e_\xi$ も非退化。

$H^0(C,\xi)$ は Riemann–Roch と正傾斜により 5 次元である。$e_\xi(x,y)$ が原始 5 乗根 $\zeta$ となる $C[5]$ の基底 $x,y$ を取り、その lift の作用を $A,B$ とする。lift をスカラーで調整すれば $A^5=B^5=1$ かつ $AB=\zeta BA$ とできる。$A$ の固有ベクトル $v$ を一つ選ぶと、$v,Bv,\ldots,B^4v$ は互いに異なる $A$ 固有値を持ち、5 次元空間の基底となる。この基底で $A,B$ は標準 Schrödinger 行列である。双対空間 $\operatorname{Ext}^1(\xi,\mathcal O_C)$ の反傾表現も同じ射影群に共役となる。

最後に、平行移動と束同型は、HP25 Lemma 2.2.1 の Massey product と Serre pairing を自然に保つ。平行移動は選んだ楕円微分形式も保つので、FO bivector が不変となる。中心のスカラーは Grassmannian に自明に作用するから、射影 $H_5$ 不変性を得る。□

この補題の結論は FO 構成に関する帰着であり、任意の正則 Poisson 構造が Heisenberg 対称性を持つと主張するものではない。また Heisenberg 固定スキームのどの成分へ入るかは、この補題だけでは決まらない。

## 6. 次の計算と文献

純 126 表現内の全 Poisson scheme の分類、rank 2/4 の束に対する Massey product の具体式、rank 3 と Gaussian の同定が次の優先課題である。今回の成分の同定は純 Heisenberg 固定部分の分類を使うが、純 126 全体に他の成分がないことは含意しない。Hua–Polishchuk の projective な derived duality 定理を、Grassmannian の multiplicity 2 に適用できると無条件には考えない。

一次資料は `papers/references.bib` の HP25、LN05、Atiyah57、Mumford66。特に HP25 は訂正済み [arXiv:2404.03935v2](https://arxiv.org/html/2404.03935v2) §2.2 を使う。Lange–Newstead は [arXiv:math/0411064v3](https://arxiv.org/pdf/math/0411064) Introduction 主定理(iv)、Theorem 4.3、Proposition 4.6。Atiyah は [一次論文 PDF](https://math.berkeley.edu/~nadler/atiyah.classification.pdf) Theorem 7 直後の Corollary(i) (p.434)、Theorem 5(ii) と Corollary 1、Lemma 17(i) (p.435)。Mumford は [一次論文 PDF](https://pazuki.perso.math.cnrs.fr/index_fichiers/Mumford66.pdf) §1 Theorem 1 (p.293), Proposition 3 (pp.295–296), Theorem 2 (p.297) を確認した。

一般 FO 構成と楕円曲線上の束の分類は既知である。全大域 252 方向の成分性と今回の具体的有限証明書について、包括的な新規性の最終確認は未了である。
