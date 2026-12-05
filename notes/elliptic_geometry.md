# 楕円型Poisson族の幾何とFO成分

2026-12-06 / v0.5。主原稿 `papers/sections/elliptic-families.tex` の補助ノート。

## 1. 確定結果と正本

主原稿の「楕円型構成と四つのFO成分」節で、三次元線形族とその行列転置から得られる二つの 26 次元既約成分を定義し、全 Jacobi 恒等式、全大域 252 方向における成分性、一般階数 6、互いに相補的な純 126 次元表現への包含を証明した。式の完全な有限入力は同節および `scripts/verify_elliptic_component.py`、非零小行列式は `certificates/elliptic_component.json` にある。

同節には FO 構成の階数公式

\[
\operatorname{rank}\Pi=d(n-d)+1-h^0\operatorname{End}E
\]

の証明と、degree 5・rank 1,2,3,4 の stable bundle に対する一般階数 6,6,2,6 の証明を収める。固定した任意の束に対する存在も、Lange–Newstead の coherent system と Atiyah の determinant による分類から説明した。

theta group の作用と純 Heisenberg 固定部分の完全分類により、元の族の成分は純 $+$ の Heisenberg/ reverse Cremmer–Gervais (CG) 成分、転置族は純 $-$ の Heisenberg/ forward CG 成分に一致する。さらに全 Heisenberg 固定スキームの分解と level 5 構造を使い、束の階数 $r=1,2,3,4$ に対応する FO 族の閉包を、それぞれ $\mathcal C_+,\mathcal C_{\mathrm{ref}},\mathcal C_{\mathrm{rat}},\mathcal C_-$ と同定した。inverse spherical twist による $r\mapsto r+5$ の周期性から、任意の正の階数 $r$、$\gcd(r,5)=1$ についても剰余に応じて同じ四成分となる（本文 `thm:all-stable-fo-components`, `prop:fo-rank-periodicity`, `cor:all-positive-rank-fo`、本ノート第6節）。ここでは本文の証明を重複させず、Čech 式、境界の安定化代数、明示的な幾何対応の残る課題を保持する。全 Poisson 構造の完全分類ではない。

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

階数 1,2,3,4・次数 5 の FO 構成のうち、rank 3 だけが一般階数 2 となる。四つの成分との同定は第6節の level 構造・有限群作用・射影空間への下降を組み合わせて証明した。一般階数の一致だけでは同定できない点に注意する。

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

この明示的な Casimir 写像の構成は**証明未完成**。family と degree 計算を正規化も含めて厳密に構成すること、五つの切断の独立性と写像の一般階数 4、Gaussian bivector との比が定数であることが残る。成分としての同定は第6節で別に証明済みであり、この未完成の構成には依存しない。middle term の同型類が symplectic leaf を決めるという既知記述を使う際も、適用する定理と仮定を別途明示する必要がある。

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

この補題の結論は FO 構成に関する帰着であり、任意の正則 Poisson 構造が Heisenberg 対称性を持つと主張するものではない。どの固定成分へ入るかは、次節の追加議論で決定する。

## 6. Level 5 による降下と四つの FO 成分

**確定した結論。** $\deg\xi=5$、$\operatorname{rk}\xi=r>0$、$\gcd(r,5)=1$ とする。滑らかな楕円曲線、stable bundle、基底およびスカラーを動かした FO 族の閉包は次のとおりである。

| 束の階数 $r\bmod5$ | 一般 Poisson 階数 | 全 Poisson スキーム内の成分 | $\mathbb P^4$ 上の像 |
|---:|---:|---|---|
| 1 | 6 | $\mathcal C_+$（reverse CG、純 $+$） | $q_{5,1}$、零点集合は楕円曲線 |
| 2 | 6 | $\mathcal C_{\mathrm{ref}}$（反転 Gaussian） | $q_{5,2}$、零点集合は楕円 ruled surface |
| 3 | 2 | $\mathcal C_{\mathrm{rat}}$（Gaussian） | 同じ束の projective FO 構造 |
| 4 | 6 | $\mathcal C_-$（forward CG、純 $-$） | 恒等的に零 |

四つとも26次元で相異なる。まず $1\le r\le4$ の代表について level 構造を使って証明し、下記の周期性により全正階数へ移す。証明の正本は本文 `lem:fo-level-descent`、`thm:fo-four-curves`、`lem:fo-projective-naturality`、`lem:rank-four-projective-zero`、`thm:all-stable-fo-components`、`prop:fo-rank-periodicity`、`cor:all-positive-rank-fo`。単一の曲線 $C$ に対する全ての同型条件や、全 Poisson 構造の尽性を述べる定理ではない。

### 降下で追加の有限被覆が残らない理由

原始5乗根を固定し、順序付き symplectic level 5 構造を持つ曲線の moduli を $Y(5)$ とする。$\det\xi=\mathcal O_C(5\cdot0)$ と正規化すると、束の同型類は determinant により一意に決まる。

level の順序付き基底 $(P,Q)$ は $\operatorname{Ext}^1(\xi,\mathcal O_C)$ 上の射影作用を定める。二つの作用を、交換子指標に応じた標準の Schrödinger pair $(D,S^{k_r})$ に移す射影基底の選択の差は、ちょうど $H_5$ である。射影的に $D,S$ と可換な $A$ について、$ADA^{-1}=\alpha D$、$ASA^{-1}=\beta S$ の $\alpha,\beta$ は5乗根であり、適当な $D^aS^b$ で割れば線形に可換するのでスカラーになる。この中心化群の計算が、第五根と固有ベクトルの選択を除く。$H_5$ は FO tensor を固定するので、射影 tensor は選択によらない。

相対 stable bundle のスカラー gerbe と楕円微分形式のスカラー倍も射影化で消える。Massey product、接続写像、trace pairing の相対構成は base change と可換だから、代数的写像

\[
f_r:Y(5)\longrightarrow\mathbb P\bigl(\operatorname{Pois}(X)^{H_5}\bigr)
\]

が得られる。$\Gamma(5)$ の像は $\operatorname{PSL}_2(\mathbb Z)$ 内で指数60、cuspは12、楕円固定点はないので、$X(5)$ の種数は $1+60/12-12/2=0$。射影的な target への写像は $X(5)\simeq\mathbb P^1$ に延長する。

### 定数像・平面像・Bring 曲線の排除

降下した写像は $N_G(H_5)/H_5\simeq\operatorname{SL}_2(\mathbb F_5)$ に関して同変である。level の側と normalizer の側の同一視は $k_r$ に依存するが、像が全 normalizer 不変であることは変わらない。

この群は完全群である。一方、その中心の代表 $J(e_i)=e_{-i}$ は全12基底に対して $Jc_d=-c_d$、$Jb_{dr}=-b_{dr}$ となる。従って $W^{H_5}$ に群不変直線はなく、$f_r$ は定数ではない。射影群の中心は自明に作用するが、不変直線があれば元の線形作用の一次元表現を与えるため、完全性との矛盾が生じる。

また各平面の代表 $L_i$ に対して $L_i\cap FL_i=0$ なので、normalizer 不変な非空射影像は12平面のいずれにも含まれない。最後に $\mathbb P^1$ から種数4の Bring 曲線への非定数写像は存在しない。全固定スキームの17成分への分解により、像は残る四つの有理正規五次曲線の一つに等しい。したがって、定数像や平面成分の可能性を追加仮定として残す必要はない。

### 四曲線の区別

全局二重ベクトル場の射影 $\operatorname{pr}_+$ は、Gr(2,5) 上の FO tensor を**同じ束**の $\mathbb P^4$ 上の FO tensor に送る。直接証明では、$L=\mathbb C u$、$\alpha,\beta\in L^\perp$ に対し $L\subset U\subset\ker\alpha\cap\ker\beta$ を取る。二つの余接ベクトル $u\otimes\alpha,u\otimes\beta$ は射影空間と Grassmannian の双方の nilradical に入り、作用から来る二重ベクトル場の評価は同じである。HP25 の Massey 式は両側とも $\langle m_3(\alpha,u,\beta),u\rangle$ となる。

$r=3$ は一般階数2のため Gaussian 曲線へ入る。$r=4$ の projective FO は零なので純 $-$ へ入る。この零性には、積が $\det\xi$ となる相異なる次数1の直線束の和 $E=\bigoplus_{i=1}^5L_i$ と、全成分が非零な切断 $\mathcal O_C\subset E$ を使う独立証明がある。商は stable で $\xi$ に一致し、半安定 middle term の開集合で $d=1$ の階数公式が $5-h^0\operatorname{End}E=0$ を与える。

$r=2$ の projective FO $q_{5,2}$ の零点集合は2次元、$r=1$ の $q_{5,1}$ では1次元なので、純 $+$ 曲線と同じ族にはならない。射影非零性は純 $-$ を、一般階数6は Gaussian を除く。従って $r=2$ は反転 Gaussian 曲線へ入る。

### 任意の正階数への周期的還元

**命題（証明済み）。** 同じ楕円曲線上で、次数5、階数 $r$ と $r+5$、同じ determinant の stable bundle に付随する Grassmannian FO tensor は、基底と非零スカラーの変更を除いて一致する。

証明には $\mathcal O_C$ の inverse 1-spherical twist $F=T_{\mathcal O_C}^{-1}$ を使う。Seidel–Thomas の dg 構成では $F(\mathcal O_C)\simeq\mathcal O_C$ であり、正傾斜の束に対して

\[
0\longrightarrow\operatorname{Ext}^1(\xi,\mathcal O_C)^*\otimes\mathcal O_C
\longrightarrow F(\xi)\longrightarrow\xi\longrightarrow0
\]

が得られる。左端の階数は5なので $F(\xi)$ は階数 $r+5$、同じ determinant の束である。同値は simple 性を保ち、楕円曲線上の indecomposable bundle の半安定性と互いに素な rank/degree から stable 性が従う。

dg 同値は composition と定義された Massey product を保つ。FO pairing の trace は $\operatorname{Ext}^1(\mathcal O_C,\mathcal O_C)$ の1次元空間を通るため、一つの非零スカラーしか変わらない。$F(\mathcal O_C^{\oplus2})\simeq\mathcal O_C^{\oplus2}$ でも行列 trace を取れば同じであり、Gr(2,5) の multiplicity 2 を直接扱える。この証明は CY pairing が正規化も含めて厳密に不変であることを要求しない。非零スカラーの変化を分類に含めている。

任意の正の $r$ を $\bar r\in\{1,2,3,4\}$ に還元するには、同じ determinant の階数 $\bar r$ の束からこの操作を反復する。Atiyah の determinant による一意性により、得られる束は元の任意の階数 $r$ の束と同型になる。従って正次数5の stable-bundle FO 構成には、階数6以上から新たな成分は生じない。

## 7. 次の計算と文献

全 Poisson scheme の尽性は引き続き三つの局所idealの分解が核心である。FO側で残る有用な課題は、rank2/4の束のMassey式と既存パラメータとの明示変換、rank3の上記Casimir写像、各成分の境界と固定楕円曲線に対する同型条件である。四成分の一致は、純126全体に他の成分がないことを含意しない。Hua–Polishchuk の projective な derived duality 定理を、Grassmannian の multiplicity 2 に無条件に適用してはいない。

一次資料は `papers/references.bib` の HP25、LN05、Atiyah57、Mumford66。特に HP25 は訂正済み [arXiv:2404.03935v2](https://arxiv.org/html/2404.03935v2) §2.2 を使う。Lange–Newstead は [arXiv:math/0411064v3](https://arxiv.org/pdf/math/0411064) Introduction 主定理(iv)、Theorem 4.3、Proposition 4.6。Atiyah は [一次論文 PDF](https://math.berkeley.edu/~nadler/atiyah.classification.pdf) Theorem 7 直後の Corollary(i) (p.434)、Theorem 5(ii) と Corollary 1、Lemma 17(i) (p.435)。Mumford は [一次論文 PDF](https://pazuki.perso.math.cnrs.fr/index_fichiers/Mumford66.pdf) §1 Theorem 1 (p.293), Proposition 3 (pp.295–296), Theorem 2 (p.297) を確認した。

射影FOの比較には、Markarian–Polishchuk [SIGMA 20 (2024), 037](https://sigma-journal.com/2024/037/sigma24-037.pdf) Lemma 3.2.1(i), Lemma 3.2.3 の $q_{5,2}$ の零点集合と、Chirvasitu–Kanda–Smith [arXiv:2210.13042v3](https://arxiv.org/pdf/2210.13042) Theorem 1.2(1) の $q_{5,1}$ の葉の記述を使う。いずれも一次本文を確認した。$q_{5,4}=0$ は同著者 [arXiv:1812.09550v3](https://arxiv.org/html/1812.09550v3) Proposition 5.5 の可換性とも一致するが、本稿の証明は量子代数との一般対応を追加の前提としていない。

階数の周期性には Seidel–Thomas, *Braid group actions on derived categories of coherent sheaves*, Duke Mathematical Journal **108** (2001), 37–108, DOI: [10.1215/S0012-7094-01-10812-0](https://doi.org/10.1215/S0012-7094-01-10812-0), [arXiv:math/0001043v2](https://arxiv.org/pdf/math/0001043) Definition 2.7, Proposition 2.10 を使う。inverse twist の式と dg functor としての構成は印刷頁14、自己同値性は印刷頁15で一次本文を確認した。

一般 FO 構成と楕円曲線上の束の分類は既知である。全大域 252 方向の成分性と今回の具体的有限証明書について、包括的な新規性の最終確認は未了である。
