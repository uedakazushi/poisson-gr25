# E型零固有値層の二成分と定数空間の正確な交叉

2026-12-14 / v0.66

証明の正本は [主原稿の定数交叉節](../papers/sections/fivefold-e-zero-constants.tex)
（節ラベル sec:fivefold-e-zero-constants）。
二成分の全成分性と相互分離は [E型零固有値層の成分](fivefold_e_zero_components.md)、
元のE点の全完成環は [E型零固有値層の局所環](fivefold_e_zero_local.md) に置く。
本ノートは、定数交叉の意味、定数代表による捕捉、軌道退化の障害を整理する。

## 1. 正確な二つの交叉

\(W_0\simeq\mathbb A^{10}\) を標準チャート \((a,b,c,d,e)\) における
定数双ベクトルの線形空間とする。十係数の順序は次の通りである。

| 係数 | \(A\) | \(B\) | \(C\) | \(D\) | \(E\) | \(F\) | \(G\) | \(H\) | \(I\) | \(J\) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 括弧 | \(ab\) | \(ac\) | \(bc\) | \(ad\) | \(ae\) | \(bd\) | \(be\) | \(cd\) | \(ce\) | \(de\) |

第一成分の交叉は

\[
\mathcal M=
\begin{pmatrix}
A&-F&D\\
B&-H-G&E+F\\
C&-I&G
\end{pmatrix},
\qquad
\Xi_6=V\bigl(I_2(\mathcal M)\bigr)
\]

であり、第二成分の交叉は

\[
\Omega_8=
V(AH-BF+CD,\ AI-BG+CE)
\]

である。\(J\) は両表示で自由な座標である。被約既約成分を
\(C^{E,1}_{16,\mathrm{red}},C^{E,2}_{16,\mathrm{red}}\) と明示して書くと、
通常のスキーム論的交叉として

\[
C^{E,1}_{16,\mathrm{red}}\cap W_0=\Xi_6,
\qquad
C^{E,2}_{16,\mathrm{red}}\cap W_0=\Omega_8
\]

が成立する。台だけを一致させてから交叉の冪零構造を推測した結果ではない。
両交叉の整・被約性は、次節の非負次数による一般補題を併用している。

| 交叉 | 幾何 | 次元・次数 | 特異台 |
| --- | --- | --- | --- |
| \(\Xi_6\) | \(\operatorname{Cone}(\operatorname{Segre}(\mathbb P^2\times\mathbb P^2))\times\mathbb A^1_J\)。正規・Cohen–Macaulay・Gorenstein | \(6,6\) | \(\mathcal M=0\) の \(J\) 軸。ここでは完全交叉でない |
| \(\Omega_8\) | 二つの二次式による正規完全交叉。Cohen–Macaulay・Gorenstein | \(8,4\) | \(A=B=C=0\) かつ \(\operatorname{rank}\left(\begin{smallmatrix}D&E\\F&G\\H&I\end{smallmatrix}\right)\le1\)。次元五 |

九係数から \(\mathcal M\) の九成分への線形変換は可逆である。
\(\Omega_8\) では \(u=(C,-B,A)^{\mathsf T}\) と書くと二式は
\(u^{\mathsf T}B_{\mathrm{mix}}=0\) となる。
これらの記述による既約性・特異台・可換環論の証明は主原稿に置く。
二つのPfaffianは九小行列式の生成idealに属するので、
\(\Xi_6\subsetneq\Omega_8\) は閉部分スキームとしての包含である。

### 包含を決める証拠

第一成分では、全正三族 \(Q_+(x,y,z)\) の全チャート評価に対し
\(\mathcal M\) の九小行列式が恒等的に零になる。
この条件は全原点安定化群の一次jet像 \(L\) に不変であり、
全 \(H\) 飽和閉包への上界を与える。
下界は、次の定数代表の六次元 \(L\) 軌道から得る：

\[
q_*=\partial_a\wedge\partial_c+\partial_d\wedge\partial_e
=E_{125}-E_{103},
\qquad
\Xi_6=\overline{L\cdot q_*}.
\]

実際、\(F(0)=Q_+(0,1,0)\) の
\(\xi_*=(1/96,0,0,-1/32,0)\) における評価は正確に \(q_*\) である。
並進と一様拡大をスカラーで補正した実族
\(F(0)(\xi_*+\varepsilon(a,b,c,d,e))\) がこの退化を実現する。
全Euler再構成と全Jacobi恒等式、\(L\) 軌道の非零六次小行列式 \(-20\) を証明書に保持する。

第二成分は、八個の非零Euler係数だけを持つ線形四族

\[
R(h,k,m,n)=
h(E_{19}+E_{45}+2E_{82}-E_{93}+2E_{95})
+kE_{62}+mE_{65}+nE_{81}
\]

の \(H\) 飽和閉包として表示できる。
既存の実平面からこの族の正則点への全126 Euler共役によって成分帰属を認証している。
全四族の二つの垂直Pfaffianが恒等零となり、
全評価の八次小行列式 \(-32\) により上界 \(\Omega_8\) への優越性を得る。
元の複雑な有理二族の有限標本だけで一般包含を判断したものではない。

両成分は \(q_*\) を含む。一方、

\[
Q_{000}=\partial_a\wedge\partial_c+
\partial_b\wedge\partial_d+\partial_b\wedge\partial_e
\]

では二つの垂直Pfaffianがともに \(-1\) なので、両成分は \(Q_{000}\) も
全 \(W_0\) も含まない。従って \(Q_{000}\) だけによる全成分の捕捉はできない。

## 2. 被約成分との通常のスキーム交叉が整となる理由

Euler係数次数 \(d=0,\ldots,4\) ごとの座標を使って、全係数空間の座標環を
\(R=\bigoplus_{n\ge0}R_n\) と次数分解する。
\(R_0\) は十個の定数座標の多項式環であり、
正次数変数のidealを \(\mathfrak m_+\) とすると
\(W_0=\operatorname{Spec}(R/\mathfrak m_+)\) である。
一様拡大とPoissonスカラーの補正により、Euler次数 \(d\) の係数を \(t^d\) 倍する
一トーラスが \(H\) に含まれる。

\(C\) が \(H\) 不変な被約既約閉部分なら、その素ideal \(I(C)\) は斉次である。
正次数変数を零にする射影 \(\rho:R\to R_0\) は次数零成分を取り出すので、

\[
\rho(I(C))=I(C)\cap R_0,\qquad
R/(I(C)+\mathfrak m_+)\simeq R_0/(I(C)\cap R_0).
\]

右辺は素idealによる商であり、整域である。
従って \(C\cap W_0\) は通常のスキーム交叉として整・被約となる。
今回の二つの交叉はこの対象である。

この補題は、全Poissonスキーム内の対応する準素成分が被約であることや、
複数成分を合わせた全スキームの定数切断に冪零元がないことを主張しない。
一般点で正則な成分にも、境界の全Poissonスキームには埋込成分が現れ得る。
被約成分の素idealと、全Jacobi idealのprimary構造は引き続き区別する。

## 3. 第二交叉の水平半単純層

既存の全群による五パラメータ定数正規形

\[
q(x,y,z,w,h)=
e_a\wedge e_c+x e_a\wedge e_d+y e_b\wedge e_d
+z e_b\wedge e_e+w e_c\wedge e_e+h e_d\wedge e_e
\]

を用いる。水平二元形式の判別式が非零であれば、この正規形に入り、
全 \(G\) 同型は既存定理 thm:fivefold-constant-semisimple-orbits の残余トーラスと対合で尽くされる。
\(yz\ne0\) は三パラメータ \(Q_{\alpha,\beta,\gamma}\) に簡約するときだけの追加条件であり、
五パラメータ正規形そのものの仮定ではない。

\(\Omega_8\) 上では二式が \(-y=-z=0\) となる。
\(xw\ne0\) の稠密開は

\[
P_\kappa=e_a\wedge e_c+e_a\wedge e_d+e_c\wedge e_e
+\kappa e_d\wedge e_e,\qquad \kappa=\frac{h}{xw}
\]

へ正規化され、全 \(G/H\) 同型条件は \(\kappa=\kappa'\) である。
したがって \(L\) 作用の有理商体は \(\mathbb C(\Omega_8)^L=\mathbb C(\kappa)\)。
\(P_\kappa\) の階数は \(\kappa\ne1\) で四、\(\kappa=1\) で二となる。
この一族の \(L\) 飽和は \(\Omega_8\) に稠密である。

水平半単純層の境界も、\((x,w,h)\) の零・非零による四つの追加正規形として
主原稿で決定する。水平が非零冪零または零になる層の全軌道分類へは延長しない。

Ω8の残るrank4層も [定数境界の全軌道](fivefold_constant_boundary.md) で分類済みである。全G/H同型はL同値へ還元され、Ξ6のrank4部分は4軌道とその閉包関係で尽くされる。水平零rank2全体は未分類である。

## 4. 定数代表 \(q_*\) の接空間と全安定化群

全126 Jacobi方向の計算によって

\[
\dim T_{q_*}\mathcal P_5=42,\qquad
\dim G\cdot q_*=\dim H\cdot q_*=9
\]

を得る。Euler次数ごとの接次元は \((10,25,7,0,0)\)。
この情報は局所研究の入力であり、全完成環や枝数を決めたものではない。

全 \(G\) 安定化群は

\[
G_{q_*}\simeq
\mathbb G_a^5\rtimes(\mathbb G_m\rtimes\boldsymbol\mu_4).
\]

並進群を除いた線形生成元は

\[
T(t)=\operatorname{diag}(t^2,1,t^{-2},t,t^{-1}),\qquad
W(a,b,c,d,e)=(ic,ib,ia,-ie,-id)
\]

であり、\(W^2=-I_5\)、\(W^4=I_5\)、
\(WT(t)W^{-1}=T(t^{-1})\) を満たす。
\(-I_5\) はこの一トーラスに入らないため、有限成分群は \(\mu_4\) である。
全群の尽性は、水平半単純層の全transporterを並進群の全normalizerへ戻す既存の証明と、
残余対角・反対角行列の固定条件による。行列生成元の全Euler固定も再計算する。
詳細は主原稿を参照する。

## 5. \(q_*\) と \(Q_{000}\) の軌道閉包は互いを含まない

ここで扱うのは二つの**個別の軌道閉包**である。
\(Q_{000}\) を通るPoisson成分が \(q_*\) を含むかどうかとは別問題である。
定数双ベクトルの非零スカラー倍は一様拡大で実現されるので、
この二点では \(G\) 軌道と \(H\) 軌道が一致する。

まず、任意の定数双ベクトル \(q\) について、台として

\[
\overline{H\cdot q}\cap W_0=\overline{L\cdot q}
\tag{*}
\]

が成立する。全原点安定化群の一次jet像は \(L\) である。
自己同型 \(g\) が原点を表示チャート内に移す稠密開では、
\(g=t_{g(o)}h\)、\(h(o)=o\) と分解できる。
\(q\) は定数なので、\(g^*q\) の原点評価は \(L\cdot q\) に属する。
評価の連続性により左辺は右辺に含まれ、逆包含は \(L\subset G\) と閉性から従う。

一方の非包含は直ちに得られる。
\(\overline{L\cdot q_*}=\Xi_6\) であるのに対し、
\(\det\mathcal M(Q_{000})=1\) だから、

\[
Q_{000}\notin\overline{H\cdot q_*}.
\]

逆向きには、水平半単純開での正規化が正則に選べることを使う。
仮に \(q_*\in\overline{L\cdot Q_{000}}\) とする。
軌道は構成可能集合なので、必要なら有限基底変換した一変数形式曲線を取り、
特殊点を \(q_*\)、一般点を \(L\cdot Q_{000}\) にできる。
特殊点の水平判別式が非零であるため、この曲線は水平半単純開に留まる。

この開では、水平成分を \(e_a\wedge e_c\) にする \(GL_2\) 変換を
étale局所に正則に選べる。特殊点では恒等変換を選ぶ。
続いて二つの混合shearによる五正規形への簡約も正則であり、
特殊点ではshearを零に選べる。よって正規座標
\((x,y,z,w,h)\) は曲線パラメータの正則関数となる。
一般点の五正規形は、既存の全同型定理により
\(Q_{000}=q(0,1,1,0,0)\) の残余トーラス・対合軌道に入る。
この作用は \(x=w=h=0\) を保つため、一般点で \(h=0\) となり、
正則性から特殊点でも \(h=0\) でなければならない。
しかし特殊点 \(q_*=q(0,0,0,0,1)\) では \(h=1\) であり矛盾する。
\((*)\) と合わせて

\[
q_*\notin\overline{H\cdot Q_{000}}.
\]

二つの定数点を一方へ退化させて捕捉先を統一することはできない。
新二成分に必要なのは、非定数構造から \(q_*\) への評価退化である。

## 6. 弱い条件だけでは第一交叉を定義できない

水平二次形式と混合三次形式を

\[
U=A\xi^2+B\xi\eta+C\eta^2,\qquad
T=D\xi^3+(E+2F)\xi^2\eta+(2G+H)\xi\eta^2+I\eta^3
\]

とする。第一交叉の全点は、既存の可除条件の閉包 \(U\mid T\) と
二つの垂直Pfaffian条件を満たす。しかし両者を合わせても十分ではない。

\[
A=E=J=1,\qquad B=C=D=F=G=H=I=0
\]

を取る。この定数は
\(e_a\wedge e_b+e_a\wedge e_e+e_d\wedge e_e\) で、階数四である。
\(U=\xi^2\)、\(T=\xi^2\eta\) なので \(U\mid T\) が成立し、
二つの垂直Pfaffianも零となる。
それでも

\[
\mathcal M=
\begin{pmatrix}
1&0&0\\0&0&1\\0&0&0
\end{pmatrix}
\]

の階数は二なので \(\Xi_6\) に入らない。
この点は \(\Omega_8\) に属する。
水平半単純開での条件を水平非零冪零層へそのまま閉じるだけでは、
余計な点を許すことを示す具体的な障害である。
第一交叉の全境界を保つ必要条件には九小行列式を用いる。

## 7. 再現資産と次の課題

主検証器は [verify_fivefold_e_zero_constants.py](../scripts/verify_fivefold_e_zero_constants.py)、
証明書は [fivefold_e_zero_constants.json](../certificates/fivefold_e_zero_constants.json)。
第二成分の短い線形表示と元の実平面との共役は
[fivefold_e_zero_second_model.py](../scripts/fivefold_e_zero_second_model.py) が再構成する。

    python scripts/verify_fivefold_e_zero_constants.py

無指定は通常照合、--write は証明書再生成である。
全三族の九小行列式、全 \(L\) 共変性、全四族の二Pfaffian、
正確な全Euler共役と退化、六次・八次小行列式、
\(q_*\) の全接・軌道階数と全群生成元を有理数または明示数体上で確認する。
全群還元、閉包・優越性、非負gradingのscheme交叉補題は本文の数学的証明を併用する。
有限jet・浮動小数点・形式証明器による全環認証ではない。

残る課題は次の三つである。

1. 定数層に沿う**全Poissonスキームのprimary構造と厚み**。
   今回決めた被約成分との通常交叉を、全Jacobiスキームの交叉と取り違えない。
2. **q*の全相対準素分解と未知成分の捕捉**。
   [全33法137式](fivefold_qstar_local.md) は証明済みで、既知の一般階数四の52成分のうち51成分がq*を通る。[定数交叉がV(Δ)の十四次元成分](fivefold_a3b_component.md) はq*を通らない。全接から枝数を推定しない。
3. Ω8のrank4全軌道とΞ6の4軌道は分類済みとして使い、他の定数層・水平零rank2全体と未知成分の捕捉を調べる。
