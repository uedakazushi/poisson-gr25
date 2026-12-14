# E・F・E′成分の定数交叉とF成分の非正規性

2026-12-14 / v0.66

研究全体は [方針](../00_research_plan.md) から再開する。証明の正本は [E/F定数交叉](../papers/sections/fivefold-ef-constants.tex)、表示族と全群の入力は [E/F幾何](fivefold_ef_geometry.md)。複素数体上で、成分は被約既約閉包、交叉は通常のscheme交叉を指す。

## 確定した交叉

| 大域成分 | W0=A10との通常の交叉 | 本文 |
| --- | --- | --- |
| C15^E | W0全体 | `thm:fivefold-EF-exact-constant-intersections` |
| C15^E′ | W0全体 | 同上 |
| C15^F | 整九次元・次数10の超曲面V(Φ) | 同上・`lem:fivefold-F-decic-polynomial` |

定数交叉の整性は、被約H不変成分の非負gradingにより交叉環が次数0部分環となることから従う。全Poissonスキームの定数層に沿うprimary構造とは異なる。

定数係数順は `(ab,ac,bc,ad,ae,bd,be,cd,ce,de)=(A,B,C,D,E,F,G,H,I,J)` である。行列

\[
M=\begin{pmatrix} A&-F&D\\B&-H-G&E+F\\C&-I&G\end{pmatrix}
\]

と、Δ=B²−4AC、ν=(E−F,G−H)を用いる。二元形式

\[
\begin{aligned}
U&=A\xi^2+B\xi\eta+C\eta^2,\\
T&=D\xi^3+(E+2F)\xi^2\eta+(2G+H)\xi\eta^2+I\eta^3,\\
R&=\Delta T+U\{(-B\nu_1+2A\nu_2)\xi+(B\nu_2-2C\nu_1)\eta\}
\end{aligned}
\]

から、m=−det M、r=−Res(U,T)と置けば

\[
\Phi=2r^2-3\Delta rm+\frac34\Delta^2m^2-\frac{\operatorname{Disc}(R)}{108\Delta}.
\]

判別式はΔで割り切れる。ΦはJによらず、水平次数6・混合次数4、全207項の多項式である。shearで不変、線形部分ではλ⁴det(g)¹⁸で変換する。巨大な展開式を再現入力には使わない。

水平半単純な五正規形

\[
q(x,y,z,w,h)=ac+xad+ybd+zbe+wce+hde
\]

ではΦ=xz³+y³wとなる。この原始二項式の既約性、半単純開のLによる被覆、Δ=0でΦ≠0となる明示点から、全Φの既約性が従う。E/E′/Fの評価像の次元は10/10/9であり、全族のΦ恒等式と合わせて上表を証明する。全評価行列は証明書に保持し、有限標本の消失だけで上界を推論しない。

## Fの半単純横断模型

r=−wとして自由変数hを除いた環

\[
A=\mathbf C[x,r,y,z]/(xz^3-ry^3)
\]

の正規化は

\[
B=\mathbf C[a^3c,a^2bc,ab^2c,b^3c,ad,bd]
  =A[p,q]
  \simeq\mathbf C[x,p,q,r,y,z]/I_2
  \begin{pmatrix}x&p&q&y\\p&q&r&z\end{pmatrix}.
\]

これはscroll S(3,1)のアフィン錐で、A加群としてB=A+Ap+Aq、導手は正確に

\[
(A:B)=(y,z)^2A=(y,z)^2B.
\]

証明は `prop:fivefold-F-transverse-normalization`。有限双有理性、Gm不変環による正規性、全次数の半群による導手の逆包含を本文に置く。平方自由な六先頭単項式のGröbner検算も保持する。

通常定数交叉は非正規であり、**被約大域成分C15^F自体も非正規**である（`cor:fivefold-F-component-nonnormal`）。大域成分環が正規ならその次数0部分環も正規になるためであり、任意の商環への正規性降下は使わない。全定数交叉や全大域F成分の正規化・導手を決定したものではない。

## 分類への用途と残る課題

[既知の一般階数四の52成分](topics/fivefold.md) の通常定数交叉は、[短根の成分](fivefold_ab_component.md) を含む42個のW0、L/V/L′のΞ8三つ、FのV(Φ)、E16第一のΞ6、E16第二・C17^q・[C18^Ω](fivefold_qstar_omega18.md)のΩ8三つ、旧S型の六次超曲面V(Ψ)、[二次超曲面V(Δ)](fivefold_a3b_component.md)で尽くされる。[S型の定数交叉](fivefold_brho_constants.md)も非正規で、こちらは全正規化と導手を決定した。これらは既知成分の交叉の一覧であり、全Poisson成分の尽性ではない。

[q*捕捉判定](fivefold_constant_boundary.md) の閉集合A*はV(Φ)に含まれる。定数評価による未知成分捕捉ではこの包含を比較入力にできるが、既知交叉の一覧だけで未知成分を排除できない。

次はF成分の全正規化と、非正規境界における全局所枝の比較を検討する。既存のJordan・共鳴点の全環と、今回の定数交叉の非正規性は対象が異なる。

## 再現

```sh
python scripts/verify_fivefold_ef_constants.py
```

無指定は証明書照合、`--write` は再生成。Python・SymPy・python-flintを用い、全Euler模型と二元形式から再構成する。相対不変性、三評価minor、全F族恒等式、全十係数の正規形移送、正規化の六minor・導手の六積を検算する。素性・全群評価・非負grading・全次数導手の証明は原稿を併用する。形式証明器と包括的新規性確認は未実施。
