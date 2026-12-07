# Bring 曲線の Poisson 族と補助 Tate 表示

2026-12-08 / v0.35

六様体の全成分と残る分類問題は [六様体の現行整理](topics/sixfold.md)。本書は Bring 族の幾何、Gaussian 基底曲線の非零2-torsion、補助的な5-isogeny の明示式を保持する。主張の証明は主原稿の指定ラベル、計算入力は [検証コード](../scripts/verify_genus4_component.py) と [証明書](../certificates/genus4_component.json) を参照する。v0.35 は資料の整理版で、以下の計算を新たに実行したことを意味しない。

## Heisenberg 固定部分と全成分性

`thm:heis-full` の17成分は、12個のA³、4個の有理正規五次曲線の錐、1個の次数15のBring曲線の錐である。Jacobiの23二次式のidealと、この17個の素idealの交わりを有理数上で比較して一致を確認した。従って固定スキームは被約で埋込成分を持たない。12平面は全体では標準成分に含まれ、四つの有理曲線は既知の四つの26次元成分を与える。残るBring曲線が新しい26次元成分C_Bを与える。

Bring曲線のアフィン模型は

\[
f(t,w)=(w-2)(w-4)^2+4t^5(w-6)=0.
\]

x=(w−4)/2, y=−t により、既知の巡回模型 (x−1)y⁵=(x+1)x² に一致する。t⁵=−(w−2)(w−4)²/[4(w−6)] から絶対既約性と、w=2,4,6,∞での完全分岐により種数4を得る。曲線の次数15の完全線形系の12座標がH5固定空間を張る。射影化したC_Bの一般PGL5粗商は B/A5≅P¹ と双有理同型であり、Bからの一般次数は60である（`prop:bring-rational-quotient`）。一般点のベクトルの安定化群はH5（25元）、射影安定化群はH5⋊〈J〉（50元）。従って一般の固定Bring点どうしがG共役となる条件は、A5軌道が一致することである。証明は、Gaussian射影のq5,2の零点集合である偏極付き楕円scrollの自己同型群による上界50と、唯一のSylow5部分群を使う。特異fiberや特別な安定化群を持つ境界の同型条件は未分類である。

`verify_genus4_component.py` は分母を払った族の23個のJacobi係数がQ[t,w]/(f)で零であることを確認する。有限体点 t=1,w=305 mod65521 では orbit24、family26、Jacobi226 の非零小行列式を得る。fがwについてmonicな整数モデル上で、これらは標数0の関数の非消滅を証明するために使う。有限体点を複素点と呼ばない。一般階数6、反転後も階数6かつ非Poisson、両純射影非零、orbit24により、他の既知成分と区別する。

### Gaussianの基底楕円曲線と非零2-torsion

本文 `prop:bring-two-torsion` に証明を置く。Gaussian族 Γ(1,t) の五つのPlücker一次式の共通零点を E_t とする。e_i= p̃_{i,i+1}, d_i=p̃_{i,i+2} とおけば、e_i+td_{i+2}=0 をPlücker関係へ代入した五つの式は

\[
td_i^2+t^2d_{i-1}d_{i+1}-d_{i-2}d_{i+2}=0.
\]

x_i=d_{2i} により、これは Kaneko–Kuwata の Bianchi 楕円正規五次曲線の式(1.1)、φ=t となる。ξ=(4−w)/2 によって f(t,w)=−8(ξ³−ξ²+t⁵ξ+t⁵) であり、同論文の式(4.4)、定理4.1はこの三次被覆を E_t の非零2-torsion点を選ぶ曲線と同定する。対応する点は

\[
(x_0:x_1:x_2:x_3:x_4)
=(t^3(\xi+1):t\xi:\xi^2:\xi^2:t\xi).
\]

従って B は X(Γ(5)∩Γ₀(2)) の模型である。これはパラメータ曲線の幾何的同定であり、G共役によるPoisson構造の全同型条件ではない。さらに全大域係数の比較で pr_+Π_B(t,w)=40t²pr_+Γ(1,t) が成立するので、パラメータ t は実際のGaussian射影とも整合する。`verify_genus4_component.py` は五つのPlücker代入、Bianchi方程式、三次式、射影恒等式を有理数係数で検証する。

一次資料：M. Kaneko–M. Kuwata, *Bianchi's elliptic quintic curves and several modular function fields of level ten*, Frontiers in Combinatorics and Number Theory **1** (2026), 1–15, DOI [10.3934/fcnt.2026001](https://doi.org/10.3934/fcnt.2026001)、[arXiv:2510.27395v2](https://arxiv.org/html/2510.27395v2)。式番号はarXiv v2による。楕円曲線と2-torsionによるBring曲線の記述自体は既知であり、本研究で計算したPoisson族・射影・全成分性との関係を区別する。

### 5-isogenousなTate表示

u=t⁵ とおき、別のTate曲線

\[
E_u:\quad Y^2+(1+u)XY+uY=X^3+uX^2
\]

を考える。その判別式は −u⁵(u²+11u−1)、c₄は u⁴+12u³+14u²−12u+1 である。P=(0,0) に対して 2P=(−u,u²), 3P=(−u,0)=−2P となるので、滑らかな一般fiberでPは位数5を持つ。二倍写像の核の非零点は

\[
4X^3+(u^2+6u+1)X^2+2(u^2+u)X+u^2=0,
\qquad 2Y+(1+u)X+u=0
\]

で与えられる。Bring模型上で

\[
X=-\frac{(w-4)^2}{(w-6)^2}
\]

を代入すると、この三次式は f(t,w) を法として零になる。逆写像は

\[
w=\frac{6u(X+1)^2+26X^2+6X}{u(X+1)^2+5X^2+X}.
\]

従って、tに関するBring曲線の次数3の関数体拡大は、上のTate曲線で非零2-torsion点を一つ選ぶ三次拡大と同型である。逆式の分母は関数体内で非零であり、分母を払った逆写像恒等式は 4(w−5)²f(t,w)=0 に一致する。正逆の恒等式を `verify_genus4_component.py` が整数多項式演算で確認する。

このTate曲線はGaussian線形切断 E_t 自身ではない。例えば j は t=0 で極位数25を持ち、E_t の極位数5と異なる。両者は5-isogenousであることも確認できる。Tate曲線を短いWeierstrass形へ直し、P=(0,0)が生成する位数5の部分群についてVélu公式を適用すると、商の不変量は

\[
\begin{aligned}
c'_4&=u^4-228u^3+494u^2+228u+1,\\
c'_6&=-u^6-522u^5+10005u^4+10005u^2+522u-1.
\end{aligned}
\]

これらは Kaneko–Kuwata 命題3.1のBianchi曲線の短いWeierstrass形の係数と、u=t⁵ により完全に一致する。Véluの和では非零核点 ±P,±2P の短い x 座標が b₂/12 と b₂/12−u を各2回取り、A′=A−5∑(3x_Q²+A), B′=B−7∑(5x_Q³+3Ax_Q+2B) を使う。この有理数係数計算も同じ検証コードへ収める。公式の正確な規約は [A. Sutherland, 18.783 Lecture 5 (2023), slide 13](https://math.mit.edu/classes/18.783/2023/LectureSlides5.pdf) を参照。これにより、二つの楕円曲線の2-torsion被覆が同型になることも説明される。主原稿の有理粗商の証明はこの補助Tate表示には依存しない。


## 未解決の範囲と参照先

一般の Bring パラメータの G 同型は A5 軌道で決まるが、特異 fiber・特別な安定化群を持つ境界の全同型条件は残る。補助 Tate 表示の一致は主原稿の有理粗商の証明には用いない。FO 全族の閉包の同定と、固定した楕円曲線上の明示パラメータ対応を区別する。FO の主たる計算は [楕円幾何ノート](elliptic_geometry.md)、一次資料の詳しい比較は [文献ノート](literature.md)、実行範囲は [六様体の再現手順](../docs/reproduction/sixfold.md) を参照する。
