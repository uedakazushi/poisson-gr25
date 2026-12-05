# Gr(2,5) Poisson: current literature comparison

確認日・版: 2026-12-06 / v0.2。一次資料本文・定理・版を確認したものを以下に記す。BibTeX項目は [references.bib](../papers/references.bib) に置く。未検証の比較・推論は、その箇所で区別する。

## 1. 全分類の位置づけ

P. Belmans and M. Smirnov, *Hochschild cohomology of generalised Grassmannians*, Documenta Mathematica **28** (2023), no. 1, 11–53. DOI: 10.4171/DM/912. arXiv:1911.09414v2 (2023-05-12).

- https://arxiv.org/html/1911.09414v2
- Introduction, Algebraic structures (刊行版 p.13): global bivectorsのSchouten self-bracketの零点分類は P^3 と Q^3 を除く高次元generalised Grassmanniansでは未解決という2023年時点の状況説明。
- Theorem A: cominuscule Grassmanniansで H^q(X, wedge^p T_X)=0 for q>0。
- Theorem B: H^0(wedge^p T_X)の表現分解。これ自体はPoisson schemeの既約分解ではない。
- 2026-12-06の検索でも Gr(2,5) 全Poisson構造の分類定理は見つからなかった。これは不存在の証明ではなく、今回の文献確認の範囲。

## 2. Cluster compatible 部分の既存分類

M. Gekhtman, M. Shapiro, A. Stolin and A. Vainshtein, *Poisson Structures Compatible with the Cluster Algebra Structure in Grassmannians*, Letters in Mathematical Physics **100** (2012), 139–150. DOI: 10.1007/s11005-012-0547-8. arXiv:0909.0361v2.

- https://arxiv.org/pdf/0909.0361
- Theorem 1.1: open Schubert cell上の固定された自然なcluster algebraとcompatibleなPoisson括弧を、trivial Belavin–Drinfeld tripleのR-matrixから得られる族で分類。
- これは全Poisson構造の分類でも、仮定を外した全T不変Poisson構造の分類でもない。
- 固定順序に対する標準括弧とCartan bivectorによるtwistは既知。今回の全T不変12族の網羅性・schemeの被約性は、この定理の文面をそのまま引用しては得られない。新規性断言にはさらに一般理論からの帰結を検討する必要がある。

## 3. Elliptic Grassmannian Poisson と2025年の訂正

Z. Hua and A. Polishchuk, *Feigin–Odesskii brackets associated with Kodaira cycles and positroid varieties*, Proceedings of the London Mathematical Society **130** (2025), no. 5, e70054. DOI: 10.1112/plms.70054. 実際の主張の確認は arXiv:2404.03935v2 (2025-08-05) を使う。

- https://arxiv.org/abs/2404.03935
- https://arxiv.org/html/2404.03935v2
- §2.2, Lemma 2.2.1 and Proposition 2.2.2: CY曲線C上のendosimple bundle ξとvolume formから、V=Ext^1(ξ,O_C)に対してGr(d,V)上のFO Poisson構造を構成。点は 0→W*⊗O_C→E→ξ→0, dim W=d の拡張で表す。
- 特に滑らかな楕円曲線Cとdegree 5 line bundle LからGr(2,5)上のPoisson構造が得られる。定理そのものを本研究の新規結果としない。
- **重要な訂正**: arXiv abstractのCommentsが旧Theorem 3.2.1の誤りを明記。v2 Theorem 3.2.2は、長さnのKodaira cycle上のmultidegree(1,...,1)のLに付随するFO括弧について
  \[
  2\Pi_{W,L}=\sum_{i<j}\chi(E_{ij})\wedge\chi(E_{ji})+\sum_{i<j}\chi(E_{ii})\wedge\chi(E_{jj})
  \]
  と述べる。標準括弧そのものではなく、Cartan bivectorでtwistした標準括弧である。Wileyの検索表示・刊行版・関連論文の古い引用には訂正前の主張が残っている。
- Remark 3.2.1: 可換代数群によって不変なPoisson bivectorにはLie algebraのwedge^2によるtwistを加えられる。T-leavesは変わらない。
- この論文のsymplectic leavesの分類は特定のFO/twisted standard bracketについての分類。全Poisson tensorsの分類と混同しない。

楕円族のgeneric nondegeneracyについての本研究で検討可能な直接的方針: degree5, rank3, determinant Lのstable bundle Eを取り、genericな2 global sectionsからO_C^2 subbundleを作る。固定middle term Eの拡張空間がsymplecticであることからopen symplectic leafを得られるはず。ここでは詳細のrank formula、存在、葉の局所性を未検証としている。

## 4. 名前による混同を避けるべき論文

N. Markarian and A. Polishchuk, *Compatible Poisson Brackets Associated with Elliptic Curves in G(2,5)*, SIGMA **20** (2024), 037, 19 pp. DOI: 10.3842/SIGMA.2024.037. arXiv:2310.18759v3.

- https://arxiv.org/abs/2310.18759
- https://sigma-journal.com/2024/037/sigma24-037.pdf
- 主対象はP^4上のFO Poisson brackets。Gr(2,5)はそれらに対応する楕円曲線をlinear sectionとして実現するambient variety。Gr(2,5)上のPoisson構造そのものの全分類ではない。

## 5. Log symplectic の確実な制約

R. Lima and J. V. Pereira, *A characterization of diagonal Poisson structures*, Bulletin of the London Mathematical Society **46** (2014), no. 6, 1203–1217. DOI: 10.1112/blms/bdu074. arXiv:1312.3596v2.

- https://arxiv.org/pdf/1312.3596
- Theorem 1: dimension even ≥4, Fano, Pic≅Z, generically symplectic, reduced simple normal crossing degeneracy divisorという仮定の下ではXはprojective spaceでPoisson構造はdiagonal。
- 従ってGr(2,5)上のlog symplectic構造にはSNC degeneracy divisorは存在しない。
- 本研究固有の既知定理適用として明記すべきで、新規の一般定理ではない。

Gr(2,5)での短い独立したChern character証明も可能。S*のChern rootsをa,bとすると、H=a+b, p=ab, T=S*⊗Qなのでch(T)=5ch(S*)−ch(End S)。したがって6ch_3(T)=5(H^3−3Hp)。一方SNC log symplecticならlog tangent≅log cotangentとresidue exact sequenceから6ch_3(T)=Σ d_i^3 H^3となる。H^3とHpはH^6で独立なので矛盾。H^3=σ_3+2σ_21, Hp=σ_21を用いれば係数が直ちに矛盾する。この計算は未実行の独立代数計算であるが、記号的に導出済み。

## 6. 2026年の最新関連研究（T不変分類の比較に必要）

J.-H. Lu and M. Matviichuk, *Deformations of T-log-symplectic log-canonical Poisson structures and symmetric Poisson CGL extensions*, arXiv:2503.05644v2 (2026-04-27).

- https://arxiv.org/abs/2503.05644
- https://arxiv.org/html/2503.05644v2
- Theorem 4.4.3: symmetric Poisson CGL extensionsの分類。指定したtorus actionとlog-canonical partを出発点とする。
- Theorem 6.3.1: generalized Schubert cells上の標準Poisson構造はlog-canonical partのmaximal normalized admissible deformation。
- 全global holomorphic Gr(2,5) T不変Poisson schemeの12成分・被約性を述べるものではない。本稿の結果がこの理論の容易な帰結かは、global extension条件を比較して判断する必要がある。

Z. Liu and D. Voloshyn, *Belavin–Drinfeld bivectors and Poisson deformations*, arXiv:2611.21263v1 (2026-11-16).

- https://arxiv.org/abs/2611.21263
- https://arxiv.org/html/2611.21263v1
- Theorem 1.1: rectangular matrices Mat_{n×m}上でaperiodic BD pairとT-log-symplecticityを同値にし、そのBD bivectorを特定のT不変変形として特徴付ける。Poisson birational mapも構成。
- 全global Gr(2,5) T不変括弧の分類ではない。矩形行列chartに制限して比較する際は参考になる。

## 7. 標準構造の巡回・二面体対称性

M. Yakimov, *Cyclicity of Lusztig's stratification of Grassmannians and Poisson geometry*, in *Noncommutative Structures in Mathematics and Physics*, pp. 258–262, Royal Flemish Academy of Belgium for Sciences and Arts, 2010. arXiv:0902.2181v1 (2009-02-12)。刊行情報は著者の研究一覧・CVとも照合した。

- https://arxiv.org/html/0902.2181v1
- https://yakimov.sites.northeastern.edu/research/
- Theorem 1.1: 標準Poisson構造上でcycle c=(12...n)の作用はPoisson automorphism。
- Corollary 1.2: 最長元によるreversalはanti-Poissonであり、dihedral group I_2(n)と対角torusの半直積がPoisson/anti-Poisson automorphismで作用する。
- 証明の(2.1)は sum_{i=2}^n χ(E_{1i})∧χ(E_{i1})=0 を与える。これは標準bivectorの巡回不変性の直接的な関係式。
- Gr(2,5)での12=(5−1)!/2という枝の列挙では、巡回と反転による同一視は既知の対称性として引用できる。この論文はprojective stabilizer全体がdihedral群に等しいことや、T不変Poisson構造が12族に尽きることまでは主張しない。

## 8. 本研究の成分との照合と文献確認の限界

Lu–Matviichuk v2 と Liu–Voloshyn v1 の本文を照合した限り、Gr(2,5)上のglobal Poisson scheme、その27次元既約成分、全T固定schemeの12枝・被約性・Cohen–Macaulay性・Hilbert級数に相当する定理は見つからない。Lu–Matviichuk Theorem 4.4.3はtorus action dataとlog-canonical partを指定したsymmetric Poisson CGL extensionsのcoordinate-rescalingによる分類、Liu–Voloshyn Theorem 1.1はaperiodic Belavin–Drinfeld matrix bracketsのadmissible deformationについての最大性である。これらの分類をprojective Grassmannianの全global bivectorsへそのまま適用することはできない。全global extension条件を調べ、仮定との対応を示す追加の議論が必要になる。

全T不変Poisson schemeが12本のA^7の合併で共通A^6を持つ、という具体的な主張は今回の一次文献・検索では見つからなかった。ただしこれだけで新規性が確定したとはしない。既知の標準族・Cartan twists・cyclic/dihedral symmetryを明示的に引用し、本研究の追加部分を網羅性とscheme構造に限定して説明するのが適切。

推奨する論文内の書き分けは、「標準構造・Cartan twistおよび巡回対称性は先行研究の結果」「本稿では固定した最大torusに対する全不変解の網羅性とscheme構造、およびそのG飽和の成分性を証明」「これらの具体的な結論の新規性の最終確認、および非T不変部分を含む全成分分類は未完了」である。最後の二つを同じ意味の未完成として扱わない。

## 9. rank 2のrational familyと制限写像

V. Benedetti, D. Faenzi and A. Muniz, *Codimension one foliations on homogeneous varieties*, Advances in Mathematics **434** (2023), 109332, 45 pp. DOI: 10.1016/j.aim.2023.109332. arXiv:2209.06487v2 (2023-02-09).

- https://arxiv.org/html/2209.06487v2
- §2.1, formula (6): Euler vector field Rとのcontractionにより、H^0(Ω^p_{P(V)}(p+1))をwedge^{p+1}Vと同一視する。
- **Lemma 3.5**: cominuscule X⊂P(V)に対し、restriction H^0(Ω^p_{P(V)}(d+p+1))→H^0(Ω^p_X(d+p+1)) はp≥1,d≥0で全射。
- Gr(2,5),p=4,d=0では双方の次元が252なので、wedge^5H^0(O_X(1))→H^0(Ω^4_X(5))≅H^0(wedge²T_X)の同型はこの既知補題と次元計算から従う。単独で新しい一般定理として扱わない。
- arXiv IntroductionのTheorem A(i)にはtwistがd+2と書かれているが、Lemma 3.5本体はd+p+1である。引用は補題本体の正確な仮定に従う。
- 論文のfoliation分類部分はcodimension one。Gr(2,5)のcodimension4 rational familyや全Poisson scheme内での成分性を述べてはいない。

写像の名称について: 通常のGaussian–Wahl mapはp=1のwedge²H^0(L)→H^0(Ω¹⊗L²)。今回のp=4の外積版を同じ名で呼ぶ慣習の確実な一次文献は確認できなかった。本文では「Euler contractionとPlücker埋込への制限による写像」と定義すれば曖昧さがない。higher Gaussian mapは曲線の高階微分を用いる別の写像を指す場合が多いので、名称だけに依存しない。

F. Cukierman, J. V. Pereira and I. Vainsencher, *Stability of foliations induced by rational maps*, Annales de la Faculté des Sciences de Toulouse. Mathématiques (6) **18** (2009), no.4, 685–715. DOI: 10.5802/afst.1221.

- https://www.numdam.org/item/10.5802/afst.1221.pdf
- §1.5, equation(1.3)はω=ι_R(dF_0∧...∧dF_q)という標準的なrational foliation構成。
- Theorem 1.2 (詳細版Theorem 3.1): P^r上で1≤q≤r−2のquasi-homogeneous rational mapsからのfoliationsはgenerically reducedな既約成分をなす。
- 今回のwedge^5のdecomposable tensorsの像は、P^9のdegree0/codimension4 rational foliationsをGr(2,5)に制限する標準構成である。しかし同定された252次元全bivector空間における**全Poisson schemeの成分性**はCPVの定理から直接には従わない。Grへの制限で増える解と、rankが上がるPoisson変形を排除する必要がある。

## 10. rank 2分類で無視できない既知の族と障害

V. Benedetti, C. Kuster and A. Muniz, *Minimal-Degree Foliations on Cominuscule Grassmannians*, Bulletin of the Brazilian Mathematical Society, New Series **57** (2026), article 47. DOI: 10.1007/s00574-026-00533-3. arXiv:2604.05553v2 (2026-04-28), 刊行日2026-10-10。

- https://arxiv.org/html/2604.05553v2
- https://link.springer.com/article/10.1007/s00574-026-00533-3
- Proposition 3.3は一般Gr(k,n)におけるΩ^pの最小twistを計算。Gr(2,5),p=4ではl(4)=4で、H^0(Ω^4(4))≠0。Poissonに対応するΩ^4(5)は最小twistそのものではない。
- Theorem 5.1をk=2,n=5,d=e=2に適用すると、Flag(1,5,V)=P(V)で添字づけたGr(2,V)→Gr(2,V/W_1)のfibersからなるrank2 foliation族が得られる。接束はW_1⊗S*でdetはO(1)（定数因子を除く）。従って各foliationのdeterminantに属する任意の大域切断からrank2 Poisson bivectorを作ることができる。
- この論文は高codimensionで作った例の全分類・既約成分性を未解決と明記する。全rank2構造を分類する定理とは読まない。

さらに、全rank2 Poissonが前節のrational familyに属するという主張には、次の直接的な反例の仕組みがある。Gr(2,5)の最大torus Tの一般軌道は4次元。Lie(T)の2平面aを、aを消す非零の整数characterがないように選び、基底H_1,H_2からπ=χ(H_1)∧χ(H_2)を作る。このπはrank2 Poissonだが、葉のZariski閉包は一般4次元T軌道である。一方、rational familyの非零元は線形形式の比からなる4つの代数的に独立な有理Casimirを持ち、葉の閉包は2次元である。従って一般toral rank2 bivectorはそのrational familyには属さない。この議論は本メモでの直接的推論であり、上記文献から引用した全分類結果ではない。

## 11. Belavin–Drinfeld分類の出典と正規化

A. A. Belavin and V. G. Drinfeld, *Solutions of the classical Yang–Baxter equation for simple Lie algebras*, Functional Analysis and Its Applications **16** (1982), no.3, 159–180. DOI: 10.1007/BF01081585. ロシア語原著はFunktsional. Anal. i Prilozhen. **16** (1982), no.3, 1–29。

- 書誌情報: https://www.mathnet.ru/eng/faa1636
- 読んだ原著PDF: https://www.mathnet.ru/links/e807b5f357788bf5bfddc8db057621fc/faa1636.pdf
- §6.4, Theorem 6.1は非退化な**三角関数型のspectral-parameter solutions**を扱う。Lemma 6.1、式(6.6),(6.7)にadmissible tripleとCartan affine parameterの条件が現れる。
- この定理を説明なしに「定数CYBE解の分類そのもの」と呼ばない。

A. A. Belavin and V. G. Drinfeld, *Triangle equations and simple Lie algebras*, Soviet Scientific Reviews, Section C: Mathematical Physics Reviews **4** (1984), 93–165, Harwood Academic Publishers, Chur.

- 著者自身の機関の業績一覧で書誌情報を確認: https://www.itp.ac.ru/en/persons/belavin-aleksander-abramovich/
- 定数のnon-skewsymmetric CYBE分類について、現代の一次論文が一貫して挙げる原典はこちら。
- **1984年原典の全文は今回取得していない**。原典定理番号を推測して引用しない。定理の明示的な現代表記は、本文を確認済みのLiu–Voloshyn [LV26], Definition 2.1、Theorem 2.2に従える。

以下は[LV26]の正規化を本研究へ移す計算である。$x\wedge y=x\otimes y-y\otimes x$とし、$\Omega$を固定した非退化不変対称形式のCasimir tensorとする。分類対象は

\[
\operatorname{CYB}(r)=0,\qquad r+r^{21}=\Omega.
\]

ここで「非退化」は対称部分の非退化性であり、Grassmannian上に誘導されるPoisson bivectorの各点でのrankに関する条件ではない。$r$自体はskewsymmetricではない。skew part $A=(r-r^{21})/2$はmodified CYBEを満たす。そのSchouten bracketは固定した不変Cartan trivectorの倍数になる。係数はSchouten bracketとtensor/exteriorの正規化に依存するため、異なる文献の係数を混ぜない。

BD tripleはsimple rootsの部分集合間のnilpotent isometry $\tau:\Gamma_1\to\Gamma_2$である。$r_0=\Omega_{\mathfrak h}/2+a$とおくと、[LV26, (2.2),(2.3)]の条件は

\[
a\in\wedge^2\mathfrak h,\qquad
\iota_{\tau(\alpha)-\alpha}a=-\frac12(h_\alpha+h_{\tau(\alpha)})\quad(\alpha\in\Gamma_1).
\]

$h_\alpha$は固定形式を通じてroot $\alpha$に対応するCartan元。$\mathfrak{sl}_5$ではtrace formを使えば$h_{e_i-e_j}=E_{ii}-E_{jj}$である。ここでcontraction $\iota_\eta$はtensorの第一因子に$\eta$を代入する規約である。

単矢印$\alpha\mapsto\beta$の場合、[LV26, (2.5)]を展開すると

\[
r_{\mathrm{BD}}=r_0+\sum_{\gamma>0}e_{-\gamma}\otimes e_\gamma
  +e_{-\alpha}\wedge e_\beta.
\]

従って本研究の$r_{\mathrm{std}}=\sum_{i<j}E_{ij}\wedge E_{ji}$に合わせて$-2\lambda A$を取ると

\[
-2\lambda A=\lambda r_{\mathrm{std}}+s-2\lambda Q,
\quad s=-2\lambda a,\quad Q=e_{-\alpha}\wedge e_\beta,
\quad\iota_{\beta-\alpha}s=\lambda(h_\alpha+h_\beta).
\]

$\lambda\ne0$かつ$Q$の係数が非零の範囲ではtorus共役で$-2\lambda Q$を任意の$tQ$に変えられる。$\lambda=0$はtriangular CYBEへの境界、$t=0$は非自明BD tripleからtrivial tripleへの退化であり、前者まで非退化BD分類で網羅したと説明してはならない。

研究中の座標との対応は次の通り。$H_i=\rho(E_{ii})$ ($1\le i\le4$)を基底とし、$s=\sum_{i<j\le4}s_{ij}H_i\wedge H_j$と書く。

| type | $\alpha,\beta$ | $w=\beta-\alpha$ | $\iota_w s$ | $(s_{12},s_{13},s_{14},s_{23},s_{24},s_{34})$ |
|---|---|---|---|---|
| adjacent | $e_1-e_2,e_2-e_3$ | $(-1,2,-1,0,0)$ | $\lambda(H_1-H_3)$ | $(a,2a+\lambda,2b-c,a,b,c)$ |
| disjoint | $e_1-e_2,e_3-e_4$ | $(-1,1,1,-1,0)$ | $\lambda(H_1-H_2+H_3-H_4)$ | $(-a+b+\lambda,a+c-\lambda,b+c+\lambda,a,b,c)$ |

表の2本のcontractionは記号的に直接計算して確認した。したがって族そのものは既知のBD構成に由来する。一方、Grassmannianの全Poisson schemeにおける既約成分性はBD分類の結論ではない。

## 12. BD中心化群とGrassmannian上の成分性の違い

B. Kadets, E. Karolinsky, I. Pop and A. Stolin, *Classification of quantum groups and Belavin–Drinfeld cohomologies*, Communications in Mathematical Physics **344** (2016), no.1, 1–24. DOI: 10.1007/s00220-016-2622-y. arXiv:1303.4046v5。

- https://arxiv.org/pdf/1303.4046
- https://research.chalmers.se/en/publication/241819
- Theorem 1: $C_G(r_{\mathrm{BD}})\subset H$。
- Theorem 2: 中心化群は$H$の中で$\alpha(h)=\tau(\alpha)(h)$、すなわち$\tau$のstringsに沿ってroot charactersが等しい元からなる。
- $\mathfrak{sl}_n$における具体的な対角行列表示はLemma 4にもある。
- 原著のauthor orderはKadets, Karolinsky, Pop, Stolin。arXiv metadataだけはStolin, Popの順が入れ替わっているが、PDF表紙および刊行先情報に合わせる。

E. Karolinsky, *On Centralizers of Belavin–Drinfeld r-Matrices*, Journal of Mathematical Physics, Analysis, Geometry **21** (2025), no.3, 346–350. DOI: 10.15407/mag21.03.06。

- https://mag.ilt.kharkov.ua/index.php/jmag/article/view/1109
- https://mag.ilt.kharkov.ua/index.php/jmag/article/download/1109/jm21-0346e/1243
- Theorem 3.1: split simple groupのroot lattice $Q$とcharacter lattice $X$について、$X/Q\cong\prod_i\mathbb Z/m_i$なら中心化群はsplit torusと$\prod_i\mu_{m_i}$の部分群の直積。
- Corollary 3.2: 随伴型では$X=Q$なので中心化群は連結。特に$G=PGL_5$の単矢印BD tensorの中心化群は3次元torusである。

これらはLie algebraのtensor自体の安定化群である。Grassmannian上のbivectorは$\wedge^2\mathfrak{sl}_5\to H^0(\wedge^2T_X)$の像であり、この写像にはkernelがある。したがって像の安定化群が同じこと、異なるBD型の像が異なる成分に入ること、非r-matrix方向への変形がないことは、上記の中心化群定理からは直接には従わない。本研究での全252方向のJacobi接空間と安定化群計算は、それらの点を補うために必要である。

単矢印では$\dim G=24$、中心化torusは3次元、Cartan affine parametersは3次元、scaleは1次元なので、$r$-matrix空間での族の期待次元は$24-3+3+1=25$である。これをGr(2,5)の全Poisson schemeの25次元既約成分とする主張は、今回確認した一次文献では見つからない。Liu–Voloshynのmatrix-spaceのadmissible deformation最大性、Lu–Matviichukの指定CGL構造分類、Evens–Luの$\mathfrak g\oplus\mathfrak g$内のLagrangian subalgebrasの成分分類は、いずれも対象空間が異なる。**成分性の証明と新規性の最終確認は別の作業であり、後者は未確認とする。**

最後の比較の出典: S. Evens and J.-H. Lu, *On the variety of Lagrangian subalgebras, II*, Annales Scientifiques de l'École Normale Supérieure (4) **39** (2006), no.2, 347–379, DOI: 10.1016/j.ansens.2005.11.004, arXiv:math/0409236v2。Introductionと§2.11の対象は$\mathfrak g\oplus\mathfrak g$のLagrangian Lie subalgebrasの多様体$\mathcal L$である。https://www.numdam.org/article/ASENS_2006_4_39_2_347_0.pdf

## 13. 次の優先課題：楕円FO族とrational/Gaussian成分の比較

この節は**証明未完成の研究方針**であり、既存の定理や今回検証済みの主結果に含めない。特にFO族とGaussian成分の同一性、以下のrank公式の完全な証明、全楕円族の成分性は未完成である。

滑らかな楕円曲線$C$上のstable bundle $\xi$を$\operatorname{rk}\xi=3$, $\deg\xi=5$として、[HP25, §2.2]の拡張

\[
0\longrightarrow U\otimes\mathcal O_C\longrightarrow E\longrightarrow\xi\longrightarrow0,
\qquad\dim U=2
\]

を考える。$V=\operatorname{Ext}^1(\xi,\mathcal O_C)$は5次元で、その非退化な拡張類を$\operatorname{Gr}(2,V)$でparameterizeする。middle term $E$はrank5, degree5であり、一般には相異なるdegree1 line bundlesの直和となることが期待される。この存在問題に直接役立つ一次資料は次である。

H. Lange and P. E. Newstead, *Coherent systems on elliptic curves*, International Journal of Mathematics **16** (2005), no.7, 787–805. DOI: 10.1142/S0129167X05003090. arXiv:math/0411064v3。

- https://arxiv.org/pdf/math/0411064
- 著者自身の刊行情報: https://www.liverpool.ac.uk/~newstead/papers
- Introductionの主定理(iv): $n\ge2,k\ge1,\alpha>0$のとき、$G(\alpha;n,d,k)$の非空性は$(n-k)\alpha<d$かつ「$k<d$、または$k=d$かつ$(n,d)=1$」と同値。
- **Theorem 4.3**: 非空の場合はsmooth irreducibleで、一般のunderlying bundleは$\gcd(n,d)$個のpairwise nonisomorphic stable bundlesの直和。
- **Proposition 4.6**: $0<k<n$の一般coherent systemは$0\to\mathcal O_C^k\to E\to G\to0$の形で、$G$もpairwise nonisomorphic stable summandsからなるpolystable bundle。
- $(n,d,k)=(5,5,2)$、$0<\alpha<5/3$に適用すると、$E=L_1\oplus\cdots\oplus L_5$で$L_i$は相異なるdegree1 line bundles、商$G$はrank3degree5なのでstable、という拡張が存在する。**固定した任意の$\xi$の全拡張空間における一般性へ移す際の同定・支配性は、本文で別途説明する必要がある。**

### rank公式の候補と厳密化すべき箇所

$\mathcal B=\underline{\operatorname{End}}(E,U\otimes\mathcal O_C)$とする。[HP25, Lemma 2.2.1の証明, (2.3),(2.5)]には

\[
0\to U\otimes\xi^*\to\mathcal B\to
\underline{\operatorname{End}}\xi\oplus\operatorname{End}(U)\otimes\mathcal O_C\to0,
\]
\[
0\to\mathcal B\to\underline{\operatorname{End}}E\to U^*\otimes\xi\to0
\]

がある。$\xi$がpositive stableで拡張parameterがinjectiveなら$h^0(\mathcal B)=1$で、$\deg\mathcal B=-10$、Riemann–Rochから$h^0(\mathcal B^*)=11$となる。第二の列を双対化して得るconnecting mapのrankは$11-h^0(\operatorname{End}E)$となるはずであり、さらにGrassmannian tangentへの商で$\operatorname{End}(U)$による4次元を除けば

\[
\operatorname{rank}\Pi=7-h^0(\operatorname{End}E)
\]

が得られる。**この商の4次元部分がconnecting mapの像に含まれることを、HPのdiagramの各写像と一致させて完全に検証する必要がある。** 包含を示す候補は、extension class $e$と商$p:E\to\xi$が$e\circ p=0$を満たすことをSerre dualityに適用する議論である。$E=\bigoplus_{i=1}^5L_i$なら$h^0\operatorname{End}E=5$なのでrank2を予測する。rank1またはrank2のdegree5 bundle $\xi$ではmiddle termのrankが3または4となり、generic stable middle termを使えばrank6を予測する。これらは今回の独立した厳密rank計算ではない。

### Plücker一次式によるCasimir mapの候補

$Y=\operatorname{Pic}^1(C)$上で、$L\in Y$に対し

\[
A_L=H^0(C,\xi\otimes L^{-1}),\qquad B_L=H^1(C,L^{-1})
\]

とおく。rankはそれぞれ2と1であり、拡張から$A_L\to U\otimes B_L$が生じる。行列式は拡張parameterのPlücker一次式である。正規化したPoincaré bundleとFourier–Mukaiのrank/degree変換を使うと、$A$のdegreeは$-3$、$B$のdegreeは1となり、

\[
N=(\det A)^{-1}\otimes B^{\otimes2}
\]

のdegreeは5となる。このときdeterminantは5つのPlücker一次式を与え、$\operatorname{Gr}(2,5)\dashrightarrow\mathbb P H^0(Y,N)$という写像が得られるはずである。その零点集合は$H^0(E\otimes L^{-1})\ne0$となる$L$で決まり、middle term $E$の同型類のみに依存する。従って、fixed-middle-term symplectic leavesの記述を使えばCasimir mapの候補となる。

次に必要なのは、(a) 上のfamilyとdegree計算を正規化を含めて厳密に構成する、(b) 得られる5つのPlücker一次式の独立性と写像のgeneric rank4を示す、(c) common kernelのrank2 foliationがGaussian族のものと一致し、そのbivectorとの比が定数となることを示す、という3点である。特にbase elliptic curveと元の$C$の同定にはdual Grassmannianの取り違えを避ける必要がある。

### 非可換Grassmannianの既知構成との比較

E. M. Rains, *Filtered deformations of elliptic algebras*, arXiv:2107.13540v2 (2022-02-17)。刊行先は *Hypergeometry, Integrability and Lie Theory*, Contemporary Mathematics **780** (2022), 95–154, DOI: 10.1090/conm/780/15689（刊行情報は関連一次論文の文献表とも照合；この調査で直接読んだ本文はarXiv v2）。

- https://arxiv.org/html/2107.13540v2
- §2, Example 2.5直後のRemarkの末尾は、elliptic algebraのuniversal deformationの可換極限としてdegree5の場合に$\operatorname{Gr}(2,5)$が現れ、twistによりその非可換変形を得ると述べる。
- したがって「楕円曲線からGrassmannianの非可換変形を作る」ことを本研究の新規な一般構成として扱わない。
- この非可換変形のsemiclassical bivectorが本研究のGaussian族と一致するか、上記のrank3degree5 FO族と一致するかは今回未検証。本文にGr(2,5)の全Poisson schemeにおける26次元成分性の定理は見つからない。5つの中央変数とGaussianのPlücker Casimirの比較が有効な次の手順である。

## 14. 現在の主結果に対する新規性照合の範囲

主研究側では17個の$r$-matrix型成分とGaussian26次元成分の計18成分を明示し、Cremmer–Gervais型の点がそれらの全閉包の外にあることから全成分数の下界19を得ている。**この文献ノートは主研究側の証明書を再検証したものではない。** 主張の正確な仮定・型・次元・検証状態は主原稿と再現コードを正本とする。

文献比較としての結論は次の通り。

- BD triples、Cartan parameters、modified CYBE、Lie algebra上での安定化torusは既知。これらから作るGrassmannian上の各族の存在も、新規性をそのまま主張すべき部分ではない。
- 本研究の追加的な結論は、Grassmannian上の**全大域bivector252方向**における成分性、像の安定化群、異なる型の成分の区別、Gaussian成分性、全T固定schemeの網羅性とscheme構造、および全成分数の具体的な下界にある。
- これらの18明示成分・下界19に相当する主張を、確認済みのBD、GSSV、Yakimov、Lu–Matviichuk、Liu–Voloshyn、Hua–Polishchuk、foliation文献で見つけていない。**検索で見つからないことは新規性の証明ではなく、包括的な新規性の最終確認は未完了**とする。
- 特にGaussian構成の基礎となる制限同型は[BFM23, Lemma 3.5]、rational foliation構成は[CPV09]、楕円Grassmannian Poisson構成は[HP25]、非可換変形は[Rains22]に先行する。
- Cremmer–Gervais型の残りの成分の完全な記述、BD退化の全包含関係、楕円FO族との同定、全Poisson構造の網羅性はこの文献調査では解決していない。これらを今回の確定済み分類と混同しない。

