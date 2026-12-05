# Gr(2,5) Poisson: current literature comparison

確認日・版: 2026-12-06。一次資料本文・定理・版を確認したものを以下に記す。BibTeX項目は隣接ファイル `literature.bib` に置く。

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
- 全global holomorphic Gr(2,5) T不変Poisson schemeの12成分・被約性を述べるものではない。今回の候補結果がこの理論の容易な帰結かは、global extension条件を比較して判断する必要がある。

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
- Gr(2,5)での12=(5−1)!/2という候補枝の列挙では、巡回と反転による同一視は既知の対称性として引用できる。この論文はprojective stabilizer全体がdihedral群に等しいことや、T不変Poisson構造が12族に尽きることまでは主張しない。

## 8. 本研究の候補成分との照合と文献確認の限界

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

