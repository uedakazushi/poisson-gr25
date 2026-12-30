# Gr(2,5) Poisson: current literature comparison

確認日・版: 2026-12-30 / v0.112。一次資料本文・定理・版を確認したものを以下に記す。BibTeX項目は [references.bib](../papers/references.bib) に置く。未検証の比較・推論は、その箇所で区別する。楕円FOの階数公式・Čech式・theta groupによる純CG成分との同定の証明と更新した文献比較は [elliptic_geometry.md](elliptic_geometry.md) および主原稿 `sec:elliptic` を正本とする。

## 一次中心とアフィン平面のコンパクト化

[商曲面の開部分](rank_four_affine.md) について、[Palka, arXiv:0806.3110v4](https://arxiv.org/pdf/0806.3110v4) の Proposition 3.3(iii) を確認した。特異な有理ホモロジー平面で滑らかな部分の対数小平次元が負の場合の二つの選択肢を使う。滑らかな場合の宮西・杉江の定理は [Dubouloz–Kishimoto, arXiv:1408.1328v1](https://arxiv.org/pdf/1408.1328v1) Theorem 2 とその証明によって確認した。宮西・杉江の原論文の本文は未確認である。

[Mondal, arXiv:1307.5577v4](https://arxiv.org/pdf/1307.5577v4) の Definition 2.8、Theorem 3.2、Proposition 3.4、Theorems 4.6, 7.2 による原始コンパクト化の記述、座標の正規形、標準因子の公式を用いる。ここでは境界による全切断環であることを確認し、商の重複度による根を加え、最高極の計算から境界の四次式を得る。さらに [制限した二次式の鉛筆に対する条件](rank_four_quadratic_lift.md) は Poisson 括弧の一次変形から導いた。

## 不変素因子と最小捩りの葉層

[Campana, Orbifoldes géométriques spéciales et classification biméromorphe des variétés kählériennes compactes, arXiv:0705.0737v8](https://arxiv.org/pdf/0705.0737v8) の Définition 3.2 では、射の底の素因子を支配する成分の重複度の下限から基底因子を定める。[階数四の商](rank_four_quotient.md) では有理写像の定義域で支配する成分がただ一つになるモデルを選んだ。解消で生じる例外因子の重複度を加える操作はしていない。法層の行列式は元の多様体で余次元一の計算により求めた。

[Hausen–Süß, The Cox ring of an algebraic variety with torus action, arXiv:0903.4789v4](https://arxiv.org/pdf/0903.4789v4) の Theorem 1.1 はトーラス作用の幾何学的商から元の Cox 環を記述する。素因子の式に根を加える関係は共通する。ここで復元する環は錐の斉次中心であり、トーラスの作用を仮定していない。次数の完全列から重複度の互いに素性と表示の単射性を直接導いた。

[次数零の葉層](rank_four_minimal.md) について、Benedetti–Kuster–Muniz の Theorem 4.1 と Theorem 4.3(ii) 直後の記述を区別した。後者が用いる余次元二の有理写像について、線形射影との双有理同値を示した。Borel 固定点で相対一形式を積分する証明は射影スキームの一致も与える。余次元二の Lagrange Grassmannian は同文献 §5.2 の射影から反例を構成できる。独立の先行結果の有無については引き続き調査する。

## 階数四のホロノミーと相対的な代数性判定

[Balaji–Kollár, Holonomy groups of stable vector bundles, arXiv:math/0601120v1](https://arxiv.org/pdf/math/0601120v1) の Definition 19、Theorem 20 と階数四の表を照合した。反射的層の局所自由な開集合で構造群を縮小し、その開集合の単連結性と Theorem 20(3) の最小性から連結性を得る。連結かつ既約で斜交形式を保つときの候補は標準表現と二次元表現の三次対称冪である。後者の排除にはこの研究の [直線族](rank_two_degree.md) を用いた。

[Höring–Peternell, Algebraic integrability of foliations with numerically trivial canonical bundle, arXiv:1710.06183v2](https://arxiv.org/pdf/1710.06183v2) の Theorem 1.1 と Corollary 1.2 を照合した。後者は単連結な滑らかな射影多様体で、第一 Chern 類が零、第二 Chern 類が非零、全反射的対称冪が安定な可積分反射的部分層に適用する。単に半安定なときはこの系を適用できない。[相対的な判定](rank_four_algebraic.md) では Druel の対角に沿う方法を、代数的な部分葉と横断切断の関係に変更し、商の対称冪だけを評価する。

[余次元二の次数零](rank_four_minimal.md) について下記 Benedetti–Kuster–Muniz の v2 本文第12〜13頁と第14頁の Question 5.1 を再確認した。第13頁冒頭で述べられた Theorem B の第二の場合の期待に対し、通常の Gr(2,N) で余次元二の葉層が線形射影から来ることの証明案を与えた。次元五での接空間の張る線形空間の計算、任意次元への延長は別ノートで証明する。これらの結果の新規性の最終判断は保留する。

## 安定な階数二葉層の代数的可積分性

Stéphane Druel, [A decomposition theorem for singular spaces with trivial canonical class of dimension at most five, arXiv:1606.09006v1](https://arxiv.org/pdf/1606.09006v1)。本文第18頁の Theorem 6.1 と Remark 6.4、第24頁の階数二の議論、第26〜27頁の Proposition 8.4 を確認した。[一般階数二の有理商](rank_two_algebraic.md) において、傾き零の階数二反射的層の双対に Theorem 6.1 を適用する。準エタール被覆上での安定性は分岐の純性と単連結性から従う。第二 Chern 数が零になる選択肢は一般完全交叉曲面での平坦性により除かれ、階数三の選択肢もない。残る反射的対称冪の切断の消滅を Proposition 8.4 に入れる。第3頁の Theorem 1.6 には接層の直和分解の仮定があり、それを直接適用していない。これら二つの判定では周囲の次元を五以下とする仮定はない。

[非可換二次元 Lie 部分代数と射影の型](sixfold_affine_pairs.md) 以外の一般階数二成分に対する制限、五・六様体での行列式の自明性、有理中心からの復元と一様次数の議論は [主原稿の証明](../papers/sections/rank-two-algebraic.tex) を参照。消滅と代数性の判定は上記の既知定理である。ここでの適用や各帰結の文献全体に対する新規性は断定しない。

[直線の分解型・次数評価](rank_two_degree.md) では同論文 Proposition 8.4 の証明の対角と法束の構成を用いた。一次資料の定性的な代数性判定と、ここで行う切断数の先頭係数・Chow 座標の次数の計算を区別する。特に $H_1+H_2$ の対角への制限は $2H$ なので $t$ 倍のときの捩りは $2t$ として直接数えた。

[錐の第一積分](rank_two_cone.md) に関連し、[Gualtieri–Pym, arXiv:1203.4293v1](https://arxiv.org/pdf/1203.4293v1) §4.2、14頁の可逆な Poisson 加群による次数環の括弧と Atiyah 代数への持上げを再確認した。次数環の括弧自体は既知の構成である。階数と Jacobi 式のイデアルの比較、一次中心を測る三次テンソル、被約一点への延長判定は本文で別に証明する。文献全体に対する優先性は未確認である。

## 二元形式の鉛筆と Wronski 写像

[Purbhoo, arXiv:0902.1321v3](https://arxiv.org/pdf/0902.1321v3) の §1.1、特に2頁の Theorem 1.1 を確認した。Wronski 写像の有限平坦性は Eisenbud–Harris の結果として記載されている。ここでの入力は $d=2,\ n=m+1$ で、射の次数は Grassmannian の Plücker 次数から得る。Eisenbud–Harris 原論文についてはこの確認は二次資料経由である。実根と被約性に関する Theorem 1.2 は用いない。

[旗上の構成](sixfold_split_binary.md) では各直線上で別々に逆像を取ることに加えて、全直線にわたる有理的選択が必要となる。Poisson 退化因子の行列式表示、第二 Chern 類による次数の上界、二次の分岐式の分解条件は主原稿で証明した。この比較から文献全体に対する新規性は断定しない。

## 旗多様体の相対次元一の射と水平持上げ

[Pym, arXiv:1701.08852v1](https://arxiv.org/pdf/1701.08852v1) の Exercise 2.11 の直後（19頁）、Exercise 3.11（36〜37頁）と第5節を確認した。射影直線束上の Poisson 構造を底の Poisson 構造と Poisson 加群から構成する原理、特に曲面上で退化因子に沿って極を持つ平坦接続から正則な水平持上げを得る構成は先行する。Pym が参照する Polishchuk, *Algebraic geometry of Poisson brackets*, §6 はこの比較では二次資料経由である。[Gualtieri–Pym, arXiv:1203.4293v1](https://arxiv.org/pdf/1203.4293v1) の §4.1 は平坦 Poisson 接続を定義し、§4.2 は可逆な Poisson 加群から双対直線束の全空間への括弧を与える。

[本稿の持上げ](../papers/sections/sixfold-split-flag.tex) では、相対次元一の滑らかな射と指定した関数の比から出発する。必要な正則性を、相対微分の零因子と底の逆形式の留数によって、底が任意偶数次元のときに判定する十分条件を証明した。さらに点と直線の旗で、別の射影の余接核が各方向空間の有理関数の安定化 Lie 代数に入ることを使う。底の開集合に縮めるのはこの別の射影に関してであり、もとの射影直線束全体で正則な平坦接続を得たとは限らない。この照合で持上げそのものの新規性は主張しない。

## 余次元二の特異台と第三 Chern 指標

[Pym, arXiv:1507.05668v1, Theorem 3.1](https://arxiv.org/pdf/1507.05668v1) の (2) は $c_1c_2-c_3$ の台を与える。(3) の基本類との等式にはコンパクト性に加え特異台の次元が $2n-3$ であることが必要である。[特異曲線の補正式](../papers/sections/sixfold-split-cost.tex) の場合には $2n-2$ 次元の特異台を持つ。対数接層の導来双対と通常の双対の差を三様体切断上の有限長層で測り、被約曲線の Euler 標数と併せて局所項を計算する。

[特異直線の排除](../papers/sections/sixfold-split-line.tex) で三重層を吹き上げる際には [Greb–Kebekus–Kovács–Peternell, arXiv:1003.2913v4, Theorem 1.5](https://arxiv.org/pdf/1003.2913v4) を適用する。非 klt 軌跡が退化因子全体なので、対数的解消上でその被約全逆像に沿う対数形式への延長が得られる。例外因子での非退化性は三重層の余次元と最高外冪の位数から別に確認した。下記の正規交差の変形定理を重複度三の一般の特異点に適用してはいない。以上は適用範囲の照合であり、補正式や分類結果の新規性判定は未了である。

## 退化因子の変動と分裂成分

[Matviichuk–Pym–Schedler, arXiv:2010.08692v2](https://arxiv.org/pdf/2010.08692v2) の Corollary 4.20 と Proposition 5.2 は正規交差のときに二次 Poisson コホモロジーを補集合の二次コホモロジーと平滑化可能な層の寄与で与える。[変動定理](sixfold_lc_rigidity.md) では余次元三以上の特異点を許すため、通常二重交叉までを残して固定多様体上の変形の単射を示し、被約族の一般点で平滑化の寄与が消えることを使う。任意の対数的標準な対で同論文の変形空間全体の記述が成り立つとは仮定しない。

[Kollár–Xu, arXiv:1503.08320v2](https://arxiv.org/pdf/1503.08320v2) の最大交叉の場合の有理連結性と [Ravindra–Srinivas, Theorem 1](https://arxiv.org/pdf/math/0511134v1) の正規多様体の因子類群の切断定理は、[二枝の交点行列](sixfold_split_matrix.md) の計算に用いた。四様体の [六次元支持](fourfold_euler_six.md) では Hitchin の六次元三形式の二次共変量を用いる。各応用の先行性の確定はなお必要である。

## 正規な退化因子と平面族からの対称性

[正規化上の作用の降下](../papers/sections/sixfold-prime-unique.tex) は節点曲線の双対化層の留数表示と随伴公式を使う。二枝での差に対し、次数を一つ上げた評価の独立性を二度使って錐の接ベクトルを消す。これにより本稿の対数的標準な既約退化因子の一意復元を示す。一般の対数的標準な対の延長定理だけから一意性が従うとはしていない。

[Pym, arXiv:1507.05668v1](https://arxiv.org/pdf/1507.05668v1) の Definition 4.2、Theorem 4.5、Table 1 から、楕円型の一般点で Weinstein 分解の後の横断型と重みを使う。六次元で全ての特異点が純楕円型であるという仮定は置かない。[正規な場合の分類](sixfold_normal_bring.md) では三次元成分に対する正則一形式を取り、$\widetilde E_7$ 型から平面族を特定する。

[Atiyah 1957, Theorem 7 直後の Corollary (i)](https://math.berkeley.edu/~nadler/atiyah.classification.pdf) は互いに素な階数と次数での安定束の一意性、[Mumford 1966, §1](https://pazuki.perso.math.cnrs.fr/index_fichiers/Mumford66.pdf) は平行移動の交換子の入力となる。これらの定理と、[平面に接する全双ベクトル場への作用の自明性](../papers/sections/sixfold-normal-bring.tex) を区別する。後者には相対双ベクトル場への制限と残る核の連結準同型が必要である。正規な因子と Bring 曲線の同値や四族の尽性の先行性については引き続き調査する。

## 三次元二次超曲面上の葉層と持上げ

[Loray–Pereira–Touzet, arXiv:1112.3871v3](https://arxiv.org/pdf/1112.3871v3) の Proposition 3.7、Theorems 4.1, 5.2, 9.1、Propositions 5.3–5.5 と Table 1 を [第20固定平面の水平射影](fivefold_fixed_001_horizontal.md) に用いる。三成分の分類とスピノル束への持上げ可能性を区別する。Table 1 における Rat(1,2) の次元は [パラメータの冗長性を除いた射影次元](../papers/sections/fivefold-fixed-001-bound.tex) で数え直した。Log(1,1,1) にも三超平面と射影留数から得る上界13を使い、Aff の上界には Theorem 5.2 の一般軌道の記述を使った。

[六様体の非正規な場合の分類](sixfold_linear_leaves.md) で用いる基礎結果は最小次数曲面の分類と Atiyah の楕円曲線上の束の分類である。[Eisenbud–Green–Hulek–Popescu, arXiv:math/0404517v5, Theorem 0.1](https://arxiv.org/pdf/math/0404517v5) と [Brodmann–Schenzel, arXiv:math/0506277v2, §1](https://arxiv.org/pdf/math/0506277v2) で古典的な Del Pezzo–Bertini の分類の適用範囲を照合した。曲面では線形平面と二次曲面を含み、円錐の場合も残す。平面族の完備系への移行、余法線と付点入射、特殊ファイバーで失う次数は本文で証明した。これらの手法や個別の補題について先行研究全体に対する優先性は未確認である。

## 正規化のトーラスと双対複体

[Harder, arXiv:2005.11367v1, Proposition 3.9](https://arxiv.org/pdf/2005.11367v1) は単純正規交差で対数シンプレクティック形式が純重みのときの双対複体の次元を与える。[Kollár–Xu, arXiv:1503.08320v2, Proposition 19](https://arxiv.org/pdf/1503.08320v2) では dlt な対数 Calabi–Yau 対から非単線織多様体への支配有理写像に対し、係数一の各成分が底を支配する。両方の本文と仮定を確認した。

[今回の論証](../papers/sections/sixfold-normal-torus.tex) は対数的標準な対の解消後の非退化性や、正規化が dlt であることを仮定しない。法錐への特殊化とトーラス方向での留数、補集合の混合 Hodge 構造を組み合わせる。先行研究全体に対する優先性は未確認である。

## 準平行移動と平行場

[de Bondt, Quasi-translations and singular Hessians, arXiv:1501.05168v1](https://arxiv.org/pdf/1501.05168v1) の本文で Proposition 1.3 と Theorems 5.2, 5.3 を確認した。多項式写像 $H$ が $dH(H)=0$ を満たすことは $H(x+tH)=H(x)$ と同値である。同次多項式の場合に階数一以下でない微分の階数は $n-2$ 以下であり、階数二の場合は像の線形包も $n-2$ 次元以下である。後者は同論文が Gordan と Nöther に帰する定理である。

[第一軸の平行場](../papers/sections/sixfold-axis-flat-field.tex) は列のせん断から同じ微分方程式を満たすが、局所的に定義され、斉次次数の実部は負である。従って多項式性や大域的な一価性は使わず、二列の階数から単純因子を排除し、[射影ファイバーの包絡線と有理関数体上の二次形式](../papers/sections/sixfold-axis-pencil.tex) で必要な線形包の結論を導いた。狭義半安定点の全階数での帰結を含め、文献全体に対する優先性は未確認である。

## 二列の空間の準 Poisson 構造

[Alekseev–Kosmann-Schwarzbach–Meinrenken, Definition 2.1 と (2)](https://arxiv.org/pdf/math/0006168v1) は不変双ベクトルの自己括弧を Cartan 三テンソルの作用とする。[Alekseev–Kosmann-Schwarzbach, (4.1.8) と直後の式](https://arxiv.org/pdf/math/9909176v1) は補空間を変更したときの捩りと自己括弧の変換を与える。両論文の v1 本文を確認した。二列の空間で列変換の外積を足す操作は、この既知の捩りの特殊な形である。符号と係数は [本文](../papers/sections/sixfold-axis-frame-moment.tex) で直接計算する。同変多項式は Definition 2.2 の群に値を取るモーメント写像とは異なる。Pfaffian の因数の次数と第一軸への帰結は本稿の論証を用い、先行性は未確認である。

## 葉の特殊化と束の型

[Chirvasitu, Recollection 2.2(4), Theorem 2.4](https://arxiv.org/abs/2401.01252v1) は拡張の射影空間で、Shatz による Harder–Narasimhan 多角形の特殊化条件を述べ、中項となる束を行列式と多角形で判定する。[本稿での特殊化](../papers/sections/sixfold-low-five-order.tex) では Grassmannian の逆基本変換を使って個々の束の特殊化から葉の閉包への包含を示す。六様体での十分性には各安定因子のラベルと重複を用いる。この比較で射影空間の場合を含めた新規性を主張しない。

## 閉一形式と楕円型の一意復元

[Jörder, Proposition 1.2](https://arxiv.org/abs/1311.5141v1) は任意の正規複素空間の正則部分上の閉正則一形式の解消への延長を与える。[本稿の復元定理](../papers/sections/sixfold-low-inverse.tex) では正規化の余次元一での極を、節点の二枝の交換と二重留数の反対称性により先に消す。この順序で対数的標準性を仮定せずに使える。高次形式に同じ延長を仮定していない。

[葉の分類](sixfold_low_leaves.md) は Atiyah の楕円曲線上の束の分類、基本変換、相対 Quot と Serre 双対を使う。六様体の尖点外の三族での退化因子からの一意性は本稿の [Heisenberg 固定部分の結果](sixfold_heisenberg_regular.md) と重なる。ここでの証明は任意の N と k の楕円 M 型に適用できる。傾きの実現条件、階数低下成分と一意復元の先行研究について包括的な優先権の確認は未了である。

[Chirvasitu, Compactified symplectic leaves in bundle moduli spaces, Theorem A](https://arxiv.org/abs/2308.06751v1) は楕円曲線上の次数の異なる二つの線束の直和に付随する葉のコンパクト化で、境界が反標準因子であることとその正規化を記述する。[ここでの閉包](../papers/sections/sixfold-low-fibers.tex) は Grassmannian 内の中心写像の各ファイバーを閉じたもので、安定因子の重複まで許している。

## 楕円曲線の基本変換と配置空間

- [Feigin–Odesskii](https://arxiv.org/abs/q-alg/9509021v1) の Theorem 1 直後と [Polishchuk](https://arxiv.org/abs/alg-geom/9712022v1) 第3節末では束のモジュライと Grassmannian の Poisson 族の先行構成を確認した。後者の Casimir ファイバーの表示と本稿の構成の同一性は仮定しない。[Hua–Polishchuk](https://arxiv.org/abs/2306.14719v1) Appendix B, Theorem 7.5 は自己同値による保存に関係する。
- [Balduzzi](https://arxiv.org/abs/math/0607061v2) Corollary 11、[Chirvasitu](https://arxiv.org/abs/2607.17433v1) Corollaries 1.12–1.13 は放物型束の忘却と葉の関係を扱う。拡張の射影空間では [Chirvasitu](https://arxiv.org/abs/2401.01252v1) Theorem A、[Gorodetsky–Markarian](https://arxiv.org/abs/2403.02805v1) Theorem 2 に葉と余法線 Lie 代数の記述がある。[Polishchuk](https://arxiv.org/abs/2204.09152v2) Theorem A の直前には射影空間の中心多項式と割線多様体の関係がある。
- [本稿](sixfold_low_hecke.md) では Grassmannian 上の明示作用素と基本変換の同定から全点の葉、中心を生成する行列式、被約完全交叉と最高外冪の等式を導いた。葉を束で記述する原理自体には上の先行研究がある。各公式の優先権は未確認である。
- [Moseley](https://arxiv.org/abs/1110.5369v2) Theorem 1.4(a) を [トーラス固定スキーム](sixfold_low_complete.md) の横断環の特殊ファイバーに用いた。組紐配置の関数環の随伴次数と配置空間のコホモロジーの同定は既知であり、ここでは Jacobi 条件からこの環を導く。

## 冪単対称性からの特殊化

[冪単対称性のある構造](sixfold_sl2.md) では Jacobson–Morozov の三つ組と有限次元表現の最高ウェイト分解を用いる。ここでは自然表現の各 Jordan ブロックを既約表現に取れば直接構成できる。Kempf–Ness による閉軌道への移行に続き、Luna の切片定理（LunaSlices、97–98頁）を周囲の線形表現に適用する。強エタールな近傍の商からの基底変換を用いるので、商ファイバー全体についての主張になる。安定化群の単位成分が一次元トーラスなら零錐の台が正負二空間の和となる点は一般の表現の事実である。

これに対し Gr(2,5) の冪単固定点から Cartan 項への特殊化には三つ組の固定部分の Jacobi 条件が必要である。正規化の計算には、一般に簡約でない冪単部分群の正規化群に対して、重み零への射影と行列の跡による不変式の延長を用いた。特定の閉軌道、成分数と正規化についての優先権は未確認。

## 安定化群と全閉路の比較

[非零閉軌道の判定](sixfold_regular_axes.md) では複素簡約群についての Kempf–Ness の最小ノルム判定と、アフィン閉軌道の安定化群の簡約性を用いる。平均化で中心化群へ移す議論、固定部分の全成分の計算、一次元トーラスを壊す変形は本文に示した。これらの一般定理から個々の成分数は従わない。

[全閉路](sixfold_cyclic_two.md) の楕円関数の規約は NIST DLMF の [20.5.1](https://dlmf.nist.gov/20.5.E1) と [23.10.6](https://dlmf.nist.gov/23.10.E6) に合わせた。M 型ではループ代数の構成を再利用し、奇数の A・E 型では三つの入力の二平面上での交代性を使う。後者について他の楕円 Poisson 構造との同定は N=5 での比較を越えて主張しない。

## 非零 Cartan 極限と標準極限で用いる既知の結果

Luna の [Slices étales](https://www.numdam.org/item/MSMF_1973__33__81_0.pdf) 第III節、特に97–98頁の滑らかな表現空間に対する切片と商への基底変換を使う。非自明な指標の一次核の同定、切片での Jacobi イデアルの消去、[非零 Cartan 極限の商ファイバーと持上げ](sixfold_cartan_fiber.md) は本稿の論証に依存する。下記のループ代数による構成は [二平面の四種の共鳴](sixfold_cyclic_two.md) のうち単矢印だけからなる森に使う。下記の Matviichuk–Pym–Schedler の定理6.16と系6.23は特異な各境界成分を含む全域へ直接は適用できない。Lu–Matviichuk の定理2.3.4は独立な指標の同時積分を扱う。[本稿の二平面の積分定理](../papers/sections/sixfold-cyclic-integration.tex) では隣接交叉の導手を扱い、指標が従属する閉路では周期を固定する。文献全体に対する優先権は主張しない。

## 巡回単純根の対応と対角特殊化

[Abedin–Maximov, arXiv:2012.05679v1](https://arxiv.org/pdf/2012.05679v1) の (2.18)、(3.3)、§4 の条件 1–3、(4.1) を照合した。ループの捩れを恒等とし跡形式で書くと、Cartan 項は $t_{\mathfrak h}=-s/2$、本稿の二変数解は同論文の解の負となる。Theorem 3.4 の正則ゲージ変換による補正は可換な余接空間で消える。Theorem 4.1 はループ代数の twist の同値を扱う。Grassmannian への特殊化、作用後の全同型と尽性、定数型持上げの判定は [本稿で別に証明する](../papers/sections/sixfold-cyclic-interior.tex)。同論文の (4.1) 直後の自由度は引用せず、収縮条件を解いて数えた。

## 反標準因子の留数と特異点

* Brent Pym, [Elliptic singularities on log symplectic manifolds and Feigin–Odesskii Poisson brackets](https://arxiv.org/pdf/1507.05668v1), §2.1 p.5 の留数完全列、§2.2 p.6 の非退化性 (1)、Thm 3.1 p.11 (Jacobian スキーム、次元と Chern 類)、Prop 3.4 p.13 (正規特異点の局所対数コホモロジー非消滅)、Def 4.2 / Remark 4.3 と Thm 4.5 pp.17–18 (楕円点の条件と四次元横断模型)、Lemma 4.9 p.20, Prop 4.10 p.21 (純楕円型のみに対する滑らかな台と重複度 8,9,10)。四次元の Fano 分類を六次元に適用しない。
* Renan Lima and Jorge Vitório Pereira, [A characterization of diagonal Poisson structures](https://arxiv.org/pdf/1312.3596v2), §3.2 Prop 3.2 p.6 は snc、§3.3 Thm 3.3 p.7 は一重既約成分の滑らかな部分での余次元 1 葉層と閉有理 1 形式、極因子を与える。後者も正規化全域での導手上の留数条件は主張していない。PDF テキストは ../refs83/1312.3596.txt。
* Masayuki Kawakita, [Inversion of adjunction on log canonicity](https://arxiv.org/pdf/math/0511254v2), p.1 番号なし Theorem と直前の different の構成、正規化上の随伴と lc 同値。
* Patrick Graf and Sándor J. Kovács, [An optimal extension theorem for 1-forms and the Lipman–Zariski conjecture](https://arxiv.org/pdf/1301.7315v3), Thm 1.4 pp.2–3。1 形式の場合、lc でも境界なしなら解消に極を導入せず延長可能。境界があればその逆像全体を許してよい。
* Daniel Greb, Stefan Kebekus, Sándor J. Kovács, Thomas Peternell, [Differential forms on log canonical spaces](https://arxiv.org/pdf/1003.2913v4), Thm 1.5：lc 対の高次対数形式の延長。X 上の 2 形式にはこちら。
* Pierre Deligne, [Théorie de Hodge II](https://www.numdam.org/item/PMIHES_1971__40__5_0.pdf), Publ. Math. IHÉS 40 (1971), 5–57, (3.1.5.2) 反復留数、(3.2.4) と (3.2.6) スペクトル列、Cor. 3.2.13(i),(ii) 退化、Cor. 3.2.14 閉性、Cor. 3.2.17–18 最低重み。
* János Kollár and Chenyang Xu, [The dual complex of Calabi–Yau pairs](https://arxiv.org/pdf/1503.08320v2), Def 1 p.1 と Thm 2 pp.1–2。双対複体に計上するのは係数ちょうど 1 の成分のみ。
* Andrew Harder, [Mixed Hodge structures in log symplectic geometry](https://arxiv.org/pdf/2005.11367v1), §3 Prop 3.9（序文では Theorem 3.9）, Thm 3.12 は snc 対数シンプレクティックの場合、§4 Thm 4.3 pp.17–18 は純楕円型四次元で特異曲線連結の場合。一般 lc の解消上で対数非退化になるとは限らないため §4 の議論は独立に行った。

一般の正規因子については特異横断型と Schubert 類に必要条件を得た。Bring 曲線での実現は [特異台と導手](sixfold_prime_residues.md) による。

## 巡回境界における平滑化と閉路

[Matviichuk–Pym–Schedler v2](https://arxiv.org/pdf/2010.08692v2) の Proposition 6.14 と49頁、Theorem 6.16 は正規交叉境界で三重交叉を除いた後の周期変分と平滑化座標の積の式を与える。全体で追加障害を排除する十分条件は Corollary 6.23 にある。五角形の各超平面自体が特異であり、この定理を全域に直接適用できない。

[Lu–Matviichuk v2](https://arxiv.org/pdf/2503.05644v2) の Lemma-Definition 2.2.12 と Theorem 2.3.4 はアフィン空間の T-log-symplectic な log-canonical 括弧における森と指標の独立性、独立な場合の同時積分を扱う。[Liu–Voloshyn v1](https://arxiv.org/pdf/2611.21263v1) の Proposition 3.1 と Corollary 3.2 も重み写像の核の基底を仮定する。[Matviichuk v1](https://arxiv.org/pdf/2310.05284v1) の Theorem 4.3 は射影空間の全頂点を通る閉路と楕円括弧を対応させる。

[本稿](../papers/sections/sixfold-cyclic-germs.tex) では Grassmannian の大域 Jacobi 式を使い、Cartan 項を動かした全共鳴と、従属な五指標を含む全局所方程式を求める。閉路では Heisenberg 固定曲線から実際の変形を与えて高次障害を除く。

## Yang–Baxter 解の軌道と巡回境界

[Gerstenhaber–Giaquinto, Boundary solutions of the classical Yang–Baxter equation](https://arxiv.org/pdf/q-alg/9609014)（[刊行版](https://doi.org/10.1023/A:1007363911649)）§2、公開原稿7頁は部分写像の制限による順序を先行研究 GGS3 に帰している。§3 の Remark 3.2 の直後と [Hodges–Yakimov](https://arxiv.org/pdf/math/0412082) §3 の式 (3.1) 直後では三角型の担体と非退化二コサイクルの対応を使う。前者の §4 の境界解は修正型から三角型への射影的な極限を扱う。

[本稿の軌道閉包](../papers/sections/sixfold-lc-lifts.tex) は倍率を動かさず、三角型では組成列で対角型まで退化させ、非零修正型では固定 Cartan 項での極限を全て求める。[巡回小行列式のグラフ](../papers/sections/sixfold-bd-forest.tex) では部分写像の矢印の両端をずらして退化因子の次数を読む。この具体的な判定の先行性は未確認である。

## 対数的標準な場合の軌道境界

- [Luna, Slices étales, III, Corollaire 2, 98–99頁](https://www.numdam.org/item/MSMF_1973__33__81_0.pdf) ではアフィン商が一点のとき、閉軌道の安定化群による斉次ファイバー空間表示が得られる。[Arzhantsev, Affine embeddings of homogeneous spaces, §3.4, 20頁](https://arxiv.org/pdf/math/0503563) は軌道閉包への適用を明記する。Luna の98頁の注意の通り、任意の非閉軌道で近傍の全安定化群の包含は使えない。
- [González Pérez–Teissier, Toric geometry and the Semple–Nash modification, Lemma 3.3, Proposition 3.6, Lemma 4.7](https://arxiv.org/pdf/0912.0593v5) は正規性を仮定せず、半群の面による軌道の記述と一径数部分群の極限を扱う。面を生成錐で取るか双対錐で取るかにより包含の向きが異なる。

この二つの結果から、閉軌道の安定化群の単位成分がトーラスであるときのアフィン軌道閉包の有限軌道性が従う。[本稿の証明](../papers/sections/sixfold-lc-boundary.tex) は非閉点でも切片との交叉の接空間を直接計算する。対数的標準性の保存と組み合わせることで、軌道次元の減少を退化因子の成分数の増加に対応させ、[既約因子を持つ非閉軌道](sixfold_lc_boundary.md) を分類する。具体的分類の優先性は未確認である。

## 退化因子による復元、巡回境界、混合射影

[復元定理と巡回境界](sixfold_divisor_recovery.md) に直接用いる仮定と結論を次のように区別した。

- [Pym, Constructions and classifications of projective Poisson varieties, §5](https://arxiv.org/pdf/1701.08852) は被約な退化因子での逆対数二形式と対数接束を扱う。本稿では固定因子でのスキーム同型、被約因子を動かすときの行列式層、非被約因子での逆の正則性条件を明記した。
- [Greb–Kebekus–Kovács–Peternell, Theorem 1.5](https://arxiv.org/pdf/1003.2913) は対数的標準な対における対数形式の直像の反射性を証明する。非 klt 軌跡はここでは因子の全体である。解消上で [Deligne, Théorie de Hodge II, Corollaire 3.2.13(ii)](https://www.numdam.org/item/PMIHES_1971__40__5_0.pdf) の第一項退化を使い、体積との縮約によって全 Schouten 括弧の消滅を得る。被約性だけからこの適用を結論しない。
- [Lima–Pereira, Theorem 1](https://arxiv.org/pdf/1312.3596) の単純正規交差条件は Gr(2,5) では成立し得ない。巡回境界では初期種子での対数体積を計算し、対数的標準性を直接確認する。
- [Lam–Speyer, Cohomology of cluster varieties I, §§6.6, 9](https://arxiv.org/pdf/1604.06843) の Theorems 9.3, 9.8 は局所非巡回、全階数のもとで標準微分形式の特徴付け・生成・級数を与える。開 positroid 多様体に対する記述と拡大交換行列の全行階数を確認した。巡回境界の多重ベクトルを標準微分形式に移すには解消上での延長が要る。体積縮約は外積を保たないので、多重ベクトルの外積生成は別に証明した。級数を新規と主張しない。
- [Gekhtman–Shapiro–Stolin–Vainshtein, Proposition 4.1, §4.2, Theorem 4.3](https://arxiv.org/pdf/0909.0361) では既に適合する括弧と対角群の作用、標準族の Poisson 等質性を扱う。本稿では巡回因子への接性だけを課す。標準部分の係数が零の純 Cartan も線形空間に含める。[Yakimov, Theorem 1.1, Corollary 1.2](https://arxiv.org/pdf/0902.2181) の巡回対称性と反転は既知である。因子の安定化群から固定ファイバー全点の同型条件を得る。
- [Brown–Goodearl–Yakimov, §§0.5, 1](https://arxiv.org/pdf/math/0501109) では標準 Poisson 群の等質空間としての Grassmannian、矩形行列の Poisson 構造と葉のトーラス軌道を扱う。任意の正則双ベクトルがこの等質性を持つとは限らない。[持上げ障害](sixfold_lift_obstruction.md) は作用からの全代表に関する厳密な判定である。Belavin–Drinfeld の仮定と作用後の商は第11、12節も参照する。
- [混合射影](sixfold_mixed_projection.md) では既存の射影四次元空間の Heisenberg 不変括弧と六様体上の逆像のスキームとを区別する。[切断の旗](sixfold_cut_criterion.md) は固定の一般 Gaussian 構造に接する全滑らかな切断に関する結論であり、葉層一般の分類ではない。葉層の最小次数、制限の全射性、Euler 表示に関しては下記の BFM23、BKM26、CPV09 との比較を用いる。

[二成分の指標制約](sixfold_divisor_two.md) は上記の対数形式の延長と反標準線形化を併用する。対数形式の次元に関する議論は広く適用できるが、第19行の Schouten 積による排除には六様体のウェイト表現を使用した。

以上は対象を限定した一次資料の照合であり、等価な帰結の先行性を含めて新規性を断定しない。

## 評価ファイバーの次元と既知の成分との比較

[第83平面の十七次元成分](fivefold_plane_seventeen.md) は相対不変式 K と Ψ の同時消滅を利用する。退化で共通定数点に至らないので、一点での局所分類を全体に移す際の仮定に注意する。六様体の構造定理では、以下の文献が扱う Poisson 群作用、特定の r 行列、対数極や対称性の仮定を分けて比較する。[二元四次式の三根型](fivefold_binary_quartic.md) と [正則な四十平面](fivefold_plane_regular.md) の同型比較では DKM24 の群表示により最大トーラスを固定し、正規化群に残る対角作用と Weyl 群を使った。後者で得た開軌道のうち [十四次元の九軌道](fivefold_plane_comparison.md) が既知のものに戻る。一方、同じ五次超曲面を支配する開軌道にも [楕円曲線に由来する一般評価ファイバー](fivefold_plane_constants.md) と [有理な一般評価ファイバー](fivefold_jump_quintic.md) がある。評価像の一致と大域軌道の同型を区別する具体例になる。これらの分類の文献上の初出は未確認である。

[せん断型の四成分](fivefold_shear_exclusions.md) と [二元形式型の八直線の除外](fivefold_projective_planes.md) は DKM24 の自己同型群から得た十五方向の作用を使う。せん断型 (7,7) の [定数交叉](fivefold_shear_eight.md) は独立に求めた [定数捕捉閉集合](fivefold_constant_capture_reduction.md) の素イデアル・正規化と整合する。三つの二元二次形式の共通根だけでは大域成分の形式枝数を推論できないため、評価の一般ファイバーが幾何整であることも示した。同様に [六次](fivefold_jump_sextics.md) と [五次](fivefold_jump_quintic.md) では従来と同一の定数交叉を持つ開軌道を分離した。これらの主張の文献上の初出は未確認である。

[130閉包の極大性](fivefold_mixed_exclusions.md) は DKM24 による自己同型群の記述から得たウェイト直線の分類を入力とする。対象は一般点での直線の安定化群に条件を課した全成分である。既存の B 型固有空間の三成分と短根成分がこの表に再現される。追加の [階数二の二曲面](fivefold_mixed_geometry.md) は Gaussian 成分と同じ定数交叉を持つが、微分と二次障害で全スキームの十四次元成分になる。[第十七行の二重成分](fivefold_mixed_sextic.md) は旧 S 型と B 型第四の両方と同じ六次超曲面を支配する。次元と一般長で三者を区別し、既存の正規化による分岐判定との整合性も確認した。これらの主張の文献上の初出は未確認である。

[二次元トーラスで直線を保つ場合](fivefold_projective_lines.md) は、DKM24 の全自己同型群とその極大トーラスの共役性を用いる。極大トーラスが直線に非自明に作用する場合、[テンソルそのものを固定する二次元トーラス](fivefold_torus_exhaustion.md) に課した零ウェイト条件は適用しない。極大トーラス次元が三に上がった点には [既存の非零ウェイトの分類](intrinsic_weight_ranks.md) を使う。

[B 曲線で分離した六成分](fivefold_b_local.md) と [固有空間で得た二成分](fivefold_b_weight.md) は、既認証の七十二成分および相互の非一致を、全 Jacobi 微分と安定化群の比較で証明した。第四の定数交叉は旧 S 型と同じ六次式であり、第五は F 型と異なる十次式である。[定数交叉](fivefold_b_constants.md) からだけでは前者の成分を識別できない。今回の結果の文献上の初出は確認していない。

五様体で [一般階数二の十四次元成分](fivefold_nonvertical_e5.md) が得られた。[Gaussian 成分](fivefold_constant_core.md) と同じ七次元の階数二以下の定数錐を含むが、Gaussian 成分の次元は21であり、十四次元成分の極大性は E₅ を含む十五次元成分との交点で、全 Jacobi 方程式から求めた完成環により示した。定数錐を共有することだけから一般の葉の構造や成分の一致は従わない。

[非垂直な十五次元六成分](fivefold_nonvertical.md) の比較には DKM24 による全自己同型群の記述、二次元トーラスで固定される [既知成分](fivefold_torus_exhaustion.md) の分類、一般安定化 Lie 代数と全接次元を使う。[第一の五次族の特殊点](fivefold_quintic_local.md) は既知の非対称な二トーラスの第二成分にも属する。固定点集合の閉包と成分全体の区別がここで必要になる。[五次超曲面の正規化](fivefold_quintic.md) は最大小行列式の期待高さと Serre の正規性判定を用いる。既存の [六次超曲面](fivefold_brho_constants.md) と導手の台が同じでも、二重被覆の判別式は異なる。以上の七成分について文献上の新規性は未確認である。

[Ω₈ を支配する全次元の分類](fivefold_omega8_vertical.md) では DKM24 の全自己同型群に非零倍率を加えた作用を用いた。垂直条件下の十六曲面のうち、[E₁ と E₇](fivefold_omega8_e17.md) は多項式曲面上の正則点、[E₃ と E₈](fivefold_omega8_tori.md) はトーラス固定点での横断環を使い、[二次元トーラスの固定部分から来る既知成分](fivefold_torus_exhaustion.md) に同定した。新たな六成分は全126方向の Jacobi 微分と、必要な二例では二次障害も用いて確認した。固定部分の既約分解だけから全成分性は従わない。新たな六成分の文献上の初出は未確認である。

[Ω₈ の一般評価](fivefold_omega8_exhaustion.md) では第二 E 型と第三 pencil の二成分について、支配族から得ていた幾何一般ファイバーの単有理性を、[線形座標の降下](fivefold_omega8_graphs.md) で有理性に強めた。[二つの開軌道](fivefold_omega8_open.md) は全126方向の接次元と安定化 Lie 代数の行列階数で認識できる。一般の安定化群が一次元の単冪群を単位成分に持つので、[二次元トーラスによる分類](fivefold_torus_exhaustion.md) と両立する。一方、[別の十五次元族](fivefold_omega8_p1.md) の一般安定化群は二次元トーラスを含み、既知の固定部分の二成分に帰属する。全体の成分数は依然として下界である。外部文献での新規性は未確認である。

[Ω₇ 上の尽性](fivefold_omega7_exhaustion.md) では七次元の定数軌道の逆像から三成分を再構成した。既知の [三成分の一般軌道次元と全接次元](fivefold_qstar_unipotent.md) により、開軌道上の三つの六次元の切片を同定できる。[完成環の表示](fivefold_omega7_gluing.md) は各成分を被約にして求めたもので、全 Poisson スキームの第二成分の一般長二と両立する。第一の枝の重複度計算には高さ二の極大小行列式に対する Hilbert–Burch の定理を用いた。外部の成分分類は仮定しておらず、この尽性の文献上の新規性は未確認である。

[垂直条件下で特殊評価ファイバーが八次元以上の七成分](fivefold_qstar_pf_exhaustion.md) の判定には、DKM24 の自己同型群の記述と整合する根基射影、および本研究の [定数交叉とその群作用](fivefold_e_zero_constants.md) を使う。[Ξ₆ の一意性](fivefold_qstar_xi_exhaustion.md) はこの射影のチャート上で九つの小行列式を追加して証明した。垂直条件を除くと [既知の十七次元成分](fivefold_seventeen_evaluation.md) に評価固定後八次元の例があり、条件の範囲を確認できる。これらの尽性の文献上の新規性は未確認である。

[大きな評価ファイバーの分類](fivefold_qstar_six_dimensional.md) は、既知の九つの大域成分のうち、第一と第二の E 型を [零固有値層での交叉](fivefold_e_zero_components.md) から、第二 E 型の八次元の評価固定成分を [二次元トーラス固定部の分類](fivefold_torus_exhaustion.md) から同定した。第二 E 型の九次元部分は第一 E 型に入り、全評価ファイバーの独立の既約成分としては数えない。評価固定後の被約台と固定前の形式枝を区別した結果で、外部文献の新たな分類定理は仮定していない。今回の尽性の文献上の新規性は未確認である。

[九次元ファイバーを持つ十七次元二成分](fivefold_qstar_fifth.md) の通常定数交叉は Ω₈ と Θ₈ である。全 W₀ を定数交叉に持つ [既知の十七次元二成分](fivefold_seventeen_evaluation.md) のファイバーは七次元と八次元なので、これらも区別できる。[十六次元三成分](fivefold_qstar_unipotent.md) は定数交叉がいずれも Ω₇ で、一般軌道の次元と一般長の組により分離する。全て全126方向で成分性を検査した。これら四成分の文献上の初出は未確認である。

## 定数交叉から区別できる二つの十八次元成分

[零pencilの成分](fivefold_s_zero_component.md) と [正模型の七次元枝の成分](fivefold_qstar_omega18.md) はともに一般階数4で、G/H の一般軌道次元14/15と連結安定化群の抽象型が一致する。DKM24 の自己同型群の記述で定義交代形式の根基と垂直方向を保つことを使う。前者の定数交叉は全 W0、後者は水平三方向を含む二つの Pfaffian が消える Ω8 である。したがって両者は異なり、同じ定数部分を持つ既知の16次元成分とも次元で区別できる。固定トーラスの分類や Grassmannian 上の特定の括弧の構成から、これらの線形切断上での尽性は導かれない。[評価ファイバーの三分類](fivefold_qstar_z_nine.md) では標準次数付き代数の Macaulay 増大定理を有限切断に用いた。[q* での最高次元成分の尽性](fivefold_qstar_top_exhaustion.md) では、この三分類のうち評価ファイバー八次元の場合を排除した。[二つの十八次元形式枝と重複度](../papers/sections/fivefold-qstar-top-branches.tex) では、各成分の一般評価ファイバーの幾何整性と非負次数を用いて定数点での完成の整性を示し、重複度の結合公式を適用した。一般の重複度論と、二点での具体的な極限接平面や正重み切片の計算を区別する。両成分の構成や局所次元の主張に対する先行研究の網羅的調査は未了である。

## 全点の同型判定と軌道閉包

Vladimir L. Popov, *Two orbits: When is one in the closure of the other?*, Proceedings of the Steklov Institute of Mathematics **264** (2009), 146–158, [DOI](https://doi.org/10.1134/S0081543809010179)。2026-12-12 に [arXiv:0808.2735v7](https://arxiv.org/abs/0808.2735v7) の §1.1、Theorem 2.12、Remark 2.14、Theorem 3.6 と証明の該当箇所を確認した。書誌キーは Popov2009。

連結線形代数群の表現の軌道閉包への所属を構成的に判定する問題は既知である。Theorem 2.12 は非零の錐状軌道の閉包への所属を線形方程式系の非可解性で判定し、Remark 2.14 は軌道の次数を使って系を小さくできることを述べる。Theorem 3.6 は有理表示の像閉包を消去で記述する。今回の [全点判定](../papers/sections/intrinsic-orbit-test.tex) では、標数零で連結な全自己同型群の Lie 作用を使い、定数座標を付けた対称冪の線形包と五行五列行列の次数から判定次数を直接抑える。非零倍率を許さない G 軌道にも適用する。一般的な軌道閉包判定の発見を主張しない。

全群については DKM24 刊行版の §2.2.2、Corollaries 3.10, 3.14 を再確認した。極大トーラスが直線を保つ場合には、その安定化群内での極大トーラスの共役性を使う。全188非零ウェイトの具体的な分解表の先行性については包括的な確認を終えていない。

## 長さ十のArtin代数の同型と次数付き構造

Alessandro De Stefani, *Artinian level algebras of low socle degree*, [arXiv:1208.3506v1](https://arxiv.org/abs/1208.3506v1)（2012年8月16日版）。2026-12-11に一次本文の§2.3とTheorem 3.3・その証明冒頭を再確認した。§2.3はlevel局所代数の同型をMacaulay逆系と座標変換で扱う。Theorem 3.3はsocle次数3のcompressed level局所代数が通常の随伴次数環と同型となることを示す。埋込次元m・型τでは圧縮条件によりh2=min(τm,binom(m+1,2))となる。

本族の(1,3,3,3)ではh2=3で、同じm=τ=3の最大値6を満たさない。したがってこの通常次数付き化定理は直接使えない。本稿では二次積のradicalから重み(1,1,2)のfiltrationを内在的に復元し、三次形式Fと四次剰余Tの三根上の値によって指定開を分類する。一般の長さ十の代数全体の分類、新規性の包括確認、全Poisson完成環の抽象同型分類は主張しない。BibTeXキーはDeStefani2012。 二不変量の写像次数132・199と一般パラメータ復元は本研究の具体的な関係行列についての計算と直接証明であり、同文献の結果とは区別する。


## 対角境界点の全環と重複度一の判定

Pierre Samuel, *La notion de multiplicité en algèbre et en géométrie algébrique*, J. Math. Pures Appl. (9) **30** (1951), 159–274、[一次本文](https://www.numdam.org/item/JMPA_1951_9_30__159_0.pdf) の Chapitre II, Théorème 7（印刷頁189）と証明を2026-12-11に確認した。重複度一からの正則性にはunmixed性が必要である。旧用語équidimensionnelを被約台の等次元性だけと混同しない。

本研究ではp_a側の対角P1における被約S3成分に適用する。有限型複素被約成分の完成は被約かつ等次元であり、必要初期idealと実在する15次元成分から重複度一を得る。全Poisson環そのものには埋込素があるため、この正則性判定を適用しない。実正負軸、正軸の全接次元16、同変座標とNakayamaを併用して全環 `(uv,u²w)` を認識する点と、二つの具体的な大域成分への帰属が本研究の証明内容である。一般可換環論の判定自体は既知であり、具体結果の包括的先行性は未確認。書誌キーは `Samuel1951`。

## 六枝の尽性とArtin変形に使う一般原理

2026-12-10にStacks Projectの [Tag 0AH2](https://stacks.math.columbia.edu/tag/0AH2)（Lemma 15.51.14、G-ringの完成写像の正則性）、[Tag 07C0](https://stacks.math.columbia.edu/tag/07C0)（Lemma 15.42.2、正則写像の局所化）、[Tag 031E](https://stacks.math.columbia.edu/tag/031E)（Lemma 10.112.8、平坦な局所写像と正則fiberによる正則性上昇）、[Tag 08S3](https://stacks.math.columbia.edu/tag/08S3)（Section 91.2、特にLemmas 91.2.1–2とRemark 91.2.4、一次の代数変形と座標変換）を一次本文で確認した。書誌キーはそれぞれタグ番号を付けたStacks項目である。

有限型複素被約スキームの滑らかな曲線に沿い、一般点で全被約スキームが正則なら、完成後にこの曲線を含む形式枝は一つだけである。本文では完成写像を曲線idealで局所化してこの帰結を証明する。負軸では全被約空間がnodeなので、Ga/S3の各被約大域成分へ別々に適用する。全接錐の同定には既存の [Tag 0AZX](https://stacks.math.columbia.edu/tag/0AZX) の重複度結合公式を用い、必要錐の上界11と実際の一般長10+1を一致させる。

Ga型の長さ10の相対代数には、上の一次変形原理を具体的な三加重三次関係と全加重四次単項式へ適用する。全座標変換の重み零部分を取り、パラメータ微分がその像に入らないことをQ上の非零minorで証明する。本文の係数環直線化により、非自明性は基底とnilを混ぜる抽象積にも及ぶ。一般原理そのものは既知であり、六枝・七生成接錐・具体的な非零変形類が本研究の計算と証明である。これらの具体的結果の包括的な先行性確認は未了である。

## 二法局所環の認識と既知のg-stretched環

Do Van Kien and Hop D. Nguyen, *Koszul property and finite linearity defect over g-stretched local rings*, [arXiv:2505.07248v2](https://arxiv.org/abs/2505.07248v2)（2025年5月19日版）の Theorem 5.3 と Corollary 5.5 を2026-12-10に一次本文で確認した。極大idealの二乗が単項生成となる一次元の完備局所環を扱い、最小正則表示 S/I では I=Q·n、Qはdim(S)−1個の正則パラメータが生成するidealとなる。二変数の場合は C[[u,v]]/(uv,v²) である。BibTeXキーは `KienNguyen2025`。

本稿のP1で全二次初期idealが(uv,v²)を含むことから、横断環の極大idealの二乗はNakayamaにより単項生成となる。したがって、局所次元が15（横断次元1）なら得られる抽象環型は、この既知定理の特別な場合でもある。本文では重複度1とNakayamaによる短い直接証明を保持する。局所次元の確定、全126方向からの認識、具体的なPoisson曲線・大域帰属は別の本研究固有の証明義務であり、既知の抽象環分類を新規成果として扱わない。

## 八次障害・零負全環・追加成分の位置づけ

2026-12-10に [Stacks Tag 00KD](https://stacks.math.columbia.edu/tag/00KD) Proposition 10.60.9と
[Tag 00P6](https://stacks.math.columbia.edu/tag/00P6) Lemma 10.117.1の一次本文を確認した。
Noether局所環のHilbert–Samuel次数とKrull次元、標準次数付き体上代数のHilbert多項式と次元の対応を使う。
これにより全初期idealの必要部分K8′の次元2と実二曲面から、b*の全局所次元15を独立に再証明できる。
八次の具体的初期式、全零環(hg³)、全非正環(cg²,hg³)、実ribbonと追加十五次元成分は本研究の計算・証明である。
一般可換環論自体や初期idealからの次元上界に新規性を主張しない。

同日に [Hua–Polishchuk arXiv:2404.03935v2](https://arxiv.org/abs/2404.03935v2) の版情報・訂正記載と、
[Pym arXiv:1701.08852](https://arxiv.org/abs/1701.08852) の対象範囲を再確認した。
前者は標準括弧のトーラスtwistを含む葉の分類、後者は射影Poisson幾何の構成・分類のサーベイである。
これらをY5の全126方向の成分尽性定理として扱わない。
追加Ga型・ker(bρ)型成分の既知成分一覧からの分離は、全Jacobi・一般軌道・安定化表現による本稿内の証明である。
外部の先行研究に同等の構成が存在しないことまで、この限定的な検索で保証していない。

## 共通境界の形式枝・正確な交叉の標準的入力

2026-12-10にStacks Projectの [Tag 07QS](https://stacks.math.columbia.edu/tag/07QS)、[Tag 0C1R](https://stacks.math.columbia.edu/tag/0C1R)、[Tag 0C27](https://stacks.math.columbia.edu/tag/0C27) の一次本文を確認した。有限型複素局所環と完備局所環はexcellent、特にNagataである（Proposition 15.53.3、Lemma 15.53.5）。被約一次元Nagata局所環の正規化は有限で、完備化の正規化は完備DVRの有限積となる（Lemma 33.41.2）。完成の平坦性とgoing downにより、整な局所環の完備化の各最小素は元の環の零素へ収縮する（Section 15.110、Lemma 15.110.1の証明）。これにより新14成分の一般H軌道の非零minorは各形式枝上でも非零のままである。

本研究では軌道13方向をR同変に除き、残る被約一次元形式枝の正規化C[[t]]に作用を持ち上げる。トーラスの線形簡約性で固有一様化変数を取り、非自明重みから正または負の全切片へ帰着する。全正切片5曲線・全負切片1曲線の分類と全群不変量による排除を併用して、追加形式枝の不存在を証明する。具体的な全交叉C[[13,u]]/(u²)、被約和集合のA3型、第一Sp成分上の全Poisson環は本研究の全Jacobi計算と証明であり、標準可換環論そのものに新規性を主張しない。これら具体結果の包括的先行性調査は未了である。BibTeXキーは Stacks07QS、Stacks0C1R、Stacks0C27。

## 開標本の次元15・新14成分と葉閉包の入力

2026-12-10にStacks Projectの [Tag 0AZX](https://stacks.math.columbia.edu/tag/0AZX)（重複度の結合公式）、[Tag 07NU](https://stacks.math.columbia.edu/tag/07NU)（完成と次元・正則性）、[Tag 07QS](https://stacks.math.columbia.edu/tag/07QS)（excellence）、[Tag 0AW1](https://stacks.math.columbia.edu/tag/0AW1)（形式的等次元性）を再確認した。開標本では五次必要idealの唯一の四次元支持が一般長さ1であることを具体的に計算し、仮に四次元法枝があればその被約完成環が重複度1となる。一般最小reductionによる有限Noether正規化と正規基底の議論でこの枝を正則とし、二トーラス同変曲線三本の尽性で排除する。全環自体のunmixednessは仮定しない。有限jetの見かけの安定性から全環を求めたのではない。

新14二成分の一般全環は、全H軌道14・全接15と、一法方向の非零二次障害から一変数idealが(z²)になることで決定する。p_oでの非被約性はnilradicalの閉支持、非CM性は真正15/14成分と [Tag 00N7](https://stacks.math.columbia.edu/tag/00N7) のCM次元公式を用いる。一般可換環論自体は既知であり、全Jacobi計算、二成分分離、収縮と具体的Poisson幾何が本研究の主張である。

有限葉閉包の正規化には、[Tag 03GX](https://stacks.math.columbia.edu/tag/03GX), Theorem 37.53.4（Noetherian基底上の固有射のStein分解）を2026-12-10に確認した。正規射影束からの双有理固有射に適用して中間有限射を正規化と同定する。特殊点の行列式環は高さ2の最大minor idealであり、Hilbert–Burch複体の完全性には下記Buchsbaum–Eisenbudの階数・grade判定を用いる。正規性はCM性と余次元1での正則性、非Q-Gorenstein性は小収縮の例外曲線C上でK_Z.C=1となる具体的計算から導く。既存の新17族に現れるcrepant小解消とは異なる幾何であり、同じ名称で扱わない。

全群の尽性にはMilneの極大トーラス共役定理を上記開標本へ適用する。今回の新成分・安定化群・非正規葉閉包の包括的先行性調査は未了である。標準的な重複度、正規化、射影束の公式自体に新規性を主張しない。

## 新17成分の対数体と大域pencilの比較

2026-12-10に Goodearl–Launois, *The Dixmier–Moeglin equivalence and a Gel’fand–Kirillov problem for Poisson polynomial algebras*, *Bull. Soc. Math. France* 139 (2011), 1–39 の [刊行一次PDF](https://www.numdam.org/item/BSMF_2011__139_1_1_0.pdf) を再読した。印刷頁32のProposition 5.2(a),(b)と頁34のCorollary 5.3を確認。基礎体は標数0であり、対数Poisson体での有理Darboux対不存在と、定数対数括弧係数が整数行列の合同変換で得られるという入力である。新17族では基礎体C(h)、対数係数8s,−4sに適用する。本文にはLaurent定数項と最低指数による短い直接証明も置く。全表示族の双有理同型はs'=±sで必要十分だが、これは本研究の具体的座標同型と一般的な既知障害の組合せである。一般的な障害そのものを新規結果としない。BibTeXキーは GoodearlLaunois2011。

新17族のCasimirは一次Plücker pencilで、飽和葉層の正規束はO(2H)、標準束はO(−2H)となる。したがって数値的自明な標準束を仮定する葉層構造定理の直接の適用対象ではない。この仮定の区別の確認には、J. V. Pereira, *Holomorphic Foliations with Numerically Trivial Canonical Bundle*, ICM 2026 Proceedings, Vol.3, 603–618, [DOI:10.1137/25M1805813](https://doi.org/10.1137/25M1805813) の一次公開本文§4.2と§7.2を2026-12-10に参照した。Poisson二乗の零因子と飽和葉層の標準束の関係は§4.2、§7.2の構造定理は数値的自明性とcanonical singularitiesを要する。これを未知全成分の捕捉証明として用いていない。

素ideal・全安定化群・具体的moduli・葉閉包の小解消について包括的な先行性調査は未了である。二次曲面やSegre錐の一般論、射影束の標準束公式は既知であり、主張するのはこのPoisson族への具体的同定である。

## T*型表示族の全同型判定に用いる極大トーラスの共役性

J. S. Milne, *Algebraic Groups: The Theory of Group Schemes of Finite Type over a Field*, Cambridge University Press, corrected reprint 2022（初版2017）。2026-12-08に [著者公開の訂正版](https://www.jmilne.org/math/Books/iAG2022.pdf) の §17.b、Theorem 17.10（印刷頁355）と直前の仮定を確認した。代数閉体上の連結代数群の任意の二極大トーラスは群の点により共役である。[著者の書誌ページ](https://www.jmilne.org/math/Books/iag.html) で2022訂正版の位置付けも確認した。BibTeXキーは MilneAG2022。

本研究では複素安定化群の単位成分に適用する。T*固定で非零χ成分を持つ点では、C_G(T*)=T3 と非T3固定性から T* がその安定化群の極大トーラスとなる。したがって任意の同型を与える群元を、到着点の安定化群の元で補正して N_G(T*)=T3 へ移せる。χ成分が零なら T3 自身を使い、同型判定を N_G(T3) の有限Weyl作用へ帰着する。これは安定化群が跳ぶ境界にも適用できる。具体的な全群・軌道条件は本研究の行列計算と証明であり、Milneの一般定理の一部とは扱わない。T*型8成分についての包括的な新規性確認は未了である。

## q*の非被約・非Cohen–Macaulay性の既知入力

2026-12-09に [Tag 07QS](https://stacks.math.columbia.edu/tag/07QS)、[Tag 07NU](https://stacks.math.columbia.edu/tag/07NU)、[Tag 00N7](https://stacks.math.columbia.edu/tag/00N7) の一次本文を確認した。有限型複素局所環はexcellentなのでNagataであり、被約性は完備化の前後で同値となる（Proposition 15.53.3、Lemma 15.53.5、Lemma 15.44.6(3)）。CM性も完備化の前後で同値である（Lemma 15.44.3）。CM局所環Rの任意の素pについて dim R=dim R_p+dim R/p が成り立つ（Lemma 10.104.4）。

本研究では、F+成分の一般全二重環とnilradicalの支持の閉性からq*の全局所環の非被約性を導く。また、q*を通る真正の17・16・15次元成分の最小素に上の次元公式を適用し、全局所環と完成環が非CMであることを示す。既知36成分の共通点定理とF+の具体的全環は本研究の証明に依存し、一般可換環論自体の新規性を主張しない。純重み2閉cutのnilを全環へ外挿する議論ではない。証明の正本は `cor:fivefold-qstar-nonreduced-noncm`。BibTeXキーは Stacks07QS、Stacks07NU、Stacks00N7。

## E/F交点のZ1完成枝を同定するための既知入力

2026-12-08にStacks Projectの次の一次本文を確認した。有限型複素既約被約成分Z1の局所環から、その完成環の被約性と等次元性を導くために用いる。

| 一次資料 | 使用する結果と仮定 |
| --- | --- |
| [Tag 07QS, §15.53](https://stacks.math.columbia.edu/tag/07QS) | Proposition 15.53.3により体上有限型代数はexcellent。Lemma 15.53.5によりquasi-excellent環はNagata。局所化にも適用できる |
| [Tag 07NU, §15.44](https://stacks.math.columbia.edu/tag/07NU) | Lemma 15.44.6(3)：Nagata局所環の被約性は完備化へ保存される。全次元はLemma 15.44.1で保存される |
| [Tag 0AW1, §15.111](https://stacks.math.columbia.edu/tag/0AW1) | Proposition 15.111.5（Ratliff）：Noether局所環の普遍的鎖状性とformally catenary性の同値。局所整域では完備化が等次元となる |

本研究では、これらの一般定理と、全Poisson完成環の唯一の正則16次元枝・正則標本の全Euler共役を併用してZ1の完成環を同定する。単に既約であることから完備化も整域と推論しない。具体的な共役、正則標本、最高次元枝の一意性は [帰属ノート](fivefold_ef_component.md) の本研究の証明・計算による。BibTeXキーは Stacks07QS、Stacks07NU、Stacks0AW1。

F+の共通アフィンPoisson模型では、有理中心の尽性を導分の固有多項式から、葉のZariski稠密性を指数多項式の独立性から直接証明する。一般H商の次元1にだけ、下記Rosenlichtの定理を用いる。新T*型8成分の認証・全normalizer・F正共鳴のribbonによる全環認識について包括的な先行性調査は未了である。

## E/F 二成分の有理商に用いる既知入力

J. P. Bell, D. Ghioca and Z. Reichstein, *On a dynamical version of a theorem of Rosenlicht*, Annali della Scuola Normale Superiore di Pisa, Classe di Scienze (5) **17** (2017), no.1, 187–204, DOI: 10.2422/2036-2145.201501_005、arXiv:1408.4744。2026-12-08 に [著者公開 PDF](https://personal.math.ubc.ca/~reichst/dynamical-rosenlicht2.pdf) の §1、Theorem 1.1 と直後の有理商の説明（PDF p.1）を実読した。同定理は Rosenlicht の古典定理の再掲である。既約多様体への代数群作用に対し、群不変な稠密開上で fiber が軌道となる商を与え、標数零では商の関数体が不変体に一致する。本研究はこれを $C^E_{15},C^F_{15},C^{F,+}_{15}$ への $H$ 作用に適用する。同論文の主結果である半群作用の動力学的 Theorem 1.2 は今回用いない。BibTeX キーは BGR17。

J. S. Milne, *Fields and Galois Theory*, version 5.10, September 2022。2026-12-08 に [著者公開 PDF](https://www.jmilne.org/math/CourseNotes/FT.pdf) の表紙の版・年、および §9 の Theorem 9.19（Lüroth、印刷頁117）を実読した。$X$ が体 $F$ 上超越的なら、$F\subsetneq E\subset F(X)$ を満たす全ての中間体はある超越元 $u$ により $E=F(u)$ と書ける。本研究では $F=\mathbb C$ とし、具体的な正規化直線が支配する一次元 $H$ 有理商に適用する。BibTeX キーは MilneFT2022。定理の本文・仮定を確認したという範囲であり、原典の歴史的証明や同書全体を今回検証したという意味ではない。

本稿の具体的な寄与は、全 Euler 作用で $u\ne0$ を $u=1$ に正規化する恒等式、一般 $H$ 軌道次元14、直線 $v\mapsto\Pi_i(1,v)$ の飽和が十五次元成分に稠密であることを示し、商の関数体を $\mathbb C(v)$ に埋め込む点にある。Rosenlicht・Lüroth 自体は既知の入力である。商が有理曲線であることから $v$ が完全不変量とは結論しない。全中心・葉と算術的可積分層、例外接層は [E/F 幾何ノート](fivefold_ef_geometry.md) とそこから参照する本文を正本とする。これらの具体的成果の包括的な先行性調査は未了である。

## 定数交叉の行列式構造の入力

Winfried Bruns and Udo Vetter, *Determinantal Rings*, Lecture Notes in Mathematics 1327, Springer-Verlag, 1988。2026-12-08に [著者公開の一次本文](https://www.home.uni-osnabrueck.de/wbruns/brunsw/detrings.pdf) の表紙・書誌と§16.F、pp.217–218のHilbert–Burch完全性判定、§6のTheorem 6.3（p.65）の一般行列式環の正規性を確認した。4×3行列の最大小行列式idealが高さ2であることを別途示し、最小自由分解とCohen–Macaulay性に適用する。L/Vとの交叉の同定、正規化・導手・三単根領域の完成環は本稿の具体的証明であり、この既知定理そのものの新規性は主張しない。さらに同日にCorollary 5.17（p.60）のCohen–Macaulay性、Corollary 8.9（p.98）の一般行列式環のGorenstein判定を一次本文で確認した。新定数交叉Ξ6は3×3一般行列のrank≤1錐とA1の積であり、m=n=3、r=1、基礎体Cとして適用する。Segre錐のこれらの性質は既知で、本研究の主張はPoisson成分との具体的な交叉の同定である。具体的同定の包括的新規性は未確認。BibTeXキーはBV88。

S型の六次定数交叉の全正規化には、同書 Theorem 2.16（p.18）の最大minor idealの完全性を用いる。2026-12-10に著者公開一次本文で、gradeが期待値 n−m+1 のときEagon–Northcott複体が完全となることを確認した。ここでは正則11変数環内の2×3行列、高さ2であり、階数4開の平滑性と余次元2の補集合を別途示す。正規性の最後の判定には [Stacks, Tag 031S](https://stacks.math.columbia.edu/tag/031S) のR1+S2判定を適用し、同日に一次本文を再確認した。六次式・正規化の具体的同定・導手の最小性は本稿の証明である。

成分全体の形式枝下界には [Stacks, Lemma 15.110.8, Tag 0C2E](https://stacks.math.columbia.edu/tag/0C2E) を用いる（既存BibTeXキー Stacks0C27）。2026-12-10に一次本文を確認した。excellent局所整域の有限正規化を完備化すると、上方各点の正規局所整域の完成の積となり、それらが元の完成環の極小素に対応する。本稿はEuler次数零正規化BをA[B]として有限双有理に延長し、q*上の二点を先に構成して適用する。定数交叉のnodeだけから成分全体の二枝を推測していない。一般定理自体の新規性は主張しない。

## 局所重複度と対数正準Poisson体の入力

2026-12-08に [Stacks Project, Lemma 43.15.3, Tag 0AZX](https://stacks.math.columbia.edu/tag/0AZX) を確認した。Noether局所環の有限加群に対するHilbert–Samuel重複度の結合公式を、零共鳴点の十最小素に適用する。七正則・三pinch枝、rho一般長さ3・他1から全重複度15、被約化13を得る。十最小素の尽性と各一般長さは本稿の結果であり、この既知公式の主張に含めない。

[Goodearl–Launois刊行版](https://www.numdam.org/item/BSMF_2011__139_1_1_0.pdf) Proposition 5.2(a), Corollary 5.3（印刷頁32–34）も一次本文を再確認した。log-canonical有理Poisson体で二有理関数の括弧が非零定数にならないという既知結果を、Sp型全非零表示パラメータと正共鳴L成分の稠密H軌道へ適用する。Lの体は中心C(h)上の対数四変数体なので、標数零の基礎体という同文献の仮定を満たす。Vでは有理Darboux対を直接構成するため、両者の双有理Poisson非同型が従う。具体的な有理座標変換・算術的中心・葉の分類は本稿の構成である。Mの対数部分体は正確二次部分体に過ぎず、同文献の不存在結果をその全関数体へ無条件に拡張しない。

## 線形切断に関する一次資料

[線形切断の文献比較](linear_section_literature.md) に、MayanskiyのV5分類・Gaussian同型・21/23次元、Loray–Pereira–TouzetのRat/Aff分類、Ito–Kanemitsu–Takamatsu–TanakaのnetとV5埋込み、Dubouloz–Kishimoto–Monteroの四・五様体のambient共役について、一次本文の定理・節・書誌を記す。V5の全幾何点延長・二次冪零元の正確7次元・長さ4交叉・同変section不存在は、既知分類と本稿の計算からの帰結であり先行性未確認。四・五様体の零fiberとCartan族等の全非零fiberの具体的分類も、本稿で得た結果として文献の主張と区別する。四・五様体の全Poisson分類はこれらの文献からは得られない。

四様体の全56方向のJacobi零点集合の被約台を正確33成分へ分解する結果の正本は `fourfold-full-classification.tex` である。DKM24のvector group compactificationと群作用、KuznetsovのHankel開軌道上の同変Poisson直線を既知の入力とし、全幾何点の被約成分分解を本研究の成果として区別する。2026-12-07に [DKM24刊行版](https://api.algebraicgeometry.nl/Article/20578/2024-4-018.pdf) Theorem 1.1・Corollary 3.14、および [Kuznetsov arXiv:2611.07079v1](https://arxiv.org/html/2611.07079v1) §3・Lemma 3.3・Corollary 3.5を一次本文で確認した。後者はスカラー倍を除く同変Poisson構造の一意性であり、全56方向の成分分解ではない。一次資料を対象とする今回の検索ではY4全Poisson成分の競合する尽性定理を確認できなかったが、不存在や包括的な新規性を保証しない。五様体の全成分尽性も、これらの文献からは得られない。


五様体の新しい17・16・16次元成分の正本は `fivefold-radical-direction.tex` と `fivefold-kernel-boundary.tex`。全126方向の接上界と実族・軌道の次元下界から認証し、既存トーラス固定二成分との分離には全点G軌道≤12、二つの新16成分の分離にはEuler外積縮約階数32/28を使う。指定交点の全完成環、crs≠0での全同型条件J/(J,c⁴)と有限群μ3/S3、三次切断Casimirによる全中心C(f)も本稿の具体的構成として扱う。さらに `fivefold-affine-nonintegrable.tex` と `fivefold-cubic-thickness.tex` で、全有理中心C・稠密葉を持つ別の17次元成分と、一般重複度3の15次元成分を構成した。非可積分17成分の全Artin横断環・重複度15、指定開での全同型と安定化群、rho族の全同型と全接層、二共鳴点と負共鳴三枝の全完成環、四つの追加15成分、稠密四軌道の全有限群、十五次元五成分の全中心・有理な一般葉の閉包を現行本文で証明した。さらに二トーラス型の三成分と非正規な節点自己交叉、k=0とk=1の全局所次元15/17を証明した。既存T型三成分と追加Sp型二成分の全表示族の中心・葉を決定し、零共鳴点の全被約十枝と六大域通過成分の尽性も得た。k=1の全125式を六正法枝へ分解し、零切断を加えた正確七形式枝・七大域通過成分と、新しい16・15・15次元成分を得た（`fivefold-one-positive.tex`）。これらの一般安定化単位成分Gm/Gm/Gaに加え、Mのδ≠0とL/Vの稠密H軌道で全同型・有限部分を含む全群を決めた。Mの反転z↔1/zと有限jump、L/Vの倍率二乗による商、三成分の全中心C(h)と有理葉、L/Vの双有理Poisson分離も本稿の具体的構成である。これらの群を既知の自己同型群の記述だけから推定せず、全正規化群のEuler係数を比較して証明する。さらに E/F の全 Euler 二平面から、一般安定化単位成分が Ga² の相異なる十五次元成分を二つ認証した。二成分の分離には平方零 pencil の等方性を用い、正評価三次元族の稠密開の有理一次化、全二平面の有理中心と葉、H 有理商の有理性、全有限パラメータの接次元跳躍も現行本文で証明する。正本と適用範囲は [E/F 幾何ノート](fivefold_ef_geometry.md)。全二平面の完全同型・全安定化群・明示商体、F Jordanと負共鳴の全局所環も決定した。さらに全normalizerの非共役障害で新E′成分を、L/V接跳躍の全三枝環と稠密軌道評価fiberの成分唯一性で新L′成分を分離した。元E/F交点には全81変数303二次式の有限模型を与える。[q*の新17成分](fivefold_qstar_local.md) を含む全成分の現在の認証済み下界は五十三（21,18×2,17×3,16×7,15×36,14×4）であり、既知rank4の56成分中55成分がq*を通る。全空間の尽性や包括的新規性を主張しない。2026-12-07に次の一次資料の適用範囲を再確認した。

- [DKM24刊行版](https://api.algebraicgeometry.nl/Article/20578/2024-4-018.pdf)、Corollary 3.10、p.603：五様体の全自己同型群を与える既知入力であり、Poisson成分分類ではない。
- [Mayanskiy arXiv:1303.5916](https://arxiv.org/pdf/1303.5916)、Theorem 3、および [LPT著者本文](https://w3.impa.br/~jvp/fano.pdf)、Theorem 7.1・§9：対象はFano三様体。quintic del Pezzo threefold V5の分類をY5へ流用しない。
- [Kuznetsov arXiv:2611.07079v1](https://arxiv.org/html/2611.07079v1)、Corollary 3.5：偶数次元catalecticant多様体の指定した同変Poisson構造の一意性であり、Y5の有限一般安定化成分ではない。

今回の限定的な一次資料検索では、K由来のY5三成分を直接記述する先行定理を確認できなかった。これを不存在や新規性の保証とはせず、包括的な照合を残す。書誌は既存の `DKM24`, `May15`, `LPT13`, `Kuz26Catalecticant` を用いる。全K閉制限、純三次必要条件の正規整性、全接錐からの方向排除と全局所次元上界29も本稿の具体的計算として区別する。k=1で加えたM/L/V三成分および両共鳴点の被約尽性についても、同等の具体的先行定理との包括的照合は未了である。追加検索語は Poisson structures / odd symplectic Grassmannian IG(2,5) / del Pezzo fivefold / hyperplane section Gr(2,5)。検索で直接の同一結果を確認できないことを先行性の証明とはしない。

## 全安定化群と障害模型に用いる一次資料

2026-12-08に [Stacks Project, Tag 0AZX, Lemma 43.15.3](https://stacks.math.columbia.edu/tag/0AZX) の本文を再確認した。
Noether局所環の有限加群と定義idealに対し、最高次元素点での長さを係数とするHilbert–Samuel重複度の加法式である。
L/V頂点の全P+の二次初期模型による上界6と、L/VおよびC^K_17の固定評価fiberからの下界1+4+1を比較する。
低次元枝や埋込素はこの最高次元加法式に寄与せず、それらの不在は結論しない。
重複度一の第三の被約完備整域の正則性は、本文で有限Noether正規化・階数一・正規性から証明する。
BibTeXキーは既存の `Stacks0AZX` を用いる。具体的な頂点・交叉・閉制限の同定と包括的新規性は区別する。

次の入力は2026-12-07に一次本文を確認した。

- Dubouloz–Kishimoto–Montero, *Del Pezzo quintics as equivariant compactifications of vector groups*, Algebraic Geometry **11** (2024), no. 4, 593–619, DOI: 10.14231/AG-2024-018。 [刊行版 Corollary 3.14、p.606](https://api.algebraicgeometry.nl/Article/20578/2024-4-018.pdf) は四様体の自己同型群について、核が Ga⁴⋊Gm、商が PGL₂ の完全列を与える。従って複素数体上で全自己同型群は連結・次元8である。本稿の `eq:fourfold-affine-faithful-Levi` では、具体的な作用から忠実Levi群を `(SL₂×Gm)/〈(−I,−1)〉` と確認する。有限安定化群はこの実作用から計算し、引用文献の分裂という表現だけから有限中心を処理しない。
- [Stacks Project, Tag 00SB, Lemma 10.135.3](https://stacks.math.columbia.edu/tag/00SB)：体k上の有限型k代数が局所完全交叉ならCohen–Macaulayである。五様体の三二次障害模型では、まず本文の一様階数評価により三式が正則列になることを示し、この補題を適用する。
- [Stacks Project, Tag 031S, Lemma 10.157.4](https://stacks.math.columbia.edu/tag/031S)：Noether環の正規性はSerreの条件 `(R₁)` と `(S₂)` に同値である。同じ障害模型について、完全交叉のCohen–Macaulay性から `(S₂)`、特異点集合の余次元評価から `(R₁)` を確認して適用する。具体的な模型の正規性をStacksの補題そのものの主張とは扱わない。
- [Stacks Project, Tag 054Q, Lemma 33.8.6](https://stacks.math.columbia.edu/tag/054Q)：既約schemeの幾何学的既約性と、その関数体中の分離代数閉包が基礎体に等しいことの同値。五様体の三族では滑らかな二次曲線の表示から相対代数閉性を証明して適用する。
- [Stacks Project, Tag 0559, Lemma 37.27.5](https://stacks.math.columbia.edu/tag/0559)：既約な底への有限型射の生成ファイバーが幾何学的既約なら、底の非空開上で全ファイバーが幾何学的既約になる。五様体のCasimirで、別途有限個の臨界値も除いて一般ファイバーを滑らかな一枚の葉とする。両Tagの本文・仮定を2026-12-07に確認した。具体的なCasimir体C(f)の決定は本稿の証明であり、標準補題そのものの新規性は主張しない。

全安定化群・一般スカラー同型の具体的証明は [fourfold_affine_stabilizers.md](fourfold_affine_stabilizers.md) と主原稿 `sec:fourfold-affine-stabilizers`、三障害模型の証明は [fivefold_first_obstructions.md](fivefold_first_obstructions.md) と対応本文に置く。四様体の全33成分分類に加え、これらの具体的な安定化群・同型条件・障害模型の幾何は本研究で証明した結果であるが、先行研究との網羅的比較による新規性の徹底確認は未完了である。引用した標準的な自己同型群の結果、完全交叉のCohen–Macaulay性、Serreの判定法自体について新規性を主張しない。

## 次数二還元と射影空間の葉層

Maurício Corrêa and Alan Muniz, *Holomorphic foliations of degree two and arbitrary dimension*, arXiv:2207.12880v6, 2026-12-03。一次本文：[version 6 PDF](https://arxiv.org/pdf/2207.12880v6)、[書誌・版情報](https://arxiv.org/abs/2207.12880v6)。2026-12-06にTheorem A（p.1）、§2の定義とTheorem 2.6（p.6）、§6の主定理の証明構成（p.18）を確認した。安定接層を処理するLemmas 4.1–4.2を含めた全証明の独立監査は未実施である。

Theorem AはP^n上の**次元2・次数2の葉層空間** Fol(2,2,n) の既約成分を尽くす。葉層は飽和接層を持ち、定義するtwisted formの零点は余次元2以上という条件を含む。代数的可積分性の否定やnormal crossingを仮定する主定理ではない。n=4では、Theorem 2.6のpartition除外条件と合わせて次の八成分となる。

| 型 | P4上の成分 |
| --- | --- |
| 対数型・有理型 | Log(1,2,2;2,4)、Log(1,1,3;2,4) |
| 対数型 | Log(1,1,1,2;2,4)、Log(1,1,1,1,1;2,4) |
| 線形引戻し型 | LPB(2,2,4) |
| Affine-Lie型 | ALie(5,2;4)、ALie(4,1,2;4)、ALie(3,2,2;4) |

最初の二つの対数型は有理葉層の成分でもある（§2, Example 2.2とRemark 2.1）。Affine-Lie型のpartitionはそれぞれ(5)、(4,1)、(3,2)であり、(3,1,1)、(2,2,1)、(2,1,1,1)、(1,1,1,1,1)はTheorem 2.6の除外に該当する。null-correlation成分はn≥7にのみ現れ、P4には加わらない。ここでの八成分という結論は、同論文の主定理をn=4へ適用したものであり、本研究による新規な分類結果ではない。

本研究での具体的接続は `lem:fourfold-quadratic-projectivization`。Hankel A4上の係数次数≤2の双ベクトルは、係数の二次斉次化とEuler列でP4へ正則延長する。非零rank2の延長をπ、飽和像葉層をFとし、πをdet(TF)の切断と見た零因子をDとすると、det(TF)=O(D)、deg F=2−deg D∈{0,1,2}である。これは本文の直接証明である。このP4はHankel座標[1:a:b:c:d]のコンパクト化であり、極の反例を与えた標準平面射影とは区別する。既存の極の反例は有効である。

2026-12-07には同じv6の§2.3とTheorem 2.6を一次本文で再確認した。本研究の新七次元二成分の一般元 qρ=e∧(h+ρz)、(e−∂d)∧(h+z) は、Hankelコンパクト化P4上でALie(4,1,2;4)、ALie(5,2;4)に属する。生成冪零行列の冪の階数はそれぞれ(3,2,1,0)、(4,3,2,1,0)であり、全3-minorsのgcdが定数となることも検証して、因子的零点のない次数2葉層という適用条件を確認した。既知のP4のAffine-Lie族自体の新発見とは扱わない。

Y4上では全56方向のJacobi接7と族次元7により、この二族が相異なる全7次元Poisson成分になることを直接証明した。さらにG7/L3/T3の全低次補正と次数≤1の全分類により、rank≤2被約台は正確六成分、一般rank2全Poisson成分は正確四つと決定した。この尽性は上の外部葉層分類には依存しない。八葉層成分の全交叉・次数0/1と因子的零点の幾何的対応は追加比較として残し、全rank≤2schemeの厚み・境界特殊軌道は未決である。線形条件との交わりは可約になり得るので、Y4の成分数を八と数えない。具体結果の包括的先行性は未確認。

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

本研究では、HP25の可換図式から拡張束による階数公式を導き、固定したdegree5 stable bundle $\xi$のrankが1,2,3,4の場合の一般階数が、それぞれ6,6,2,6であることを証明した（主原稿 `prop:fo-rank`, `cor:fo-generic-ranks`、下記§13）。degree5 line bundleのČech式とその行列転置は二つの純26次元成分を与え、theta groupの作用により純Heisenberg族、さらにreverse/forward CG成分と同定した（`thm:elliptic-components`, `thm:elliptic-heisenberg`, `thm:cg-heisenberg`）。rank2・3・4の束からのFO構成は、それぞれ反転Gaussian・Gaussian・純−成分へ同定済みである（`thm:all-stable-fo-components`）。この結論は全H5分解・level降下・射影空間への自然性を追加して得るもので、HP25自体の定理として引用しない。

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

主原稿の座標との対応は次の通り。$H_i=E_{ii}-E_{55}$ ($1\le i\le4$)を基底とし、$s=\sum_{i<j\le4}s_{ij}H_i\wedge H_j$と書く。Grassmannian上ではその像$\rho(s)$を使う。

| type | $\alpha,\beta$ | $w=\beta-\alpha$ | $\iota_w s$ | $(s_{12},s_{13},s_{14},s_{23},s_{24},s_{34})$ |
|---|---|---|---|---|
| adjacent | $e_1-e_2,e_2-e_3$ | $(-1,2,-1,0,0)$ | $\lambda(H_1-H_3)$ | $(a,2a+\lambda,2b-c,a,b,c)$ |
| disjoint | $e_1-e_2,e_3-e_4$ | $(-1,1,1,-1,0)$ | $\lambda(H_1-H_2+H_3-H_4)$ | $(-a+b+\lambda,a+c-\lambda,b+c+\lambda,a,b,c)$ |

表の2本のcontractionは、上記の$H_i=E_{ii}-E_{55}$基底で独立に記号計算して確認した。両行とも$w_5=0$なので$w(H_i)=w_i$であり、$\iota_w s$の$H_i$係数は、それぞれ$(\lambda,0,-\lambda,0)$と$(\lambda,-\lambda,\lambda,-\lambda)$となる。係数和が零なので右辺の$E_{55}$成分も消える。これは指定した基底で表の式が成立するという確認であり、別のCartan基底で同一tensorを表す場合には座標変換が必要である。したがって族そのものは既知のBD構成に由来する。一方、Grassmannianの全Poisson schemeにおける既約成分性はBD分類の結論ではない。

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

## 13. 楕円FO族の確定結果と残る成分比較

階数公式、固定した束に対する一般性、degree5 line bundleの明示族と純CG成分の同定は証明済みである。証明の正本は主原稿 `sec:elliptic` と [elliptic_geometry.md](elliptic_geometry.md)。rank2・3・4の束からのFO構成の成分比較は以下に述べる通り解決済みである。明示Casimir構成の完成は残る課題である。

### 拡張束による階数公式

滑らかな楕円曲線$C$上の正次数のendosimple bundle $\xi$について、$H^0(\xi^*)=0$、$n=\deg\xi$、$\dim U=d$とする。[HP25, §2.2]の拡張

\[
0\longrightarrow U\otimes\mathcal O_C\xrightarrow{i}E\xrightarrow{p}\xi\longrightarrow0
\]

のclass $e$が$U^*\to\operatorname{Ext}^1(\xi,\mathcal O_C)$として単射なら、主原稿 `prop:fo-rank` は

\[
\operatorname{rank}\Pi=d(n-d)+1-h^0(C,\operatorname{End}E)
\]

を証明する。[HP25, Lemma 2.2.1の証明, (2.3),(2.5)]の束$\mathcal B=\underline{\operatorname{End}}(E,U\mathcal O_C)$について$h^0\mathcal B=1$、$h^0\mathcal B^*=dn+1$となる。接続写像$\delta:H^0\mathcal B^*\to\operatorname{Ext}^1(\xi,U\mathcal O_C)$の像は$F=\operatorname{End}(U)e$を含む。これは次の写像$j(\eta)=i[1]\eta p$に対して、extension triangleの$ep=0$から$j(F)=0$となるためである。$\dim F=d^2$を除くと公式を得る。本文の証明を論理点検し、この包含について独立担当による内容確認も行った。形式証明器での検証ではない。

### 任意に固定したdegree5の束に対する一般階数

H. Lange and P. E. Newstead, *Coherent systems on elliptic curves*, International Journal of Mathematics **16** (2005), no.7, 787–805. DOI: 10.1142/S0129167X05003090. [arXiv:math/0411064v3](https://arxiv.org/pdf/math/0411064)。刊行情報は[著者の研究一覧](https://www.liverpool.ac.uk/~newstead/papers)とも照合した。

- Introduction主定理(iv)をcoherent systemの型$(n,d,k)=(r+2,5,2)$に適用すると、$0<\alpha<5/r$でmoduliは非空。
- Theorem 4.3とProposition 4.6により、一般の$E$は$\gcd(r+2,5)$個の同じ傾斜の相異なるstable bundleの直和であり、$\mathcal O_C^2\to E$は部分束、商はpolystableとなる。$r\in\{1,2,3,4\}$なら商はstable。
- Atiyah57, Theorem 7直後のCorollary(i), p.434は、coprime rank/degreeのindecomposable bundleがdeterminantで一意に決まることを示す。楕円曲線の平行移動の$\operatorname{Pic}^5(C)$への推移性により、上の存在を任意に固定した$\xi$へ移せる。
- 安定性・半安定性の開性、自己準同型空間の半連続性から、固定$\xi$のGrassmannianの一般点に結論を移す。$r=3$で半安定領域の$h^0\operatorname{End}E\ge5$を示す際は、Atiyah57, Theorem 5(ii), Corollary 1, Lemma 17(i)を使う。

従って主原稿 `cor:fo-generic-ranks` により、任意に固定したdegree5 stable bundleについて次が成り立つ。

| $\operatorname{rk}\xi$ | $\operatorname{rk}E$ | 一般の $h^0\operatorname{End}E$ | Poisson一般階数 |
|---:|---:|---:|---:|
| 1 | 3 | 1 | 6 |
| 2 | 4 | 1 | 6 |
| 3 | 5 | 5 | 2 |
| 4 | 6 | 1 | 6 |

M. F. Atiyah, *Vector bundles over an elliptic curve*, Proceedings of the London Mathematical Society (3) **7** (1957), 414–452. DOI: 10.1112/plms/s3-7.1.414. [一次論文PDF](https://math.berkeley.edu/~nadler/atiyah.classification.pdf)。上記の定理・補題は本文で確認済み。

### 純Heisenberg・CG成分と四つのstable-bundle FO族の同定

$C:y^2=x^3+ax+b$、$L=\mathcal O_C(5p_\infty)$について、Čech/Massey式は主原稿の三次元線形族$\Pi_0+a\Pi_a+b\Pi_b$に一致する。`scripts/verify_elliptic_component.py` はこの等式を$\mathbb Q[a,b]$で検証し、全Jacobi恒等式、純126表現への包含、全252方向の接空間計算による26次元成分性を独立に検証する。

theta groupについては D. Mumford, *On the equations defining abelian varieties. I*, Inventiones Mathematicae **1** (1966), no.4, 287–354, DOI: 10.1007/BF01389737, [一次論文PDF](https://pazuki.perso.math.cnrs.fr/index_fichiers/Mumford66.pdf) の§1 Theorem 1 (p.293), Proposition 3 (pp.295–296), Theorem 2 (p.297)を使う。degree5 line bundleのtheta groupが5次元Schrödinger表現を与えることと、平行移動に関するMassey product・Serre pairingの自然性から、FO tensorは射影Heisenberg不変となる。

本研究の純Heisenberg固定Poisson schemeの分類を併用すると、直線束FO族の成分は純$+$の$\mathcal C_+$、転置族の成分は純$-$の$\mathcal C_-$と一致する。主原稿 `thm:cg-heisenberg` の明示共役式により、前者はreverse CG、後者はforward CGの成分である。これらを別々の成分として重複加算しない。

さらに、任意のdegree5 stable bundle $\xi$（$\gcd(\operatorname{rk}\xi,5)=1$）のFO構造もHeisenberg固定部分の$G$飽和に入る。[elliptic_geometry.md](elliptic_geometry.md) §5の証明は、determinantによるtheta groupの写像が中心を$z\mapsto z^r$に送ることから$e_\xi^r=e_{\det\xi}$を導き、交換子pairingの非退化性を確認する。この帰着は全大域Poisson構造にHeisenberg対称性があるという主張ではない。

**成分比較は任意の正のrankについて証明済み**であり、閉包は順に$\mathcal C_+,\mathcal C_{\mathrm{ref}},\mathcal C_{\mathrm{rat}},\mathcal C_-$となる。任意の正のrank rは5を法とする剰余へ還元する。主原稿 `thm:all-stable-fo-components`、`cor:all-positive-rank-fo` と [elliptic_geometry.md](elliptic_geometry.md) §6を参照。一般階数の一致だけからではなく、順序付きlevel5によるP¹への降下、SL2(F5)の完全性と中心作用、17固定成分の完全分解、同じ束のP⁴-FO構造への自然性を用いる。

### 射影FO構造の区別に使う一次資料

A. Chirvasitu, R. Kanda and S. P. Smith, *The symplectic leaves for the elliptic Poisson bracket on projective space defined by Feigin–Odesskii and Polishchuk*, [arXiv:2210.13042v3](https://arxiv.org/pdf/2210.13042)（2023-12-11）。Theorem1.2(1)、Theorem1.5とその直後の記述を確認した。n=5、直線束のFO構造q5,1では零次元の葉、すなわちPoisson零点集合は楕円曲線そのものとなる。

Markarian–Polishchuk [MP24, §3.2, Lemma3.2.1(i), Lemma3.2.3]では、rank2 degree5の束によるq5,2の零点集合は、その双対束の射影束と同型の楕円ruled surfaceとなる。零点集合の次元の違いは、基底・スカラーを変えても保たれる。本研究はこれをFO rank2族と純＋族の区別に使う。

同じ三著者の *Feigin and Odesskii’s elliptic algebras*, [arXiv:1812.09550v3](https://arxiv.org/html/1812.09550v3)（2020-06-23）, Proposition5.5はQ_(n,n−1)が全パラメータで可換多項式環となることを証明する。本稿のq5,4=0には、次数1の線束5本の和をmiddle termとする独立幾何証明も付けた（`lem:rank-four-projective-zero`）。未確認の量子化と幾何FOの対応を、この証明の追加仮定としない。以上は確認したpreprint版を指定した引用であり、刊行版の書誌は未照合。

P. Seidel and R. Thomas, *Braid group actions on derived categories of coherent sheaves*, Duke Mathematical Journal **108** (2001), no.1, 37–108, [arXiv:math/0001043v2](https://arxiv.org/pdf/math/0001043)。Definition2.7、Proposition2.10のinverse spherical twistのdg構成と自己同値性を確認した。これをO_Cに適用した普遍拡張、Atiyahの束の分類、HP25 Lemma2.2.1のMassey式を組み合わせ、Grassmannianのmultiplicity 2でもrank rとr+5のFO構造がG＋非零スカラーで同型と証明する（`prop:fo-rank-periodicity`）。このGrassmannianへの適用は本稿の議論であり、ST01自体のPoisson分類定理として引用しない。

### Plücker一次式によるCasimir mapの候補

$Y=\operatorname{Pic}^1(C)$上で、$L\in Y$に対し

\[
A_L=H^0(C,\xi\otimes L^{-1}),\qquad B_L=H^1(C,L^{-1})
\]

とおく。ここでは$\operatorname{rk}\xi=3$、$\deg\xi=5$、$\dim U=2$とする。rankはそれぞれ2と1であり、拡張から$A_L\to U\otimes B_L$が生じる。行列式は拡張parameterのPlücker一次式である。正規化したPoincaré bundleとFourier–Mukaiのrank/degree変換によって$\deg A=-3$、$\deg B=1$、従って

\[
N=(\det A)^{-1}\otimes B^{\otimes2}
\]

のdegreeが5となることを目指す。このfamilyとしての構成と正規化を含むdegree計算は**証明未完成**である。完成すれば、determinantが5つのPlücker一次式を与え、$\operatorname{Gr}(2,5)\dashrightarrow\mathbb P H^0(Y,N)$という写像が得られる見込みである。各$L$での行列式の消滅は$H^0(E\otimes L^{-1})\ne0$と同値なので、middle term $E$の同型類のみに依存する。fixed-middle-term symplectic leavesの記述を適用できればCasimir mapの候補となるが、その適用定理と仮定も別途明示する必要がある。

次に必要なのは、(a) 上のfamilyとdegree計算を正規化を含めて厳密に構成する、(b) 得られる5つのPlücker一次式の独立性と写像のgeneric rank4を示す、(c) common kernelのrank2 foliationがGaussian族のものと一致し、そのbivectorとの比が定数となることを示す、という3点である。特にbase elliptic curveと元の$C$の同定にはdual Grassmannianの取り違えを避ける必要がある。

### 非可換Grassmannianの既知構成との比較

E. M. Rains, *Filtered deformations of elliptic algebras*, arXiv:2107.13540v2 (2022-02-17)。刊行先は *Hypergeometry, Integrability and Lie Theory*, Contemporary Mathematics **780** (2022), 95–154, DOI: 10.1090/conm/780/15689（刊行情報は関連一次論文の文献表とも照合；この調査で直接読んだ本文はarXiv v2）。

- https://arxiv.org/html/2107.13540v2
- §2, Example 2.5直後のRemarkの末尾は、elliptic algebraのuniversal deformationの可換極限としてdegree5の場合に$\operatorname{Gr}(2,5)$が現れ、twistによりその非可換変形を得ると述べる。
- したがって「楕円曲線からGrassmannianの非可換変形を作る」ことを本研究の新規な一般構成として扱わない。
- この非可換変形のsemiclassical bivectorが本研究のGaussian族と一致するか、上記のrank3degree5 FO族と一致するかは今回未検証。本文にGr(2,5)の全Poisson schemeにおける26次元成分性の定理は見つからない。5つの中央変数とGaussianのPlücker Casimirの比較が有効な次の手順である。

## 14. Heisenberg不変二次括弧とBring曲線

G. Ortenzi, V. Rubtsov, S. R. Tagne Pelap, *On the Heisenberg Invariance and the Elliptic Poisson Tensors*, Letters in Mathematical Physics **96** (2011), no.1–3, 263–284. DOI: 10.1007/s11005-010-0433-1. [arXiv:1001.4422v2](https://arxiv.org/pdf/1001.4422).

- 一次本文の§4（PDF pp.9–10）、式(17)–(20)を確認した。C⁵上のH5不変二次Poisson括弧を6係数と4個の二次式で記述し、q5,1、q5,2およびskew-polynomial型を扱う。
- 本研究のGr(2,5)上の固定空間は12次元・23二次式である。射影空間への下降は存在するが逆向きは一般に成立せず、この先行論文をGrassmannian固定スキームの分類として読み替えない。本稿の17素成分への分解は別のideal計算と幾何的素性証明を要する。

H. W. Braden and L. Disney-Hogg, *Bring’s curve: old and new*, European Journal of Mathematics **10** (2024), article3. DOI: [10.1007/s40879-023-00706-0](https://doi.org/10.1007/s40879-023-00706-0). [arXiv:2208.13692](https://arxiv.org/abs/2208.13692)。一次刊行本文§2、Definition2.3の直後に、巡回模型 (x−1)y⁵−(x+1)x²=0 が明記される。

M. Weber, *Kepler’s small stellated dodecahedron as a Riemann surface*, Pacific Journal of Mathematics **220** (2005), no.1, 167–182. DOI: 10.2140/pjm.2005.220.167. [一次論文PDF](https://msp.org/pjm/2005/220-1/pjm-v220-n1-p09-p.pdf)、Proposition3.1が上の巡回模型の出典である。

本研究の曲線f(t,w)=(w−2)(w−4)²+4t⁵(w−6)=0は、x=(w−4)/2、y=−tによりこの既知模型へ変換される。Bring曲線そのものやその種数を新しい曲線の発見として主張しない。今回証明するのは、Heisenberg固定Poissonスキーム内での次数15の完全線形系による実現と、全252方向での26次元成分性である。PGL5軌道の粗モジュライがBring曲線そのものであるという主張はしていない。

M. Kaneko and M. Kuwata, *Bianchi’s elliptic quintic curves and several modular function fields of level ten*, Frontiers in Combinatorics and Number Theory **1** (2026), 1–15, DOI [10.3934/fcnt.2026001](https://doi.org/10.3934/fcnt.2026001)、[arXiv:2510.27395v2](https://arxiv.org/html/2510.27395v2)。一次本文の式(1.1)、式(4.4)、Theorem4.1を確認した。ξ³−ξ²+φ⁵ξ+φ⁵=0は、level5付きBianchi楕円五次曲線に非零2-torsionを付加したBring曲線の模型である。本稿の f(t,w) は φ=t、ξ=(4−w)/2 の代入でこの式の−8倍に一致する。Gaussianの基底曲線の五つのPlücker関係もBianchiの式と一致し、さらに pr_+Π_B=40t²pr_+Γ(1,t) を全係数で確認した（`prop:bring-two-torsion`）。

一般点の安定化群25元、射影安定化群50元、G共役条件がA5軌道と一致すること、粗商B/A5≅P¹への一般次数60は、MP24の射影FO零点集合と偏極付き楕円scrollの自己同型群を用いる本稿の議論である（`prop:bring-rational-quotient`）。曲線の既知のmodular表示と、Grassmannian上のPoisson構造の成分性・同型判定を区別する。

## 15. 現在の主結果に対する新規性照合の範囲

[Liu–Voloshyn, Definition 2.1, Theorem 2.2, (2.4)–(2.5)](https://arxiv.org/pdf/2611.21263v1) の定数型 Belavin–Drinfeld 分類を使用する。修正係数 $\sigma^2\ne0$ で逆テンソルを $C$ とすると、交代テンソル $A$ から $r=C/2-A/(2\sigma)$ に移す。Grassmannian 上で同じ双ベクトルを与える異なる持上げと、特殊な Cartan パラメータも含む [像の同型判定](../papers/sections/sixfold-bd-exhaustion.tex) には、作用の核と全持上げの別の議論を用いた。この分類は三角型や持上げのない構造には適用しない。

[Demailly–Kollár, Main Theorem 0.2(3)](https://arxiv.org/pdf/math/9910118) の複素特異性指数の下半連続性を用いる。[四成分の七軌道](sixfold_torus_three.md) の対数的標準性について、非零ファイバーが同型である退化を作り、極限の巡回境界での閾値を用いた。因子の列挙とその全ファイバーはこれと別の議論である。以上の具体的帰結の新規性は未確定。

[固定成分の移行定理](../papers/sections/sixfold-torus-transfer.tex) では、半単純ベクトル場の零集合の余次元と法束の行列式に対する作用から、Koszul 複体で非自明ウェイトにおける全変形を調べる。トーラスの固定部分とその軌道飽和の間での成分性、次元差、一般横断長の一致が結論となる。これらの優先性は未確定である。

[根を含む場合](sixfold_torus_multiroot.md) には中心化群の半単純部分を用いて十二成分を得た。二次元ブロックでは相反するウェイトの共存によって冪単安定化群も現れる。三次元ブロックでは対数形式の評価から二つの有理 Casimir を持つ階数四の双ベクトルが分離される。[二重ブロック二つの除外](sixfold_torus_221.md) には軌道次元と飽和後の次元上界の比較を用いた。これらの分類結果の優先性は未確定である。

[Ascher ほか, Moduli of boundary polarized Calabi–Yau pairs, Proposition 4.9 の証明、25–26頁](https://arxiv.org/pdf/2307.06522v1) は、対数的標準な場所に由来するフィルトレーションの Rees 環を使い、積との双有理比較で試験配置の対数的標準性を示す。[反標準切断のアフィン軌道閉包](sixfold_axis_regular.md) では、任意の曲線に沿う極限に対して多重標準形式の極と単項式付値を直接比較する。原論文の命題と対象を区別し、この帰結の優先性は未確定とする。

[正則な射影トーラス](sixfold_projective_short.md) では線形代数群の極大トーラスの共役性と指標格子の標準形を使う。射影類の対称性からアフィン安定化群の対称性を推論することはできない。[巡回極限での全次数の積分](sixfold_cyclic_two.md) は、低階数の基点で指標を固定した微分の完全性を行数の異なる二平面の間で比較する。非退化な逆形式の変形理論や修正 Yang–Baxter 方程式の分類だけではこの比較は得られない。いずれも優先性は未確認である。

本研究では17個の修正係数非零のr行列型成分、十四の26次元成分、三つの25次元・一般階数4の成分、23次元成分に加え、一般階数6の27次元成分C_27,6と25次元成分C_25,6、さらに三次元トーラスからの五つの25次元成分、二次元トーラスからの追加64個（第6平面と C_23,nr は同一）、一次元トーラスの二成分退化因子からの追加10個、標準極限での極大な正集合からの一般階数四の追加13個、三重ブロックの三成分、超平面からの八・七・二十七成分および第11軸を離れる一成分を構成し、[**189個の相異なる既約成分**](topics/sixfold.md)を明示した。次元別には27次元が3、26次元が15、25次元が28、24次元が81、23次元が13。追加した有理族C_25,4^nlは一般安定化群の単位成分Ga²を持ち、C_25,finは一般有限安定化群を持ってその射影化がPGL5の稠密開軌道を持つ。C_23,nrに沿う全Poissonスキームは一般重複度8を持ち、その横断Artin環のHilbert関数は(1,5,2)である。成分性と相違の証明は主原稿、有限計算の正本は各検証コードと証明書にある。

純成分C_±はHeisenberg不変五次曲線のG飽和、順逆CG変形成分、次数5直線束FO族とその転置族として同定済み。さらに純二表現内の被約スキームの既約成分を、C_+とC_-∪D20として尽くした。D20は四つの混合成分に真に含まれるので全体の成分に数えない。全成分の尽性に残るのは混合94変数idealの最小素分解であり、既知の混合187成分以外の存在は未決である。**既約成分数の下界は189**である。

2026-12-06に、今回の純尽性・混合成分と直接関係する次の一次本文を再確認した。

- [Belmans–Smirnov, arXiv:1911.09414v2](https://arxiv.org/html/1911.09414v2) のTheorems A/BとIntroduction：全局polyvectorの表現論と高次コホモロジーを与える。Jacobi零点スキームの既約成分を決めるものではない。
- [Benedetti–Kuster–Muniz, arXiv:2604.05553v2](https://arxiv.org/html/2604.05553v2) のTheorem5.1とIntroduction末尾：高余次元の最小次数foliation族を構成する。これらの族が成分を尽くすかは同論文では未解決としている。本稿の純rank2の共通因子分類と、rank4評価模型・接錐idealを使う純尽性は、この構成だけからは従わない。
- [Hua–Polishchuk, 訂正済みarXiv:2404.03935v2](https://arxiv.org/html/2404.03935v2) の§2.2、Theorem3.2.2：GrassmannianのFO構成とKodaira cycleの場合のtwisted standard構造を扱う。全大域Poissonスキームや今回の有限安定化群成分の尽性を与えるものではない。

半中央方向から得たC_(26,Ga³)は、一般rank6・一般G/H軌道21/22を持つ追加成分である。全4法方向の有理積分と全接26の一致、既知七つの26次元成分との分離は現行本文で証明した。正9変数の五枝、両18次元軌道閉包の包含、P1/P2の全非標準成分捕捉、P_J全56変数の有限模型、可換冪零二族のJordan層の軌道分類も本文へ統合した。型(2,3)のGa³を固定する三次四パラメータ族と正則有理四パラメータ族から、二つの26次元成分も構成した。型(3,3)とは行列型で分離し、型(2,3)の二成分同士はBorel安定25次元線形包のproper incidenceで分離する。第二型(2,3)成分では、全四変数族に沿う第五法方向の多項式一次厚みを構成し、完成局所環C[[26,d]]/(d²)と一般重複度2まで決定した。

[補助点 q30 を通る第二の26次元成分](sixfold_q30_new_component.md) C_(26,*) は、一般安定化代数の総像・共通核次元が C_(26,Ga³) と同じ (3,3) である。一般安定化代数の階数1の元の射影軌跡に孤立点があるかどうかで区別する。両成分は q30 で正則で、通常のスキーム交叉は正則25次元である。四パラメータの恒等式と全252方向の接計算を用いた本研究の結果であり、包括的な先行性照合は未了である。

[射影軌跡が三点の二成分](sixfold_ga3_three_points.md) では一般安定化代数の階数一の部分が三つの相異なる射影点からなる。これらと上の二成分との区別には、実際の全方向の接次元と安定化代数の共役不変量を使う。既知の構成との全対応や先行性は未確認である。

[第四の通過成分](sixfold_q30_diamond.md) は、安定化部分群の型も階数一軌跡の型も C_(26,Ga³) と同じである。[既知三者](sixfold_q30_triangle.md) と D に沿う法線を比較して分離する。q30 では古典 Yang–Baxter 錐の射影像に入らないことが [全局所次元の証明](sixfold_q30_dimension.md) で分かっている。一般全接次元28と非被約性は全 Jacobi 計算による。[一般長5](sixfold_diamond_length.md) は二次障害の余核と三次関係から従う。[q30 での尽性](sixfold_q30_multiplicity.md) は重複度の結合公式を用いた本研究の局所計算であり、26次元成分に限る。この族について文献上の先行性を網羅的に確認したわけではない。

文献比較としての結論は次の通り。

- BD triples、Cartan parameters、modified CYBE、標準Poisson構造、Cartan twist、楕円FO構成は既知である。これらから得る族の存在と、本稿での全252方向の成分性・相違・境界・同定を区別する。
- 本稿の追加的な主張は189成分の成分性と区別、全T固定・全Heisenberg固定スキーム、純二表現の被約成分の尽性、CG/FOとの同定、一般安定化群と特定の同型条件、および残る全尽性の94変数問題への還元である。純19変数二次障害idealそのものの分解と、D20点の18変数二次障害の根基七分解は異なる計算である。
- 混合94変数の最高二次数の13変数閉部分については、四線形枝への被約分解と制限スキームの位数3冪零元を得た。この結果だけから全Poissonスキームの非被約性は結論しない。全方向の局所計算とNakayamaにより別に証明したのが、C_23,nrに沿う横断長さ8である。
- 確認済みのBD、GSSV、Yakimov、Lu–Matviichuk、Liu–Voloshyn、Hua–Polishchuk、foliation文献には、今回の純尽性、追加した25次元成分、第二の27次元成分、一般横断長さ8を持つ23次元成分と同等の定理を見いだしていない。一般非被約成分についてもGr(2,5)・Poissonパラメータスキームを対象とする検索を行った。**検索で見つからないことは新規性の証明ではなく、包括的な先行性の最終確認は未了**である。
- 一般重複度と横断長さの比較には、[Stacks Project, Lemma 43.15.3, Tag 0AZX](https://stacks.math.columbia.edu/tag/0AZX) のHilbert–Samuel重複度の加法公式を使う。2026-12-06に一次本文を確認した。q_nrおよびq6で被約台が滑らかで唯一の成分なので、一般点の局所環の長さはそれぞれ完成局所環の重複度8、4に一致する。q6の形式環C[[u1,…,u25,d]]/(d⁴)は本稿の全パラメータ三次jetと四次障害から導いたものであり、この一般可換環論の補題だけによる結論ではない。
- Gaussian構成の制限同型は[BFM23, Lemma3.5]、rational foliation構成は[CPV09]、楕円Grassmannian Poisson構成は[HP25]、束とcoherent systemは[Atiyah57,LN05]、theta groupは[Mumford66]、非可換変形は[Rains22]に先行する。既知の入力を適切に引用する。
- 混合94変数の全成分に対し、12次元最高点軌道に沿う射影法錐が一点と三つのP¹からなる固定方向集合に交わることを証明した。これは既知のBorel固定点定理を入力とし、具体的な94次元法表現の7次元U_+不変空間と四指標の計算を本研究で行う。最低次数7変数の閉切片の根基は単一のrank4二次式Deltaであり、Deltaの冪零位数は3。ただし全94変数の局所枝の分類とは異なる。
- 未解決なのは混合94変数の最小素分解による全成分の尽性、全境界と特殊軌道の同型条件、低階数に支持する冪零構造、固定楕円曲線のFOパラメータの明示対応、非可換変形との具体的比較である。純部分の被約尽性を、特殊軌道や非被約構造まで含む完全分類と読み替えない。

## 16. 法錐による全成分の捕捉に用いる固定点定理

J. S. Milne, *Algebraic Geometry*, version 5.10 (2008), Theorem 10.8, p.154。一次資料 [AG510.pdf](https://www.jmilne.org/math/CourseNotes/AG510.pdf) の定理と仮定を2026-12-06に確認した。連結可解代数群が非空な完備代数多様体に作用すれば固定点を持つというBorel固定点定理を用いる。

本研究ではH=PGL5×Gmの12次元軌道Oと、その点の連結可解安定化群Kを具体的に同定する。各混合成分Dの射影法錐P((C_O D)_q)に定理を適用し、全成分を一点と三つの射影直線のいずれかへ捕捉する（主原稿 `thm:mixed-fixed-direction-exhaustion`）。固定点定理自体は既知であり、本研究の主張はこの法表現と固定方向族の計算、および混合全成分への適用である。

`thm:mixed-actual-fixed-atlas` ではさらに全240変数に非負で作用する四cocharacterを構成し、実際の線形Poisson族への正則縮約を得る。群作用の代表選択により、五A1族と八点で全混合成分を捕捉する。二次元固定族の全G軌道分離には二つの二次形式の行列式比と安定化群から復元する旗を用いる。この具体的な軌道分離、他二族の代表被覆、全Jacobi接空間の層別は本文で証明する。一般比率の14次元飽和閉包を含む成分については、70次元相対法表現の12射影固定点に再びBorel固定点定理を適用する。各代表における全高次局所成分の尽性は残り、これらの還元の新規性の包括的な最終確認も未了である。

## 17. 四つの冪零族とtriangular r行列の既知の枠組み

T. J. Hodges and M. Yakimov, *Triangular Poisson structures on Lie groups and symplectic reduction*, arXiv:math/0412082v1 (2004-12-03)。一次本文 [PDF](https://arxiv.org/pdf/math/0412082) の§2とTheorem 1.1を2026-12-06に確認した。§2はtriangular r行列とquasi-Frobenius Lie代数の関係、Theorem 1.1は指定されたtriangular Poisson Lie群の葉を扱う。Grassmannian上の全Poissonパラメータスキームの既約成分を分類する定理ではない。刊行書誌を未確認のまま補わず、現行BibTeXは確認済みのarXiv版を引用する。

GSSV12のTheorem 1.1（§4のTheorem 4.3）も[一次PDF](https://arxiv.org/pdf/0909.0361)で再確認した。その尽性は固定cluster構造とのcompatible条件を仮定する。triangularな冪零族の飽和や、それを通る全Jacobi変形の尽性を与えるものとはしない。

本稿のA_2,A_3は6次元可換radicalの外積、N_{2,4},N_{1,3}は2次元中心Zを持つ二段冪零radical nに対するZ∧nから作る。これらがCYBEを満たすことは既知のLie代数構成に属し、直接にも[Z,n]=0、[n,n]⊂Z、dim Z=2から従う。本稿の具体的な成果は、各G飽和の次元21・一般Poisson階数・一般軌道次元、安定化Lie代数の交換子からの二つの旗型の区別、そして法錐の固定方向から実際の線形Poisson族への縮約である。四族の存在そのものの新規性は主張せず、これらと同等の具体的な尽性還元の先行性についても最終確認は未了。

## 18. 局所環の可換環論と対数Poisson幾何

### 全局所環・depth・Gorenstein性

F零定数正共鳴の五枝環には、D. A. Buchsbaum and D. Eisenbud, *What Makes a Complex Exact?*, Journal of Algebra **25** (1973), no. 2, 259–268, DOI [10.1016/0021-8693(73)90044-6](https://doi.org/10.1016/0021-8693(73)90044-6) の§1 Theorem・Corollary 1、pp.260–261を用いる。[一次PDF](https://people.math.sc.edu/kustin/teaching/746/Buchsbaum-Eisenbud-What-makes-a-complex-exact.pdf) の定理・仮定を2026-12-08にrootと独立担当が確認した。可換Noether環上の有限自由複体について、隣接微分の階数和と、各最大非零minor idealのgradeが次数以上であることを完全性の判定に使う。本稿では正則局所環C[[a,b,c,d,e]]、高さ3の具体的Jacobi ideal、5×5交代行列と全4次minorを明示する。完全性の一般判定は既知であり、五Poisson枝・全ideal・具体的行列・Gorenstein性への適用が本研究の計算と証明である。

二トーラス型二枝交叉の可換環論では、[Stacks Project, Section 10.72, Tag 00LE](https://stacks.math.columbia.edu/tag/00LE) のLemma 10.72.5（depthとExtの最小次数）・10.72.7（非零因子で割るとdepthが一つ減る）・10.72.9（随伴素の次元によるdepth上界）、[Section 47.21, Tag 0DW6](https://stacks.math.columbia.edu/tag/0DW6) のLemmas 47.21.2・47.21.3・47.21.7（Gorenstein⇒CM、正則局所環はGorenstein、非零因子商のGorenstein性）を用いる。一次本文を2026-12-08に確認した。超曲面型 C[[14,r,y]]/(ry²) のGorenstein性、および埋込型 C[[14,r,y,z]]/(rz,yz,z²,ry²) のdepth14という帰結のための標準的入力である。具体的な全Poisson完成環と準素分解は本稿の全Jacobi消去から証明し、これら一般論だけから導くものではない。元E/F交点では、同じ深さ上界を共通二次元基底に支持される埋込随伴素へ適用し、二つの正則係数パラメータと合わせて全depth14を得る。Hilbert–Samuel重複度には既出のTag 0AZX、Lemma43.15.3を用い、F正零点で一般長1/1/1/1/2から6、元E/F交点で唯一の最高次元正則枝から1を得る。同補題を2026-12-08に再確認した。具体的四交叉および新二局所型の包括的な先行性確認は未了である。

### 対数Poisson体・正規化と特殊枝

K. R. Goodearl and S. Launois, *The Dixmier--Moeglin equivalence and a Gelfand--Kirillov problem for Poisson polynomial algebras*, Bull. Soc. Math. France **139** (2011), no. 1, 1--39。[一次PDF](https://www.numdam.org/item/BSMF_2011__139_1_1_0.pdf)のpp.32--34、Proposition 5.2(a)とCorollary 5.3を2026-12-07に確認した。標数零の対数標準Poisson関数体には、括弧が非零定数となる有理関数対が存在しない。これは既知の入力であり、本稿の新しい一般定理とはしない。

本稿では五様体の二トーラス三成分に稠密な実直線の全t≠0を、明示的な逆変換付きでlog-canonicalな五次元トーラスへ移す。整数核を全tで求め、t∈Qの全中心C(h)・有理葉と、t∉Qの中心C・Zariski稠密葉を区別する。有理中心と葉に関する一般格子補題は本文で自証する。Goodearl--Launoisの結果により、可積分パラメータを含む全t≠0の族が既存rho積型と双有理Poisson非同型になる。三具体族・算術層と同等の結果の包括的先行性確認は未了。

節点成分の正規化の有限性には[Stacks Project, Lemma 33.27.1, Tag 0BXR](https://stacks.math.columbia.edu/tag/0BXR)を使う。同日の一次本文確認を行った。節点の完成環の標準的性質は[Tag 0C46](https://stacks.math.columbia.edu/tag/0C46)でも確認できる。本稿の具体的な結果は、有限安定化群の枝交換から得るH/T²→H/(T²⋊μ2)という連結二重被覆と、軌道に沿う符号同変線束である。未解析境界の正規化・conductor全体を決めたとはしない。

Sp4最大トーラス型の新二成分について、複数の形式枝またはpinch point型の形式枝から非正規性を結論する際には、excellentな正規局所環の完備化が正規であることを使う。[Stacks Project, Lemma 15.53.6, Tag 0C23](https://stacks.math.columbia.edu/tag/0C23)と[Section 15.53, Tag 07QS](https://stacks.math.columbia.edu/tag/07QS)の一次本文を2026-12-07に確認した。有限型複素代数の局所化がexcellentであるという仮定を満たす。新二成分の全Weyl比較、pinch型の正規化とconductorは本稿の明示計算・証明に基づき、同等の具体結果の文献上の新規性は未確認である。
