# 六様体の楕円 M 型を葉の閉包と退化因子で区別する

2026-12-15 / v0.98

[特異集合の類による認識](sixfold_low_recognition.md) は、以下の三族に属するという仮定を外して、四次元特異集合の幾何からこれらの構成を復元する。

滑らかな楕円曲線 $Y$ と $q=1,2,3,4$ から得る構造について、[葉の分類](sixfold_low_leaves.md) の幾何学的帰結をまとめる。$P=\operatorname{Pic}^1 Y$ とする。

## 抽象多様体としての認識

**[認識の系](../papers/sections/sixfold-low-five-pfaffians.tex)** によれば、四族の間で自己同型と非零定数倍を許して同値であるための必要十分条件は、一般階数が等しく、零点の被約台が抽象多様体として同型なことである。一般階数六の三族に限れば、退化因子の正規化の抽象同型だけで同値を判定できる。

実際、下表の正規化から $q$ が分かる。$q=1$ では正規化の Albanese 多様体、$q=3,4$ では Cohen–Macaulay な開部分の特異曲線が楕円曲線を復元する。零点の被約台を使う場合も連結成分の次元と曲線または射影平面束の Albanese 多様体から復元する。最後に [FO 構造の同型判定](../papers/sections/sixfold-heisenberg-orbits.tex) を使う。任意の Poisson 構造について抽象同型から同じ結論が出るとは主張しない。[埋め込まれた退化因子を固定する一意性](sixfold_low_leaves.md) では比較対象を楕円型の外まで許す。

## 葉の閉包に入るための必要十分条件

[閉包順序の定理](../papers/sections/sixfold-low-five-order.tex) では、一般の $\operatorname{Gr}(k,N)$ の楕円 M 型でも、葉の特殊化は基本変換後の束の特殊化と同値になる。逆向きは、特殊点を与える逆基本変換を族に延ばし、変換結果の安定性と行列式による一意性を使う。

六様体ではさらに、出発点の束 $F$ に現れる各安定因子 $A$ に対して、$A$ の長さ $j$ の非分解逐次拡大 $A_j$ を取る。行先の束を $F'$ とする。葉の次元が真に下がるとき、全ての $A$ と $1\le j\le5$ について

$$
\dim\operatorname{Hom}(A_j,F)\le\dim\operatorname{Hom}(A_j,F'),\qquad
\dim\operatorname{Hom}(F,A_j)\le\dim\operatorname{Hom}(F',A_j)
$$

となることが必要十分である。この十分性には六様体の十四の数値型を使う。

## 葉の閉包と正規化

$q=2$ では [中心の全閉ファイバー](linear_sections.md) が次数五の正規 del Pezzo 曲面である。残る三族には稠密な六次元の葉がある。その補集合を $D$ とする。

| $q$ | [四次元の葉の閉包](../papers/sections/sixfold-low-five-closures.tex) | 次数 | [退化因子 $D$ の正規化](../papers/sections/sixfold-low-five-normal.tex) |
|---|---|---:|---|
| 1 | $\operatorname{Gr}(2,4)$ | 2 | 滑らかな $\operatorname{Gr}(2,4)$ 束 |
| 3 | 二平面に交わる Schubert 多様体 | 3 | 特異な Cohen–Macaulay 多様体 |
| 4 | 束への三つの射の評価による退化軌跡 | 9 | 曲面の上で Cohen–Macaulay 性が破れる |

特に正規化の滑らかさと深さで三族を区別できる。正規化の構成には、四次元の葉の閉包をパラメータ $p\in P$ と一緒に記録する。$q=4$ では閉包の全てに同時に入る零点曲面があり、各点の上で $P$ が一点に縮約される。種数一による一次コホモロジーの非消滅が深さの低下を強制する。

二次元の葉の閉包は、$q=1$ では平面、$q=3,4$ では指定した二因子が相異なると滑らかな二次曲面、一致すると二次錐である。各曲面の滑らかな部分から $Y$ と同型の反標準曲線を除いたものが一つの葉となる。

## 退化スキーム

[解析的局所方程式](../papers/sections/sixfold-low-five-germs.tex) は、各固有値で行ベクトル $v$ に行列 $B$ の冪を順に掛けて並べた正方行列の行列式を取り、それらを掛けることで得る。例外は $q=4$ の上記の曲面で、そこでは楕円線織四次曲面の錐の族となる。

[零点スキームと Pfaffian](../papers/sections/sixfold-low-five-pfaffians.tex) について、零点スキームは順に $\operatorname{Sym}^3 P$、$\operatorname{Sym}^3 P\amalg P$、$\operatorname{Sym}^2 P\amalg P$ で滑らかである。階数二以下を定める $\pi\wedge\pi$ の零スキームは $q=1$ で被約、$q=3,4$ では分裂型の曲線 $C=P$ に沿って埋め込まれた成分がある。そのイデアル層は被約台のイデアル層と $\mathcal I_C$ の積である。三族とも被約台の正規化は滑らかで、導手上の写像は対称積の一点を標識する写像になる。
