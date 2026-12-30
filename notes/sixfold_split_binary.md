# 旗多様体上の二元形式の鉛筆と退化因子の行列式表示

2026-12-30 / v0.113

以下の表は二元形式を使う段階の候補を示す。[第一係数五の排除](sixfold_split_dual_exclusion.md) と [四の第六行の排除](sixfold_split_four_exclusion.md) を経ると、二元形式の定理が必要なのは [第一係数三](sixfold_split_twisted_frame.md) である。

対象は [対数的標準な退化因子を持つ未決の有限集合](sixfold_lc_rigidity.md) の元である。$Z$ を四次元特異台、$W$ を一般葉の閉包、類をそれぞれ $(a,b),(a_W,b_W)$ とする。方向空間 $M_p$ は $\mathbb P^4$ の一般点 $p$ を通る直線の空間である。

## 方向曲線から得た基本型

| $a$ | 特異方向 | 一般葉の方向 | 旗での制約 |
|---|---|---|---|
| 3 | ねじれ三次曲線 | ねじれ三次曲線 | 射影先は一般階数四、局所的に直積 |
| 4 | ねじれ三次曲線と割線 | 有理二次・三次 | 二次の場合に二元形式の定理を適用 |
| 5 | 一つの三重点を持つ既約有理曲線 | 種数一の滑らかな五次 | 正規化は次数五 del Pezzo 曲面 |

- [ねじれ三次曲線の証明](../papers/sections/sixfold-split-twisted.tex) では五つの特殊点の交点不等式が全て等号になる。十本の割線を収縮して Hirzebruch 曲面を得る。随伴系から、二つの頂点を指定した二次錐の比が一般葉を区別することが分かる。その比を保つ射影変換は二つだけなので、座標の符号を局所的に選べば [Poisson 持上げ](sixfold_split_flag.md) は直積である。
- [三直線の場合](../papers/sections/sixfold-split-reducible-cubic.tex) は二枝の交点行列と偶奇から一型に限る。主因子の係数の絶対値は順に 1, 2, 0 となる。[二つの臨界値](../papers/sections/sixfold-split-reducible-flag.tex) は独立な有理カシミール関数であり、第二の値は平方である。[有限検査](../scripts/verify_sixfold_split_reducible_cubic.py) は Python 3 で再現できる。さらに [第二の切断でこの型を排除した](sixfold_split_chain.md)。
- [第一係数4と5](sixfold_split_high.md) では、[局所的な非退化条件](sixfold_split_quintic.md) により種数一が残るのは第一係数5だけである。このとき $[W]=[Z]$ であり、対応する二十五次元軌道で全スキームの正則性も従う。

## 方向二次式の大域的制約

[階数二の反射的層の定理](../papers/sections/sixfold-split-binary.tex) は $a=3$ および $a=4,\ a_W=2$ に共通に適用できる。旗の二つの射を $r:I\to X,\ s:I\to\mathbb P^4$ とし、$H,h$ はそれぞれの超平面類とする。方向空間で二次式の比となるカシミール関数を $R=A/B$ として旗上に延長し、共通因子を除く。$A,B$ の次数は $2H+mh$ であり、$r$ のファイバー上の Wronskian は退化因子の方程式 $f$ と底の $2m-2$ 次式 $g$ の積である。

二切断の生成する部分層を飽和し、捩りを外すと

$$
 \mathcal L\subset\operatorname{Sym}^m\mathcal U^\vee,\qquad
 \det\mathcal L=\mathcal O_X(1),\qquad
 c_2(\mathcal L)=e\,\sigma_{11},\qquad 1\le m\le e=b+b_W-6 .
$$

$D$ は $\mathcal L(2)$ の二切断の行列式である。その一般の一次結合の零点は余次元二で被約な $Z\cup W$ となる。評価の基点は余次元二で $(e-m)r^*\sigma_{11}+m(m-1)h^2$ の類を持つ。この項を落として終結式の次数だけから $m=1$ とすることはできない。

ねじれ三次曲線が特異台なら $b=b_W$ であり、$m=1$ では $e=1$ になるので、**$4\le b\le6,\ 2\le m\le 2b-6$**。$m=2$ と $b=4$ は同値で、このとき $g$ は二つの異なる超平面の積である。$m=3$ なら四次式の各直線への制限の二次不変量は Plücker 二次式の平方となる。$g$ を与えると、[Wronski 写像の有限性](literature.md) から $\mathcal L$ の候補はこの範囲で高々42個となる。これは $g$ 自身の候補数や成分数の上界ではない。

さらに [持上げの極](sixfold_split_poles.md) から $m=e$ が従う。特異方向がねじれ三次曲線なら正確に $m=2b-6$ である。表のどの型の存在もまだ主張しない。

## 検算

~~~sh
python3 scripts/verify_sixfold_split_binary.py
python3 scripts/verify_sixfold_split_reducible_cubic.py
python3 scripts/verify_sixfold_split_high.py
~~~

[二元形式の検証器](../scripts/verify_sixfold_split_binary.py) は SymPy により次数1〜6の Wronskian の線形表示、二次の極性、三次の平方の恒等式、Chern 根の式と Catalan 数を検算する。交点理論、飽和、持上げの極の議論は本文の証明による。

## 次数二に固有の追加条件

[二つの超平面内での特性直線の制約](sixfold_split_twisted_two.md) も参照。

$m=2$ で $g=l_1l_2$ と書き、$t=l_1/l_2$ とする。$H_c=(l_1=c l_2)$ と書く。底の射影 Poisson 構造 $\eta$ に対し、一般の $c$ で **$X_t=\eta^\sharp dt$ は $H_c$ 上の正則な射影ベクトル場に延びる**。さらに、一般の旗を $p\in H_c$, $q\in H_{-c}$ の順序付き二点で表すと、$R$ の制限は
$$
                    (X_t|_{H_c},-X_t|_{H_{-c}})
$$
で不変である。

実際、一般の直線 $U$ 上では $t$ が座標であり、二元二次式の極性から $\mathcal L_U$ を張るのは $l_1^2,l_2^2$ の制限である。従って $t\mapsto-t$ は $R$ と $r$ を保つ有理対合である。$R$ が相対座標になる開集合での一意性から、対合は旗の有理 Poisson 構造を保つ。そこで $p$ の代わりに対合後の点 $q$ を取る射影も Poisson 射となる。$p$ を固定すると、$U$ を $q$ に送る操作は方向空間から $H_{-c}$ への射影線形同型である。

旗上で $t(p)=-t(q)$ の Hamilton 場を取る。これは $p$ で $X_t(p)$、$q$ で $-X_t(q)$ に写り、$R$ を消す。一般の $p$ の近傍で方向空間の束を $q\in H_{-t(p)}$ で自明化すると、$t$ を変えないこの場の垂直成分はファイバー全体に正則である。[旗上の持上げ](sixfold_split_flag.md) の正則性による。よって $-X_t|_{H_{-c}}$ は射影空間全体に延び、主張を得る。

従って $T=(l_1=l_2=0)$ は $\eta$ に関して余等方的である。実際、アフィン自明化のもと $T$ に沿う独立な局所座標を $x=l_1,\ y=l_2$ とすれば、$H_c$ 上で $X_t(y)=\{x,y\}/y$ となる。正則性から $\{x,y\}$ は $T$ 上零である。この議論は正則な持上げが得られる開集合と有理対合だけを用い、対合が旗全体で正則であることを仮定しない。
