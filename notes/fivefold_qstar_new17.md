# 新十七次元成分の表示族：全群と有理幾何

2026-12-10 / v0.49

方針は [../00_research_plan.md](../00_research_plan.md)、成分構成の入口は [fivefold_qstar_local.md](fivefold_qstar_local.md)。本ノートは `C17^q` の現行二平面に関する結果と残る範囲を置く。証明は [../papers/sections/fivefold-qstar-new17-geometry.tex](../papers/sections/fivefold-qstar-new17-geometry.tex) にあり、全文をここへ複製しない。

## 対象と確実性

Pi(u,v)=p3+u E29+v(8 E15+E88)、全 (u,v)∈C²。p3、Euler基底、G=Aut(Y5) と H=G×Gm の作用は `fivefold-qstar-pencils.tex` を正本とする。H飽和の被約閉包は真正17次元成分であり、通常の定数交叉はOmega8である。

本ノートの全表示パラメータの同型・全群と、有理体・指定開の葉は証明付き。表示族外の全境界軌道、全点のPoisson局所環は未分類。主成分が一般に被約であることと、表示二平面の全点の全スキームが正則であることを区別する。後者は今回証明していない。

## 全パラメータの有理模型

全族で h=(ac−b²−1/8)/b がCasimirである。Y=v−1/b、Z=e/b、D=d−v ae/(bv−1)、W=ZD−2h+u/2、X=a/W とすると、指定開 a b e (bv−1) W≠0 は

A1_h × {(X,Y,Z,W)∈Gm⁴ : Y≠v}

と同型になる。逆は b=1/(v−Y), e=Zb, a=XW, c=(b²+hb+1/8)/(XW), d=(W+2h−u/2)/Z+v XWZ/Y。非零括弧は {X,Y}=8XY、{Z,W}=−4ZW の二つだけである。

全 u,v で有理中心は正確C(h)、この開の葉は連結なhファイバー、有理Darboux対は存在しない。中心や不存在は有限次数の探索からではなく、Hamilton微分とLaurent定数項の証明による。全表示族は同じ双有理Poisson型を持つ。射影境界・Casimir pencilの幾何は別の全大域証明を使う。[全pencilと葉閉包](../papers/sections/fivefold-qstar-new17-pencil.tex)では、整な二次退化因子、全memberの葉閉包、一般memberの小さいcrepant解消と特殊memberの局所環を記す。

## 全G/H同型条件

R=v²+2uv+8、N=(v²+8)u+16v、sigma(u,v)=(−u,−v)、tau(u,v)=(−N/R,v)。tauを群同型に使う条件は **(v²−8)R≠0**。

- G同型は (u',v')=(u,v) またはsigma(u,v)で必要十分。
- H同型はこれにtau(u,v), sigma tau(u,v)を加えたもので必要十分。後二つだけPoisson倍率−1を用いる。
- r=(u+v)/(uv+8) ではtau:r→−r、sigma:(v,r)→(−v,−r)。一般H商体はC(v²,r²)。スカラーsを戻した一般G商体はC(v²,r²,s v/r)。これは一般不変体であり、全パラメータの幾何学的商ではない。
- 非零スカラーs,s'も含めると、s Pi(u,v) と s' Pi(u',v') がC線形双有理Poisson同型となる条件は正確s'=±s。有理関数の定数log括弧 {f,g}/(fg) の全値が4s Zとなることが必要性を与え、Y,Wの同時逆転が反対スカラーの十分性を与える。大域G商3次元のうち双有理型にはスカラーの符号を除いた1次元だけが残る。

必要性は全群normalizerから証明する。全15 Lie方向に全パラメータで定数非零14次minorがあり、G/H安定化単位成分はいずれもT_t=diag(t,t^−1,1,t^−1,t)。同型はTを共役するので、全normalizerの中央化群GL2×Gmと反転cosetだけを、全126 Euler係数で解けばよい。Lie核だけから有限成分を推測していない。

## 全安定化群

G安定化群は原点以外T、原点T×mu2。

| パラメータ | 全H安定化群 |
| --- | --- |
| 原点 | (T⋊mu2)×mu2 |
| v=0,u≠0 | T⋊mu2 |
| u+v=0,v≠0,v²≠8 | T⋊mu2 |
| uv+8=0,v²≠8 | 非分裂normalizer N_SL2(T) |
| その他 | T |

反転cosetの行列J(v,rho)は J²=diag(−1,−1,rho²,−1,−1) を満たす。u=−vではrho²=−1で射影的に平方1、uv=−8ではrho²=1で平方T_−1。後者ではcosetの全元が同じ非自明な平方を持つので拡大が分裂しない。u=−v,v²=8の二点は同型存在条件から除かれ、全群Tのままである。

## 証明・検算・文献

- 主な参照ラベル：`thm:fivefold-new17-rational-model`、`prop:fivefold-new17-full-lie`、`thm:fivefold-new17-all-equivalences`、`thm:fivefold-new17-full-groups`、`cor:fivefold-new17-rational-moduli`、`cor:fivefold-new17-birational-scalars`。
- [../scripts/verify_fivefold_qstar_new17.py](../scripts/verify_fivefold_qstar_new17.py) と [../certificates/fivefold_qstar_new17.json](../certificates/fivefold_qstar_new17.json)。`python scripts/verify_fivefold_qstar_new17.py` が既存証明書と通常照合し、`--write` で再生成する。Python、SymPy、python-flintが必要。
- 全チャート括弧、全パラメータJacobi、両逆変換、全Lie minor、全normalizer係数、有限代表の平方と反転を記号的に確認する。中心と全群の尽性には原稿の証明を用いる。形式証明器の実行ではない。
- 有理Darboux対不存在は既知一般論。Goodearl–Launois, *Bull. Soc. Math. France* 139 (2011), 1–39, Proposition5.2(a),(b)（印刷p32）とCorollary5.3（p34）の[一次PDF](https://www.numdam.org/item/BSMF_2011__139_1_1_0.pdf)を2026-12-10に再確認した。基礎体は標数0でよく、本件のC(h)にも適用できる。具体族の全同型条件と全群・座標変換の包括的先行性確認は未了。

## 残る研究

全成分の境界、表示族外の特殊軌道、局所環と他成分の交叉を調べる。q*の全33相対模型と本表示族の枝を接続し、全成分尽性へ使う。大域H商が二次元である一方、Poisson有理体が一定であるため、双有理型だけによる成分・大域同型の認識には限界がある。
