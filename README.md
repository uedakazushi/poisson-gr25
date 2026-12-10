# poisson-gr25

本リポジトリは大川新之介・植田一石の共同研究プロジェクトです。個々の論文の著者欄は未確定です。

**次数5 del Pezzo 四・五・六様体の正則Poisson構造の分類**

2026-12-10 / v0.54

研究を再開するときは、まず [現行研究方針](00_research_plan.md) と [作業・保存指示](AGENTS.md) を読み、着手する課題だけを下表から開く。
正本はこのリポジトリの **main**。本文と証明を持つ主原稿は [papers/poisson-gr25.tex](papers/poisson-gr25.tex) である。

## 現在の到達点と再開先

| 対象 | 確定している範囲 | 残る核心・課題別の入口 |
| --- | --- | --- |
| 四様体 | 全Poisson空間の**被約成分は正確33個**。一般階数2が4個、階数4が29個 | 全スキームの厚み、交叉、特殊軌道。[四様体](notes/topics/fourfold.md) |
| 五様体 | 少なくとも40全成分（21,17×3,16×7,15×27,14×2）。既知rank4の39成分は全てq*を通る。新17成分と四pencilの全帰属を認証。q*の全33法137式・局所次元17〜24、非空22変数開。rank4の全39成分の定数交叉を決定 | **全33相対模型の準素分解と未知成分の捕捉**。[五様体](notes/topics/fivefold.md)・[q*の全模型](notes/fivefold_qstar_local.md) |
| 六様体 Gr(2,5) | 相異なる全成分を**少なくとも33個**認証。純部分の被約尽性は決定 | 混合全成分の尽性、q30の全局所環、特殊層。[六様体](notes/topics/sixfold.md) |
| 制限・延長 | 全双ベクトルのEuler線形分裂、曲面のPoisson section、V5の全幾何点延長など | 四・五様体の全Poisson延長可能性等。[制限・延長](notes/topics/extensions.md) |

五・六様体の成分数は下界であり、完全分類を主張しない。
E型θ=0では零定数点の全四枝環、非零定数点の全三枝環を決定した。θ=±1ではE/E′の全nodeとE/E′/Vの被約三枝鎖を得る。[非零共鳴](notes/fivefold_e_resonance.md) も参照する。新16二成分の被約構造と定数空間との交叉は、Segre錐×A1のΞ6と二Pfaffian完全交叉Ω8である。q*の全完成環は9平滑因子と全33法変数・137式で表示済みである。全局所環と完成環は非被約・非Cohen–Macaulayで、全局所次元は17〜24。全準素分解と未知成分を含む捕捉は未決である。四つの純2 pencilの全局所環・大域帰属を決定し、第三から新17成分を得た。[E/F/E′の定数交叉](notes/fivefold_ef_constants.md) はW0／十次超曲面／W0で、全W0包含は新14二成分と新Ga成分を含め少なくとも31成分となる。[定数点の捕捉判定](notes/fivefold_constant_boundary.md) は全W0上で必要十分だが、未知成分全体の捕捉は別問題である。Ω8のrank4全軌道とΞ6のrank4四軌道・閉包関係も [分類済み](notes/fivefold_constant_boundary.md) である。
[22変数開の標本](notes/fivefold_qstar_open.md)では全接22・軌道12・全局所次元15と既知Sp1成分への帰属を決定した。五次初期障害と同変曲線の尽性を使う。[新14二成分](notes/fivefold_qstar_open_fourteen.md)は一般全二重環C[[14,z]]/(z²)を持ち、両者を安定化Lie環の階数一方向で分離した。両成分はp_oとq*を通り、p_oも非被約・非CMとなる。全局所枝の尽性・全準素構造は未決。全安定化群、非正規な次数10の葉閉包の正規化・特殊点チャートの導手・非Q-Gorenstein点も決定した。[捕捉閉集合](notes/fivefold_constant_capture_reduction.md)の素ideal・Segre正規化・導手とq*での二つの8次元枝も決定した。[新17表示族](notes/fivefold_qstar_new17.md)では全同型条件・全安定化群・一般G/H商体、有理中心と対数開の葉、スカラーを含めた双有理Poisson分類s′=±s、共通Casimir pencilの射影葉閉包を決定した。全成分下界は40、既知rank4のq*通過認証は39。[新14二成分の通常定数交叉](notes/fivefold_qstar_fourteen_constants.md) はともに全W0である。新Ga・S型を含む全40成分内のQ000通過は正確36、全W0包含は正確31。q*の局所次元17〜24と未知成分捕捉の未解決性は維持する。
定理・個別ノートへの詳しい参照、一般元の幾何、反例と未解決点は課題別ノートを正本とする。
新14二成分の被約交叉は正確13次元で、定数飽和Σ13と非定数境界Γ13の少なくとも二成分を持つ。[Γ13の開軌道での全交叉](notes/fivefold_qstar_open_local_structure.md) は正確C[[13,u]]/(u²)で、横断長さは2。両被約成分はこの軌道上で正則14次元となり、被約和集合の横断環はv(v−u²)=0というA3型である。全正負切片と同変形式枝の尽性により証明し、明示二曲面の交叉だけからは推定しない。Γ13は既知Sp1成分にも含まれ、開軌道の全Poisson局所次元は15・非被約・非CMである。[共通境界の全群と第一Sp成分の局所環](notes/fivefold_qstar_boundary_groups.md) では、H安定化Ga²⋊Gm、G安定化Ga²×μ2と九法表現を決定した。重み4方向の非零点の全環はC[[14,t,a,b]]/(a²,ab,b²,at,bt)で、唯一の被約枝はSp1、平方零nilは14次元軌道上自由階数2となる。正切片の別曲線Qは全正則15次元で、既知トーラス型C^{0,T}_{15,n}へ同定した。従ってb_*とp_oを通る既知成分はSp1・トーラス型・14二成分・新Ga成分の少なくとも五つである。[九法の六次必要ideal](notes/fivefold_qstar_boundary_local.md) は全枝分解の入力であり、全初期idealではない。共通境界全体の交叉の尽性、b_*自体の全Poisson準素構造は未決。[新14稠密軌道の全群とスカラー分類](notes/fivefold_qstar_fourteen_groups.md) も保持する。
各表示族の結果を、その補集合や全スキームへ拡張しない。

[零・非正切片](notes/fivefold_qstar_boundary_zero.md)の全環は、それぞれ C[[g,h]]/(hg³)、C[[g,h,c]]/(cg²,hg³) である。負面から得た [Ga型成分](notes/fivefold_qstar_boundary_negative_geometry.md) は一般G/H軌道14/14、[S=ker(bρ)型成分](notes/fivefold_qstar_boundary_p1.md) は一般G/H軌道13/14を持つ。両者は相異なる真正な15次元全成分で、q*を通る。Ga型は b*・p_a・p_o も含み、通常定数交叉は全W0である。

S型の [通常定数交叉・全正規化・導手](notes/fivefold_brho_constants.md) を決定した。符号付きPfaffianを p0,…,p4 とすると、交叉は整な六次超曲面 Ψ=p0 p4²−p1 p3 p4+p2 p3²=0。特異台は Ω8=(p3,p4)、正規化の導手も (p3,p4) であり、被約大域S成分自体も非正規である。q*での**定数交叉**の完成環は C[[8,u,v]]/(uv)。S型成分はq*で少なくとも二つの15次元形式枝を持ち、全Poisson完成環の被約台の形式枝数は少なくとも40である。次数零正規化の有限双有理延長から導いた下界であり、大域成分数を増やしたものではない。既知40成分の中では、Q000通過が正確36、全W0包含が正確31となる。既知rank4の全39成分の通常定数交叉を決定したが、未知成分の不存在は未証明である。

[Ga型の全一般環](notes/fivefold_qstar_negative_local.md)も決定した。一般全完成環は15変数の正則基底上自由階数10で、全接18、深さ15、CM型3、一般重複度10、冪零根基の四乗が零となる。通常の横断Hilbert関数は(1,3,3,3)。零重みパラメータを保つ全126方向の相対消去と実厚化族から証明し、閉非正切片の二重構造から外挿しない。

[P1の排除結果](notes/fivefold_qstar_p1_local.md) により、正切片の点P1はS型成分に属さない。評価点(0,0,1,0,0)で Ψ=−320 となるためである。従ってS型からP1への接続を課題とせず、P1の実曲線・全局所環・正しい大域帰属を調べる。S型のb*通過は引き続き未決である。

[Sp1・Torusの二実曲面](notes/fivefold_qstar_boundary_groups.md)と負面は、同じ九法slice内の正則二次元形式枝を与える。b*の既知通過大域成分は新負成分を加え少なくとも五つである。八次初期式x0^4 x7 x8³により、[全接錐の必要台](notes/fivefold_qstar_boundary_local.md)は五つの二平面へ絞られた。これは全接錐の根基や全枝数の決定ではない。全九法ideal、残る二平面の実枝、Ga型の特殊層、P1の実曲線・全環・大域帰属が次の核心である。

## 資料の役割

| 資料 | 読む目的 |
| --- | --- |
| [00_research_plan.md](00_research_plan.md) | 目標、優先順位、次の具体的な作業、一般原則・保存許可 |
| [notes/research_notes.md](notes/research_notes.md) | 課題別ノート・文献・共通方法への横断案内 |
| [notes/intrinsic_classification.md](notes/intrinsic_classification.md) | 内在的分類の共通方法と、使ってはいけない推論 |
| [papers/README.md](papers/README.md) | 主原稿の構成と各部の読む順序 |
| [papers/poisson-gr25.tex](papers/poisson-gr25.tex) | 数学的主張と証明の正本 |
| [notes/literature.md](notes/literature.md)・[文献情報](papers/references.bib) | 一次資料、参照箇所、既知結果との比較、未確認点 |
| [REPRODUCIBILITY.md](REPRODUCIBILITY.md) | 必要な環境、検証器の実行方法、実際に確認した範囲 |
| [scripts/](scripts/)・[certificates/](certificates/) | 再生成・照合するコードと必要な計算証明書 |

原稿の全通読や、全検証器の一括実行を再開の前提にしない。
詳しい計算手順は [四様体](docs/reproduction/fourfold.md)、[五様体](docs/reproduction/fivefold.md)、[六様体](docs/reproduction/sixfold.md)、[制限・延長](docs/reproduction/linear-sections.md) に分けている。

## 組版と確認状態

日本語LuaLaTeX原稿を、リポジトリ直下から組版する。

```sh
latexmk
```

出力は `build/poisson-gr25.pdf` と同じ場所のSyncTeX。
必要な環境と並行実行時のキャッシュ分離は [再現手順](REPRODUCIBILITY.md) を参照する。
`.latexmkrc` と `.vscode/` はLaTeX Workshopにも対応する。

現行の中心結果は [q*の全模型・全39成分の共通点](notes/fivefold_qstar_local.md)、[新二成分の定数交叉・軌道](notes/fivefold_e_zero_constants.md)、[E型例外層の全環](notes/fivefold_e_zero_local.md)、[新16二成分とQ000不包含](notes/fivefold_e_zero_components.md)、[E型非零共鳴](notes/fivefold_e_resonance.md) である。[元E/F交点の全環・三枝・埋込構造](notes/fivefold_ef_full_local.md)、[F正零点の全五枝Gorenstein環](notes/fivefold_f_positive_zero.md)、[T*四二枝交点の全環](notes/fivefold_skew_pair_local.md) を参照する。[F負零点](notes/fivefold_f_zero_resonance.md)、[T*の全同型・群・商](notes/fivefold_skew_moduli.md)・[中心と葉](notes/fivefold_skew_geometry.md)・[三重交点](notes/fivefold_skew_triple_local.md)、[F正共鳴u≠0](notes/fivefold_f_positive_resonance.md) と [F+幾何](notes/fivefold_f_plus_geometry.md) も保持する。詳細な範囲・証明・未解決点は各ノートを正本とする。

実際の証明書生成・通常照合、独立点検、組版、保存の確認範囲は [REPRODUCIBILITY.md](REPRODUCIBILITY.md) に記す。全既存証明の一括再監査・形式証明器・包括的な新規性確認・外部査読は完了していない。
