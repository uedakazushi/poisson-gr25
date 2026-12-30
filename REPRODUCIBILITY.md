# 再現手順と検証範囲

2026-12-30 / v0.114

## 一般点での評価と境界による尽性判定

リポジトリ直下で次を実行する。初めの三つは Python 標準ライブラリ、末尾二つには SymPy 1.14.0 を使用した。

```sh
python3 scripts/verify_mixed_fixed_directions.py
python3 scripts/verify_mixed_fixed_atlas.py
python3 scripts/verify_mixed_avoidance.py
python3 scripts/verify_sixfold_rank_jets.py
python3 scripts/verify_fivefold_rank_jets.py
```

五つを実行して照合した。三番目は既存の法表現の証明書から、二開部分を避ける条件による上界24、27、両方で5と残る指標を検算する。末尾二つは全大域切断の斉次部分と線形条件、二次場による像の包含と階数を有理数上で検算する。非線形残余や未知成分の存否は判定しない。新二節の論証を点検し、主原稿のプリアンブルで二節をまとめて LuaLaTeX で組版、外部参照先のラベルはソースと照合した。主原稿の全体再組版、既存全証明の監査、形式証明、新規性の確認は行っていない。

## その他の検算と再現手順

[六様体の第六行の具体式と非閉軌道](docs/reproduction/sixfold.md)、[五様体の底の外の特異切断](docs/reproduction/fivefold.md) の二検算器を実行した。[安定性と固定点](notes/sixfold_split_four_exclusion.md)、[三重点と焦点曲面](notes/sixfold_split_twisted_frame.md)、[奇数冪の平方による二次中心の持上げ](notes/rank_four_quadratic_lift.md) は主原稿の理論証明である。[焦点曲面の排除案](notes/sixfold_split_twisted_focus.md) と [二超平面の特性直線](notes/sixfold_split_twisted_two.md) は未統合である。LuaLaTeX 全1931頁、16–17、1440–1451、1763–1771頁の表示、参照と文献、SyncTeX、成分集計を確認した。既存の全検算器の再実行、形式証明、外部査読は含まない。

v0.112 では [方向空間での延長と線形作用](notes/rank_four_directions.md)、[商曲面のコンパクト化](notes/rank_four_affine.md) は主原稿で、[二次中心の持上げ](notes/rank_four_quadratic_lift.md) は研究ノートで証明した。[五様体の特異切断](docs/reproduction/fivefold.md) と [六様体の第六行](docs/reproduction/sixfold.md) の検算器二本に加え、第六行の標準形の候補について恒等式を検算した。[標準形の証明案](notes/sixfold_split_four_normal.tex) は別途五頁に組版した。[切断の対数 Hamilton 場](notes/fivefold_rank_four_restricted_center.md) とともに主原稿に未統合である。主原稿は LuaLaTeX で全1917頁を組版、16–17、1430–1446、1751–1756頁の表示、参照、文献、SyncTeX と成分集計を確認した。形式証明、外部査読、既存の全検算器の再実行は含まない。

v0.111 では [六様体](docs/reproduction/sixfold.md) の階数四の平面商の数値条件、三つの一次中心、滑らかな鉛筆、最大階数の第一係数五の排除と、[五様体](docs/reproduction/fivefold.md) の階数四の鉛筆と滑らかな切断を六本の検算器で確認した。[葉層のスキーム](notes/rank_four_minimal.md) と [商からの中心環の復元](notes/rank_four_quotient.md) は理論証明である。主原稿は LuaLaTeX で全1896頁を組版し、追加箇所と概要のページ、参照、文献、SyncTeX を確認した。[方向空間での支配性](notes/rank_four_directions.md) と商曲面の格子による Chow 次数は研究ノートに証明を置いた。これらについての独立査読、形式証明、全既存検算器の再実行は含まない。

v0.110 では [六様体](docs/reproduction/sixfold.md) の滑らかな鉛筆、三つの一次中心、余次元二の最小捩り、第一係数五の収縮先と、[五様体](docs/reproduction/fivefold.md) の二つの一次中心について、五本の検算器を実行した。最小捩りでは整数行列の素数1009での階数2485から標数零の下界を得た。線形射影への帰着と任意次元への延長は [別ノート](notes/rank_four_minimal.md) に証明案を置く。[階数四の葉の代数性](notes/rank_four_algebraic.md) と [中心の生成](notes/rank_four_center.md) は理論証明である。主原稿は LuaLaTeX で1876頁に組版し、追加箇所のページと相互参照、文献、SyncTeX を確認した。既存の全検算器の再実行、形式証明、外部査読は行っていない。

[第三 Chern 指標と水平例外曲線](docs/reproduction/sixfold.md)、[割線型の全126方向](docs/reproduction/fivefold.md)、[六様体への全延長の方程式](docs/reproduction/sixfold.md)、[支持六次元の帰属](docs/reproduction/fourfold.md) の検証器を実行した。有限計算と原稿の幾何学的証明を区別する。形式証明、全検証器の再実行、第三者による確認は含まない。

[四様体の支持六次元](docs/reproduction/fourfold.md)、[五様体のスピノル束と有限射](docs/reproduction/fivefold.md)、[混合項の延長](docs/reproduction/sixfold.md) の計四検証器を実行した。[六様体の退化因子の有限性](notes/sixfold_lc_rigidity.md) は原稿による証明であり、未決の有限集合の列挙は行っていない。

[第20固定平面からの延長](docs/reproduction/sixfold.md) の証明書を再生成・照合し、[四様体の Euler 支持](docs/reproduction/fourfold.md) の検証器を実行した。六様体の [四曲線の分類](notes/sixfold_normal_bring.md) と五様体の [水平射影の次元評価](docs/reproduction/fivefold.md) は原稿で証明した。

[九軌道からの延長](docs/reproduction/sixfold.md) の証明書を再生成・照合し、[四次切片](docs/reproduction/fourfold.md) の検証器を実行した。[六様体の分類定理](notes/sixfold_linear_leaves.md) と [五様体の射影](notes/fivefold_fixed_001.md) は本文の証明による。

[八開軌道からの延長](docs/reproduction/sixfold.md)、[第19固定平面の非正の層](docs/reproduction/fivefold.md)、[四様体の三次補正](docs/reproduction/fourfold.md) の四証明書を再生成・照合した。[正規化と安定軌道の定理](notes/sixfold_normal_torus.md) は本文の幾何学的論証を用いる。

[六様体の三検証器](docs/reproduction/sixfold.md)、[五様体の第18・19固定平面](docs/reproduction/fivefold.md)、[四様体の二次と三次](docs/reproduction/fourfold.md) を実行した。四件の証明書を再生成して通常照合し、残る三件は既存表の再集計と多項式・小行列の直接計算である。[狭義半安定点の構造定理](notes/sixfold_strict_semistable.md) に使う第一軸の排除は本文で証明する。

[第1軸の共鳴と二つの節点型](docs/reproduction/sixfold.md)、[第16・18固定平面](docs/reproduction/fivefold.md)、[四様体の十八の曲線](docs/reproduction/fourfold.md) の五検証器を実行した。四件は証明書の再生成と照合、一件は二つの多項式恒等式の直接検査である。[二列の偶奇と階数の排除](notes/sixfold_full_symmetry.md) は原稿で証明する。

[第1軸の正則半単純な場合](docs/reproduction/sixfold.md)、[第15・17固定平面](docs/reproduction/fivefold.md)、[四様体の Gaussian 最高項](docs/reproduction/fourfold.md) で計四件の証明書を再生成し、通常照合した。[第1軸の四次式の排除](notes/sixfold_axis_frame.md) と [楕円型の全葉の閉包](notes/sixfold_low_closures.md) には本文の証明を用いる。

[四様体の33成分](docs/reproduction/fourfold.md)、[五様体の二種類の平面](docs/reproduction/fivefold.md)、[六様体の第1軸](docs/reproduction/sixfold.md) の計四件を再生成・照合した。[楕円型の葉と復元](notes/sixfold_low_leaves.md) の結論は本文の証明による。別に [六様体の数値型](scripts/verify_sixfold_elliptic_leaves.py) を階数五の整数分割と傾きの不等式で検算し、計五件の証明書を再生成・照合した。

[第2軸と零錐の六件](docs/reproduction/sixfold.md)、[第89平面の三件](docs/reproduction/fivefold.md) を再生成し通常照合した。[標準極限での局所環と階数](notes/sixfold_low_complete.md) は既存の同時積分定理を使う。[楕円型の葉と中心](notes/sixfold_low_hecke.md) および行列式の被約性は本文で証明する。

[六様体の六件](docs/reproduction/sixfold.md)、[五様体の第89平面の二件](docs/reproduction/fivefold.md)、[線形切断に由来する二件](docs/reproduction/linear-sections.md) の検証器を追加した。巡回極限での全次数の結論は有限検査と行の制限・復元を合わせて導く。正則な射影トーラスの六十八組は、六十七組の標準基底計算と一組の明示構成による。

[冪単固定点・四軸・円周区間](docs/reproduction/sixfold.md) の四件、[第90平面](docs/reproduction/fivefold.md) の二件、[延長と全接空間](docs/reproduction/linear-sections.md) の二件について、証明書を再生成して通常実行で照合した。三つ組への移行、閉軌道の判定と数え上げ、商の正規化、全ての N への帰着、成分の極大性と相異性には [主原稿の論証](papers/README.md) を併用する。

[六様体の三つの固定部分](docs/reproduction/sixfold.md)、[五様体の二つの尽性検査](docs/reproduction/fivefold.md)、[固定延長](docs/reproduction/linear-sections.md) で計六件の証明書を再生成・照合した。軌道閉包と大域成分の比較は [本文](papers/sections/sixfold-regular-axes.tex) による。[任意 N の楕円関数と低階数](notes/sixfold_cyclic_two.md) は数学的証明による。有限例の数値検算はその証明とは区別する。

[六様体の一組の根と三重ブロック](docs/reproduction/sixfold.md)、[五様体の七成分と Lie 代数による絞り込み](docs/reproduction/fivefold.md)、[七つの開軌道からの全延長](docs/reproduction/linear-sections.md) の計五件の証明書を再生成し、通常実行でも照合した。巡回境界での森は 5≦N≦8 で既存の証明書と比較し、閉路は 5≦N≦10 で独立に列挙した。任意の N≧5 での最大階数の積分と周期の議論は [本文](papers/sections/sixfold-cyclic-integration.tex) による。

[六様体の根の合流、二重・三重ブロックと一般の二平面](docs/reproduction/sixfold.md) の四証明書と [五様体の第85–87・89・90平面](docs/reproduction/fivefold.md) の二証明書を再生成し、通常実行でも照合した。三重ブロックの四族について標準型への包含も別に検算した。商ファイバーのスキーム構造、固定部分からの移行、旗の極限、同型と極大性は [本文の証明](papers/README.md) による。

[六様体の全共鳴・外冪・Heisenberg 成分](docs/reproduction/sixfold.md) の四証明書と [五様体の第81・84・88平面](docs/reproduction/fivefold.md) の二証明書を再生成して通常実行で照合した。別に六様体の既出構成との比較を実行した。全解の尽性、局所環、一般 Grassmannian での分類、正規化の留数と特異台には [原稿の論証](papers/README.md) を併用する。

[六様体の森の全解と Heisenberg 固定点](docs/reproduction/sixfold.md) と [五様体のせん断型の照合](docs/reproduction/fivefold.md) で合計四件を生成し、通常実行で照合した。六様体の共鳴表の入力も再計算して比較した。一般次元の有限射、全解の網羅性と同型、閉路の積分と全完成環の証明は [原稿](papers/README.md) による。

[六様体の二次因子の除外、非閉軌道、持上げとグラフ](docs/reproduction/sixfold.md) の四件、[滑らかな超平面への制限](docs/reproduction/linear-sections.md) の一件、[五様体の八平面](docs/reproduction/fivefold.md) の二件を生成・照合した。

[六様体の二成分の退化因子](docs/reproduction/sixfold.md) の五件と、外積の順序を訂正した二次元トーラスの一件を生成・照合した。

[二成分の退化因子](notes/sixfold_divisor_two.md)、[根を含む二次元トーラス](docs/reproduction/sixfold.md)、[第53平面](docs/reproduction/fivefold.md)、[四様体からの延長](docs/reproduction/linear-sections.md) の証明書を生成・照合した。第14行の全パラメータでの正則性も独立な行列の階数計算で再確認した。

[二次元トーラスの三件](docs/reproduction/sixfold.md) は生成と再計算による照合を実施した。一般 Grassmannian で固定部分の成分から全成分を得るための証明は [主原稿](papers/sections/sixfold-torus-transfer.tex) にある。

[三次元トーラスの三件](docs/reproduction/sixfold.md) は生成と通常照合を実施した。根の核による固定スキーム、根以外の二種類の指標の全解と全接次元、三角型の全空間での二次障害を扱う。成分としての尽性・修正係数非零の全同型・退化因子の七軌道は [主原稿](papers/README.md) の論証を併用する。

[六様体の四件](docs/reproduction/sixfold.md) は証明書の生成と通常照合を実行した。巡回因子への全252方向の接性、持上げ上界の有限線形計算、混合括弧の単射性と固定ファイバー、五様体の延長障害を含む。一般 Grassmannian の構造定理と全解の復元は [原稿の証明](papers/sections/sixfold-divisor-recovery.tex) による。旧検証器全件の再実行や形式証明を意味しない。

[ウェイト平面と四次式の特殊値](docs/reproduction/fivefold.md) の七件は証明書生成と通常照合を行った。全体の集計は [五様体の表](notes/topics/fivefold.md) と主原稿の系 cor:fivefold-onehundredsixtynine-components を照合する。

[二元形式と正則平面、混合曲線と B 曲線](docs/reproduction/fivefold.md) では12件を生成して通常照合した。飽和閉包の比較、全形式枝の判定、既知成分との照合の根拠は [主原稿](papers/README.md) にある。計算による一般長の上界と、一般長を確定したものを区別する。

[五様体の九件](docs/reproduction/fivefold.md) で証明書を生成し通常照合した。局所環の復元、飽和閉包の極大性、一般評価と定数点の枝の対応、既知成分との比較には [主原稿](papers/README.md) を併用する。二元形式型と平面の [除外証明書](notes/fivefold_projective_planes.md) には未決の枝も収めた。

[五様体の混合ウェイトと B 曲線上の三点](docs/reproduction/fivefold.md) で八件を生成し、通常実行で再計算して照合した。[130閉包のうち119個の除外](notes/fivefold_mixed_exclusions.md) には一般係数上の多項式変形と階数を使う。残る11個の極大性、既知成分との照合、評価ファイバーの幾何と全形式枝の議論には [主原稿](papers/README.md) を併用する。

[五様体の B 曲線・全ウェイト直線と第一の五次族](docs/reproduction/fivefold.md) の九件を生成し、全件の通常実行で再計算して照合した。Jacobi イデアルの制限と全126方向での微分を区別して検査した。群による重複判定、一般評価ファイバーの幾何整性、全体の成分性と形式枝数については [本文の証明](papers/README.md) を併用する。

[五様体の六切片の帰属と一般階数二の成分](docs/reproduction/fivefold.md) について七件の証明書を生成し、通常実行で再計算して照合した。多項式族の全 Jacobi 恒等式、微分と障害、一般評価に必要な変換式、軌道の移送と安定化群の計算を扱う。[成分の極大性と相異性](notes/fivefold_nonvertical.md)、形式枝数、表示族の同型判定は各証明と併用する。形式証明器による検証は行っていない。

[Ω₈ の十四次元以下の判定](docs/reproduction/fivefold.md) に対応する七件の証明書を生成し、各検証器の通常実行で再計算して照合した。十六曲面の被覆、鏡像、全 Jacobi 微分、二次障害、横断族と既知のトーラス固定点への移送を調べた。[降下](papers/sections/fivefold-omega8-descent.tex)、[六成分の有理性と垂直条件下の尽性](papers/sections/fivefold-omega8-vertical.tex) は原稿の証明による。形式証明器による確認は行っていない。

[Ω₈ の十五次元以上の分類](docs/reproduction/fivefold.md) に対応する七件の証明書を生成し、通常実行で再計算して照合した。一般係数の復元、三部分の被覆、全内在的 Jacobi、二つの開軌道の全接階数、共通因子と既知の二成分の帰属を検査した。五成分の尽性と有理性、完成における枝数は [原稿](papers/sections/fivefold-omega8-exhaustion.tex) の証明による。

[評価像 Ω₇ の場合](docs/reproduction/fivefold.md) の三件の証明書を生成し、通常実行で再計算して照合した。七候補による被覆、三族の多項式恒等式、鏡像との九組の交叉を検査した。[完成環と非平坦性](papers/sections/fivefold-omega7-gluing.tex) は原稿の証明による。

[五様体の垂直条件と Ξ₆](docs/reproduction/fivefold.md) に対応する五件の証明書を生成し、各検証器の通常実行で再計算して一致を確認した。三切片の候補外の次元上界は順に3、3、4である。特殊評価ファイバーが八次元以上の七成分と十形式枝の尽性は [本文の証明](papers/sections/fivefold-qstar-pf-exhaustion.tex) による。

[五様体の大きな評価ファイバーと第二 E 型の分類](docs/reproduction/fivefold.md) について九件の証明書を生成し、通常実行で再計算して照合した。[七個ずつの候補による切片の被覆](notes/fivefold_qstar_e2_bound.md) は Singular で有理数上の両包含を検査した。[形式枝の個数](papers/sections/fivefold-qstar-large-branches.tex) は原稿の証明による。

## その他の主要な検査

[四様体の交叉](docs/reproduction/fourfold.md) 1件、[五様体の特殊評価と新四成分](docs/reproduction/fivefold.md) 5件、[六様体の捩れ](docs/reproduction/sixfold.md) 2件について証明書を生成し、各々を通常実行で再計算して一致を確認した。既存の五様体の五切断と最大ファイバー、六様体の三切断の八次計算も再照合した。形式枝の比較と尽性は原稿の証明による。

六様体の [第四成分の横断環と三切断](docs/reproduction/sixfold.md) の証明書2件を生成・再計算し照合した。[四成分の被約和](notes/sixfold_q30_four_lines.md) では法線の既存計算に二次のずれを加え、完成環から導手と接錐を求めた。重複度8と26次元成分の尽性は [結合公式による証明](papers/sections/sixfold_q30_multiplicity.tex) を用いる。

v0.68 では [四様体の完成環](docs/reproduction/fourfold.md) 1件、[五様体の評価](docs/reproduction/fivefold.md) 3件、[六様体の q30 通過成分](docs/reproduction/sixfold.md) 2件の証明書を新たに生成し、全6件を通常実行で再計算して照合した。五様体の一般三切断から得る残余長の判定は [本文の証明](papers/sections/fivefold-general-three-section.tex) による。残余全長が16かどうかは未検証である。

[五様体のトーラス固定三族](docs/reproduction/fivefold.md) は証明書の生成と再照合を実行した。[四様体の三次九次元成分の軌道閉包](papers/sections/fourfold_cubic_nine_boundary_orbits.tex) は既存の残余作用から証明した。残余作用の係数恒等式と稠密開の検証器 `verify_fourfold_cubic_nine_orbits.py` も再実行した。[一般定数ファイバー](notes/fivefold_z_general_fiber.md) は全一次係数の表示と次数を記号計算で検証した。

研究の再開は [研究方針](00_research_plan.md) → [課題別ノート](notes/research_notes.md) → 必要な計算の順に進む。本書は環境と実行規則の入口であり、全検証器の一括再実行を再開条件にしない。

[四様体の三重根二軌道](docs/reproduction/fourfold.md)、[五様体の二次元トーラス固定部・判別式・指標二直線・零pencil成分の評価](docs/reproduction/fivefold.md)、[六様体の三点型二成分](docs/reproduction/sixfold.md) の八つの証明書は生成と再計算を行った。所属・尽性の議論は原稿と合わせて確認する。形式証明器による検証、外部査読、包括的な新規性の確認は行っていない。

[q* の十八次元成分の尽性](notes/fivefold_qstar_top_exhaustion.md) では [専用検証器](scripts/verify_fivefold_qstar_top_exhaustion.py) を用いて証明書を生成し、再計算と照合を行った。有理数上で両射影の根基と116切片の次元、法31で三点の十七切断を検証した。最高次元形式枝、重複度下界34、一般四切断の33単純点は [原稿の証明](papers/sections/fivefold-qstar-top-branches.tex) による。

[六次定数交叉の十五次元成分](papers/sections/fivefold-brho-two-branches.tex) の [逆表示と七切断](scripts/verify_fivefold_brho_two_branches.py) の証明書も生成・再計算し、有理数上の恒等式と法101の行列式を照合した。

## 課題から選ぶ

| 対象 | 手順と検証範囲 | 計算の入口 |
| --- | --- | --- |
| 全点の同型判定 | [intrinsic-orbits.md](docs/reproduction/intrinsic-orbits.md) | G/H 同型、軌道閉包、全非零ウェイト、入力の書式 |
| **五様体：優先課題** | [fivefold.md](docs/reproduction/fivefold.md) | q*の全18次元成分と最高次元形式枝、p_aの七枝、負軸の準素分解、十八次元族の全同型と葉 |
| 四様体 | [fourfold.md](docs/reproduction/fourfold.md) | 全被約33成分の次数別被覆、一般局所環、交叉と埋込部分 |
| 六様体 | [sixfold.md](docs/reproduction/sixfold.md) | 混合成分の捕捉、P_J中央、q30 の既知成分判定 |
| 線形切断・延長 | [linear-sections.md](docs/reproduction/linear-sections.md) | 全制限核、延長fiber、V5の非被約性・同変障害 |

各手順には通常照合のコマンド、検証器の正確な範囲、証明と計算の依存、未実行部分を置く。計算コードは [scripts](scripts/README.md)、必要な入力・証明書は `certificates/` にある。過去の会話やscratchの探索キャッシュを再現の前提にしない。

## 今回の追加確認

2026-12-12 に次の証明書を再生成し、既定の比較モードでも再計算した。個別のコマンドは上表の各手順に記す。

- 全次元共通の `verify_intrinsic_weight_ranks.py` と四様体の `verify_fourfold_closed_torsion.py`。全非零ウェイトの分解と四様体の閉点捩れの計算は独立である。
- 五様体の `verify_fivefold_ab_component.py`、`verify_fivefold_qstar_omega18.py`、`verify_fivefold_qstar_dim18_fiber.py`、`verify_fivefold_qstar_cut.py` の両点、`verify_fivefold_qstar_degenerations.py`、`verify_fivefold_qstar_113_tangent.py`、`verify_fivefold_qstar_z_chart.py`、`verify_fivefold_qstar_extremes.py`、`verify_fivefold_qstar_five_section.py`、`verify_fivefold_bstar_cone.py`。補助計算 `verify_fivefold_bstar_socle.py` も実行した。復元の整数和を有限体への還元前に浮動小数点に変換しないように変更し、六切断の `verify_fivefold_qstar_six_rays.py` で従来の証明書を照合した。
- 六様体の `verify_sixfold_q30_new_component.py` は全 Jacobi 式と微分の検査に加え、固定部分の局所計算を含む。全環の準素分解は含まない。

## 同型判定と関連する切断の確認

三次元共通の `verify_intrinsic_orbit_action.py`、`verify_intrinsic_orbit_test.py`、`verify_intrinsic_weight_lines.py` で `--write` による証明書再生成と通常照合を実行した。極大トーラスの全188非零ウェイトを29代表に分け、Jacobiイデアルと候補素イデアルの交わりの根基の一致を検査した。係数列を与えるコマンドも同型・非同型・Jacobi違反を含む八例で確認した。全次元での行列式1の方程式への代入と、六様体での零点を用いた小さい Gröbner 基底の試験に限る。一般の係数での大規模消去や理論上界までの行列生成は行っていない。

2026-12-12 に次の六つの証明書も再生成し、通常モードで各 JSON と照合した。六様体は `--write-certificate`、他は `--write` を用いる。

- `verify_fourfold_ten_boundary.py` は四次十次元成分の低次境界で有理関数体と法101の消去を行う。埋込部分の長さ32は境界の一般点での結論である。
- `verify_fivefold_qstar_six_section.py` は正模型の全137式に六つの一次式を課し、法31の射影切断の台が曲線一本と八孤立点であることを検査する。
- `verify_fivefold_qstar_six_rays.py` は全126方向で曲線上の単元消去と残る点の接次元・切断長を検査する。標数零での局所次元上界19には原稿の長さ条件と固有性も使う。
- `verify_fivefold_negative_primary.py` は負斜線と負軸の切片、準素成分の係数行列とその特殊化を検査する。
- `verify_fivefold_s_zero_full.py` は一般階数2を含む表示族とアフィン閉包における同型と安定化群の計算を検査する。
- `verify_sixfold_q30_candidates.py` は外積平方の閉条件、交換子と長さ13の切断、既知26次元成分の正則性に必要な計算を検査する。

七切断の検証器 `verify_fivefold_qstar_section.py` に消去行を選択する任意引数を加え、従来の既定動作も再照合した。有限体の台や計算の各行から標数零の結論を導くための幾何学・可換環論の議論は各節の証明に記した。

## 実行環境

すべてリポジトリ直下から実行する。今回の確認環境は **Python 3.12.14、SymPy 1.14.0、python-flint 0.9.0、NumPy 2.3.5**。Singularを使う保持資産は以前にSingular 4.4.1で確認したが、今回追加した検証器はSingularを使わない。Python依存は [requirements.txt](requirements.txt) に固定している。

```sh
python3 -m pip install -r requirements.txt
```

Singularを使う検証器では、標準配布の `primdec.lib`・`elim.lib` なども必要である。PATH上の `Singular` を使うか、対応する検証器に `--singular /path/to/Singular` を指定する。Singularを必要としない検証器へこの引数を付けない。各ファイルのCLIは `--help` で確認できる。

整数・有理数・有理関数体上の計算が基本である。非零の有限体小行列式を標数零の階数**下界**へ使う場合は、分母の可逆性とQ上の別の上界を確認する。有限体での消失だけからQ上の階数上界や次元一致を結論しない。SingularはERROR後も終了コード0を返すことがあるため、終了コードに加えて成功標識とエラー行の不在を確認する。

## 通常照合と再生成

通常照合は入力から式と恒等式を再計算し、保存証明書と比較する。結論のJSONを読むだけの確認とは区別する。多くの検証器は引数なしが通常照合、`--write` または `--write-certificate` が証明書再生成である。**`verify_fivefold_one_moduli.py` は例外で、通常照合は `--check`、無指定は再生成**となる。証明書を比較用に保持する作業では通常照合を選ぶ。

```sh
python3 scripts/verify_fivefold_one_moduli.py --check
python3 scripts/verify_fivefold_positive_model.py
```

新しい証明書を生成する際は各CLIに従い、生成後に通常照合も行う。Q000正fiberの再生成なら次の二段階である。

```sh
python3 scripts/verify_fivefold_positive_model.py --write
python3 scripts/verify_fivefold_positive_model.py
```

大きい展開ideal・Gröbner基底・ログは、各手順のexportで `build/` 等へ再生成し、Gitでは追跡しない。証明を支える非再取得入力、選択小行列の添字、必要な係数・所属証明書は保持する。JSONの行列添字は原則0始まり、論文中は1始まりである。

## LuaLaTeXでの組版

LuaLaTeX・latexmk・BibTeX・日本語フォントを含むTeX Live / MacTeXを用意し、次を実行する。

```sh
latexmk
```

主原稿は `papers/poisson-gr25.tex`、PDFとSyncTeXは `build/` へ出力する。[.latexmkrc](.latexmkrc) は主原稿のディレクトリを基準にinput・文献を解決し、[VS Code設定](.vscode/settings.json) はLaTeX Workshopを使う。program magic commentでレシピを迂回しない。

共有環境で他のTeX処理が動く場合は、LuaTeX-ja共有フォントキャッシュの更新による再実行を避けるため、作業別のキャッシュを指定する。

```sh
mkdir -p build/texmf-var build/tex-cache
TEXMFVAR="$PWD/build/texmf-var" TEXMFCACHE="$PWD/build/tex-cache" latexmk
```

## 確認状態

現行の主要な検証器と本文の確認状態を示す。正確な境界交叉では、rootと別担当が全正切片・負切片・六代表の階数を独立に再計算し、全正負切片による形式枝の尽性、各完備成分の単枝性、二素idealの和・交叉、導手の証明を読解した。全境界群・Sp1特殊軌道の全環とトーラス型への接続では、極大トーラスから全中心化群への還元、実曲線から全idealへのNakayamaの適用、全Euler共役による大域帰属を独立点検した。六次必要idealについては、全jet idealを有限商環で閉じる計算と必要初期idealの区別を明示する。各検証器の実行範囲は下表に記す。保持する入力の全定数交叉・稠密全群・全二重環・開標本・葉閉包等も、それぞれの証明書と既存の点検記録を維持する。全既存検証器の一括再実行や全既存証明の再監査を今回行ったものではない。生成、再計算、独立な証明点検、形式証明器による認証を区別する。

| 検証器 | 生成・照合と確認内容 |
| --- | --- |
| [新18成分と零pencilの全次元](scripts/verify_fivefold_s_zero_component.py) | 証明書生成・担当とrootの通常照合PASS。全六パラメータJacobi・T/G/H18/14/15・族を加えたrank18・定数評価rank10、零pencilの全三次jet閉包を再計算。rootは別の密な行列実装でも全126階数と族恒等式を確認。別担当は有理関数体上のJ3の局所化GBを独立計算し、全次元18・重複度1・C18完成全体の正則性をrootと共に点検 |
| [第三の正則14成分と十実曲線](scripts/verify_fivefold_qstar_open_rays.py) | 証明書生成・担当の通常照合PASS。全曲線恒等式、T/G/H14/14/14、全G/H群、W0評価rank10、六重み半直線の全閉切片と十曲線を再計算。rootは全126階数・実曲線Jacobi・定数評価を別実装で確認し、全群・トーラス不変曲線への還元を独立点検。p_aの全枝の尽性は主張しない |
| [q*の十三変数線形切断](scripts/verify_fivefold_qstar_bound.py) | 証明書生成・通常完全比較PASS。法32003で3185次・4186次の非零minor24586・20974を再計算。次数6の13559個の三角pivotと10000×5005圧縮行列の階数5005から全18564単項式の生成を確認。1160箇所の整数積和をPython整数でも照合。rootと別担当が二段階の有理持上げ・上界22・binary64整数積和の誤差不存在を点検。int64別経路の全再実行は未実施 |
| [18成分の有理Poisson幾何](scripts/verify_fivefold_s_zero_geometry.py) | 生成・担当とrootの通常照合PASS。全六パラメータで十括弧、双方向座標変換、二Darboux対、Hamiltonian補正、中心、二次pencilを確認。明示開の非空・連結fiber、全有理中心、葉閉包の論証を独立点検 |
| [Ga Artinパラメータ復元](scripts/verify_fivefold_ga_artin_parameter.py) | 生成・rootと別担当の通常照合PASS。Q(a)上の既約分子分母の次数132/199、標本一致、a=2での法1009終結式777を確認。体次数と単射開の証明を独立点検 |
| [p_a側対角P1の全環](scripts/verify_fivefold_pa_p1_local.py) | 生成・担当の通常照合PASS。全126方向、三次必要初期式、実正負軸と負軸の有限停止、全Euler共役、準素分解を再計算。別担当が共役・単項式環を独立再計算し、rootと共に重複度1・同変座標・正軸接次元・Nakayamaによる全ideal一致と全二成分尽性を読解点検 |
| [Ga Artin代数の完全不変量](scripts/verify_fivefold_ga_artin_invariants.py) | 証明書生成・rootの通常照合PASS。二次積の内在的根基線、六次元から三次元への商写像と核、HessianとGL2の共変性、二つのtrace不変量、a=2,3の相違をQ上で再計算。別担当が非斉次同型から重み付き同型への還元と指定開での完全性を独立点検。全Poisson環の抽象分類とは区別する |
| [b*の正則枝と軸一意性](scripts/verify_fivefold_bstar_branches.py) | 証明書生成・担当の通常完全比較・root通常比較PASS。正五軸・全126階数・重みと四つのGa交叉idealを再生成。本文のexcellent軸一意性・同変グラフ・14枝の全排除をrootと別担当が独立点検 |
| [負軸全接錐とb*六枝尽性](scripts/verify_fivefold_s45_boundary.py) | 証明書生成・担当の通常完全比較・root通常比較PASS。全五次理想閉包・七生成GB・自由階数11・実枝微分を再計算。重複度上下界一致、有限長核の消滅、符号付き曲線、全六枝と四平面支持をrootと二担当が独立点検 |
| [Ga型のArtin変形](scripts/verify_fivefold_ga_artin_variation.py) | 生成・通常完全比較・root通常比較PASS。Q上rank7/8と非零minor、全30非斉次変換のrank12/13を確認。独立なSymPy微分実装と全関係監査もPASS。重み射影・係数環直線化による抽象積の不存在を別担当とrootが点検 |
| [零pencilの全群と共鳴](scripts/verify_fivefold_s_zero_boundary.py) | 生成・通常完全比較・root通常比較PASS。全Q[t]行加群・単元Smith・12共鳴点・無限遠、全群生成元とEuler恒等式を確認。極大トーラスと全normalizerからの全同型・群尽性をrootが独立点検 |
| [S型の二つの全node](scripts/verify_fivefold_s_pair_local.py) | 生成・通常完全比較・root通常比較PASS。全39式の二つの単元pivot chart、全11+16+99、全非零層のH共役、二枝の帰属、正規化と導手、全G/H群と旧型有限元の法作用を確認。rootと別担当が全ideal復元・完成全体の単枝性・群の尽性を独立点検 |
| [S3/S4・S4/S5とS4特別値](scripts/verify_fivefold_s_intersections.py) | 生成・通常完全比較・root通常比較PASS。二つの拡大固定chartの全飽和両包含、全39残差、全126分解、全非零層の(rz²)、t=1の全二重環、t=0/−1/2の全Euler共役、primary・nil・二種類の交叉を確認。独立読解で指定開と零境界を区別 |
| [S2/S4の全非Gorenstein環](scripts/verify_fivefold_s24_local.py) | 生成・通常完全比較・root通常比較PASS。全固定39式の可逆pivot、(jr,jz,z²)の両包含と単元係数、全T/G/H17/13/14、全直和minor−17280、P12/P15帰属、primary・Hilbert–Burch・長さ3/socle2を確認。t=±1の全有限群をQ(i)上で再計算。rootと別担当が本文・全代数を独立点検 |
| [b*残る平面の正則枝排除](scripts/verify_fivefold_bstar_residual_branch.py) | 生成・通常完全比較・root通常比較PASS。全零族と104像frame、Q(a)上の全重み1〜5消去、二つの二次式・Sylvester終結式を確認。rootはF(0,q),G(0,q)と終結式40/9を別計算。二担当がR同変グラフ、x8=g=0、相対局所化零による矛盾を独立点検。この検証器単独では全枝を尽くさない。全六枝・四平面支持は上記の新二検証器と本文で確定 |
| [全S固定分解とS4/S5](scripts/verify_fivefold_s_fixed_decomposition.py) | 証明書生成・通常照合・root通常照合PASS。全39二次式、17幾何学的素ideal、86交叉生成元の平方所属、全固定開idealの両包含、S4の11+16+99分解と一般全二重環、S5の正則性、両族H+family15・定数評価rank10、八5次元成分のT3帰属と全接16を再計算。rootは定数評価と八族帰属を別実装でも確認。固定部と全空間の区別、飽和8成分の尽性、一般二重環の論証を独立読解 |
| [六S型の一般同型・全群・商](scripts/verify_fivefold_s_torus_moduli.py) | 証明書生成・通常照合・root通常照合PASS。全normalizerの126-Euler作用、標準化、六残余作用、六標本の全Lie核、旧型の有限元を確認。rootと別担当がtransporter還元・全同型・六商体・全安定化群を独立点検。全Lie核が正確Sとなる非空開と追加非消失条件に限定 |
| [S3の第四境界枝と交叉](scripts/verify_fivefold_s3_boundary.py) | 証明書生成・通常照合・root通常照合PASS。既存の全有理曲線の極消滅、二軸全式・群補正、法微分rank2、H込みrank15、同変形式チャート、軸交叉を再計算。rootが実曲面からの全形式逆・最小素性・五つの交叉idealを読解。全S3完成の単枝性は上記の全六枝尽性で確定。全b*非被約準素構造は未決 |
| [P1の全成分排除](scripts/verify_fivefold_p1_component_exclusions.py) | 証明書生成・通常照合・root通常照合PASS。根基shear四方向のrank4 minor、E/F/E′/F+全表示族の固定恒等式、Ξ8評価行列・四三次minor・F十次式を確認。全成分への閉条件の適用と一般被約性の議論は本文を独立点検 |
| [二つのS型全15成分](scripts/verify_fivefold_s_torus_components.py) | 証明書生成・通常照合・root通常照合PASS。五変数全Jacobiの正確な因子分解、全126接・軌道・族rank、全normalizerとr²不変、二つの定数評価rank10 minorを再計算。根基文字を保つ全normalizerの尽性・全成分分離は二担当で独立読解。rootも評価微分を別実装で確認 |
| [実有理退化・P1全環・S3](scripts/verify_fivefold_p1_complete_local.py) | 証明書生成・通常照合・root通常照合と別担当の独立通常照合PASS。Poisson直線、全接15/G13/H14と族rank15、x75の全normalizer半不変、Cayley行列・全126重み・極消滅・P1極限・法微分(1,−3/7)、全W0評価とb*/p_a/p_o接続を再計算。独立なチャートLie微分と重み変換でも一致。全環認識・唯一成分・準素分解・nil・Fitting・43成分の計数を独立点検。有限jetの安定性による存在推定を用いない |
| [Ga型の全一般環](scripts/verify_fivefold_qstar_negative_local.py) | 最終証明書の生成・通常照合・root通常照合PASS。Q(a)上の全108像、14軌道と実a方向・三正法の直和、a=2で固定した108行frame、全射影の正則な特殊化一致、重み2/3障害、全重み4単項式の9次minor、有限Euler厚化族、長さ10・socle3を確認。別担当とrootが同変IFT・全相対idealの両包含・CM型3を読解。相対係数を固定Artin環へ置き換えない |
| [S型の六次交叉・正規化・形式枝](scripts/verify_fivefold_brho_constants.py) | 最終証明書の生成・通常照合・root通常照合PASS。全8変数Pfaffian恒等式、全L生成部分群の共変性、rank9 minor、普遍正規化関係・導手商・Hilbert級数・q*の二点を再計算。rootが高さ2・CM・R1/S2・導手最小性と次数零正規化の有限双有理延長を独立点検。成分自体の形式枝≥2・全Poisson形式枝≥40はexcellent性と本文の証明を併用 |
| [P1の成分排除・非直線性](scripts/verify_fivefold_qstar_p1_local.py) | 証明書生成・通常照合・root通常照合PASS。全接16・H14、評価Ψ=−320、全14軌道方向を許した直線Jacobi係数の33項線形結合=1、Ga²固定27空間の接核7・法像0を確認。C15_brho、Ga型・既知14型の排除と14≤局所次元≤15は本文を併用。次元15なら全環(uv,v²)と認識する補題を与え、上のp1_complete_localでその次元仮定を証明 |
| [零固定・非正切片の全環](scripts/verify_fivefold_qstar_boundary_zero.py) | 全再帰と四実族/ribbonの全Jacobi・像所属・原点単元・準素交叉を検算。`--write`・通常照合・root通常照合PASS。全idealの両包含・単元・Nakayama、埋込素とdepthの証明を別担当が独立読解。閉切片の厚みを全Poissonへ外挿しない |
| [Sp1/Torus二実曲面](scripts/verify_fivefold_qstar_boundary_surfaces.py) | `--write`・通常照合PASS。全Jacobiと同じ九法sliceへの全グラフ座標、五組の素ideal和を厳密計算。別担当が最小素・指定枝交叉の証明を独立点検。各大域成分の他の形式枝を排除していない |
| [負面の新Ga成分](scripts/verify_fivefold_qstar_boundary_negative_geometry.py) | `--write`・通常照合・root通常照合PASS。全一般Lie核、全Jacobi、軌道＋族rank15・minor−6912、全Euler退化、定数評価rank10・minor757256192/22143375を照合。全成分性・旧38型との分離・通常交叉W0の論証を別担当が独立点検 |
| [新S=ker(bρ)成分](scripts/verify_fivefold_qstar_boundary_p1.py) | `--write`・通常照合・root通常照合PASS。全三族・全S作用・正則標本・全Euler定数収縮・捕捉条件・定数交叉次元下界9を照合。rootの別実装でも全JacobiとT/G/H15/13/14・捕捉条件が一致。成分性・Hom固定次元による分離・q*包含を別担当が独立読解。この入力にbrho_constantsの全評価恒等式を加えて通常交叉を決定し、qstar_p1_localでP1を排除する |
| [八次必要初期式](scripts/verify_fivefold_qstar_boundary_octics.py) | `--write` PASS。全8jetと13524×720のMacaulay重み1ブロック、rank656・追加単項式、K6との根基五平面を認証。別のMacaulay構成でも当該単項式を再取得。通常照合の追加再実行はしていない。全8次初期ideal・全接錐・全局所環とは区別する |
| [新14二成分の全定数交叉](scripts/verify_fivefold_qstar_fourteen_constants.py) | 全Euler代表・全Jacobi、線形L作用7方向＋評価5方向の10行12列行列、非零minor120・986175/512を独立SymPyでも照合。全W0包含・通常交叉・共通境界は本文の全評価退化と次元論を併用 |
| [新14二成分の全群](scripts/verify_fivefold_qstar_fourteen_groups.py) | `--write`・通常照合PASS。全normalizer、二固有線保存／交換、全剪断付き三乗根枝、有限元の全126係数・位数2・共役作用・法接作用を検証。別compound determinant実装でも有限元と排除係数が一致。全被覆とスカラー分類を独立読解 |
| [二重局所環と共通交叉](scripts/verify_fivefold_qstar_open_local_structure.py) | `--write`・通常照合PASS。全u≠0の一定Jacobi階数、全126方向の直和と一法二次式、全グラフ差ideal(u²)、共通境界のH13→H+M14、九法全二次15式・grevlex33式、既知Sp1から共通軸への全二変数Euler退化を確認。別Flint実装でも非軌道接方向・Sp1退化と全Jacobiを照合。全二重環は本文の全ideal・一定階数の議論を併用。全成分交叉の正確な長さ2には下記の全正負切片・形式枝尽性を用いる |
| [全成分交叉・単枝性・A3型和集合](scripts/verify_fivefold_qstar_boundary_intersection.py) | 全126重みと直和、全正像消去・全Jacobi再代入、15原始式・weighted GB24、被約5曲線、負曲線、六代表の接/G/H・全Lie核共同像、二グラフの全Euler同一性、二素idealの和・交叉を再計算。`--write`・通常照合・root通常照合PASS。本文の同変形式枝尽性・excellenceと併用し、全被約成分の単枝正則性を証明 |
| [共通境界の全群・Sp1の埋込二方向](scripts/verify_fivefold_qstar_boundary_groups.py) | `--write`・通常照合・root通常照合PASS。全群の必要Euler残差・有限九法作用、全126直和、接17/G13/H14、三法二次5式、実曲線の全Jacobi、次数8曲線と正則標本、全Euler共役を照合。正切片Qの全正則15・実有理曲線とトーラス型帰属も検証し、別担当が直接微分による横断15次minor−62914560と全Jacobiを独立再計算。全環は実曲線とNakayama、全群は極大トーラス・中心化群還元を併用 |
| [九法の六次必要ideal](scripts/verify_fivefold_qstar_boundary_local.py) | 全6jet、有限商環内の残余ideal、37最小初期生成元・grevlex基底・Hilbert級数、A3と二A2の根基交叉・べき乗所属を計算。`--write`・通常照合PASS。K6は必要idealであり、全局所環・全初期idealと同定しない |
| [五次初期障害と上界15](scripts/verify_fivefold_qstar_open_local.py) | `--write`・通常照合PASS。全104像を五次まで消去、全jet idealの積閉包、40初期生成元、唯一の四次元支持の一般長さ1、同変曲線三本と全接を確認。本文の上界15証明を二担当で点検。有限jetから全環を推定しない |
| [Sp1帰属と下界15](scripts/verify_fivefold_qstar_open_components.py) | `--write`・通常照合PASS。実二族全Jacobi、全接・G/H・族階数、全126 Euler共役でSp1表示族へ同定。軌道閉包と収縮からp_o帰属を証明し、全局所次元15を得る |
| [新14二成分](scripts/verify_fivefold_qstar_open_fourteen.py) | `--write`・通常照合・別担当通常照合PASS。全126接15/G13/H14・一法二次障害・全Lie核と二次minor・一般rank4・p_o/q*収縮。別Flint dense行列実装でも独立一致。全環C[[14,z]]/(z²)、成分性・相互分離・非CM帰結を独立読解 |
| [開標本の全群](scripts/verify_fivefold_qstar_open_groups.py) | `--write`・通常照合PASS。全126作用、全中心化群係数、法重みと冪単作用、Casimir基底の全アフィン作用を確認。極大トーラス共役による全成分の尽性を本文で証明 |
| [非正規葉閉包の正規化](scripts/verify_fivefold_qstar_open_pencil.py) | `--write`・通常照合PASS。全Euler Casimir・五Pfaffian・無限遠二葉、Grチャート式、有限正規化の消去と行列式ideal、特異台、導手恒等式を確認。独立SymPyで特異台根基も照合。Stein分解・局所導手逆包含・CM型2・K_Z.C=1と非Q-Gorenstein性を独立読解 |
| [22変数開の標本](scripts/verify_fivefold_qstar_open.py) | `--write`・通常照合PASS。全137式で基点を確認し、全126接22・G/H軌道12、全10法・104像、全55括弧から14二次障害を再生成。別Flint実装でも全505標的から104像・14二次障害が一致。七A4の全場合分けと初期ideal包含で全局所上界16。共役アフィン開の多項式分裂・中心・全葉も確認。七平面を全高次枝と認証していない |
| [新17表示族の全幾何](scripts/verify_fivefold_qstar_new17.py) | `--write`・通常照合PASS。全パラメータJacobi、全チャート括弧・対数変換・逆写像、定数14次minor−655360と法方向minor81920、全normalizer係数、有限代表の平方・反転、反対スカラー同型を確認。別compound determinant実装でも全126作用を照合。全同型・群・商体・双有理スカラー分類を独立読解 |
| [新17の大域Casimir pencil](scripts/verify_fivefold_qstar_new17_pencil.py) | `--write`・通常照合・別担当の通常照合PASS。全EulerからCasimir・全五Pfaffian・二次退化式を再計算し、pencil判別式・自己共役作用素・一般/特殊葉閉包の全Grチャートを確認。全パラメータの因子整性、葉の閉包、normal性と小さいcrepant解消は二担当の独立幾何点検済み |
| [捕捉閉集合の正規化](scripts/verify_fivefold_constant_capture_reduction.py) | `--write`・通常照合PASS。lex35項の消去と七生成idealの両包含、grevlex8項、Hilbert級数、6積・27導手恒等式、二平面idealを標数0で確認。独立Singular実装で消去・次元・次数・半単純切片が一致。正規性・導手の逆包含・étale完成環とdepth7を独立読解 |
| [四pencilと新17成分](scripts/verify_fivefold_qstar_pencils.py) | `--write`・通常照合PASS。全126接・全G/H・実法平面の微分階数16/16/17/15、全パラメータJacobi、三全Euler共役、垂直二Pfaffian、評価minor−12914786304を確認。新17標本を別のflint有理行列実装でも独立検算。成分性・分離・通常交叉Ω8を独立読解 |
| [三次適合と上界24](scripts/verify_fivefold_qstar_compatibility.py) | `--write`・通常照合・別担当の独立通常照合PASS。全137式、非空22変数開の全7変数消去、全Jacobiを満たす基点、11変数線形切断、2002次/3003次minor=25400/18187 mod 32003。有理syzygyの先行定義・p整性・全I8の初期ideal包含・零重み復元を独立読解 |
| [全定数点のq*捕捉](scripts/verify_fivefold_qstar_capture.py) | `--write`・通常照合PASS。全L共変式、Δ・K、共通根条件、両片側平面の退化、各条件のrank4反例を再計算。全G閉包評価等式・étale正規化・付値による必要性・軌道の尽性を独立読解 |
| [E/F/E′定数交叉・F横断正規化](scripts/verify_fivefold_ef_constants.py) | `--write`・通常照合・別担当の独立通常照合PASS。二元形式から十次Φを再生成、全七Lie共変式、全F族評価恒等式、三評価minor、全正規形係数、scroll六minorとGröbner基底・導手六積。Φ既約性・全群上界・通常scheme等式・導手逆包含・被約Fの非正規性を独立読解 |
| [q*の全33相対模型](scripts/verify_fivefold_qstar_full.py) | `--write` と通常照合PASS。全126=9+33+84直和、4零変数依存の全像行列・原点単元、零重みを含む全Euler対の標的と次微分、366残余・137保持係数を再計算。相対再帰の有理標本でも全像射影消滅を確認。全生成性・軌道平滑因子は本文の形式逆写像・固定残余部分空間でのBianchi帰納をrootと別担当が独立点検 |
| [q*の全29正模型](scripts/verify_fivefold_qstar_positive.py) | `--write`・通常照合・root独立通常照合PASS。全137式を再構成し、7二次CI、全通常二次80式、純2閉cutのideal等式・全準素分解、四実pencilの全Jacobi・全接/G/H、任意126方向での三次非延長を再計算。通常二次錐のdim15から全局所上界28を証明。rootは閉cut・CI・三次障害・上界の論理を独立読解。有限jetから全idealを同定しない |
| [q*の成分所属と定数接層](scripts/verify_fivefold_qstar_geometry.py) | `--write`・通常照合・root独立通常照合PASS。全定数接層38/39/40/42を多項式単元消去・境界全minor ideal・Smith形で確認。L′の全評価恒等式・優越族・明示定数退化、E/F評価を再計算。全34既知rank4成分通過とL/V/L′の通常scheme交叉Ξ8は既存の全群評価・閉性・非負grading証明も併用し、rootで独立読解 |
| [Ω8のrank4全軌道とΞ6境界](scripts/verify_fivefold_e_zero_boundary.py) | `--write`・通常照合・rootと別担当の独立通常照合PASS。全残余作用、rank除外条件、全15 Lie軌道rank、冪零行列の共通核、Ξ6四軌道・四退化曲線を再計算。全G/H→L還元とU=Ga5の内部的一意性をroot・別担当が独立読解。この検算器は水平零rank2全分類と未知成分捕捉を扱わない |
| [新二成分の正確な定数交叉と軌道](scripts/verify_fivefold_e_zero_constants.py) | `--write`・通常照合・rootの独立通常照合PASS。全三族の九小行列式、全L共変式、q*への全Euler収縮・軌道minor−20、第二の全四族・全126共役・正則標本・全Pfaffian・評価minor−32、κ族のminor−60、全κのG軌道minor−120と四特殊軌道を再計算。q*の全接42・G/H軌道9・次数別接核と全群生成元のEuler固定も確認。整なscheme交叉は非負grading、全上界は点安定化群の一次jet・閉性、全群と軌道の尽性は本文の群論を併用する。これらの本文証明、Ω8の素性・正規性、半単純層の全群還元はrootと別担当が独立読解点検した。独立実装で第一の上界・収縮、第二の元の全二平面のPfaffian、q*全接を照合した |
| [E型θ=0の全完成環](scripts/verify_fivefold_e_zero_local.py) | `--write`・通常照合・別担当の独立通常照合PASS。全126方向、四実族/三実族の全Jacobi、原点単元分母、正確法座標、108像への全補正所属と次数、初期式・最小素交叉・正則列のcolonを検証。rootと別二担当が全初期ideal両包含、gradingによる正確交叉、bc/a補正の同時平坦化、全環とdepthを独立読解。全idealは有限jet外挿によらない |
| [新16二成分とQ000不包含](scripts/verify_fivefold_e_zero_components.py) | `--write`・通常照合・別担当の独立通常照合PASS。実二族・全正則標本・全パラメータLie核・flattening全4核とrank32・旧M/K/Z標本・Sp2への全Euler共役を検証。別実装でも全Jacobi・群階数・flattening核・比較標本を照合。全正三族の垂直二Pfaffian恒等零とQ000の両−1を再計算し、G同変根基射影による全H不変閉条件・全成分性・分離・非包含を独立読解点検 |
| [E型θ=±1の全環と帰属](scripts/verify_fivefold_e_resonance.py) | `--write`・通常照合・rootの独立通常照合PASS。Q(√3)上の全126 Jacobi・軌道・法・二次余核、全実曲線と三曲面、共有軸、正則標本、E′への一般パラメータ全Euler共役と次数保持を検証。rootの別実装でも全一般共役を確認し、全ideal認識・V帰属・三大域成分尽性を独立読解点検。有限jet推定と安定化Lie型だけによる帰属を用いない |
| [元E/F交点の全環と全準素分解](scripts/verify_fivefold_ef_full_local.py) | `--write`・通常照合・独立通常照合PASS。全証明の独立読解と本文P2/P4全係数の証明書との別途突合もPASS。37/28/9像の全消去、重み二272行・重み四142行・重み六17行と重み八恒等零、第二重みからの非負指数復元、原点単元のみのpivot、全10生成idealを検証。wの平滑化・全準素交叉・nilの自由基底とannihilatorを再計算。depth・三枝尽性・各成分の単枝性と正則性は本文を併用 |
| [F正零点の全五枝Gorenstein環](scripts/verify_fivefold_f_positive_zero.py) | `--write`・通常照合・独立通常照合PASS。全126方向の13+5+108直和、五実曲面と全ribbon、原点単元の軌道補正、全法座標、二次余核、L′/Lへの全Euler共役を検証。primary交叉・nil・全25小行列式・Pfaffian・Artin商を再計算。全ideal認識の両包含/Nakayama、五大域成分尽性、Gorenstein解像・全交叉を独立読解点検 |
| [T*型四二枝交点](scripts/verify_fivefold_skew_pair_local.py) | `--write`・通常照合PASS。独立担当の通常照合と本文点検もPASS。四点の全126方向・12+11+103直和、固定全21式の全有理消去、四単項式idealへの全両包含、準素交叉・nilのannihilator・同座標枝帰属と共通開H正規化を検証。二つの超曲面型と二つの埋込型を区別し、uw=0を除外 |
| [T*型全表示族の同型・群・商](scripts/verify_fivefold_skew_moduli.py) | `--write`・通常照合・rootによる独立通常照合PASS。最大開の全重みブロック、純χ全Lie核と指数群、零χ全56Weyl比較と有限持上げ、全族間交叉を確認。極大トーラスによる全transporter還元と商体の証明をroot・別担当で独立点検 |
| [T*型の有理幾何](scripts/verify_fivefold_skew_geometry.py) | `--write`・通常照合・root独立通常照合PASS。七log開・第1混合型・第6・7全パラメータの双方向逆写像、全十括弧、核・階数・Casimir・Darboux対、第6/7共通境界の全126係数恒等式を検証。中心・葉・不存在と第7への移送の証明をrootで独立点検 |
| [F零定数共鳴](scripts/verify_fivefold_f_zero_resonance.py) | `--write`・通常照合PASS。負側は全126方向と三実曲面・共有軸・二次障害を再構成し、全三枝環は本文の同時平坦化とNakayamaを併用する。Vへの全Euler共役を追加し、正側は四次までの真の初期障害と既知F枝から全局所次元15を確定。別担当による三曲面認識・全環・大域帰属・次元上下限の点検PASS。V共役と正側ideal比較も別担当が独立再計算PASS |
| [E/F交点の低次元二枝](scripts/verify_fivefold_ef_lower_branches.py) | `--write`・通常照合・root独立通常照合PASS。二実三族・全Jacobi・正則標本・E/Fへの全Euler共役、三形式素の共通交叉、閉制限の全有理消去・primary分解を検証。形式素の最小性、全基底との区別、準素分解とnil支持を別担当も独立点検・通常照合PASS |
| [T*型第1/6/7三重交点](scripts/verify_fivefold_skew_triple_local.py) | `--write`・通常照合・root独立通常照合PASS。全126方向の12+11+103直和、固定全21式、新pivot64の全消去、primary交叉・nilのannihilator、三実枝帰属、共通平面uw≠0のH正規化を検証。同変陰関数・全次数認識・大域尽性を別担当が独立読解し通常照合PASS |
| [T*型8成分](scripts/verify_fivefold_skew_torus.py) | `--write`・通常照合・独立通常照合PASS。全126重み、固定11方向・21二次式、16線形primeの交叉と37根基生成元の二乗所属、7全正則標本、第一成分の固定全消去と12+11+103直和、全8の評価rank10。全normalizerと大域分離・全一般G/H群S・同変全消去を独立点検 |
| [F正共鳴の全三枝環](scripts/verify_fivefold_f_positive_resonance.py) | `--write`・通常照合・独立通常照合PASS。次数4・79係数の第三実曲線、全Jacobiと法射影(1,−2,3)、実ribbonとN(0)=N0/6+N2、二次余核、全方向消去を確認。三曲線・ribbon認識と全primary分解を独立点検。全u≠0へ適用し、第三枝はT*型第6に含める |
| [F+のアフィン幾何](scripts/verify_fivefold_f_plus_geometry.py) | `--write`・通常照合・独立通常照合PASS。全パラメータEuler Jacobi、全十括弧、線形・Darboux座標と両逆、Pfaffian・退化ideal、全第一積分・scalar正規化。全中心・葉・稠密性・一般H商次元の証明を独立点検 |
| [E/F交点のZ1帰属](scripts/verify_fivefold_ef_component.py) | `--write`・通常照合・独立通常照合PASS。全四族Jacobi、正則標本、明示gと逆元の全126Euler作用、Cartan外積・L1完全一致。正則点の成分唯一性、excellentな局所整域の被約等次元完備化によるZ1の正則性を点検 |
| [F+の一般全環・新成分](scripts/verify_fivefold_f_plus_local.py) | `--write` と通常照合PASS、別担当の独立通常照合・本文監査PASS。全パラメータJacobiと追加核N(t)、一様全接16、全二次余核(y²)、実族と整除性による全環、一般厚み2による既知成分分離、評価優越minor20825/2と全A10包含。正共鳴t=0の全環は上記専用検証器・三曲線ribbonの証明を併用 |
| [L′の全群・商](scripts/verify_fivefold_lprime_stabilizers.py) | `--write` と通常照合PASS。全Euler復元・全接15/G14/H15、12項標準形、全normalizer二成分、射影符号商・反転群。全G/H群Gm/Gm⋊μ2とスカラー商λ²を証明。安定化Lie固有値によるL/Vとの独立な分離も確認 |
| [L′の中心と葉](scripts/verify_fivefold_lprime_leaves.py) | `--write` と通常照合PASS、別担当の独立通常照合・本文監査PASS。全十括弧と両逆写像、全Casimir、log行列を検証。純超越体の中心尽性・連結Gm4葉・Laurent定数項によるDarboux対不存在を読解点検。任意scalar倍ではlog係数も変わると明記 |
| [E/F完全同型・全群](scripts/verify_fivefold_ef_moduli.py) | `--write` と通常照合PASS。全normalizer切片の126 Euler作用、四自由度の強制消去、全transporterの十分性、有限元の射影位数とGa²中心化、トーラスの有効重み。別担当が全normalizerの尽性・gauge・商体の次数論を読み、通常照合PASS |
| [F型Jordan・負共鳴の全局所環](scripts/verify_fivefold_f_jordan_local.py) | `--write` と通常照合PASS。u=0/1の全126 Jacobi・軌道・全法補空間、全二次余核と行結合証明書、実二平面・拡大作用・primary分解。負共鳴曲線の全Euler分解と残余座標軸から全nodeを認証。正共鳴u≠0の局所次元15も再構成。別担当が通常照合と全idealの証明を独立点検PASS |
| [新E′成分](scripts/verify_fivefold_f_minus_component.py) | `--write` と通常照合PASS。曲線の全Jacobi、正則標本・G/H・族rank、Ga²、完全なE normalizer両成分の非共役障害、Q000退化の全126係数。別担当が全成分性・一般族の分離を監査し、独立通常照合PASS |
| [L/Vのh=0全環と新L′](scripts/verify_fivefold_lv_jump_local.py) | `--write` と通常照合PASS、Singular一様階数exportも成功。全127式・19像消去・二次余核・真正三次式・実三枝・一様二次階数・primary分解、第三枝の全接15/G14/H15。別担当が通常照合と全ideal認識を独立点検。L′標本の全接15/G14/H15・Phi(0)=Q000も独立再計算PASS。新大域成分性と分離は既知軌道次元・稠密軌道の評価fiber唯一性を併用し、別担当が最終定理を監査PASS |
| [元E/F交点の全有限模型と四法積分](scripts/verify_fivefold_ef_intersection_local.py) | `--write` と通常照合PASS、別担当の独立通常照合・本文監査PASS。全81変数303式、二次・真正三次初期式、四パラメータ有理族の全Jacobi恒等式・原点の法接rank4・軌道込みrank16、正則標本とtoral安定化を検証。独立な別実装も全恒等式・階数を確認。全局所次元16、唯一の正則最高次元枝、HS重複度1の証明を点検し、全低次元枝・primary構造と区別する |

Jordan直線の全idealは二次式だけから推定せず、実二平面への消滅、直線上の接次元16の恒等式、étaleな全方向消去、Nakayamaを併用して証明した。E/Fの同型条件は二平面の全点を扱うが、表示族外の全特殊軌道を尽くすものではない。 L/Vの全P+環も有限jetの安定性からは結論せず、実三枝への包含、一様な二次階数、三次の最小生成元、Nakayamaを併用した。全成分下界53には判別式が消える14次元成分、五S型、短根の成分、定数交叉 Ω8 の十八次元成分を含む。rank4のq*通過は51。認証53成分の通常定数交叉を決定し、Q000包含47・全W0包含42はこの集合内で正確である。六S型のうちC15_brhoの交叉だけが整な六次超曲面で、新五S型の交叉は全W0となる。新16二成分のQ000/全A10非包含と定数交叉の全上界は全H飽和上の恒等式によるもので、評価微分の有限標本だけからの推論ではない。

以下は保持する既存資産の確認状態であり、この回での一括再実行を意味しない。

| 検証器 | 生成・照合と確認内容 |
| --- | --- |
| [E/F全族一次化](scripts/verify_fivefold_ef_linear_family.py) | `--write` と通常照合PASS。全Euler復元・全Jacobi、有理な群元と逆元の全作用、分裂Lie表示・重み・F Jordan層・全Ga²作用。同一Lie–Poisson開を持つが大域非同型となる二点の全接19/15・G/H軌道を比較。別担当も通常照合と反例の独立再計算PASS |
| [E/F大域成分](scripts/verify_fivefold_ef_global.py) | `--write` と通常照合PASS。二平面の全偏極Jacobi、全126接・G/H軌道・族のrank、Ga²全作用、内在的等方不変量、全正fiberの出発点との対応。別担当も本文・コードを監査して通常照合PASS |
| [E/F中心・葉](scripts/verify_fivefold_ef_leaves.py) | `--write` と通常照合PASS。全二平面の座標変換と逆写像、全十括弧、重み核、Pfaffian、Darboux対、Jordan層、dilation。別担当も本文を監査し通常照合PASS |
| [L/V全接層別](scripts/verify_fivefold_lv_strata.py) | `--write` と通常照合PASS。全127式・全25方向、定数minorを持つ核、全行加群、余核のannihilatorと根基、全Smith、二チャートの混合Hessian。別担当も通常照合PASS |
| [E/F全接層別](scripts/verify_fivefold_ef_strata.py) | 全二平面をu=0/1へ還元し、全Jacobi・G/H・族の一変数Smith形で全複素特殊化を扱う。`--write` と通常照合PASS。別担当が次数ブロックの行支持・特殊化・軌道rankの論理を独立点検 |

E/F二成分の全成分性と分離には、全正則点・実際の族・一般Ga²安定化の内在的等方性を併用する。閉正fiberの枝数を大域成分数へそのまま加えていない。L/Vの正確node開では、余核の支持と混合Hessianに加えて、既知の閉nodeと全ideal認証補題を用いる。

中心と葉の全性は、Hamilton分布・整数重み核・指数多項式の独立性を本文で証明した。有理商の存在はRosenlichtの古典定理（BGR17 Theorem 1.1）、商曲線の有理性はMilneFT2022 Theorem 9.19を用い、一次本文を2026-12-08に確認した。現在は全二平面の同型条件と一般有限写像の次数により、G/H商体の明示的な生成元も決定している。

主計算はQ、有理関数体、必要箇所のQ(√3,√6)、Q(i,√2,√13)、Q(i,2^(1/4))、Q(√21,ρ)（ρ²=(-399+209√21)/1797120）上である。十三変数切断の大行列消去では、各積・部分和が2^45未満の整数であることを証明した上でbinary64積和を加速に使い、int64変換後に剰余を取る。六・七超平面切断では同様に2^24未満の整数に限りbinary32積和も使う。近似値による階数判定は使わない。

既存の交叉一般node・大域境界・頂点・七座標閉制限、L/V成分・全評価fiber、共通定数退化・全正規化・全syzygy等の確認範囲は、[五様体の手順](docs/reproduction/fivefold.md)と各証明書に保持する。全既存検証器を今回一括再実行したとは扱わない。E/F三標本の補助検証器も保持し、全族への延長には別の全パラメータ検証器を用いる。

q*の全相対準素分解・未知成分を含む捕捉、Ω8外の残る階数四の定数軌道と階数二各軌道上の全成分、新16二成分の一般点・境界の全群・同型・中心・葉、T*型第1/6/7共通平面のuw=0と他の境界局所環・第6・7以外の除外パラメータと射影境界の全葉、L/Vのh=0特殊部分とk=0,A=±B層、頂点の低次元枝・埋込素、E′の全群・葉、F+の全群・全大域同型・射影境界の葉、E/F/E′の表示族外の特殊軌道、L′境界の全局所環、全x19開・全正fiberの尽性、全零重み相対primary構造は未決である。E型θ_E=0,±1は全uの全環・全通過成分まで解決済みである。全Poissonの一般nodeを、P+の正確node開全体へ延長したとは主張しない。包括的新規性確認・外部査読・VS Code UIでの操作も未実施である。

本版の組版にはLuaHBTeX 1.18.0と日本語組版用のTeX Liveパッケージを用いた。不足分は作業領域にローカル展開し、リポジトリの組版設定は変更していない。全旧証明の一括監査・形式証明器による検証・外部査読は行っていない。

主原稿から読み込む全280 TeXファイル（主原稿を含む）の2007ラベル、2965参照、引用した63文献キーを調べ、重複ラベル・参照先・文献・inputの欠落はなかった。証明環境は899個。今回変更した19 Markdown文書の相対リンク839件のファイルの存在も確認した。LuaLaTeX・latexmkで全970頁を組版し、SyncTeXの生成とgzipの整合性を確認した。最終ログの警告・未定義参照・欠落字形・overfull/underfullは0件。要旨と追加節を含む代表20頁を画像で確認した。全頁の目視確認は行っていない。
