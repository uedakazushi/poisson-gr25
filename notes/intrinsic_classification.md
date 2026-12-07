# 四・五・六様体の内在的Poisson分類：現行の入口

2026-12-07 / v0.26

## 目標と分類を閉じるための基準

滑らかな次数5 del Pezzo 多様体 `Y_n=Gr(2,5)∩P^(n+3)`、`n=4,5,6` の全正則Poisson構造をそれぞれ決定する。まず被約全成分の尽性と各族の明示記述を閉じ、その上で一般・特殊軌道の同型条件、境界、全スキームの厚みを決める。段階を区別するが、固定部分や成分数の下界を完全分類とは呼ばない。

線形延長の研究から得たEuler同型により、全内在的bivectorは `det L⊗Λ^(n−1)(A/L)`。次元56/126/252の全空間に **制限後の** Jacobi条件を課す。`[e_L θ,e_L θ]=0` をambientで課すのではない。この違いによってPoisson延長可能性の未解決問題を分類の前提から外せる。証明は主原稿 `sec:intrinsic-classification`、`eq:intrinsic-full-Jacobi`。

## 各次元の最小の入口

| 次元 | 内在的全変数 | 独立Jacobi二次式 | 全成分を捕捉するBorel固定点 | 現行成果と残る課題 |
| ---: | ---: | ---: | --- | --- |
| 4 | 56 | 128 | 全成分がq_B一点を含む | **全被約成分は正確33**（16,11,10,9×3,8×14,7×13）。一般rank2は4、rank4は29。C3_9の一般重複度10・商A1×Gm、C10との指定交点は全接14・局所10。全特殊軌道と交叉の厚みは残る |
| 5 | 126 | 450 | 全成分が非零定数A10と交わる | 認証済み少なくとも八成分（21,17×2,16×4,15）。新17成分は一般非被約・中心C・稠密葉、新15成分は一般重複度3。K由来17の全同型・μ3/S3と三成分の全中心C(f)を決定。Q000全局所次元≤29。全尽性は未決 |
| 6 | 252 | 既存全モデルを使用 | 二最高点、混合点へさらに縮約 | 認証済み33成分。純被約尽性、混合94変数は未決。q30全五次初期ideal、局所次元26/27 |

ここで接次元は局所次元ではない。四様体の一点捕捉も、五様体のBorel固定二点も、成分数を表さない。連結可解群の作用で各成分の射影化に固定点があるため、二点を通る**全**局所成分を調べれば大域尽性へ進める（`lem:intrinsic-borel-capture`）。一般の完成局所環の枝から大域閉包へ戻す際には、同じ大域成分の重複を除く。四様体の新しい開積表示では、31変数の多項式idealの極小素と大域成分が直接一対一になる。

- 四様体の第一入口は [全33成分の分類](fourfold_full_classification.md)。全最高次数ごとの被覆は4次8、3次5、2次16、1次4成分である。[Gaussian三次全fiber](fourfold_gaussian_cubic_fibers.md)、[非Gaussian三次全境界](fourfold_cubic_boundary.md)、[R1全族](fourfold_R1_membership.md)、[アフィン全帰属](fourfold_affine_membership.md) と [三重根四族](fourfold_affine_cube_membership.md) が全点被覆を閉じる。[rank2被約全分類](fourfold_rank_two_classification.md) の全六部分と正確四全成分、C11の一般商も保持する。C3_9の [一般全局所環](fourfold_cubic_nine_local.md) と [一般商・全安定化](fourfold_cubic_nine_orbits.md)、一次二成分の [全安定化](fourfold_affine_stabilizers.md) は決定した。全境界schemeと特殊軌道を区別して残す。
- 五様体の第一入口は [定数軌道と接層・Bianchi縮約](fivefold_constant_strata.md)。半単純水平成分の全G同型は一般開でA3/S2、全接はα=β=1で39、その外で38。Q000の全28法模型は高々127式へ縮約した。[最初の三障害](fivefold_first_obstructions.md) は正規整CI dim19・次数8。[全通常二次57式](fivefold_quadratic_obstructions.md)、[追加重み三49式](fivefold_cubic_obstructions.md)、[階数三適合条件](fivefold_rank_three.md) から必要CI dim18・次数24の正規整性と全局所次元≤29を得る。[q*の全完成環](fivefold_kernel_boundary.md) はC[[u1,…,u15,X,Y,Z,T]]/(XY,XZ,XT,YZ,ZT)で、外積縮約階数32/28により通過全成分は正確にC^K_17、C^K_16、C^{K,28}_16の三つとなる。
- 五様体の追加全成分は [Ga1固定非可積分17成分](fivefold_affine_nonintegrable.md) と [rho由来15成分](fivefold_cubic_thickness.md)。前者は一般G/H14/15・全接21・一般非被約で一般重複度5≤m≤15、全中心Cで一般葉がZariski稠密。後者はq_2の全完成環C[[14,z,t]]/(t³)から一般重複度3、G/H14/14、G安定化単位成分Gmを得る。Gaussian21と既存トーラス固定二成分を合わせ、下界は八（21,17×2,16×4,15）。新17の正確な厚み、rho特殊値と全有限拡大は未決。
- [K由来17成分の全同型](fivefold_kernel_moduli.md) はcrs≠0でH同型をJ、G同型を(J,c⁴)で完全に判定し、全G/H安定化群はμ3/S3。[三次切断の全有理中心](fivefold_kernel_casimirs.md) によりK由来三成分は中心C(G/F³)、表示チャートF≠0の一般ファイバーは一枚の葉となる。crs=0境界、二16成分の全有限群と特殊ファイバーは残る。[全局所模型](fivefold_full_local.md) の全定数A10捕捉、[全126方向](intrinsic_fivefold.md) と [Ga4固定全scheme](fivefold_radical_fixed.md) も保持し、特殊定数層と全局所枝を調べる。
- 六様体の第一入口は [q30の全五次初期ideal](sixfold_q30_completion.md)、[両境界点の全完成環](sixfold_boundary_completion.md)。全捕捉は [mixed_fixed_atlas.md](mixed_fixed_atlas.md)、第七中央の全26法は [mixed_pj_seventh_local.md](mixed_pj_seventh_local.md)。既存33成分と全再現資産を保持する。

## 優先順位と次の具体的計算

1. **五様体の高次障害と全局所枝。** 新非可積分17成分の全局所厚みと特殊同型、rho族の特殊λとrho自身の全16法を先に調べる。Mの階数3開ではy三変数を解き、45本の六次適合条件Zの残る成分、重み4/5、零重み依存を認証済み八成分と比較する。K由来17成分のcrs≠0の同型と全有限群は決定したので、crs=0境界、二16成分の全有限群、特殊Casimirファイバーへ進む。全通常二次の被約台や有限重み段階を全局所枝とは扱わない。
2. **四様体の境界と五様体の特殊定数層。** [C3_9とC10の指定交点](fourfold_cubic_nine_intersection.md) は局所次元10、開上の被約交叉H軌道8まで確定した。次は交叉の厚み・全通過成分、sJ=0、三次八成分二つの共通アフィン七境界を調べる。全22模型とrank≤2模型を保持する。Y5の跳躍直線α=β=1は全29法として別に扱い、水平成分が冪零・零の層、rank2、Ga4固定標本も残す。一標本への全成分捕捉は主張しない。
3. **六様体の残る小さい問題。** s1/s2の二重環とr1/r2の全境界環は決定済み。q30の法Hilbert関数は五次まで(1,8,34,96,214,404)。真正な五次六式を加えても根基は変わらず、局所次元26/27と別成分の有無は未決である。全族の幾何と六次以上の障害を併用し、半中央五枝の残る特殊部分へも進む。
4. **必要な範囲で延長結果を利用。** Gaussian族、Lie作用、既知ambient成分は候補構成に使う。全延長可能性、零fiber境界の細分、V5の非同変sectionは内在的分類の前提にせず、成分の帰属や同型判定に必要になった部分へ戻る。

順序の理由は単なる変数数ではなく、四様体には全成分と一対一の有限ideal、五様体には正規整な必要CI・三成分交点・新15成分の全三重局所環と非可積分17成分、六様体にはq30の全8法など具体的な未解決箇所があるためである。五様体では全有理中心が成分を幾何的に区別し、残る厚み・特殊値を優先できる。Y4の被約尽性は完了したが、Y5・Y6の全成分尽性は未決である。

## P4への双有理射影に沿う実際の障害

主原稿 `prop:intrinsic-fourfold-projection-pole` は、標準平面からの双有理射影 `Y4 ⇢ P4` が正則Poisson構造に極を作る例を与える。`p01=1`、`(a,b,u,v)=(x0,x1,x4,x5)`、`x3=u`、`x2=av−bu` とする。

`Φ(p03+p14,p13+p24,p01,p02,p12)|Y4 = ∂u∧∂v`

は正則Poisson構造。射影座標を `[r:−1:s:q:w]` とすれば

`r=v/u, s=a+b²−abv/u, q=av/u−b, w=u(rq−1)`

であり、`{w,r}=(rq−1)²/w`。これはP4の超平面 `w=0` で真の極を持つ。従ってP4上の**正則**Poisson分類の結果をそのまま引き戻す手順では全構造を尽くせない。双有理手法を採る場合は、許される極と例外集合上の正則性を同時に指定する必要がある。この例はGr(2,5)への延長不能例ではなく、既にGaussian延長を持つ。

計算は [verify_intrinsic_reduction.py](../scripts/verify_intrinsic_reduction.py) と [intrinsic_reduction.json](../certificates/intrinsic_reduction.json)。全ambient Jacobi、接性、制限六係数、双有理逆写像、極の非相殺を有理数上で検証する。幾何模型の一次資料は DKM24 Proposition 3.11（[線形切断文献ノート](linear_section_literature.md)）。

## 主張の状態

共通捕捉補題は標準的なBorel固定点定理の応用であり、新定理としての新規性を主張しない。具体的な固定点・Jacobi式・成分性には本文の証明と全方向の厳密計算を与える。形式証明器と外部査読による確認は未実施。四様体の全被約成分尽性は証明したが、五・六様体の全成分尽性と各次元の全特殊軌道分類は未完成であり、先行性の包括的確認も未了である。今回の研究上の寄与と、DKM24等から使う埋込み・群作用の既知結果を区別する。
