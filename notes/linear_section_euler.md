# 線形切断に沿うEuler族の延長

2026-12-06 / v0.12

証明の正本は `papers/sections/linear-section-euler.tex`。対象は X=Gr(2,5)、A=H0(OX(1))、dim A=10、c次元部分空間 L⊂A で切られる滑らかな期待余次元の線形切断 Y=Y_L、1≤c≤4。

## 確定した延長

B=A/L≅H0(OY(1))、k=5−c とする。随伴では定数直線を落とさず

`omega_Y = O_Y(c−5) ⊗ (det L)^∨`

とする。従って intrinsic Euler map の正しい定義域は `det L ⊗ wedge^k B` である。

canonical wedge injection

`j_L : det L ⊗ wedge^k(A/L) → wedge^5 A`

は、Lの基底の外積に商空間の元の任意の持上げを外積する写像である。持上げをLの元だけ変えても外積は不変なので、ambient延長自体が持上げに依存しない。定数直線det Lを固定すれば、基底変更によるスカラーも正確に扱える。

既存のEuler同型Phiを用い、法座標を先に置く随伴規約で

`e_L = (−1)^c Phi ○ j_L`

とする。この全線形像はYに接し、制限は intrinsic Euler map γ_L と一致する（`thm:linear-section-euler`）。局所恒等式は

`Gamma_X(l1,...,lc,f1,...,fk)|Y = (−1)^c dl1∧...∧dlc∧Gamma_Y(f1|Y,...,fk|Y)`。

左辺はΩX^4(5)|Yの切断として制限しており、ΩY^4(5)への引戻しと取り違えない。全余法線の外積因子が、双対化したbivectorの接性を与える。

入力α∈wedge^k Bが可分解なら j_L(α) も可分解なので、e_L(α) は既存 `prop:rational-poisson` により実際のPoisson構造となる。可分解錐は被約であり、Jacobi恒等式はその座標環で成立する。有限標本や有限jetによる推測ではない。

## 曲面とV5

| c | Y | 確定した結果 |
|---|---|---|
| 4 | 5次del Pezzo曲面 | γ_L は det L⊗B≅H0(omega_Y^(-1)) の恒等写像。全空間A6が可分解なので、全Poissonスキームへの線形sectionを得る。r_Yはschemeとしてsplit surjective |
| 3 | V5 | Mayanskiy Lemma6でγ_Lは21次元線形同型。Rat成分cone Gr(2,7)に制限すると閉埋込みsectionを得る。ambient像はLを含む5平面の11次元Schubert錐 |

曲面の全射性は被約点集合に限らない。曲面ではJacobiが恒等的に零なので、A6としての全Poissonスキームにsectionがある。

V5のRat部分については、被約Grassmannian錐のsectionである。V5の第二成分や、二成分の原点でのスキーム論的交叉までこのEuler構成だけから扱わない。任意の非可分解入力に対するambient Jacobi消滅も別問題である。

一次資料は E. Mayanskiy, *Poisson cohomology of two Fano threefolds*, Journal of Algebra 424 (2015), 21–45, DOI https://doi.org/10.1016/j.jalgebra.2014.08.049, arXiv https://arxiv.org/abs/1303.5916。Lemma6の基底 `Z_i dZ_j−Z_j dZ_i` とdim21、Theorem3のGrassmannianとconicの被約分類を確認する。Euler構成そのものは既存 `prop:phi-isom`、`prop:rational-poisson`、[BFM23 Lemma3.5]、[CPV09 §1.5] に依存する。今回の相対延長定式化の先行性は未確定。

## 旗多様体と相対構成

滑らかな線形切断の基底 B_c^sm⊂Gr(c,A) の上で、tautological部分束をS、商束をQとすると

`det S ⊗ wedge^(5−c) Q → wedge^5 A ⊗ O`

という束の単射がある。相対随伴は `K_(Y/B)=O_Y(c−5)⊗(det S)^∨`。

旗 L⊂U⊂A、dim L=c、dim U=5 の空間上の直線束det Uの全空間から、Y_LをPoisson部分多様体とするambient構造と切断の組への射を得る。接性とJacobiは全族の恒等式なので任意base changeと両立する（`prop:linear-section-flag`）。

固定した非零Gaussian構造Phi(ξ)、ξ∈det U に対して、この構成による滑らかな切断はGr(c,U)の開部分。一般Uでは非空で、次元はc(5−c)。c=4では既存の有理写像X⇢P(U*)のファイバー閉包の族を回復する。

固定Lのambient extension coneは次の通り。

| c | 可分解錐 | 次元 |
|---|---|---:|
| 1 | cone Gr(4,9) | 21 |
| 2 | cone Gr(3,8) | 16 |
| 3 | cone Gr(2,7) | 11 |
| 4 | A6 | 6 |

これはambient extension coneの次元である。c=1,2でも別の線形計算 `prop:linear-section-euler-splitting` によりγ_Lの同型性が証明されるので、targetの対応するEuler族も同じ錐と同一視できる。全Poisson構造の尽性は線形同型からは従わない。固定Gaussian構造の全Poisson線形切断がL⊂Uのものだけで尽くされるという主張もしていない。特殊な射影ファイバーに含まれる切断を排除する議論が必要となる。

## 非一意性と今後の問題

全W_Yのrestriction kernelが零になることはない。既存 `thm:factorized-minimal-twist` のrank-one入力v²からτ_v∈H0(∧²TX(−1))を取り、l∈Lを掛けると

`mu(v²,l)=l τ_v`

は非零Poisson構造でY上零になる。固定vについてL≅A^cが零ファイバー内に線形に入る（`prop:linear-section-zero-fiber`）。Euler部分の一意性を全ambient延長の一意性と混同しない。ただし非零targetの各fiberが必ず正次元とは証明していない。

研究を進める上で分けるべき問題は以下。

1. 全線形restrictionとEuler分裂は全c≤4で解決済み。全核次元15/35/60/90を保って非線形問題へ進む。
2. 与えられたintrinsic Poisson構造に対するEuler延長のJacobi。線形sectionであってもPoissonを保存するとは限らない。
3. Euler延長がJacobiを満たさない場合、restriction kernel方向を加えて解けるか。
4. 固定ambient成分とPoisson線形切断のincidence。その像・fiber・特殊部分。
5. Aut(Y)による同型分類と、Yを保つambient群による作用の比較。

曲面とV5のRat成分のsectionは、母体Xの全既約成分の尽性を前提としない。これらの部分は既知の階数2成分C_ratだけで延長できる。V5のAff成分と全幾何点延長、原点のscheme構造は [文献・V5ノート](linear_section_literature.md) を参照。
