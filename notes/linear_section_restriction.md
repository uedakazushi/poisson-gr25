# 線形切断の全双ベクトル延長と核補正

2026-12-15 / v0.82

証明の正本は `papers/sections/linear-section-restriction.tex`。
主要ラベルは `thm:linear-section-bivector-extension`、`prop:linear-section-euler-splitting`、`prop:linear-section-euler-not-poisson`、`prop:linear-section-jacobi-target`、`thm:linear-section-hyperplane-zero-fiber`。

## 確定結果

X=Gr(2,5)、E=∧²T_X、Y=Z(L)を滑らかな余次元c≤4の線形切断とする。

- Yに接する全大域双ベクトルの線形空間W_YからH0(Y,∧²T_Y)への制限は全射。
- 核K_Y=H0(X,E⊗I_Y)の次元は **15c+5 binom(c,2)**、順に15,35,60,90。
- H^i(X,E⊗I_Y)=0 (i>0)も成立する。
- c=1,2ではH0(Y,∧²T_Y)の次元は126,56、W_Yの次元は141,91。
- Euler部分E_L=Φ(det L∧∧^{5−c}(A/L))はc=1,2でK_Yの補空間となり、restrictionに対する自然な線形分裂を与える。
- この線形分裂はPoisson構造を保たない。四・五様体の両方で、実Poisson延長を持つβのEuler延長が非Poissonとなる明示例を得た。
- Jacobi障害の標的H0(∧³T_X⊗I_Y)は次元210c−5 binom(c,3)、順に210,420,625,820。
- smooth超平面上で零となる全ambient Poissonスキームは、対称5×5行列のrank≤1錐と同型。被約既約5次元で、非零点は全て一般rank2。
- c=1 では[全補正を許す非延長例](sixfold_cut_criterion.md)がある。c=2 では全延長の可否は未決。線形余核の消滅と二次Jacobi方程式の可解性を区別する。

## BottとKoszulの入力

EのCauchy分解は `Sym² S* ⊗ ∧² Q` と `det S* ⊗ Sym² Q`。
E(−k)のLevi重みを

`(2−k,−k,0,−1,−1)`, `(1−k,1−k,0,0,−2)`

とし、ρ=(4,3,2,1,0)を加える。非零コホモロジーはE(−1)のH0=15、E(−2)のH1=5のみで、E(−3),E(−4)はacyclic。Borel–Weil–Bottの規則はBelmans–Smirnov [BS23, Theorem 9]（arXiv:1911.09414v2 §2.2）を一次本文で確認した。

I_YのKoszul分解をEでtensorしたspectral sequenceの非零項はbidegree(0,0), (−1,1)だけで、両者とも総次数0。特に自然な完全列

`0 → L⊗H0(E(−1)) → K_Y → ∧²L⊗H1(E(−2)) → 0`

を得る。c≥2で核を定義式倍の15c方向に限定すると、5 binom(c,2)方向を落とす。

F=∧³T_Xでは重みは `(3−k,−k,−1,−1,−1)`, `(2−k,1−k,0,−1,−2)`。
F(−1)はH0のみ次元210、F(−3)はH1のみ次元5、F(−2),F(−4)はacyclic。
Koszulの非零項は(0,0), (−2,1)となる。後者の総次数−1は層の負コホモロジーでは残れないので、d2が単射となり

`0 → ∧³L⊗H1(F(−3)) → L⊗H0(F(−1)) → H0(F⊗I_Y) → 0`

を得る。これがJacobi標的の次元公式210c−5 binom(c,3)を与える。全高次コホモロジーは零。

## 全252方向による独立計算

Plücker添字・行列添字は0-based。標準切断は

`l0=p03+p14`, `l1=p13+p24`。

p01≠0の大セルでは `l0=x3−x4`, `l1=−x2+x0*x5−x1*x4`。
c=1はx3=x4、c=2はさらにx2=x0*x5−x1*x4を代入する。
全非零sl0+tl1の交差ブロックは `[[s,0],[t,s],[0,t]]` で、2×2 minorsはs²,st,t²。したがって全memberはrank4で、Y1とY2はsmooth。

| c | 接性条件のrank | W_Y | 制限の核 | 制限像 | Euler制限のrank |
|---:|---:|---:|---:|---:|---:|
| 1 | 111 | 141 | 15 | 126 | 126 |
| 2 | 161 | 91 | 35 | 56 | 56 |

全てQ上の消去で計算した。Euler sourceの補空間はc=1でp03、c=2でp03,p13を除くPlücker基底で取る。各5−c個の外積からEuler式を再生成する。K_Yの全基底は証明書内の `restriction_kernel_B` に保持し、通常照合でも全入力から再生成する。

全smooth Yへの一般化にはambient PGL5 transitivityを使う。Dubouloz–Kishimoto–Montero, *Del Pezzo quintics as equivariant compactifications of vector groups*, Algebraic Geometry 11 (2024), 593–619, DOI 10.14231/AG-2024-018。出版版§3.1.2はhyperplane、§3.1.3（p602、Lemma3.7直前）はsmooth codim2 sectionをパラメータ化するopen subsetがPGL5のhomogeneous spaceであることを明記する。対応するpreprint arXiv:2209.04152v1の節は§2.1.2–2.1.3。抽象多様体の一意性だけからambient同変性を推論しない。

## 標準Euler延長が非Poissonとなる例

c=2で

`u=E13+E04`, `D=diag(−2,1,4,0,−3)`, `pi=rho(u)∧rho(D)`。

[D,u]=uであり、u,DはLを保つのでpiはYに接するambient Poisson。
同じY上のbivectorを与えるEuler延長は

`Theta=Phi(l0∧l1∧alpha)`,

`alpha=p01∧p23∧p34 +4 p02∧p24∧p34 +3 p04∧p23∧p24 +2 p12∧p14∧p34`。

全係数でTheta|Y=pi|Y≠0を確認した。Thetaのtwice-Jacobiの(∂0∧∂1∧∂2)成分におけるx1*x2³係数は−8で非零。
差k=pi−ThetaはK_Yに入り、保持した核基底K_j（0-based）では

`k=(2/5)K5+(3/5)K6−(2/5)K7−K11`。

c=1では同じuとD=diag(0,4,0,0,−4)を取る。Euler延長のtwice-Jacobiにおける(∂0∧∂1∧∂2), x1²*x2²*x4の係数は10。核補正は−K1/5である。

これはPoisson延長不能の反例ではない。Euler分裂のままではPoissonにならず、核方向の補正が必要になる例である。

## 超平面上の零構造の全延長ファイバー

`thm:linear-section-hyperplane-zero-fiber` はスキームとして

`Pois(X)∩K_Y ≅ {Q symmetric 5×5 : rank Q≤1} ≅ Spec C[v0,…,v4]^{±1}`

を証明する。K_Yの15次元を対称行列Qの係数と同一視する。
集合論的な分類は既存の `thm:factorized-minimal-twist` の帰結である。K_Y=ℓH0(E(−1))は `Q↦μ(Q,ℓ)` の像であり、smooth ℓはrank4なのでkerℓは1次元。既存定理の第二条件 `rank Q∈{2,3}, im Q⊂kerℓ` は不可能で、rank≤1だけが残る。本節の強化は全Jacobi idealがminor idealと等しいというスキーム構造の決定である。

計算上の15座標を再現する具体式は次の通り。
v∈Vの商への像は `w=(v2−v0x0−v1x1, v3−v0x2−v1x3, v4−v0x4−v1x5)`。
二ベクトル場 `U=(w0,0,w1,0,w2,0)`, `V=(0,w0,0,w1,0,w2)` に対し、
`[U,V]=v1*U−v0*V` だから、rank1行列Q=vvᵀはambient Poisson `l0*U∧V` を与える。
全15係数の大域B基底への表示と独立性を検証した。

全Jacobi二次式の線形包は50次元で、対称行列の全2×2 minorsの線形包と双方向に一致する。
従ってidealそのものがrank≤1 determinantal idealであり、根基だけの一致ではない。
単項式の対の組み替えによるstraighteningから、その商が第二Veronese部分環と分かる。
特に被約既約5次元、非零Poisson構造は全て一般rank2。
これは固定したhyperplane上の零構造の延長だけの分類であり、全βやcodim2の零ファイバーの分類ではない。

## 再現と次の課題

```sh
python3 scripts/verify_linear_section_restriction.py --write-certificate
python3 scripts/verify_linear_section_restriction.py
```

証明書生成・通常照合の双方がPASS。Bottの組合せ計算と有理数線形代数に加え、全Jacobi恒等式と一つの非零係数を確認する。形式証明器は使っていない。

`restriction_data(c)` はEuler基底、全核基底、制限像の右逆を実際の大セル双ベクトルとして返す。これを使えば任意のβに対し `s(β)+sum t_j K_j` の全Jacobiを二次式として構成できる。まず対称性の高いPoisson標本・既知族で核補正idealを分解し、その局所結果が全βへ一様に延びるかを調べる。補正変数15/35の可解性をまだ全βで証明したものではない。

## 超平面の零fiberの軌道

固定したY=Z(ell)を保つPGL5の作用で、零fiberは正確に三軌道（次元0,1,5）に分かれる。代表は零、v∈ker ellの非零元、v∉ker ellに対応するmu(v²,ell)。根拠はrank4交代形式の固定群がradical直線の非零部とその補集合に各々推移的であること。本文 `cor:linear-section-zero-fiber-orbits` に証明を置く。これは内在的な零構造の分類ではなく、その全ambient延長の分類である。
