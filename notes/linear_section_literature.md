# 線形切断と V5：一次文献・主張の範囲

2026-12-07 / v0.19

証明の正本は主原稿の `linear-section-*.tex` 各節。本ノートは引用箇所、既知結果との境界、未決点を保持する。

## 1. V5 の既知分類

### Mayanskiy 2015 — 書誌キー `May15`

Evgeny Mayanskiy, *Poisson cohomology of two Fano threefolds*, Journal of Algebra **424** (2015), 21–45. DOI [10.1016/j.jalgebra.2014.08.049](https://doi.org/10.1016/j.jalgebra.2014.08.049)。一次本文 [arXiv:1303.5916](https://arxiv.org/pdf/1303.5916)。

確認箇所は次の通り（ページは arXiv PDF 内の印刷ページ）。

- **Theorem 3、§3.3、pp.21–22**：射影 Poisson variety は Plücker 埋込みの `Gr(2,7)` と滑らかな conic の非交和。conic を張る P² も Gr と交わらない。アフィン錐では成分次元は **11 と 2**、集合論的交叉は原点。
- **Lemma 4、p.15**：`h0(TY)=3`, `h0(∧²TY)=21`, `h0(−KY)=23`。
- **Lemma 6、p.17**：`∧²H0(OY(1)) → H0(Ω¹Y(2))` は同型。基底は `εij=Zj dZi−Zi dZj`、添字集合 `{0,1,2,3,4,5,8}`。Gaussian map の符号変更は同型・可分解錐を変えない。
- **Lemma 7、pp.17–18**：`H0(OY(2))` の23個の二次単項式基底。
- **Lemma 9、§3.3**：全 Schouten 括弧を明示し、Jacobi 条件の23個の二次式を与える。二次式は35個の Plücker 式 `αijkl` の線形結合。
- **Theorem 3 の証明**：既知の二成分の数と次元を用いて Gr 成分を同定し、さらに明示した平面内の conic を同定する。Jacobi ideal の根基性・全 associated primes・原点の構造を決定した証明ではない。
- **Introduction の Remark、p.3**：Loray–Pereira–Touzet の議論では Poisson 構造の空間の scheme structure が明らかにならないことを述べる。

本研究で引用するのは、被約な二成分の分類、Gaussian map の同型、コホモロジーの次元、明示平面と conic の式である。「全アフィン Poisson スキームが二つの被約錐の和」とは引用しない。

### Loray–Pereira–Touzet 2013 — 書誌キー `LPT13`

Frank Loray, Jorge Vitório Pereira, Frédéric Touzet, *Foliations with trivial canonical bundle on Fano 3-folds*, Mathematische Nachrichten **286** (8–9) (2013), 921–940. DOI [10.1002/mana.201100354](https://doi.org/10.1002/mana.201100354)。一次本文 [著者公開 PDF](https://w3.impa.br/~jvp/fano.pdf)、[arXiv:1112.3871](https://arxiv.org/abs/1112.3871)。

- **Theorem 7.1、Table、pp.19–21**：V5 の自明な正準束を持つ余次元1葉層には `Rat(1,1)`（射影次元10）と `Aff`（射影次元1）の二成分。
- **Theorem 7.1 の証明、p.21**：Aff は `sl2` の二次元可解部分代数の作用に由来し、その部分代数は全て共役。これは `ρ(h)∧ρ(e)` と Mayanskiy の conic 成分の同定に使う。
- **Lemma 7.2、pp.19–20**：`h0(TY)=3`。
- **§7 冒頭、p.19**：V5 は binary sextic `xy(x⁴−y⁴)` の PGL2 軌道閉包として記述され、稠密開軌道の安定化群は有限。
- **Theorem 9.1、§9**：Fano 三様体上の Poisson 構造との関係。本研究では V5 に関する主張を Mayanskiy の明示記述と併せて用いる。

2018年の別論文 *Singular foliations with trivial canonical class* と混同しない。今回の `Theorem 7.1 / 9.1` は2013年論文の番号である。

## 2. V5 の埋込みの一意性と自己同型

### Ito–Kanemitsu–Takamatsu–Tanaka 2025 — 書誌キー `IKTT25`

Tetsushi Ito, Akihiro Kanemitsu, Teppei Takamatsu, Yuuji Tanaka, *Quintic del Pezzo threefolds in positive and mixed characteristic*, [arXiv:2506.15086v2](https://arxiv.org/pdf/2506.15086), 2025-11-19。今回確認したのは preprint であり、刊行済みとの主張はしない。

- **Definition 3.1、Theorem 3.3、Remark 3.5**：V5-scheme、階数4の五元交代形式の net、非退化三元対称形式の対応。net の同値を含むため、C 上の滑らかな余次元3の線形切断が **ambient PGL5 の作用で一軌道**であることに使える。抽象多様体の一意性だけからの推論ではない。
- **Corollary 3.9**：代数閉体上の V5 の同型類は一つ。
- **Theorem 1.5、Proposition 4.1**：標数が2でない場合 `Aut(V5)=PGL2`。本研究の基礎体は C である。

`V=Sym⁴(C²)` 上の不変対称形式 B と `a ↦ B(a−,−)` により `sl2⊂∧²V*` を構成する。sl2 の非零元の Sym⁴ 上の階数が常に4であることと、`∧²Sym⁴=Sym⁶⊕Sym²` から、標準同変模型

`V5=Gr(2,Sym⁴ C²) ∩ P(Sym⁶ C²)`

を本文の `lem:v5-equivariant-model` で直接証明した。模型の構成は古典的なものと考えられるが、新規性を主張しない。

## 3. 四・五様体の埋込みと既知の群作用

### Dubouloz–Kishimoto–Montero 2024 — 書誌キー `DKM24`

Adrien Dubouloz, Takashi Kishimoto, Pedro Montero, *Del Pezzo quintics as equivariant compactifications of vector groups*, Algebraic Geometry **11** (4) (2024), 593–619. DOI [10.14231/AG-2024-018](https://doi.org/10.14231/AG-2024-018)。一次本文 [刊行版 PDF](https://api.algebraicgeometry.nl/Article/20578/2024-4-018.pdf)、[arXiv:2209.04152v1](https://arxiv.org/pdf/2209.04152)。

- **Theorem 1.1**：標数0の体上の smooth quintic del Pezzo 四・五様体の一意性と vector group compactification の存在・一意性を扱う。
- **刊行版 §3.1.2**（preprint §2.1.2）：階数4交代形式による滑らかな超平面切断は ambient PGL5 の一軌道。
- **刊行版 §3.1.3、p.602、Lemma 3.7 直前**（preprint §2.1.3、p.7、Lemma 16 直前）：全非零元が階数4の pencil に対応する開集合を、PGL5 の homogeneous space と明記。従って滑らかな余次元2の **埋込み**にも一意性がある。
- **Corollary 3.10、p.603**：五様体の全自己同型群がambient安定化群の制限に一致し、Sp4・加法群Ga4・乗法群を用いる行列表示を持つ。五様体のT正規化群のW(C2)への帰着の既知入力。2026-12-06に本文を再確認。
- **Corollary 3.14、p.606**：四様体の自己同型群をGa4、GmとPGL2に関係付ける。連結性・次元8とrank1 Leviの構造がW(A1)正規化群の入力。2026-12-06に本文を再確認。
- **Proposition 3.11**：四様体の標準平面からの射影を、平面のblow-upとP4内の有理正規三次曲線のblow-upを用いて記述する。2026-12-06に刊行版を再確認。
- **§4、Propositions 4.5–4.6の証明**：五様体のSp4・Ga4を用いる明示群作用と四様体のvector group模型を与える。
- 本稿では全bivectorの固定部分と全Jacobiを直接計算し、Poisson分類に必要な二Borel固定点を得る。上記の既知結果は幾何と群作用の入力として引用する。標準射影が正則Poisson構造に極を作ることは `prop:intrinsic-fourfold-projection-pole` の独立な計算である。

これは四・五様体上の全 Poisson 構造の分類ではない。今回の一次資料調査では、それらの全正則 Poisson 構造の分類や、Gr(2,5) へ延長不能な具体例を確認できていない。検索で見つからなかったことを、未解決性や新規性の証明にしない。

既存の `BFM23`（[arXiv:2209.06487v2](https://arxiv.org/html/2209.06487v2)）と `BKM26`（[arXiv:2604.05553v2](https://arxiv.org/html/2604.05553v2)）は同次空間上の低次数葉層・微分形式の制限を扱う。余次元1葉層の分類を、四・五次元線形切断上の全 bivector の Jacobi 方程式の分類として使うことはできない。

### Kuznetsov 2026 — 書誌キー `Kuz26Catalecticant`

Alexander Kuznetsov, *The odd biisotropic symplectic Grassmannian S₂Gr(3,7)*, [arXiv:2611.07079v1](https://arxiv.org/abs/2611.07079v1), 2026-11-04。2026-12-06に[一次HTML本文](https://arxiv.org/html/2611.07079v1)とPDFの該当箇所を確認。

- **§3、Lemma 3.3**：S₂Gr(n,2n+1)の開加法群軌道を、(n+1)×nのcatalecticant行列の空間A^(2n)と同定する。n=2が本研究の次数5四様体とHankel chartである。
- **Corollary 3.5**：開軌道上で非退化なG-equivariant Poisson構造をスカラー倍を除いて一意に構成する。Lie(U)=Sym^(2n−1)(C²)の外積二乗の自明SL2成分を用いる。n=2では本稿のq_Aとスカラー倍を除いて一致する。中心は非自明な指標で作用するので、ここで同変というのは安定な直線を含む意味であり、全Gによるベクトルの不変性とは区別する。
- これは同変な基点の存在・一意性の既知結果であり、四様体上の全Poisson構造・全変形・全成分の分類ではない。本稿の全56方向のJacobi、全成分捕捉、認証した17成分、階数二の被約全尽性と局所模型は別の主張として扱う。17成分の包括的な先行性確認は未了である。
- 同文献の主対象S₂Gr(3,7)は次数61・指数3のcatalecticant六様体で、本研究の六様体Gr(2,5)とは異なる。六次元という共通点だけで結果を移さない。

## 4. 本研究で証明した帰結と、残る問題

`linear-section-v5.tex` の `prop:v5-affine-lift` は、`r=a h∧e+b h∧f+c e∧f` に対する

`[r,r]=2(c²−4ab) h∧e∧f`

を用い、Aff の被約 conic cone 全体に ambient への線形 section を与える。これは一般点や特定の代表だけの延長ではなく、`C[a,b,c]/(c²−4ab)` 上の恒等式である。Rat の section と既知の二成分分類を合わせると、**固定された任意の滑らかな V5 埋込みについて全幾何点が延長する**（`thm:v5-all-poisson-extend`）。この延長定理の先行性は未確認。

同じ節の `prop:v5-nonreduced-origin` では、Mayanskiy の Aff 平面への35 Plücker quadric の制限が全二次式を張ることを利用する。

| 対象 | 決定した内容 |
| --- | --- |
| Gr 錐の二次 ideal | 次元35 |
| Aff を張る A³ への制限 | 階数6 |
| 被約和の二次 ideal | 次元 `35−6+1=30` |
| 自然な Jacobi ideal の二次部分 | 文献から上界23、`prop:v5-euler-exact-ideal` の全係数計算で正確23 |
| nilradical の二次部分 | 正確7次元。斉次性から原点局所でも消えない |
| 二つの被約成分の scheme 論的交叉 | `Spec C[x,y,z]/(x,y,z)²`、長さ4 |

これらは既知分類・式と本稿の全係数計算による帰結であり、先行性は未確認。V5の全 nilradical、その指数、原点以外の厚み、embedded primes は未決。自然な二 section は長さ4の交叉上で一致しないことを、差の一次階数3で決定した。さらに全七パラメータのSL2同変線形分裂のJacobi条件に矛盾があるため、被約和にも原点近傍の同変正則sectionは存在しない（`thm:v5-no-equivariant-section`）。これはMayanskiyの分類そのものの主張ではない。任意の非同変sectionとArtin基底上の任意の族の持上げは未決である。

四様体の零fiberの被約二成分・nilradical四乗零、五様体のCartan全パラメータfiber・非連結fiberは、全35/15核方向のJacobi式から本稿で得た具体的分類である。これらを先行文献の定理として帰属させず、先行性の包括的確認は残す。滑らかな埋込みの標準形への帰着にのみDKM24を用いる。五様体の零fiber全点での非平坦性と、全余次元での原点の形式的非滑らかさは `linear-section-incidence.tex` の証明による。幾何点の延長可能性を否定するものではない。

有限計算の再現：

```bash
python scripts/verify_v5_reduced_union.py
```

証明書を再生成する場合だけ `--write-certificate` を付ける。Python 標準ライブラリの有理数計算で、35二次式の独立性・制限階数6・六式の非零小行列式を検査する。全 Jacobi ideal の分解や全 nilradical の検証ではない。

なお、余次元1・2の canonical Euler lift が非 Poisson となる明示例は、「その bivector がどの ambient Poisson 構造にも延長しない」という反例ではない。制限核での補正可能性と区別する。

## 5. 書誌の正本

書誌キー `May15`, `LPT13`, `IKTT25`, `DKM24` の完全な書誌情報は [references.bib](../papers/references.bib) に収録する。引用範囲と参照箇所は上記を用いる。

## Veronese canonical module の比較

Ornella Greco–Ivan Martino, “Syzygies of the Veronese modules”, Communications in Algebra 44 (2016), no.9, 3890–3906, DOI 10.1080/00927872.2015.1027389, [arXiv:1403.4796v2](https://arxiv.org/pdf/1403.4796)。2026-12-06に一次PDFの§1冒頭およびTheorem 1.11（PDF p.6）を確認した。環の標準次数とmoduleのshiftを明示し、本稿ではB=⊕S_(3k)に対してω_B,k=S_(3k−4)、最小次数2を用いる。五様体固定schemeのnilradicalがこのmoduleになるという同定は、本稿の35/45式、144関係と全Hilbert一致による成果であり、同文献からPoisson分類が従うと述べてはいない。全次数の証明は `thm:fivefold-radical-nilradical` を参照。
