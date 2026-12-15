# 線形切断への制限・延長：現行の入口

2026-12-15 / v0.103

[混合補正のある延長](sixfold_cut_mixed.md) で重み零部分を固定すると、正の重みの変数が与える全延長スキームは被約一点、直線、二重点、二重直線のいずれかである。半単純な補正と可換条件の下で全延長を求め、最大階数のものを切断を忘れた後も区別した。

[第20固定平面の延長判定](sixfold_cut_sp.md) は制限核の重みとシンプレクティック群のテンソルを用いる。補正が零なら常に延長でき、非零修正型の一般点では一般階数四と六の被約な延長が一つずつある。階数六の延長から切断を一意に復元できる。

[別の九軌道の全延長](sixfold_cut_line.md) は延長不能が六、一意な被約延長が二、二重延長が一となる。最後の延長を通る24次元成分の一般点では滑らかな Poisson 超平面切断が存在しない。

[第18・19固定平面の正の層の八開軌道からの全延長](sixfold_cut_fixed.md) は、切断を忘れても十三軌道である。いずれも一般階数四で、非被約な延長スキーム上でも最高外冪が消える。十二軌道は標準極限を持ち、一軌道は零錐にある。

[半安定な一般階数六の延長](sixfold_full_symmetry.md) では、五様体の極大安定化トーラスが高々一次元なら、退化因子が五様体の五重倍か、制限は L′ の開軌道に入る。後者では全延長の一意性がある。前者の存在は未決である。

**[楕円 M 型の低次数の切断](../papers/sections/sixfold-low-fibers.tex)** では、一般階数の場所に会う滑らかな Poisson 完全交叉で全ての定義次数が $n=N/\gcd(N,q-k)$ 以下なら、定義切断は全て次数 $n$ で中心の線形系に属する。逆に $g=\gcd(N,q-k)$ として、中心の線形系の独立な $1\le r\le g-1$ 本が滑らかな完全交叉を定めれば、それはこの条件を満たす。同次数の切断を動かすとこの条件はスキームとして正確である。必要性は一つの葉の閉包のイデアルの次数 $n$ 以下の部分から従う。$n>1$ ではこの場所に会う真の線形切断は存在しない。階数が落ちる場所に全体が含まれる場合は別に判定する。

六様体の $q=2$ では [零スキーム](../papers/sections/sixfold-low-repeat-smooth.tex) の記述から、滑らかな余次元一から四の線形切断が全体として零スキームに入ることはない。従って [中心の五つの一次式](sixfold_low_leaves.md) の線形包を $W$ とすれば、各余次元 $c$ の滑らかな Poisson 切断は $\operatorname{Gr}(c,W)$ の滑らかな切断を与える開集合に一致する。$c=4$ では対応する線束の積を固定した相異なる五点の有効因子に対応し、閉ファイバー全体を許せば重複に応じた特異 del Pezzo 曲面も含めて記述できる。

[第90平面の十五開軌道](sixfold_plane_open.md) のうち延長不能が八つ、一意が六つ、二通りが一つである。第86・87平面の九つと合わせ、調べた二十四開軌道では順に十二、九、三となる。得た十五延長は倍率を許しても相異なり、全て零錐に入る。十三が階数四、二つが階数六である。第90平面の八点では [全接空間を積分](sixfold_plane_rigid.md) して相異なる八成分を得た。うち二点では階数四から六への変形が存在する。これは開軌道に関する結論である。

[第86・87平面の九つの開軌道の全延長](sixfold_plane_upper.md) では延長不能が四つ、一意が三つ、二通りが二つである。延長が有限個なら直線安定化トーラスの非自明な指標は各延長にも残る。六様体で得た相異なる七軌道は全て零に収縮する。

[第86・87平面の七つの開軌道](sixfold_plane_lower.md) のうち三つは延長不能、三つは一意、最後は一般階数四と六の二つを持つ。階数六の延長は滑らかな切断を重複度二で退化因子に含む。

[一般階数六で退化因子が対数的標準な場合](sixfold_smooth_residue.md) は滑らかな超平面成分を指定した対が十軌道、五様体への制限像の閉包が八成分となる。第十三軸の制限で得る L′ の稠密軌道では、条件を外しても全延長が一つの被約点である。

[四様体の全33成分で一般点の延長可否を判定した](fourfold_cut_extension.md)。五様体を固定すると7成分、動かすと22成分、六様体への直接延長は21成分である。五様体だけで可能な3成分と六様体だけで可能な2成分がある。23成分では稠密軌道での全ファイバーも決定した。

内在的分類の共通入口は [intrinsic_classification.md](intrinsic_classification.md)。本ノートは、その構成・比較に使う制限・延長の現行結果を保持する。全延長可能性の解決を四・五様体の分類の前提にしない。

[Poisson 切断の判定と非延長性](sixfold_cut_criterion.md) では一般 Gaussian 構造の全滑らかな切断を旗の族として決定した。五様体では、正則平面由来の34成分中8成分の一般点に延長が存在しない。規格化した102グラフの全表示域での判定と閉包の境界は区別する。

超平面を保つ条件を外した後、[第86・87平面の七点](sixfold_plane_seven.md) では七つ、[正則な射影トーラスを使う三十の孤立延長](sixfold_plane_regular.md) では二十七の相異なる全成分を得る。延長点の同型、通過成分の一意性、成分間の重複を別々に検証する。

## 目標と現在の結論

`X=Gr(2,5)`、`A=H0(OX(1))`、`L⊂A`、`dim L=c≤4`、`Y=Z(L)` を滑らかな期待余次元の線形切断とする。固定した埋込みに沿う Poisson 延長と、切断を動かす相対 incidence を研究する。[六様体の既知189成分](topics/sixfold.md) は下界を与える。全成分の尽性は未決であり、延長 fiber の成分をこの数に加算しない。

`W_Y` を Y に接する ambient bivector、`K_Y=H0(∧²TX⊗IY)` を零制限の核とすると、完全列

`0 → K_Y → W_Y → H0(Y,∧²TY) → 0`

があり、Euler 写像は自然な線形分裂を与える。全 Poisson 延長は、全核を保持した二次系で決まる。

| c | dim Y | 内在的全 bivector | dim K_Y | Jacobi 標的 | Poisson 延長の状態 |
| ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 5 | 126 | 15 | 210 | 零 fiber は Veronese 錐。Cartan族の全非零 fiber を分類。制限像は非閉・非稠密 |
| 2 | 4 | 56 | 35 | 420 | 零 fiber の被約二成分は次元6/4、全 nilradical の四乗は零、四次元成分の一般重複度4。全33成分の一般点を判定 |
| 3 | 3 | 21 | 60 | 625 | V5 の全幾何点が延長。同変局所 section は存在しない。非同変の場合は未決 |
| 4 | 2 | 6 | 90 | 820 | 全 Poisson スキームに線形 section |

核次元は `15c+5 binom(c,2)`、標的次元は `210c−5 binom(c,3)`。余次元2の核35方向のうち、二本の定義式×最小 twist の30方向に含まれない5方向は Koszul の H1 に由来する。

## 決定した全ファイバー

### 五様体

零 fiber は scheme として `Sym²(V)` の rank≤1 錐、すなわち `A5/{±1}`。固定超平面 `Y=Z(ell)` を保つ ambient 群による全軌道は、零点、`v∈ker ell\{0}`、`v∉ker ell` に対応する正確三軌道で、次元0/1/5、閉包はこの順に包含する。非零点は全て `mu(v²,ell)`、一般 Poisson 階数2である（`thm:linear-section-hyperplane-zero-fiber`、`cor:linear-section-zero-fiber-orbits`）。

標準形 `ell=p03+p14` の三次元対角安定化 Lie 代数の全外積を調べると、非零 Cartan 族の全 fiber は一般に `Spec C[x,y]/(x,y)²`、長さ3となる。例外は射影パラメータ平面の正確九点で、長さ4/5の平方零一点、原点に二方向の冪零元を持つ直線、頂点に一方向の冪零元を持つ二次曲面錐に分かれる。全パラメータに有効な74生成式から分類する（`thm:linear-section-cartan-fibers`）。

別の非零構造 `rho(E13+E04)∧rho(diag(0,4,0,0,−4))` の全 fiber は、アフィン直線と上の非被約二次曲面錐の非連結和である（`thm:linear-section-disconnected-fiber`）。どちらも全15核方向の結果であり、切片や有限 jet のみの計算ではない。詳細・全座標は [非零 fiber ノート](linear_section_nonzero_fiber.md)。

### 四様体

標準 pencil `L=<p03+p14,p13+p24>` で全35核方向の Jacobi ideal を構成した。追加五座標が生成する ideal Z は平方零である。Z=0 とした30変数商の被約化は、正確二成分からなる。

| 成分 | 次元 | 一般 Poisson 階数 | 記述 |
| --- | ---: | ---: | --- |
| Segre–Veronese 錐 | 6 | 2 | `Cone(P4×P1,O(2,1))`、`mu(v²,ell)` |
| 交差族の閉包 | 4 | 4 | pencil の異なる二点の radical を互いの定義式と組み合わせる族 |

30変数商の nilradical は平方零、全35変数の nilradical N は `N⁴=0`。この指数4が最小とは主張しない。Segre–Veronese成分の一般点は全schemeでも被約・滑らかである。交差族の指定点では全接7・商接4であり、固定Yを保つ群のLie代数8次元による軌道次元は4となる。この開軌道上では商が滑らかで、平方零nilradicalは同変な局所自由加群rank3。従って全完成環は `C[[u1,…,u4,z1,z2,z3]]/(zi zj:1≤i≤j≤3)`、一般重複度は4である（`prop:codim2-cross-thickness`）。接次元だけでなく、開軌道・局所自由性・形式的分裂を用いた結論である。二成分の交叉と境界の厚みは今後の課題。詳細・素性証明・完全計算入力は [余次元2の零 fiber ノート](linear_section_codim2_zero.md)、主結果は `thm:linear-section-codim2-zero`。

滑らかな余次元1・2の埋込みはそれぞれ ambient PGL5 の一軌道なので、標準形の結果を任意の固定された滑らかな埋込みへ移せる。一次資料の適用箇所は [文献ノート](linear_section_literature.md) の DKM24。

## V5：幾何点と族の違い

既知の被約二成分は Rat=cone Gr(2,7) と Aff=二次曲線錐である。Euler 写像と ambient sl2 作用により、成分ごとに Poisson section があり、全幾何点が延長する（`thm:v5-all-poisson-extend`）。

自然な Jacobi ideal の二次部分は全係数計算で正確23次元、根基の二次部分は30次元なので、二次冪零元は正確7次元である。原点局所環でもこの7次元は消えない。被約 Rat/Aff の交叉は `Spec C[x,y,z]/(x,y,z)²`、長さ4（`prop:v5-nonreduced-origin`）。

Euler lift の全 Jacobi ideal は正確に35個の Plücker 二次式で生成される。このため Euler 写像が Poisson を保つ locus は scheme として Rat に等しく、Aff の非零点の Euler lift は Poisson でない。一方、Lie 作用による Aff section は存在する。二 section の差は Aff の線形包上で階数3であり、長さ4交叉上で一致しない。

`SL2` 同変な全線形分裂は七パラメータ。被約和の全二次関係を許しても、Poisson 条件の四線形式が四パラメータを強制し、別の必要二次式が非零定数になる。従って原点近傍に同変な正則 section は存在しない（`thm:v5-no-equivariant-section`）。同変な section の原点像は固定 bivector であり、W_Y に自明表現がないため零となる。原点の微分を取れば線形 Poisson section が必要になることを用いる。

Euler の Rat section を保ったまま延長する正則 section も存在しない。ただし、**任意の非同変 section の不存在は未証明**。同変化のための平均は Jacobi 条件を保たないので、平均操作で未解決部分を除けない。詳細は [V5の族ノート](linear_section_v5_families.md)。既知の分類と今回の帰結を区別し、具体的な結果の先行性は未確認とする。

## 一般的な制約

Euler 分裂を s_L、内在的 Poisson 構造を beta とすると、全延長は正確に

`s_L(beta)+k,  k∈K_Y,`

`[s_L(beta),s_L(beta)]+2[s_L(beta),k]+[k,k]=0`

で与えられる（`thm:linear-section-extension-fiber`）。正準束は omega_Y と書き、核 K_Y と区別する。

方程式の最高次部分は零 fiber の方程式なので、射影閉包の無限遠部分を使い、任意の非空 fiber の次元は零 fiber の次元以下と分かる。従って五様体では≤5、四様体では≤6（`prop:linear-section-fiber-dimension-bound`）。

五様体では、零次元の非零 fiber のある直線に base change し、5次元の零 fiber が垂直成分になることから、制限写像は零 fiber の全点で非平坦である（`prop:linear-section-nonflat-zero`）。また全余次元c=1〜4で、`k∈K_Y` かつ `[k,k]≠0` を選ぶと、一次の `t k` は `C[t]/t²` から `C[t]/t³` へ延長できない。よって零 bivector で形式的に滑らかでない（`prop:linear-section-not-formally-smooth`）。これは**指定した一次延長**の障害であり、標的の零構造が延長しないという意味ではない。

## 次に着手する問題

1. **四様体の特殊点と二段階延長、五様体の制限像。** Cartan族以外の群作用・Euler族・ambient既知成分から得る beta について全15/35変数 ideal を調べる。全fiberの空性と、選んだliftの失敗を区別する。`verify_linear_section_restriction.py` の `restriction_data(c)` が全核と制限解法の入口。
2. **余次元2の零 fiber の境界。** 一般局所環と重複度4を踏まえ、二成分の交叉、境界の embedded 構造、Nの最小冪零指数を決める。零fiberでKoszul方向が冪零であることを、非零fiberへ無条件に移さない。
3. **V5の非同変・Artin族の持上げ。** 任意の線形分裂のPoisson条件と、非零kernel点へ原点を送るsectionを区別して調べる。同変不存在・自然なsectionの貼合せ失敗だけで全不存在を結論しない。
4. **ambient成分との相対incidence。** 既知189成分に接性条件を課し、制限像とfiberを求める。Aut(Y)による内在的同型分類と、埋込み付きPGL5軌道を区別する。ambient未知成分の尽性には従来の混合全局所問題も必要。

## 証明・計算の所在と再現

- [Euler延長](linear_section_euler.md)：自然な写像の det L 因子、曲面 section、V5 Rat section、相対 flag。
- [全線形空間](linear_section_restriction.md)：Bott–Koszul証明、核15/35の全基底、Euler失敗と核補正、五様体零fiber。
- [一次文献](linear_section_literature.md)：Mayanskiy等の仮定・引用箇所、既知分類と今回の帰結の境界。
- 上記の個別ノートから主原稿の各節・命題ラベルへ進む。証明全文は主原稿を正本とする。

```bash
python3 scripts/verify_linear_section_restriction.py
python3 scripts/verify_v5_reduced_union.py
python3 scripts/verify_linear_section_codim2_zero.py --singular Singular
python3 scripts/verify_linear_section_nonzero_fiber.py
python3 scripts/verify_linear_section_v5_families.py
```

通常実行は全式を再構成して保存済み証明書と照合する。再生成時だけ `--write-certificate` を付ける。新三検証器は SymPy・python-flint、余次元2では Singular を使う。詳細と実際の確認範囲は `REPRODUCIBILITY.md`。正確な有理数計算・本文の幾何的証明・独立点検を併用し、形式証明器による検証は未実施。

可分解 Euler 族の内在的な錐は c=1,2,3,4 の順に cone Gr(4,9)、cone Gr(3,8)、cone Gr(2,7)、A6、次元21,16,11,6。四・五様体の全Poisson空間をこれらの錐と同一視しない。固定したambient Gaussian構造からのflag切断が、全Poisson線形切断を尽くすと証明したわけでもない。
