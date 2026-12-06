# 線形切断への制限・延長：現行の入口

2026-12-06 / v0.12

## 目標と現在の結論

`X=Gr(2,5)`、`A=H0(OX(1))`、`L⊂A`、`dim L=c≤4`、`Y=Z(L)` を滑らかな期待余次元の線形切断とする。固定した埋込みに沿う Poisson 延長と、切断を動かす相対 incidence を研究する。ambient の33成分は引き続き認証済みだが、完全分類は未完成である。

全双ベクトルは線形には延長する。`W_Y` を Y に接する ambient bivector、`K_Y=H0(∧²TX⊗IY)` を零制限の核とすると、完全列

`0 → K_Y → W_Y → H0(Y,∧²TY) → 0`

がある。Euler 写像は自然な線形分裂を与えるが、一般には Poisson 性を保たない。全 Poisson 延長は、核を全て保持した二次系で決まる。

| 余次元 c | dim Y | 内在的全 bivector | dim K_Y | Jacobi 標的 | 全 Poisson 構造の延長 |
| ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 5 | 126 | 15 | 210 | 未決。零構造の全 fiber は Veronese 錐 |
| 2 | 4 | 56 | 35 | 420 | 未決。canonical Euler 延長の失敗例と核補正を構成 |
| 3 | 3 | 21 | 60 | 625 | V5 の全幾何点が延長。被約二成分ごとに section |
| 4 | 2 | 6 | 90 | 820 | 全 Poisson スキームに線形 section |

核次元は `15c+5 binom(c,2)`、標的次元は `210c−5 binom(c,3)`。余次元2の核を二本の定義式×15方向の30次元だけに置き換えてはならない。残り5方向は Koszul の H1 に由来する。

五様体の零fiberでは、固定超平面を保つambient群による全軌道も決定した。`Y=Z(ell)` とすると、零点、`v∈ker ell\{0}`、`v∉ker ell` に対応する正確三軌道で、次元0/1/5、閉包はこの順に包含する。非零点は全て `mu(v²,ell)`、一般Poisson階数2であり、スカラー倍の追加パラメータはない（`cor:linear-section-zero-fiber-orbits`）。

## 証明・計算の所在

- [Euler延長](linear_section_euler.md)：`papers/sections/linear-section-euler.tex` の `thm:linear-section-euler`。随伴の det L を保持した自然な写像、曲面の全 section、V5 の Rat section、相対 flag、非一意性。
- [全線形空間と明示計算](linear_section_restriction.md)：`linear-section-restriction.tex` の `thm:linear-section-bivector-extension`、`prop:linear-section-euler-splitting`、`prop:linear-section-jacobi-target`。Bott–Koszul 証明、標準四・五様体の全252方向の接性・制限計算、Euler の失敗例、五様体の零 fiber の全 scheme。
- [V5と一次文献](linear_section_literature.md)：`linear-section-v5.tex` の `thm:v5-all-poisson-extend`、`prop:v5-nonreduced-origin`。既知分類を用いた全幾何点延長と、既知座標からの非被約性・長さ4の成分交叉。これらの帰結の新規性は未確認。
- `papers/sections/linear-section-incidence.tex` の `thm:linear-section-extension-fiber`：全延長 fiber の二次方程式、切断を動かす bundle と incidence。正準束は omega_Y と書き、核 K_Y と区別する。

## 全延長 fiber と次の着手

Euler 分裂を s_L、内在的 Poisson 構造を beta とすると、全延長は正確に

`s_L(beta)+k,  k∈K_Y,`

`[s_L(beta),s_L(beta)]+2[s_L(beta),k]+[k,k]=0`

で与えられる。これは有限 jet や閉切断への近似ではなく、全 Jacobi 方程式の代入である。

1. **四・五様体の非零 beta に対する fiber を調べる。** 最初は群作用から得る beta と可分解 Euler 族で、全核15/35方向の二次 ideal を構成する。解の存在だけでなく、次元・被約成分・厚みを調べる。`scripts/verify_linear_section_restriction.py` の `restriction_data(c)` は全核基底と制限解法を再構成する入口である。
2. **余次元2の零 fiber を調べる。** 全35方向を保持する。超平面の零 fiber が rank≤1 対称行列錐という結果を比較に使うが、余分な Koszul 5方向を捨てない。
3. **V5 の族の持上げを調べる。** 自然な Poisson scheme は原点で非被約。Jacobi ideal の二次部分は次元≤23だが、根基の二次部分は30なので、少なくとも7次元の二次冪零元がある。被約 Rat/Aff 成分の交叉は長さ4の `Spec C[x,y,z]/(x,y,z)^2`。成分別 section を貼り合わせるには、この交叉上の一次情報を比較する。幾何点全射性から Artin 基底上の任意の族の持上げを結論しない。
4. **ambient の成分との incidence を計算する。** 既知33成分の明示族に接性条件を代入し、制限像と fiber を調べる。内在的な Aut(Y) 同型分類と埋込み付きの G 軌道分類を区別する。ambient の未知成分の尽性には、従来の混合全局所問題も引き続き必要である。

## 明示的な障害と注意

四・五様体の canonical Euler 延長が非 Poisson となる入力を保存済み。ただし両入力には別の ambient Poisson 延長があり、核補正で直る。これは延長不能の反例ではない。特定の lift の Jacobi が非零であることと、全 fiber が空であることを区別する。

可分解 Euler 族の内在的な錐は、c=1,2,3,4 についてそれぞれ cone Gr(4,9)、cone Gr(3,8)、cone Gr(2,7)、A6、次元21,16,11,6である。四・五様体の全 Poisson 空間をこれらの錐と同一視しない。固定した ambient Gaussian 構造から得る flag 切断も、全 Poisson 線形切断を尽くすと証明したわけではない。

再現は `python3 scripts/verify_linear_section_restriction.py` と `python3 scripts/verify_v5_reduced_union.py`。通常実行は保存済み証明書との照合であり、再生成時だけ `--write-certificate` を付ける。正確な有理数計算と本文の幾何的証明を併用する。形式証明器による検証は未実施。
