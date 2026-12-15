# 制限・Poisson 延長：利用する結果と未解決点

2026-12-15 / v0.87

[一般階数六で退化因子が対数的標準な場合](../sixfold_smooth_residue.md) は滑らかな超平面成分を指定した対が十軌道、五様体への制限像の閉包が八成分となる。第十三軸の制限で得る L′ の稠密軌道では、条件を外しても全延長が一つの被約点である。

[四様体の全33成分で一般点の延長可否を判定した](../fourfold_cut_extension.md)。五様体を固定すると7成分、動かすと22成分、六様体への直接延長は21成分である。五様体だけで可能な3成分と六様体だけで可能な2成分がある。23成分では稠密軌道での全ファイバーも決定した。

制限・延長の全現行結果、核の次元、各 fiber の表は [線形切断ノート](../linear_sections.md) を正本とする。四・五様体の内在的全分類では、全延長可能性の解決を前提にしない。本書はどの問題に戻るべきかを案内する。

[一般 Gaussian 構造の全切断と五様体の延長障害](../sixfold_cut_criterion.md) を参照する。滑らかな切断の接性は余法 Lie 代数の跡を含む錐上の条件となり、超平面の場合は対数 Hamilton 導分が補正空間を制限する。

## 決定済みの範囲

滑らかな余次元 `c≤4` の切断には、全 bivector の線形延長と自然な Euler 分裂がある。Poisson 延長は選んだ一つの lift ではなく、全核15/35/60/90方向を保持した Jacobi 系で判定する。

- **五様体：** 零 fiber は Veronese 錐、正確三軌道。Cartan 族の全非零 fiber は九例外点込みで分類済みで、非連結 fiber の例もある。[延長不能例と全制限像の非閉性・非稠密性](../sixfold_cut_criterion.md) を証明した。
- **四様体：** 零 fiber の被約成分は次元6・4。Koszul の追加五座標 ideal は平方零、全 nilradical の四乗は零。四次元成分の開軌道上は三方向平方零拡大で一般重複度4。交叉・境界の厚み、最小冪零指数は未決。
- **V5：** 全幾何点が延長する。自然な Jacobi スキームには二次の冪零元が正確七次元あり、Rat/Aff の自然な二 section は長さ4の交叉上で一致しない。被約和にも原点近傍の SL2 同変正則 section はない。任意の非同変 section と Artin 族の持上げは未決。
- **曲面：** 全 Poisson スキーム A6 に線形 section がある。

零 fiber の非平坦性や指定した一次延長の障害は、内在的 Poisson 構造の延長不能性とは異なる。非 Poisson な Euler lift は延長不能例ではなく、V5 の非同変 section の不存在は平均操作からは導けない。fiber の成分数を ambient の全成分下界へ加算しない。

## 次の具体的作業

| 目的 | 入力・再開先 | 成功基準 |
| --- | --- | --- |
| 五様体の制限像、四様体の特殊点と二段階延長 | [全線形空間と核](../linear_section_restriction.md)、`verify_linear_section_restriction.py` の `restriction_data(c)` | 全15/35核の ideal から fiber の非空性または空性を判定する |
| 四様体零 fiber の境界 | [余次元2の零 fiber](../linear_section_codim2_zero.md) | 二成分交叉、埋込構造、nilradical の最小指数を決める |
| V5 の非同変・Artin 族 | [V5 の族](../linear_section_v5_families.md) | 原点を零または非零核点へ送る section を区別して扱う |
| ambient 成分との incidence | [Euler 写像](../linear_section_euler.md)、[内在的分類の方法](../intrinsic_classification.md) | 接性条件・制限像・fiber を求め、埋込み付き軌道と Aut(Y) 同型を区別する |

全非零 Cartan fiber の入力は [非零 fiber ノート](../linear_section_nonzero_fiber.md)。一次資料の仮定と参照箇所は [線形切断文献](../linear_section_literature.md) にある。Bott–Koszul・Euler 構成と、本研究の具体的な帰結を区別する。

証明の正本は [主原稿](../../papers/poisson-gr25.tex) の `linear-section-*` 節。実行手順と実際の確認範囲は [制限・延長の再現手順](../../docs/reproduction/linear-sections.md)。v0.35 は整理版であり、数学的な一括再検証は意味しない。
