# 五様体の q* を通り垂直条件を満たす全成分

2026-12-15 / v0.77

[主定理の証明](../papers/sections/fivefold-omega8-vertical.tex) で、五様体の全 Poisson スキームのうち **定数点 $q_*$ を通り、成分全体で垂直条件を満たす既約成分** を、次元に制限を置かず決定した。この条件とは、根基射影の標準チャートで $\operatorname{Pf}(abcd)$ と $\operatorname{Pf}(abce)$ が恒等的に消えることである。[評価像は三通り](fivefold_qstar_pf_exhaustion.md) に限られる。

| 評価像 | 大域成分の次元 | 個数 | $q_*$ の形式枝数 |
| --- | --- | ---: | ---: |
| [Ξ₆](fivefold_qstar_xi_exhaustion.md) | 16 | 1 | 1 |
| [Ω₇](fivefold_omega7_exhaustion.md) | 16 | 3 | 6 |
| [Ω₈ の十五次元以上](fivefold_omega8_exhaustion.md) | 18,17,16,15,15 | 5 | 6 |
| Ω₈ の十四次元 | 14 | 6 | 9 |
| 合計 | | **15** | **22** |

Ω₈ を評価像とする11成分はすべて有理である。全 Poisson スキームの完成環の極小素が垂直条件を満たすかどうかは縮約で判定できる。垂直条件を追加してできる閉スキーム自体の成分数は別に求める。

## 十四次元以下の判定

[十六曲面の被覆](fivefold_omega8_surfaces.md) と [関数体への降下](fivefold_omega8_descent.md) で、垂直条件付き閉スキームの Ω₈ を支配する成分は22個に限られる。十五次元以上の六つのうち [共通因子](fivefold_omega8_p1.md) を除く五つが全成分である。十四次元の十六個については、各曲面 $S$ の復元像の $H$ 飽和閉包を $C(S)$ と置き、次のように判定した。

| 曲面 | 全 Poisson スキームにおける判定 | 証明 |
| --- | --- | --- |
| Z₂, Z₄ | 一般長3の成分、各二枝 | [二次障害](fivefold_omega8_small_orbits.md) |
| Z₆ | 一般に正則な成分、二枝 | [正則開軌道](fivefold_omega8_samples.md) |
| P₂, E₂, E₄ | 一般に正則な成分、各一枝 | [正則開軌道](fivefold_omega8_samples.md) |
| Z₃, Z₉, P₁, P₆, E₅ | より大きな成分に含まれる | [横断曲線](fivefold_omega8_transverse.md) |
| P₃ | より大きな成分に含まれる | [動く直線族](fivefold_omega8_p3.md) |
| E₁, E₇ | 既知の十五次元成分に各々一意に帰属 | [多項式曲面](fivefold_omega8_e17.md) |
| E₃, E₈ | 既知の十五次元成分に帰属 | [二つのトーラス固定点](fivefold_omega8_tori.md) |

新しい六成分はいずれも $H$ の開軌道を持つ。三つの Z 型では水平判別式の平方根を添加して二つに分け、P₂ と E₄ では二次錐の有理点を降下させる。E₂ では射影直線上の作用を二次元線形表現に持ち上げる。この三通りで各成分の有理性が従う。

[残る六つの切片の帰属](fivefold_nonvertical.md) と [B 曲線に関連する八成分を含む集計](topics/fivefold.md) により、五様体全体の成分数は少なくとも80、$q_*$ での形式枝は少なくとも90本である。垂直条件外の成分や $q_*$ を通らない成分の尽性は未決である。
