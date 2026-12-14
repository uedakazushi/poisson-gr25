# 二つの垂直 Pfaffian の三次までの条件と正模型の大きな成分

2026-12-14 / v0.72

[原稿の上界定理](../papers/sections/fivefold-qstar-pf-bound.tex) では、q* の全正模型で復元した括弧について、チャート原点で二つの垂直 Pfaffian の三次以下の係数が全て消える条件を課す。この閉部分スキームを Z₃ とする。[第二 E 型の二切片](fivefold_qstar_e2_bound.md) で用いた垂直五方向の作用微分の階数条件を外し、x₇ と x₁₈ も変数に戻した。

**Z₃ の五次元以上の既約閉集合を調べるには、次の三行の候補とその鏡像で足りる。** 最初の二行では Euler 倍率を規格化したため、五次元以上の既約閉集合の像は少なくとも四次元になる。

| 切片 | 候補 | 候補外の次元上界 |
| --- | --- | ---: |
| x₁₈ = 1 | [B₁, B₂, B₃](fivefold_qstar_rank_one.md) の各切片 | 3 |
| x₇ = x₁₈ = 0, x₁₇ = 1 | [L₋](fivefold_qstar_p113_graph.md) と [M₋](fivefold_qstar_e2_five.md) の各切片、T₃, T₄, T₅, T₇, T₁₃ | 3 |
| x₇ = x₁₈ = x₅ = x₁₇ = 0 | [B_E, B_Ω](fivefold_qstar_max_fiber.md), [L₁, L₂](fivefold_qstar_p113_graph.md), [M₀](fivefold_qstar_e2_five.md) | 4 |

第二行の T₃, T₄, T₅, T₇ は [第二 E 型の候補表](../papers/sections/fivefold-qstar-e2-bound.tex) と同じである。T₁₃ では (x₀, x₉, x₁₉, x₂₀) が自由で、x₃ = x₉、x₁₇ = 1、その他の一次変数は零である。切片内の候補と全正模型の既約成分は区別する。

## 上界の証明と再現

切片の制約イデアルを I、候補のイデアルの交叉を J とする。H₀ = I からイデアル商 Hᵢ = Hᵢ₋₁ : J を二回計算し、各段で Hᵢ J の生成元を Hᵢ₋₁ の標準基底で簡約すると剰余は全て零となる。従って候補の外では H₂ の全元が消える。表の右端は H₂ の商環の次元である。低次元部分の既約成分や埋込素のすべてを求める計算は行っていない。

[検証器](../scripts/verify_fivefold_qstar_pf_bound.py) は正模型の全137式と垂直 Pfaffian の係数を復元し、各切片での候補の包含、積の剰余と次元を有理数上で計算して [証明書](../certificates/fivefold_qstar_pf_bound.json) と照合する。Singular を PATH 上に置き、リポジトリ直下で次を実行する。

    python scripts/verify_fivefold_qstar_pf_bound.py
