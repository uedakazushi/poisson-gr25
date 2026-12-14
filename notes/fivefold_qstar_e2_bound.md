# 第二 E 型の特殊評価に対する二切片の上界

2026-12-14 / v0.71

[原稿の定理](../papers/sections/fivefold-qstar-e2-bound.tex) は、[第二 E 型の正模型にある三つの五次元成分](fivefold_qstar_e2_five.md) のほかにどのような五次元成分があり得るかを調べる。正模型の全137式と x₇ = x₁₈ = 0 に、二つの垂直 Pfaffian の三次までの係数と、[垂直五方向の作用微分](../papers/sections/fivefold-qstar-e-divisor.tex) の定数・一次項への射影の階数が四以下となる条件を加える。

| 切片 | 候補の次元 | 五次元成分を探すための制約 |
| --- | --- | --- |
| x₁₇ = 1 | 2, 4, 4, 4, 4, 4, 4 | Euler 倍率を戻す前に四次元が必要であり、T₂ から T₇ までが残る。T₆ が M₋ の切片である |
| x₁₇ = x₅ = 0 | 4, 4, 7, 4, 4, 5, 6 | R₃ = B_Ω と R₇ = V_{B_E}(f) の外に残り得る五次元成分は R₆ = M₀ に限る |

[検証器](../scripts/verify_fivefold_qstar_e2_bound.py) は各切片で七つの候補のイデアルを順に交叉し、簡約標準基底を計算する。第一の切片では74本の各三乗、第二では41本の各二乗が制約イデアルに入る。逆向きには制約イデアルの全生成元が各候補で消える。これで二切片の台を決定できる。計算は有理数上で行い、[証明書](../certificates/fivefold_qstar_e2_bound.json) に候補の生成元、次元、各基底元の剰余が初めて零になる冪指数を記録した。

各候補が実際に第二 E 型成分に含まれるかどうかは、[評価ファイバーの尽性の証明](../papers/sections/fivefold-qstar-e2-exhaustion.tex) で別に判定する。ここでの冪の検査から、評価ファイバーのスキーム構造や冪零イデアルの指数は決まらない。

再現には Singular を PATH 上に置き、リポジトリ直下で次を実行する。

    python scripts/verify_fivefold_qstar_e2_bound.py
