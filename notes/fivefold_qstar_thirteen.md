# 正模型の六次元成分と十五次元以下の評価ファイバー

2026-12-14 / v0.71

[原稿の定理と系](../papers/sections/fivefold-qstar-thirteen.tex) により、**q* における全正模型の六次元既約成分は13個で尽き、全て一般に被約**である。重み一の軌道三方向を戻すと、全評価ファイバーの九次元既約成分に対応する。ι は g_W が正模型に誘導する自己同型である。

| 正模型の六次元成分 | 個数 | 復元像を含む大域成分 |
| --- | ---: | --- |
| [B_z](../papers/sections/fivefold-qstar-z-scroll.tex) | 1 | Cᶻ₁₈ |
| [Bᵢ と ι(Bᵢ)](fivefold_qstar_rank_one.md) で i = 1, 2, 3 | 6 | [C^{U,i}₁₆](fivefold_qstar_unipotent.md) |
| [Bₙ と ι(Bₙ)](fivefold_qstar_fifth.md) | 2 | Cⁿ₁₇ |
| [L₁, L₂, L₋, L₊](fivefold_qstar_p113_graph.md) | 4 | Cᵠ₁₇ |

[二つの七次元成分](fivefold_qstar_max_fiber.md) のうち、第一 pencil を通る B_E は (x₀, x₃, x₆, x₁₅, x₁₆, x₁₉, y₂) を自由座標とする A⁷ である。従って C^{E,1}₁₆ の通常の評価ファイバーは A¹⁰ であり、Ξ₆ の軌道開で評価写像が滑らかになる。特にこの被約大域成分は q* で滑らかである。全 Poisson 環の同点での特異性は残る。

## 尽性と次元の制約

x₇, x₁₈, x₅, x₁₇ が全て消える場合を [五切断](fivefold_qstar_five_section.md) で調べる。法31の二曲線と第一 pencil では、113方向の混標数局所環はそれぞれ七次元成分の水平閉包と一致する。第二、第四 pencil では新たな局所五切断で六次元成分を除外できる。第三 pencil での六切断長4には四つの L が既に寄与している。

**q* を通る次元15以下の大域成分の評価ファイバーは次元8以下**である。次元9が残れば、固定評価の九方向と評価値を動かす軌道六方向が、上表または七次元成分に対応する大域成分との交叉に入ってしまう。この議論は正模型の五次元以下の成分や埋込素の尽性を与えない。個々の大域成分の評価ファイバーには全正模型の七次元成分に含まれる部分も現れ得る。

[検証器](../scripts/verify_fivefold_qstar_thirteen.py) は B_E の式を全137式と復元後の Jacobi 恒等式に代入し、第二曲線上の単元ピボット106個と二点での五切断を [証明書](../certificates/fivefold_qstar_thirteen.json) と照合する。

    OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_thirteen.py
