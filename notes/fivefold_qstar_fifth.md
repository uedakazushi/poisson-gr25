# 九次元の評価ファイバーを持つ十七次元成分の尽性

2026-12-14 / v0.70

**q* 上の評価ファイバーが九次元の十七次元既約成分はちょうど二つ**である。これは q* を通る十七次元成分では定数交叉が八次元であることと同値である。[新成分の構成と網羅性の証明](../papers/sections/fivefold-qstar-fifth.tex) を参照。

| 成分 | 通常の定数交叉 | 評価を q* に固定し加法群三方向を除いた被約台 |
| --- | --- | --- |
| Cᵠ₁₇ | Ω₈ | [第三pencilを通る四成分](fivefold_qstar_p113_graph.md) |
| Cⁿ₁₇ | Θ₈ | Bₙ とその鏡像の二成分 |

## 正模型からの構成

x₁₈ = 1 とし、k,p,u,s,t を自由に取る。−x₀ = x₃ = x₉ = k、x₁₁ = x₁₅ = x₂₁ = p、(x₁₇,x₁₉,x₂₀) = (u,s,t)、(y₀,y₅,y₆) = (−k²,k(3s−t),−kp) とし、残りを零とする。倍率を戻したグラフの閉包が Bₙ である。

全137式を満たし、(k,p,u,s,t) = (1,2,3,4,5) では全126方向の Jacobi 微分の階数が109である。H 軌道の十五方向に k,p の変位を加えて十七次元となるので、復元像の H 飽和閉包は十七次元の大域成分である。

[二点での重複度上界](../papers/sections/fivefold-qstar-extreme-rank.tex) が網羅性の鍵になる。P₁₁₅ で六次元成分の重複度の総和は高々5であり、[スクロール](../papers/sections/fivefold-qstar-z-scroll.tex)、[階数一の三成分](fivefold_qstar_rank_one.md)、Bₙ の五つで尽くされる。P₁₁₃ では x₇ = x₁₈ = 0 を課した場合の上界が1となる。[五切断とトーラス極限](fivefold_qstar_max_fiber.md) と合わせると上の表が得られる。

## 定数交叉と形式枝

Θ₈ は det M = Ψ = 0 のうち Δ∂ⱼΨ ≠ 0 の開の被約閉包である。微分は de 括弧の定数 J で取り、Ψ は [旧 S 型の六次式](fivefold_brho_constants.md) を使う。水平正規形では D,F,G が非零で I = FG/D、J = FG − F³/D − G³/I となる。F³/D と G³/I の和と積を使うと q* で Θ₈ の完成は二枝となり、[大域成分の完成も二枝](../papers/sections/fivefold-qstar-fifth-branches.tex) で尽きる。

[三つの新十六次元成分](fivefold_qstar_unipotent.md) もそれぞれ q* で二枝を持つ。これで被約既約成分の下界は53から57へ、q* での形式枝数の下界は52から60へ上がる。十七次元成分については q* での評価ファイバーが七・八次元の場合と q* を通らない場合が残る。

## 検証

[軌道微分と切断の検証器](../scripts/verify_fivefold_qstar_extreme_rank.py) は [法31の証明書](../certificates/fivefold_qstar_extreme_rank.json) と照合する。五本の一次切断による各累積長を比較する。[新成分の検証器](../scripts/verify_fivefold_qstar_fifth.py) は全復元式と十変数の恒等式を有理数上で検証し、[標本の小行列式](../certificates/fivefold_qstar_fifth.json) を照合する。

    python scripts/verify_fivefold_qstar_extreme_rank.py
    python scripts/verify_fivefold_qstar_fifth.py
