# 第二 E 型十六次元成分の q* 評価ファイバーの全成分

2026-12-14 / v0.71

[第二 E 型成分](fivefold_e_zero_components.md) では、[幾何一般評価ファイバー](fivefold_qstar_e2_general.md) は整な八次元多様体である。q* 上では **九次元一成分と八次元三成分で尽きる**。各々の一般点で通常ファイバーは被約である。交叉上も含む全準素構造は未決である。

[証明](../papers/sections/fivefold-qstar-e2-exhaustion.tex) では正模型に移り、[第一 E 型との交叉](fivefold_qstar_e_divisor.md) と [三つの五次元成分](fivefold_qstar_e2_five.md) に加わる成分を次の手順で排除する。

1. 水平括弧は三変数の二つの一次形式の比の微分に関数を掛けたものであり、関係する射影像は閉じている。従って q* の正模型では x₇ = x₁₈ = 0 となる。
2. 垂直 Pfaffian と垂直安定化群を使った [二つの切片の被覆](fivefold_qstar_e2_bound.md) を用いる。x₁₇ = x₅ = 0 の場合、[B_Ω と交わる部分](fivefold_qstar_omega_orbits.md) は四次元であり、追加候補は残らない。
3. 残りは鏡映と倍率で x₁₇ = 1 に移せる。候補 T₂ には G 軌道が十四次元の点がある。T₄ と T₅ はそれぞれ一つの標本で全環が正則十六次元となり、[第一 U 型](fivefold_qstar_unipotent.md) の閉包に入る。T₃ と T₇ の標本は第二 U 型に属し、十六切断長の上界二がその成分の一般長に等しい。いずれの標本にも別の十六次元成分は通れず、T₆ のみが残る。

[検証器](../scripts/verify_fivefold_qstar_e2_exhaustion.py) は四曲線を有理数上で検査し、軌道階数と法31の切断を [証明書](../certificates/fivefold_qstar_e2_exhaustion.json) と照合する。

    python scripts/verify_fivefold_qstar_e2_exhaustion.py
