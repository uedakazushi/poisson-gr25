# 三根型の十特殊値を通る全成分

2026-12-15 / v0.81

[三根型の曲線](fivefold_binary_quartic.md) で $n=4t$ とする。[線形表示](fivefold_binary_evaluation.md) で全 Jacobi 微分を計算した。階数が 112 未満となる点と、その点を通る成分のうち元の $C^{\mathsf Q}_{14}$ 以外のものは次の通りである。

| $n$ | 追加の全通過成分 |
|---|---|
| $-1,1,3,4,6$ | $C^{\mathsf Q,n}_{14}$ |
| $5$ | $C^{P,2}_{15},C^{*,8}_{15}$ |
| $7$ | $C^{\mathsf Q,7}_{14},C^{\mathsf Q,7}_{15},C^{\mathsf J,9}_{14}$ |
| $9$ | なし |
| $11$ | $C^{\mathsf Q,11}_{14},C^{\mathsf B,1}_{14}$ |
| $13$ | $C^{\mathsf Q,13}_{14},C^{\mathsf B,3}_{14}$ |

新しい十四次元の八成分は開 $G$ 軌道を持つ。十五次元の一成分は平面の $G$ 飽和の被約閉包である。いずれも通常の定数交叉は全 $W_0$ となる。一般長は $C^{\mathsf Q,11}_{14}, C^{\mathsf Q,7}_{15}$ で二、他で一である。

[原稿](../papers/sections/fivefold-quartic-jumps.tex) に代表点と重複の判定を示した。$n=5$ では被約接錐を三つの実族で覆う。$n=7$ では三次障害で被約台を決め、平面全体に沿う多項式の核ベクトルで一般二重性を確認した。$n=9$ の横断環は $\mathbb C[[h,x]]/(hx,x^2)$ であり、接次元の増加から新しい成分は生じない。

[検証器](../scripts/verify_fivefold_quartic_jumps.py) は全微分の小行列式、横断方向、持上げ、既知軌道への変換を [証明書](../certificates/fivefold_quartic_jumps.json) と照合する。標本の dimensions は $G,H$ 軌道、族を合わせた微分、$G$ 軌道の評価、Jacobi 微分の階数の順である。

    python scripts/verify_fivefold_quartic_jumps.py
