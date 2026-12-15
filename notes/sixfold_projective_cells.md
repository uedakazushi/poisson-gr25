# 正則な射影トーラスを持つ零錐の点の全同型

2026-12-15 / v0.95

双ベクトル自体を固定する正次元トーラスがなく、直線を保つトーラスで五重みが異なる場合を扱う。[実現する68組](sixfold_projective_short.md) について、[四根の全解](sixfold_projective_four.md) と残る67組の対角規格化、有限作用の除去から全同型類を得た。トーラスで任意の非零倍率を実現できるのでアフィン同型と射影同型は一致する。

[証明](../papers/sections/sixfold-projective-cells.tex) の分割で $L_i$ を相異なる有理点を $i$ 個除いた直線とする。点307、直線137、$L_1,L_2,L_3$ が順に28、6、1、平面29、直線と $L_1$ の積および $L_1^2$ 各1、三・四・五次元アフィン空間が10、4、1となる。各片は重複なく、全525片のコンパクト台 Euler 数の和は480である。分割自体には選択があり、大域成分数には換算できない。四根では二つの射影直線と一点が二重化された二つの射影直線および25点という記述もある。

[検証器](../scripts/verify_sixfold_projective_cells.py) と [証明書](../certificates/sixfold_projective_cells.json) を参照。全 Poisson スキーム内での成分性は [四根の開軌道と四曲線](sixfold_projective_four_local.md)、[第1773片](sixfold_projective_1773.md) で別に証明している。
