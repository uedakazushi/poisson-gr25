# 第2軸の固定点は全て対角固定点へ特殊化する

2026-12-15 / v0.99

二次元と三次元のブロックの倍率からなるトーラスを S とする。任意の S 固定 Poisson 構造の中心化群によるアフィン軌道閉包には対角トーラス固定点がある。[証明](../papers/sections/sixfold-axis-two-closed.tex) では三行二列の大セルで列に関する最低ウェイト部分の行列に冪零性を課し、二つの標準形に帰着させる。一般値の小行列式を補間し、残る七例外も調べる。

従って第2軸が安定化群の極大トーラスになる閉軌道はない。[既知の閉軌道による被覆](sixfold_regular_axes.md) と [冪単対称性の制約](sixfold_sl2.md) から、未知成分上で安定化群が無限の半安定点は軌道が閉で単位成分が第1軸に限られる。[平行場の像の議論](sixfold_strict_semistable.md) によりこの第1軸も排除された。零錐では第2軸が一般点に残る可能性をここでは排除しない。

[検証器](../scripts/verify_sixfold_axis_two_closed.py) と [証明書](../certificates/sixfold_axis_two_closed.json) を参照。
