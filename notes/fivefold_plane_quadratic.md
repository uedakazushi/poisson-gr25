# 五様体第89平面の二次アンカーの尽性

2026-12-15 / v0.95

一般点で直線安定化群の最大トーラスが一次元で、第89平面のアンカーが二次になる全成分は J5、J9、J14、Q7 の各開 G 軌道の閉包で尽きる。[前段の六十一グラフ](fivefold_plane_algebroid.md) から残った追加候補十六個は全て非極大である。

二つの対合で十個にまとめ、中央化群の作用とグラフの微分の階数を保つ切片を選ぶ。五つは一点、五つは一変数で足りる。八つを平面内の直線、二つを多項式族に延ばす。九つは三次項が現れ、10.5 だけは二元三次式の三重根条件が一次で崩れる。いずれも飽和の次元が上がる。

[原稿](../papers/sections/fivefold-plane-quadratic.tex)・[検証器](../scripts/verify_fivefold_plane_quadratic.py)・[証明書](../certificates/fivefold_plane_quadratic.json)

    python scripts/verify_fivefold_plane_quadratic.py

通常実行で照合し、--write で再生成する。SymPy と python-flint で恒等式を有理係数で検査する。
