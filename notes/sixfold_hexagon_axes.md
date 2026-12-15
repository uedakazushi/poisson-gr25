# 第6・10軸の閉軌道と零錐

2026-12-15 / v0.95。Gr(2,5) の双ベクトルそのものを固定する一次元トーラスのうち、五重みが 00123, 01123 となるものを考える。

固定解の中心化群軌道閉包は必ず対角固定点を含む。特にこの軸が極大安定化トーラスなら閉軌道にはならない。零錐外は倍率を除き第6軸に二つ、第10軸に一つの巡回支持だけが残る。いずれも全成分の一般点ではない。

零錐の被覆は第6軸32表示と第10軸80表示からなる。64表示は一般点での横断直線で除外でき、18表示は別の表示に入る。残る30個の飽和閉包は相異なる。[横断曲線](sixfold_hexagon_transverse.md) で全てより大きい族に入ると分かる。

|軸|次元23|次元24|次元25|
|---|---:|---:|---:|
|6|6|2|0|
|10|5|16|1|

第25,101表示の一般安定化群は軸自身で、他は軸と一径数冪単群の直積である。極大性を課した点の同型判定は中心化群の作用による。

[定理と証明](../papers/sections/sixfold-hexagon-axes.tex) は thm:sixfold-hexagon-axes。[検証器](../scripts/verify_sixfold_hexagon_axes.py) は SymPy と Singular で有理数上の列階数・イデアル所属・飽和を計算する。`python scripts/verify_sixfold_hexagon_axes.py` で [証明書](../certificates/sixfold_hexagon_axes.json) を照合し、`--write` で更新する。pieces の indices 以外の座標はすべて零で、ideal の変数には全基底通し番号を使う。solved は順次消去した変数、denominator は使用した一次係数の積、sample はこの積が零でない有理点である。
